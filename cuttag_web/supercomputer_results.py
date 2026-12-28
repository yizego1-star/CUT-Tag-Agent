"""Register verified results through an authenticated read-only SSH session."""

import argparse
import csv
import hashlib
import io
import json
import re
import shlex
import stat
import subprocess
import tempfile
from copy import copy
from pathlib import Path, PurePosixPath

from tools.slurm_fastq_worker import (
    PROCESSING_KEYS, PROCESSING_RECORD, check_counts, coverage_settings, host_recipe, processing_revision,
)

from .downstream_results import DELIVERABLES
from .delivery_reports import PACKAGE_REPORTS, SAMPLE_REPORTS
from .package_intake import PackageIntake
from .result_packages import IDENTIFIER, PACKAGE_HOME, TABLES, ResultPackage, value
from .supercomputer_files import (
    CONFIG, REMOTE_INDEX, RemoteDirectory, SSHUnavailable, delivery_directories, read_config, relative_path, task_directory,
)


TABLE_LIMIT = 8 * 1024 * 1024
DISPLAY_LIMIT = 256 * 1024 * 1024
PEAK_KINDS = {'without_IgG': 'baseline_peaks', 'with_IgG': 'with_igg_peaks'}
PAIRING_RECORD = 'provenance/igg_pairing.json'
FIRST_PASS_RECORD = 'provenance/first_pass.json'
PEAK_SETTING_RECORD = 'provenance/peak_setting.json'
DOWNSTREAM_PATHS = {kind: f'{kind}.{"bed" if kind == "consensus_peaks" else "tsv"}' for kind in DELIVERABLES}
MANIFEST_COLUMNS = ('control_id', 'peak_set_id', 'normalization', 'bin_bp', 'peak_mode', 'qvalue', 'tool_version',
                    'broad_cutoff', 'duplicate_mode', 'spikein_fragments', 'scale_factor',
                    'input_fragments', 'effective_fragments', 'marked_fragments')
QC_COLUMNS = ('raw_read_pairs', 'clean_read_pairs', 'raw_q30_rate', 'clean_q30_rate',
              'retained_fraction', 'effective_per_clean_pair')
RETAINED_SAMPLE_FILES = (
    ('bam', 'filtered_bam', ('alignment/{id}.bam',)),
    ('bai', 'bam_index', ('alignment/{id}.bam.bai',)),
    ('fragments', 'fragments', ('fragments/{id}.bed.gz',)),
    ('fastqc_before', 'fastqc_raw_html', ('qc/raw/{id}_1_fastqc.html', 'qc/raw/{id}_2_fastqc.html')),
    ('fastqc_after', 'fastqc_clean_html', ('qc/clean/{id}.R1.clean_fastqc.html', 'qc/clean/{id}.R2.clean_fastqc.html')),
)


class SupercomputerResults(RemoteDirectory):
    def __init__(self, root, folder=''):
        try:
            config = read_config(root)
        except FileNotFoundError:
            raise ValueError('本机还未设置超算结果目录') from None
        directories = delivery_directories(config)
        super().__init__(root, directories[0], folder)
        self.additional_deliveries = directories[1:]
        self.task_directory = task_directory(config)
        self.discover_published = config.get('publish_delivery') is True

    def completed_packages(self):
        listing = self.read_only('find -P . -mindepth 1 -maxdepth 2 -type f -name SHA256SUMS -print',
                                 timeout=20, error='无法读取超算结果目录')
        for name in sorted(set(listing.decode('utf-8', errors='replace').splitlines())):
            match = re.fullmatch(rf'\./(?:({IDENTIFIER})/)?SHA256SUMS', name)
            if match:
                folder = match[1] or ''
                source = copy(self)
                source.folder = folder
                yield folder or 'results', source
        extra = list(self.additional_deliveries)
        if self.discover_published and self.task_directory:
            listing = self.read_only(
                'find -P ../delivery -maxdepth 1 -type f -name "*_cuttag_run-*.tar.sha256" -printf "%f\\n"',
                timeout=20,
                error='无法读取并列交接目录',
            )
            for archive in sorted(listing.decode().splitlines()):
                matched = re.search(r'_cuttag_(run-[0-9a-f]{12})\.tar\.sha256$', archive)
                if matched:
                    extra.append(f'{self.task_directory}/{matched[1]}/results')
        for directory in dict.fromkeys(extra):
            source = copy(self)
            source.directory, source.folder = directory, ''
            if self.task_directory:
                generated = re.fullmatch(rf'{re.escape(self.task_directory)}/(run-[0-9a-f]{{12}})/results', directory)
                if generated:
                    source.first_pass_run = generated[1]
            yield directory, source

    def file_sizes(self, paths):
        names = ' '.join(shlex.quote(relative_path(path)) for path in paths)
        if not names:
            return {}
        # Check a whole batch with two processes when all paths are present.
        # The fallback still reports readable files when a path is missing or a link.
        script = (
            f'set -- {names}; '
            'expected=$(for name do printf "%s/%s\\n" "$PWD" "$name"; done); '
            'if resolved=$(realpath -e -- "$@" 2>/dev/null) && test "$expected" = "$resolved"; then '
            'stat --printf "%n\\t%s\\t%f\\n" -- "$@"; '
            'else for name do file=$(realpath -e -- "$name" 2>/dev/null) || continue; '
            'if test "$file" = "$PWD/$name"; then stat --printf "%n\\t%s\\t%f\\n" -- "$name"; fi; done; fi'
        )
        output = self.read_only(script, timeout=30, error='暂时无法核对留在超算的文件')
        rows = (line.split('\t') for line in output.decode().splitlines())
        return {name: int(size) for name, size, mode in rows if stat.S_ISREG(int(mode, 16))}

    def read(self, name, limit, *, prefix_only=False):
        remote_name = shlex.quote(relative_path(name))
        count = limit if prefix_only else limit + 1
        script = (f'file=$(realpath -e -- {remote_name}); '
                  f'test "$file" = "$PWD"/{remote_name} && test -f "$file"; head -c {count} -- "$file"')
        data = self.read_only(script, timeout=30, error=f'无法只读获取 {PurePosixPath(name).name}，请检查交付目录')
        if len(data) > limit:
            raise ValueError(f'{PurePosixPath(name).name} 超出接收大小限制')
        return data


def read_rows(data, fields, name):
    reader = csv.DictReader(io.StringIO(data.decode('utf-8-sig')), delimiter='\t', strict=True)
    if not reader.fieldnames or not set(fields) <= set(reader.fieldnames) or len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise ValueError(f'超算 {name} 的字段与交付格式不一致')
    rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f'超算 {name} 的行列数不一致')
    return rows


def write_table(folder, name, rows, *extra):
    with (folder / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, TABLES[name] + extra, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def display_rows(samples, manifest, *, limit=DISPLAY_LIMIT):
    roles = {row['role']: row for row in samples}
    if len(samples) != len(roles) or set(roles) not in ({'target'}, {'target', 'igg'}):
        raise ValueError('超算交付需要一份目标样本，可同时登记它的匹配 IgG')
    target, control = roles['target'], roles.get('igg')
    if (value(target, 'control_id') != (control['sample_id'] if control else '')
            or (control and (target['reference'] != control['reference']
                             or target['sample_id'] == control['sample_id']))
            or any(not re.fullmatch(IDENTIFIER, row['sample_id']) for row in samples)):
        raise ValueError('超算样本表的目标、对照或参考不一致')
    ref, target_id = target['reference'], target['sample_id']
    track_ids = {row['sample_id'] for row in samples}
    required = {('', 'chrom_sizes'): 'reference/chrom.sizes', (target_id, 'tss_heatmap'): 'signal/TSS.heatmap.png'}
    required.update({(sid, 'coverage'): f'samples/{sid}/signal/{sid}.bw' for sid in track_ids})
    peak_kinds = PEAK_KINDS if control else {'without_IgG': PEAK_KINDS['without_IgG']}
    required.update({(target_id, kind): f'peaks/{peak_set}.bed' for peak_set, kind in peak_kinds.items()})
    expected = {**required, **{(target_id, kind): name for kind, name in DOWNSTREAM_PATHS.items()}}
    report_paths = {(sid, artifact, f'samples/{sid}/{name.format(id=sid)}'): kind
                    for sid in track_ids for kind, (artifact, name, _) in SAMPLE_REPORTS.items()}
    shared_reports = {(artifact, name): kind for kind, (artifact, name, _) in PACKAGE_REPORTS.items() if artifact}
    selected = {}
    for row in manifest:
        artifact, sid = row['artifact_type'], row['sample_id']
        if artifact == 'chrom_sizes':
            kind, sid = 'chrom_sizes', ''
        elif artifact == 'heatmap_png':
            kind, sid = 'tss_heatmap', target_id
        elif artifact == 'bigwig' and sid in track_ids:
            kind = 'coverage'
        elif artifact == 'peaks' and sid == target_id and row['peak_set'] in PEAK_KINDS:
            if row['peak_set'] not in peak_kinds:
                raise ValueError('未登记匹配 IgG 的交付不能包含带 IgG 找峰')
            kind = peak_kinds[row['peak_set']]
        elif artifact in DOWNSTREAM_PATHS and sid in ('', target_id):
            kind, sid = artifact, target_id
        elif (sid, artifact, row['path']) in report_paths:
            kind = report_paths[(sid, artifact, row['path'])]
        elif sid in ('', target_id) and (artifact, row['path']) in shared_reports:
            kind, sid = shared_reports[(artifact, row['path'])], ''
        else:
            continue
        key = (sid, kind)
        if key in selected or row['reference_id'] != ref:
            raise ValueError('超算展示文件重复登记或参考不一致')
        if key in expected and row['path'] != expected[key]:
            raise ValueError('超算展示文件路径与交付清单约定不一致')
        selected[key] = {
            'sample_id': sid, 'kind': kind, 'reference': ref, 'path': relative_path(row['path']),
            'scope': 'whole_genome', 'size': int(row['size_bytes']), 'peak_set_id': row['peak_set'],
            'control_id': control['sample_id'] if kind == 'with_igg_peaks' else '',
        }
    if not required.keys() <= selected.keys():
        raise ValueError('超算交付清单缺少展示所需的峰、轨道、参考或热图')
    if any(row['size'] <= 0 for row in selected.values()) or sum(row['size'] for row in selected.values()) > limit:
        raise ValueError('超算展示文件超出当前结果包口径支持的大小')
    return target_id, list(selected.values())


def retained_on_supercomputer(samples, manifest, checksums, remote):
    expected = [('', samples[0]['reference'], 'multiqc', 'multiqc_report', ['multiqc/multiqc_report.html'])]
    for row in samples:
        sid = row['sample_id']
        expected.extend((sid, row['reference'], kind, artifact,
                         [f'samples/{sid}/{name.format(id=sid)}' for name in names])
                        for kind, artifact, names in RETAINED_SAMPLE_FILES)
    declared = {(row['sample_id'], row['reference_id'], row['artifact_type'], row['path']): row['size_bytes']
                for row in manifest}
    groups = []
    for sid, ref, kind, artifact, names in expected:
        sizes = {name: int(declared.get((sid, ref, artifact, name), 0)) for name in names}
        if all(size > 0 and name in checksums for name, size in sizes.items()):
            groups.append((sid, kind, sizes))
    if not groups:
        return {}
    actual = remote.file_sizes(sorted({name for _, _, sizes in groups for name in sizes}))
    retained = {}
    for sid, kind, sizes in groups:
        if all(actual.get(name) == size for name, size in sizes.items()):
            retained.setdefault(sid, []).append(kind)
    return retained


def check_complete_delivery(samples, manifest, checksums, remote):
    required = dict.fromkeys(('samples.tsv', 'qc.tsv', 'peak_qc.tsv'), '汇总表')
    for kind in ('multiqc', 'tss_matrix', 'average_signal'):
        _, path, label = PACKAGE_REPORTS[kind]
        required[path] = label
    for kind in ('peak_annotation', 'motif_enrichment'):
        required[DOWNSTREAM_PATHS[kind]] = DELIVERABLES[kind]
    for sample in samples:
        sid = sample['sample_id']
        for _, _, paths in RETAINED_SAMPLE_FILES:
            for path in paths:
                required[f'samples/{sid}/{path.format(id=sid)}'] = f'{sid} {Path(path).name}'
        for kind, (_, path, label) in SAMPLE_REPORTS.items():
            if kind in ('fastp', 'alignment_qc') or kind.startswith(('fastqc_before_r', 'fastqc_after_r')):
                required[f'samples/{sid}/{path.format(id=sid)}'] = f'{sid} {label}'
    declared = {}
    for row in manifest:
        name = relative_path(row['path'])
        size = int(row['size_bytes'])
        if (name in declared or size < 0 or name not in checksums):
            raise ValueError(f'交付清单的路径、大小或校验值有误（{Path(name).name}）')
        declared[name] = size
    missing = [label for name, label in required.items() if not declared.get(name)]
    if missing:
        raise ValueError('交付包待补齐 ' + '、'.join(missing[:8]))
    names = list(declared)
    for start in range(0, len(names), 128):
        group = names[start:start + 128]
        actual = remote.file_sizes(group)
        for name in group:
            if actual.get(name) != declared[name]:
                raise ValueError(f'交付文件缺失或大小不符（{Path(name).name}）')
    return len(declared)


def delivery_metadata(remote):
    return {name: remote.read(name, TABLE_LIMIT) for name in (*TABLES, 'SHA256SUMS')}


def delivery_checksums(data):
    checksums = {}
    for line in data.decode('utf-8').splitlines():
        match = re.fullmatch(r'([0-9a-f]{64}) [ *](?:\./)?(.+)', line)
        if match:
            checksums[match[2]] = match[1]
    return checksums


def peak_parameters(remote, peak_set, *, expected_bams=None):
    header = remote.read(f'peaks/{peak_set}_peaks.xls', 4096, prefix_only=True).decode('utf-8', errors='replace')
    def match(pattern):
        return re.search(pattern, header, re.MULTILINE)
    if expected_bams is not None:
        # MACS3 records the actual input lists in both narrow and broad peak reports.
        # Never carry the raw paths into a report, log or model request.
        for label, sid in zip(('ChIP-seq', 'control'), expected_bams):
            found = re.findall(rf'^# {label} file = (.+)$', header, re.MULTILINE)
            raw = found[0].strip() if len(found) == 1 else ''
            one = re.fullmatch(r"""\[(['"])([^'"\r\n]+)\1\]""", raw)
            if (not sid and raw not in ('None', '[]')
                    or sid and (not one or PurePosixPath(one[2]).name != f'{sid}.bam')):
                raise ValueError('MACS3 实际使用的目标或 IgG 与本次确认的样本不符。')
    strong = match(r'^# qvalue cutoff for narrow/strong regions = ([\deE.+-]+)$')
    weak = match(r'^# qvalue cutoff for broad/weak regions = ([\deE.+-]+)$')
    narrow = match(r'^# qvalue cutoff = ([\deE.+-]+)$')
    version = match(r'^# This file is generated by MACS version ([\d.]+)$')
    flag = match(r'^# Broad region calling is (on|off)$')
    mode = 'broad' if strong or weak else 'narrow'
    q = strong or narrow
    if (not version or not version[1].startswith('3.') or not match(r'^# format = BAMPE$')
            or not q or not 0 < float(q[1]) <= 1
            or (mode == 'broad' and (not strong or narrow or not weak or not float(q[1]) <= float(weak[1]) <= 1))
            or (flag and (flag[1] == 'on') != (mode == 'broad'))):
        raise ValueError('超算找峰输出缺少可核对的 MACS3 参数')
    result = dict(peak_mode=mode, qvalue=float(q[1]), tool_version=version[1])
    if weak:
        result['broad_cutoff'] = float(weak[1])
    return result


def confirmed_peak_matches(measured, mode):
    return (measured['peak_mode'] == mode and measured['qvalue'] == 0.05
            and (mode != 'broad' or measured.get('broad_cutoff') == 0.10))


def verified_processing(remote, checksums, qc, registration, peak, plan):
    """Reconcile the submitted policy, executed per-library recipes and returned counts."""
    def checked_read(name, limit=65536):
        if name not in checksums:
            raise ValueError('交付缺少重复处理或覆盖轨道凭据。')
        raw = remote.read(name, limit)
        if hashlib.sha256(raw).hexdigest() != checksums[name]:
            raise ValueError('重复处理或覆盖轨道凭据未通过文件校验。')
        return raw

    data = json.loads(checked_read(PROCESSING_RECORD))
    if (not isinstance(data, dict) or set(data) != {*PROCESSING_KEYS, 'peak_setting_revision', 'libraries'}
            or not registration or not peak or not isinstance(data['libraries'], dict)
            or any(data[key] != registration.get(key) for key in ('target', 'control', 'batch', 'stage', 'reference'))
            or data['peak_mode'] != peak['peak_mode']
            or data['peak_setting_revision'] != peak['peak_setting_revision']
            or data['peak_setting_revision'] != registration.get('processing_revision')
            or data['peak_setting_revision'] != processing_revision(data)
            or plan and any(data[key] != plan.get(key) for key in PROCESSING_KEYS)):
        raise ValueError('交付中的重复处理、轨道或峰型与确认的首算设置不一致。')
    ids = set(filter(None, (data['target'], data['control'])))
    if (set(data['libraries']) != ids or len(qc) != len(ids)
            or {row['sample_id'] for row in qc} != ids):
        raise ValueError('覆盖轨道的样本与质控表不匹配。')
    for row in qc:
        sid = row['sample_id']
        library = data['libraries'][sid]
        settings = coverage_settings(data, sid)
        if (not isinstance(library, dict)
                or set(library) != {*settings, 'input_fragments', 'effective_fragments', 'marked_fragments'}
                or any(library[key] != val or type(library[key]) is not type(val) for key, val in settings.items())
                or checked_read(f'provenance/host-{sid}.sh') not in
                (host_recipe(data, sid).encode(), host_recipe(data, sid, legacy=True).encode())):
            raise ValueError('实际覆盖轨道脚本、分箱或缩放系数与确认设置不符。')
        count = library['effective_fragments']
        check_counts(data['duplicate_mode'], library['input_fragments'], count, library['marked_fragments'])
        total = checked_read(f'samples/{sid}/fragments/count.txt', 128).strip()
        flags = checked_read(f'samples/{sid}/alignment/flagstat.txt').decode()
        alignments = re.search(r'^(\d+) \+ 0 in total\b', flags, re.M)
        duplicates = re.search(r'^(\d+) \+ 0 duplicates\b', flags, re.M)
        if (str(count) != row['effective_fragments'] or total != str(count).encode()
                or not alignments or int(alignments[1]) != count * 2
                or not duplicates or int(duplicates[1]) != library['marked_fragments'] * 2):
            raise ValueError('宿主重复处理与 BAM、片段表或质控统计不一致。')
    return data


def receive_results(root, remote, *, complete=False, expected=None, registration_id=None, peak_plan=None):
    metadata = delivery_metadata(remote)
    checksums = delivery_checksums(metadata['SHA256SUMS'])
    for name in TABLES:
        if complete and name not in checksums:
            raise ValueError(f'交付清单缺少 {name} 的校验值')
        if name in checksums and hashlib.sha256(metadata[name]).hexdigest() != checksums[name]:
            raise ValueError(f'超算 {name} 的校验值不一致，请等交付完成后再接收')

    source_samples = read_rows(metadata['samples.tsv'], ('sample_id', 'role', 'igg_sample_id', 'reference_id'), 'samples.tsv')
    samples = [{**row, 'role': row['role'].lower(), 'control_id': row['igg_sample_id'], 'reference': row['reference_id']}
               for row in source_samples]
    manifest = read_rows(metadata['run_manifest.tsv'],
                         ('artifact_type', 'sample_id', 'path', 'reference_id', 'peak_set', 'size_bytes'), 'run_manifest.tsv')
    first_pass_run = getattr(remote, 'first_pass_run', '')
    target, files = display_rows(samples, manifest, limit=2 * DISPLAY_LIMIT if first_pass_run else DISPLAY_LIMIT)
    paired = len(samples) == 2
    peak_settings, peak_proof, registration, processing = {}, {}, {}, {}
    qc = read_rows(metadata['qc.tsv'], TABLES['qc.tsv'], 'qc.tsv')
    if peak_plan or PEAK_SETTING_RECORD in checksums:
        raw = remote.read(PEAK_SETTING_RECORD, 65536)
        proof = json.loads(raw)
        sample = next(row for row in samples if row['role'] == 'target')
        actual = dict(target=target, control=sample['control_id'], reference=sample['reference'], batch=sample.get('batch'))
        if (hashlib.sha256(raw).hexdigest() != checksums.get(PEAK_SETTING_RECORD) or not isinstance(proof, dict)
                or any(proof.get(k) != v for k, v in actual.items()) or proof.get('peak_mode') not in ('narrow', 'broad')
                or not re.fullmatch(r'[0-9a-f]{64}', str(proof.get('peak_setting_revision')))
                or peak_plan and any(proof[k] != peak_plan[k] for k in ('peak_mode', 'peak_setting_revision'))):
            raise ValueError('交付的找峰设置与已确认的首算计划不一致。')
        peak_proof = proof
        for row in files:
            if row['kind'] in PEAK_KINDS.values():
                peak_set = row['peak_set_id']
                bams = (target, row['control_id']) if PROCESSING_RECORD in checksums else None
                measured = peak_settings[peak_set] = peak_parameters(remote, peak_set, expected_bams=bams)
                if not confirmed_peak_matches(measured, proof['peak_mode']):
                    raise ValueError('实际 MACS3 峰型或阈值与首算确认的设置不一致。')
    if registration_id or FIRST_PASS_RECORD in checksums:
        proof = remote.read(FIRST_PASS_RECORD, 65536)
        record = json.loads(proof)
        target_row = next(row for row in samples if row['role'] == 'target')
        control_batch = next((row.get('batch') for row in samples if row['role'] == 'igg'), '')
        required = dict(target=target, control=target_row['control_id'],
                        batch=target_row.get('batch'), control_batch=control_batch, reference=target_row['reference'])
        stages = ('fastq', 'paired_bam') if paired else ('bam', 'fastq')
        if (hashlib.sha256(proof).hexdigest() != checksums.get(FIRST_PASS_RECORD)
                or not isinstance(record, dict) or any(record.get(k) != v for k, v in required.items())
                or record.get('stage') not in (stages if 'processing_revision' in record else stages[:1])
                or peak_plan and record['stage'] != peak_plan.get('stage', record['stage'])
                or 'version_of' in record and (not record.get('processing_revision')
                    or not re.fullmatch(re.escape(target) + r'-[0-9a-f]{12}', str(record['version_of'])))
                or peak_plan and record.get('version_of') != peak_plan.get('version_of')
                or not re.fullmatch(r'[0-9a-f]{64}', str(record.get('registration_id')))
                or (registration_id and record['registration_id'] != registration_id)):
            raise ValueError('首算交付与已确认的输入、测序批次或计算方式不一致。')
        registration = record
    if PROCESSING_RECORD in checksums or 'processing_revision' in registration or peak_plan and 'duplicate_mode' in peak_plan:
        processing = verified_processing(remote, checksums, qc, registration, peak_proof, peak_plan)
    if expected is not None:
        target_row = next(row for row in samples if row['role'] == 'target')
        if (target, target_row['control_id'], target_row['reference']) != expected:
            raise ValueError('交付包的目标、匹配 IgG 或参考与计划不一致')
    checked_files = check_complete_delivery(samples, manifest, checksums, remote) if complete else None
    if len(target) > 107:
        raise ValueError('超算目标样本标识无效')
    digest = hashlib.sha256(b'\0'.join(metadata.values())).hexdigest()
    package_id = f'{target}-{digest[:12]}'
    report_paths = [row['path'] for row in files if row['kind'] in SAMPLE_REPORTS or row['kind'] in PACKAGE_REPORTS]
    available = remote.file_sizes(report_paths) if report_paths else {}
    for row in files:
        if row['path'] in available and available[row['path']] != row['size']:
            raise ValueError(f"超算报告大小与交付清单不一致（{PurePosixPath(row['path']).name}）")
    missing_reports = sorted(set(report_paths) - available.keys())
    if missing_reports:
        missing = set(missing_reports)
        files = [row for row in files if row['path'] not in missing]
    files.append({'sample_id': '', 'kind': 'source_manifest', 'path': PACKAGE_REPORTS['source_manifest'][1],
                  'reference': samples[0]['reference'], 'scope': 'delivery', 'size': len(metadata['run_manifest.tsv'])})
    result = {'package_id': package_id, 'sample_id': target}
    if checked_files is not None:
        result['checked_files'] = checked_files
    source = {'source': 'supercomputer', 'digest': digest,
              'storage': 'remote', **remote.source_record(),
              'retained': retained_on_supercomputer(samples, manifest, checksums, remote)}
    if first_pass_run:
        source['first_pass_run'] = first_pass_run
    if processing:
        source['processing'] = processing
        if 'job_id' in registration:
            if not re.fullmatch(r'[1-9]\d{0,19}', str(registration['job_id'])):
                raise ValueError('首算交付中的作业号无效。')
            source['first_pass_job_id'] = str(registration['job_id'])
        if 'version_of' in registration:
            source['version_of'] = registration['version_of']
    if paired and PAIRING_RECORD in checksums:
        evidence = remote.read(PAIRING_RECORD, 65536)
        record = json.loads(evidence)
        digest_value = record.get('paired_source_digest') if isinstance(record, dict) else None
        if (hashlib.sha256(evidence).hexdigest() != checksums[PAIRING_RECORD]
                or not isinstance(digest_value, str) or not re.fullmatch(r'[0-9a-f]{64}', digest_value)
                or record.get('paired_source') != f'{target}-{digest_value[:12]}'
                or record.get('target') != target
                or record.get('control') != next(row['sample_id'] for row in samples if row['role'] == 'igg')):
            raise ValueError('新增 IgG 的配对来源与交付清单不一致。')
        source['paired_source'] = record['paired_source']
    if missing_reports:
        source['missing_reports'] = missing_reports

    home = root / PACKAGE_HOME
    if home.resolve() != home:
        raise ValueError('本机收包目录路径越界')
    home.mkdir(parents=True, exist_ok=True)
    final = home / package_id
    previous = ResultPackage(root, package_id) if final.exists() else None
    if previous and previous.supercomputer.get('digest') != digest:
        raise ValueError('同名的本地结果包与当前超算版本不一致')

    def registered(reused):
        storage = 'remote' if not previous or previous.remote_index else 'local'
        local_bytes = sum(path.stat().st_size for path in final.rglob('*') if path.is_file() and not path.is_symlink())
        return {**result, 'bytes': local_bytes, 'storage': storage,
                'reused': reused, 'updated': not reused and previous is not None}

    if previous and not previous.remote_index:
        return registered(True)

    inventory = {}
    for row in files:
        name = row['path']
        if row['kind'] == 'source_manifest':
            continue
        if name not in checksums:
            raise ValueError(f'超算展示文件缺少校验值（{PurePosixPath(name).name}）')
        inventory[name] = {'bytes': row['size'], 'sha256': checksums[name]}
    versions = remote.verify_files(inventory)
    reference = next(row['path'] for row in files if row['kind'] == 'chrom_sizes')
    reference_info = versions.pop(reference)
    index = {'source': source, 'files': versions}
    if (previous and previous.remote_index.get('source') == source and previous.remote_index.get('files') == versions
            and (final / reference).is_file() and (final / reference).resolve() == final / reference
            and hashlib.sha256((final / reference).read_bytes()).hexdigest() == reference_info['sha256']):
        return registered(True)

    peak_rows = read_rows(metadata['peak_qc.tsv'],
                          ('peak_set', 'sample_id', 'peak_count', 'fragments_in_peaks', 'effective_fragments', 'frip'), 'peak_qc.tsv')
    peak_qc = [{**row, 'peak_set_id': row['peak_set'], 'overlapping_fragments': row['fragments_in_peaks'],
                'total_fragments': row['effective_fragments']} for row in peak_rows]
    if not processing:
        track_script = remote.read('provenance/scripts/sample.sh', TABLE_LIMIT).decode('utf-8')
        track_line = next((line for line in track_script.splitlines() if line.strip().startswith('bamCoverage ')), '')
        track_bins = re.search(r'--binSize\s+(\d+)\b', track_line)
        if not track_bins or not re.search(r'--normalizeUsing\s+CPM\b', track_line):
            raise ValueError('超算 BigWig 缺少可核对的分箱及 CPM 参数')
    for row in files:
        if row['kind'] == 'coverage':
            if processing:
                row.update(processing['libraries'][row['sample_id']])
            else:
                row.update(normalization='CPM', bin_bp=track_bins[1])
        elif row['kind'] in PEAK_KINDS.values():
            peak_set = row['peak_set_id']
            row.update(peak_settings.get(peak_set) or peak_parameters(remote, peak_set))

    with tempfile.TemporaryDirectory(prefix='.supercomputer-', dir=home) as temporary:
        staging_root = Path(temporary)
        folder = staging_root / PACKAGE_HOME / package_id
        folder.mkdir(parents=True)
        reference_bytes = remote.read(reference, 2 * 1024 * 1024)
        if hashlib.sha256(reference_bytes).hexdigest() != reference_info['sha256']:
            raise ValueError('超算参考长度表未通过校验')
        (folder / reference).parent.mkdir()
        (folder / reference).write_bytes(reference_bytes)
        source_manifest = PACKAGE_REPORTS['source_manifest'][1]
        (folder / source_manifest).write_bytes(metadata['run_manifest.tsv'])
        context_fields = ('cell_type', 'target', 'antibody', 'condition', 'biological_replicate', 'notes')
        write_table(folder, 'samples.tsv', samples, 'batch', 'layout',
                    *(key for key in context_fields if any(key in row for row in samples)))
        write_table(folder, 'run_manifest.tsv', files, *MANIFEST_COLUMNS)
        write_table(folder, 'qc.tsv', qc, *QC_COLUMNS)
        write_table(folder, 'peak_qc.tsv', peak_qc)
        (folder / 'source.json').write_text(json.dumps(source) + '\n', encoding='utf-8')
        index_path = folder / REMOTE_INDEX
        index_path.write_text(json.dumps(index), encoding='utf-8')
        package = ResultPackage(staging_root, package_id, remote=remote)
        case = package.inspect(target)
        expected_metrics = {'baseline', 'comparison'} if paired else {'baseline'}
        if ((complete and paired and not case['summary']) or set(case['metrics']) != expected_metrics
                or len(case['view']['tracks']) != len(samples) + len(expected_metrics) or not case['images']):
            raise ValueError('展示文件或峰统计未通过本地工作台校验')
        index.update(case=case, intake=PackageIntake(package).case(target))
        index_text = json.dumps(index, ensure_ascii=False).encode('utf-8')
        if len(index_text) > 8 * 1024 * 1024:
            raise ValueError('本地复核索引超出大小限制')
        index_path.write_bytes(index_text)
        if previous:
            destinations = {name: final / name for name in (*TABLES, source_manifest, reference, REMOTE_INDEX)}
            if any(path.resolve() != path for path in destinations.values()):
                raise ValueError('本机结果索引路径越界')
            for name, destination in destinations.items():
                (folder / name).replace(destination)
        else:
            try:
                folder.rename(final)
            except OSError:
                winner = ResultPackage(root, package_id)
                if winner.supercomputer.get('digest') != digest or not winner.remote_index:
                    raise
                return registered(True)
    return registered(False)


def synchronize(root, remote, *, progress=None):
    from .supercomputer_comparison import sync_published
    from .differential import sync as sync_differential
    from .supercomputer_rerun import ConnectionUnavailable

    packages, errors = {}, []
    sources = []
    try:
        sources.extend(remote.completed_packages())
    except SSHUnavailable:
        raise
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        errors.append({'folder': '交付目录', 'message': str(exc)})
    for index, (name, source) in enumerate(sources, 1):
        if progress:
            progress('originals', current=index, total=len(sources), originals=len(packages))
        try:
            row = receive_results(root, source, complete=True)
            packages.setdefault(row['package_id'], row)
        except SSHUnavailable:
            raise
        except (OSError, ValueError, KeyError, csv.Error, subprocess.SubprocessError) as exc:
            errors.append({'folder': name, 'message': str(exc)})
    result = {'packages': list(packages.values()), 'errors': errors, 'originals': len(packages)}
    if progress:
        progress('comparisons', originals=len(packages))
    try:
        sync_published(root, result)
    except (OSError, ValueError, TypeError, KeyError, ConnectionUnavailable) as exc:
        errors.append({'folder': '探索性比较', 'message': str(exc)})
    if progress:
        progress('differential')
    try:
        sync_differential(root, result)
    except (OSError, ValueError, TypeError, KeyError, ConnectionUnavailable) as exc:
        errors.append({'folder': '多样本差异分析', 'message': str(exc)})
    return result


def main():
    parser = argparse.ArgumentParser(description='连接超算并登记工作台需要的结果摘要')
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument('--connect-only', action='store_true', help='仅在终端登录')
    actions.add_argument('--disconnect', action='store_true', help='关闭本功能使用的 SSH 连接')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent.parent
    try:
        remote = SupercomputerResults(root)
        if args.disconnect:
            remote.control('exit')
            print('超算结果连接已关闭。')
            return
        remote.connect()
        print('超算已连接。', flush=True)
        if args.connect_only:
            return
        print('正在核对超算产物并登记摘要。', flush=True)
        result = synchronize(root, remote)
    except (OSError, ValueError, KeyError, csv.Error, subprocess.TimeoutExpired) as exc:
        parser.exit(1, f'接收未完成。{exc}\n')
    for row in result['packages']:
        print(f"{row['sample_id']} 已可在样本库打开，本机结果记录约 {row['bytes'] / 1024:.1f} KB。")
    for entry in result['errors']:
        print(f"{entry['folder']} 暂未接收。{entry['message']}")
    if not result['packages'] and not result['errors']:
        print('目录里暂无可同步的超算交付包。')


if __name__ == '__main__':
    main()
