"""Check result-package entry points and existing QC evidence without running analysis."""
import csv
import gzip
import json
import math
import re
import shlex
import struct
from copy import deepcopy
from io import TextIOWrapper
from zipfile import BadZipFile, ZipFile

from .result_packages import bigwig_chroms, chrom_sizes, indexed, indexed_bam_header, value
from .supercomputer_files import SSHUnavailable

TOOL_NAMES = {'fastqc': 'FastQC', 'fastp': 'fastp', 'multiqc': 'MultiQC', 'bowtie2': 'Bowtie 2',
              'samtools': 'SAMtools', 'bedtools': 'BEDTools', 'deeptools': 'deepTools', 'macs3': 'MACS3',
              'bioconductor-chipseeker': 'ChIPseeker', 'homer': 'HOMER'}

def small_json(path):
    if path.stat().st_size > 8 * 1024 * 1024:
        raise ValueError('质控 JSON 超出大小限制')
    return json.loads(path.read_text(encoding='utf-8'))


def fastp_metrics(path, qc):
    summary = small_json(path)['summary']
    metrics = {}
    for prefix, phase in (('raw', 'before_filtering'), ('clean', 'after_filtering')):
        reads, q30 = (summary[phase][key] for key in ('total_reads', 'q30_rate'))
        saved_reads, saved_q30 = (value(qc, f'{prefix}_{key}') for key in ('reads', 'q30'))
        if not saved_reads and value(qc, f'{prefix}_read_pairs'):
            saved_reads = 2 * int(qc[f'{prefix}_read_pairs'])
        saved_q30 = saved_q30 or value(qc, f'{prefix}_q30_rate')
        if (type(reads) is not int or reads <= 0 or type(q30) not in (int, float) or not 0 <= q30 <= 1
                or (saved_reads and int(saved_reads) != reads)
                or (saved_q30 and not math.isclose(float(saved_q30), q30, rel_tol=0, abs_tol=0.000001))):
            raise ValueError('fastp 的读段数或 Q30 与登记统计不一致')
        metrics.update({f'{prefix}_reads': reads, f'{prefix}_q30': q30})
    if metrics['clean_reads'] > metrics['raw_reads']:
        raise ValueError('清理后的读段数超出清理前')
    return metrics


def fastqc_summary(path):
    with path.open('rb') as stream, ZipFile(stream) as archive:
        summary, = (entry for entry in archive.infolist() if entry.filename.endswith('/summary.txt'))
        if summary.file_size > 65536:
            raise ValueError('FastQC 摘要过大')
        rows = [line.split('\t') for line in archive.read(summary).decode('utf-8').splitlines()]
    if not rows or any(len(row) != 3 or row[0] not in ('PASS', 'WARN', 'FAIL') for row in rows):
        raise ValueError('FastQC 检查项格式无效')
    return {status: [label for row_status, label, _ in rows if row_status == status]
            for status in ('PASS', 'WARN', 'FAIL')}


def alignment_rate(path):
    if path.stat().st_size > 1024 * 1024:
        raise ValueError('Bowtie 2 日志超出大小限制')
    match = re.search(r'^([\d.]+)% overall alignment rate$', path.read_text(encoding='utf-8'), re.MULTILINE)
    if not match or not 0 <= float(match[1]) <= 100:
        raise ValueError('Bowtie 2 日志缺少有效的总比对率')
    return float(match[1]) / 100


def software_versions(package, sample_id):
    if intake := package.remote_index.get('intake'):
        return dict(intake['software_versions'])
    versions = {}
    for kind in ('analysis_environment', 'annotation_environment', 'r_session'):
        try:
            path = package.delivery_asset(sample_id, 'package', kind)
            if path.stat().st_size > 1024 * 1024:
                continue
            text = path.read_text(encoding='utf-8')
        except SSHUnavailable:
            raise
        except (ValueError, OSError):
            continue
        if kind == 'r_session':
            actual = re.search(r'\bChIPseeker_([0-9.]+)', text)
            if actual:
                versions['ChIPseeker'] = actual[1]
        else:
            for line in text.splitlines():
                package_name = line.rsplit('/', 1)[-1]
                for name, label in TOOL_NAMES.items():
                    version = re.match(rf'{re.escape(name)}-([0-9][0-9A-Za-z._+]+)-', package_name, re.IGNORECASE)
                    if version:
                        versions.setdefault(label, version[1])
    return versions


def flagstat_fragments(path):
    labels = ('total', 'primary mapped', 'properly paired', 'read1', 'read2')
    if path.suffix.lower() == '.json':
        record = small_json(path)
        row = record['QC-passed reads']
        failed = record['QC-failed reads']['total']
    else:
        if path.stat().st_size > 1024 * 1024:
            raise ValueError('flagstat 超出大小限制')
        row = {}
        failed = 0
        for line in path.read_text(encoding='utf-8').splitlines():
            match = re.match(r'^(\d+)\s+\+\s+(\d+) (in total|primary mapped|properly paired|read1|read2)\b', line)
            if match:
                count, rejected, key = match.groups()
                row['total' if key == 'in total' else key] = int(count)
                failed += int(rejected)
    values = [row[key] for key in labels]
    if failed or any(type(count) is not int or count < 0 for count in values):
        raise ValueError('过滤 BAM 的片段计数无效')
    pairs = row['read1']
    if row['read2'] != pairs or any(row[key] != 2 * pairs for key in labels[:3]):
        raise ValueError('过滤 BAM 的 read1、read2 和成对计数不一致')
    return pairs


def bowtie2_input(header):
    for line in header.splitlines():
        if not line.startswith('@PG\t'):
            continue
        fields = dict(token.split(':', 1) for token in line.split('\t')[1:] if ':' in token)
        if fields.get('PN') != 'bowtie2' or not fields.get('CL'):
            continue
        args = shlex.split(fields['CL'])
        if len(args) == 1:
            args = shlex.split(args[0])
        if all(flag in args and args.index(flag) + 1 < len(args) for flag in ('-1', '-2')):
            return tuple(args[args.index(flag) + 1] for flag in ('-1', '-2'))
    return None


def tss_matrix_settings(path):
    with path.open('rb') as source, gzip.GzipFile(fileobj=source) as compressed, TextIOWrapper(compressed, encoding='utf-8') as stream:
        header = stream.readline(512 * 1024)
    if not header.startswith('@'):
        raise ValueError('缺少 deepTools 矩阵头')
    row = json.loads(header[1:])
    boundaries = row['sample_boundaries']
    track_count = len(boundaries) - 1
    if track_count < 1 or row['ref point'] != ['TSS'] * track_count:
        raise ValueError('此矩阵需要按 TSS 对齐')
    fields = ('upstream', 'downstream', 'bin size')
    left, right, step = (row[key][0] for key in fields)
    regions = row['group_boundaries'][-1]
    if (any(type(n) is not int or n <= 0 for n in (left, right, step, regions))
            or any(row[key] != [n] * track_count for key, n in zip(fields, (left, right, step)))
            or (left + right) % step
            or boundaries != [n * ((left + right) // step) for n in range(track_count + 1)]):
        raise ValueError('基因起点矩阵的窗口或分箱不一致')
    details = {'upstream_bp': left, 'downstream_bp': right, 'bin_bp': step, 'regions': regions}
    if 'sample_labels' in row:
        labels = row['sample_labels']
        if not isinstance(labels, list) or len(labels) != track_count or any(not isinstance(label, str) for label in labels):
            raise ValueError('基因起点矩阵的轨道标签无效')
        details['sample_labels'] = labels
    return details


def tss_average_signal(path, settings):
    if path.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('TSS 平均信号表超出大小限制')
    start, stop, step = -settings['upstream_bp'], settings['downstream_bp'], settings['bin_bp']
    labels = settings['sample_labels']
    bins = range(start, stop, step)
    values = {}
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t', strict=True):
            left = int(row['bin_start_bp'])
            key = (row['sample_id'], left)
            signal = float(row['mean_cpm'])
            if (key[0] not in labels or left not in bins or key in values or int(row['bin_end_bp']) != left + step
                    or int(row['n_genes']) != settings['regions'] or not math.isfinite(signal) or signal < 0):
                raise ValueError('TSS 平均信号与热图矩阵的样本或区间不一致')
            values[key] = row['mean_cpm']
    if len(values) != len(labels) * len(bins):
        raise ValueError('TSS 平均信号表缺少分箱记录')
    return {'labels': labels, 'rows': [[left, left + step, *(values[(label, left)] for label in labels)] for left in bins]}


def fastq_file(path):
    if path.name.lower().endswith(('.fastq.gz', '.fq.gz')):
        magic = b'\x1f\x8b'
    elif path.suffix.lower() in ('.fastq', '.fq'):
        magic = b'@'
    else:
        raise ValueError('需要 FASTQ 或 gzip FASTQ 文件')
    with path.open('rb') as stream:
        if stream.read(len(magic)) != magic:
            raise ValueError('FASTQ 文件头无效')


class PackageIntake:
    def __init__(self, package):
        self.package = package
        self.qc = indexed(package.table('qc.tsv', optional=True), 'sample_id')

    def design(self):
        targets = [row for row in self.package.samples.values() if row['role'] == 'target']
        conditions = {value(row, 'condition') for row in targets} - {''}
        replicate_rows = sum(bool(value(row, 'condition') and value(row, 'biological_replicate')) for row in targets)
        return {'targets': len(targets), 'controls': len(self.package.samples) - len(targets),
                'conditions': len(conditions), 'targets_with_group_and_replicate': replicate_rows}

    def sample(self, sample_id):
        for saved in self.package.remote_index.get('intake', {}).get('samples', ()):
            if saved['sample_id'] == sample_id:
                return deepcopy(saved)
        row = self.package.samples[(sample_id,)]
        ref = row['reference']
        qc = self.qc.get((sample_id,), {})
        sources, issues = self.package.manifest, {}
        states = {}

        def check(key, label, kinds, validate, shared=()):
            items = [sources.get((sample_id, kind, ref)) for kind in kinds]
            if not any(items):
                states[key] = 'remote' if all(kind in self.package.retained_kinds(sample_id) for kind in kinds) else 'missing'
                return None
            states[key] = 'invalid'
            try:
                items.extend(sources.get(('', kind, ref)) for kind in shared)
                if any(item is None for item in items):
                    raise ValueError('缺少成套文件')
                result = validate(*(self.package.finished_file(item) for item in items))
            except SSHUnavailable:
                raise
            except (ValueError, OSError, KeyError, IndexError, TypeError, EOFError, struct.error, BadZipFile) as exc:
                issues[key] = f'{label}待核对（{exc if isinstance(exc, ValueError) else "文件或格式不完整"}）'
                return None
            states[key] = 'ready'
            return result

        def validate_fastq(first, second):
            if first == second:
                raise ValueError('R1 和 R2 需要分别登记')
            fastq_file(first)
            fastq_file(second)

        def validate_bam(bam, bai, sizes):
            return indexed_bam_header(bam, bai, chrom_sizes(sizes))

        def validate_spikein(bam, bai, stats, sizes):
            spike_header = indexed_bam_header(bam, bai, chrom_sizes(sizes, fasta_index=sizes.suffix == '.fai'))
            original = bowtie2_input(host_header or '')
            if original is None or original != bowtie2_input(spike_header):
                raise ValueError('宿主和外标 BAM 的两份清理后输入缺少记录或不一致')
            return checked_fragments(stats, 'spikein_fragments')

        def checked_fragments(stats, key):
            fragments = flagstat_fragments(stats)
            saved = value(qc, key)
            if not saved or fragments != int(saved):
                raise ValueError('过滤 BAM 的片段数与 qc.tsv 不一致或未登记')
            return fragments

        check('fastq', '原始双端 FASTQ', ('fastq_r1', 'fastq_r2'), validate_fastq)
        host_header = check('bam', '宿主 BAM/BAI', ('bam', 'bai'), validate_bam, ('chrom_sizes',))
        check('bigwig', 'BigWig 轨道', ('coverage',), lambda track, sizes: bigwig_chroms(track, chrom_sizes(sizes)), ('chrom_sizes',))
        fastp = check('fastp', 'fastp 质控', ('fastp',), lambda path: fastp_metrics(path, qc))
        alignment = check('alignment_rate', 'Bowtie 2 比对率', ('bowtie2_log',), alignment_rate)
        fastqc = []
        for phase, label in (('before', '清理前'), ('after', '清理后')):
            for mate in (1, 2):
                kind = f'fastqc_{phase}_r{mate}_zip'
                checks = check(kind, f'{label} FastQC R{mate}', (kind,), fastqc_summary)
                if checks:
                    fastqc.append({'phase': label, 'mate': mate, 'modules': checks})
        host = check('host_qc', '宿主片段计数', ('alignment_qc',), lambda path: checked_fragments(path, 'effective_fragments'))
        spike = check('spikein', '外标比对', ('spikein_bam', 'spikein_bai', 'spikein_alignment_qc'),
                      validate_spikein, ('spikein_reference',))
        matrix = check('tss', '基因起点热图矩阵', ('tss_matrix',), tss_matrix_settings)
        source = next((label for key, label in (('fastq', 'FASTQ'), ('bam', 'BAM'), ('bigwig', 'BigWig'))
                       if states[key] == 'ready'), '')
        return {
            'sample_id': sample_id, 'role': row['role'], 'reference': ref, 'source': source,
            'states': states, 'issues': list(issues.values()), 'fastp': fastp, 'tss': matrix,
            'fastqc': fastqc, 'alignment_rate': alignment,
            'host_fragments': host if host_header is not None or states['bam'] == 'remote' else None, 'spikein_fragments': spike,
        }

    def case(self, sample_id):
        pair = self.package.pair(sample_id)
        if intake := (self.package.remote_index.get('intakes', {}).get(sample_id) or self.package.remote_index.get('intake')):
            return deepcopy(intake)
        result = {'design': self.design(), 'samples': [self.sample(row['sample_id']) for row in pair.values()],
                  'software_versions': software_versions(self.package, sample_id)}
        reference = pair['target']['reference']
        notes = self.package.manifest.get(('', 'delivery_notes', reference))
        if notes:
            try:
                with self.package.finished_file(notes).open(encoding='utf-8') as stream:
                    result['delivery_notes'] = stream.read(16 * 1024)
            except SSHUnavailable:
                raise
            except (ValueError, OSError) as exc:
                result['delivery_notes_issue'] = f'交付说明待核对（{exc}）'
        matrix = self.package.manifest.get(('', 'tss_matrix', reference))
        if matrix:
            try:
                details = tss_matrix_settings(self.package.finished_file(matrix))
                if set(details.get('sample_labels', ())) != {row['sample_id'] for row in pair.values()}:
                    raise ValueError('热图矩阵的轨道与交付样本不一致')
                result['signal'] = details
                average = self.package.manifest.get(('', 'average_signal', reference))
                if average:
                    result['average_signal'] = tss_average_signal(self.package.finished_file(average), details)
            except SSHUnavailable:
                raise
            except (ValueError, OSError, KeyError, TypeError, IndexError, EOFError, csv.Error) as exc:
                result['signal_issue'] = f'TSS 热图矩阵待核对（{exc}）'
        return result
