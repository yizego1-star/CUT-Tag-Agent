"""Register a completed two-sample comparison using the existing package reader."""

import argparse
import hashlib
import json
import re
import tempfile
from pathlib import Path

from cuttag_web.downstream_results import DownstreamResults
from cuttag_web.package_intake import PackageIntake
from cuttag_web.result_packages import PACKAGE_HOME, ResultPackage
from cuttag_web.supercomputer_files import REMOTE_INDEX, RemoteDirectory
from cuttag_web.supercomputer_rerun import SlurmRerun
from cuttag_web.supercomputer_results import MANIFEST_COLUMNS, QC_COLUMNS, write_table


def register(root, record, *, runner=None):
    plan, job_id = record['plan'], record['job_id']
    runner = runner or SlurmRerun(root, plan)
    if runner.status(job_id) != 'COMPLETED':
        raise ValueError('请等超算共同峰计数作业完成')
    receipt = json.loads(runner.in_job('test ! -L receipt.json; head -c 131072 receipt.json', job_id))
    summary = receipt['summary']
    original = [ResultPackage(root, package_id) for package_id in record['source_packages']]
    targets = [package.targets()[0] for package in original]
    history = plan.get('stage') == 'historical_comparison'
    ids = [target['sample_id'] for target in (plan['samples'] if history else targets)]
    ref = plan['reference'] if history else targets[0]['reference']
    if (
        summary['job_id'] != job_id
        or ids != summary['sample_ids']
        or not history
        and [package.supercomputer['digest'] for package in original] != summary['source_digests']
        or len(set(ids)) != 2
        or any(target['reference'] != ref for target in targets)
    ):
        raise ValueError('共同峰包的作业、来源或样本和登记记录不符')
    if history:
        returned = summary['samples']
        if (
            len(returned) != 2
            or summary['analysis'] != 'descriptive'
            or summary['reference'] != ref
            or summary['target'] != plan['target']
            or summary['comparison_label'] != plan['comparison_label']
            or sum(summary['directions'].values()) != summary['consensus_peaks']
            or any(
                any(sample.get(k) != v for k, v in expected.items())
                for sample, expected in zip(returned, plan['samples'])
            )
            or [s['digest'] for s in returned] != summary['source_digests']
            or any(not re.fullmatch('[a-f0-9]{64}', s['digest']) for s in returned)
        ):
            raise ValueError('探索性结果与提交的样品或比较设计不一致')
    if plan.get('publish_delivery'):
        summary['publication'] = runner.check_publication(job_id)

    # Shared outputs are listed at the package level and visible from either sample.
    rows = []

    def add(kind, path, sid='', **details):
        rows.append({'sample_id': sid, 'kind': kind, 'path': path, 'reference': ref,
                     'scope': 'whole_genome', **details})

    add('chrom_sizes', 'chrom.sizes')
    add('consensus_peaks', 'consensus_peaks.bed')
    add('counts', 'counts.tsv')
    add('replicate_qc', 'replicate_qc.tsv')
    add('delivery_notes', 'README.md')
    files = receipt['files']
    extra = record.get('report')
    if extra:
        files = {**files, 'comparison.html': extra}
        add('comparison_report', 'comparison.html')
    samples, qc, peak_qc = [], [], []
    if history:
        add('descriptive_peaks', 'descriptive_peaks.tsv')
        for s in summary['samples']:
            sid, fragments = s['sample_id'], s['effective_fragments']
            samples.append(
                {**s, 'layout': 'paired-end', 'role': 'target', 'reference': ref, 'cell_type': s['group']}
            )
            qc.append({'sample_id': sid, 'effective_fragments': fragments})
            peak_qc.append(
                {
                    'peak_set_id': 'without_IgG',
                    'sample_id': sid,
                    'peak_count': s['peak_count'],
                    'overlapping_fragments': s['overlaps'],
                    'total_fragments': fragments,
                    'frip': s['overlaps'] / fragments,
                }
            )
            add('coverage', f'{sid}.bw', sid, normalization='CPM', bin_bp='25')
            add(
                'baseline_peaks',
                f'{sid}.bed',
                sid,
                peak_set_id='without_IgG',
                peak_mode='narrow',
                qvalue='0.05',
                tool_version=s['macs3'],
            )
    for package, sid in zip(original, ids):
        sample = package.pair(sid)['target']
        samples.append({**sample, 'control_id': '', 'notes': f'{summary["comparison_label"]}。原始交付包 {package.id}。'})
        qc.extend(row for row in package.table('qc.tsv') if row['sample_id'] == sid)
        peak_qc.extend(row for row in package.table('peak_qc.tsv')
                       if row['sample_id'] == sid and row['peak_set_id'] == 'without_IgG')
        original_track = package.manifest[sid, 'coverage', ref]
        original_peak = package.manifest[sid, 'baseline_peaks', ref]
        add('coverage', f'{sid}.bw', sid, **{key: original_track.get(key, '') for key in (
            'normalization', 'bin_bp', 'duplicate_mode', 'spikein_fragments', 'scale_factor', 'input_fragments',
            'effective_fragments', 'marked_fragments')})
        add('baseline_peaks', f'{sid}.bed', sid, peak_set_id='without_IgG',
            **{key: original_peak.get(key, '') for key in ('peak_mode', 'qvalue', 'tool_version', 'broad_cutoff')})
        add('tss_heatmap', f'{sid}.tss.png', sid)

    remote = RemoteDirectory(root, f'{runner.directory}/results')
    inventory = {row['path']: files[row['path']] for row in rows if row['kind'] != 'delivery_notes'}
    versions = remote.verify_files(inventory)
    reference = versions.pop('chrom.sizes')
    reference_text = remote.read_range('chrom.sizes', reference['stamp'], 0, reference['bytes'])
    if hashlib.sha256(reference_text).hexdigest() != reference['sha256']:
        raise ValueError('共同峰交付的参考长度文件校验失败')
    digest = hashlib.sha256(json.dumps(inventory, sort_keys=True).encode()).hexdigest()
    package_id = f'comparison-{ids[0]}-{digest[:12]}'
    source = {'source': 'supercomputer', 'digest': digest, 'storage': 'remote', **remote.source_record()}
    home = root / PACKAGE_HOME
    final = home / package_id
    if home.resolve() != home or final.resolve() != final:
        raise ValueError('工作台目录越界')
    home.mkdir(parents=True, exist_ok=True)
    if final.exists():
        previous = ResultPackage(root, package_id).remote_index
        groups = [sample['group'] for sample in summary['samples']] if history else []
        views_current = not history or all(
            previous.get('cases', {}).get(sid, {}).get('view', {}).get('groups') == groups for sid in ids
        )
        if (
            views_current
            and previous.get('source') == source
            and previous.get('files') == versions
            and (previous.get('exploration') == summary if history else previous.get('comparison_job_id') == job_id)
        ):
            return {'package_id': package_id, 'sample_ids': ids, 'summary': summary, 'reused': True}

    with tempfile.TemporaryDirectory(prefix='.compare-', dir=home) as directory:
        staging = Path(directory)
        folder = staging / PACKAGE_HOME / package_id
        folder.mkdir(parents=True)
        (folder / 'chrom.sizes').write_bytes(reference_text)
        notes = [f'{summary["comparison_label"]}。', '',
                 '该包统一使用无 IgG 候选峰。每份样本的完整质控和配对信息在各自的原交付包。', '',
                 *(f'- {package.id}' for package in original)]
        (folder / 'README.md').write_text('\n'.join(notes) + '\n', encoding='utf-8')
        if history:
            notes_raw = remote.read_only(
                'test ! -L README.md; head -c 65536 README.md', timeout=20, error='说明暂不可读'
            )
            if hashlib.sha256(notes_raw).hexdigest() != files['README.md']['sha256']:
                raise ValueError('比较说明校验失败')
            (folder / 'README.md').write_bytes(notes_raw)
        write_table(
            folder,
            'samples.tsv',
            samples,
            'batch',
            'layout',
            'condition',
            'notes',
            'target',
            'antibody',
            'cell_type',
        )
        write_table(folder, 'run_manifest.tsv', rows, *MANIFEST_COLUMNS)
        write_table(folder, 'qc.tsv', qc, *QC_COLUMNS)
        write_table(folder, 'peak_qc.tsv', peak_qc)
        (folder / 'source.json').write_text(json.dumps(source) + '\n', encoding='utf-8')
        index = {'source': source, 'files': versions, 'comparison_job_id':job_id}
        if history:
            index['exploration'] = summary
        (folder / REMOTE_INDEX).write_text(json.dumps(index) + '\n', encoding='utf-8')
        package = ResultPackage(staging, package_id, remote=remote)
        checked = DownstreamResults(package, ids[0]).inspect()
        counts = {item['kind']: item['count'] for item in checked if item['status'] == 'ready'}
        expected_counts = {
            'consensus_peaks': summary['consensus_peaks'],
            'counts': summary['consensus_peaks'],
            'replicate_qc': 1,
        }
        if history:
            expected_counts['descriptive_peaks'] = summary['consensus_peaks']
        if counts != expected_counts:
            raise ValueError(f'工作台共同峰、计数或一致性表未通过核对：{checked}')
        cases = {sid: package.inspect(sid) for sid in ids}
        for preview in cases.values():
            if (
                set(preview['metrics']) != {'baseline'}
                or len(preview['view']['tracks']) != 2
                or not history
                and not preview['images']
            ):
                raise ValueError('工作台轨道、峰统计或热图未通过核对')
        if history:
            examples = next(row['examples'] for row in checked if row['kind'] == 'descriptive_peaks')
            tracks = []
            for sid, color in zip(ids, ('#244c6d', '#218981')):
                for track in cases[sid]['view']['tracks']:
                    label = 'CPM' if track['format'] == 'bigwig' else '候选峰'
                    tracks.append({**track, 'name': sid + ' ' + label, 'color': color})
            for case in cases.values():
                case['view']['tracks'] = tracks
                case['view']['groups'] = [sample['group'] for sample in summary['samples']]
                if examples:
                    case['view']['loci'] = [f'{r["chrom"]}:{int(r["start"]) + 1}-{r["end"]}' for r in examples]
                case['exploration'] = {**summary, 'examples': examples}
        intake = PackageIntake(package)
        index.update(cases=cases, intakes={sid: intake.case(sid) for sid in ids},
                     downstream={sid: [{**entry, 'url': f'/api/result-packages/{package_id}/{sid}/downstream/{entry["kind"]}'}
                                       if entry['status'] == 'ready' else entry for entry in checked] for sid in ids})
        (folder / REMOTE_INDEX).write_text(json.dumps(index, ensure_ascii=False) + '\n', encoding='utf-8')
        if final.exists():
            if ResultPackage(root, package_id).supercomputer.get('digest') != digest:
                raise ValueError('对比包版本冲突')
            (folder / REMOTE_INDEX).replace(final / REMOTE_INDEX)
        else:
            try:
                folder.rename(final)
            except OSError:
                if not final.exists() or ResultPackage(root, package_id).remote_index != index:
                    raise
    return {'package_id': package_id, 'sample_ids': ids, 'summary': summary, 'validated': counts}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('record', type=Path, help='Local record of the submitted comparison')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    result = register(root, json.loads(args.record.read_text(encoding='utf-8')))
    print(json.dumps(result, ensure_ascii=False))
