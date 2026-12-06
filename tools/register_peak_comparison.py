"""Register a completed two-sample comparison using the existing package reader."""

import argparse
import hashlib
import json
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
    receipt = json.loads(runner.in_job('cat receipt.json', job_id))
    summary = receipt['summary']
    original = [ResultPackage(root, package_id) for package_id in record['source_packages']]
    targets = [package.targets()[0] for package in original]
    ids = [target['sample_id'] for target in targets]
    ref = targets[0]['reference']
    if (summary['job_id'] != job_id or ids != summary['sample_ids'] or
            [package.supercomputer['digest'] for package in original] != summary['source_digests'] or
            len(set(ids)) != 2 or any(target['reference'] != ref for target in targets)):
        raise ValueError('共同峰包的作业、来源或样本和登记记录不符')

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
    for package, sid in zip(original, ids):
        sample = package.pair(sid)['target']
        samples.append({**sample, 'control_id': '', 'notes': f'{summary["comparison_label"]}。原始交付包 {package.id}。'})
        qc.extend(row for row in package.table('qc.tsv') if row['sample_id'] == sid)
        peak_qc.extend(row for row in package.table('peak_qc.tsv')
                       if row['sample_id'] == sid and row['peak_set_id'] == 'without_IgG')
        original_track = package.manifest[sid, 'coverage', ref]
        original_peak = package.manifest[sid, 'baseline_peaks', ref]
        add('coverage', f'{sid}.bw', sid, normalization=original_track['normalization'], bin_bp=original_track['bin_bp'])
        add('baseline_peaks', f'{sid}.bed', sid, peak_set_id='without_IgG',
            **{key: original_peak[key] for key in ('peak_mode', 'qvalue', 'tool_version')})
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

    with tempfile.TemporaryDirectory(prefix='.compare-', dir=home) as directory:
        staging = Path(directory)
        folder = staging / PACKAGE_HOME / package_id
        folder.mkdir(parents=True)
        (folder / 'chrom.sizes').write_bytes(reference_text)
        notes = [f'{summary["comparison_label"]}。', '',
                 '该包统一使用无 IgG 候选峰。每份样本的完整质控和配对信息在各自的原交付包。', '',
                 *(f'- {package.id}' for package in original)]
        (folder / 'README.md').write_text('\n'.join(notes) + '\n', encoding='utf-8')
        write_table(folder, 'samples.tsv', samples, 'batch', 'layout', 'condition', 'notes')
        write_table(folder, 'run_manifest.tsv', rows, *MANIFEST_COLUMNS)
        write_table(folder, 'qc.tsv', qc, *QC_COLUMNS)
        write_table(folder, 'peak_qc.tsv', peak_qc)
        (folder / 'source.json').write_text(json.dumps(source) + '\n', encoding='utf-8')
        index = {'source': source, 'files': versions}
        (folder / REMOTE_INDEX).write_text(json.dumps(index) + '\n', encoding='utf-8')
        package = ResultPackage(staging, package_id, remote=remote)
        checked = DownstreamResults(package, ids[0]).inspect()
        counts = {item['kind']: item['count'] for item in checked if item['status'] == 'ready'}
        if counts != {'consensus_peaks': summary['consensus_peaks'], 'counts': summary['consensus_peaks'], 'replicate_qc': 1}:
            raise ValueError(f'工作台共同峰、计数或一致性表未通过核对：{checked}')
        cases = {sid: package.inspect(sid) for sid in ids}
        for preview in cases.values():
            if set(preview['metrics']) != {'baseline'} or len(preview['view']['tracks']) != 2 or not preview['images']:
                raise ValueError('工作台轨道、峰统计或热图未通过核对')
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
            folder.rename(final)
    return {'package_id': package_id, 'sample_ids': ids, 'summary': summary, 'validated': counts}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('record', type=Path, help='Local record of the submitted comparison')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    result = register(root, json.loads(args.record.read_text(encoding='utf-8')))
    print(json.dumps(result, ensure_ascii=False))
