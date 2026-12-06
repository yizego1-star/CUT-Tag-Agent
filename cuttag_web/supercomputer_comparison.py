"""Prepare and run a common-peak comparison from verified supercomputer deliveries."""

import hashlib
import json
import re
from pathlib import Path

from tools.register_peak_comparison import register

from .result_packages import IDENTIFIER, ResultPackage, package_ids, value
from .supercomputer_rerun import RUN_ID, SlurmRerun, package_profile


WORKER = Path(__file__).resolve().parents[1] / 'tools' / 'slurm_peak_comparison_worker.py'


def delivery(package, read_experiment):
    targets = package.targets()
    if not package.from_supercomputer or len(targets) != 1:
        raise ValueError('请选择超算上单个目标样本的原交付包。')
    target = targets[0]
    sample_id, reference = target['sample_id'], target['reference']
    sample = package.pair(sample_id)['target']
    if not {'bam', 'bai'} <= set(package.retained_kinds(sample_id)) or value(sample, 'layout') != 'paired-end':
        raise ValueError('共同峰计数需要超算上的双端过滤 BAM 和索引。')
    settings = package_profile(package)
    first_pass = package.supercomputer.get('first_pass_run', '')
    folder = package.supercomputer.get('folder', '')
    if (first_pass and (not re.fullmatch(RUN_ID, first_pass) or folder)
            or folder and not re.fullmatch(IDENTIFIER, folder)):
        raise ValueError('交付包的超算来源无法用于比较。')

    peak = package.manifest.get((sample_id, 'baseline_peaks', reference), {})
    coverage = package.manifest.get((sample_id, 'coverage', reference), {})
    reference_row = package.manifest.get(('', 'chrom_sizes', reference))
    if (not reference_row or value(peak, 'peak_set_id') != 'without_IgG' or value(peak, 'control_id')
            or any(not value(peak, key) for key in ('peak_mode', 'qvalue', 'tool_version'))
            or value(coverage, 'normalization') != 'CPM' or not value(coverage, 'bin_bp')):
        raise ValueError('交付包需要同口径的无 IgG 峰、CPM 轨道和参考。')
    sizes = package.file_path(reference_row)
    if not sizes.is_file() or not 0 < sizes.stat().st_size <= 2 * 1024 * 1024:
        raise ValueError('交付包的参考长度文件尚未验收。')
    qc = [row for row in package.table('qc.tsv') if row['sample_id'] == sample_id]
    peaks = [row for row in package.table('peak_qc.tsv')
             if row['sample_id'] == sample_id and row['peak_set_id'] == 'without_IgG']
    if len(qc) != 1 or len(peaks) != 1:
        raise ValueError('交付包缺少可追溯的片段和候选峰统计。')
    fragments, peak_count = int(qc[0]['effective_fragments']), int(peaks[0]['peak_count'])
    if fragments <= 0 or peak_count <= 0 or fragments != int(peaks[0]['total_fragments']):
        raise ValueError('候选峰统计与有效片段总数不一致。')

    experiment = read_experiment(package, sample_id)
    target_name = value(experiment, 'target') or value(sample, 'target')
    condition = value(experiment, 'condition') or value(sample, 'condition')
    peak_settings = (hashlib.sha256(sizes.read_bytes()).hexdigest(), value(peak, 'peak_mode'),
                     float(peak['qvalue']), peak['tool_version'], int(coverage['bin_bp']))
    return {'package_id': package.id, 'slurm': settings, 'reference': reference, 'target': target_name,
            'condition': condition, 'batch': value(sample, 'batch'), 'peak_settings': peak_settings,
            'sample': {'sample_id': sample_id, 'digest': package.supercomputer['digest'], 'peak_count': peak_count,
                       'effective_fragments': fragments, 'first_pass_run': first_pass, 'folder': folder}}


def compatible(first, second):
    return (first['sample']['sample_id'] != second['sample']['sample_id']
            and all(first[key] == second[key] for key in ('slurm', 'reference', 'peak_settings'))
            and bool(first['target']) and first['target'].casefold() == second['target'].casefold())


def options(package, sample_id, read_experiment):
    try:
        first = delivery(package, read_experiment)
    except (OSError, ValueError, TypeError, KeyError):
        return []
    if first['sample']['sample_id'] != sample_id:
        return []
    candidates = []
    for package_id in package_ids(package.root):
        if package_id != package.id:
            try:
                other = delivery(ResultPackage(package.root, package_id), read_experiment)
            except (OSError, ValueError, TypeError, KeyError):
                continue
            if compatible(first, other):
                candidates.append({'package_id': package_id, 'sample_id': other['sample']['sample_id'], 'batch': other['batch']})
    return candidates


def comparison_plan(package, sample_id, other_package, read_experiment):
    first = delivery(package, read_experiment)
    second = delivery(ResultPackage(package.root, other_package), read_experiment)
    if first['sample']['sample_id'] != sample_id or not compatible(first, second):
        raise ValueError('请选择已填同一靶点、参考和计算口径一致的两份超算样本。')
    sources = sorted((first, second), key=lambda item: item['package_id'])
    samples = [item['sample'] for item in sources]
    conditions = [item['condition'] for item in sources]
    label = ('探索性样本对比，实验条件有差别，正式同组关系待核对'
             if all(conditions) and conditions[0] != conditions[1] else '探索性样本对比，正式同组关系与实验条件待核对')
    plan = {'slurm': first['slurm'], 'reference': first['reference'], 'samples': samples,
            'folder': samples[0]['folder'], 'first_pass_run': samples[0]['first_pass_run'],
            'target': first['target'].casefold(), 'comparison_label': label,
            'worker_sha256': hashlib.sha256(WORKER.read_bytes()).hexdigest()}
    return plan, [item['package_id'] for item in sources]


class ComparisonJob(SlurmRerun):
    def submit(self):
        worker = WORKER.read_bytes()
        if hashlib.sha256(worker).hexdigest() != self.plan['worker_sha256']:
            raise ValueError('共同峰计算工具已有更新，请重新选择样本。')
        return self.submit_worker(worker)

    def collect(self, job_id, source_packages):
        return register(self.root, {'plan': self.plan, 'job_id': job_id, 'source_packages': source_packages}, runner=self)
