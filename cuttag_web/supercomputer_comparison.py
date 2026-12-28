"""Prepare and run a common-peak comparison from verified supercomputer deliveries."""

import hashlib
import json
import re
from pathlib import Path

from tools.register_peak_comparison import register

from .result_packages import IDENTIFIER, ResultPackage, package_ids, value
from .supercomputer_rerun import RUN_ID, SlurmRerun, package_profile, profile
from .supercomputer_files import RemoteDirectory, configured_path, read_config


WORKER = Path(__file__).resolve().parents[1] / 'tools' / 'slurm_peak_comparison_worker.py'


def history_plans(root):
    try:
        config = read_config(root)
    except FileNotFoundError:
        return {}
    plans = {}
    registered = config.get('history_comparisons', {})
    if not isinstance(registered, dict):
        raise ValueError('历史比较配置需要一个对象')
    for contrast, record in registered.items():
        if (
            not re.fullmatch(IDENTIFIER, contrast)
            or not isinstance(record, dict)
            or not isinstance(record.get('samples'), list)
        ):
            raise ValueError('请登记历史比较编号和两份样品')
        samples = []
        for row in record['samples']:
            fields = ('group', 'condition', 'batch', 'antibody', 'target', 'sample_id', 'history')
            if not isinstance(row, dict) or not all(
                isinstance(row.get(k), str) and row[k].strip() for k in fields
            ):
                raise ValueError('历史比较需要样本编号、来源和实验信息')
            sid, history = row['sample_id'], configured_path(row['history'])
            if (
                not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,90}', sid)
                or not history.startswith('/')
                or Path(history).name != sid
                or type(row.get('bam_bytes')) is not int
                or row['bam_bytes'] < 1
            ):
                raise ValueError('请核对历史 BAM、来源和实验设计')
            samples.append({**{k: row[k] for k in fields}, 'bam_bytes': row['bam_bytes'], 'first_pass_run': ''})
        if (
            len({row['sample_id'] for row in samples}) != 2
            or len(samples) != 2
            or samples[0]['target'] != samples[1]['target']
            or samples[0]['antibody'] != samples[1]['antibody']
        ):
            raise ValueError('探索性比较需要两份同靶点、同抗体的独立编号')
        a, b = samples
        if a['group'] == b['group']:
            raise ValueError('请登记要比较的两个组')
        label = f'{a["group"]} 与 {b["group"]}，每组一份，探索性比较'
        if a['condition'] != b['condition'] or a['batch'] != b['batch']:
            label += '，处理或批次有差别'
        plans[contrast] = {
            'stage': 'historical_comparison',
            'slurm': profile(root),
            'reference': 'hg38_noalt',
            'samples': samples,
            'folder': '',
            'target': a['target'],
            'comparison_label': label,
            'publish_delivery': config.get('publish_delivery') is True,
            'worker_sha256': hashlib.sha256(WORKER.read_bytes()).hexdigest(),
        }
    return plans


def sync_published(root, result):
    """Import published comparisons for the registered sample pairs on a fresh client."""
    plans = history_plans(root)
    try:
        shared = read_config(root).get('publish_delivery') is True
    except FileNotFoundError:
        shared = False
    if not plans and not shared:
        return
    settings = profile(root)
    project = RemoteDirectory(root, settings['project'])
    files = project.read_only(
        'if test -d delivery; then find delivery -maxdepth 1 -type f -name "*.tar.sha256" -printf "%f\\n"; fi',
        timeout=20,
        error='无法读取并列交付目录',
    )
    originals = {}
    for row in result['packages']:
        package = ResultPackage(root, row['package_id'])
        originals[package.supercomputer['digest']] = package
    expected = {'comparison_' + '_'.join(s['sample_id'] for s in p['samples']): p for p in plans.values()}
    for filename in files.decode().splitlines():
        found = re.fullmatch(rf'((?:comparison|rerun)_.+)_({RUN_ID})\.tar\.sha256', filename)
        if not found or (not shared and found[1] not in expected):
            continue
        prefix, run_id = found.groups()
        try:
            task = RemoteDirectory(root, f'{settings["directory"]}/{run_id}')
            job_id = (
                task.read_only('test ! -L job.id; head -c 32 job.id', timeout=12, error='无法读取作业编号')
                .decode()
                .strip()
            )
            if prefix in expected:
                runner = ComparisonJob(root, {**expected[prefix], 'run_id': run_id, 'publish_delivery': True})
                row = runner.collect(job_id, [])
            else:
                plan = json.loads(
                    task.read_only(
                        'test ! -L plan.json; head -c 65536 plan.json',
                        timeout=15,
                        error='无法读取已交付的任务设计',
                    )
                )
                if plan['run_id'] != run_id:
                    raise ValueError('归档任务与设计编号不符')
                plan['slurm'] = settings
                if prefix.startswith('rerun_'):
                    package = originals[plan['source_digest']]
                    summary = package.inspect(plan['target'])['summary']
                    before = {k: summary['comparison'][k] for k in ('peak_count', 'target', 'igg')}
                    before['qvalue'] = summary['settings']['qvalue']
                    if (
                        prefix != f'rerun_{plan["target"]}_q{plan["qvalue"]}'
                        or before != plan['before']
                        or package.pair(plan['target'])['target']['control_id'] != plan['control']
                    ):
                        raise ValueError('重跑设计与原交付不匹配')
                    runner = SlurmRerun(root, plan)
                    runner.collect(job_id, package)
                    result.setdefault('reruns', []).append(run_id)
                    continue
                if plan.get('stage') == 'historical_comparison':
                    continue
                ids = [sample['sample_id'] for sample in plan['samples']]
                if prefix != 'comparison_' + '_'.join(ids) or len(ids) != 2:
                    raise ValueError('样本名与比较归档不一致')
                sources = [originals[x['digest']].id for x in plan['samples']]
                runner = ComparisonJob(root, plan)
                record = dict(job_id=job_id, plan=plan, source_packages=sources)
                report = runner.in_job(
                    'f=results/comparison.html; if [[ ! -L results && ! -L "$f" && -f "$f" ]]; then stat -c %s "$f"; sha256sum "$f"; fi',
                    job_id,
                )
                if report:
                    size, checksum, _ = report.decode().split()
                    record['report'] = dict(bytes=int(size), sha256=checksum)
                row = register(root, record, runner=runner)
            folder = ResultPackage(root, row['package_id']).folder
            result['packages'].append(
                dict(
                    sample_id=row['sample_ids'][0],
                    package_id=row['package_id'],
                    bytes=sum(p.stat().st_size for p in folder.iterdir() if p.is_file()),
                    reused=row.get('reused', False),
                )
            )
        except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
            result['errors'].append({'folder': run_id, 'message': str(exc)})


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
            or value(coverage, 'normalization') not in ('CPM', 'Spike-in') or not value(coverage, 'bin_bp')):
        raise ValueError('交付包需要同口径的无 IgG 峰、覆盖轨道和参考。')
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
                     float(peak['qvalue']), peak['tool_version'], int(coverage['bin_bp']),
                     value(peak, 'broad_cutoff'), value(coverage, 'normalization'), value(coverage, 'duplicate_mode'))
    return {
        'package_id': package.id,
        'slurm': settings,
        'reference': reference,
        'target': target_name,
        'condition': condition,
        'batch': value(sample, 'batch'),
        'peak_settings': peak_settings,
        'replicate_confirmed': experiment.get('replicate_confirmed') is True,
        'group': value(experiment, 'group') or value(sample, 'group'),
        'replicate': value(experiment, 'biological_replicate') or value(sample, 'biological_replicate'),
        'sample': {
            'sample_id': sample_id,
            'digest': package.supercomputer['digest'],
            'peak_count': peak_count,
            'effective_fragments': fragments,
            'first_pass_run': first_pass,
            'folder': folder,
        },
    }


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
    design = [
        {k: source[k] for k in ('condition', 'group', 'replicate', 'replicate_confirmed')}
        for source in sources
    ]
    same_group = all(first[k] and first[k] == second[k] for k in ('group', 'condition'))
    distinct = first['replicate'] and second['replicate'] and first['replicate'].casefold() != second['replicate'].casefold()
    if same_group and distinct and all(item['replicate_confirmed'] for item in sources):
        label = '已核对同组独立样本，评估重复一致性'
    plan = {
        'slurm': first['slurm'],
        'reference': first['reference'],
        'samples': samples,
        'folder': samples[0]['folder'],
        'first_pass_run': samples[0]['first_pass_run'],
        'target': first['target'].casefold(),
        'comparison_label': label,
        'design': design,
        'publish_delivery': read_config(package.root).get('publish_delivery') is True,
        'worker_sha256': hashlib.sha256(WORKER.read_bytes()).hexdigest(),
    }
    return plan, [item['package_id'] for item in sources]


class ComparisonJob(SlurmRerun):
    def progress_message(self, job_id):
        phase = (
            self.in_job(
                'if [[ -s receipt.json ]]; then echo publish; '
                'elif [[ -s results/counts.tsv ]]; then echo similarity; '
                'elif [[ -s results/consensus_peaks.bed ]]; then echo count; '
                'elif [[ -d results ]]; then echo merge; '
                'elif [[ -f "tmp/$3/signal.bw" && -f "tmp/$4/signal.bw" ]]; then echo tracks; '
                'elif [[ -s "tmp/$3/prepare.log" || -s "tmp/$4/prepare.log" ]]; then echo peaks; '
                'else echo check; fi',
                job_id,
                *(s['sample_id'] for s in self.plan['samples']),
            )
            .decode()
            .strip()
        )
        messages = {
            'check': '正在核对历史 BAM 与参考，并提取两份样品的有效片段。',
            'peaks': '正在用 MACS3 按相同参数找峰。',
            'tracks': '正在计算落峰比例与两份 CPM 轨道。',
            'merge': '正在用 BEDTools 合并两份候选峰。',
            'count': '正在用 featureCounts 统计每个区间的双端片段。',
            'similarity': '正在计算峰重叠、信号相关性与各区间的 CPM 变化。',
            'publish': '正在核对交付文件并整理超算归档。',
        }
        return messages[phase]

    def submit(self):
        worker = WORKER.read_bytes()
        if hashlib.sha256(worker).hexdigest() != self.plan['worker_sha256']:
            raise ValueError('共同峰计算工具已有更新，请重新选择样本。')
        return self.submit_worker(worker)

    def collect(self, job_id, source_packages):
        return register(self.root, {'plan': self.plan, 'job_id': job_id, 'source_packages': source_packages}, runner=self)
