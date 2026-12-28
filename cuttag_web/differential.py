"""Workbench design confirmation, isolated Slurm submission and result indexing."""

import hashlib
import io
import json
import re
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

from tools.differential_design import digest, validate
from . import matched, public_study
from .supercomputer_comparison import delivery
from .supercomputer_files import RemoteDirectory, RemoteFile, read_config, configured_path
from .supercomputer_rerun import RUN_ID, SlurmRerun, profile
from .result_packages import ResultPackage, package_ids

TOOLS = Path(__file__).resolve().parents[1] / 'tools'
STAGE = 'differential'
GO_SHA = '0fc02458765cfce6c9348dce9f7a9397c6caf7c09ba318f468135d7ac60342ee'
GO_LIBRARY = 'Enrichr GO_Biological_Process_2025'
FIELDS = ('group', 'biological_replicate', 'condition', 'batch', 'antibody', 'protocol')
REQUIRED = {
    'counts.tsv',
    'consensus_peaks.bed',
    'diff_peaks.tsv',
    'design.tsv',
    'peak_genes.tsv',
    'size_factors.tsv',
    'go_background.tsv',
    'motif_windows.tsv',
    'R_session.txt',
    'provenance.json',
    'README.md',
    *(f'{kind}_{side}.tsv' for side in ('A', 'B') for kind in ('go', 'motif', 'go_genes')),
}


def config(root):
    try:
        return read_config(root).get('differential', {})
    except FileNotFoundError:
        return {}


def bundle(root):
    gmt = root / '.local/reference/GO_Biological_Process_2025.gmt'
    if not gmt.is_file() or gmt.stat().st_size > 5 * 1024 * 1024:
        raise ValueError('请按部署指南准备 GO BP 词库')
    data = gmt.read_bytes()
    if hashlib.sha256(data).hexdigest() != GO_SHA:
        raise ValueError('GO BP 词库版本不符，请核对部署指南')
    files = {'__main__.py': (TOOLS / 'slurm_differential.py').read_bytes(), 'go.gmt': data}
    for name in ('differential_design.py', 'slurm_peak_comparison_worker.py', 'differential.R', 'public_inputs.py'):
        files[name] = (TOOLS / name).read_bytes()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as z:
        for name, content in files.items():
            z.writestr(zipfile.ZipInfo(name), content, compress_type=zipfile.ZIP_DEFLATED)
    return buf.getvalue()


def inventory(root, read_experiment):
    catalog = {}
    for sample in config(root).get('samples', []):
        sid = sample['sample_id']
        path = PurePosixPath(configured_path(sample['history']))
        if (
            not path.is_absolute()
            or path.name != sid
            or type(sample['bam_bytes']) is not int
            or sample['bam_bytes'] < 1
            or sid in catalog
        ):
            raise ValueError('请核对历史样品来源、编号和 BAM 文件大小')
        catalog[sid] = {'biological_replicate': '', **sample}
    standard = set()
    for pid in package_ids(root):
        try:
            package = ResultPackage(root, pid)
            # A separate settings trial is never a silent replacement for a registered BAM.
            if package.supercomputer.get('version_of'):
                continue
            item = delivery(package, read_experiment)
        except (OSError, ValueError, KeyError, TypeError):
            continue
        sid = item['sample']['sample_id']
        if sid in standard:
            continue
        if sid in catalog and catalog[sid]['batch'] != item['batch']:
            continue
        context = read_experiment(package, sid)
        raw = package.pair(sid)['target']
        if sid not in catalog:
            if item['reference'] != 'hg38_noalt' or item['peak_settings'][1:3] != ('narrow', 0.05):
                continue
            catalog[sid] = {**item['sample'], 'target': item['target'], **{k: raw.get(k, '') for k in FIELDS}}
            mode = package.supercomputer.get('processing', {}).get('duplicate_mode')
            if mode:
                catalog[sid]['duplicate_mode'] = mode
        standard.add(sid)
        record = catalog[sid]
        for k in (*FIELDS, 'target'):
            if context.get(k):
                record[k] = context[k]
    for sid in catalog.keys() - standard:
        context = read_experiment(None, sid)
        for k in (*FIELDS, 'target'):
            if context.get(k):
                catalog[sid][k] = context[k]
    return catalog


def sample_view(record):
    view = {**{k: record.get(k, '') for k in ('sample_id', 'target', *FIELDS)}, 'revision': digest(record)}
    if record.get('duplicate_mode'):
        view['duplicate_mode'] = record['duplicate_mode']
    return view


def confirmed_samples(root, entries, read_experiment):
    if not isinstance(entries, list):
        raise ValueError('请从登记样本中选择两组')
    catalog = inventory(root, read_experiment)
    samples = []
    for entry in entries:
        if not isinstance(entry, dict) or set(entry) - {'sample_id', 'revision', 'side', *FIELDS}:
            raise ValueError('请从登记样本中选择分组')
        sid = entry.get('sample_id')
        record = catalog.get(sid) if isinstance(sid, str) else None
        if not record or entry.get('revision') != digest(record):
            raise ValueError('样本登记信息已变化，请刷新并重新确认')
        samples.append({
            **record,
            'registered_design': sample_view(record),
            **{k: entry.get(k) for k in FIELDS},
            'side': entry.get('side'),
            'confirmed': 'yes',
        })
    return samples


def plan(root, payload, read_experiment):
    settings = config(root)
    rscript = configured_path(settings.get('rscript'))
    if not PurePosixPath(rscript).is_absolute() or PurePosixPath(rscript).name != 'Rscript':
        raise ValueError('请配置含 DESeq2 和 clusterProfiler 的超算 Rscript')
    if payload.get('mode') == 'matched':
        return matched.plan(root, payload, read_experiment, dict(
            stage=STAGE, slurm=profile(root), folder='', rscript=rscript,
            publish_delivery=read_config(root).get('publish_delivery') is True))
    synthetic = payload.get('mode') == 'synthetic'
    extra = {}
    if payload == {'mode': 'public'}:
        dataset = public_study.study()
        samples = public_study.design(dataset)
        index = configured_path(read_config(root).get('first_pass', {}).get('index'))
        extra = dict(public_study=dataset, public_input_id=public_study.input_id(dataset), bowtie_index=index)
    elif synthetic and payload == {'mode': 'synthetic'}:
        samples = [
            dict(
                side=k,
                group='demo-' + k,
                condition='demo',
                batch=f'demo-{i}',
                protocol='demo',
                antibody='demo',
                sample_id=f'demo-{k}{i}',
                biological_replicate=f'demo-{k}{i}',
                target='synthetic',
                confirmed='yes',
            )
            for k in ('A', 'B')
            for i in (1, 2)
        ]
    elif (
        payload.get('mode') == 'confirmed'
        and payload.get('confirmed') is True
        and set(payload) == {'mode', 'confirmed', 'samples'}
        and isinstance(payload['samples'], list)
    ):
        samples = confirmed_samples(root, payload['samples'], read_experiment)
    else:
        raise ValueError('请先确认分组与独立生物样本')
    formula = validate(samples)
    samples.sort(key=lambda x: (x['side'], x['sample_id']))
    groups = [samples[0]['group'], samples[-1]['group']]
    return dict(
        stage=STAGE,
        **extra,
        samples=samples,
        groups=groups,
        synthetic=synthetic,
        confirmed=True,
        formula=formula,
        design_digest=digest(samples),
        target=samples[0]['target'],
        slurm=profile(root),
        folder='',
        comparison_label=('合成流程验收' if synthetic else '公开数据验收' if extra else '已确认分组')
        + ' · '
        + groups[1]
        + ' 相对 '
        + groups[0],
        rscript=rscript,
        go_sha256=GO_SHA,
        go_library=GO_LIBRARY,
        worker_sha256=hashlib.sha256(bundle(root)).hexdigest(),
        publish_delivery=read_config(root).get('publish_delivery') is True,
    )


def index_path(root, run_id):
    if not re.fullmatch(RUN_ID, run_id):
        raise ValueError('任务号格式错误')
    path = root / '.local' / 'differential' / f'{run_id}.json'
    if path.resolve() != path:
        raise ValueError('登记目录无效')
    return path


def result(root, run_id):
    record = json.loads(index_path(root, run_id).read_text(encoding='utf-8'))
    remote = RemoteDirectory(root, profile(root)['directory'] + '/' + run_id + '/results')
    if record['source'] != remote.source_record():
        raise ValueError('结果与当前超算配置不符')
    return record, remote


def results(root):
    records = []
    for path in sorted((root / '.local' / 'differential').glob('run-*.json')):
        try:
            data, _ = result(root, path.stem)
            records.append(
                dict(
                    run_id=path.stem,
                    summary=data['summary'],
                    files=list(data['files']),
                    samples=data['samples'],
                )
            )
        except (ValueError, OSError, KeyError):
            continue
    return sorted(records, key=lambda row: int(row['summary']['job_id']), reverse=True)


def file(root, run_id, name):
    data, remote = result(root, run_id)
    if name not in data['files']:
        raise ValueError('本次分析没有该文件')
    return RemoteFile(remote, name, data['files'][name])


class Job(SlurmRerun):
    def submit(self):
        if self.plan.get('matched'):
            matched.check_plan(self.plan)
            data = matched.bundle()
        else:
            data = bundle(self.root)
        if hashlib.sha256(data).hexdigest() != self.plan['worker_sha256']:
            raise ValueError('工具版本已更新，请重新确认设计')
        dataset = self.plan.get('public_study')
        if dataset:
            if dataset != public_study.study() or self.plan['public_input_id'] != public_study.input_id(dataset):
                raise ValueError('公开数据版本有变化，请重新提交')
            public_study.prepare(self, dataset)
        return self.submit_worker(data)

    def progress_message(self, job_id):
        if self.plan.get('matched'):
            raw = self.in_job('if [[ -f progress.json && ! -L progress.json ]]; then head -c 1024 progress.json; fi',
                              job_id)
            return json.loads(raw)['message'][:160] if raw else '正在准备配对 IgG 分析'
        phase = self.in_job(
            'if [[ -f receipt.json ]]; then echo 4; elif [[ -f results/diff_peaks.tsv ]]; then echo 3; '
            'elif [[ -f results/counts.tsv ]]; then echo 2; '
            'elif [[ -d tmp/public ]] && ! compgen -G "tmp/GSM*" >/dev/null; then echo 5; '
            'elif [[ -f results/design.tsv ]]; then echo 1; else echo 0; fi',
            job_id,
        )
        return [
            '核对工具和参考',
            '准备各样本并计算统一峰片段数',
            'DESeq2 正在检验两组差异',
            '按方向计算 Motif 和 GO 富集',
            '正在发布超算归档',
            '正在对四份公开 FASTQ 做质控、比对和片段过滤',
        ][int(phase)]

    def collect(self, job_id, source_packages):
        limit = 1048576 if self.plan.get('matched') else 131072
        receipt = json.loads(self.in_job(f'test ! -L receipt.json; head -c {limit} receipt.json', job_id))
        summary, files = receipt['summary'], receipt['files']
        if self.plan.get('matched'):
            remote = RemoteDirectory(self.root, f'{self.directory}/results')
            verified = matched.collect(self, receipt, job_id, remote)
            return self.register(summary, verified, remote)
        if summary.get('schema') not in (None, 1, 2, 3):
            raise ValueError('差异任务回执版本不匹配。')
        samples = self.plan['samples']
        validate(samples)
        required = REQUIRED | ({'significant_peaks.tsv'} if summary.get('schema') in (2, 3) else set())
        if summary.get('schema') == 3:
            required.add('normalized_counts.tsv')
        if summary.get('public_study') != self.plan.get('public_study'):
            raise ValueError('数据来源与作业设计不一致')
        if self.plan.get('public_study'):
            dataset = public_study.study()
            required |= {'public_study.json'}
            if self.plan['public_study'] != dataset or samples != public_study.design(dataset) or summary['synthetic']:
                raise ValueError('公开数据验收样本与登记来源不一致')
        if (
            summary['job_id'] != job_id
            or summary['analysis'] != STAGE
            or summary['design'] != digest(samples)
            or summary['sample_ids'] != [s['sample_id'] for s in samples]
            or any(
                summary[k] != self.plan[k]
                for k in ('target', 'groups', 'synthetic', 'go_sha256', 'worker_sha256', 'formula')
            )
            or summary['consensus_peaks'] < 1
            or sum(summary['sides'].values()) != summary['consensus_peaks']
            or not required <= files.keys()
            or set(files) - required - {'homer_A.tsv', 'homer_B.tsv'}
        ):
            raise ValueError('差异结果与确认的设计、工具或清单不一致')
        if self.plan.get('publish_delivery'):
            summary['publication'] = self.check_publication(job_id)
        remote = RemoteDirectory(self.root, f'{self.directory}/results')
        verified = remote.verify_files(files)
        counts = [summary['consensus_peaks']] * 4 + [len(samples)]
        tables = ['consensus_peaks.bed', 'counts.tsv', 'diff_peaks.tsv', 'peak_genes.tsv', 'design.tsv']
        if 'normalized_counts.tsv' in required:
            tables.append('normalized_counts.tsv')
            counts.append(summary['consensus_peaks'])
        if 'significant_peaks.tsv' in required:
            tables.append('significant_peaks.tsv')
            counts.append(summary['sides']['A'] + summary['sides']['B'])
        for side in ('A', 'B'):
            for kind in ('go', 'motif'):
                key = f'{kind}_{side}'
                tables.append(key + '.tsv')
                values = summary['enrichment'][key]
                if not 0 <= values['significant'] <= values['tested']:
                    raise ValueError('富集统计与结果不符')
                counts.append(values['tested'])
        lines = remote.read_only('wc -l ' + ' '.join(tables), timeout=30, error='差异结果行数核验失败')
        if [
            int(line.split()[0]) - (i > 0) for i, line in enumerate(lines.splitlines()[: len(counts)])
        ] != counts:
            raise ValueError('差异结果与统一峰或设计行数不符')
        if not summary['synthetic']:
            checker = (TOOLS / 'replicate_support.py').read_bytes()
            raw = self.in_job(
                'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 exec "../../$3/software/envs/analysis/bin/python" -IB - "$4"',
                job_id,
                PurePosixPath(self.plan['slurm']['project']).name,
                self.plan['slurm']['source'],
                data=checker,
                timeout=120,
            )
            support = json.loads(raw)
            if (
                support['counts_sha256'] != files['counts.tsv']['sha256']
                or support['regions'] != counts[0]
                or len(support['pairs']) != len(samples) * (len(samples) - 1) // 2
            ):
                raise ValueError('重复一致性与已核验计数不匹配')
            support['checker_sha256'] = hashlib.sha256(checker).hexdigest()
            summary['replicate_qc'] = support
        return self.register(summary, verified, remote)

    def register(self, summary, verified, remote):
        samples = self.plan['samples']
        record = dict(
            summary=summary,
            source=remote.source_record(),
            files=verified,
            samples=[dict(sample_view(s), side=s['side'],
                          **({k: s[k] for k in ('package_id', 'control', 'control_batch')}
                             if self.plan.get('matched') else {})) for s in samples],
        )
        path = index_path(self.root, self.plan['run_id'])
        path.parent.mkdir(exist_ok=True, parents=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            staging = Path(tmp) / path.name
            staging.write_text(json.dumps(record, ensure_ascii=False), encoding='utf-8')
            staging.replace(path)
        return dict(package_id=None, summary=summary)


def sync(root, response):
    if not config(root):
        return
    cfg = profile(root)
    project = RemoteDirectory(root, cfg['project'])
    names = project.read_only(
        'if test -d delivery; then find delivery -maxdepth 1 -type f -name "differential_*.tar.sha256" -printf "%f\\n"; fi',
        timeout=20,
        error='差异归档目录无法读取',
    )
    for name in names.decode().splitlines():
        m = re.fullmatch(rf'differential_(public|synthetic|confirmed)_({RUN_ID})\.tar\.sha256', name)
        if m:
            try:
                task = RemoteDirectory(root, f'{cfg["directory"]}/{m[2]}')
                raw = task.read_only(
                    'test ! -L job.id && test ! -L plan.json; cat job.id; head -c 131072 plan.json',
                    timeout=15,
                    error='差异任务记录无法读取',
                )
                job_id, data = raw.decode().split('\n', 1)
                approved = json.loads(data)
                if (
                    approved['stage'] != STAGE
                    or approved.get('confirmed') is not True
                    or approved['run_id'] != m[2]
                    or approved['synthetic'] != (m[1] == 'synthetic')
                    or bool(approved.get('public_study')) != (m[1] == 'public')
                ):
                    raise ValueError('差异归档版本不符')
                job = Job(root, {**approved, 'slurm': cfg, 'folder': '', 'publish_delivery': True})
                job.collect(job_id, [])
                response.setdefault('differential', []).append(m[2])
            except (OSError, ValueError, KeyError) as e:
                response['errors'].append({'folder': m[2], 'message': str(e)})
