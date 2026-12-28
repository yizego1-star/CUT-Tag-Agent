"""Present local metadata, single deliveries and shared analysis versions by sample."""

import json
import re
from collections import defaultdict

from . import differential, supercomputer_rerun as rerun
from .result_packages import IDENTIFIER, ResultPackage, package_ids
from .sample_context import write_private
from .supercomputer_files import REMOTE_INDEX, read_index


def catalog(root):
    path = root / '.local/experiment_catalog.json'
    if not path.exists():
        return {}
    if path.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('实验目录超出大小限制')
    data = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(data, dict) or not data.get('id') or not isinstance(data.get('samples'), dict):
        raise ValueError('实验目录缺少项目或样本')
    for sid, row in data['samples'].items():
        if not re.fullmatch(IDENTIFIER, sid) or not isinstance(row, dict) or not row.get('batch'):
            raise ValueError('请核对实验目录的测序编号和批次')
    return data


def paired(package):
    return len(package.targets()) == 2 and any(k[1] == 'counts' for k in package.manifest)


def register_sample(app, payload):
    if not isinstance(payload, dict) or set(payload) != {'sample_id', 'batch', 'target'}:
        raise ValueError('请填写实际测序名、批次和靶点')
    if not all(isinstance(v, str) and v.strip() and len(v.strip()) <= 120
               and all(c.isprintable() for c in v.strip()) for v in payload.values()):
        raise ValueError('测序名、批次和靶点不能为空，且每项最多 120 个字符')
    sid, batch, target = (payload[k].strip() for k in ('sample_id', 'batch', 'target'))
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,90}', sid):
        raise ValueError('测序名最多 91 位，可用英文字母、数字、点、短横线和下划线')
    with app.lock:
        sheet = catalog(app.root) or {'id': 'workbench', 'samples': {}}
        if any(r['sampleId'].casefold() == sid.casefold() for r in library(app)['samples']):
            raise ValueError('该测序名已在样本库，请打开原记录核对')
        sheet['samples'][sid] = dict(batch=batch, target=target, supplemental=True)
        data = json.dumps(sheet, ensure_ascii=False, indent=2).encode()
        path = app.root / '.local/experiment_catalog.json'
        if path.resolve() != path or len(data) > 2 * 1024 * 1024:
            raise ValueError('实验目录路径或大小无效')
        write_private(path, data)
    return {'sample_id': sid}


def confirmations(app):
    rows = []
    for sample in library(app)['samples']:
        verification = sample.get('verification', {})
        if 'biological_replicates' in verification.get('confirmed', []):
            profile = sample['profile']
            fields = {**profile, **verification['values']}
            rows.append(
                dict(
                    sample_id=sample['sampleId'],
                    updated_at=verification['updated_at'],
                    **{
                        k: fields.get(k, '')
                        for k in ('alias', 'group', 'biological_replicate', 'condition', 'batch', 'target')
                    },
                )
            )
    return rows


def library(app):
    root = app.root
    sheet = catalog(root)
    histories = {s['sample_id']: s for s in differential.config(root).get('samples', [])}
    profiles = dict(histories)
    profiles.update(sheet.get('samples', {}))
    samples = {}
    pairs = defaultdict(list)
    originals = []
    errors = []

    def entry(sid):
        if sid not in samples:
            row = profiles.get(sid, {})
            samples[sid] = dict(
                sampleId=sid,
                role=row.get('role', 'target'),
                profile={k: v for k, v in row.items() if k not in ('history', 'bam_bytes')},
                history_registered=sid in histories and histories[sid].get('batch') == row.get('batch'),
                originals=[],
                controls=[],
                reruns=[],
            )
        return samples[sid]

    for sid in profiles:
        entry(sid)
    packages = {}
    for pid in package_ids(root):
        try:
            packages[pid] = ResultPackage(root, pid)
        except (ValueError, OSError, KeyError, TypeError) as exc:
            errors.append(f'{pid} · {exc}')
    # Prefer a recorded Slurm submission number for task version ordering.
    jobs = {
        run.get('result_package'): (run.get('remote_comparison') or run.get('remote_fastq') or {}).get(
            'job_id'
        )
        for run in app.runs.values()
        if run.get('remote_comparison') or run.get('remote_fastq')
    }

    def order(p):
        index = p.remote_index
        job = (index.get('comparison_job_id') or index.get('exploration', {}).get('job_id')
               or p.supercomputer.get('first_pass_job_id') or jobs.get(p.id))
        return (int(job or 0), (p.folder / 'samples.tsv').stat().st_mtime_ns)

    for p in sorted(packages.values(), key=order, reverse=True):
        targets = p.targets()
        if paired(p) and p.from_supercomputer:
            ids = [r['sample_id'] for r in targets]
            pairs[tuple(sorted(ids))].append(dict(packageId=p.id, ids=ids, job=order(p)[0]))
            for sid in ids:
                entry(sid)
            continue
        for t in targets:
            sid = t['sample_id']
            version = dict(
                packageId=p.id,
                sampleId=sid,
                batch=p.pair(sid)['target'].get('batch'),
                controlId=t['control_id'],
                reference=t['reference'],
                fromSupercomputer=p.from_supercomputer,
            )
            if p.supercomputer.get('paired_source'):
                version['pairedSource'] = p.supercomputer['paired_source']
            if p.supercomputer.get('processing'):
                processing = p.supercomputer['processing']
                version['settings'] = {k: processing[k] for k in ('peak_mode', 'normalization', 'duplicate_mode')}
                version['versionOf'] = p.supercomputer.get('version_of', '')
                version['job'] = order(p)[0]
            originals.append(version)
            if p.from_supercomputer:
                entry(sid)['originals'].append(version)
                if t['control_id']:
                    control = entry(t['control_id'])
                    control['role'] = 'igg'
                    control['controls'].append(version)
    for row in samples.values():
        versions = row['originals']
        if versions:
            previous = {v['versionOf'] for v in versions if v.get('versionOf')}
            versions.sort(key=lambda version: version['packageId'] in previous)
            paired_version = next((v for v in versions if v.get('pairedSource') == versions[0]['packageId']), None)
            if paired_version:
                versions.remove(paired_version)
                versions.insert(0, paired_version)
        original = next(iter(row['originals']), {})
        if row['profile'].get('supplemental'):
            original = next((v for v in row['originals'] if v['batch'] == row['profile']['batch']), {})
        pid = original.get('packageId')
        row['verification_package'] = pid
        if pid or row['sampleId'] in profiles:
            context = app.sample_context(row['sampleId'], pid)
            row['verification'] = {k: context[k] for k in ('confirmed', 'values', 'updated_at', 'revision')}
    for path in (root / rerun.OUTPUT).glob('run-*/receipt.json'):
        try:
            r = json.loads(path.read_text())
            p = packages.get(r['package_id'])
            if not p or not p.from_supercomputer or not (path.parent / REMOTE_INDEX).exists():
                continue
            idx = read_index(path.parent / REMOTE_INDEX)
            if (
                r['source_digest'] != p.supercomputer['digest']
                or path.parent.name != r['run_id']
                or p.pair(r['target'])['target']['control_id'] != r['control']
                or idx['source']['ssh_identity'] != p.supercomputer['ssh_identity']
            ):
                raise ValueError('重跑与首包来源不一致')
            samples[r['target']]['reruns'].append(
                dict(
                    id=r['run_id'],
                    job=int(r['job_id']),
                    packageId=p.id,
                    before=r['before'],
                    after=idx['after'],
                    hasDownstream=bool(idx.get('downstream')),
                )
            )
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f'{path.parent.name} · {exc}')
    for row in samples.values():
        row['reruns'].sort(key=lambda r: r['job'], reverse=True)
    return dict(
        samples=list(samples.values()),
        originals=originals,
        pairs=list(pairs.values()),
        errors=errors,
        suggestions=sheet.get('suggestions', []),
        unmapped=sheet.get('unmapped', []),
        source=sheet.get('source', ''),
    )
