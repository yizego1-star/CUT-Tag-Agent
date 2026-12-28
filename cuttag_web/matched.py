"""Explicit, versioned selection of a paired delivery for each biological sample."""

import gzip
import hashlib
import io
import re
import zipfile
from functools import lru_cache
from pathlib import Path
from itertools import combinations

from tools.differential_design import digest
from tools.matched_design import (
    BRANCHES,
    MARKS,
    REFERENCES,
    ROLES,
    WORKFLOW,
    check_plan,
    check_samples,
    expected_files,
    index,
    mark,
    method,
)
from .result_packages import ResultPackage, package_ids, value
from .supercomputer_rerun import package_profile

ROOT = Path(__file__).resolve().parents[1]
DESIGN_FIELDS = ('group', 'biological_replicate', 'condition', 'batch', 'antibody', 'protocol')
SPIKE_FIELDS = ('target_spike', 'igg_spike')
INPUT_FIELDS = ('package_id', 'revision', 'side', *DESIGN_FIELDS, *SPIKE_FIELDS)


def record_for(package, read_experiment):
    targets = package.targets()
    if not package.from_supercomputer or len(targets) != 1 or not targets[0]['control_id']:
        return
    target = targets[0]
    sid, control = target['sample_id'], target['control_id']
    pair = package.pair(sid)
    if target['reference'] != 'hg38_noalt':
        return
    from .sample_library import catalog

    raw = pair['target']
    sheet = catalog(package.root).get('samples', {}).get(sid, {})
    if sheet.get('batch') != value(raw, 'batch') or sheet.get('role', 'target') != 'target':
        sheet = {}
    context = {**sheet, **read_experiment(package, sid)}
    name = mark(value(context, 'target') or value(raw, 'target') or value(raw, 'biological_target'))
    if not name:
        return
    package_profile(package)  # also verifies SSH identity and the task directory
    source = package.supercomputer
    if source.get('storage') != 'remote':
        raise ValueError('需要同步保留在超算上的交付版本。')
    processing = source.get('processing', {})
    if processing.get('blacklist_applied') or any(
        value(item, 'blacklist_applied').casefold() in ('true', 'yes', '1')
        for item in package.manifest.values()
    ):
        raise ValueError('该交付已有黑名单过滤记录，不能用作未过滤对照。请选择原始配对交付。')
    info = {k: value(context, k) or value(raw, k) for k in DESIGN_FIELDS}
    info.update(
        sample_id=sid,
        package_id=package.id,
        target=name,
        control=control,
        control_batch=value(pair['igg'], 'batch'),
        first_pass_run=source.get('first_pass_run', ''),
        folder=source.get('folder', ''),
        digest=source['digest'],
        job_id=source.get('first_pass_job_id', ''),
        version_of=source.get('version_of', ''),
        duplicate_mode=processing.get('duplicate_mode') or 'original',
    )
    qc = package.table('qc.tsv')
    for role, lib in pair.items():
        key = lib['sample_id']
        if value(lib, 'layout') != 'paired-end' or not {'bam', 'bai'} <= set(package.retained_kinds(key)):
            raise ValueError('需要目标和 IgG 各自的双端 BAM 及索引。')
        counts = [int(r['effective_fragments']) for r in qc if r['sample_id'] == key]
        if len(counts) != 1 or counts[0] <= 0:
            raise ValueError('缺少有效片段统计。')
        info[role + '_fragments'] = counts[0]
        info[role + '_spike'] = processing.get('libraries', {}).get(key, {}).get('spikein_fragments') or ''
    return info


def inventory(root, read_experiment):
    items, errors = {}, []
    for pid in package_ids(root):
        try:
            record = record_for(ResultPackage(root, pid), read_experiment)
            if record:
                items[pid] = record
        except (ValueError, OSError, TypeError, KeyError) as exc:
            errors.append(f'{pid} · {exc}')
    return items, errors


def options(root, read_experiment):
    items, errors = inventory(root, read_experiment)
    fields = (
        'sample_id',
        'package_id',
        'target',
        'control',
        'control_batch',
        'job_id',
        'duplicate_mode',
        'version_of',
        *DESIGN_FIELDS,
        *SPIKE_FIELDS,
    )
    return dict(
        samples=[dict(**{k: r[k] for k in fields}, revision=digest(r)) for r in items.values()],
        errors=errors,
        marks=MARKS,
        workflow=WORKFLOW,
    )


def selection(root, entries, read_experiment):
    if not isinstance(entries, list):
        raise ValueError('请从配对交付中选择样本。')
    items, _ = inventory(root, read_experiment)
    samples = []
    for entry in entries:
        if (
            not isinstance(entry, dict)
            or set(entry) != set(INPUT_FIELDS)
            or not isinstance(entry['package_id'], str)
        ):
            raise ValueError('请选择配对交付并核对分组和外标。')
        record = items.get(entry['package_id'])
        if not record or digest(record) != entry['revision']:
            raise ValueError('交付、配对或实验登记已变化，请重新核对。')
        if record['batch'] and record['batch'] != entry['batch']:
            raise ValueError('批次与已核对的交付不符。')
        for key in SPIKE_FIELDS:
            if record[key] and record[key] != entry[key]:
                raise ValueError('外标片段数与所选版本的实算记录不一致，请核对交付版本。')
        samples.append({**record, **entry, 'confirmed': 'yes'})
    formula = check_samples(samples)
    samples.sort(key=lambda row: (row['side'], row['sample_id']))
    return samples, formula


def preview(root, entries, read_experiment):
    samples, formula = selection(root, entries, read_experiment)
    target = samples[0]['target']
    return dict(
        formula=formula,
        target=target,
        groups=[samples[0]['group'], samples[-1]['group']],
        modes=MARKS[target],
        revision=digest([samples, formula, method(target)]),
        samples=len(samples),
        tracks=8 * len(samples),
        peak_calls=2 * len(MARKS[target]) * len(samples),
    )


@lru_cache(maxsize=2)
def _reference(path, mtime, size, sha):
    if not 0 < size <= 20 * 1024 * 1024:
        raise ValueError('参考文件大小异常，请重新安装配对分析组件。')
    data = path.read_bytes()
    if hashlib.sha256(gzip.decompress(data)).hexdigest() != sha:
        raise ValueError('hg38 黑名单或候选增强子参考版本不匹配。')
    return data


def bundle():
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as archive:
        for name in (
            'slurm_matched.py',
            'matched_design.py',
            'matched_processing.py',
            'matched_downstream.py',
            'differential_design.py',
            'slurm_peak_comparison_worker.py',
            'differential.R',
            'matched_annotation.R',
        ):
            data = (ROOT / 'tools' / name).read_bytes().replace(b'\r\n', b'\n')
            archive.writestr(
                zipfile.ZipInfo('__main__.py' if name == 'slurm_matched.py' else name),
                data,
                compress_type=zipfile.ZIP_DEFLATED,
            )
        for name, sha in REFERENCES.items():
            path = ROOT / 'cuttag_web/references' / (name + '.gz')
            try:
                stat = path.stat()
                data = _reference(path, stat.st_mtime_ns, stat.st_size, sha)
            except OSError as exc:
                raise ValueError('缺少可用的 hg38 黑名单或候选增强子参考，请更新完整程序包。') from exc
            archive.writestr(zipfile.ZipInfo(path.name), data)
    return buf.getvalue()


def plan(root, payload, read_experiment, base):
    if set(payload) != {'mode', 'confirmed', 'samples', 'revision'} or payload['confirmed'] is not True:
        raise ValueError('请先核对分组、配对和外标片段数。')
    samples, formula = selection(root, payload['samples'], read_experiment)
    target = samples[0]['target']
    groups = [samples[0]['group'], samples[-1]['group']]
    settings = method(target)
    if payload['revision'] != digest([samples, formula, settings]):
        raise ValueError('分组或参数已变化，请重新核对后提交。')
    answer = dict(
        **base,
        samples=samples,
        target=target,
        groups=groups,
        formula=formula,
        synthetic=False,
        confirmed=True,
        matched=settings,
        design_digest=digest(samples),
        worker_sha256=hashlib.sha256(bundle()).hexdigest(),
        comparison_label=f'配对 IgG · {groups[1]} 相对 {groups[0]}',
    )
    check_plan(answer)
    return answer


def checked_tables(plan, receipt, job_id):
    """Verify axes before trusting any published numbers or file names."""
    from tools.matched_design import HG38

    check_plan(plan)
    samples = plan['samples']
    s, files = receipt['summary'], receipt['files']
    modes = plan['matched']['peak_modes']
    if (
        s['job_id'] != job_id
        or s['analysis'] != 'differential'
        or s['schema'] != 4
        or s['synthetic'] is not False
        or s.get('public_study')
        or s['design'] != digest(samples)
        or any(s[k] != plan[k] for k in ('target', 'groups', 'matched', 'worker_sha256', 'formula'))
        or s['sample_ids'] != [r['sample_id'] for r in samples]
        or set(s['modes']) != set(modes)
        or len(s['libraries']) != len(samples)
        or set(files) != expected_files(samples)
        or any(s['sizes'].get(k) != n for k, n in HG38.items())
        or any(
            not re.fullmatch('[a-zA-Z0-9_.-]+', k) or type(n) is not int or n <= 0
            for k, n in s['sizes'].items()
        )
    ):
        raise ValueError('配对分析的回执、参考、文件或样本与任务不一致。')
    rows = {
        'design.tsv': 1 + len(samples),
        'libraries.tsv': 1 + 2 * len(samples),
        'peak_calls.tsv': 1 + 2 * len(samples) * len(modes),
    }
    calls = {r['bed']: r for r in s['calls']}
    if len(calls) != rows['peak_calls.tsv'] - 1 or len(s['calls']) != len(calls):
        raise ValueError('峰型或分支缺失或重复。')
    retained = []
    for i, (sample, lib) in enumerate(zip(samples, s['libraries'])):
        key = index(i)
        if (
            lib['library'] != key
            or sample['sample_id'] != lib['sample_id']
            or sample['control'] != lib['control']
            or any(
                not re.fullmatch(r'[0-9a-f]{64}', lib['inputs'][f])
                for f in ('target', 'igg', 'target_index', 'igg_index', 'reference')
            )
        ):
            raise ValueError('目标与对照文库不匹配。')
        for role in ROLES:
            data = lib[role]
            if (
                data['input'] != sample[role + '_fragments']
                or data['spike'] != sample[role + '_spike']
                or data['scale'] != 10000 / data['spike']
                or type(data['retained']) is not int
                or not 0 < data['retained'] <= data['input']
                or data['excluded'] != data['input'] - data['retained']
            ):
                raise ValueError('过滤前后片段数或外标缩放因子不符。')
        retained.append(lib['target']['retained'])
        for branch in BRANCHES:
            for mode in modes:
                base = f'{branch}.{key}.{mode}'
                call = calls.get(base + '.bed', {})
                if (
                    call.get('branch') != branch
                    or call['mode'] != mode
                    or call['library'] != key
                    or call['sample_id'] != sample['sample_id']
                    or call['control'] != sample['control']
                    or call['qvalue'] != 0.05
                    or call['broad_cutoff'] != (0.1 if mode == 'broad' else None)
                    or not re.fullmatch(r'3\.[\d.]+', call['macs3'])
                    or type(call['peaks']) is not int
                    or call['peaks'] < int(branch == 'filtered')
                ):
                    raise ValueError('找峰记录与配对、峰型或阈值不符。')
                rows[base + '.bed'] = call['peaks']
                rows[base + '.annotation.tsv'] = call['peaks'] + 1
    fingerprints = [x['inputs']['target'] for x in s['libraries']]
    if len(set(fingerprints)) != len(samples) or set(fingerprints) & {
        x['inputs']['igg'] for x in s['libraries']
    }:
        raise ValueError('目标 BAM 重复或误作 IgG。')
    for mode in modes:
        result = s['modes'][mode]
        n, sides = result['consensus_peaks'], result['sides']
        labels = {index(i): r['side'] for i, r in enumerate(samples)}
        if (
            type(n) is not int
            or n < 1
            or set(sides) != {'A', 'B', 'background', 'untested'}
            or any(type(c) is not int or c < 0 for c in sides.values())
            or sum(sides.values()) != n
            or result['input_peaks'] != [f'filtered.{key}.{mode}.bed' for key in labels]
            or result['effective_fragments'] != retained
            or len(result['counted_fragments']) != len(samples)
            or any(not 0 <= c <= x for c, x in zip(result['counted_fragments'], retained))
        ):
            raise ValueError('统一峰集、正式计数或差异方向与主分析不符。')
        qc = result.get('replicate_qc', {})
        if (
            qc.get('regions') != n
            or qc.get('counts_sha256') != files[f'{mode}.counts.tsv']['sha256']
            or (len(qc.get('pairs', ())) != len(samples) * (len(samples) - 1) // 2)
        ):
            raise ValueError('重复一致性统计与配对计数矩阵不符。')
        for pair, (a, b) in zip(qc['pairs'], combinations(samples, 2)):
            rho = pair['spearman']
            if (
                pair['samples'] != [a['sample_id'], b['sample_id']]
                or pair['groups'] != [a['group'], b['group']]
                or not 0 <= pair['both'] <= pair['either'] <= n
                or rho is not None
                and not -1.0000001 <= rho <= 1.0000001
            ):
                raise ValueError('重复一致性统计的样本顺序或共同支持峰数不符。')
        rows[f'{mode}.consensus_peaks.bed'] = n
        for name in ('counts', 'normalized_counts', 'diff_peaks', 'union_annotation'):
            rows[f'{mode}.{name}.tsv'] = n + 1
        rows[f'{mode}.size_factors.tsv'] = len(samples) + 1
        rows[f'{mode}.significant_peaks.tsv'] = sides['A'] + sides['B'] + 1
        sources, comparisons = result['motifs']['sources'], result['motifs']['comparisons']
        labels.update(A='A', B='B')
        if set(sources) != set(labels) or set(comparisons) != set(labels):
            raise ValueError('HOMER 前景或背景不完整。')
        for key, side in labels.items():
            test, source = comparisons[key], sources[key]
            expected = f'{mode}.group_{key}.bed' if key in ('A', 'B') else f'filtered.{key}.{mode}.bed'
            if (
                test['foreground'] != key
                or test['background'] != ('B' if side == 'A' else 'A')
                or not 0 <= test['significant'] <= test['tested']
                or test['tested'] <= 0
                or source['bed'] != expected
                or source['usable'] <= 0
                or source['skipped'] < 0
                or not re.fullmatch('[a-f0-9]{64}', source['sha256'])
            ):
                raise ValueError('HOMER 必须逐个用另一组的配对峰并集作背景。')
            total = source['usable'] + source['skipped']
            if rows.setdefault(expected, total) != total:
                raise ValueError('Motif 窗口与样本峰数不符。')
            rows[f'{mode}.motif_{key}.tsv'] = rows[f'{mode}.homer_{key}.tsv'] = test['tested'] + 1
        rows[f'{mode}.motif_windows.tsv'] = sum(x['usable'] for x in sources.values()) + 1
    for bed in {*calls, *(f'{m}.consensus_peaks.bed' for m in modes)}:
        stats = s['annotations'][bed]
        if (
            stats['peaks'] != rows[bed]
            or sum(stats['regions'].values()) != rows[bed]
            or not 0 <= stats['enhancer'] <= rows[bed]
            or not 0 <= stats['mapped'] <= rows[bed]
        ):
            raise ValueError('基因区域和 enhancer 注释行数不符。')
    for name, data in files.items():
        if data['bytes'] <= 0 and rows.get(name) != 0:
            raise ValueError('配对分析缺少非空的输出文件。')
    return rows


def collect(job, receipt, job_id, remote):
    rows = checked_tables(job.plan, receipt, job_id)
    if job.plan.get('publish_delivery'):
        publication = job.check_publication(job_id)
        if publication['archive'] != f'differential_confirmed_{job.plan["run_id"]}.tar':
            raise ValueError('配对任务归档名称错误。')
        receipt['summary']['publication'] = publication
    # Chunk to avoid command length and long single-channel transfers on either SSH implementation.
    files = receipt['files']
    verified = {}
    chunk, size = {}, 0
    for key, data in files.items():
        if chunk and (len(chunk) >= 48 or size + data['bytes'] > 2_000_000_000):
            verified.update(remote.verify_files(chunk))
            chunk, size = {}, 0
        chunk[key] = data
        size += data['bytes']
    verified.update(remote.verify_files(chunk))
    if verified.keys() != files.keys():
        raise ValueError('超算文件校验未完成。')
    keys = list(rows)
    for start in range(0, len(keys), 50):
        names = keys[start : start + 50]
        lines = remote.read_only('wc -l ' + ' '.join(names), timeout=120, error='配对分析结果行数核验失败。')
        table = [line.split() for line in lines.decode('ascii').splitlines()[: len(names)]]
        if table != [[str(rows[x]), x] for x in names]:
            raise ValueError('配对峰、计数或富集表行数与回执不符。')
    return verified
