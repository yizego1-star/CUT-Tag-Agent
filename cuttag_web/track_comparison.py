"""Build a single, local IGV view from independently checked delivery tracks."""
import gzip
import hashlib
import json
import re
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from .result_packages import ResultPackage, chrom_sizes, package_ids, value

ANNOTATIONS = Path(__file__).parent / 'hg38-refseq-select.bed.gz'
ALL_ANNOTATIONS = ANNOTATIONS.with_name('hg38-refseq-all.bed.gz')
ALL_LOCI = ANNOTATIONS.with_name('hg38-refseq-loci.tsv.gz')
MAX_TRACKS = 16
DEFAULT_LOCI = {
    'RARB': 'chr3:25031026-25736457',
    'SOX2': 'chr3:181649968-181792713',
    'POU5F1': 'chr6:31047887-31293801',
}
HG38 = ('hg38', 'hg38_noalt', 'GRCh38')
PEAKS = ('baseline.bed', 'with-igg.bed', 'rerun.bed')


@lru_cache(maxsize=2)
def gene_index(annotation='select'):
    genes = defaultdict(list)
    path = ALL_LOCI if annotation == 'all' else ANNOTATIONS
    with gzip.open(path, 'rt', encoding='ascii') as stream:
        for row in stream:
            chrom, start, end, symbol = row.rstrip().split('\t', 4)[:4]
            genes[symbol.upper()].append((chrom, int(start), int(end)))
    return genes


def locus_for(query, sizes, hg38, annotation='select'):
    """Translate a 1-based display range or a local gene symbol. Never contact a search service."""
    text = query.strip()
    match = re.fullmatch(r'([A-Za-z0-9_.-]+):([0-9,]+)-([0-9,]+)', text)
    if match:
        chrom, left, right = match.groups()
        if not all(re.fullmatch(r'(?:[0-9]+|[0-9]{1,3}(?:,[0-9]{3})+)', n) for n in (left, right)):
            raise ValueError('坐标中的千位分隔符不正确。')
        chrom = chrom if chrom in sizes else 'chr' + chrom
        if chrom not in sizes:
            raise ValueError('所选参考中没有这条染色体，请核对坐标。')
        start, end = int(left.replace(',', '')), int(right.replace(',', ''))
        if not 1 <= start <= end <= sizes[chrom]:
            raise ValueError(f'{chrom} 的坐标范围是 1–{sizes[chrom]:,}，起点不能大于终点。')
    elif hg38 and re.fullmatch(r'[A-Za-z0-9_.-]+', text):
        hits = [item for item in gene_index(annotation).get(text.upper(), []) if item[0] in sizes]
        if not hits:
            if annotation == 'select':
                raise ValueError('RefSeq Select 没有匹配的基因名。可切换到 RefSeq All，或输入染色体坐标。')
            raise ValueError('RefSeq All 没有匹配的基因名，请输入染色体坐标。')
        if len(hits) > 1:
            ranges = '、'.join(f'{c}:{s + 1}-{e}' for c, s, e in hits[:4])
            raise ValueError(f'该基因有多个位置，请按坐标选择。{ranges}')
        chrom, start0, end0 = hits[0]
        if end0 > sizes[chrom]:
            raise ValueError('基因位置超出了当前参考，请核对参考基因组。')
        flank = max(5000, (end0 - start0) // 4)
        start, end = max(1, start0 + 1 - flank), min(sizes[chrom], end0 + flank)
    else:
        raise ValueError('请输入基因名或起止坐标，如 chr3:25031026-25736457。' if hg38 else
                         '请输入当前参考上的起止坐标，如 染色体:起点-终点。')
    return f'{chrom}:{start}-{end}'


def peak_rule(package, sample, filename):
    """Report only the parameters of this BED, including older cached packages."""
    row = package.files(sample).get(filename, {})
    keys = ('peak_mode', 'qvalue', 'broad_cutoff', 'tool_version', 'blacklist_applied')
    rule = {k: value(row, k) for k in keys if value(row, k)}
    if package.from_supercomputer:
        rule.update(caller='MACS3', input='BAMPE')
    rule['control'] = value(row, 'control_id')
    return rule


def describe_view(package, view):
    if not view:
        return
    for track in view['tracks']:
        path = track['url'].split('/')
        if len(path) < 4 or path[-1] not in PEAKS or track['format'] != 'bed':
            continue
        if (path[-3],) in package.samples and path[-4] == package.id:
            track['rule'] = peak_rule(package, path[-3], path[-1])


def _entries(app, package, sheet):
    for target in package.targets():
        sid, ref = target['sample_id'], target['reference']
        view = package.inspect(sid).get('view')
        if not view:
            continue
        # A two-sample cached view can also contain the *other* sample's tracks.
        prefix = f'/api/result-packages/{package.id}/{sid}/files/'
        verified = {track['url'] for track in view['tracks']}
        files = package.files(sid)
        sizes = chrom_sizes(package.asset(sid, 'reference.chrom.sizes')[0])
        fingerprint = hashlib.sha256(json.dumps([ref, sizes], sort_keys=True).encode()).hexdigest()
        hg38 = ref in HG38 and sizes.get('chr1') == 248956422 and sizes.get('chr3') == 198295559
        peaks = {name: peak_rule(package, sid, name) for name in PEAKS[:2]
                 if prefix + name in verified and name in files}
        for role, source in package.pair(sid).items():
            alias = role + '.bw'
            if prefix + alias not in verified or alias not in files:
                continue
            row = files[alias]
            sample = source['sample_id']
            profile = sheet.get(sample, {})
            if value(source, 'batch') and profile.get('batch') != source['batch']:
                profile = {}
            target_name = (profile.get('target') or value(source, 'target') or value(source, 'biological_target'))
            if role == 'target':
                context, _ = app.sample_context_source(sample, package)
                target_name = context.read()['values'].get('target') or target_name
            else:
                target_name = 'IgG'
            identifier = f'{package.id}/{sid}/{role}'
            meta = dict(
                id=identifier, sample=sample, role=role, owner=sid, package=package.id,
                target=target_name, batch=value(source, 'batch') or profile.get('batch', ''),
                label=profile.get('alias', ''), reference=ref, fingerprint=fingerprint, hg38=hg38,
                remote=bool(package.remote_index), comparison=len(package.targets()) > 1,
                job=package.supercomputer.get('first_pass_job_id', ''),
                synthetic=package.id == 'synthetic-demo' or value(source, 'notes') == '合成演示',
                normalization=value(row, 'normalization'), bin_bp=value(row, 'bin_bp'),
                duplicate_mode=value(row, 'duplicate_mode'), scope=value(row, 'scope'),
                locus=next(iter(view.get('loci', [])), ''), peaks=peaks if role == 'target' else {},
            )
            yield meta, sizes, prefix


def _matched_tracks(record):
    from tools.matched_design import BRANCHES, ROLES, SCALES, WORKFLOW

    s = record['summary']
    if s.get('matched', {}).get('version') != WORKFLOW:
        return
    ref, sizes = s['matched']['reference'], s['sizes']
    fingerprint = hashlib.sha256(json.dumps([ref, sizes], sort_keys=True).encode()).hexdigest()
    run = record['run_id']
    prefix = f'/api/differential/{run}/'
    calls = {c['bed']: c for c in s['calls']}
    for row, lib in zip(record['samples'], s['libraries']):
        for branch in BRANCHES:
            shown = '已过滤' if branch == 'filtered' else '未过滤'
            base = f"{branch}.{lib['library']}"
            for role in ROLES:
                sid = row['control'] if role == 'igg' else row['sample_id']
                for scale in SCALES:
                    signal = f'{base}.{role}.{scale}.bw'
                    for mode in s['matched']['peak_modes'] if role == 'target' else ('',):
                        peaks, names = {}, {}
                        if mode:
                            file = f'{base}.{mode}.bed'
                            call = calls[file]
                            peaks['with-igg.bed'] = dict(caller='MACS3', input='BAMPE', peak_mode=mode,
                                qvalue=call['qvalue'], broad_cutoff=call['broad_cutoff'],
                                tool_version=call['macs3'], control=row['control'], blacklist_applied=branch == 'filtered')
                            names['with-igg.bed'] = file
                        if not {signal, 'reference.chrom.sizes', *names.values()} <= set(record['files']):
                            raise ValueError('配对分析的轨道文件不完整。')
                        meta = dict(id=f'{run}/{signal}/{mode or "control"}', signal_file=signal, peak_files=names,
                            sample=f'{sid} · {shown} {scale}', role=role, owner=row['sample_id'], package=run,
                            target=row['target'] if mode else 'IgG', batch=row['batch'] if mode else row['control_batch'],
                            label=sid, reference=ref, fingerprint=fingerprint, hg38=True, remote=True,
                            comparison=False, job=s['job_id'], synthetic=False, normalization=scale,
                            bin_bp='25', duplicate_mode=row.get('duplicate_mode', ''), scope='whole_genome',
                            locus='', peaks=peaks, matched_branch=shown, matched_mode=mode,
                            study_group=row['group'], study_order=lib['library'], study_branch=branch)
                        yield meta, sizes, prefix


def _inventory(app, selected=None):
    from .sample_library import catalog
    sheet = catalog(app.root).get('samples', {})
    items, errors = {}, []
    for pid in package_ids(app.root):
        if selected is not None and pid not in selected:
            continue
        try:
            package = ResultPackage(app.root, pid)
            for entry in _entries(app, package, sheet):
                items[entry[0]['id']] = entry
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f'{pid} · {exc}')
    from . import differential
    for record in differential.results(app.root):
        run = record['run_id']
        if selected is not None and run not in selected:
            continue
        try:
            for entry in _matched_tracks(record):
                items[entry[0]['id']] = entry
        except (OSError, ValueError, KeyError, TypeError) as exc:
            errors.append(f'{run} · {exc}')
    return items, errors


def catalog_tracks(app):
    items, errors = _inventory(app)
    tracks = [entry[0] for entry in items.values()]
    tracks.sort(key=lambda x: (x['role'] == 'igg', x['sample'], x['comparison'], -int(x['job'] or 0), x['package']))
    return dict(tracks=tracks, errors=errors, presets=DEFAULT_LOCI, limit=MAX_TRACKS)


def comparison(app, payload):
    if (not isinstance(payload, dict) or set(payload) - {'annotation'} != {'ids', 'locus', 'peaks', 'scale', 'genes'}
            or payload.get('annotation', 'select') not in ('all', 'select')
            or not isinstance(payload['ids'], list) or not 2 <= len(payload['ids']) <= MAX_TRACKS
            or not all(isinstance(s, str) and 0 < len(s) <= 255 for s in payload['ids'])
            or len(set(payload['ids'])) != len(payload['ids'])
            or not isinstance(payload['locus'], str) or len(payload['locus']) > 128
            or payload['peaks'] not in ('none', 'baseline', 'controlled', 'both', 'auto')
            or payload['scale'] not in ('matched', 'target', 'independent') or type(payload['genes']) is not bool):
        raise ValueError(f'请选择 2–{MAX_TRACKS} 条不同的轨道，并核对显示选项。')
    ids = payload['ids']
    inventory, errors = _inventory(app, {s.split('/')[0] for s in ids})
    if any(key not in inventory for key in ids):
        raise ValueError('轨道已变化或未通过核验，请刷新列表后重新选择。' + ' '.join(errors[:2]))
    selected = [inventory[key] for key in ids]
    first, sizes, prefix = selected[0]
    if any(row['reference'] != first['reference'] or other != sizes for row, other, _ in selected):
        raise ValueError('参考基因组或染色体长度不同，无法对齐。请改选相同参考的轨道。')
    locus = locus_for(payload['locus'], sizes, first['hg38'], payload.get('annotation', 'select'))
    reference = dict(id=first['reference'], name=first['reference'], format='chromsizes',
                     url=prefix + 'reference.chrom.sizes')
    groups, tracks, warnings = {}, [], []
    for index, (row, _, base) in enumerate(selected):
        norm, bins = row['normalization'], row['bin_bp']
        key = (norm, bins, row['scope'], row['duplicate_mode'])
        if payload['scale'] == 'target':
            key += (row['target'].casefold() or row['id'],)
        if not norm or not bins or not row['scope'] or payload['scale'] == 'independent':
            key += (row['id'],)
        group = groups.setdefault(key, f'Y{len(groups) + 1}')
        tracks.append(dict(name=row['sample'], format='bigwig', url=base + row.get('signal_file', row['role'] + '.bw'),
                           autoscaleGroup=group, index=index, normalization=norm, bin_bp=bins))
        if row['role'] != 'target' or payload['peaks'] == 'none':
            continue
        names = dict(baseline=['baseline.bed'], controlled=['with-igg.bed'], both=list(PEAKS[:2]),
                     auto=['with-igg.bed' if 'with-igg.bed' in row['peaks'] else 'baseline.bed'])
        for filename in names[payload['peaks']]:
            if filename not in row['peaks']:
                label = '带 IgG' if filename == 'with-igg.bed' else '无 IgG'
                warnings.append(f"{row['sample']} 没有已核验的{label}峰表。")
                continue
            tracks.append(dict(name='带 IgG' if filename == 'with-igg.bed' else '无 IgG', format='bed',
                               url=base + row.get('peak_files', {}).get(filename, filename),
                               index=index, rule=row['peaks'][filename]))
    if len(groups) > 1 and payload['scale'] != 'independent':
        warnings.append('纵轴分组不同。只在同一纵轴组内比较峰高。')
    if any(t.get('normalization') == 'Spike-in' for t in tracks):
        warnings.append('请先核对外标加入阶段、用量和样本可比性。')
    return dict(reference=reference, loci=[locus], tracks=tracks, warnings=warnings,
                synthetic=any(row['synthetic'] for row, _, _ in selected),
                genes=bool(payload['genes'] and first['hg38']))
