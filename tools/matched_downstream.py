"""Paired study statistics, reciprocal motif tests and lossless annotation joins."""

import csv
import math
import os
import shutil
from collections import Counter
from itertools import combinations, groupby, zip_longest

if __package__:
    from .matched_design import index
    from .slurm_peak_comparison_worker import count_matrix, sha256
else:
    from matched_design import index
    from slurm_peak_comparison_worker import count_matrix, sha256


def write(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(header.split())
        writer.writerows(rows)


def rows(path):
    with path.open(encoding='utf-8-sig') as stream:
        yield from csv.DictReader(stream, delimiter='\t', quoting=csv.QUOTE_NONE)


def matrix_check(folder, ids, n):
    factors = list(rows(folder / 'size_factors.tsv'))
    sf = [float(r['size_factor']) for r in factors]
    if [r['sample_id'] for r in factors] != ids or any(not math.isfinite(x) or x <= 0 for x in sf):
        raise ValueError('DESeq2 样本顺序或缩放因子无效。')
    count = 0
    for count, (raw, norm) in enumerate(
        zip_longest(rows(folder / 'counts.tsv'), rows(folder / 'normalized_counts.tsv')), 1
    ):
        if (
            not raw
            or not norm
            or list(raw) != ['peak_id', *ids]
            or list(norm) != list(raw)
            or raw['peak_id'] != norm['peak_id']
            or any(not math.isclose(int(raw[s]) / f, float(norm[s]), rel_tol=1e-8) for s, f in zip(ids, sf))
        ):
            raise ValueError('归一化计数与原始片段数和 DESeq2 缩放因子不符。')
    if count != n:
        raise ValueError('归一化计数行数与统一峰数不符。')


def replicate_support(run, folder, scratch, samples, inputs, n):
    """Quantify agreement on the actual matched, filtered peak set used in the fit."""
    from scipy.stats import spearmanr

    counts = folder / 'counts.tsv'
    union = folder / 'consensus_peaks.bed'
    columns = {s['sample_id']: [] for s in samples}
    peaks = set()
    for row in rows(counts):
        peaks.add(row['peak_id'])
        for sid, column in columns.items():
            column.append(int(row[sid]))
    covered = {}
    for i, (sid, bed) in enumerate(zip(columns, inputs)):
        support = scratch / f'support-{index(i)}.bed'
        run(['bedtools', 'intersect', '-a', union, '-b', bed, '-u'], support)
        with support.open() as hit_rows:
            covered[sid] = {line.split()[3] for line in hit_rows}
    if len(peaks) != n or set.union(*covered.values()) != peaks:
        raise ValueError('单样本过滤后配对峰未能覆盖计数矩阵的统一峰集。')
    pairs = []
    for a, b in combinations(samples, 2):
        x, y = a['sample_id'], b['sample_id']
        correlation = float(spearmanr(columns[x], columns[y])[0])
        pairs.append(
            dict(
                samples=[x, y],
                groups=[a['group'], b['group']],
                spearman=correlation if math.isfinite(correlation) else None,
                both=len(covered[x] & covered[y]),
                either=len(covered[x] | covered[y]),
            )
        )
    return dict(pairs=pairs, regions=n, counts_sha256=sha256(counts))


def statistics(run, out, tmp, mode, samples, bams, libraries, rscript, env):
    work = tmp / mode
    results = work / 'results'
    scratch = work / 'tmp'
    for p in (results, scratch):
        p.mkdir(parents=True)
    shutil.copyfile(out / 'design.tsv', results / 'design.tsv')
    inputs = [out / f'filtered.{index(i)}.{mode}.bed' for i in range(len(samples))]
    design = [dict(s, effective_fragments=r['target']['retained']) for s, r in zip(samples, libraries)]
    n, totals, counted, assigned, version = count_matrix(work, scratch, results, design, bams, inputs, run)
    qc = replicate_support(run, results, scratch, samples, inputs, n)
    run([rscript, '--vanilla', tmp / 'differential.R', 'peaks'], cwd=work, env=env)
    matrix_check(results, [s['sample_id'] for s in samples], n)
    for key in ('counts.tsv', 'normalized_counts.tsv', 'size_factors.tsv', 'consensus_peaks.bed'):
        (results / key).replace(out / f'{mode}.{key}')
    return dict(
        consensus_peaks=n,
        replicate_qc=qc,
        effective_fragments=totals,
        counted_fragments=counted,
        assignment=assigned,
        feature_counts=version,
        input_peaks=[p.name for p in inputs],
    )


def group_union(run, out, tmp, samples, side, mode):
    parts = tmp / f'{mode}.{side}.bed'
    with parts.open('wb') as f:
        for i, s in enumerate(samples):
            if s['side'] == side:
                with (out / f'filtered.{index(i)}.{mode}.bed').open('rb') as part:
                    shutil.copyfileobj(part, f)
    sorted_bed, merged = parts.with_suffix('.sorted'), parts.with_suffix('.merged')
    run(['bedtools', 'sort', '-i', parts], sorted_bed)
    run(['bedtools', 'merge', '-i', sorted_bed], merged)
    bed = out / f'{mode}.group_{side}.bed'
    with bed.open('w') as dst, merged.open() as src:
        for n, row in enumerate(src, 1):
            dst.write(f'{row.strip()}\t{side}_{n:07d}\n')
    return bed


def motif_sequences(bed, path, fasta, label, windows):
    accepted = skipped = 0
    with bed.open() as src, path.open('w') as dst:
        for line in src:
            chrom, a, b, pid = line.split()
            start = (int(a) + int(b)) // 2 - 100
            end = start + 200
            seq = fasta.fetch(chrom, start, end).upper() if start >= 0 else ''
            if len(seq) != 200 or set(seq) - set('ACGT'):
                skipped += 1
                continue
            dst.write(f'>{pid}\n{seq}\n')
            windows.write(f'{label}\t{pid}\t{chrom}\t{start}\t{end}\n')
            accepted += 1
    return dict(bed=bed.name, usable=accepted, skipped=skipped, sha256=sha256(path))


def reciprocal(run, out, tmp, mode, samples, fasta):
    # A and B are independent group unions, not sets selected by DESeq2 significance.
    beds = {side: group_union(run, out, tmp, samples, side, mode) for side in ('A', 'B')}
    sides = {'A': 'A', 'B': 'B'}
    for i, sample in enumerate(samples):
        label = index(i)
        beds[label] = out / f'filtered.{label}.{mode}.bed'
        sides[label] = sample['side']
    scratch = tmp / mode
    fastas = {key: scratch / f'{key}.fa' for key in beds}
    with (out / f'{mode}.motif_windows.tsv').open('w') as windows:
        windows.write('source\tpeak_id\tchrom\tstart\tend\n')
        sources = {k: motif_sequences(bed, fastas[k], fasta, k, windows) for k, bed in beds.items()}
    results = {}
    for key, side in sides.items():
        back = 'B' if side == 'A' else 'A'
        fg, bg = sources[key], sources[back]
        if not fg['usable'] or not bg['usable']:
            raise ValueError(f'{mode} {key} 与 {back} 组缺少可用于互作背景的完整 200 bp 窗口。')
        folder = scratch / ('homer_' + key)
        run(
            [
                'findMotifs.pl',
                fastas[key],
                'fasta',
                folder,
                '-fasta',
                fastas[back],
                '-nomotif',
                '-nogo',
                '-p',
                min(6, int(os.environ['SLURM_CPUS_PER_TASK'])),
            ]
        )
        # Confirm what HOMER recorded, including the precise opposite-group FASTA.
        params = folder / 'motifFindingParameters.txt'
        if not params.is_file() or not params.read_text(encoding='utf-8').startswith(
            f'cmd = {fastas[key]} fasta {folder} -fasta {fastas[back]} '
        ):
            raise ValueError('HOMER 未确认本次前景和另一组的背景文件，请检查版本及运行日志。')
        raw = out / f'{mode}.homer_{key}.tsv'
        if not (folder / 'knownResults.txt').is_file():
            raise ValueError('HOMER 未生成已知 Motif 表，请核对 Perl 兼容性及已知 Motif 库。')
        shutil.copyfile(folder / 'knownResults.txt', raw)
        records = []
        with raw.open(encoding='utf-8-sig') as src:
            reader = csv.reader(src, delimiter='\t', quoting=csv.QUOTE_NONE)
            header = next(reader)
            if len(header) < 9 or header[0] != 'Motif Name' or 'q-value' not in header[4].lower():
                raise ValueError('HOMER 原始结果表头不匹配。')
            for row in reader:
                if len(row) < 9 or not row[0] or not all(0 <= float(row[j]) <= 1 for j in (2, 4)):
                    raise ValueError('HOMER 检验表数值异常。')
                records.append([row[0], row[2], row[4], row[6], row[8], key, back])
        if not records:
            raise ValueError('HOMER 没有返回已检查的 Motif。')
        write(
            out / f'{mode}.motif_{key}.tsv',
            'motif pvalue fdr target_percent background_percent foreground background',
            records,
        )
        results[key] = dict(
            foreground=key,
            background=back,
            tested=len(records),
            significant=sum(float(row[2]) < 0.05 for row in records),
        )
    return dict(sources=sources, comparisons=results)


def hits(path):
    with path.open() as stream:
        for key, lines in groupby((line.rstrip().split('\t') for line in stream), key=lambda x: x[3]):
            records = [r for r in lines if r[4] != '.']
            yield key, sorted({r[8] for r in records}), sorted({r[7] for r in records})


def map_regions(run, tmp, bed, annotation, result):
    """Keep enhancer evidence independent of the mutually exclusive gene-region label."""
    overlap = tmp / 'overlap.tsv'
    run(['bedtools', 'intersect', '-a', bed, '-b', tmp / 'hg38-encode3-els.bed', '-loj'], overlap)
    count = enhancers = mapped = 0
    regions = Counter()
    with bed.open() as src, result.open('w') as dst:
        dst.write(
            'peak_id\tchrom\tstart\tend\tregion\tnearest_gene_id\tnearest_gene\tdistance_to_tss\t'
            'enhancer\tenhancer_class\tccre_ids\n'
        )
        joined = zip_longest(src, rows(annotation), hits(overlap))
        for line, row, match in joined:
            if not line or not row or not match:
                raise ValueError('峰与注释行数不符。')
            chrom, a, b, key = line.split()
            if match[0] != key or row['peak_id'] != key or not row['region']:
                raise ValueError('峰与基因或候选增强子对应关系不符。')
            if row['distance_to_tss'] != 'NA':
                int(row['distance_to_tss'])
                mapped += 1
            fields = [row[k] for k in ('region', 'nearest_gene_id', 'nearest_gene', 'distance_to_tss')]
            classes, ids = match[1:]
            if set(classes) - {'pELS', 'dELS'} or bool(classes) != bool(ids):
                raise ValueError('候选增强子标记异常。')
            regions[row['region'].partition(' (')[0]] += 1
            enhancers += bool(ids)
            count += 1
            dst.write(
                '\t'.join(
                    [
                        key,
                        chrom,
                        a,
                        b,
                        *fields,
                        'yes' if ids else 'no',
                        ','.join(classes) or '.',
                        ','.join(ids) or '.',
                    ]
                )
                + '\n'
            )
    overlap.unlink()
    return dict(peaks=count, mapped=mapped, enhancer=enhancers, regions=dict(regions))


def annotate(run, project, source, out, tmp, modes, calls):
    """Use the established GENCODE TxDb and gene names in the isolated annotation environment."""
    script = project / 'software/envs/annotation/bin/Rscript'
    database = project / 'reference/gencode44.txdb.sqlite'
    symbols = source / 'reference/gene_symbols.tsv'
    beds = {c['bed']: c['bed'][:-4] + '.annotation.tsv' for c in calls}
    beds.update({f'{m}.consensus_peaks.bed': f'{m}.union_annotation.tsv' for m in modes})
    todo = [(out / k, tmp / (v + '.raw')) for k, v in beds.items() if (out / k).stat().st_size]
    write(tmp / 'beds.tsv', 'bed output', todo)
    # SQLite may use temporary files. Never allow a write next to the reference.
    shutil.copyfile(database, tmp / 'annotation.sqlite')
    env = dict(
        os.environ,
        R_LIBS_USER=str(project / 'software/Rlibs'),
        PATH=f'{script.parent}:{os.environ["PATH"]}',
        SQLITE_TMPDIR=str(tmp),
    )
    env.pop('R_HOME', None)
    env.pop('R_BIOC_VERSION', None)
    run(
        [
            script,
            '--vanilla',
            tmp / 'matched_annotation.R',
            tmp / 'annotation.sqlite',
            symbols,
            tmp / 'beds.tsv',
        ],
        env=env,
    )
    metrics = {}
    for bed, name in beds.items():
        raw = tmp / (name + '.raw')
        if not (out / bed).stat().st_size:
            raw.touch()
        metrics[bed] = map_regions(run, tmp, out / bed, raw, out / name)
    return metrics


def differential_table(out, tmp, mode, n):
    header = (
        'peak_id\tchrom\tstart\tend\tnearest_gene\tdistance_to_tss\tregion\tenhancer\t'
        'baseMean\tlog2FC\tlfcSE\tpvalue\tfdr\tside\n'
    )
    sides = dict(A=0, B=0, background=0, untested=0)
    first = []
    with (
        (out / f'{mode}.diff_peaks.tsv').open('w') as all_rows,
        (out / f'{mode}.significant_peaks.tsv').open('w') as significant,
    ):
        for stream in (all_rows, significant):
            stream.write(header)
        for row, anno in zip_longest(
            rows(tmp / mode / 'results/diff_peaks.tsv'), rows(out / f'{mode}.union_annotation.tsv')
        ):
            if not row or not anno or row['peak_id'] != anno['peak_id']:
                raise ValueError('差异峰与统一峰的注释编号不一致。')
            side = 'untested'
            if row['fdr'] != 'NA':
                fdr, change = float(row['fdr']), float(row['log2FC'])
                if not 0 <= fdr <= 1 or not math.isfinite(change) or not 0 <= float(row['pvalue']) <= 1:
                    raise ValueError('差异峰统计值异常。')
                side = ('B' if change > 0 else 'A') if fdr < 0.05 else 'background'
            sides[side] += 1
            values = [anno[k] for k in header.strip().split('\t')[:8]]
            values.extend(row[k] for k in ('baseMean', 'log2FC', 'lfcSE', 'pvalue', 'fdr'))
            line = '\t'.join([*values, side]) + '\n'
            all_rows.write(line)
            if side in ('A', 'B'):
                significant.write(line)
                first.append(dict(peak_id=row['peak_id'], gene=anno['nearest_gene'], log2FC=change, fdr=fdr))
                first = sorted(first, key=lambda p: p['fdr'])[:5]
    if sum(sides.values()) != n:
        raise ValueError('差异峰行数与统一峰数不一致。')
    return dict(sides=sides, preview=first)
