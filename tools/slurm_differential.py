"""Multi-sample analysis in a private Slurm task. Submitted as a Python zipapp."""

import csv
import json
import math
import os
import random
import re
import subprocess
import sys
import zipfile
from itertools import zip_longest
from pathlib import Path

from slurm_peak_comparison_worker import count_matrix, historical_sample, sha256, source_file, delivery_files
from differential_design import digest, validate

JOB = Path.cwd()
OUT = JOB / 'results'
TMP = JOB / 'tmp'


def write(name, header, rows):
    with (OUT / name).open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(header)
        writer.writerows(rows)


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE)


def tss_file(source):
    symbols = {row['gene_id']: row['gene_symbol'] for row in rows(source / 'reference/gene_symbols.tsv')}
    points = set()
    with (source / 'reference/genes.bed').open() as stream:
        for line in stream:
            chrom, start, end, gene, _, strand = line.split()[:6]
            pos = int(start) if strand == '+' else int(end) - 1
            if gene in symbols:
                points.add((chrom, pos, gene, symbols[gene]))
    with (TMP / 'tss.bed').open('w') as stream:
        for chrom, pos, gene, symbol in sorted(points):
            stream.write(f'{chrom}\t{pos}\t{pos + 1}\t{gene}\t{symbol}\n')
    return sorted(points)


def synthetic_inputs(samples, points, fasta, sizes):
    """Four reproducible artificial libraries at human reference loci, with known directions."""
    import pysam

    rng = random.Random(812)
    with (TMP / 'go.gmt').open() as src:
        annotated = set(g for line in src for g in line.rstrip().split('\t')[2:])
    candidates = []
    last = {}
    for chrom, pos, gene, symbol in points:
        if symbol not in annotated or not re.fullmatch('chr[0-9]+', chrom) or pos - last.get(chrom, 0) < 5000:
            continue
        candidates.append((chrom, pos))
        last[chrom] = pos
    loci = sorted(rng.sample(candidates, 360))
    expected = []
    files = []
    header = {
        'HD': {'VN': '1.6'},
        'SQ': [{'SN': c, 'LN': n} for c, n in zip(fasta.references, fasta.lengths)],
    }
    for sample in samples:
        sid = sample['sample_id']
        bam = TMP / f'{sid}.bam'
        values = []
        with pysam.AlignmentFile(str(bam), 'wb', header=header) as stream:
            for i, (chrom, pos) in enumerate(loci):
                high = (i % 6 == 0 and sample['side'] == 'A') or (i % 6 == 1 and sample['side'] == 'B')
                n = max(1, round((18 + i % 27) * (7 if high else 1) * rng.lognormvariate(0, 0.19)))
                values.append(n)
                tid = stream.get_tid(chrom)
                for k in range(n):
                    left = pos - 70 + rng.randrange(-50, 50)
                    for flag, start, mate, tlen in ((99, left, left + 80, 130), (147, left + 80, left, -130)):
                        read = pysam.AlignedSegment()
                        read.query_name = f'synthetic_{i}_{k}'
                        read.reference_id = read.next_reference_id = tid
                        read.flag = flag
                        read.reference_start, read.next_reference_start, read.template_length = (
                            start,
                            mate,
                            tlen,
                        )
                        read.mapping_quality = 60
                        read.cigarstring = '50M'
                        read.query_sequence = 'N' * 50
                        stream.write(read)
        history = TMP / 'simulated' / sid
        (history / 'bam').mkdir(parents=True)
        sorted_bam = history / 'bam' / f'{sid}.hg38.filtered.bam'
        pysam.sort('-T', str(TMP / sid) + '-sort', '-o', str(sorted_bam), str(bam))
        pysam.index(str(sorted_bam))
        sample.update(history=str(history), bam_bytes=sorted_bam.stat().st_size)
        files.append(historical_sample(sample, sizes, TMP, count_only=True))
        expected.append(values)
    return files, list(zip(*expected))


def regions(fasta):
    sets = {'A': [], 'B': [], 'background': []}
    sides = {'A': 0, 'B': 0, 'background': 0, 'untested': 0}
    preview = {'A': [], 'B': []}
    missing = 0
    (OUT / 'diff_peaks.tsv').rename(TMP / 'stats.tsv')
    with (
        (TMP / 'nearest.tsv').open() as annotations,
        (OUT / 'peak_genes.tsv').open('w') as out,
        (OUT / 'diff_peaks.tsv').open('w') as full,
        (OUT / 'significant_peaks.tsv').open('w') as sig,
    ):
        out.write('peak_id\tchrom\tstart\tend\tgene_id\tsymbol\tdistance\tside\n')
        cols = 'peak_id\tchrom\tstart\tend\tsymbol\tside\tbaseMean\tlog2FC\tlfcSE\tpvalue\tfdr\n'
        full.write(cols)
        sig.write(cols)
        for annotation, row in zip_longest(annotations, rows(TMP / 'stats.tsv')):
            chrom, start, end, pid, _, _, _, gene, symbol, dist = annotation.rstrip().split('\t')
            if pid != row['peak_id']:
                raise ValueError('差异表和统一峰顺序不符')
            side = 'untested'
            if row['fdr'] != 'NA':
                fdr = float(row['fdr'])
                change = float(row['log2FC'])
                if not 0 <= fdr <= 1 or not math.isfinite(change) or not 0 <= float(row['pvalue']) <= 1:
                    raise ValueError('差异峰数值异常')
                side = ('B' if change > 0 else 'A') if fdr < 0.05 else 'background'
                if side in preview:
                    preview[side].append(
                        dict(
                            peak_id=pid,
                            chrom=chrom,
                            start=int(start),
                            end=int(end),
                            gene=symbol,
                            log2FC=change,
                            fdr=fdr,
                        )
                    )
                left = (int(start) + int(end)) // 2 - 100
                if left >= 0:
                    seq = fasta.fetch(chrom, left, left + 200).upper()
                    if len(seq) == 200 and not set(seq) - set('ACGT'):
                        sets[side].append((pid, seq))
            sides[side] += 1
            values = [pid, chrom, start, end, symbol, side] + [
                row[k] for k in ('baseMean', 'log2FC', 'lfcSE', 'pvalue', 'fdr')
            ]
            line = '\t'.join(values) + '\n'
            full.write(line)
            if side in preview:
                sig.write(line)
            missing += gene == '.'
            out.write(f'{pid}\t{chrom}\t{start}\t{end}\t{gene}\t{symbol}\t{dist}\t{side}\n')
    if missing == sum(sides.values()):
        raise ValueError('全部区域均未匹配到注释')
    for side in ('A', 'B'):
        preview[side] = sorted(preview[side], key=lambda x: x['fdr'])[:3]
    return sets, sides, preview


def motifs(run, sets, side):
    header = ['motif', 'pvalue', 'fdr', 'target_percent', 'background_percent']
    name = f'motif_{side}.tsv'
    if not sets[side] or not sets['background']:
        write(name, header, [])
        return '缺少可用的前景或背景序列'
    for key in (side, 'background'):
        with (TMP / f'{key}.fa').open('w') as out:
            for pid, seq in sets[key]:
                out.write(f'>{pid}\n{seq}\n')
    folder = TMP / f'homer-{side}'
    run(
        [
            'findMotifs.pl',
            TMP / f'{side}.fa',
            'fasta',
            folder,
            '-fasta',
            TMP / 'background.fa',
            '-nomotif',
            '-nogo',
            '-p',
            str(min(6, int(os.environ['SLURM_CPUS_PER_TASK']))),
        ]
    )
    raw = folder / 'knownResults.txt'
    records = []
    with raw.open() as f:
        reader = csv.reader(f, delimiter='\t', quoting=csv.QUOTE_NONE)
        heading = next(reader)
        if len(heading) < 9 or heading[0] != 'Motif Name' or 'q-value' not in heading[4].lower():
            raise ValueError('HOMER 表头不匹配')
        for item in reader:
            records.append((item[0], item[2], item[4], item[6], item[8]))
    if not records:
        raise ValueError('HOMER 未返回已检测的 motif')
    (OUT / f'homer_{side}.tsv').write_bytes(raw.read_bytes())
    write(name, header, records)
    return '已检验'


def main(source, environment):
    os.umask(0o077)
    plan = json.loads((JOB / 'plan.json').read_text())
    synthetic = plan['synthetic']
    samples = plan['samples']
    formula = validate(samples)
    if digest(samples) != plan['design_digest'] or formula != plan['formula']:
        raise ValueError('分组记录与确认版本不符')
    if JOB.name != plan['run_id'] or plan['confirmed'] is not True or type(synthetic) is not bool:
        raise ValueError('分组确认与任务不符')
    if sha256(Path(sys.argv[0])) != plan['worker_sha256']:
        raise ValueError('工具版本与提交不符')
    OUT.mkdir()
    TMP.mkdir(exist_ok=True)
    os.environ.update(
        PATH=f'{environment}/bin:{os.environ["PATH"]}',
        TMPDIR=str(TMP),
        TMP=str(TMP),
        TEMP=str(TMP),
        XDG_CACHE_HOME=str(TMP),
        XDG_CONFIG_HOME=str(TMP),
        XDG_DATA_HOME=str(TMP),
        MPLCONFIGDIR=str(TMP),
        R_USER=str(TMP),
        R_LIBS_USER=str(TMP),
        R_ENVIRON_USER='/dev/null',
        R_PROFILE_USER='/dev/null',
        TZ='UTC',
        PYTHONNOUSERSITE='1',
        PYTHONDONTWRITEBYTECODE='1',
        OPENBLAS_NUM_THREADS='1',
        OMP_NUM_THREADS='1',
        LC_ALL='C',
    )
    import pysam

    with zipfile.ZipFile(sys.argv[0]) as bundle:
        for key in ('differential.R', 'go.gmt'):
            (TMP / key).write_bytes(bundle.read(key))
    if sha256(TMP / 'go.gmt') != plan['go_sha256']:
        raise ValueError('GO 参考版本不符')
    commands = []

    def run(args, output=None, env=None):
        cmd = list(map(str, args))
        commands.append(cmd)
        print(cmd[0], flush=True)
        if output:
            with output.open('wb') as f:
                subprocess.run(cmd, check=True, stdout=f, env=env)
        else:
            subprocess.run(cmd, check=True, env=env)

    r = Path(plan['rscript'])

    def stats(step):
        env = {
            **os.environ,
            'PATH': f'{r.parent}:{os.environ["PATH"]}',
            'LD_LIBRARY_PATH': str(r.parent.parent / 'lib'),
        }
        env.pop('R_HOME', None)
        env.pop('R_BIOC_VERSION', None)
        run([r, '--vanilla', TMP / 'differential.R', step], env=env)

    stats('check')
    fields = [
        'sample_id',
        'side',
        'group',
        'biological_replicate',
        'batch',
        'condition',
        'antibody',
        'protocol',
        'target',
        'confirmed',
    ]
    write('design.tsv', fields, ([s[k] for k in fields] for s in samples))
    public = plan.get('public_study')
    if public:
        from public_inputs import align_public
        (OUT / 'public_study.json').write_text(json.dumps(public, ensure_ascii=False, indent=2))
        align_public(plan, samples, TMP)
    points = tss_file(source)
    ref = source.parent / 'reference/hg38.fa'
    sizes = source_file(source, 'reference/chrom.sizes')
    source_file(source.parent, 'reference/hg38.fa.fai')
    files = []
    expected = None
    with pysam.FastaFile(str(ref)) as fasta:
        for line in sizes.read_text().splitlines():
            c, length = line.split()
            if re.fullmatch('chr([0-9]+|X|Y)', c) and fasta.get_reference_length(c) != int(length):
                raise ValueError('参考与 FASTA 不匹配')
        if synthetic:
            files, expected = synthetic_inputs(samples, points, fasta, sizes)
        else:
            for sample in samples:
                if 'history' in sample:
                    src = historical_sample(sample, sizes, TMP, count_only=True)
                else:
                    directory = source / sample['folder']
                    if sample['first_pass_run']:
                        directory = JOB.parent / sample['first_pass_run'] / 'results'
                    src = delivery_files(directory, sample)
                    if sha256(src['reference']) != sha256(sizes):
                        raise ValueError('参考与交付包不匹配')
                files.append(src)
            if len(set(sha256(src['bam']) for src in files)) != len(files):
                raise ValueError('重复使用同一份 BAM')
        n, totals, sums, assignment, version = count_matrix(
            JOB, TMP, OUT, samples, files, [s['peaks'] for s in files], run
        )
        if expected:
            ids = [s['sample_id'] for s in samples]
            actual = [tuple(int(row[sid]) for sid in ids) for row in rows(OUT / 'counts.tsv')]
            if actual != expected:
                raise ValueError(
                    f'合成片段输入和输出计数不符，得到 {len(actual)} 个区间，预设 {len(expected)}'
                )
        stats('peaks')
        run(
            [
                'bedtools',
                'closest',
                '-a',
                OUT / 'consensus_peaks.bed',
                '-b',
                TMP / 'tss.bed',
                '-t',
                'first',
                '-d',
            ],
            TMP / 'nearest.tsv',
        )
        sets, sides, preview = regions(fasta)
    if sum(sides.values()) != n:
        raise ValueError('结果行数不符')
    if synthetic:
        truth = {'A': 0, 'B': 0}
        for i, row in enumerate(rows(OUT / 'peak_genes.tsv')):
            if i % 6 in (0, 1) and row['side'] == ('A', 'B')[i % 6]:
                truth[row['side']] += 1
        if min(truth.values()) < 50:
            raise ValueError('合成变化方向未通过核对')
    stats('go')
    enrich = {}
    for side in ('A', 'B'):
        status = motifs(run, sets, side)
        for kind in ('motif', 'go'):
            table = list(rows(OUT / f'{kind}_{side}.tsv'))
            if synthetic and not table:
                raise ValueError(f'合成 {kind} 缺少结果')
            for row in table:
                if not 0 <= float(row['pvalue']) <= 1 or not 0 <= float(row['fdr']) <= 1:
                    raise ValueError('富集表数值无效')
            hits = [row for row in table if float(row['fdr']) < 0.05]
            enrich[f'{kind}_{side}'] = dict(
                tested=len(table),
                significant=len(hits),
                top=[{'label': x.get('motif', x.get('name')), 'fdr': x['fdr']} for x in hits[:3]],
                status=('已检验' if table else status if kind == 'motif' else '缺少可检验的基因集'),
            )
    write(
        'motif_windows.tsv',
        ['side', 'peak_id'],
        ((k, pid) for k, records in sets.items() for pid, _ in records),
    )
    summary = dict(
        schema=2,
        analysis='differential',
        synthetic=synthetic,
        design=plan['design_digest'],
        formula=formula,
        groups=plan['groups'],
        sample_ids=[s['sample_id'] for s in samples],
        target=plan['target'],
        consensus_peaks=n,
        sides=sides,
        preview=preview,
        enrichment=enrich,
        job_id=os.environ['SLURM_JOB_ID'],
        effective_fragments=totals,
        counted_fragments=sums,
        go_sha256=plan['go_sha256'],
        windows={k: len(v) for k, v in sets.items()},
        worker_sha256=plan['worker_sha256'],
    )
    if synthetic:
        summary['recovered'] = truth
    if public:
        summary['public_study'] = public
    refs = {
        name: sha256(source / 'reference' / name) for name in ['genes.bed', 'gene_symbols.tsv', 'chrom.sizes']
    }
    refs['fa_index'] = sha256(ref.with_suffix('.fa.fai'))
    (OUT / 'provenance.json').write_text(
        json.dumps(
            dict(
                samples=samples,
                commands=commands,
                assignment=assignment,
                references=refs,
                featureCounts=version,
                go_library=plan['go_library'],
                summary=summary,
            ),
            ensure_ascii=False,
        )
    )
    label = '合成流程验收' if synthetic else '已确认设计的差异分析，待生信判读'
    if public:
        label = '公开数据验收 · ' + public['series'] + ' · ' + public['batch_note']
    (OUT / 'README.md').write_text(
        f'# {label}\n\n{formula}，B 相对 A，双端片段计数。DESeq2 BH FDR < 0.05，NA 单列。\n'
        'HOMER 对两侧显著峰分别检验已知 motif，使用峰中心 200 bp，背景为通过检验且 FDR ≥ 0.05 的区域。含模糊碱基或越界的窗口跳过。\n'
        'GO BP 使用最近基因起始位点，等距取第一项。背景为有 FDR 的区域关联并映射到词库的去重基因。clusterProfiler 检验基因集大小 5–500，BH 校正。基因关联待验证。\n'
    )
    inventory = {f.name: dict(bytes=f.stat().st_size, sha256=sha256(f)) for f in OUT.iterdir()}
    (JOB / 'receipt.tmp').write_text(json.dumps(dict(summary=summary, files=inventory)))
    (JOB / 'receipt.tmp').replace(JOB / 'receipt.json')


main(*map(Path, sys.argv[1:]))
