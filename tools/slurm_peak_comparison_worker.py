"""Compare two verified same-target deliveries in an isolated Slurm task."""

import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from itertools import zip_longest
from pathlib import Path


TABLES = ('samples.tsv', 'run_manifest.tsv', 'qc.tsv', 'peak_qc.tsv', 'SHA256SUMS')


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def source_file(directory, relative):
    path = directory / relative
    if not path.is_file() or path.resolve() != path or directory not in path.parents:
        raise ValueError(f'交付路径越界或文件不存在：{relative}')
    return path


def delivery_files(directory, sample):
    sid = sample['sample_id']
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}', sid):
        raise ValueError('目标样本标识无效')
    metadata = [source_file(directory, name).read_bytes() for name in TABLES]
    if hashlib.sha256(b'\0'.join(metadata)).hexdigest() != sample['digest']:
        raise ValueError('交付包与已核对的版本不同')
    sums = {}
    for line in metadata[-1].decode().splitlines():
        digest, path = line.split(maxsplit=1)
        sums[path.lstrip('*').removeprefix('./')] = digest
    files = {}
    for key, name in {
        'reference': 'reference/chrom.sizes',
        'peaks': 'peaks/without_IgG.bed',
        'bigwig': f'samples/{sid}/signal/{sid}.bw',
        'bam': f'samples/{sid}/alignment/{sid}.bam',
        'bai': f'samples/{sid}/alignment/{sid}.bam.bai',
        'tss': 'signal/TSS.heatmap.png',
    }.items():
        path = source_file(directory, name)
        if sha256(path) != sums.get(name):
            raise ValueError(f'交付文件校验失败：{name}')
        files[key] = path
    return files


def count_lines(path):
    with path.open('rb') as stream:
        return sum(1 for _ in stream)


def main(source, environment):
    job = Path.cwd()
    plan = json.loads((job / 'plan.json').read_text())
    if job.name != plan['run_id'] or job.resolve() != job or source.resolve() != source:
        raise ValueError('任务目录与计划不匹配')
    os.umask(0o077)
    tmp = job / 'tmp'
    tmp.mkdir(exist_ok=True)
    os.environ.update(PATH=f"{environment}/bin:{os.environ['PATH']}", TMPDIR=str(tmp), TMP=str(tmp), TEMP=str(tmp),
                      XDG_CACHE_HOME=str(tmp), XDG_CONFIG_HOME=str(tmp), MPLCONFIGDIR=str(tmp),
                      PYTHONNOUSERSITE='1', PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      LC_ALL='C', LANG='C')
    import numpy as np
    from scipy.stats import spearmanr

    samples = plan['samples']
    ids = [sample['sample_id'] for sample in samples]
    second_run, second_folder = samples[1]['first_pass_run'], samples[1].get('folder', '')
    if (len(set(ids)) != 2 or second_run and (not re.fullmatch(r'run-[0-9a-f]{12}', second_run) or second_folder)
            or second_folder and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}', second_folder)):
        raise ValueError('必须使用两个不同目标的独立已交付任务')
    second = job.parent / second_run / 'results' if second_run else environment.parents[2] / 'results' / second_folder
    if second.resolve() != second:
        raise ValueError('第二份超算交付目录越界')
    files = [delivery_files(directory, sample) for directory, sample in zip((source, second), samples)]
    if files[0]['reference'].read_bytes() != files[1]['reference'].read_bytes():
        raise ValueError('两份交付的参考长度不一致')
    feature_counts = shutil.which('featureCounts')
    if not feature_counts:
        raise ValueError('未找到已部署的 featureCounts')
    version_text = subprocess.check_output([feature_counts, '-v'], stderr=subprocess.STDOUT, text=True).strip()
    version_number = re.search(r'\bv?(\d+)\.(\d+)\.(\d+)\b', version_text)
    if not version_number:
        raise ValueError('无法核对 featureCounts 版本')
    paired_flags = ['-p']
    if tuple(map(int, version_number.groups())) >= (2, 0, 2):
        paired_flags.append('--countReadPairs')
    threads = str(min(int(os.environ['SLURM_CPUS_PER_TASK']), 24))
    results = job / 'results'
    results.mkdir()
    commands = []

    def run(args, output=None):
        cmd = list(map(str, args))
        commands.append(cmd)
        with (job / 'comparison-tools.log').open('ab') as log:
            print(' '.join(cmd), flush=True)
            if output is None:
                subprocess.run(cmd, stdout=log, stderr=log, check=True)
            else:
                with output.open('wb') as stream:
                    subprocess.run(cmd, stdout=stream, stderr=log, check=True)

    shutil.copyfile(files[0]['reference'], results / 'chrom.sizes')
    sorted_peaks = []
    for sid, sample_files, sample in zip(ids, files, samples):
        run(['samtools', 'quickcheck', '-v', sample_files['bam']])
        for key, suffix in (('bigwig', 'bw'), ('peaks', 'bed'), ('tss', 'tss.png')):
            shutil.copyfile(sample_files[key], results / f'{sid}.{suffix}')
        sorted_bed = tmp / f'{sid}.sorted.bed'
        run(['bedtools', 'sort', '-i', sample_files['peaks']], sorted_bed)
        if count_lines(sorted_bed) != sample['peak_count']:
            raise ValueError('源峰行数与交付统计不同')
        sorted_peaks.append(sorted_bed)

    both = tmp / 'both.bed'
    with both.open('wb') as stream:
        for bed in sorted_peaks:
            with bed.open('rb') as part:
                shutil.copyfileobj(part, stream)
    sorted_both, merged = tmp / 'both.sorted.bed', tmp / 'both.merged.bed'
    run(['bedtools', 'sort', '-i', both], sorted_both)
    run(['bedtools', 'merge', '-i', sorted_both], merged)

    consensus, saf = results / 'consensus_peaks.bed', tmp / 'peaks.saf'
    with merged.open() as inp, consensus.open('w') as bed, saf.open('w') as annotation:
        annotation.write('GeneID\tChr\tStart\tEnd\tStrand\n')
        for number, line in enumerate(inp, 1):
            chrom, start, end = line.strip().split('\t')
            peak_id = f'peak_{number:07d}'
            bed.write(f'{chrom}\t{start}\t{end}\t{peak_id}\n')
            annotation.write(f'{peak_id}\t{chrom}\t{int(start) + 1}\t{end}\t.\n')

    raw_counts = job / 'featureCounts.tsv'
    run([feature_counts, '-F', 'SAF', *paired_flags, '-B', '-C', '-T', threads,
         '-a', saf, '-o', raw_counts, *(item['bam'] for item in files)])
    counts = results / 'counts.tsv'
    sums = [0, 0]
    with raw_counts.open() as raw, consensus.open() as peaks, counts.open('w') as out:
        reader = csv.reader(raw, delimiter='\t')
        next(reader)
        header = next(reader)
        expected_bams = [str(item['bam']) for item in files]
        if header != ['Geneid', 'Chr', 'Start', 'End', 'Strand', 'Length', *expected_bams]:
            raise ValueError('featureCounts 列顺序与输入 BAM 不符')
        out.write('peak_id\t' + '\t'.join(ids) + '\n')
        matrix_rows = 0
        for row, region in zip_longest(reader, peaks):
            if row is None or region is None:
                raise ValueError('计数矩阵与统一峰集的行数不同')
            chrom, start, end, peak_id = region.strip().split('\t')
            numbers = [int(value) for value in row[6:]]
            if row[:4] != [peak_id, chrom, str(int(start) + 1), end] or len(numbers) != 2 or min(numbers) < 0:
                raise ValueError('featureCounts 坐标、顺序或计数无效')
            sums = [a + b for a, b in zip(sums, numbers)]
            out.write(f'{peak_id}\t{numbers[0]}\t{numbers[1]}\n')
            matrix_rows += 1
        if matrix_rows == 0:
            raise ValueError('计数矩阵没有数据行')
    with Path(f'{raw_counts}.summary').open() as stream:
        reader = csv.reader(stream, delimiter='\t')
        if next(reader) != ['Status', *expected_bams]:
            raise ValueError('featureCounts 统计表与 BAM 不符')
        assignment = {row[0]: list(map(int, row[1:])) for row in reader}
    totals = [sum(column) for column in zip(*assignment.values())]
    if assignment.get('Assigned') != sums or totals != [sample['effective_fragments'] for sample in samples]:
        raise ValueError('片段计数和超算质控总数对不上')

    overlap_counts = []
    for current, other in (sorted_peaks, sorted_peaks[::-1]):
        overlapping = tmp / f'{current.stem}.overlapping.bed'
        run(['bedtools', 'intersect', '-u', '-a', current, '-b', other], overlapping)
        overlap_counts.append(count_lines(overlapping))
    overlap = tmp / 'jaccard.tsv'
    run(['bedtools', 'jaccard', '-a', sorted_peaks[0], '-b', sorted_peaks[1]], overlap)
    with overlap.open() as stream:
        stats = next(csv.DictReader(stream, delimiter='\t'))
    intersection, union = (int(stats[key]) for key in ('intersection', 'union'))
    jaccard = intersection / union
    if not 0 <= jaccard <= 1:
        raise ValueError('峰重叠统计无效')

    bins = tmp / 'signal-10kb.npz'
    standard = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}
    other_contigs = [line.split()[0] for line in (results / 'chrom.sizes').read_text().splitlines()
                     if line.split()[0] not in standard]
    skip = ['--chromosomesToSkip', *other_contigs] if other_contigs else []
    run(['multiBigwigSummary', 'bins', '--bwfiles', *(item['bigwig'] for item in files), '--labels', *ids,
         '--binSize', '10000', '--outFileName', bins, '--numberOfProcessors', threads, *skip])
    with np.load(bins) as data:
        matrix = data['matrix']
        if list(data['labels']) != ids or matrix.ndim != 2 or matrix.shape[1] != 2:
            raise ValueError('deepTools 信号矩阵列与样本不符')
    valid = matrix[np.isfinite(matrix).all(axis=1) & np.any(matrix != 0, axis=1)]
    correlation = float(spearmanr(valid[:, 0], valid[:, 1])[0])
    if len(valid) < 2 or not math.isfinite(correlation):
        raise ValueError('可比较区间不足或信号相关性无法估计')
    (results / 'replicate_qc.tsv').write_text(
        'sample_a\tsample_b\tcorrelation\tpeak_overlap\tcontrast\n'
        f'{ids[0]}\t{ids[1]}\t{correlation:.8f}\t{jaccard:.8f}\t{plan["comparison_label"]}\n', encoding='utf-8')
    summary = {'sample_ids': ids, 'source_digests': [sample['digest'] for sample in samples],
               'consensus_peaks': matrix_rows, 'effective_fragments': totals, 'counted_fragments': sums,
               'counting_assignment': assignment, 'source_peaks': [sample['peak_count'] for sample in samples],
               'overlapping_peaks': overlap_counts, 'peak_intersection_bp': intersection, 'peak_union_bp': union,
               'peak_jaccard': jaccard, 'spearman_10kb': correlation, 'correlation_bins': len(valid),
               'featureCounts': version_text,
               'comparison_label': plan['comparison_label'], 'job_id': os.environ['SLURM_JOB_ID']}
    (results / 'comparison.json').write_text(json.dumps(summary, ensure_ascii=False) + '\n', encoding='utf-8')
    (job / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n', encoding='utf-8')
    inventory = {path.name: {'bytes': path.stat().st_size, 'sha256': sha256(path)} for path in sorted(results.iterdir())}
    (job / 'receipt.tmp').write_text(json.dumps({'summary': summary, 'files': inventory}, ensure_ascii=False) + '\n', encoding='utf-8')
    (job / 'receipt.tmp').replace(job / 'receipt.json')


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
