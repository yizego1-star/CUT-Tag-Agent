"""Paired-library input, whole-fragment masking, tracks and matched peak calls."""

import ast
import csv
import gzip
import re
import shutil
from bisect import bisect_left
from collections import defaultdict

if __package__:
    from .matched_design import BRANCHES, HG38, MARKS, ROLES, SCALES, index
    from .slurm_peak_comparison_worker import delivery_sums, checked_files, source_file
else:
    from matched_design import BRANCHES, HG38, MARKS, ROLES, SCALES, index
    from slurm_peak_comparison_worker import delivery_sums, checked_files, source_file


class Mask:
    """BED half-open coordinates. Merge intervals before binary search."""

    def __init__(self, path):
        regions = defaultdict(list)
        with path.open() as bed:
            for line in bed:
                chrom, a, b = line.split()[:3]
                if chrom not in HG38 or not 0 <= int(a) < int(b) <= HG38[chrom]:
                    raise ValueError('黑名单坐标不属于 hg38 主染色体。')
                regions[chrom].append((int(a), int(b)))
        if not regions:
            raise ValueError('hg38 黑名单为空。')
        self.data = {}
        for chrom, spans in regions.items():
            start, stop = [], []
            for a, b in sorted(spans):
                if stop and a <= stop[-1]:
                    stop[-1] = max(b, stop[-1])
                else:
                    start.append(a)
                    stop.append(b)
            self.data[chrom] = (start, stop)

    def overlaps(self, chrom, left, right):
        starts, ends = self.data.get(chrom, ((), ()))
        i = bisect_left(starts, right)
        return i > 0 and ends[i - 1] > left


def validate_sizes(path):
    sizes = {}
    for line in path.read_text().splitlines():
        name, length = line.split()[:2]
        if name in sizes or not re.fullmatch(r'[a-zA-Z0-9_.-]+', name) or not 0 < int(length) <= 2**31 - 1:
            raise ValueError('参考染色体长度文件格式无效。')
        sizes[name] = int(length)
    if any(sizes.get(k) != v for k, v in HG38.items()):
        raise ValueError('配对样本的参考与 hg38 主染色体不一致。')
    return sizes


def inputs(source, job, sample, sizes):
    """Only retrieve a matched BAM pair. Never read the delivery's old called peaks."""
    run = sample['first_pass_run']
    base = job.parent / run / 'results' if run else source / sample['folder']
    sums = delivery_sums(base, sample)
    with source_file(base, 'samples.tsv').open(encoding='utf-8-sig') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    names = [sample['sample_id'], sample['control']]
    if len(rows) != 2:
        raise ValueError('目标与匹配 IgG 需要来自同一份双文库交付。')
    paths = {'reference': 'reference/chrom.sizes'}
    for role, sid, control in zip(ROLES, names, [names[1], '']):
        (row,) = [r for r in rows if r['sample_id'] == sid]
        if (
            row['role'].lower() != role
            or row['igg_sample_id'] != control
            or row['reference_id'] != 'hg38_noalt'
            or row.get('batch')
            and row['batch'] != sample['batch' if role == 'target' else 'control_batch']
        ):
            raise ValueError('超算交付的 IgG 配对、批次或参考与确认记录不同。')
        paths[role] = f'samples/{sid}/alignment/{sid}.bam'
        paths[role + '_index'] = paths[role] + '.bai'
    result = checked_files(base, sums, paths)
    if validate_sizes(result['reference']) != sizes:
        raise ValueError('各样本须使用同一参考长度表。')
    return result, {k: sums[v] for k, v in paths.items()}


def filter_pairs(bam, destination, fragments, mask, expected):
    """One pass over coordinate-sorted primary pairs, checking both mates and the insert."""
    import pysam

    before = kept = 0
    pending = {}
    previous = (-1, -1)
    with (
        pysam.AlignmentFile(str(bam), 'rb', require_index=True) as stream,
        pysam.AlignmentFile(str(destination), 'wb', template=stream) as out,
        gzip.open(fragments, 'wt', encoding='ascii', compresslevel=1) as bed,
    ):
        lengths = dict(zip(stream.references, stream.lengths))
        if any(lengths.get(k) != v for k, v in HG38.items()):
            raise ValueError('BAM 参考不是预期的 hg38。')
        for read in stream:
            chrom = read.reference_name
            coord = (read.reference_id, read.reference_start)
            a = min(read.reference_start, read.next_reference_start)
            b = a + abs(read.template_length)
            if (
                coord < previous
                or not read.is_paired
                or not read.is_proper_pair
                or read.flag & 0xB0C
                or read.is_read1 == read.is_read2
                or read.reference_id != read.next_reference_id
                or chrom not in HG38
                or not 0 <= a < b <= HG38[chrom]
                or read.reference_end is None
                or read.reference_end > b
                or not read.query_name
            ):
                raise ValueError('需要坐标排序、同染色体、成对且片段长度有效的宿主主比对。')
            previous = coord
            prior = pending.pop(read.query_name, None)
            if prior is None:
                keep = not mask.overlaps(chrom, a, b)
                pending[read.query_name] = (
                    chrom,
                    read.next_reference_start,
                    read.reference_start,
                    -read.template_length,
                    not read.is_read1,
                    keep,
                )
                before += 1
                if keep:
                    kept += 1
                    bed.write(f'{chrom}\t{a}\t{b}\n')
            else:
                if prior[:-1] != (
                    chrom,
                    read.reference_start,
                    read.next_reference_start,
                    read.template_length,
                    read.is_read1,
                ):
                    raise ValueError('双端片段的配对位置或长度不一致。')
                keep = prior[-1]
            if keep:
                out.write(read)
    if pending or expected != before or not kept:
        raise ValueError('双端配对不完整、片段总数与交付不一致，或过滤后无有效片段。')
    pysam.index(str(destination))
    with pysam.AlignmentFile(str(destination), 'rb', require_index=True) as check:
        if check.mapped != 2 * kept:
            raise ValueError('过滤后 BAM 与有效片段数不符。')
    return kept


def coverage(run, bam, out, prefix, effective, spike, threads, tmp):
    """Scale the same raw, integer bins twice. Some bamCoverage versions round scaled tracks."""
    import pyBigWig

    raw = tmp / 'bins.bw'
    run(
        [
            'bamCoverage',
            '-b',
            bam,
            '-o',
            raw,
            '--binSize',
            '25',
            '--normalizeUsing',
            'None',
            '--extendReads',
            '--samFlagInclude',
            '64',
            '-p',
            threads,
        ]
    )
    names = [out / f'{prefix}.{scale}.bw' for scale in SCALES]
    with (
        pyBigWig.open(str(raw)) as src,
        pyBigWig.open(str(names[0]), 'w') as cpm,
        pyBigWig.open(str(names[1]), 'w') as external,
    ):
        chroms = src.chroms()
        if not src.isBigWig() or any(chroms.get(k) != n for k, n in HG38.items()):
            raise ValueError('未缩放覆盖轨道与 hg38 主染色体不匹配。')
        for dst in (cpm, external):
            dst.addHeader(list(chroms.items()))
        block = 1_000_000
        for chrom, length in chroms.items():
            for left in range(0, length, block):
                # Intervals are returned in full even when they intersect more than one query.
                rows = [
                    (a, b, x)
                    for a, b, x in (src.intervals(chrom, left, min(left + block, length)) or ())
                    if a >= left
                ]
                if not rows:
                    continue
                starts, ends, counts = map(list, zip(*rows))
                if any(not x.is_integer() or not 0 <= x <= effective for x in counts):
                    raise ValueError('未缩放分箱应为有效片段的整数计数。')
                for dst, factor in ((cpm, 1e6 / effective), (external, 10000 / spike)):
                    dst.addEntries([chrom] * len(rows), starts, ends=ends, values=[x * factor for x in counts])
    for name in names:
        with pyBigWig.open(str(name)) as track:
            if not track.isBigWig() or track.chroms() != chroms or not track.header()['nBasesCovered']:
                raise ValueError('输出 BigWig 未通过参考或覆盖检查。')
    raw.unlink()


def check_call(path, target, control, mode):
    with path.open('r', encoding='utf-8') as stream:
        header = stream.read(8192)

    def field(title):
        rows = re.findall(r'^# ' + re.escape(title) + r' = (.+)$', header, re.M)
        if len(rows) != 1:
            raise ValueError('MACS3 实际参数缺失或重复。')
        return rows[0].strip()

    version = re.search(r'^# This file is generated by MACS version (3\.[\d.]+)$', header, re.M)
    if (
        not version
        or field('format') != 'BAMPE'
        or ast.literal_eval(field('ChIP-seq file')) != [str(target)]
        or ast.literal_eval(field('control file')) != [str(control)]
    ):
        raise ValueError('MACS3 没有使用确认的目标和 IgG。')
    if mode == 'broad':
        ok = (
            float(field('qvalue cutoff for narrow/strong regions')) == 0.05
            and float(field('qvalue cutoff for broad/weak regions')) == 0.10
        )
    else:
        ok = float(field('qvalue cutoff')) == 0.05 and 'broad/weak regions' not in header
    if not ok:
        raise ValueError('MACS3 峰型或阈值不符。')
    return version[1]


def call_peaks(run, tmp, out, base, bams, mode):
    options = ['--broad', '--broad-cutoff', '0.10'] if mode == 'broad' else []
    run(
        [
            'macs3',
            'callpeak',
            '-t',
            bams['target'],
            '-c',
            bams['igg'],
            '-f',
            'BAMPE',
            '-g',
            'hs',
            '-q',
            '0.05',
            *options,
            '--keep-dup',
            'all',
            '-n',
            base,
            '--outdir',
            tmp,
        ]
    )
    report = out / (base + '.xls')
    shutil.copyfile(tmp / f'{base}_peaks.xls', report)
    version = check_call(report, bams['target'], bams['igg'], mode)
    bed = out / (base + '.bed')
    count = 0
    with (tmp / f'{base}_peaks.{mode}Peak').open() as src, bed.open('w') as dst:
        for count, line in enumerate(src, 1):
            chrom, left, right = line.split()[:3]
            if chrom not in HG38 or not 0 <= int(left) < int(right) <= HG38[chrom]:
                raise ValueError('MACS3 返回的峰区间异常。')
            dst.write(f'{chrom}\t{left}\t{right}\t{base}_{count:07d}\n')
    return dict(
        bed=bed.name,
        peaks=count,
        macs3=version,
        mode=mode,
        qvalue=0.05,
        broad_cutoff=0.10 if mode == 'broad' else None,
    )


def prepare(run, job, source, out, tmp, sizes, samples, report, step):
    """Keep the unfiltered input read-only. Always call each mode on both BAM pairs."""
    mask = Mask(tmp / 'hg38-blacklist.v2.bed')
    threads = str(min(4, int(report['threads'])))
    libraries, calls, fingerprints, bams = [], [], set(), []
    for i, sample in enumerate(samples):
        lib = index(i)
        step(f'核对配对并生成两套轨道 {i + 1}/{len(samples)}')
        original, sums = inputs(source, job, sample, sizes)
        if sums['target'] in fingerprints or sums['target'] == sums['igg']:
            raise ValueError('同一份 BAM 不得冒充独立重复或自身对照。')
        fingerprints.add(sums['target'])
        record = dict(library=lib, sample_id=sample['sample_id'], control=sample['control'], inputs=sums)
        filtered = {}
        for role in ROLES:
            base = f'filtered.{lib}.{role}'
            bam = filtered[role] = out / (base + '.bam')
            total = sample[role + '_fragments']
            n = filter_pairs(original[role], bam, out / (base + '.fragments.bed.gz'), mask, total)
            spike = sample[role + '_spike']
            record[role] = dict(input=total, retained=n, excluded=total - n, spike=spike, scale=10000 / spike)
            for branch, path in zip(BRANCHES, [bam, original[role]]):
                coverage(
                    run,
                    path,
                    out,
                    f'{branch}.{lib}.{role}',
                    n if branch == 'filtered' else total,
                    spike,
                    threads,
                    tmp,
                )
        bams.append({'bam': filtered['target']})
        libraries.append(record)
        for branch, pair in zip(BRANCHES, (filtered, original)):
            for mode in MARKS[sample['target']]:
                step(f'{lib} · {branch} · {mode} · 配对 IgG 找峰')
                result = call_peaks(run, tmp, out, f'{branch}.{lib}.{mode}', pair, mode)
                calls.append(
                    dict(
                        **result,
                        library=lib,
                        branch=branch,
                        sample_id=sample['sample_id'],
                        control=sample['control'],
                    )
                )
    if fingerprints.intersection(row['inputs']['igg'] for row in libraries):
        raise ValueError('某个目标的 BAM 被重复用作对照。')
    report.update(libraries=libraries, calls=calls)
    return bams
