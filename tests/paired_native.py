"""Opt-in offline end-to-end test. A real zipapp and tools, synthetic DNA and BAMs only.

PYTHONPATH=. python -B tests/paired_native.py /path/to/empty/test/folder H3K27ac
The generated synthetic reference uses the real hg38 primary chromosome lengths.
"""

import csv
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

from cuttag_web import matched
from tools.differential_design import digest
from tools.matched_design import HG38, MARKS, BRANCHES, expected_files, method, index
from tools.slurm_peak_comparison_worker import TABLES, sha256

FIRST, STEP, NUM = 910000, 20000, 216


def reference(project):
    import pysam

    rng = random.Random(127)
    lib = project / 'reference'
    source = project / 'results/reference'
    lib.mkdir(parents=True)
    source.mkdir(parents=True)
    (source / 'chrom.sizes').write_text(''.join(f'{k}\t{n}\n' for k, n in HG38.items()))
    # Compress long runs of N. Only the artificial locus is filled with random bases.
    genome = lib / 'hg38.fa'
    block = 1000000
    with pysam.BGZFile(str(genome), 'wb') as out:
        for chrom, n in HG38.items():
            out.write(f'>{chrom}\n'.encode())
            for pos in range(0, n, block):
                size = min(n - pos, block)
                data = bytes(rng.choices(b'ACGT', k=size)) if chrom == 'chr1' and pos < 6000000 else b'N' * size
                out.write(data + b'\n')
    pysam.faidx(str(genome))
    with pysam.FastaFile(str(genome)) as fasta:
        assert all(fasta.get_reference_length(k) == n for k, n in HG38.items())
    with (lib / 'mini.gtf').open('w') as out, (source / 'gene_symbols.tsv').open('w') as ids:
        ids.write('gene_id\tgene_symbol\n')
        for i in range(NUM):
            # Promoter, exon, intron, distal intergenic by construction.
            pos = FIRST + STEP * i - [200, 4200, 6200, 12200][i % 4]
            gene = f'DEMO{i:04d}'
            ids.write(f'{gene}\tGene{i:04d}\n')
            for feature, start, end in [
                ('gene', 0, 8400),
                ('transcript', 0, 8400),
                ('exon', 0, 700),
                ('exon', 3800, 4500),
                ('exon', 7900, 8400),
            ]:
                out.write(
                    f'chr1\tsynthetic\t{feature}\t{pos + start + 1}\t{pos + end}\t.\t+\t.\t'
                    f'gene_id "{gene}"; transcript_id "{gene}t"; gene_name "Gene{i:04d}";\n'
                )
    subprocess.run(
        [
            'Rscript',
            '--vanilla',
            '-e',
            'db <- txdbmaker::makeTxDbFromGFF("mini.gtf",format="gtf");'
            'AnnotationDbi::saveDb(db,"gencode44.txdb.sqlite")',
        ],
        cwd=lib,
        check=True,
    )


def bam(path, positions, rng):
    import pysam

    path.parent.mkdir(parents=True, exist_ok=True)
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': c, 'LN': n} for c, n in HG38.items()]}
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        pairs = sorted((x, i, rng.randint(110, 190)) for i, x in enumerate(positions))
        reads = []
        for left, i, length in pairs:
            for k in range(2):
                a = pysam.AlignedSegment()
                a.query_name = f'synthetic-{i}'
                a.flag = [99, 147][k]
                a.reference_id = a.next_reference_id = 0
                a.reference_start = left + k * (length - 50)
                a.next_reference_start = left + (1 - k) * (length - 50)
                a.mapping_quality = 60
                a.cigarstring = '50M'
                a.template_length = [length, -length][k]
                a.query_sequence = 'A' * 50
                a.query_qualities = [30] * 50
                reads.append(a)
        for read in sorted(reads, key=lambda r: r.reference_start):
            out.write(read)
    pysam.index(str(path))


def fixtures(project, target):
    rng = random.Random(4328 if target == 'H3K27ac' else 9380)
    samples = []
    for i, side in enumerate('AABB'):
        sid, igg = f'lib{i}', f'control{i}'
        folder = project / 'results' / sid
        folder.mkdir()
        batch = f'batch{1 + i % 2}'
        (folder / 'samples.tsv').write_text(
            'sample_id\trole\tigg_sample_id\treference_id\tbatch\n'
            f'{sid}\ttarget\t{igg}\thg38_noalt\t{batch}\n{igg}\tIgG\t\thg38_noalt\t{batch}\n'
        )
        (folder / 'run_manifest.tsv').write_text('synthetic input\n')
        (folder / 'peak_qc.tsv').write_text('unused synthetic peaks\n')
        (folder / 'reference').mkdir()
        shutil.copyfile(project / 'results/reference/chrom.sizes', folder / 'reference/chrom.sizes')
        row = dict(
            sample_id=sid,
            control=igg,
            batch=batch,
            control_batch=batch,
            target=target,
            duplicate_mode='mark',
            condition='demo',
            side=side,
            group='group' + side,
            biological_replicate='independent' + str(i),
            antibody='demo',
            protocol='demo',
            confirmed='yes',
            folder=sid,
            first_pass_run='',
            target_spike=20000 + 500 * i,
            igg_spike=10000 + 120 * i,
        )
        for role, name in [('target', sid), ('igg', igg)]:
            # An inserted cluster in chr1:0-792500 must vanish from the filtered branch.
            positions = [111100 + rng.randrange(120) for _ in range(165 if role == 'target' else 2)]
            positions += [rng.randrange(830000, 5600000) for _ in range(2600 if role == 'target' else 8800)]
            if role == 'target':
                for j in range(NUM):
                    high = j % 6 == (0 if side == 'A' else 1)
                    level = max(6, round((225 if high else 34) * rng.lognormvariate(0, 0.2)))
                    positions += [FIRST + j * STEP + rng.randrange(-200, 201) for _ in range(level)]
            row[role + '_fragments'] = len(positions)
            bam(folder / f'samples/{name}/alignment/{name}.bam', positions, rng)
        (folder / 'qc.tsv').write_text(
            'sample_id\teffective_fragments\n'
            + ''.join(f'{s}\t{row[r + "_fragments"]}\n' for s, r in [(sid, 'target'), (igg, 'igg')])
        )
        (folder / 'SHA256SUMS').write_text(
            ''.join(
                f'{sha256(f)}  ./{f.relative_to(folder)}\n'
                for f in sorted(folder.rglob('*'))
                if f.is_file() and f.name != 'SHA256SUMS'
            )
        )
        row['digest'] = hashlib.sha256(b'\0'.join((folder / k).read_bytes() for k in TABLES)).hexdigest()
        row['package_id'] = sid + '-' + row['digest'][:12]
        samples.append(row)
    return samples


def build(root, target):
    project = root / 'project'
    if not (project / 'reference/gencode44.txdb.sqlite').exists():
        reference(project)
        (project / 'delivery').mkdir()
        (project / 'software/envs/analysis').mkdir(parents=True)
        (project / 'software/envs/annotation/bin').mkdir(parents=True)
        (project / 'software/envs/annotation/bin/Rscript').symlink_to(shutil.which('Rscript'))
    sample_info = project / 'synthetic.json'
    if not sample_info.exists():
        sample_info.write_text(json.dumps(fixtures(project, target)))
    samples = json.loads(sample_info.read_bytes())
    assert samples[0]['target'] == target
    job = root / 'project_agent_reruns' / 'run-abcdef000123'
    job.mkdir(parents=True)
    (job / 'worker.py').write_bytes(matched.bundle())
    plan = dict(
        run_id=job.name,
        target=target,
        samples=samples,
        groups=['groupA', 'groupB'],
        confirmed=True,
        synthetic=False,
        stage='differential',
        matched=method(target),
        formula='~ batch + side',
        design_digest=digest(samples),
        rscript=shutil.which('Rscript'),
        worker_sha256=sha256(job / 'worker.py'),
    )
    (job / 'plan.json').write_text(json.dumps(plan))
    (job / 'worker.job').write_text('1234\n')
    with (root / 'run.log').open('w') as log:
        subprocess.run(
            [sys.executable, '-B', job / 'worker.py', project / 'results', project / 'software/envs/analysis'],
            cwd=job,
            env=dict(os.environ, SLURM_CPUS_PER_TASK='4', SLURM_JOB_ID='1234'),
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    return job


def verify_counts(out, mode, samples, summary):
    """Independently merge the BEDs and count unique synthetic pairs across both mates."""
    import pysam

    intervals = []
    for bed in summary['input_peaks']:
        for line in (out / bed).read_text().splitlines():
            chrom, start, end, _ = line.split()
            intervals.append((chrom, int(start), int(end)))
    merged = []
    for chrom, start, end in sorted(intervals):
        if merged and merged[-1][0] == chrom and merged[-1][2] >= start:
            merged[-1][2] = max(end, merged[-1][2])
        else:
            merged.append([chrom, start, end])
    regions = [row.split() for row in (out / f'{mode}.consensus_peaks.bed').read_text().splitlines()]
    assert merged == [[chrom, int(a), int(b)] for chrom, a, b, _ in regions]

    def read(name):
        with (out / f'{mode}.{name}.tsv').open() as stream:
            return list(csv.DictReader(stream, delimiter='\t'))

    raw, normal = read('counts'), read('normalized_counts')
    factors = {r['sample_id']: float(r['size_factor']) for r in read('size_factors')}
    assert len(raw) == len(normal) == len(regions) == summary['consensus_peaks']
    for i, sample in enumerate(samples):
        sid = sample['sample_id']
        seen = defaultdict(set)
        with pysam.AlignmentFile(str(out / f'filtered.{index(i)}.target.bam'), 'rb') as bam:
            for chrom, a, b, pid in regions:
                for mate in bam.fetch(chrom, int(a), int(b)):
                    seen[mate.query_name].add(pid)
        counts = Counter(next(iter(hits)) for hits in seen.values() if len(hits) == 1)
        assert sum(counts.values()) == summary['counted_fragments'][i]
        for (_, _, _, pid), row, scaled in zip(regions, raw, normal):
            assert row['peak_id'] == scaled['peak_id'] == pid
            assert int(row[sid]) == counts[pid], (mode, sid, pid, row[sid], counts[pid])
            assert math.isclose(float(scaled[sid]), counts[pid] / factors[sid], rel_tol=1e-8)
    print(mode, 'verified every raw and normalized cell', len(regions) * len(samples))


def verify(job):
    import pyBigWig
    from tools.slurm_publish_delivery import publish

    plan = json.loads((job / 'plan.json').read_bytes())
    receipt = json.loads((job / 'receipt.json').read_bytes())
    summary = receipt['summary']
    out = job / 'results'
    assert set(receipt['files']) == expected_files(plan['samples'])
    expected_rows = matched.checked_tables(plan, receipt, '1234')
    for path, meta in receipt['files'].items():
        assert (out / path).stat().st_size == meta['bytes'] and sha256(out / path) == meta['sha256']
        if path in expected_rows:
            assert (out / path).read_bytes().count(b'\n') == expected_rows[path], path
    for i, s in enumerate(plan['samples']):
        lib = index(i)
        for role, excluded in [('target', 165), ('igg', 2)]:
            record = summary['libraries'][i][role]
            assert record['excluded'] == excluded
            assert record['retained'] + excluded == s[role + '_fragments']
            with gzip.open(out / f'filtered.{lib}.{role}.fragments.bed.gz', 'rt') as stream:
                assert sum(1 for _ in stream) == record['retained']
            for branch in BRANCHES:
                prefix = f'{branch}.{lib}.{role}'
                with (
                    pyBigWig.open(str(out / (prefix + '.CPM.bw'))) as cpm,
                    pyBigWig.open(str(out / (prefix + '.Spike-in.bw'))) as spike,
                ):
                    n = record['retained' if branch == 'filtered' else 'input']
                    (x,) = cpm.stats('chr1', 111000, 111500, type='max', exact=True)
                    assert bool(x) == (branch == 'unfiltered')
                    (x,) = cpm.stats('chr1', 900000, 1000000, type='max', exact=True)
                    (y,) = spike.stats('chr1', 900000, 1000000, type='max', exact=True)
                    assert x and math.isclose(y / x, n / (100 * s[role + '_spike']), rel_tol=2e-5)
        for mode in MARKS[plan['target']]:
            for branch in BRANCHES:
                rows = (out / f'{branch}.{lib}.{mode}.bed').read_text().splitlines()
                assert any(int(line.split()[1]) < 792500 for line in rows) == (branch == 'unfiltered')
    for mode, details in summary['modes'].items():
        verify_counts(out, mode, plan['samples'], details)
        assert len(details['replicate_qc']['pairs']) == 6
        assert min(details['sides'][k] for k in ('A', 'B')) >= 20
        assert details['input_peaks'] == [f'filtered.{index(i)}.{mode}.bed' for i in range(4)]
        ann = summary['annotations'][f'{mode}.consensus_peaks.bed']
        assert 0 < ann['enhancer'] < ann['peaks']
        assert all(
            any(k.lower().startswith(region) for k in ann['regions'])
            for region in ('promoter', 'exon', 'intron', 'distal intergenic')
        ), ann
        for name, record in details['motifs']['comparisons'].items():
            side = name if name in ('A', 'B') else plan['samples'][int(name[1:]) - 1]['side']
            assert record['background'] == ('B' if side == 'A' else 'A') and record['tested'] > 0
        with (out / f'{mode}.diff_peaks.tsv').open() as f:
            changes = list(csv.DictReader(f, delimiter='\t'))
        assert len(changes) == details['consensus_peaks']
        for side, shift in [('A', 0), ('B', 1)]:
            assert (
                sum(
                    r['side'] == side
                    and round((int(r['start']) - FIRST) / STEP) % 6 == shift
                    and (float(r['log2FC']) > 0) == (side == 'B')
                    for r in changes
                )
                >= 20
            )
        print(mode, details['consensus_peaks'], details['sides'], ann)
    print('Verified', len(receipt['files']), 'files from synthetic libraries and reference.')
    print('Local test publication', publish(job))


if __name__ == '__main__':
    root = Path(sys.argv[1]).resolve()
    root.mkdir(parents=True, exist_ok=True)
    verify(build(root, sys.argv[2]))
