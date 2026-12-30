"""Opt-in native checks. Only tiny synthetic paired-end alignments are used."""
import gzip
import json
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

from cuttag_web.supercomputer_results import confirmed_peak_matches, peak_parameters
from tools import slurm_fastq_worker as worker


def make_bam(path, positions):
    import pysam
    pairs = []
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 1000000}]}
    for i, pos in enumerate(positions):
        for j in range(2):
            seg = pysam.AlignedSegment()
            seg.query_name = 'fixture-' + str(i)
            seg.flag = (99, 147)[j]
            seg.reference_id = seg.next_reference_id = 0
            seg.reference_start = pos + j * 100
            seg.next_reference_start = pos + (1-j) * 100
            seg.mapping_quality = 55
            seg.cigarstring = '50M'
            seg.template_length = 150 if j == 0 else -150
            seg.query_sequence = 'A' * 50
            seg.query_qualities = [30] * 50
            pairs.append(seg)
    with pysam.AlignmentFile(str(path), 'wb', header=header) as out:
        for seg in sorted(pairs, key=lambda r: r.reference_start):
            out.write(seg)
    pysam.index(str(path))


@unittest.skipUnless(os.environ.get('CUTTAG_NATIVE_PROCESSING') == '1', 'requires native bioinformatics tools')
class NativeProcessingTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.job = Path(temp.name).resolve()

    def test_duplicate_flags_fragment_bed_and_signal_agree(self):
        import pyBigWig
        import pysam
        for mode in ('mark', 'remove'):
            for norm in ('CPM', 'Spike-in'):
                with self.subTest(duplicate_mode=mode, normalization=norm):
                    job, sid = self.job / (mode + norm), 'synthetic'
                    plan = dict(target=sid, control='', batch='demo', reference='hg38_noalt', stage='fastq',
                                peak_mode='narrow', duplicate_mode=mode, normalization=norm,
                                spikein_fragments={sid: 20000} if norm == 'Spike-in' else {})
                    plan['peak_setting_revision'] = worker.processing_revision(plan)
                    folder = job / 'results/samples' / sid
                    for p in (folder / 'alignment', folder / 'fragments', folder / 'signal', job / 'workflow/r2'):
                        p.mkdir(parents=True)
                    bam = folder / 'alignment' / f'{sid}.bam'
                    make_bam(bam, [1000 + i * 1000 for i in (0, 0, 1, 2, 3, 3, 4, 5, 6, 7, 8, 9)])
                    bed = folder / 'fragments' / f'{sid}.bed.gz'
                    bed.write_bytes(b'older contents')
                    script = job / 'workflow/r2' / f'host-{sid}.sh'
                    script.write_text(worker.host_recipe(plan, sid))
                    subprocess.run(['/bin/bash', str(script), sid], cwd=job, check=True, timeout=90)
                    worker.record_processing(job, plan, [sid])
                    record = json.loads((job / 'results' / worker.PROCESSING_RECORD).read_bytes())['libraries'][sid]
                    retained, marked = (12, 2) if mode == 'mark' else (10, 0)
                    self.assertEqual([record[k] for k in ('input_fragments', 'effective_fragments', 'marked_fragments')],
                                     [12, retained, marked])
                    with pysam.AlignmentFile(str(bam)) as src:
                        reads = list(src.fetch('chr1'))
                    self.assertEqual(len(reads), 2*retained)
                    self.assertEqual(sum(r.is_duplicate for r in reads), 2*marked)
                    with gzip.open(bed, 'rt') as src:
                        intervals = src.readlines()
                    self.assertEqual(len(intervals), retained)
                    self.assertEqual(intervals.count('chr1\t1000\t1150\n'), 2 if mode == 'mark' else 1)
                    with pyBigWig.open(str(folder / 'signal' / f'{sid}.bw')) as wig:
                        scale = 1e6 / retained if norm == 'CPM' else 0.5
                        for start, mult in [(1000, 2 if mode == 'mark' else 1), (2000, 1)]:
                            height, = wig.stats('chr1', start, start + 50, exact=True)
                            self.assertAlmostEqual(height, scale * mult, delta=scale * 1e-5)

    def test_macs3_bampe_headers_for_both_peak_types_and_control_choices(self):
        peaks = self.job / 'peaks'
        peaks.mkdir()
        make_bam(self.job / 'synthetic.bam', list(range(10000, 10200)) + list(range(50000, 50250)) +
                 list(range(2000, 950000, 2200)))
        make_bam(self.job / 'control.bam', list(range(3000, 950000, 1200)))

        class Local:
            def read(_, name, limit, *, prefix_only):
                return (self.job / name).read_bytes()[:limit]

        for mode in ('narrow', 'broad'):
            for control in (True, False):
                with self.subTest(mode=mode, control=control):
                    stem = 'with_IgG' if control else 'without_IgG'
                    command = ['macs3', 'callpeak', '-t', 'synthetic.bam', '-n', stem, '--outdir', 'peaks',
                               '-f', 'BAMPE', '-g', 'hs', '-q', '0.05']
                    if control:
                        command.extend(['-c', 'control.bam'])
                    if mode == 'broad':
                        command.extend(['--broad', '--broad-cutoff', '0.10'])
                    proc = subprocess.run(command, cwd=self.job, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                          timeout=60, text=True)
                    self.assertEqual(proc.returncode, 0, proc.stdout[-1000:])
                    header = peak_parameters(Local(), stem, expected_bams=('synthetic', 'control' if control else ''))
                    self.assertTrue(confirmed_peak_matches(header, mode))
                    intervals = (peaks / f'{stem}_peaks.{mode}Peak').read_text().splitlines()
                    self.assertTrue(intervals)
                    self.assertEqual(len(intervals[0].split('\t')), 10 if mode == 'narrow' else 9)
