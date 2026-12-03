"""Result intake checks using small synthetic packages and a substitute model."""
import csv
import gzip
import http.client
import json
import struct
import tempfile
import threading
import time
import unittest
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import Mock

from cuttag_web import hospital_pair_review
from cuttag_web.downstream_results import DownstreamResults
from cuttag_web.package_intake import PackageIntake
from cuttag_web.result_packages import PACKAGE_HOME, ResultPackage, TABLES, package_ids, peak_examples
from cuttag_web.server import PAIR_CONTROL, PAIR_TARGET, PROJECT_ROOT, Workbench, handler_for


def write_wig_header(path, length):
    # One chromosome leaf is sufficient for the bounded header check.
    data_offset = 64 + 32 + 4 + 4 + 8
    header = struct.pack('<IHHQQQHHQQIQ', 0x888FFC26, 4, 0, 64, data_offset, data_offset + 1, 0, 0, 0, 0, 0, 0)
    tree = struct.pack('<IIIIQQ', 0x78CA8C91, 1, 4, 8, 1, 0)
    leaf = struct.pack('<BBH4sII', 1, 0, 1, b'chr1', 0, length)
    path.write_bytes(header + tree + leaf + b'\0\0')


def write_bam_headers(path, chrom, length, reads=None):
    header = b'@HD\tVN:1.6\tSO:coordinate\n'
    if reads:
        header += f"@PG\tID:bowtie2\tPN:bowtie2\tCL:'bowtie2 -1 {reads[0]} -2 {reads[1]}'\n".encode()
    name = chrom.encode() + b'\0'
    with gzip.open(path, 'wb') as stream:
        stream.write(struct.pack('<4sI', b'BAM\1', len(header)) + header)
        stream.write(struct.pack('<II', 1, len(name)) + name + struct.pack('<I', length))
    path.with_suffix('.bam.bai').write_bytes(struct.pack('<4sI', b'BAI\1', 1))


class ResultPackagesTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.folder = self.root / PACKAGE_HOME / 'independent-batch'
        self.folder.mkdir(parents=True)

    def test_peak_shortcuts_use_real_overlaps_and_clip_to_the_reference(self):
        old, new = self.folder / 'old.bed', self.folder / 'new.bed'
        old.write_text('chr1 300 500\nchr1 310 320\nchr1 1000 1050\nchr1 0 10\n')
        new.write_text('chr1 1040 1100\nchr1 500 520\nchr1 350 370\nchr1 0 10\n')
        sizes = {'chr1': 1100}
        examples = {row['kind']: row['locus'] for row in peak_examples(old, new, sizes)}
        self.assertEqual(examples, {'added': 'chr1:301-720', 'same': 'chr1:1-210', 'changed': 'chr1:151-570',
                                    'lost': 'chr1:111-520'})
        self.assertEqual(peak_examples(old, old, sizes), [{'kind': 'same', 'locus': 'chr1:1-210'}])
        old.write_text('')
        new.write_text('chr1 1095 1100\n')
        self.assertEqual(peak_examples(new, old, sizes), [{'kind': 'lost', 'locus': 'chr1:896-1100'}])
        self.assertEqual(peak_examples(old, old, sizes), [])

    def table(self, name, rows, *extra):
        with (self.folder / name).open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, TABLES[name] + extra, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)

    def register(self, *entries):
        name = 'run_manifest.tsv'
        with (self.folder / name).open(encoding='utf-8', newline='') as stream:
            reader = csv.DictReader(stream, delimiter='\t')
            fields = list(reader.fieldnames)
            rows = list(reader)
        for entry in entries:
            fields.extend(key for key in entry if key not in fields)
            rows.append({'reference': 'hg38', 'scope': 'whole_genome', **entry})
        self.table(name, rows, *[key for key in fields if key not in TABLES[name]])

    def serve(self, workbench):
        server = ThreadingHTTPServer(('127.0.0.1', 0), handler_for(workbench, PROJECT_ROOT / 'web/dist'))
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)

        def call(path, body=None, headers=None):
            conn = http.client.HTTPConnection('127.0.0.1', server.server_port, timeout=5)
            try:
                conn.request('POST' if body is not None else 'GET', path, body, headers or {})
                response = conn.getresponse()
                return response.status, response.read()
            finally:
                conn.close()

        return call

    def pair_package(self, target, control):
        spikes = ('spikein_addition_stage', 'spikein_dose_pg', 'spikein_cells_per_dose')
        samples = [{'sample_id': sid, 'role': role, 'control_id': control if role == 'target' else '', 'reference': 'hg38',
                    **dict(zip(spikes, ('after_fragmentation', 1, 200000)))}
                   for sid, role in ((target, 'target'), (control, 'igg'))]
        self.table('samples.tsv', samples, *spikes)
        (self.folder / 'genome.sizes').write_text('chr1\t100000\n')
        rows = []

        def put(kind, sid, path, **extra):
            rows.append({'kind': kind, 'sample_id': sid, 'path': path, 'reference': 'hg38', 'scope': 'whole_genome', **extra})

        put('chrom_sizes', '', 'genome.sizes')
        for sid in (target, control):
            path = sid + '.bw'
            write_wig_header(self.folder / path, 100000)
            put('coverage', sid, path, bin_bp=25, normalization='CPM')
        for kind, set_id, igg in (('baseline_peaks', 'base', ''), ('with_igg_peaks', 'adjusted', control)):
            path = set_id + '.bed'
            (self.folder / path).write_text('chr1\t2000\t2040\n')
            put(kind, target, path, control_id=igg, peak_set_id=set_id, peak_mode='narrow', qvalue=0.01, blacklist_applied='false')
        manifest_cols = ('bin_bp', 'normalization', 'control_id', 'peak_set_id', 'peak_mode', 'qvalue', 'blacklist_applied')
        self.table('run_manifest.tsv', rows, *manifest_cols)
        self.table('qc.tsv', [{'sample_id': sid, 'effective_fragments': 1000, 'spikein_fragments': 50}
                              for sid in (target, control)], 'spikein_fragments')
        peak_rows = [{'sample_id': sid, 'peak_set_id': key, 'peak_count': 1, 'total_fragments': 1000,
                      'overlapping_fragments': n, 'frip': n / 1000}
                     for key, a, b in (('base', 50, 40), ('adjusted', 31, 10)) for sid, n in ((target, a), (control, b))]
        self.table('peak_qc.tsv', peak_rows)
        return peak_rows

    def test_imports_a_different_pair_and_keeps_model_scope(self):
        self.pair_package('target-a', 'matched-a')
        self.assertEqual(package_ids(self.root), ['independent-batch'])
        package = ResultPackage(self.root, self.folder.name)
        workbench = Workbench(self.root)
        workbench.model = Mock()
        case = workbench.result_package_case(package, 'target-a')
        self.assertEqual(case['control_id'], 'matched-a')
        self.assertEqual(len(case['view']['tracks']), 4)
        self.assertEqual(case['peak_widths'], {'baseline': 40, 'comparison': 40})
        self.assertEqual(case['comparison']['target']['frip'], .031)
        self.assertEqual(case['evidence_sources']['comparison'][0]['line'], 4)
        self.assertIn('target-a 缺少片段 BED', case['issues'])
        self.assertFalse(case['model_allowed'])
        with self.assertRaisesRegex(ValueError, '尚未登记'):
            workbench.create_result_package_review(self.folder.name, 'target-a')
        workbench.model.review_pair.assert_not_called()

    def test_bad_counts_and_reference_block_a_model_summary(self):
        rows = self.pair_package('target-a', 'matched-a')
        rows[-1]['peak_count'] = 2
        self.table('peak_qc.tsv', rows)
        package = ResultPackage(self.root, self.folder.name)
        case = package.inspect('target-a')
        self.assertIsNone(case['summary'])
        self.assertIn('第 5 行', case['review_issue'])
        write_wig_header(self.folder / 'matched-a.bw', 90000)
        case = package.inspect('target-a')
        self.assertNotIn('igg.bw', ''.join(row['url'] for row in case['view']['tracks']))
        self.assertTrue(any('长度与参考不一致' in issue for issue in case['issues']))

    def test_wrong_pair_and_external_or_symlinked_paths_are_rejected(self):
        self.pair_package('target-a', 'matched-a')
        samples, manifest = self.folder / 'samples.tsv', self.folder / 'run_manifest.tsv'
        original = samples.read_text()
        samples.write_text(original.replace('target-a\ttarget\tmatched-a', 'target-a\ttarget\tmissing'))
        with self.assertRaisesRegex(ValueError, '匹配 IgG 不存在'):
            ResultPackage(self.root, self.folder.name)
        samples.write_text(original)
        registered = manifest.read_text()
        manifest.write_text(registered.replace('target-a.bw', '../target-a.bw'))
        with self.assertRaisesRegex(ValueError, '文件路径越界'):
            ResultPackage(self.root, self.folder.name)
        manifest.write_text(registered.replace('target-a.bw', 'redirect.bw'))
        (self.folder / 'redirect.bw').symlink_to(self.folder / 'target-a.bw')
        with self.assertRaisesRegex(ValueError, '文件路径越界'):
            ResultPackage(self.root, self.folder.name)

    def test_track_only_package_without_qc_tables_still_opens(self):
        self.table('samples.tsv', [{'sample_id': 'track', 'role': 'target', 'reference': 'hg38', 'control_id': 'NA'}])
        self.table('run_manifest.tsv', [
            {'sample_id': '', 'kind': 'chrom_sizes', 'path': 'genome.sizes', 'reference': 'hg38', 'scope': 'whole_genome'},
            {'sample_id': 'track', 'kind': 'coverage', 'path': 'view.bw', 'reference': 'hg38', 'scope': 'whole_genome'},
        ])
        (self.folder / 'genome.sizes').write_text('chr1\t1000\n')
        write_wig_header(self.folder / 'view.bw', 1000)
        case = ResultPackage(self.root, self.folder.name).inspect('track')
        self.assertEqual(len(case['view']['tracks']), 1)
        self.assertIsNone(case['summary'])
        self.assertIn('缺少 qc.tsv', case['issues'])

    def test_intake_falls_back_through_available_entry_points(self):
        self.pair_package('target-a', 'matched-a')
        subject = 'target-a'

        def inspect():
            return PackageIntake(ResultPackage(self.root, self.folder.name)).sample(subject)

        self.assertEqual(inspect()['source'], 'BigWig')
        write_bam_headers(self.folder / 'target.bam', 'chr1', 100000)
        self.register(*[{'sample_id': subject, 'kind': kind, 'path': path} for kind, path in
                        [('bam', 'target.bam'), ('bai', 'target.bam.bai'),
                         ('fastq_r1', 'target.R1.fq'), ('fastq_r2', 'target.R2.fq.gz')]])
        (self.folder / 'target.R1.fq').write_text('@r1\nA\n+\nI\n', encoding='utf-8')
        (self.folder / 'target.R2.fq.gz').write_bytes(b'invalid')
        sample = inspect()
        self.assertEqual(sample['source'], 'BAM')
        self.assertEqual(sample['states']['fastq'], 'invalid')
        with gzip.open(self.folder / 'target.R2.fq.gz', 'wb') as stream:
            stream.write(b'@r2\nT\n+\nI\n')
        self.assertEqual(inspect()['source'], 'FASTQ')

    def test_intake_validates_same_input_for_host_and_spikein_and_counts(self):
        self.pair_package('target-a', 'matched-a')
        sid = 'target-a'
        reads = ('clean1.fq.gz', 'clean2.fq.gz')
        write_bam_headers(self.folder / 'target.bam', 'chr1', 100000, reads)
        write_bam_headers(self.folder / 'spike.bam', 'spike_in', 300, reads)
        (self.folder / 'spike.fa.fai').write_text('spike_in\t300\t10\t60\t61\n', encoding='utf-8')
        for name, n in [('host.stats.txt', 1000), ('spike.stats.txt', 50)]:
            (self.folder / name).write_text(
                f'{2*n} + 0 in total\n{2*n} + 0 primary mapped\n{2*n} + 0 properly paired\n'
                f'{n} + 0 read1\n{n} + 0 read2\n', encoding='utf-8')
        with gzip.open(self.folder / 'tss.matrix.gz', 'wt', encoding='utf-8') as stream:
            stream.write('@' + json.dumps({'ref point': ['TSS'], 'upstream': [100], 'downstream': [100],
                                           'bin size': [50], 'group_boundaries': [0, 2], 'sample_boundaries': [0, 4]}) + '\n')
        kinds = [('bam', 'target.bam'), ('bai', 'target.bam.bai'), ('alignment_qc', 'host.stats.txt'),
                 ('spikein_bam', 'spike.bam'), ('spikein_bai', 'spike.bam.bai'),
                 ('spikein_alignment_qc', 'spike.stats.txt'), ('tss_matrix', 'tss.matrix.gz')]
        self.register(*[{'sample_id': sid, 'kind': kind, 'path': name} for kind, name in kinds],
                      {'sample_id': '', 'kind': 'spikein_reference', 'path': 'spike.fa.fai'})
        intake = PackageIntake(ResultPackage(self.root, self.folder.name))
        valid = intake.sample(sid)
        self.assertEqual((valid['host_fragments'], valid['spikein_fragments']), (1000, 50))
        self.assertEqual(valid['tss'], {'regions': 2, 'upstream_bp': 100, 'downstream_bp': 100, 'bin_bp': 50})

        write_bam_headers(self.folder / 'spike.bam', 'spike_in', 300, ('other.fq.gz', reads[1]))
        invalid = intake.sample(sid)
        self.assertEqual(invalid['states']['spikein'], 'invalid')
        self.assertIsNone(invalid['spikein_fragments'])
        self.assertIn('输入缺少记录或不一致', invalid['issues'][0])

    def test_project_report_includes_all_samples_and_groups(self):
        self.pair_package('target-a', 'matched-a')
        samples = [{'sample_id': sid, 'role': role, 'reference': 'hg38',
                    'control_id': 'matched-a' if role == 'target' else '', 'condition': group, 'biological_replicate': replicate}
                   for sid, role, group, replicate in [('target-a', 'target', 'A', 'R1'), ('target-b', 'target', 'B', 'R1'),
                                                        ('matched-a', 'igg', '', '')]]
        self.table('samples.tsv', samples, 'condition', 'biological_replicate')
        call = self.serve(Workbench(self.root))
        base = f'/api/result-packages/{self.folder.name}'
        status, raw = call(base + '/target-a')
        self.assertEqual(status, 200, raw)
        intake = json.loads(raw)['intake']
        self.assertEqual(intake['design'], {'targets': 2, 'controls': 1, 'conditions': 2, 'targets_with_group_and_replicate': 2})
        status, report = call(base + '/reports/project')
        self.assertEqual(status, 200, report)
        report = report.decode()
        self.assertEqual(report.count('| matched-a | IgG |'), 1)
        self.assertIn('## target-a\n', report)
        self.assertIn('## target-b\n', report)
        self.assertIn('已登记 2 个实验条件', report)

    def test_downstream_preview_and_report_for_synthetic_tables(self):
        self.pair_package('target-a', 'matched-a')
        files = {
            'replicate_qc.tsv': 'sample_a\tsample_b\tcorrelation\ntarget-a\tmatched-a\t0.8\n',
            'consensus_peaks.bed': 'chr1\t2000\t2040\tp1\nchr1\t2100\t2200\tp2\n',
            'counts.tsv': 'peak_id\ttarget-a\tmatched-a\np1\t30\t5\np2\t18\t0\n',
            'diff_peaks.tsv': 'peak_id\tlog2FoldChange\tpadj\tcontrast\np1\t-2\t0.02\tB-A\np2\tNA\tNA\tB-A\n',
            'peak_annotation.tsv': 'peak_id\tregion\tnearest_gene\tdistance_to_tss\np1\tpromoter\tGeneA\t-2\n',
            'motif_enrichment.tsv': 'motif\tfdr\nM1\t0.01\n',
        }
        for filename, content in files.items():
            (self.folder / filename).write_text(content, encoding='utf-8')
        self.register(*[{'sample_id': '', 'kind': Path(filename).stem, 'path': filename} for filename in files])
        call = self.serve(Workbench(self.root))
        prefix = f'/api/result-packages/{self.folder.name}/target-a'
        status, raw = call(prefix + '/downstream')
        self.assertEqual(status, 200, raw)
        results = {row['kind']: row for row in json.loads(raw)['results']}
        self.assertEqual({key for key, row in results.items() if row['status'] == 'ready'}, {Path(name).stem for name in files})
        self.assertEqual(results['pathway_enrichment']['status'], 'missing')
        self.assertEqual(results['counts']['preview'][0], ['p1', '30', '5'])
        self.assertEqual(results['diff_peaks']['columns'], ['peak_id', 'log2FC', 'fdr', 'contrast'])
        self.assertEqual(results['diff_peaks']['preview'][1], ['p2', 'NA', 'NA', 'B-A'])
        self.assertEqual(call(results['counts']['url']), (200, files['counts.tsv'].encode()))
        status, report = call(prefix + '/report')
        self.assertEqual(status, 200)
        report = report.decode()
        self.assertIn('| 组间差异峰 | 已读入 2 行 |', report)
        self.assertIn('| 通路富集（可选） | 待交付 |', report)
        self.assertIn('候选峰和落峰比例', report)

    def test_downstream_rejects_invalid_coordinates_counts_and_peak_ids(self):
        self.pair_package('target-a', 'matched-a')
        template = {
            'consensus_peaks.bed': 'chr1\t2000\t104000\tp1\n',
            'counts.tsv': 'peak_id\ttarget-a\np1\t1.5\n',
            'diff_peaks.tsv': 'peak_id\tlog2FC\tfdr\np2\t-1\t0.1\n',
        }
        for filename, content in template.items():
            (self.folder / filename).write_text(content, encoding='utf-8')
        self.register(*[{'sample_id': 'target-a', 'kind': Path(filename).stem, 'path': filename} for filename in template])
        package = ResultPackage(self.root, self.folder.name)

        def results():
            return {row['kind']: row for row in DownstreamResults(package, 'target-a').inspect()}

        rejected = results()
        self.assertEqual(rejected['consensus_peaks']['status'], 'invalid')
        self.assertIn('请先交付可核对的统一峰集', rejected['counts']['message'])
        (self.folder / 'consensus_peaks.bed').write_text('chr1\t2000\t2040\tp1\n', encoding='utf-8')
        rejected = results()
        self.assertEqual(rejected['counts']['status'], 'invalid')
        self.assertIn('峰编号未在统一峰集登记', rejected['diff_peaks']['message'])
        (self.folder / 'counts.tsv').write_text('peak_id\ttarget-a\np1\t1\n', encoding='utf-8')
        (self.folder / 'diff_peaks.tsv').write_text('peak_id\tlog2FC\tfdr\np1\t1\t1.5\n', encoding='utf-8')
        self.assertEqual(results()['counts']['status'], 'ready')
        self.assertIn('数值范围无效', results()['diff_peaks']['message'])

    def test_http_calculation_handoff_checks_return_before_registering(self):
        peak_rows = self.pair_package(PAIR_TARGET, PAIR_CONTROL)
        workbench = Workbench(self.root)
        workbench.model = Mock()
        workbench.model.pair_review_allowed.return_value = True
        workbench.drive_track_review = Mock()
        package = ResultPackage(self.root, self.folder.name)
        old = workbench.result_package_case(package, PAIR_TARGET)
        run_id = 'run-ab0011223344'
        run = {'id': run_id, 'mode': 'review', 'name': '交接验收测试', 'paired_review': True,
               'paired_adaptive': True, 'status': 'awaiting_rerun', 'sample_id': PAIR_TARGET, 'events': [],
               'track_review': {'status': 'awaiting_rerun', 'evidence': {**old['summary'], 'comparison': old['comparison']},
                                'answer': {'decision': {'action': 'tune_igg_qvalue', 'qvalue': .02}}}}
        workbench.runs[run_id] = run
        call = self.serve(workbench)
        prefix = f'/api/result-packages/{self.folder.name}/{PAIR_TARGET}'
        handoff = f'/api/runs/{run_id}/calculation-handoff'
        headers = {'Content-Type': 'application/json'}
        self.assertNotEqual(call(handoff)[0], 200)
        status, data = call(handoff, '{}', headers)
        self.assertEqual(status, 200, data)
        self.assertEqual(json.loads(data)['status'], 'awaiting_external_results')
        self.assertEqual(call(handoff, '{}', headers), (status, data))
        self.assertIn(f'source_run_id={run_id}', call(handoff)[1].decode())
        self.assertEqual(call(prefix + '/record-return', '{}', headers)[0], 400)

        (self.folder / 'tuned.bed').write_text('chr1\t2010\t2060\n', encoding='utf-8')
        self.register({'sample_id': PAIR_TARGET, 'kind': 'rerun_peaks', 'path': 'tuned.bed', 'control_id': PAIR_CONTROL,
                       'peak_set_id': 'tuned', 'peak_mode': 'narrow', 'qvalue': .005, 'blacklist_applied': 'false',
                       'source_run_id': run_id, 'exit_code': 0})
        self.table('peak_qc.tsv', [*peak_rows, *[
            {**row, 'peak_set_id': 'tuned', 'overlapping_fragments': overlaps, 'frip': overlaps / 1000}
            for row, overlaps in zip(peak_rows[-2:], (40, 15))
        ]])
        status, data = call(prefix + '/igv-view')
        self.assertEqual(status, 200)
        self.assertNotIn('/files/rerun.bed', data.decode())
        self.assertEqual(json.loads(data)['comparison'], 'igg')
        self.assertEqual(call(prefix + '/igv-view?comparison=rerun')[0], 404)
        self.assertEqual(call(prefix + '/record-return', '{}', headers)[0], 400)
        manifest = self.folder / 'run_manifest.tsv'
        manifest.write_text(manifest.read_text(encoding='utf-8').replace('\t0.005\t', '\t0.02\t'), encoding='utf-8')
        status, data = call(prefix)
        self.assertEqual(status, 200)
        case = json.loads(data)
        self.assertEqual(case['summary'], old['summary'])
        self.assertTrue(case['rerun']['can_record'])
        self.assertEqual(case['rerun']['after']['igg']['frip'], .015)
        self.assertEqual(len(case['view']['tracks']), 5)
        status, data = call(prefix + '/igv-view?comparison=rerun')
        self.assertEqual(status, 200)
        self.assertEqual(json.loads(data)['comparison'], 'rerun')
        self.assertTrue(json.loads(data)['peak_examples'])

        status, data = call(prefix + '/record-return', '{}', headers)
        self.assertEqual(status, 200, data)
        self.assertEqual(json.loads(data)['status'], 'external_results_received')
        self.assertEqual(call(prefix + '/record-return', '{}', headers), (status, data))
        self.assertFalse(json.loads(call(prefix)[1])['rerun']['can_record'])
        self.assertIn('已登记计算回传', call(prefix + '/report')[1].decode())
        workbench.drive_track_review.assert_not_called()
        workbench.model.review_pair.assert_not_called()

    def test_http_review_reads_imported_numbers_and_pins_table_sources(self):
        self.pair_package(PAIR_TARGET, PAIR_CONTROL)
        workbench = Workbench(self.root)
        model = workbench.model = Mock()
        model.pair_review_allowed.return_value = True
        model.status.return_value = {'model_connected': True}
        requests = []

        def substitute(payload, sent):
            hospital_pair_review.validate_payload(payload)
            requests.append(payload)
            sent()
            action, group = ('keep', 'comparison') if 'comparison' in payload else ('compare_igg', 'baseline')
            decision = {'action': action, 'bin_size': None, 'assessment': '测试复核', 'reason': '按输入表对照',
                        'missing_information': [], 'evidence_used': [group]}
            return {'decision': hospital_pair_review.validate_decision(decision, payload)}

        model.review_pair.side_effect = substitute
        call = self.serve(workbench)

        prefix = f'/api/result-packages/{self.folder.name}/{PAIR_TARGET}'
        status, data = call(prefix + '/files/target.bw', headers={'Range': 'bytes=0-3'})
        self.assertEqual((status, data), (206, b'\x26\xfc\x8f\x88'))
        self.assertEqual(call(prefix + '/files/analysis.bam')[0], 404)
        status, response = call(prefix + '/review', '{}', {'Content-Type': 'application/json'})
        self.assertEqual(status, 201, response)
        run_id = json.loads(response)['id']
        deadline = time.monotonic() + 3
        while workbench.get_run(run_id)['status'] in ('queued', 'running') and time.monotonic() < deadline:
            time.sleep(.01)
        run = workbench.get_run(run_id)
        self.assertEqual(run['status'], 'completed_review')
        review = run['track_review']
        self.assertEqual(review['sent_summaries'], requests)
        self.assertEqual(review['sent_summaries'][-1]['comparison']['target']['frip'], .031)
        row = review['evidence_sources']['comparison'][0]
        self.assertEqual((row['table'], row['line'], row['values']['overlapping_fragments']), ('peak_qc.tsv', 4, '31'))
        self.assertNotIn(PAIR_TARGET, json.dumps(requests))
        self.assertEqual(review['full_pipeline_executions'], 0)

        decision_path = f'/api/runs/{run_id}/review-decision'
        headers = {'Content-Type': 'application/json'}
        self.assertEqual(call(decision_path, '{"accept": "true"}', headers)[0], 400)
        status, body = call(decision_path, '{"accept": true}', headers)
        self.assertEqual(status, 200)
        recorded = json.loads(body)
        self.assertTrue(recorded['human_review']['accepted'])
        self.assertEqual(recorded['status'], 'completed_review')
        self.assertEqual(recorded['track_review'], review)
        self.assertEqual(json.loads(call(decision_path, '{"accept": true}', headers)[1])['events'], recorded['events'])
        self.assertEqual(call(decision_path, '{"accept": false}', headers)[0], 400)
        self.assertEqual(Workbench(self.root).get_run(run_id)['human_review'], recorded['human_review'])
        self.assertEqual(len(requests), 2)
