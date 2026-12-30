"""Check track identity, coordinates, scaling and per-BED provenance without any network."""
import gzip
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web import track_comparison as tc
from cuttag_web.result_packages import PACKAGE_HOME, ResultPackage
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_files import RemoteDirectory
from cuttag_web.supercomputer_results import receive_results
from test_supercomputer_results import DisplaySource


class TrackComparisonTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.app = Workbench(self.root)
        self.folder = self.root / PACKAGE_HOME / 'synthetic-demo'
        shutil.copytree(Path(__file__).resolve().parents[1] / 'examples/synthetic-demo', self.folder)
        self.catalog = tc.catalog_tracks(self.app)
        self.ids = [r['id'] for r in self.catalog['tracks']]
        self.request = dict(ids=self.ids, locus='chrDemo:1-8,000', scale='matched', peaks='both', genes=True)

    def test_comparison_uses_only_checked_tracks_and_selected_order(self):
        self.assertEqual(len(self.ids), 2)
        self.assertFalse(self.catalog['errors'])
        view = tc.comparison(self.app, {**self.request, 'ids': self.ids[::-1]})
        self.assertEqual(view['loci'], ['chrDemo:1-8000'])
        self.assertFalse(view['genes'])
        self.assertEqual([t['url'].split('/')[-1] for t in view['tracks']],
                         ['igg.bw', 'target.bw', 'baseline.bed', 'with-igg.bed'])
        self.assertEqual([t['index'] for t in view['tracks']], [0, 1, 1, 1])
        self.assertEqual({t['autoscaleGroup'] for t in view['tracks'][:2]}, {'Y1'})
        self.assertEqual(view['tracks'][2]['rule']['control'], '')
        self.assertEqual(view['tracks'][3]['rule']['control'], 'synthetic-igg')
        self.assertEqual(float(view['tracks'][3]['rule']['qvalue']), .01)
        self.assertNotIn('caller', view['tracks'][3]['rule'])
        for scale in ('target', 'independent'):
            view = tc.comparison(self.app, {**self.request, 'scale': scale, 'peaks': 'none'})
            self.assertEqual([t['autoscaleGroup'] for t in view['tracks']], ['Y1', 'Y2'])

    def test_reject_duplicates_unknown_versions_bad_locations_and_user_urls(self):
        for update in (dict(ids=self.ids[:1]), dict(ids=[self.ids[0]]*2), dict(ids=[self.ids[0], 'https://invalid/x']),
                       dict(ids=self.ids+['/anything']), dict(locus='chrDemo:0-32'), dict(locus='chrDemo:1-8001'),
                       dict(locus='chrDemo:2-1'), dict(locus='chrDemo:2,2-3'), dict(locus='RARB'),
                       dict(locus='chr1:1-5'), dict(genes='yes'), dict(scale='forced'), dict(peaks='custom'),
                       dict(reference='file:///ignored'), dict(ids=['x']*17)):
            with self.subTest(update=update), self.assertRaises(ValueError):
                tc.comparison(self.app, {**self.request, **update})
        (self.folder / 'igg.bw').unlink()
        with self.assertRaisesRegex(ValueError, '未通过核验'):
            tc.comparison(self.app, self.request)

    def test_prevent_reference_mismatch_and_separate_different_units_or_processing(self):
        other = self.root / PACKAGE_HOME / 'second'
        shutil.copytree(self.folder, other)
        for path in other.glob('*.tsv'):
            path.write_text(path.read_text().replace('synthetic-target','another').replace('synthetic-igg','other-igg'))
        ids = [self.ids[0], 'second/another/target']
        manifest = other / 'run_manifest.tsv'
        base = manifest.read_text()
        for norm, dup in [('Spike-in', ''), ('CPM', 'mark')]:
            lines = base.replace('CPM', norm).splitlines()
            manifest.write_text('\n'.join(line+'\t'+('duplicate_mode' if i == 0 else dup)
                                           for i, line in enumerate(lines))+'\n')
            view = tc.comparison(self.app, {**self.request, 'ids': ids, 'peaks': 'auto'})
            self.assertEqual([t.get('autoscaleGroup') for t in view['tracks']], ['Y1', None, 'Y2', None])
            self.assertIn('纵轴分组不同', view['warnings'][0])
            self.assertEqual(len(view['warnings']), 2 if norm == 'Spike-in' else 1)
        for path in other.glob('*.tsv'):
            path.write_text(path.read_text().replace('demo-ref','different-ref'))
        with self.assertRaisesRegex(ValueError, '参考基因组'):
            tc.comparison(self.app, {**self.request, 'ids': ids})

    def test_remote_cached_package_uses_checked_manifest_with_no_network_or_extra_fields(self):
        source = DisplaySource(self.root)
        source.files['samples.tsv'] = source.files['samples.tsv'].replace(b'reference_id\n', b'reference_id\tbatch\n').replace(
            b'hg38_noalt\n', b'hg38_noalt\tE100\n')
        source.update_checksums()
        result = receive_results(self.root, source)
        with patch.object(RemoteDirectory, 'read_only', side_effect=AssertionError('unexpected SSH')):
            catalog = tc.catalog_tracks(self.app)
            self.assertFalse(catalog['errors'])
            ready = [item for item in catalog['tracks'] if item['remote']]
            self.assertEqual(len(ready), 2)
            self.assertNotIn('ssh_identity', json.dumps(ready))
            self.assertNotIn('directory', json.dumps(ready))
            view = tc.comparison(self.app, {**self.request, 'ids': [t['id'] for t in ready], 'locus':'1:20-35'})
            self.assertEqual(view['loci'], ['chr1:20-35'])
            package = ResultPackage(self.root, result['package_id'])
            case = self.app.result_package_case(package, 'test-target')
            for tracks in (view['tracks'], case['view']['tracks']):
                rules = [t['rule'] for t in tracks if t['format'] == 'bed']
                self.assertEqual(len(rules), 2)
                for rule in rules:
                    self.assertEqual((rule['caller'], rule['input'], rule['qvalue']), ('MACS3', 'BAMPE', '0.05'))
                    self.assertEqual(rule['tool_version'], '3.0.3')
                    self.assertNotIn('broad_cutoff', rule)

    def test_offline_gene_mapping_and_coordinate_boundaries(self):
        sizes = {'chr1':248956422, 'chr3':198295559, 'chr6':170805979}
        for symbol in ('RARB', 'SOX2', 'POU5F1'):
            locus = tc.locus_for(symbol.lower(), sizes, True)
            self.assertRegex(locus, r'^chr[36]:\d+-\d+$')
            self.assertEqual(tc.locus_for(locus, sizes, True), locus)
            self.assertEqual(tc.locus_for(tc.DEFAULT_LOCI[symbol], sizes, True), tc.DEFAULT_LOCI[symbol])
        self.assertEqual(tc.locus_for('3:1-198,295,559', sizes, True), 'chr3:1-198295559')
        with self.assertRaisesRegex(ValueError, '没有匹配'):
            tc.locus_for('Not_A_Real_Symbol', sizes, True)
        with self.assertRaisesRegex(ValueError, '多个位置'), patch.object(tc, 'gene_index', return_value={
                'DUP': [('chr1', 100, 200), ('chr3', 103, 203)]}):
            tc.locus_for('DUP', sizes, True)
        with gzip.open(tc.ANNOTATIONS, 'rt') as stream:
            lines = stream.readlines()
        self.assertGreater(len(lines), 19000)
        self.assertTrue(all(len(line.split('\t')) == 12 for line in lines))

    def test_refseq_all_covers_the_example_and_uses_its_own_gene_index(self):
        sizes = {'chr3':198295559, 'chr7':159345973, 'chr11':135086622}
        self.assertGreater(len(tc.gene_index('all')), 42000)
        self.assertIn(('chr3', 24829320, 25597932), tc.gene_index('all')['RARB'])
        for symbol, chrom in [('RARB', 'chr3'), ('HOXA9', 'chr7'), ('malat1', 'chr11')]:
            locus = tc.locus_for(symbol, sizes, True, 'all')
            self.assertTrue(locus.startswith(chrom + ':'))
            self.assertEqual(tc.locus_for(locus, sizes, True), locus)
        with gzip.open(str(tc.ALL_ANNOTATIONS) + '.tbi', 'rb') as stream:
            self.assertEqual(stream.read(4), b'TBI\x01')
        with self.assertRaisesRegex(ValueError, 'RefSeq All'):
            tc.locus_for('unknown-gene', sizes, True, 'all')

    def test_same_reference_name_with_different_chromosome_lengths_cannot_be_aligned(self):
        source = tc._inventory(self.app)[0]
        entry, sizes, base = source[self.ids[1]]
        source[self.ids[1]] = (entry, dict(sizes, chrDemo=8001), base)
        with patch.object(tc, '_inventory', return_value=(source, [])), self.assertRaisesRegex(ValueError, '染色体长度'):
            tc.comparison(self.app, self.request)
