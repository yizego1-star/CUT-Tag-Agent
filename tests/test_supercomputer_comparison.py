import json
import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web.result_packages import PACKAGE_HOME, ResultPackage
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_comparison import comparison_plan, options
from cuttag_web.supercomputer_files import CONFIG
from tools.slurm_peak_comparison_worker import descriptive_table
from tools.slurm_publish_delivery import digest, publish


class SupercomputerComparisonTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        config = self.root / CONFIG
        config.parent.mkdir()
        config.write_text(json.dumps({'directory': 'team/project/results', 'rerun': {
            'directory': 'team/project_agent_reruns', 'partition': 'cpu', 'cpus': 4,
            'memory': '4G', 'time': '01:00:00', 'source_job': '100',
        }}))
        self.first = self.delivery('sample-a', 'CHD8', 'a')
        self.second = self.delivery('sample-b', 'chd8', 'b')
        self.different = self.delivery('sample-c', 'H3K4me1', 'c')

    def delivery(self, sample, target, digit):
        package_id = f'{sample}-{digit * 12}'
        folder = self.root / PACKAGE_HOME / package_id
        folder.mkdir(parents=True)
        files = {
            'samples.tsv': 'sample_id\trole\tcontrol_id\treference\tlayout\ttarget\n'
                           f'{sample}\ttarget\t\thg38_noalt\tpaired-end\t{target}\n',
            'run_manifest.tsv': 'sample_id\tkind\tpath\treference\tscope\tpeak_set_id\tpeak_mode\tqvalue\ttool_version\tnormalization\tbin_bp\n'
                                f'{sample}\tbaseline_peaks\tpeaks.bed\thg38_noalt\twhole_genome\twithout_IgG\tnarrow\t0.05\t3.0.3\t\t\n'
                                f'{sample}\tcoverage\ttrack.bw\thg38_noalt\twhole_genome\t\t\t\t\tCPM\t25\n'
                                '\tchrom_sizes\tchrom.sizes\thg38_noalt\twhole_genome\t\t\t\t\t\t\n',
            'chrom.sizes': 'chr1\t1000\n',
            'qc.tsv': f'sample_id\teffective_fragments\n{sample}\t100\n',
            'peak_qc.tsv': 'peak_set_id\tsample_id\tpeak_count\toverlapping_fragments\ttotal_fragments\tfrip\n'
                           f'without_IgG\t{sample}\t1\t20\t100\t0.2\n',
            'source.json': json.dumps({'source': 'supercomputer', 'digest': digit * 64,
                                       'retained': {sample: ['bam', 'bai']}}),
        }
        for name, content in files.items():
            (folder / name).write_text(content)
        return package_id

    def test_different_targets_are_excluded_and_rejected(self):
        workbench = Workbench(self.root)
        first = ResultPackage(self.root, self.first)
        self.assertEqual([row['package_id'] for row in options(first, 'sample-a', workbench.comparison_experiment)],
                         [self.second])
        with self.assertRaisesRegex(ValueError, '同一靶点'):
            workbench.start_remote_comparison(self.first, 'sample-a', self.different)

    def test_repeat_label_requires_verified_biological_design(self):
        metadata = {
            s: {'condition': 'same', 'group': 'A', 'biological_replicate': s, 'replicate_confirmed': True}
            for s in ('sample-a', 'sample-b')
        }

        def label():
            plan, _ = comparison_plan(
                ResultPackage(self.root, self.first), 'sample-a', self.second, lambda package, sid: metadata[sid]
            )
            return plan['comparison_label']

        self.assertIn('已核对同组独立', label())
        metadata['sample-b']['group'] = 'B'
        self.assertIn('探索性', label())
        metadata['sample-b']['group'] = 'A'
        metadata['sample-b']['condition'] = 'induced'
        self.assertIn('实验条件有差别', label())
        metadata['sample-b'].update(condition='same', biological_replicate='sample-a')
        self.assertIn('探索性', label())
        metadata['sample-b'].update(biological_replicate='sample-b', replicate_confirmed=False)
        self.assertIn('探索性', label())

    def test_configured_comparison_is_reusable_and_rejects_mismatched_targets(self):
        path = self.root / CONFIG
        config = json.loads(path.read_text())
        samples = [
            dict(
                group=s,
                batch='batch1',
                condition='treatment',
                sample_id=s,
                bam_bytes=10,
                antibody='ab1',
                history='/input/' + s,
                target='mark',
            )
            for s in ('A', 'B')
        ]
        config.update(history_comparisons={'pair': {'samples': samples}}, publish_delivery=True)
        path.write_text(json.dumps(config))
        work = Workbench(self.root)
        with (
            patch.object(work, 'watch_remote_comparison') as start,
            patch('cuttag_web.server.SupercomputerSSH.control', return_value=True),
        ):
            first = work.start_history_comparison('pair')
            self.assertEqual(work.start_history_comparison('pair')['id'], first['id'])
            start.assert_called_once_with(first['id'])
            self.assertIn('探索性', work.history_comparison_options()[0]['label'])
            self.assertTrue(first['remote_comparison']['plan']['publish_delivery'])
            with self.assertRaises(ValueError):
                work.start_history_comparison('unregistered')
            samples[1]['target'] = 'other'
            path.write_text(json.dumps(config))
            with self.assertRaises(ValueError):
                work.start_history_comparison('pair')

    def test_direction_uses_library_size_and_preserves_zeroes(self):
        (self.root / 'counts.tsv').write_text('peak_id\ta\tb\np1\t1\t2\np2\t0\t0\np3\t0\t1\n')
        (self.root / 'consensus_peaks.bed').write_text('chr1\t0\t5\tp1\nchr1\t10\t15\tp2\nchr1\t20\t25\tp3\n')
        directions = descriptive_table(self.root, [dict(effective_fragments=n) for n in (10, 40)])
        self.assertEqual(directions, dict(A=1, B=1, equal=1))
        with (self.root / 'descriptive_peaks.tsv').open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual([float(r['CPM_B_minus_A']) for r in rows], [-50000, 0, 25000])
        self.assertTrue(set(rows[0]).isdisjoint({'pvalue', 'fdr', 'padj'}))

    def test_published_tar_is_verified_and_can_be_retried(self):
        delivery = self.root / 'project/delivery'
        delivery.mkdir(parents=True)
        job = self.root / 'project_agent_reruns/run-000000000000'
        (job / 'results').mkdir(parents=True)
        table = job / 'results/counts.tsv'
        table.write_text('result')
        receipt = {
            'summary': {'sample_ids': ['a', 'b'], 'job_id': '12'},
            'files': {'counts.tsv': {'sha256': digest(table)}},
        }
        (job / 'worker.job').write_text('12')
        (job / 'receipt.json').write_text(json.dumps(receipt))
        first = publish(job)
        self.assertEqual(first, publish(job))
        self.assertEqual(first['sha256'], digest(delivery / first['archive']))
        table.write_text('changed')
        with self.assertRaisesRegex(ValueError, '校验失败'):
            publish(job)
        self.assertEqual(first['sha256'], digest(delivery / first['archive']))

    def test_reversed_selection_reuses_run_and_resumes_same_slurm_job(self):
        workbench = Workbench(self.root)
        with patch.object(Workbench, 'watch_remote_comparison') as watch, \
                patch('cuttag_web.server.SupercomputerSSH.control', return_value=True):
            run = workbench.start_remote_comparison(self.first, 'sample-a', self.second)
            same = workbench.start_remote_comparison(self.second, 'sample-b', self.first)
            self.assertEqual(run['id'], same['id'])
            watch.assert_called_once_with(run['id'])
            workbench.runs[run['id']]['remote_comparison']['job_id'] = '123'
            workbench.save(workbench.runs[run['id']])
            watch.reset_mock()
            restored = Workbench(self.root)
            watch.assert_called_once_with(run['id'])

        with patch('cuttag_web.server.remote_comparison.ComparisonJob') as comparison:
            job = comparison.return_value
            job.status.return_value = 'COMPLETED'
            job.collect.return_value = {'package_id': 'comparison-example', 'summary': {'consensus_peaks': 5}}
            restored.drive_remote_comparison(run['id'])
            job.submit.assert_not_called()
            job.collect.assert_called_once_with('123', [self.first, self.second])

        result = restored.get_run(run['id'])
        self.assertEqual(result['status'], 'external_results_received')
        self.assertEqual(result['remote_comparison']['stages_complete'], 3)
        self.assertEqual(result['result_package'], 'comparison-example')
        self.assertEqual(result['actual_model_requests'], 0)
