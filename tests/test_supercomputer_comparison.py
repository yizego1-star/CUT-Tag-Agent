import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web.result_packages import PACKAGE_HOME, ResultPackage
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_comparison import options
from cuttag_web.supercomputer_files import CONFIG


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
