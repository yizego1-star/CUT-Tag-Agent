import hashlib
import json
import tempfile
import unittest
from pathlib import Path, PurePosixPath
from unittest.mock import patch

from cuttag_web.result_packages import ResultPackage, package_ids
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_fastq import FastqJob, find_existing_delivery
from cuttag_web.supercomputer_results import CONFIG, SupercomputerResults, receive_results
from test_supercomputer_results import DisplaySource
from tools import slurm_fastq_worker as worker


class IggPairingTest(unittest.TestCase):
    target = 'test-target'
    control = 'test-igg'
    old_run = 'run-0123456789ab'
    project = PurePosixPath('/test/account/project/TEST_TARGET/Cuttag')
    data = project / 'E100-target'
    control_data = project / 'E101-control'
    history = project / 'results_dedup_original' / target
    bam = f'bam/{target}.hg38.sorted.bam'
    task_dir = f'team/analysis_agent_reruns/{old_run}'

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        config = self.root / CONFIG
        config.parent.mkdir()
        config.write_text(json.dumps({
            'directory': 'team/analysis/results',
            'rerun': {'directory': 'team/analysis_agent_reruns', 'source_job': '100',
                      'partition': 'test', 'cpus': 2, 'memory': '2G', 'time': '01:00:00'},
            'first_pass': {'index': 'reference/hg38', 'gtf': 'reference/genes.gtf',
                           'source_job': '100', 'reference': 'hg38_noalt'},
        }))
        original = self.original = DisplaySource(self.root)
        original.first_pass_run = self.old_run
        original.directory = f'{self.task_dir}/results'
        original.files['samples.tsv'] = (b'sample_id\trole\tigg_sample_id\treference_id\tbatch\n'
                                         b'test-target\ttarget\t\thg38_noalt\tE100\n')
        for name in ('qc.tsv', 'peak_qc.tsv', 'run_manifest.tsv'):
            original.files[name] = b''.join(line for line in original.files[name].splitlines(keepends=True)
                                            if b'test-igg' not in line and b'with_IgG' not in line)
        for kind, name in (('filtered_bam', f'alignment/{self.target}.bam'), ('bam_index', f'alignment/{self.target}.bam.bai'),
                           ('fragments', f'fragments/{self.target}.bed.gz')):
            path = f'samples/{self.target}/{name}'
            original.files[path] = b'fixture'
            original.files['run_manifest.tsv'] += f'{kind}\t{self.target}\t\thg38_noalt\t{path}\t7\n'.encode()
        original.files['provenance/bam_input.json'] = json.dumps({
            'source_bam': str(self.history / self.bam), 'bytes': 100, 'source_batch': 'E100', 'reference': 'hg38_noalt',
        }).encode()
        original.update_checksums()
        self.package_id = receive_results(self.root, original)['package_id']
        previous = {'run_id': self.old_run, 'stage': 'bam', 'target': self.target, 'control': '',
                    'batch': 'E100', 'reference': 'hg38_noalt', 'data': 'project/TEST_TARGET/Cuttag/E100-target',
                    'bam_history': str(self.history), 'bam_bytes': 100}
        self.files = {original.directory: original.files, self.task_dir: {'plan.json': json.dumps(previous).encode()},
                      str(self.history): {self.bam: b'B' * 100}}
        for directory, sample in ((self.data, self.target), (self.control_data, self.control)):
            library = self.files[str(directory)] = {}
            for mate in (1, 2):
                name = f'{sample}_{mate}.fq.gz'
                data = f'{sample} {mate}'.encode()
                library[name] = data
                library[name + '.md5'] = f'{hashlib.md5(data).hexdigest()}  {name}\n'.encode()
        self.work = Workbench(self.root)
        self.payload = {'control_id': self.control, 'directory': str(self.control_data)}

        def read(remote, name, limit, *, prefix_only=False):
            value = self.files[remote.directory][name]
            if len(value) > limit and not prefix_only:
                raise ValueError('fixture read limit')
            return value[:limit]

        def sizes(remote, names):
            files = self.files[remote.directory]
            return {name: len(files[name]) for name in names if name in files}

        for fixture in (
            patch.object(SupercomputerResults, 'connected', return_value=True),
            patch.object(SupercomputerResults, 'control', return_value=True),
            patch.object(SupercomputerResults, 'read_only', return_value=b''),
            patch.object(SupercomputerResults, 'read', autospec=True, side_effect=read),
            patch.object(SupercomputerResults, 'file_sizes', autospec=True, side_effect=sizes),
        ):
            fixture.start()
            self.addCleanup(fixture.stop)

    def check(self, payload=None, *, submit=False):
        return self.work.check_igg_pairing(self.package_id, self.target, self.payload if payload is None else payload, submit=submit)

    def test_missing_files_and_changed_inputs_cannot_submit(self):
        with patch.object(self.work, 'watch_remote_fastq') as watch:
            with self.assertRaisesRegex(ValueError, '超算项目'):
                self.check({**self.payload, 'directory': '/other/project'})
            with self.assertRaisesRegex(ValueError, '配对'):
                self.check({**self.payload, 'confirmed': False, 'pairing_id': '1' * 64}, submit=True)
            name = f'{self.control}_2.fq.gz.md5'
            missing = self.files[str(self.control_data)].pop(name)
            with self.assertRaisesRegex(ValueError, 'test-igg_2'):
                self.check()
            self.files[str(self.control_data)][name] = missing
            approved = self.check()
            self.files[str(self.control_data)][name] = b'0' * 32 + b'  test-igg_2.fq.gz\n'
            with self.assertRaisesRegex(ValueError, '已变化'):
                self.check({**self.payload, 'pairing_id': approved['pairing_id'], 'confirmed': True}, submit=True)
            self.assertFalse(self.work.runs)
            watch.assert_not_called()

    def test_confirmed_pair_reuses_the_original_target_and_queues_once(self):
        original = ResultPackage(self.root, self.package_id)
        self.assertTrue(self.work.result_package_case(original, self.target)['igg_pairing_available'])
        with patch.object(self.work, 'watch_remote_fastq') as watch:
            checked = self.check()
            watch.assert_not_called()
            approved = {**self.payload, 'confirmed': True, 'pairing_id': checked['pairing_id']}
            run = self.check(approved, submit=True)
            self.assertEqual(self.check(approved, submit=True)['id'], run['id'])
            watch.assert_called_once_with(run['id'])
        plan = run['remote_fastq']['plan']
        self.assertEqual(plan['stage'], 'paired_bam')
        self.assertEqual(plan['data'], str(self.data))
        self.assertEqual(plan['bam_history'], str(self.history))
        self.assertEqual((plan['batch'], plan['control_batch']), ('E100', 'E101'))
        self.assertEqual(len(plan['reads']), 4)
        self.assertEqual(package_ids(self.root), [self.package_id])
        job = FastqJob(self.root, plan)
        with patch.object(job.remote, 'completed_packages', return_value=[('original', self.original)]):
            self.assertIsNone(find_existing_delivery(self.root, job.remote, plan))
        job.check_inputs()

    def test_worker_keeps_read_links_in_the_job_and_checks_the_snapshot(self):
        approved = self.check()
        with patch.object(self.work, 'watch_remote_fastq'):
            run = self.check({**self.payload, 'confirmed': True, 'pairing_id': approved['pairing_id']}, submit=True)
        plan = run['remote_fastq']['plan']
        job, target, control = (self.root / name for name in ('job', 'target_batch', 'control_batch'))
        for folder in (job, target, control):
            folder.mkdir()
        for src, folder in ((self.data, target), (self.control_data, control)):
            for name, data in self.files[str(src)].items():
                (folder / name).write_bytes(data)
        staged = worker.stage_approved_reads(job, (self.target, self.control), target, control, plan['reads'])
        self.assertEqual(staged.parent, job)
        self.assertEqual((staged / 'test-target_1.fq.gz').resolve(), target / 'test-target_1.fq.gz')
        self.assertEqual((staged / 'test-igg_1.fq.gz').resolve(), control / 'test-igg_1.fq.gz')
        (control / 'test-igg_1.fq.gz').write_bytes(b'changed')
        with self.assertRaisesRegex(ValueError, '确认时不一致'):
            worker.stage_approved_reads(job, (self.target, self.control), target, control, plan['reads'])

    def test_worker_uses_bam_and_fastq_recipes_and_records_each_batch(self):
        job, project = self.root / 'job', self.root / 'recipes'
        recipes = {
            'scripts/sample.sh': b'source /env/scripts/env.sh\nwait "$raw_pid"\n',
            'workflow/r2/package.py': b'sample_rows.append((s,role,control,"original","reference",layout))\n',
        }
        for name, content in recipes.items():
            path = project / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        with patch.object(worker, 'RECIPES', {name: hashlib.sha256(data).hexdigest() for name, data in recipes.items()}):
            worker.prepare_recipes(job, project, {'stage': 'paired_bam', 'batch': 'E100',
                                                  'control_batch': 'E101', 'reference': 'hg38_noalt'})
        prepared = job / 'workflow/r2'
        self.assertEqual((prepared / 'sample-bam.sh').read_text(), worker.BAM_SAMPLE_RECIPE)
        self.assertIn('check_qc.py', (prepared / 'sample.sh').read_text())
        self.assertIn('("E100" if s == t else "E101")', (prepared / 'package.py').read_text())
