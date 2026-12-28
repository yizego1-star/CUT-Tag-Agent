import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web import differential, sample_library
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_files import CONFIG
from tools.differential_design import digest


class DifferentialTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        samples = [
            dict(
                sample_id=f'{group}{i}',
                history=f'/team/input/{group}{i}',
                bam_bytes=20,
                group=group,
                condition='control',
                batch=f'batch{i}',
                protocol='method',
                antibody='antibody',
                target='mark',
            )
            for group in ('X', 'Y')
            for i in (1, 2, 3)
        ]
        cfg = {
            'directory': 'team/project/results',
            'rerun': {
                'directory': 'team/project_agent_reruns',
                'partition': 'cpu',
                'cpus': 4,
                'memory': '4G',
                'time': '01:00:00',
                'source_job': '100',
            },
            'differential': {'rscript': '/team/software/Rscript', 'samples': samples},
        }
        (self.root / CONFIG).parent.mkdir()
        (self.root / CONFIG).write_text(json.dumps(cfg))
        self.app = Workbench(self.root)
        records = self.app.differential_options()['samples']
        entries = []
        for row in records:
            row.pop('target')
            entries.append(
                {
                    **row,
                    'side': 'A' if row['group'] == 'X' else 'B',
                    'biological_replicate': 'bio-' + row['sample_id'],
                }
            )
        self.request = dict(mode='confirmed', confirmed=True, samples=entries)
        ref = self.root / '.local/reference/GO_Biological_Process_2025.gmt'
        ref.parent.mkdir()
        ref.write_bytes(b'synthetic-gmt')
        mock = patch.object(differential, 'GO_SHA', hashlib.sha256(ref.read_bytes()).hexdigest())
        mock.start()
        self.addCleanup(mock.stop)

    def plan(self, request):
        return differential.plan(self.root, request, self.app.comparison_experiment)

    def test_version_trials_do_not_change_differential_inputs_or_allow_mixed_duplicate_policies(self):
        with patch.object(differential, 'package_ids', return_value=['trial']), \
                patch.object(differential, 'ResultPackage') as package, \
                patch.object(differential, 'delivery') as read:
            package.return_value.supercomputer = {'version_of': 'original'}
            differential.inventory(self.root, self.app.comparison_experiment)
            read.assert_not_called()
        samples = differential.confirmed_samples(self.root, self.request['samples'], self.app.comparison_experiment)
        for mode in ('mark', 'remove'):
            selected = [dict(row, duplicate_mode=mode) for row in samples]
            self.assertEqual(differential.validate(selected), differential.validate(samples))
        for mode in ('mark', ''):
            selected[0]['duplicate_mode'] = mode
            with self.assertRaisesRegex(ValueError, '重复处理方式'):
                differential.validate(selected)

    def test_supplemented_sample_persists_without_becoming_a_computational_input(self):
        path = self.root / '.local/experiment_catalog.json'
        suggestion = dict(title='Candidate', sample_ids=['X1'], note='check source')
        path.write_text(json.dumps(dict(id='team', samples={}, suggestions=[suggestion])))
        row = dict(sample_id='New1', target='mark', batch='batch1')
        sample_library.register_sample(self.app, row)
        with self.assertRaisesRegex(ValueError, '已在样本库'):
            sample_library.register_sample(self.app, {**row, 'sample_id': 'new1'})
        app = Workbench(self.root)
        library = sample_library.library(app)
        self.assertEqual(library['suggestions'], [suggestion])
        sample = next(r for r in library['samples'] if r['sampleId'] == 'New1')
        self.assertFalse(sample['originals'] or sample['history_registered'] or sample['verification']['confirmed'])
        self.assertNotIn('New1', [s['sample_id'] for s in app.differential_options()['samples']])
        change = dict(values={'group': 'X', 'biological_replicate': '待确认'},
                      confirmed=['biological_replicates'], revision=sample['verification']['revision'],
                      keep_images=[], new_images=[])
        with self.assertRaisesRegex(ValueError, '独立来源编号'):
            app.sample_context('New1', changes=change)
        change['values']['biological_replicate'] = 'culture-12'
        app.sample_context('New1', changes=change)
        self.assertEqual(sample_library.confirmations(app)[0]['biological_replicate'], 'culture-12')
        cfg = json.loads((self.root / CONFIG).read_text())
        cfg['differential']['samples'].append(dict(row, history='/team/input/New1', bam_bytes=24))
        (self.root / CONFIG).write_text(json.dumps(cfg))
        self.assertEqual(next(s for s in app.differential_options()['samples'] if s['sample_id']=='New1')['group'], 'X')
        self.assertFalse(app.runs)

    def test_preflight_uses_submission_design_checks_without_starting_a_job(self):
        def check(entries):
            return differential.validate(differential.confirmed_samples(self.root, entries, self.app.comparison_experiment))
        entries = self.request['samples']
        self.assertEqual(check(entries), self.plan(self.request)['formula'])
        with self.assertRaisesRegex(ValueError, '至少'):
            check(entries[:2])
        repeated = copy.deepcopy(entries)
        repeated[-1]['biological_replicate'] = repeated[0]['biological_replicate'].upper()
        with self.assertRaisesRegex(ValueError, '重复'):
            check(repeated)
        self.assertFalse(self.app.runs)

    def test_library_verification_updates_history_design_and_invalidates_stale_form(self):
        sample = self.request['samples'][0]
        sid = sample['sample_id']
        row = dict(alias='lab-1', batch=sample['batch'], cell_type='source')
        sheet = {
            'id': 'study',
            'samples': {sid: row},
            'suggestions': [{'sample_ids': [sid], 'note': 'provisional'}],
        }
        (self.root / '.local/experiment_catalog.json').write_text(json.dumps(sheet))
        before = self.app.sample_context(sid)
        self.assertEqual(before['confirmed'], [])
        change = dict(
            values={'group': 'verified'},
            confirmed=['biological_replicates'],
            revision=before['revision'],
            keep_images=[],
            new_images=[],
        )
        with self.assertRaisesRegex(ValueError, '独立来源编号'):
            self.app.sample_context(sid, changes=change)
        change['values']['biological_replicate'] = 'bio-1'
        self.app.sample_context(sid, changes=change)
        app = Workbench(self.root)
        rows = app.differential_options()['samples']
        verified = next(row for row in rows if row['sample_id'] == sid)
        self.assertEqual(verified['biological_replicate'], 'bio-1')
        self.assertEqual(verified['group'], 'verified')
        with self.assertRaisesRegex(ValueError, '已变化'):
            self.plan(self.request)
        self.assertEqual([r['sample_id'] for r in sample_library.confirmations(app)], [sid])

    def test_confirmed_multisample_request_is_stable_and_resumes(self):
        with (
            patch.object(Workbench, 'watch_remote_comparison') as watch,
            patch('cuttag_web.server.SupercomputerSSH.control', return_value=True),
        ):
            run = self.app.start_differential(self.request)
            plan = run['remote_comparison']['plan']
            self.assertFalse(plan['synthetic'])
            self.assertEqual(len(plan['samples']), 6)
            self.assertEqual(plan['formula'], '~ batch + side')
            self.assertEqual(plan['design_digest'], digest(plan['samples']))
            self.request['samples'].reverse()
            self.assertEqual(self.app.start_differential(self.request)['id'], run['id'])
            watch.assert_called_once_with(run['id'])
            self.app.runs[run['id']]['remote_comparison']['job_id'] = '123'
            self.app.save(self.app.runs[run['id']])
            app = Workbench(self.root)
        with patch.object(differential, 'Job') as job:
            job.return_value.status.return_value = 'COMPLETED'
            job.return_value.collect.return_value = dict(package_id=None, summary={'consensus_peaks': 10})
            app.drive_remote_comparison(run['id'])
            job.return_value.submit.assert_not_called()
            job.return_value.collect.assert_called_once_with('123', [])
        result = app.get_run(run['id'])
        self.assertEqual(result['status'], 'external_results_received')
        self.assertEqual(result['remote_comparison']['stages_complete'], 3)
        self.assertEqual(result['actual_model_requests'], 0)

    def test_confirmation_and_replication_required(self):
        bad = [
            {**self.request, 'confirmed': False},
            {**self.request, 'confirmed': 'yes'},
            {**self.request, 'samples': self.request['samples'][2:]},
        ]
        for fields in (
            {'biological_replicate': '未知'},
            {'biological_replicate': 'bio-X2'},
            {'revision': 'bad'},
            {'history': '/other'},
            {'sample_id': 'not-registered'},
            {'condition': 'other'},
            {'group': 'other'},
            {'protocol': 'other'},
            {'antibody': 'other'},
        ):
            item = copy.deepcopy(self.request)
            item['samples'][0].update(fields)
            bad.append(item)
        for request in bad:
            with self.subTest(req=request), self.assertRaises(ValueError):
                self.plan(request)

    def test_confounded_batch_and_residual_degrees_of_freedom(self):
        for batches in (['X'] * 3 + ['Y'] * 3, ['1', '2', '3', '3', '4', '5']):
            for row, b in zip(self.request['samples'], batches):
                row['batch'] = b
            with self.assertRaisesRegex(ValueError, '批次'):
                self.plan(self.request)
        for row in self.request['samples']:
            row['batch'] = 'single'
        self.assertEqual(self.plan(self.request)['formula'], '~ side')

    def test_synthetic_has_separate_sample_ids_and_rejects_extra_parameters(self):
        plan = self.plan({'mode': 'synthetic'})
        self.assertTrue(plan['synthetic'])
        self.assertTrue(all('history' not in s for s in plan['samples']))
        with self.assertRaises(ValueError):
            self.plan({'mode': 'synthetic', 'samples': self.request['samples']})
        with patch.object(differential, 'GO_SHA', 'different'), self.assertRaisesRegex(ValueError, '词库'):
            self.plan({'mode': 'synthetic'})

    def test_public_study_uses_only_pinned_public_design_and_its_own_archive(self):
        from tools.slurm_publish_delivery import inventory

        config = self.root / CONFIG
        settings = json.loads(config.read_text())
        settings['first_pass'] = {'index': '/reference/hg38_noalt'}
        config.write_text(json.dumps(settings))
        plan = self.plan({'mode': 'public'})
        self.assertFalse(plan['synthetic'])
        self.assertEqual(plan['formula'], '~ side')
        self.assertEqual(plan['groups'], ['LNCaP', 'PC3'])
        self.assertEqual([x['side'] for x in plan['samples']], ['A', 'A', 'B', 'B'])
        ids = [s['sample_id'] for s in plan['samples']]
        self.assertEqual(ids, ['GSM6043432', 'GSM6043433', 'GSM6043437', 'GSM6043438'])
        self.assertNotIn('public_study', self.plan(self.request))
        with self.assertRaises(ValueError):
            self.plan({'mode': 'public', 'samples': self.request['samples']})
        with self.assertRaises(ValueError):
            self.plan({'mode': 'public', 'url': 'https://example.org'})
        folder = self.root / 'results'
        folder.mkdir()
        (folder / 'design.tsv').write_text('design')
        receipt = dict(
            summary={**plan, 'sample_ids': ids, 'analysis': 'differential'},
            files={'design.tsv': {'sha256': hashlib.sha256(b'design').hexdigest()}},
        )
        self.assertIn('differential_public', inventory(self.root, receipt))

    def test_tampered_receipt_cannot_be_registered(self):
        plan = {**self.plan(self.request), 'run_id': 'run-123456789012'}
        job = differential.Job(self.root, plan)
        summary = dict(
            job_id='123',
            analysis='differential',
            design=plan['design_digest'],
            sample_ids=[s['sample_id'] for s in plan['samples']],
            consensus_peaks=1,
            sides={'A': 1},
            **{
                k: plan[k] for k in ('target', 'groups', 'synthetic', 'go_sha256', 'worker_sha256', 'formula')
            },
        )
        for delta in ({'synthetic': True}, {'design': 'stale'}, {'job_id': '124'}, {'schema': 2}):
            wrong = {'summary': {**summary, **delta}, 'files': dict.fromkeys(differential.REQUIRED)}
            with patch.object(job, 'in_job', return_value=json.dumps(wrong)), self.assertRaises(ValueError):
                job.collect('123', [])
        self.assertEqual(differential.results(self.root), [])
