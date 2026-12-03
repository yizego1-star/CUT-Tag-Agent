import hashlib
import json
import tempfile
import unittest
from io import BytesIO
from pathlib import Path
from threading import Event
from time import monotonic, sleep
from unittest.mock import patch

from cuttag_web import hospital_pair_review as review
from cuttag_web import supercomputer_rerun as cluster
from cuttag_web.model import ModelClient
from cuttag_web.pipeline import sha256
from cuttag_web.result_packages import ResultPackage
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_fastq import FastqJob, plan_inputs
from cuttag_web.supercomputer_files import REMOTE_INDEX, RemoteDirectory
from cuttag_web.supercomputer_results import CONFIG, receive_results
from cuttag_web.supercomputer_ssh import SSH_SETTINGS
from test_supercomputer_results import DisplaySource


class SlurmRerunTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        config = self.root / CONFIG
        config.parent.mkdir()
        config.write_text(json.dumps({'directory': 'team/analysis/results', 'rerun': {
            'directory': 'team/analysis_agent_reruns', 'source_job': '100', 'partition': 'test',
            'cpus': 2, 'memory': '2G', 'time': '01:00:00'}}))
        source = DisplaySource(self.root)
        for sample in ('test-target', 'test-igg'):
            for kind, filename in (('filtered_bam', f'alignment/{sample}.bam'),
                                   ('bam_index', f'alignment/{sample}.bam.bai'),
                                   ('fragments', f'fragments/{sample}.bed.gz')):
                path = f'samples/{sample}/{filename}'
                source.files[path] = b'remote'
                source.files['run_manifest.tsv'] += f'{kind}\t{sample}\t\thg38_noalt\t{path}\t6\n'.encode()
        source.update_checksums()
        saved = receive_results(self.root, source)
        self.package = ResultPackage(self.root, saved['package_id'])
        self.work = Workbench(self.root)
        self.evidence = self.package.inspect('test-target')['summary']
        self.id = 'run-123456789abc'
        self.run = {'id': self.id, 'status': 'awaiting_rerun', 'mode': 'review', 'remote_proposal': True,
                    'result_package': self.package.id, 'sample_id': 'test-target', 'events': [],
                    'track_review': {'evidence': self.evidence, 'sent_summaries': [self.evidence],
                                     'model_requests_attempted': 1, 'answer': {'decision': {
                                         'action': 'tune_igg_qvalue', 'bin_size': None, 'qvalue': .1,
                                         'assessment': '测试', 'reason': '检查信号变化', 'missing_information': [],
                                         'evidence_used': ['baseline', 'comparison']}}}}
        self.work.runs[self.id] = self.run
        versions = patch.object(cluster, 'software_versions', return_value={'MACS3': '3.0.3', 'BEDTools': '2.31.1'})
        versions.start()
        self.addCleanup(versions.stop)

    def accept(self):
        with patch.object(self.work, 'watch_remote_rerun') as start:
            first = self.work.decide_remote_rerun(self.id, True)
            second = self.work.decide_remote_rerun(self.id, True)
            self.assertEqual(first, second)
            start.assert_called_once_with(self.id)
        return first['remote_rerun']['plan']

    def test_decline_or_changed_baseline_never_submits(self):
        with patch.object(self.work, 'watch_remote_rerun') as start:
            self.run['track_review']['evidence'] = {**self.evidence, 'settings': {}}
            with self.assertRaisesRegex(ValueError, '发生变化'):
                self.work.decide_remote_rerun(self.id, True)
            self.assertEqual(self.work.decide_remote_rerun(self.id, False)['status'], 'completed_review')
            with self.assertRaises(ValueError):
                self.work.decide_remote_rerun(self.id, True)
            start.assert_not_called()

    def test_only_newer_threshold_and_project_sibling(self):
        decision = self.run['track_review']['answer']['decision']
        with self.assertRaises(ValueError):
            review.validate_decision({**decision, 'qvalue': .05}, self.evidence, adaptive=True)
        config = self.root / CONFIG
        contents = json.loads(config.read_text())
        contents['rerun']['directory'] = 'team/analysis/results'
        config.write_text(json.dumps(contents))
        with self.assertRaisesRegex(ValueError, '独立'):
            cluster.profile(self.root)

    def test_accepted_job_is_resumed_and_result_survives_review_failure(self):
        self.accept()
        self.work.runs[self.id]['remote_rerun']['job_id'] = '200'
        self.work.save(self.work.runs[self.id])
        with patch.object(Workbench, 'watch_remote_rerun') as restore:
            restored = Workbench(self.root)
            restore.assert_called_once_with(self.id)
        after = {**self.evidence['baseline'], 'qvalue': .1}
        with patch.object(cluster, 'SlurmRerun') as remote, patch.object(restored.model, 'review_pair', side_effect=ValueError('离线')):
            job = remote.return_value
            job.status.return_value = 'COMPLETED'
            job.collect.return_value = after
            restored.drive_remote_rerun(self.id)
            job.submit.assert_not_called()
            job.status.assert_called_once_with('200')
        run = restored.get_run(self.id)
        self.assertEqual(run['remote_rerun']['after'], after)
        self.assertEqual(run['status'], 'external_results_received')
        self.assertIn('离线', run['track_review']['reassessment_error'])
        self.assertEqual(run['remote_rerun']['stages_complete'], 3)

        started, release = Event(), Event()

        def reply(payload, on_request, *, adaptive):
            self.assertEqual(payload['comparison']['rerun'], after)
            on_request()
            started.set()
            if not release.wait(3):
                raise ValueError('测试复评等待超时')
            choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep',
                      'evidence_used': ['baseline', 'comparison.rerun.target.frip'], 'qvalue': .1}
            return {'decision': review.validate_decision(choice, payload, adaptive=adaptive)}

        with patch.object(cluster, 'SlurmRerun') as remote, patch.object(restored.model, 'review_pair', side_effect=reply) as model:
            try:
                self.assertEqual(restored.retry_remote_reassessment(self.id)['status'], 'remote_pending')
                self.assertTrue(started.wait(3))
                self.assertEqual(restored.retry_remote_reassessment(self.id)['remote_rerun']['phase'], 'reviewing')
                restored.check_ssh_can_change()
            finally:
                release.set()
            deadline = monotonic() + 3
            while monotonic() < deadline:
                run = restored.get_run(self.id)
                if run['status'] != 'remote_pending':
                    break
                sleep(.01)
            self.assertEqual(run['status'], 'external_results_received')
            self.assertEqual(run['remote_rerun']['stages_complete'], 4)
            self.assertEqual(run['remote_rerun']['after'], after)
            self.assertEqual(run['remote_rerun']['job_id'], '200')
            self.assertEqual(run['track_review']['peak_executions'], 1)
            self.assertNotIn('reassessment_error', run['track_review'])
            self.assertIsNone(run['track_review']['reassessment']['decision']['qvalue'])
            self.assertEqual(restored.retry_remote_reassessment(self.id), run)
            remote.assert_not_called()
            model.assert_called_once()

    def test_restart_keeps_returned_rerun_and_offers_reassessment_retry(self):
        self.accept()
        after = {**self.evidence['baseline'], 'qvalue': .1}
        self.work.remote_rerun_progress(self.id, 'reviewing', '旧复评进行中', after=after, job_id='200')
        with patch.object(Workbench, 'watch_remote_rerun') as remote:
            restored = Workbench(self.root)
            remote.assert_not_called()
        run = restored.get_run(self.id)
        self.assertEqual(run['status'], 'external_results_received')
        self.assertEqual(run['remote_rerun']['after'], after)
        self.assertEqual(run['remote_rerun']['stages_complete'], 3)
        self.assertIn('重启', run['track_review']['reassessment_error'])

    def test_completed_rerun_reply_requires_review_only_action_and_real_evidence(self):
        after = {**self.evidence['baseline'], 'qvalue': .1}
        payload = {**self.evidence, 'comparison': {**self.evidence['comparison'], 'rerun': after}}
        choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep',
                  'evidence_used': ['baseline', 'comparison.rerun']}
        for threshold in (None, .05, .1):
            self.assertIsNone(review.validate_decision({**choice, 'qvalue': threshold}, payload, adaptive=True)['qvalue'])
        del choice['qvalue']
        self.assertEqual(review.validate_decision(choice, payload, adaptive=True)['evidence_used'], ['baseline', 'comparison'])
        for invalid in ({'qvalue': .025}, {'action': 'tune_igg_qvalue', 'qvalue': .1},
                        {'evidence_used': ['baseline', 'comparison.rerun.missing']}):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                review.validate_decision({**choice, **invalid}, payload, adaptive=True)

    def test_truncated_reassessment_retries_same_summary_with_more_output_budget(self):
        after = {**self.evidence['baseline'], 'qvalue': .1}
        payload = {**self.evidence, 'comparison': {**self.evidence['comparison'], 'rerun': after}}
        choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep', 'qvalue': None}
        (self.root / '.env').write_text('CUTTAG_LLM_BASE_URL=https://model.example/v1\nCUTTAG_LLM_MODEL=fixture\n'
                                        'CUTTAG_LLM_API_KEY=fixture-token\nCUTTAG_ALLOW_MINIMAL_SUMMARY=1\n')
        (self.root / '.local/delivered_qc_authorization.json').write_text(json.dumps({
            'schema': review.DELIVERY_SCHEMA, 'source': 'explicit_user_reply', 'package_source': 'supercomputer',
            'base_url': 'https://model.example/v1', 'model': 'fixture', 'allowed': sorted(review.DELIVERY_GROUPS),
        }))
        requests = []

        class Transport:
            def open(self, request, *, timeout):
                requests.append(json.loads(request.data))
                reply = ({'finish_reason': 'length', 'message': {'content': ''}} if len(requests) == 1 else
                         {'finish_reason': 'stop', 'message': {'content': json.dumps(choice)}})
                return BytesIO(json.dumps({'choices': [reply]}).encode())

        result = ModelClient(self.root, opener=Transport()).review_pair(payload, adaptive=True)
        self.assertEqual(result['decision'], choice)
        self.assertEqual([request['max_tokens'] for request in requests], [4800, 7200])
        self.assertEqual([json.loads(request['messages'][1]['content']) for request in requests], [payload, payload])

    def test_ssh_account_cannot_change_while_an_accepted_job_is_pending(self):
        plan = self.accept()
        self.assertEqual(self.work.get_run(self.id)['remote_rerun']['ssh_identity'], 'legacy')
        with self.assertRaisesRegex(ValueError, '作业还在运行'):
            self.work.configure_supercomputer_ssh('HostName cluster.example.test\nUser another')
        self.assertFalse((self.root / SSH_SETTINGS).exists())
        with self.assertRaisesRegex(ValueError, '作业还在运行'):
            self.work.disconnect_supercomputer_ssh()
        self.work.runs[self.id]['status'] = 'external_results_received'
        self.work.configure_supercomputer_ssh('HostName cluster.example.test\nUser another')
        with self.assertRaisesRegex(ValueError, 'SSH 连接配置'):
            cluster.SlurmRerun(self.root, plan, ssh_identity='legacy')

    def test_return_checks_source_job_bed_counts_and_hashes(self):
        plan = self.accept()
        stage = self.root / 'return'
        stage.mkdir()
        (stage / 'macs3.log').write_text('done\n')
        (stage / 'rerun.bed').write_text('chr1\t20\t32\tn\n')
        (stage / 'peak_qc.tsv').write_text('peak_set\tsample_id\tpeak_count\tfragments_in_peaks\teffective_fragments\tfrip\n'
                                          'rerun\ttest-target\t1\t20\t100\t0.2\nrerun\ttest-igg\t1\t8\t100\t0.08\n')
        receipt = {**plan, 'job_id': '200', 'exit_code': 0, 'files': {
            p.name: {'bytes': p.stat().st_size, 'sha256': sha256(p)} for p in stage.iterdir()}}
        (stage / 'receipt.json').write_text(json.dumps(receipt))
        self.assertEqual(cluster.verify_return(stage, plan, '200', self.package)['igg']['frip'], .08)
        with self.assertRaisesRegex(ValueError, '作业'):
            cluster.verify_return(stage, plan, '201', self.package)
        (stage / 'rerun.bed').write_text('chr1\t20\t31\tn\n')
        with self.assertRaisesRegex(ValueError, '校验'):
            cluster.verify_return(stage, plan, '200', self.package)

    def test_registers_remote_rerun_without_bed_or_log_cache(self):
        plan = self.accept()
        source = DisplaySource(self.root)
        source.files.update({'rerun.bed': b'chr1\t20\t32\tn\n', 'macs3.log': b'done\n',
            'peak_qc.tsv': b'peak_set\tsample_id\tpeak_count\tfragments_in_peaks\teffective_fragments\tfrip\n'
            b'rerun\ttest-target\t1\t20\t100\t0.2\nrerun\ttest-igg\t1\t8\t100\t0.08\n'})
        files = {name: {'bytes': len(source.files[name]), 'sha256': hashlib.sha256(source.files[name]).hexdigest()}
                 for name in cluster.FILE_TYPES if name != 'receipt.json'}
        source.files['receipt.json'] = json.dumps({**plan, 'job_id': '200', 'exit_code': 0, 'files': files}).encode()
        job = cluster.SlurmRerun(self.root, plan, ssh_identity='legacy')
        with patch.object(RemoteDirectory, 'from_record', return_value=source), \
                patch.object(job, 'read', side_effect=lambda job_id, name, limit: source.files[name]) as transfer:
            after = job.collect('200', self.package)
            self.assertEqual(after['target']['frip'], .2)
            dest = self.root / cluster.OUTPUT / self.id
            self.assertEqual({path.name for path in dest.iterdir()}, {'receipt.json', 'peak_qc.tsv', REMOTE_INDEX})
            self.assertEqual(job.collect('200', self.package), after)
            self.assertEqual(transfer.call_count, 2)
            run = self.work.runs[self.id]
            run['remote_rerun']['after'] = after
            bed = self.work.artifact(self.id, 'rerun.bed')[0]
            self.assertEqual(bed.read_range(0, 4), b'chr1')

    def configure_fastq(self):
        path = self.root / CONFIG
        content = json.loads(path.read_text())
        content['first_pass'] = {'control_id': 'test-igg', 'reference': 'hg38_noalt',
                                 'data': 'project/sequencing', 'index': 'reference/hg38', 'gtf': 'reference/genes.gtf',
                                 'source_job': '100'}
        content['samples'] = [{'sample_id': 'test-target'}, {'sample_id': 'new-target'}]
        path.write_text(json.dumps(content))

    def test_fastq_resume_collects_the_original_job(self):
        self.configure_fastq()
        with patch('cuttag_web.supercomputer_ssh.SupercomputerSSH.control', return_value=True), \
                patch.object(self.work, 'watch_remote_fastq') as watch:
            first = self.work.start_remote_fastq('new-target')
            self.assertEqual(self.work.start_remote_fastq('new-target')['id'], first['id'])
            watch.assert_called_once_with(first['id'])
        record = self.work.runs[first['id']]['remote_fastq']
        self.assertEqual(record['plan']['control'], 'test-igg')
        record['job_id'] = '201'
        self.work.save(self.work.runs[first['id']])
        with patch.object(Workbench, 'watch_remote_fastq') as resumed:
            restored = Workbench(self.root)
            resumed.assert_called_once_with(first['id'])
        with patch('cuttag_web.server.remote_fastq.FastqJob') as mock_job:
            job = mock_job.return_value
            job.status.return_value = 'COMPLETED'
            job.collect.return_value = {'package_id': 'new-target-abcd', 'receipt': {}, 'bytes': 450, 'checked_files': 20}
            restored.drive_remote_fastq(first['id'])
            job.submit.assert_not_called()
            job.collect.assert_called_once_with('201')
        final = restored.get_run(first['id'])
        self.assertEqual(final['status'], 'external_results_received')
        self.assertEqual(final['result_package'], 'new-target-abcd')
        self.assertEqual(final['remote_fastq']['stages_complete'], 5)

    def test_fastq_stops_duplicate_and_reuses_remote_delivery(self):
        self.configure_fastq()
        with patch('cuttag_web.supercomputer_ssh.SupercomputerSSH.control', return_value=True), \
                patch.object(self.work, 'watch_remote_fastq') as watch:
            with self.assertRaisesRegex(ValueError, '已有这份超算交付'):
                self.work.start_remote_fastq('test-target')
            watch.assert_not_called()
            run = self.work.start_remote_fastq('new-target')
        with patch('cuttag_web.server.remote_fastq.FastqJob') as mock_job, \
                patch('cuttag_web.server.remote_fastq.find_existing_delivery', return_value={'package_id': 'new-target-abcd'}):
            self.work.drive_remote_fastq(run['id'])
            mock_job.return_value.submit.assert_not_called()
            mock_job.return_value.check_inputs.assert_not_called()
        result = self.work.get_run(run['id'])
        self.assertEqual(result['status'], 'external_results_received')
        self.assertTrue(result['remote_fastq']['reused_delivery'])

    def test_fastq_rejects_a_receipt_from_another_job(self):
        self.configure_fastq()
        job = FastqJob(self.root, {**plan_inputs(self.root, 'new-target'), 'run_id': self.id})
        with patch.object(job, 'in_job', return_value=b'{"job_id": "202"}'):
            with self.assertRaisesRegex(ValueError, '回执'):
                job.collect('201')
