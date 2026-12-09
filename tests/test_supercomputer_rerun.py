import hashlib
import json
import os
import tempfile
import unittest
from copy import copy
from http.server import ThreadingHTTPServer
from io import BytesIO
from pathlib import Path
from threading import Event, Thread
from time import monotonic, sleep
from unittest.mock import patch
from urllib.request import Request, urlopen

from cuttag_web import hospital_pair_review as review
from cuttag_web import supercomputer_rerun as cluster
from cuttag_web.local_vision import LocalVision
from cuttag_web.model import ModelClient
from cuttag_web.pipeline import sha256
from cuttag_web.result_packages import ResultPackage
from cuttag_web.server import Workbench, handler_for
from cuttag_web.supercomputer_fastq import FastqJob, plan_inputs
from cuttag_web.supercomputer_files import REMOTE_INDEX, RemoteDirectory
from cuttag_web.supercomputer_results import CONFIG, receive_results
from cuttag_web.supercomputer_ssh import SSH_SETTINGS
from test_supercomputer_results import DisplaySource
from tools import slurm_peak_worker
from tools.slurm_fastq_worker import prepare_bam_source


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
        self.source = source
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

    def test_downstream_exposes_team_homer_helpers_to_subprocesses(self):
        job = self.root / self.id
        job.mkdir()
        project = self.root / 'team/analysis'
        env = project / 'software/envs/analysis'
        with patch.dict(os.environ, {'PATH': os.defpath}), \
                patch.object(slurm_peak_worker, 'annotate', return_value={'status': 'ready', 'rows': 1}), \
                patch.object(slurm_peak_worker, 'enrich_motifs', return_value={'status': 'ready', 'rows': 1}) as motif:
            slurm_peak_worker.downstream(job, env, project / 'results', {}, 1)
        variables = motif.call_args.args[4]
        self.assertEqual(variables['PATH'].split(os.pathsep)[0], str(env / 'bin'))

    def test_legacy_clean_reads_are_linked_under_the_job_only(self):
        data = self.root / 'libraries/delivery'
        sample = 'test-target'
        history = self.root / 'libraries/results_dedup_test' / sample
        for name in ('bam', 'clean', 'qc'):
            (history / name).mkdir(parents=True)
        (history / f'bam/{sample}.hg38.sorted.bam').write_bytes(b'fixture')
        (history / 'qc/fastp.json').write_text(json.dumps({
            'command': f'fastp -i {data}/{sample}_1.fq.gz -I {data}/{sample}_2.fq.gz',
            'summary': {'fastp_version': 'fixture', 'before_filtering': {'total_reads': 100}},
        }))
        for name in ('qc/fastp.log', 'qc/fastp.html', f'clean/{sample}.R1.fq.gz', f'clean/{sample}.R2.fq.gz'):
            (history / name).write_bytes(b'fixture')
        job = self.root / 'job'
        (job / 'results').mkdir(parents=True)
        plan = {'target': sample, 'bam_history': str(history), 'bam_bytes': 7,
                'batch': 'delivery', 'reference': 'hg38_noalt'}
        self.assertEqual(prepare_bam_source(job, data, plan), str(history))
        for mate in (1, 2):
            link = job / f'tmp/{sample}/{sample}.R{mate}.clean.fq.gz'
            self.assertTrue(link.is_symlink())
            self.assertEqual(link.resolve(), history / f'clean/{sample}.R{mate}.fq.gz')
        self.assertEqual(len(list((history / 'clean').iterdir())), 2)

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

    def test_saved_note_and_image_feed_local_review_without_external_permission(self):
        path = self.work.sample_context('test-target', self.package.id)
        image = 'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mP8/x8AAwMCAO+aPuoAAAAASUVORK5CYII='
        saved = self.work.sample_context('test-target', self.package.id, {
            'revision': path['revision'], 'values': {'notes': '图像仅用于测试'},
            'confirmed': [], 'keep_images': [], 'new_images': [{'name': 'test.png', 'base64': image}],
        })
        local_requests = []
        stat = {'action': 'keep', 'qvalue': None, 'bin_size': None, 'assessment': '核对后保留',
                'reason': '测试图不用于科学判断', 'evidence_used': ['baseline', 'comparison'],
                'missing_information': [], 'supplement_effect': '已读补录，测试图不作为真实轨道。'}

        def respond(request, *, timeout):
            self.assertTrue(request.full_url.startswith('http://127.0.0.1:11434/'))
            body = json.loads(request.data)
            if request.full_url.endswith('/api/show'):
                result = {'capabilities': ['vision'], 'details': {'format': 'gguf'}}
            else:
                local_requests.append(body)
                visible = {'visible_text': '图像测试码', 'description': '测试用图片'}
                result = {'message': {'content': json.dumps(visible if len(local_requests) == 1 else stat)}}
            return BytesIO(json.dumps(result).encode())

        def deny_external(*_args, **_kwargs):
            raise AssertionError('补充资料不能调用外部模型')

        with patch.object(self.work.model.local_vision.opener, 'open', side_effect=respond), \
                patch.object(self.work.model.opener, 'open', side_effect=deny_external):
            run = self.work.create_result_package_review(self.package.id, 'test-target',
                                                         context_revision=saved['revision'], review_supplement=True)
            deadline = monotonic() + 4
            while run['status'] in ('queued', 'running') and monotonic() < deadline:
                sleep(.02)
                run = self.work.get_run(run['id'])
        self.assertEqual(run['status'], 'completed_review')
        self.assertEqual(local_requests[0]['messages'][0]['images'], [image])
        summary = json.loads(local_requests[1]['messages'][1]['content'])
        self.assertEqual(summary['experiment_materials']['notes'], {'notes': '图像仅用于测试'})
        self.assertIn('图像测试码', summary['experiment_materials']['image_observations'][0])
        self.assertNotIn(image, json.dumps(run))
        self.assertEqual(run['track_review']['answer']['supplement']['text_fields'], 1)

    def test_model_rejects_confusing_no_control_with_no_igg_peaks(self):
        choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep', 'qvalue': None}
        bad_reasons = (
            'baseline 无 IgG 峰，comparison 有 IgG 峰',
            'IgG 峰数量从 baseline 的 0 增加到 228522',
            'comparison 出现 IgG 峰',
            'baseline 的候选峰数为 0',
        )
        for reason in bad_reasons:
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, '混淆'):
                review.validate_decision({**choice, 'reason': reason}, self.evidence, adaptive=True)
        self.assertEqual(review.validate_decision(
            {**choice, 'reason': 'baseline 使用无 IgG 对照找峰，comparison 使用 IgG 对照找峰'},
            self.evidence, adaptive=True)['action'], 'keep')

    def test_model_rejects_incorrect_peak_counts_and_unavailable_significance(self):
        choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep', 'qvalue': None}
        before = self.evidence['baseline']['peak_count']
        after = self.evidence['comparison']['peak_count']
        wrong = f'峰数从 {before:,} 降至 {after + 1000:,}'
        with self.assertRaisesRegex(ValueError, '峰数与交付统计不一致'):
            review.validate_decision({**choice, 'reason': wrong}, self.evidence, adaptive=True)
        valid = f'峰数从 {before:,} 降至 {after:,}'
        self.assertEqual(review.validate_decision(
            {**choice, 'reason': valid}, self.evidence, adaptive=True)['action'], 'keep')
        with self.assertRaisesRegex(ValueError, '峰数与交付统计不一致'):
            review.validate_decision({**choice, 'reason': f'comparison 的峰数为 {after - 1:,}'},
                                     self.evidence, adaptive=True)
        self.assertEqual(review.validate_decision(
            {**choice, 'reason': f'baseline 峰数为 {before:,}，comparison 峰数 {after:,}'},
            self.evidence, adaptive=True)['action'], 'keep')
        for reason in ('两组差异具有统计学显著性', '峰数具有统计学上显著性',
                       '目标落峰比例未显著下降', 'FRiP 的差异未达显著水平'):
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, '统计显著性'):
                review.validate_decision({**choice, 'reason': reason}, self.evidence, adaptive=True)
        self.assertEqual(review.validate_decision(
            {**choice, 'reason': '无证据表明峰数变化具有统计学意义'}, self.evidence, adaptive=True)['action'], 'keep')

    def test_team_model_retries_the_same_evidence_after_peak_misreading(self):
        choice = self.run['track_review']['answer']['decision']
        wrong = {**choice, 'reason': 'baseline 无 IgG 峰，comparison 出现 IgG 峰'}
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
                decision = wrong if len(requests) == 1 else choice
                reply = {'finish_reason': 'stop', 'message': {'content': json.dumps(decision)}}
                return BytesIO(json.dumps({'choices': [reply]}).encode())

        result = ModelClient(self.root, opener=Transport()).review_pair(self.evidence, adaptive=True)
        self.assertEqual(result['decision'], choice)
        self.assertEqual(len(requests), 2)
        self.assertEqual(json.loads(requests[0]['messages'][1]['content']),
                         json.loads(requests[1]['messages'][1]['content']))
        self.assertIn('模型混淆', requests[1]['messages'][0]['content'])

    def test_local_review_retries_imagined_image_when_none_supplied(self):
        vision = LocalVision()
        choice = {**self.run['track_review']['answer']['decision'], 'action': 'keep', 'qvalue': None}
        replies = [
            {**choice, 'supplement_effect': '图像观察显示信号升高'},
            {**choice, 'supplement_effect': '补充文字说明分组尚待确认'},
        ]
        with patch.object(vision, 'require_ready'), patch.object(vision, 'chat', side_effect=replies) as chat:
            result = vision.review(self.evidence, '复核', lambda value: value,
                                   {'values': {'notes': '分组尚待确认'}, 'images': []}, adaptive=True)
        self.assertEqual(result['supplement']['images'], [])
        self.assertEqual(result['supplement']['effect'], '补充文字说明分组尚待确认')
        self.assertEqual(chat.call_count, 2)
        self.assertIn('本次没有提供图片', chat.call_args_list[1].args[0][0]['content'])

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
        # Historic receipts remain readable even though new jobs include downstream results.
        plan.pop('downstream_version')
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
        source.files.update({
            'annotation.log': b'annotation done\n', 'motif.log': b'HOMER done\n',
            'peak_annotation.tsv': b'peak_set\tpeak_id\tchrom\tstart\tend\tregion\tnearest_gene\tdistance_to_tss\n'
                                   b'with_IgG\tn\tchr1\t20\t32\tPromoter\tDEMO\t-20\n',
            'motif_enrichment.tsv': b'peak_set\tmotif\tfdr\tp_value\tlog_p_value\tmatched_target_windows\n'
                                    b'with_IgG\tTestMotif\t0.01\t1e-4\t-9.21\t1\n',
            'motif_knownResults.txt': b'Motif Name\tConsensus\tP-value\tLog P-value\tq-value (Benjamini)\t'
                                      b'Target\tPercent\tBackground\tPercent Background\n'
                                      b'TestMotif\tACGT\t1e-4\t-9.21\t0.01\t1\t100%\t0\t0%\n',
        })
        files = {name: {'bytes': len(source.files[name]), 'sha256': hashlib.sha256(source.files[name]).hexdigest()}
                 for name in (cluster.FILE_TYPES | cluster.DOWNSTREAM_FILES) if name != 'receipt.json'}
        status = {'annotation': {'status': 'ready', 'rows': 1}, 'motif': {'status': 'ready', 'rows': 1, 'windows': 1}}
        receipt = {**plan, 'job_id': '200', 'exit_code': 0, 'files': files, 'downstream': status}
        source.files['receipt.json'] = json.dumps(receipt).encode()
        with self.assertRaisesRegex(ValueError, '缺少注释'):
            cluster.receipt_files({**receipt, 'downstream': {'motif': status['motif']}}, plan, '200')
        job = cluster.SlurmRerun(self.root, plan, ssh_identity='legacy')
        with patch.object(RemoteDirectory, 'from_record', return_value=source), \
                patch.object(job, 'read', side_effect=lambda job_id, name, limit: source.files[name]) as transfer:
            after = job.collect('200', self.package)
            self.assertEqual(after['target']['frip'], .2)
            dest = self.root / cluster.OUTPUT / self.id
            self.assertEqual({path.name for path in dest.iterdir()}, {'receipt.json', 'peak_qc.tsv', REMOTE_INDEX})
            self.assertEqual(job.collect('200', self.package), after)
            self.assertEqual(transfer.call_count, 2)
            annotations, motifs = cluster.downstream_result(self.root, self.id)
            self.assertEqual(annotations['preview'][0][:5], ['with_IgG', 'n', 'chr1', '20', '32'])
            self.assertTrue(motifs['motif']['from_homer'])
            self.assertEqual(motifs['motif']['groups']['with_IgG']['rows'], 1)
            self.assertTrue(motifs['raw_url'].endswith('motif_knownResults.txt'))
            run = self.work.runs[self.id]
            run['remote_rerun'].update(after=after, job_id='200')
            bed = self.work.artifact(self.id, 'rerun.bed')[0]
            self.assertEqual(bed.read_range(0, 4), b'chr1')

            # Archived local results can be reopened from their original Slurm job.
            dest.rename(self.root / 'archived-rerun')
            with patch.object(cluster, 'SlurmRerun', return_value=job) as restore:
                bed = self.work.artifact(self.id, 'rerun.bed')[0]
                self.assertEqual(bed.read_range(0, 4), b'chr1')
                self.assertEqual({path.name for path in dest.iterdir()}, {'receipt.json', 'peak_qc.tsv', REMOTE_INDEX})
                restore.assert_called_once_with(self.root, plan, ssh_identity='legacy')
            self.assertEqual(transfer.call_count, 4)

    def configure_fastq(self):
        path = self.root / CONFIG
        content = json.loads(path.read_text())
        content['first_pass'] = {'control_id': 'test-igg', 'reference': 'hg38_noalt',
                                 'data': 'project/sequencing', 'index': 'reference/hg38', 'gtf': 'reference/genes.gtf',
                                 'source_job': '100'}
        content['samples'] = [{'sample_id': 'test-target'}, {'sample_id': 'new-target'}]
        path.write_text(json.dumps(content))

    def test_workbench_submits_receives_reviews_and_reruns_after_confirmation(self):
        self.configure_fastq()
        source = copy(self.source)
        source.files = {name.replace('test-target', 'new-target'): data.replace(b'test-target', b'new-target')
                        for name, data in self.source.files.items()}
        source.update_checksums()
        after = {'peak_count': 2, 'target': {'fragments': 100, 'frip': .18},
                 'igg': {'fragments': 100, 'frip': .06}, 'qvalue': .1}

        def model(payload, on_request, *, adaptive=False, trial=False):
            on_request()
            self.assertTrue(adaptive)
            self.assertFalse(trial)
            review.validate_payload(payload, adaptive=adaptive)
            reassessing = payload['comparison'].get('rerun') is not None
            action, qvalue = ('keep', None) if reassessing else ('tune_igg_qvalue', .1)
            evidence = ['baseline', 'comparison.rerun.target.frip' if reassessing else 'comparison']
            decision = {'action': action, 'qvalue': qvalue, 'bin_size': None, 'assessment': '测试比较',
                        'reason': '依据计数比较目标和对照', 'evidence_used': evidence, 'missing_information': []}
            return {'decision': review.validate_decision(decision, payload, adaptive=adaptive)}

        with ThreadingHTTPServer(('127.0.0.1', 0), handler_for(self.work, self.root)) as http:
            serving = Thread(target=http.serve_forever, daemon=True)
            serving.start()
            origin = f'http://127.0.0.1:{http.server_port}'

            def call(path, payload=None, status=200):
                request = Request(origin + path, data=None if payload is None else json.dumps(payload).encode(),
                                  headers={'Origin': origin, 'Content-Type': 'application/json'})
                with urlopen(request, timeout=5) as reply:
                    self.assertEqual(reply.status, status)
                    return json.load(reply)

            def finished(run_id, status):
                deadline = monotonic() + 4
                while monotonic() < deadline:
                    run = call('/api/runs/' + run_id)
                    if run['status'] == status:
                        return run
                    if run['status'] in ('failed', 'cancelled'):
                        self.fail(run['message'])
                    sleep(.02)
                self.fail(f'运行未到达 {status}，当前状态为 {run["status"]}。')

            try:
                with patch('cuttag_web.server.SupercomputerResults.control', return_value=True), \
                        patch('cuttag_web.server.remote_fastq.find_existing_delivery', return_value=None), \
                        patch('cuttag_web.server.remote_fastq.FastqJob') as first_job, \
                        patch.object(self.work.model, 'delivery_review_allowed', return_value=True), \
                        patch.object(self.work.model, 'status', return_value={'model_connected': True}), \
                        patch.object(self.work.model, 'review_pair', side_effect=model) as reviewed, \
                        patch.object(cluster, 'SlurmRerun') as rerun_job:
                    first, rerun = first_job.return_value, rerun_job.return_value
                    first.submit.return_value, rerun.submit.return_value = '201', '202'
                    first.status.return_value = rerun.status.return_value = 'COMPLETED'
                    first.collect.side_effect = lambda job_id: {**receive_results(self.root, source), 'receipt': {'job_id': job_id}}
                    rerun.collect.return_value = after

                    run = call('/api/supercomputer-results/fastq', {'sample_id': 'new-target'}, 201)
                    intake = finished(run['id'], 'external_results_received')
                    first.submit.assert_called_once_with()
                    first.collect.assert_called_once_with('201')
                    self.assertEqual(intake['remote_fastq']['stages_complete'], 5)
                    package_id = intake['result_package']
                    package = call(f'/api/result-packages/{package_id}/new-target')
                    self.assertEqual(package['storage'], 'remote')

                    task = call(f'/api/result-packages/{package_id}/new-target/review', {}, 201)
                    proposal = finished(task['id'], 'awaiting_rerun')
                    self.assertEqual(proposal['track_review']['answer']['decision']['qvalue'], .1)
                    rerun.submit.assert_not_called()
                    approve = f'/api/runs/{task["id"]}/decide-remote-rerun'
                    call(approve, {'accept': True})
                    done = finished(task['id'], 'external_results_received')
                    call(approve, {'accept': True})
                    self.assertEqual(done['remote_rerun']['job_id'], '202')
                    self.assertEqual(done['remote_rerun']['stages_complete'], 4, done['message'])
                    self.assertEqual(done['remote_rerun']['after'], after)
                    self.assertEqual(reviewed.call_count, 2)
                    rerun.submit.assert_called_once_with()
            finally:
                http.shutdown()
                serving.join()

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
