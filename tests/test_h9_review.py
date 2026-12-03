import copy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from cuttag_web.h9_review import CONTEXT, validate_decision, validate_payload
from tools import run_h9
from tools.h9_samples import SAMPLES


class H9ReviewTests(unittest.TestCase):
    def test_public_summary_has_fixed_context_and_no_arbitrary_fields(self):
        metrics = {'peak_mode': 'narrow', 'qvalue': 0.01, 'control_count': 0, 'peak_counts': [0, 2],
                   'target_frip': [0, 0.01], 'igg_overlap': [0, 0.01, 0, 0.02], 'replicate_peak_jaccard': 0}
        payload = {'data_source': 'public_h9_summary', 'input_scope': 'prefix_smoke',
                   'read_pairs_per_sample': [100_000] * 4, 'round_index': 0,
                   'experiment_context': copy.deepcopy(CONTEXT), 'baseline': metrics, 'with_igg': None}
        validate_payload(payload)
        payload['experiment_context']['target'] = 'unknown'
        with self.assertRaises(ValueError):
            validate_payload(payload)
        payload['experiment_context'] = CONTEXT
        payload['baseline']['path'] = 'local.bam'
        with self.assertRaises(ValueError):
            validate_payload(payload)

    def test_igg_can_be_compared_once_and_missing_spikein_cannot_block_it(self):
        decision = {'action': 'compare_igg', 'reason': '比较对照片段落峰比例', 'missing_information': []}
        validate_decision(decision, 0)
        with self.assertRaises(ValueError):
            validate_decision(decision, 1)
        decision.update(action='request_evidence', missing_information=['quantitative_spikein_design'])
        with self.assertRaises(ValueError):
            validate_decision(decision, 1)
        decision['missing_information'] = ['igv_review']
        validate_decision(decision, 1)


class H9ApprovalTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.output = Path(directory.name)
        for sample in SAMPLES:
            folder = self.output / 'samples' / sample
            folder.mkdir(parents=True)
            run_h9.write(folder / 'prepared.json', {'raw_read_pairs': 500_000})

        self.baseline = {'peak_mode': 'narrow', 'qvalue': 0.01, 'control_count': 0, 'peak_counts': [7, 8],
                         'target_frip': [0.02, 0.03], 'igg_overlap': [0.01, 0.02, 0.01, 0.03],
                         'replicate_peak_jaccard': 0.1}
        self.comparison = {**self.baseline, 'control_count': 2, 'peak_counts': [6, 7]}
        self.compare = Mock(side_effect=lambda: (self.output / 'with-igg').mkdir(exist_ok=True))
        self.actions = ['compare_igg', 'keep']

        def request(payload, on_request):
            validate_payload(payload)
            on_request()
            action = self.actions.pop(0)
            if action == 'error':
                raise ValueError('模拟复评连接失败')
            decision = {'action': action, 'reason': '测试输入的判断', 'missing_information': []}
            return {'decision': validate_decision(decision, payload['round_index'])}

        self.request = Mock(side_effect=request)
        model = patch('cuttag_web.model.ModelClient', return_value=Mock(review_public_h9=self.request))
        metrics = patch.object(run_h9, 'model_metrics', side_effect=lambda path:
                               self.comparison if path.parent.name == 'with-igg' else self.baseline)
        for patched in (model, metrics):
            patched.start()
            self.addCleanup(patched.stop)

    def start(self):
        run_h9.review_model(self.output, 'full', self.compare, require_approval=True)
        return next((self.output / 'reviews').glob('*.json'))

    def accept(self, path):
        run_h9.review_model(self.output, 'full', self.compare, accepted_review=path.stem)

    def test_waiting_for_acceptance_then_running_and_reviewing_once(self):
        path = self.start()
        self.assertEqual(run_h9.read(path)['status'], 'awaiting_acceptance')
        self.compare.assert_not_called()

        self.accept(path)
        self.accept(path)
        record = run_h9.read(path)
        self.compare.assert_called_once()
        self.assertTrue(record['user_accepted'])
        self.assertEqual(record['tool_comparisons'], 1)
        self.assertEqual(record['model_requests'], 2)
        self.assertEqual(record['final_action'], 'keep')
        self.assertEqual(record['rounds'][1]['summary']['with_igg'], self.comparison)

    def test_rejecting_approval_after_baseline_changes(self):
        path = self.start()
        self.baseline['peak_counts'] = [9, 8]
        with self.assertRaisesRegex(ValueError, '基线不符'):
            self.accept(path)
        self.compare.assert_not_called()
        self.assertEqual(self.request.call_count, 1)

    def test_retry_uses_finished_comparison_when_second_request_failed(self):
        self.actions = ['compare_igg', 'error', 'keep']
        path = self.start()
        with self.assertRaisesRegex(ValueError, '模拟复评连接失败'):
            self.accept(path)
        self.assertEqual(run_h9.read(path)['status'], 'failed')

        self.accept(path)
        record = run_h9.read(path)
        self.assertEqual(record['status'], 'completed')
        self.assertEqual(record['model_requests'], 3)
        self.assertEqual(record['tool_comparisons'], 1)
        self.assertFalse(record['reused_comparison'])
        self.assertEqual(len(record['rounds']), 2)

    def test_model_can_keep_baseline_and_finish_without_comparison(self):
        self.actions = ['keep']
        path = self.start()
        self.assertEqual(run_h9.read(path)['status'], 'completed')
        with self.assertRaisesRegex(ValueError, '没有可接受'):
            self.accept(path)
        self.compare.assert_not_called()
