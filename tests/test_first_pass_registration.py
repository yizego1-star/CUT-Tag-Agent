import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cuttag_web import sample_library
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_fastq import FastqJob, find_existing_delivery
from cuttag_web.supercomputer_results import (
    CONFIG, FIRST_PASS_RECORD, PEAK_SETTING_RECORD, SupercomputerResults, peak_parameters, receive_results,
)
from test_supercomputer_results import DisplaySource
from tools import slurm_fastq_worker as worker


class FirstPassRegistrationTest(unittest.TestCase):
    sample = 'test-target'
    control = 'test-igg'

    def setUp(self, *, portable=False):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.project = self.root / 'study'
        self.raw = self.project / 'E100-raw'
        self.igg = self.project / 'E101-control'
        self.history = self.project / 'results_batch1' / self.sample
        self.bam = self.history / worker.bam_input_name(self.sample, 'filtered')
        # A native Windows client still sees POSIX paths on a Linux compute host.
        project_path = '/synthetic/study' if portable else str(self.project)
        raw_path, history_path = (project_path + '/E100-raw', project_path + '/results_batch1/' + self.sample)
        self.remote_igg = project_path + '/E101-control'
        def backing_folder(remote):
            if not portable:
                return Path(remote.directory)
            from pathlib import PurePosixPath
            subdir = PurePosixPath(remote.directory).relative_to(project_path)
            if '..' in subdir.parts:
                raise AssertionError('Invalid fixture directory')
            return self.project.joinpath(*subdir.parts)
        for sample, directory in ((self.sample, self.raw), (self.control, self.igg)):
            directory.mkdir(parents=True)
            for mate in (1, 2):
                fq = directory / f'{sample}_{mate}.fq.gz'
                fq.write_bytes(f'{sample}/{mate}'.encode())
                fq.with_suffix('.gz.md5').write_text(hashlib.md5(fq.read_bytes()).hexdigest() + '  ' + fq.name)
        for sub in ('clean', 'qc', 'bam'):
            (self.history / sub).mkdir(parents=True)
        self.bam.write_bytes(b'synthetic bam')
        for name in ['qc/fastp.log', 'qc/fastp.html', *(f'clean/{self.sample}.R{mate}.fq.gz' for mate in (1, 2))]:
            (self.history / name).write_bytes(b'fixture')
        (self.history / 'qc/fastp.json').write_text(json.dumps({
            'command': f'fastp -i {raw_path}/{self.sample}_1.fq.gz -I {raw_path}/{self.sample}_2.fq.gz',
            'summary': {'fastp_version': 'test', 'before_filtering': {'total_reads': 20}}}))
        self.cfg = {'directory': 'team/analysis/results', 'samples': [],
                    'rerun': {'directory': 'team/analysis_agent_reruns', 'source_job': '100',
                              'partition': 'test', 'cpus': 2, 'memory': '2G', 'time': '01:00:00'},
                    'first_pass': {'data': raw_path, 'reference': 'hg38_noalt', 'source_job': '100',
                                   'index': 'reference/hg38', 'gtf': 'reference/genes.gtf'},
                    'publish_delivery': True,
                    'differential': {'samples': [{'sample_id': self.sample, 'batch': 'E100',
                                                  'history': history_path, 'bam_bytes': self.bam.stat().st_size}]}}
        (self.root / CONFIG).parent.mkdir()
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        (self.root / '.local/experiment_catalog.json').write_text(json.dumps({
            'id': 'fixture', 'samples': {self.sample: {'batch': 'E100', 'target': 'TEST_TARGET'},
                                        self.control: {'batch': 'E101', 'role': 'igg'}}}))
        self.work = Workbench(self.root)
        self.single = {'mode': 'single', 'history': '', 'data': ''}
        self.paired = {'mode': 'paired', 'data': '', 'control_id': self.control, 'directory': str(self.igg)}

        def check_dir(remote, script, **opts):
            directory = backing_folder(remote)
            if not directory.is_dir() or directory.resolve() != directory:
                raise ValueError(opts['error'])
            if script.startswith('find -P'):
                return '\n'.join(p.name for p in directory.glob('E100*') if p.is_dir()).encode()
            return b''

        def sizes(remote, paths):
            base = backing_folder(remote)
            return {p: (base / p).stat().st_size for p in paths if (base / p).is_file() and (base / p).resolve() == base / p}

        def read(remote, name, limit, **options):
            path = backing_folder(remote) / name
            with path.open('rb') as stream:
                data = stream.read(limit + int(not options.get('prefix_only')))
            if len(data) > limit:
                raise ValueError('超过大小限制')
            return data

        for mocked in (patch.object(SupercomputerResults, 'connected', return_value=True),
                       patch.object(SupercomputerResults, 'control', return_value=True),
                       patch.object(SupercomputerResults, 'read_only', check_dir),
                       patch.object(SupercomputerResults, 'file_sizes', sizes),
                       patch.object(SupercomputerResults, 'read', read)):
            mocked.start()
            self.addCleanup(mocked.stop)

    def check(self, fields):
        return self.work.register_first_pass(self.sample, fields)

    def approve(self, fields):
        return {**fields, 'confirmed': True, 'registration_id': self.check(fields)['registration_id']}

    def submit(self, fields):
        return self.work.register_first_pass(self.sample, fields, submit=True)

    def test_single_and_paired_select_their_own_physical_inputs(self):
        with patch.object(self.work, 'watch_remote_fastq') as watch:
            self.assertEqual(self.check(self.single)['bam'], str(self.bam))
            approved = self.approve(self.single)
            self.assertFalse(self.work.runs)
            first = self.submit(approved)
            self.assertEqual(self.submit(approved)['id'], first['id'])
            watch.assert_called_once_with(first['id'])
        plan = first['remote_fastq']['plan']
        self.assertEqual((plan['stage'], plan['control'], len(plan['reads'])), ('bam', '', 2))
        job = self.root / 'test-run'
        (job / 'results').mkdir(parents=True)
        worker.prepare_bam_source(job, self.raw, plan)
        source = json.loads((job / 'results/provenance/bam_input.json').read_text())
        self.assertEqual(source['source_bam'], str(self.bam))
        self.assertIsNone(source['control'])
        self.bam.unlink()
        self.assertEqual(self.check(self.paired)['stage'], 'fastq')
        self.assertEqual(self.check(self.paired)['control_data'], str(self.igg))
        with self.assertRaisesRegex(ValueError, '等待当前超算作业'):
            self.submit(self.approve(self.paired))

    def peak_form(self, mode, notes=''):
        current = self.work.sample_context(self.sample)
        return {'values': {'notes': notes}, 'confirmed': [], 'revision': current['revision'],
                'keep_images': [], 'new_images': [], 'peak_setting': {
                    'basis': current['first_pass_input']['peak_setting']['basis'], 'mode': mode}}

    def test_peak_selection_preserves_notes_and_binds_submit_to_confirmed_mode(self):
        self.cfg['samples'] = [{'sample_id': self.sample, 'control_id': self.control, 'batch': 'E100',
                                'start_block': '实验表登记为 H3K27ac。请核定本次找峰用宽峰还是窄峰，再提交首算。'}]
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        note = self.work.sample_context(self.sample, changes={'notes': '倾向宽峰，尚待核定'})
        self.assertFalse(note['first_pass_input']['can_start'])
        with self.assertRaisesRegex(ValueError, '请选择'):
            self.work.start_remote_fastq(self.sample)
        stale = self.peak_form('broad', '保留记录')
        narrow = self.work.sample_context(self.sample, changes=self.peak_form('narrow', '保留记录'))
        nr = narrow['first_pass_input']['peak_setting']['revision']
        with self.assertRaisesRegex(ValueError, '其他窗口'):
            self.work.sample_context(self.sample, changes=stale)
        with self.assertRaisesRegex(ValueError, '峰型无效'):
            self.work.sample_context(self.sample, changes=self.peak_form('自动'))
        fresh = Workbench(self.root)
        self.assertEqual(fresh.supercomputer_fastq_status()['inputs'][0], narrow['first_pass_input'])
        with patch.object(fresh, 'queue_remote_fastq', side_effect=lambda x: x) as submit:
            self.assertEqual(fresh.start_remote_fastq(self.sample, nr)['peak_mode'], 'narrow')
            broad = self.work.sample_context(self.sample, changes=self.peak_form('broad', '保留记录'))
            br = broad['first_pass_input']['peak_setting']['revision']
            self.assertNotEqual(nr, br)
            for revision in (nr, None):
                with self.assertRaisesRegex(ValueError, '设置已变化'):
                    fresh.start_remote_fastq(self.sample, revision)
            plan = fresh.start_remote_fastq(self.sample, br)
            self.assertEqual((plan['peak_mode'], plan['control'], plan['publish_delivery']), ('broad', self.control, True))
            self.assertEqual(submit.call_count, 2)
        edited = self.work.sample_context(self.sample, changes={'notes': '新的备注'})
        self.assertEqual(edited['first_pass_input']['peak_setting']['revision'], br)
        reset = self.work.sample_context(self.sample, changes=self.peak_form('', '新的备注'))
        self.assertFalse(reset['first_pass_input']['can_start'])
        choice = self.peak_form('broad', '新的备注')
        self.cfg['first_pass']['data'] += '-other'
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        with self.assertRaisesRegex(ValueError, '设置已变化'):
            self.work.sample_context(self.sample, changes=choice)
        self.cfg['samples'][0].update(start_block='文库身份待核定', required_setting='peak_mode')
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        blocked = self.work.sample_context(self.sample)['first_pass_input']
        self.assertEqual(blocked['issue'], '文库身份待核定')
        self.assertNotIn('peak_setting', blocked)
        self.assertFalse(self.work.runs)

    def test_broad_delivery_validates_both_macs_reports_even_when_cached(self):
        from cuttag_web.result_packages import ResultPackage
        source = DisplaySource(self.root)
        filenames = [f'peaks/{k}_peaks.xls' for k in ('without_IgG', 'with_IgG')]
        broad = (b'# This file is generated by MACS version 3.0.3\n# format = BAMPE\n'
                 b'# qvalue cutoff for narrow/strong regions = 5.00e-02\n'
                 b'# qvalue cutoff for broad/weak regions = 1.00e-01\n# Broad region calling is on\n')
        original = source.files[filenames[1]]
        params = {'peak_mode': 'broad', 'peak_setting_revision': 'a' * 64}
        proof = {**params, 'target': self.sample, 'control': self.control, 'reference': 'hg38_noalt',
                 'batch': 'E-test'}
        source.files['samples.tsv'] = (f'sample_id\trole\tigg_sample_id\treference_id\tbatch\n'
             f'{self.sample}\ttarget\t{self.control}\thg38_noalt\tE-test\n{self.control}\tIgG\t\thg38_noalt\tE-test\n').encode()
        source.files[PEAK_SETTING_RECORD] = json.dumps(proof).encode()
        for filename in filenames:
            source.files[filename] = broad
        source.update_checksums()
        saved = receive_results(self.root, source, peak_plan=params)
        self.assertEqual(ResultPackage(self.root, saved['package_id']).inspect(self.sample)['summary']['settings']['peak_mode'], 'broad')
        self.assertTrue(receive_results(self.root, source, peak_plan=params)['reused'])
        with self.assertRaisesRegex(ValueError, '设置与已确认'):
            receive_results(self.root, source, peak_plan={**params, 'peak_setting_revision': 'd' * 64})
        for wrong in (original, broad.replace(b'1.00e-01', b'2.00e-01')):
            source.files[filenames[1]] = wrong
            with self.assertRaisesRegex(ValueError, '峰型或阈值'):
                receive_results(self.root, source, peak_plan=params)
        source.files[filenames[1]] = broad.replace(b'is on', b'is off')
        with self.assertRaisesRegex(ValueError, 'MACS3'):
            peak_parameters(source, 'with_IgG')

    def test_check_is_read_only_and_approval_is_bound_to_the_batch_and_reads(self):
        with patch.object(self.work, 'watch_remote_fastq') as watch:
            approval = self.approve(self.paired)
            (self.igg / 'test-igg_1.fq.gz.md5').write_text('1' * 32 + '  test-igg_1.fq.gz')
            with self.assertRaisesRegex(ValueError, '已变化'):
                self.submit(approval)
            approval = self.approve(self.single)
            (self.history / 'qc/fastp.log').write_text('new size')
            with self.assertRaisesRegex(ValueError, '已变化'):
                self.submit(approval)
            with self.assertRaisesRegex(ValueError, '先核对文件'):
                self.submit({**self.single, 'confirmed': False})
            with self.assertRaisesRegex(ValueError, '不同测序交付'):
                self.check({**self.single, 'data': str(self.project / 'E100-another')})
            (self.project / 'E100-another').mkdir()
            with self.assertRaisesRegex(ValueError, '唯一'):
                self.check(self.paired)
            self.assertEqual(self.check({**self.paired, 'data': str(self.raw)})['data'], str(self.raw))
            with self.assertRaisesRegex(ValueError, '项目或测序批次'):
                self.check({**self.paired, 'data': str(self.igg)})
            (self.history / 'clean/test-target.R2.fq.gz').unlink()
            with self.assertRaisesRegex(ValueError, 'R2'):
                self.check(self.single)
            watch.assert_not_called()
            self.assertFalse(self.work.runs)

    def test_only_pending_targets_and_team_scoped_inputs_can_be_registered(self):
        with self.assertRaisesRegex(ValueError, '所属的超算项目'):
            self.check({**self.paired, 'directory': str(self.root)})
        for sample in (self.control, 'unknown'):
            with self.assertRaisesRegex(ValueError, '目标样本'):
                self.work.register_first_pass(sample, self.single)
        with self.assertRaisesRegex(ValueError, '不能使用目标'):
            self.check({**self.paired, 'control_id': self.sample})
        self.cfg['samples'] = [{'sample_id': self.sample, 'start_block': '峰型待核定'}]
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        with self.assertRaisesRegex(ValueError, '已有首算设置'):
            self.check(self.single)
        self.cfg.update(samples=[], differential={})
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        with self.assertRaisesRegex(ValueError, '历史比对目录'):
            self.check(self.single)
        self.assertEqual(self.check({**self.single, 'history': str(self.history)})['bam'], str(self.bam))
        with patch.object(SupercomputerResults, 'connected', return_value=False), self.assertRaisesRegex(ValueError, '先连接'):
            self.check(self.paired)

    def test_older_or_wrongly_labelled_delivery_cannot_be_reused(self):
        with patch.object(self.work, 'watch_remote_fastq'):
            plan = self.submit(self.approve(self.paired))['remote_fastq']['plan']
        remote = FastqJob(self.root, plan).remote
        old = DisplaySource(self.root)
        with patch.object(remote, 'completed_packages', return_value=[('previous', old)]):
            with self.assertRaisesRegex(ValueError, '刷新同步'):
                find_existing_delivery(self.root, remote, plan)
        old.files[FIRST_PASS_RECORD] = json.dumps({**plan, 'batch': 'another-batch'}).encode()
        old.update_checksums()
        with self.assertRaisesRegex(ValueError, '测序批次'):
            receive_results(self.root, old, registration_id=plan['registration_id'])
        self.assertFalse(sample_library.library(self.work)['originals'])

    def processing(self, *, paired=True, source='fastq', peak='broad', norm='Spike-in', duplicate='remove'):
        fields = dict(self.paired) if paired else {'mode': 'single', 'data': ''}
        if source == 'bam':
            fields.update(history='')
        spike = {self.sample: 20000, **({self.control: 5000} if paired else {})} if norm == 'Spike-in' else {}
        fields['options'] = dict(source=source, peak_mode=peak, normalization=norm, duplicate_mode=duplicate,
                                 spikein_fragments=spike)
        return fields

    def test_selectable_plans_bind_all_options_and_allow_fastq_without_control(self):
        from cuttag_web.first_pass_registration import checked_plan
        revisions = set()
        for source in ('fastq', 'bam'):
            for paired in (True, False):
                for duplicate in ('mark', 'remove'):
                    for norm in ('CPM', 'Spike-in'):
                        for peak in ('narrow', 'broad'):
                            fields = self.processing(source=source, paired=paired, peak=peak, norm=norm, duplicate=duplicate)
                            plan = checked_plan(self.root, self.sample, fields)
                            self.assertEqual(plan['stage'], 'paired_bam' if source == 'bam' and paired else source)
                            self.assertEqual(plan['control'], self.control if paired else '')
                            self.assertEqual('bam_history' in plan, source == 'bam')
                            self.assertEqual('control_data' in plan, paired)
                            self.assertEqual(len(plan['reads']), 4 if paired else 2)
                            self.assertEqual(worker.processing_revision(plan), plan['peak_setting_revision'])
                            self.assertNotIn(plan['registration_id'], revisions)
                            revisions.add(plan['registration_id'])
        self.assertEqual(len(revisions), 32)
        self.bam.unlink()
        self.assertEqual(self.check(self.processing(paired=False))['bam'], '')
        self.assertFalse(self.work.runs)

    def test_configured_target_can_change_control_or_choose_none_without_bypassing_other_blocks(self):
        self.cfg['samples'] = [{'sample_id': self.sample, 'batch': 'E100'}]
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        item, = self.work.supercomputer_fastq_status()['inputs']
        self.assertTrue(item['can_configure'])
        self.assertFalse(item['can_start'])
        self.assertEqual(self.check(self.processing(paired=False))['control'], '')
        self.cfg['samples'] = [{'sample_id': self.sample, 'control_id': 'previous-igg', 'batch': 'E100',
                                'required_setting': 'peak_mode'}]
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        self.assertEqual(self.check(self.processing())['control'], self.control)
        self.assertEqual(self.check(self.processing(paired=False))['control'], '')
        self.cfg['samples'][0]['start_block'] = '文库身份待核定'
        (self.root / CONFIG).write_text(json.dumps(self.cfg))
        item, = self.work.supercomputer_fastq_status()['inputs']
        self.assertFalse(item['can_configure'])
        with self.assertRaisesRegex(ValueError, '身份待核定'):
            self.check(self.processing())
        self.assertFalse(self.work.runs)

    def test_recheck_before_submit_rejects_changed_counts_invalid_choices_and_wrong_igg(self):
        fields = self.processing()
        approval = self.approve(fields)
        for changed in (dict(peak_mode='narrow'), dict(duplicate_mode='mark'),
                        dict(spikein_fragments={self.sample: 1, self.control: 2}),
                        dict(normalization='CPM', spikein_fragments={})):
            with self.subTest(changed=changed), self.assertRaisesRegex(ValueError, '已变化'):
                self.submit({**approval, 'options': {**fields['options'], **changed}})
        for changed in (dict(source='url'), dict(peak_mode='unknown'), dict(duplicate_mode='none'),
                        dict(normalization='BPM'), dict(normalization='CPM'), dict(spikein_fragments={}),
                        dict(spikein_fragments={self.sample: 20}), dict(spikein_fragments={self.control: 0, self.sample: 1}),
                        dict(spikein_fragments={self.sample: True, self.control: 1}), dict(arbitrary_option=True)):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                self.check({**fields, 'options': {**fields['options'], **changed}})
        with self.assertRaisesRegex(ValueError, '不能使用目标'):
            self.check({**fields, 'control_id': self.sample.upper()})
        with self.assertRaisesRegex(ValueError, '批次'):
            self.check({**fields, 'directory': str(self.raw)})
        with self.assertRaisesRegex(ValueError, '确认'):
            self.submit({**approval, 'confirmed': False})
        self.assertFalse(self.work.runs)

    def fixture_delivery(self, fields):
        from cuttag_web.first_pass_registration import checked_plan
        source = DisplaySource(self.root)
        plan = checked_plan(self.root, self.sample, fields)
        data = source.files
        data['samples.tsv'] = (b'sample_id\trole\tigg_sample_id\treference_id\tbatch\n'
                               b'test-target\ttarget\ttest-igg\thg38_noalt\tE100\n'
                               b'test-igg\tIgG\t\thg38_noalt\tE101\n')
        ids = [self.sample, self.control]
        if not plan['control']:
            ids.pop()
            for name in ('samples.tsv', 'qc.tsv', 'peak_qc.tsv', 'run_manifest.tsv'):
                data[name] = b''.join(line for line in data[name].replace(b'\ttarget\ttest-igg\t', b'\ttarget\t\t')
                                      .splitlines(keepends=True) if b'test-igg' not in line and b'with_IgG' not in line)
        if plan['peak_mode'] == 'broad':
            for label in ('with_IgG', 'without_IgG'):
                data[f'peaks/{label}_peaks.xls'] = (
                    b'# This file is generated by MACS version 3.0.3\n# format = BAMPE\n'
                    b'# qvalue cutoff for narrow/strong regions = 5.00e-02\n'
                    b'# qvalue cutoff for broad/weak regions = 1.00e-01\n# Broad region calling is on\n')
        for label in ('with_IgG', 'without_IgG') if plan['control'] else ('without_IgG',):
            control = "['results/samples/test-igg/alignment/test-igg.bam']" if label == 'with_IgG' else 'None'
            data[f'peaks/{label}_peaks.xls'] += (
                f"\n# ChIP-seq file = ['results/samples/test-target/alignment/test-target.bam']\n"
                f"# control file = {control}\n").encode()
        data['provenance/scripts/sample.sh'] = b'bash workflow/r2/host-"$s".sh "$s"\n'
        data[PEAK_SETTING_RECORD] = json.dumps({k: plan[k] for k in (
            'target', 'control', 'reference', 'batch', 'peak_mode', 'peak_setting_revision')}).encode()
        data[FIRST_PASS_RECORD] = json.dumps({
            **{k: plan[k] for k in ('registration_id', 'target', 'control', 'batch', 'reference', 'stage', 'reads')},
            'control_batch': plan.get('control_batch', ''), 'processing_revision': plan['peak_setting_revision'],
            **({'version_of': plan['version_of']} if 'version_of' in plan else {})}).encode()
        job = self.root / plan['registration_id']
        (job / 'workflow/r2').mkdir(parents=True)
        (job / 'results').mkdir()
        for sid in ids:
            script = job / 'workflow/r2' / f'host-{sid}.sh'
            script.write_text(worker.host_recipe(plan, sid))
            (job / 'tmp' / sid / 'host').mkdir(parents=True)
            before, marked = (120, 0) if plan['duplicate_mode'] == 'remove' else (100, 20)
            (job / 'tmp' / sid / 'host/counts.tsv').write_text(f'{before}\t100\t{marked}\n')
            data[f'samples/{sid}/fragments/count.txt'] = b'100\n'
            data[f'samples/{sid}/alignment/flagstat.txt'] = (
                f'200 + 0 in total (QC-passed reads + QC-failed reads)\n{2*marked} + 0 duplicates\n').encode()
        worker.record_processing(job, plan, ids)
        for path in (job / 'results/provenance').iterdir():
            data[str(path.relative_to(job / 'results'))] = path.read_bytes()
        source.update_checksums()
        return source, plan

    def test_processing_return_and_cached_validation_including_single_and_paired_bam(self):
        from cuttag_web.result_packages import ResultPackage
        for paired, start, norm, dup, peak in [(False, 'fastq', 'CPM', 'mark', 'narrow'),
                                                (True, 'bam', 'Spike-in', 'remove', 'broad')]:
            source, plan = self.fixture_delivery(self.processing(
                paired=paired, source=start, norm=norm, duplicate=dup, peak=peak))
            received = receive_results(self.root, source, registration_id=plan['registration_id'], peak_plan=plan)
            package = ResultPackage(self.root, received['package_id'])
            case = self.work.result_package_case(package, self.sample)
            self.assertTrue(case['version_available'])
            self.assertEqual(case['processing']['stage'], plan['stage'])
            self.assertEqual(case['run_parameters']['target.bw']['normalization'], norm)
            self.assertEqual(case['run_parameters']['target.bw']['duplicate_mode'], dup)
            self.assertEqual(case['run_parameters']['target.bw']['effective_fragments'], '100')
            self.assertEqual(case['run_parameters']['baseline.bed']['peak_mode'], peak)
            self.assertEqual(case['view']['tracks'][-1]['rule']['peak_mode'], peak)
            if paired:
                self.assertEqual(case['run_parameters']['target.bw']['scale_factor'], '0.5')
                self.assertEqual(case['run_parameters']['igg.bw']['scale_factor'], '2.0')
                self.assertEqual(case['run_parameters']['with-igg.bed']['broad_cutoff'], '0.1')
                self.assertEqual(case['summary']['settings']['normalization'], 'Spike-in')
                self.assertNotIn('spikein_fragments', json.dumps(case['summary']))
            self.assertTrue(receive_results(self.root, source, peak_plan=plan)['reused'])
            source.files[f'samples/{self.sample}/fragments/count.txt'] = b'99\n'
            with self.assertRaisesRegex(ValueError, '校验'):
                receive_results(self.root, source)
            source.update_checksums()
            with self.assertRaisesRegex(ValueError, '片段表'):
                receive_results(self.root, source)

    def test_macs3_record_must_have_the_chosen_target_and_exact_control_even_after_caching(self):
        source, plan = self.fixture_delivery(self.processing())
        receive_results(self.root, source, peak_plan=plan)
        for label, before, after in (
                ('with_IgG', b'test-igg.bam', b'wrong-igg.bam'),
                ('with_IgG', b'test-target.bam', b'test-igg.bam'),
                ('with_IgG', b"['results/samples/test-igg/alignment/test-igg.bam']", b'None'),
                ('without_IgG', b'None', b"['test-igg.bam']")):
            name = f'peaks/{label}_peaks.xls'
            original = source.files[name]
            self.assertIn(before, original)
            source.files[name] = original.replace(before, after)
            with self.subTest(label=label, control=after), self.assertRaisesRegex(ValueError, 'MACS3 实际'):
                receive_results(self.root, source, peak_plan=plan)
            source.files[name] = original

    def test_processing_tampering_and_relinked_script_are_rejected(self):
        source, plan = self.fixture_delivery(self.processing())
        record = json.loads(source.files[worker.PROCESSING_RECORD])
        for key, val in [('scale_factor', 1.0), ('marked_fragments', 1), ('effective_fragments', 102),
                         ('spikein_fragments', True), ('normalization', 'CPM')]:
            prior = dict(record['libraries'][self.sample])
            record['libraries'][self.sample][key] = val
            source.files[worker.PROCESSING_RECORD] = json.dumps(record).encode()
            source.update_checksums()
            with self.subTest(key=key), self.assertRaises(ValueError):
                receive_results(self.root, source, peak_plan=plan)
            record['libraries'][self.sample] = prior
        source.files[worker.PROCESSING_RECORD] = json.dumps(record).encode()
        source.files['provenance/host-test-target.sh'] = source.files['provenance/host-test-igg.sh']
        source.update_checksums()
        with self.assertRaisesRegex(ValueError, '脚本'):
            receive_results(self.root, source)
        del source.files[worker.PROCESSING_RECORD]
        source.update_checksums()
        with self.assertRaisesRegex(ValueError, '凭据'):
            receive_results(self.root, source)
        self.assertFalse(sample_library.library(self.work)['originals'])

    def test_independent_version_keeps_existing_delivery_and_has_a_distinct_approval(self):
        from cuttag_web.downstream_results import result_report
        from cuttag_web.result_packages import ResultPackage
        source, plan = self.fixture_delivery(self.processing())
        old = receive_results(self.root, source, peak_plan=plan)['package_id']
        old_package = ResultPackage(self.root, old)
        before = old_package.folder
        old_context = self.work.sample_context(self.sample, old)
        confirmed = ['target_antibody', 'biological_replicates', 'igv_review', 'control_design', 'spikein_quantitation']
        verified = self.work.sample_context(self.sample, old, changes=dict(
            values={'group': 'G1', 'biological_replicate': 'R1'}, confirmed=confirmed, new_images=[],
            keep_images=[], revision=old_context['revision']))
        report = result_report(old, self.work.result_package_case(old_package, self.sample), [])
        for label in ['宽峰', '宽区域 q ≤ 0.1', '20,000', '缩放系数', '0.5', '移除', 'Spike-in']:
            self.assertIn(label, report)
        original = {str(p): p.read_bytes() for p in before.rglob('*') if p.is_file()}
        fields = self.processing(paired=False, norm='CPM', peak='narrow', duplicate='mark')
        approval = self.approve(fields)
        with self.assertRaisesRegex(ValueError, '已有这份超算交付'):
            self.submit(approval)
        with self.assertRaisesRegex(ValueError, '已变化'):
            self.submit({**approval, 'version_of': old})
        fields.update(version_of=old)
        with patch.object(self.work, 'watch_remote_fastq') as watch:
            approved = self.approve(fields)
            run = self.submit(approved)
            self.assertEqual(self.submit(approved)['id'], run['id'])
            watch.assert_called_once()
        new_plan = run['remote_fastq']['plan']
        self.assertEqual(new_plan['version_of'], old)
        remote = FastqJob(self.root, new_plan).remote
        with patch.object(remote, 'completed_packages', return_value=[('previous', source)]):
            self.assertIsNone(find_existing_delivery(self.root, remote, new_plan))
        new_source, plan = self.fixture_delivery(fields)
        new = receive_results(self.root, new_source, peak_plan=plan)['package_id']
        self.assertNotEqual(old, new)
        self.assertEqual(ResultPackage(self.root, new).supercomputer['version_of'], old)
        refreshed = self.work.sample_context(self.sample, new)
        self.assertEqual(set(refreshed['confirmed']), {'target_antibody', 'biological_replicates'})
        self.assertEqual(refreshed['values'], verified['values'])
        self.assertEqual(self.work.sample_context(self.sample, old)['revision'], verified['revision'])
        current = next(s for s in sample_library.library(self.work)['samples'] if s['sampleId'] == self.sample)
        self.assertEqual(current['originals'][0]['packageId'], new)
        self.assertEqual(current['originals'][0]['versionOf'], old)
        self.assertEqual(original, {str(p): p.read_bytes() for p in before.rglob('*') if p.is_file()})
