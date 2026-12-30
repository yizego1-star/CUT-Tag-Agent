"""Offline contract checks, also run inside the actual Windows portable runtime."""

import copy
import gzip
import hashlib
import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path
from itertools import combinations
from unittest.mock import patch

from cuttag_web import differential, matched, track_comparison
from cuttag_web.server import Workbench
from cuttag_web.supercomputer_files import CONFIG, RemoteDirectory
from tools.differential_design import digest
from tools.matched_design import HG38, REFERENCES, BRANCHES, ROLES, check_plan, expected_files, index
from tools.matched_processing import Mask, check_call

RUN = 'run-abcdef000123'


def fixture(root, target='H3K27ac', source_samples=None):
    cfg = dict(
        directory='test/project/results',
        rerun=dict(
            directory='test/project_agent_reruns',
            partition='cpu',
            cpus=4,
            memory='4G',
            time='01:00:00',
            source_job='1200',
        ),
        differential=dict(rscript='/test/R/bin/Rscript', samples=[]),
    )
    (root / CONFIG).parent.mkdir(exist_ok=True, parents=True)
    (root / CONFIG).write_text(json.dumps(cfg), encoding='utf-8')
    for i, side in enumerate('AABB'):
        s = source_samples[i] if source_samples else {}
        sid, igg = f'lib{i}', f'control{i}'
        batch = f'batch{1 + i % 2}'
        fingerprint = s.get('digest', digest([i, target]))
        package = root / 'data/result_packages' / (sid + '-' + fingerprint[:12])
        package.mkdir(parents=True)
        info = dict(
            source='supercomputer',
            storage='remote',
            directory=cfg['directory'],
            folder=sid,
            digest=fingerprint,
            retained={k: ['bam', 'bai'] for k in (sid, igg)},
            ssh_identity='legacy',
            processing=dict(duplicate_mode='mark', normalization='CPM', peak_mode='narrow'),
        )
        if i == 1 and not source_samples:
            info.update(
                version_of=sid + '-000000000001',
                first_pass_run='run-123456abcdef',
                folder='',
                directory=cfg['rerun']['directory'] + '/run-123456abcdef/results',
            )
        (package / 'source.json').write_text(json.dumps(info), encoding='utf-8')
        (package / 'remote-index.json').write_text(json.dumps(dict(source=info, files={})), encoding='utf-8')
        (package / 'samples.tsv').write_text(
            'sample_id\trole\tcontrol_id\treference\ttarget\tlayout\tbatch\tgroup\tcondition\tantibody\tprotocol\tbiological_replicate\n'
            f'{sid}\ttarget\t{igg}\thg38_noalt\t{target}\tpaired-end\t{batch}\tgroup{side}\tdemo\tdemo\tdemo\tindependent{i}\n'
            f'{igg}\tigg\t\thg38_noalt\tIgG\tpaired-end\t{batch}\t\t\t\t\t\n',
            encoding='utf-8',
        )
        (package / 'qc.tsv').write_text(
            'sample_id\teffective_fragments\n'
            f'{sid}\t{s.get("target_fragments", 1000 + i)}\n{igg}\t{s.get("igg_fragments", 500 + i)}\n',
            encoding='utf-8',
        )
        (package / 'run_manifest.tsv').write_text('sample_id\tkind\tpath\treference\tscope\n', encoding='utf-8')
    return Workbench(root)


def form_data(app):
    data = app.differential_options()['matched']
    assert not data['errors'], data['errors']
    return [
        dict(
            {k: row[k] for k in ('package_id', 'revision', *matched.DESIGN_FIELDS)},
            side='A' if i < 2 else 'B',
            target_spike=20000 + i * 500,
            igg_spike=10000 + i * 120,
        )
        for i, row in enumerate(sorted(data['samples'], key=lambda x: x['sample_id']))
    ]


def plan_for(app):
    entries = form_data(app)
    preview = matched.preview(app.root, entries, app.comparison_experiment)
    request = dict(mode='matched', samples=entries, revision=preview['revision'], confirmed=True)
    return {**differential.plan(app.root, request, app.comparison_experiment), 'run_id': RUN}


def receipt_for(plan):
    samples, modes = plan['samples'], plan['matched']['peak_modes']
    summary = {k: plan[k] for k in ('samples', 'target', 'groups', 'formula', 'worker_sha256', 'matched')}
    del summary['samples']
    summary.update(
        job_id='1234',
        analysis='differential',
        schema=4,
        synthetic=False,
        design=plan['design_digest'],
        sample_ids=[s['sample_id'] for s in samples],
        modes={},
        sizes=HG38,
        libraries=[],
        calls=[],
        annotations={},
    )
    for i, s in enumerate(samples):
        lib = index(i)
        row = dict(
            library=lib,
            sample_id=s['sample_id'],
            control=s['control'],
            inputs={k: digest([i, k]) for k in ('target', 'igg', 'target_index', 'igg_index', 'reference')},
        )
        for role in ROLES:
            n = s[role + '_fragments']
            spike = s[role + '_spike']
            row[role] = dict(input=n, retained=n - 1, excluded=1, spike=spike, scale=10000 / spike)
        summary['libraries'].append(row)
        for branch in BRANCHES:
            for mode in modes:
                bed = f'{branch}.{lib}.{mode}.bed'
                summary['calls'].append(
                    dict(
                        bed=bed,
                        sample_id=s['sample_id'],
                        control=s['control'],
                        mode=mode,
                        branch=branch,
                        library=lib,
                        peaks=2,
                        macs3='3.1.0',
                        qvalue=0.05,
                        broad_cutoff=0.1 if mode == 'broad' else None,
                    )
                )
                summary['annotations'][bed] = dict(peaks=2, mapped=2, enhancer=1, regions={'Intron': 2})
    for mode in modes:
        summary['annotations'][f'{mode}.consensus_peaks.bed'] = dict(
            peaks=3, mapped=3, enhancer=1, regions={'Exon': 3}
        )
        comparisons, sources = {}, {}
        sides = {index(i): s['side'] for i, s in enumerate(samples)}
        for key, side in dict(**sides, A='A', B='B').items():
            comparisons[key] = dict(
                foreground=key, background='A' if side == 'B' else 'B', tested=3, significant=1
            )
            sources[key] = dict(
                bed=f'{mode}.group_{key}.bed' if key in ('A', 'B') else f'filtered.{key}.{mode}.bed',
                usable=2,
                skipped=0,
                sha256=digest([mode, key]),
            )
        summary['modes'][mode] = dict(
            consensus_peaks=3,
            replicate_qc=dict(
                regions=3,
                counts_sha256=digest(mode + '.counts.tsv'),
                pairs=[
                    dict(
                        samples=[a['sample_id'], b['sample_id']],
                        groups=[a['group'], b['group']],
                        both=2,
                        either=3,
                        spearman=0.8,
                    )
                    for a, b in combinations(samples, 2)
                ],
            ),
            sides=dict(A=1, B=1, untested=0, background=1),
            counted_fragments=[10] * 4,
            effective_fragments=[x['target']['retained'] for x in summary['libraries']],
            input_peaks=[f'filtered.{key}.{mode}.bed' for key in sides],
            motifs=dict(sources=sources, comparisons=comparisons),
            preview=[],
        )
    return dict(
        summary=summary, files={name: dict(bytes=1, sha256=digest(name)) for name in expected_files(samples)}
    )


def mock_collect(root, plan, receipt, *, bad_lines=False):
    job = differential.Job(root, plan)
    rows = matched.checked_tables(plan, receipt, '1234')

    def wc(script, **kwargs):
        assert script.startswith('wc -l ')
        return ''.join(f'{rows[name] + int(bad_lines)} {name}\n' for name in script.split()[2:]).encode()

    def verify(files):
        return {name: dict(**x, stamp=f'{x["bytes"]}:demo') for name, x in files.items()}

    with (
        patch.object(job, 'in_job', return_value=json.dumps(receipt).encode()),
        patch.object(RemoteDirectory, 'verify_files', side_effect=verify),
        patch.object(RemoteDirectory, 'read_only', side_effect=wc),
    ):
        return job.collect('1234', [])


class MatchedTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.app = fixture(self.root)

    def test_paired_inventory_selects_exact_versions_and_never_uses_old_peaks(self):
        data = self.app.differential_options()
        self.assertEqual(data['samples'], [])
        self.assertEqual(len(data['matched']['samples']), 4)
        plan = plan_for(self.app)
        self.assertEqual(plan['samples'][1]['first_pass_run'], 'run-123456abcdef')
        self.assertEqual(plan['matched']['peak_modes'], ['broad', 'narrow'])
        self.assertEqual(plan['groups'], ['groupA', 'groupB'])
        self.assertEqual(plan['formula'], '~ batch + side')
        self.assertNotIn('go_sha256', plan)
        with tempfile.TemporaryDirectory() as d:
            m = plan_for(fixture(Path(d).resolve(), 'H3K4me1'))
            self.assertEqual(m['matched']['peak_modes'], ['broad'])
            self.assertFalse(any('.narrow.' in file for file in expected_files(m['samples'])))
        self.assertEqual(self.app.runs, {})

    def test_catalog_requires_matching_batch_and_never_relabels_an_already_filtered_delivery(self):
        package = next((self.root / 'data/result_packages').glob('lib0-*'))
        sheet = package / 'samples.tsv'
        sheet.write_text(sheet.read_text().replace('H3K27ac', ''), encoding='utf-8')
        path = self.root / '.local/experiment_catalog.json'

        def listed(batch):
            catalog = dict(
                id='synthetic', samples=dict(lib0=dict(target='H3K4me1', batch=batch, protocol='test'))
            )
            path.write_text(json.dumps(catalog), encoding='utf-8')
            return self.app.differential_options()['matched']

        self.assertEqual(len(listed('other')['samples']), 3)
        (sample,) = [s for s in listed('batch1')['samples'] if s['sample_id'] == 'lib0']
        self.assertEqual(sample['target'], 'H3K4me1')
        manifest = package / 'run_manifest.tsv'
        manifest.write_text(
            'sample_id\tkind\tpath\treference\tscope\tblacklist_applied\n'
            'lib0\tbam\tdata.bam\thg38_noalt\tsample\ttrue\n',
            encoding='utf-8',
        )
        restricted = listed('batch1')
        self.assertEqual(len(restricted['samples']), 3)
        self.assertIn('黑名单', restricted['errors'][0])

    def test_obsolete_package_changed_design_or_stale_confirmation_cannot_submit(self):
        rows = form_data(self.app)
        check = matched.preview(self.root, rows, self.app.comparison_experiment)
        self.assertEqual((check['tracks'], check['peak_calls']), (32, 16))
        changed = [dict(row) for row in rows]
        changed[0]['target_spike'] += 1
        with self.assertRaisesRegex(ValueError, '重新核对'):
            self.app.start_differential(
                dict(mode='matched', samples=changed, revision=check['revision'], confirmed=True)
            )
        for change in [
            dict(revision='x'),
            dict(side='bad'),
            dict(package_id='../../outside'),
            dict(batch='other'),
            dict(biological_replicate='independent1'),
            dict(antibody='different'),
            dict(group='groupB'),
            dict(protocol='new'),
            dict(target_spike=0),
            dict(igg_spike=True),
            dict(target_spike=1.2),
            dict(igg_spike=10**10 + 1),
            dict(control='swap'),
            dict(unknown=''),
            dict(condition='bad\nline'),
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                matched.preview(self.root, [{**rows[0], **change}, *rows[1:]], self.app.comparison_experiment)
        with self.assertRaises(ValueError):
            matched.preview(self.root, rows[:3], self.app.comparison_experiment)
        self.assertEqual(self.app.runs, {})

    def test_design_guards_reference_identity_shared_controls_and_batch(self):
        base = plan_for(self.app)
        for change in [
            dict(control='lib1'),
            dict(control='control1'),
            dict(folder='..'),
            dict(first_pass_run=RUN),
            dict(duplicate_mode='remove'),
            dict(target='H3K4me1'),
            dict(igg_fragments=0),
        ]:
            plan = copy.deepcopy(base)
            plan['samples'][0].update(change)
            plan['design_digest'] = digest(plan['samples'])
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_plan(plan)
        plan = copy.deepcopy(base)
        for s in plan['samples']:
            s['batch'] = s['side']
        plan['design_digest'] = digest(plan['samples'])
        with self.assertRaisesRegex(ValueError, '批次'):
            check_plan(plan)
        plan = copy.deepcopy(base)
        plan['matched']['control'] = 'without_IgG'
        with self.assertRaises(ValueError):
            check_plan(plan)

    def test_bundle_is_pinned_cross_platform_and_sent_whole(self):
        plan = plan_for(self.app)
        data = matched.bundle()
        self.assertEqual(hashlib.sha256(data).hexdigest(), plan['worker_sha256'])
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for name, sha in REFERENCES.items():
                self.assertEqual(hashlib.sha256(gzip.decompress(z.read(name + '.gz'))).hexdigest(), sha)
            for name in z.namelist():
                if name.endswith('.py'):
                    compile(z.read(name).decode('utf-8'), name, 'exec')
            self.assertIn('normalized=TRUE', z.read('differential.R').decode())
        job = differential.Job(self.root, plan)
        with patch.object(job, 'ssh', return_value=b'123\n') as call:
            self.assertEqual(job.submit(), '123')
            self.assertEqual(call.call_args.kwargs['data'], data)
            self.assertGreaterEqual(call.call_args.kwargs['timeout'], 120)
            self.assertNotIn('\\', call.call_args.args[1][0])
        plan['worker_sha256'] = '0' * 64
        with self.assertRaisesRegex(ValueError, '版本'):
            job.submit()

    def test_large_alignment_verification_scales_timeout_without_copying_files(self):
        remote = RemoteDirectory(self.root, 'test/project/results')
        for size, minimum in ((128, 180), (5_000_000_000, 600)):
            meta = {'bytes': size, 'sha256': digest(size)}
            with patch.object(remote, 'read_only', return_value=f'lib.bam\t{size}:stamp\n'.encode()) as ask:
                result = remote.verify_files({'lib.bam': meta})
            self.assertEqual(result['lib.bam']['stamp'], f'{size}:stamp')
            self.assertGreaterEqual(ask.call_args.kwargs['timeout'], minimum)
            self.assertIn('sha256sum', ask.call_args.args[0])
            self.assertFalse((self.root / 'lib.bam').exists())

    def test_filter_half_open_edges_and_insert_crossing(self):
        p = self.root / 'mask.tsv'
        p.write_text('chr1\t100\t130\nchr1\t110\t116\nchr1\t130\t170\nchr1\t200\t210\n')
        mask = Mask(p)
        for a, b, overlap in [
            (0, 100, False),
            (0, 101, True),
            (90, 180, True),
            (169, 181, True),
            (170, 200, False),
            (199, 220, True),
            (210, 220, False),
            (0, 260, True),
        ]:
            self.assertEqual(mask.overlaps('chr1', a, b), overlap)
        p.write_text('chr1\t-5\t100\n')
        with self.assertRaises(ValueError):
            Mask(p)

    def test_wrong_macs_input_or_cutoff_is_rejected(self):
        p = self.root / 'peaks.xls'
        header = (
            '# This file is generated by MACS version 3.1.0\n# format = BAMPE\n'
            "# ChIP-seq file = ['/data/T.bam']\n# control file = ['/data/G.bam']\n"
            '# qvalue cutoff for narrow/strong regions = 5.00e-02\n'
            '# qvalue cutoff for broad/weak regions = 1.00e-01\n'
        )
        p.write_text(header)
        self.assertEqual(check_call(p, '/data/T.bam', '/data/G.bam', 'broad'), '3.1.0')
        for before, after in [('/data/G', '/raw/G'), ('/data/T', '/raw/T'), ('5.00', '6.00'), ('1.00', '2.00')]:
            p.write_text(header.replace(before, after))
            with self.assertRaises(ValueError):
                check_call(p, '/data/T.bam', '/data/G.bam', 'broad')

    def test_rejects_wrong_control_foreground_counts_and_missing_outputs(self):
        plan = plan_for(self.app)
        base = receipt_for(plan)
        matched.checked_tables(plan, base, '1234')
        for parent, key, val in [
            (('calls', 0), 'control', 'swap'),
            (('libraries', 0, 'target'), 'excluded', 99),
            (('libraries', 1, 'igg'), 'scale', 123),
            (('modes', 'broad'), 'input_peaks', ['unfiltered.L01.broad.bed']),
            (('modes', 'broad', 'motifs', 'comparisons', 'B'), 'background', 'B'),
            (('modes', 'broad', 'motifs', 'comparisons', 'L01'), 'background', 'A'),
            (('modes', 'narrow'), 'consensus_peaks', 101),
            (('modes', 'narrow', 'sides'), 'B', 0),
            (('modes', 'narrow', 'replicate_qc'), 'counts_sha256', '0' * 64),
            (('modes', 'broad', 'replicate_qc', 'pairs', 0), 'both', 5),
            (('annotations', 'filtered.L01.broad.bed'), 'mapped', 3),
            (('sizes',), 'chr1', 200),
            (('calls', 2), 'mode', 'not-requested'),
            ((), 'job_id', '1235'),
        ]:
            rec = copy.deepcopy(base)
            x = rec['summary']
            for p in parent:
                x = x[p]
            x[key] = val
            with self.subTest(key=key), self.assertRaises(ValueError):
                matched.checked_tables(plan, rec, '1234')
        for key in (
            'broad.normalized_counts.tsv',
            'filtered.L01.target.CPM.bw',
            'unfiltered.L02.igg.Spike-in.bw',
            'filtered.L01.narrow.bed',
            'broad.homer_B.tsv',
            'narrow.union_annotation.tsv',
        ):
            rec = copy.deepcopy(base)
            del rec['files'][key]
            with self.assertRaises(ValueError):
                matched.checked_tables(plan, rec, '1234')
        with self.assertRaisesRegex(ValueError, '行数'):
            mock_collect(self.root, plan, base, bad_lines=True)
        self.assertEqual(differential.results(self.root), [])

    def test_registered_outputs_have_all_scales_and_correct_igv_routes(self):
        plan = plan_for(self.app)
        mock_collect(self.root, plan, receipt_for(plan))
        (record,) = differential.results(self.root)
        self.assertEqual(record['summary']['matched'], plan['matched'])
        self.assertEqual(len(record['files']), 156)
        self.assertEqual(differential.file(self.root, RUN, 'broad.normalized_counts.tsv').size, 1)
        with self.assertRaises(ValueError):
            differential.file(self.root, RUN, '../plan.json')
        tracks = [r for r in track_comparison.catalog_tracks(self.app)['tracks'] if r['package'] == RUN]
        self.assertEqual(len(tracks), 48)
        selected = [
            x['id']
            for x in tracks
            if x['owner'] == 'lib0'
            and x['role'] == 'target'
            and x['matched_mode'] == 'broad'
            and x['normalization'] == 'CPM'
        ]
        view = track_comparison.comparison(
            self.app, dict(ids=selected, locus='RARB', peaks='auto', scale='target', genes=True)
        )
        self.assertEqual(len(view['tracks']), 4)
        self.assertEqual(view['reference']['url'], f'/api/differential/{RUN}/reference.chrom.sizes')
        self.assertEqual(
            {x['rule']['blacklist_applied'] for x in view['tracks'] if x['format'] == 'bed'}, {True, False}
        )
        self.assertEqual({x['rule']['control'] for x in view['tracks'] if x['format'] == 'bed'}, {'control0'})
        self.assertTrue(any(r['url'].endswith('unfiltered.L01.broad.bed') for r in view['tracks']))
