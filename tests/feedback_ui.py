"""Run the real web UI on synthetic fixtures and an in-memory, non-submitting test server.

From the project root run PYTHONPATH=. python3 -B tests/feedback_ui.py.
Requires pyBigWig, Playwright and Chrome. WEB_QA_DIR optionally keeps screenshots.
"""
import json
import math
import os
import random
import shutil
import subprocess
import sys
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import Mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cuttag_web import server as packaged_server
from cuttag_web.server import handler_for
from cuttag_web.supercomputer_results import CONFIG
from test_first_pass_registration import FirstPassRegistrationTest

BASE = Path(packaged_server.__file__).resolve().parents[1]


def build_signals(root):
    import pyBigWig
    sizes = [('chr1', 248956422), ('chr3', 198295559), ('chr6', 170805979)]
    for i, name in enumerate(['Healthy', 'Patient', 'Rescue', 'H3K4me1', 'H3K27ac', 'TEST_TARGET', 'TEST_TF']):
        d = root / 'data/result_packages' / ('synthetic-' + name)
        shutil.copytree(BASE / 'examples/synthetic-demo', d)
        for path in d.glob('*.tsv'):
            body = path.read_text().replace('synthetic-target', name).replace('demo-ref', 'hg38')
            if path.name == 'samples.tsv':
                label = 'demo' if i < 3 else name
                body = '\n'.join(f'{line}\t{extra}' for line, extra in zip(body.splitlines(), ['target', label, 'IgG'])) + '\n'
            path.write_text(body.replace('synthetic-igg', 'IgG-test'))
        (d / 'demo.chrom.sizes').write_text(''.join(f'{c}\t{length}\n' for c, length in sizes))
        positions = [25150000, 25451000, 25705000, 25534000]
        for filename in ['target.bw', 'igg.bw']:
            rng = random.Random(i + 10)
            with pyBigWig.open(str(d / filename), 'w') as wig:
                wig.addHeader(sizes)
                peaks = zip(positions, [1 - i*.11, .55 + i*.12, .8 - i*.1, .14*i])
                heights = list(peaks)
                values = [float(rng.random() * (.13 if i > 2 else .03) + sum(
                    h * math.exp(-((x-pos) / (1200 + 100*i))**2) for pos, h in heights))
                    * (1 if filename == 'target.bw' else .025) for x in range(25000000, 25745000, 250)]
                wig.addEntries('chr3', 25000000, values=values, span=250, step=250)
        for path in d.glob('*.bed'):
            path.write_text(''.join(f'chr3\t{p}\t{p+2000}\n' for p in positions[:len(path.read_text().splitlines())]))


def main():
    fixture = FirstPassRegistrationTest()
    fixture.setUp(portable=True)
    try:
        app = fixture.work
        app.watch_remote_fastq = Mock()  # no job, no SSH, even if a submit request is sent
        app.supercomputer_connection = lambda: {
            'connection': 'connected', 'login': {'phase': 'idle'}, 'config': '', 'account': '',
            'directories': ['synthetic'], 'directory_issue': '', 'team_login': False,
        }
        fixture.cfg['samples'] = [{'sample_id': 'test-target', 'batch': 'E100', 'control_id': 'test-igg'},
                                  {'sample_id': 'configured-no-control', 'batch': 'E105'}]
        (app.root / CONFIG).write_text(json.dumps(fixture.cfg))
        generated = os.environ.get('SYNTHETIC_SIGNALS')
        if generated:
            # Windows tests reuse only synthetic signal fixtures built by the Linux test job.
            shutil.copytree(Path(generated), app.root / 'data/result_packages', dirs_exist_ok=True)
        else:
            build_signals(app.root)
        with ThreadingHTTPServer(('127.0.0.1', 0), handler_for(app, BASE / 'web/dist')) as server:
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                env = dict(os.environ, FEEDBACK_PORT=str(server.server_port), FIXTURE_IGG=fixture.remote_igg)
                subprocess.run(['node', str(Path(__file__).with_suffix('.cjs'))], check=True, env=env, timeout=110)
            finally:
                server.shutdown()
                thread.join()
        app.watch_remote_fastq.assert_called_once()
        run, = app.runs.values()
        plan = run['remote_fastq']['plan']
        assert (plan['target'], plan['control'], plan['stage'], plan['peak_mode']) == (
            fixture.sample, fixture.control, 'paired_bam', 'broad')
        assert plan['normalization'] == 'Spike-in' and plan['duplicate_mode'] == 'remove'
        assert plan['spikein_fragments'] == {fixture.sample: 20000, fixture.control: 5000}
        print('Passed offline browser checks. The job watcher was stubbed.')
    finally:
        fixture.doCleanups()


if __name__ == '__main__':
    main()
