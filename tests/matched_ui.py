"""Run the paired web UI on isolated synthetic records. Does not submit any job."""

import json
import hashlib
import os
import subprocess
import sys
import tempfile
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cuttag_web import differential
from cuttag_web.server import handler_for
from cuttag_web.supercomputer_files import RemoteDirectory
from cuttag_web.supercomputer_ssh import SupercomputerSSH
from test_matched import RUN, fixture, mock_collect, plan_for, receipt_for
from tools.matched_design import HG38

ROOT = Path(differential.__file__).resolve().parents[1]


def synthetic_files(directory):
    """Minimal standalone UI fixture for packaged Python without a native pyBigWig."""
    import pyBigWig

    directory.mkdir(parents=True, exist_ok=False)
    (directory / 'reference.chrom.sizes').write_text(''.join(f'{c}\t{n}\n' for c, n in HG38.items()))
    (directory / 'broad.normalized_counts.tsv').write_text(
        'peak_id\tlib0\tlib1\tlib2\tlib3\npeak_1\t2.2\t8.1\t3.1\t1.7\n'
        'peak_2\t5.6\t4.0\t1.7\t1.1\npeak_3\t0.1\t0.2\t0.3\t0.1\n'
    )
    for branch, height in [('filtered', 2.0), ('unfiltered', 3.0)]:
        for scale in ('CPM', 'Spike-in'):
            for role in ('target', 'igg'):
                with pyBigWig.open(str(directory / f'{branch}.L01.{role}.{scale}.bw'), 'w') as bw:
                    bw.addHeader(list(HG38.items()))
                    values = [0.0, height, 0.0, 1.3, 0.0]
                    bw.addEntries('chr1', 915000, values=values, span=3000, step=18000)
        for mode in ('broad', 'narrow'):
            (directory / f'{branch}.L01.{mode}.bed').write_text(
                'chr1\t932000\t937000\tpeak1\nchr1\t968000\t973000\tpeak2\n'
            )


def main(root):
    native = os.environ.get('PAIRED_FIXTURE_JOB')
    if native:
        job = Path(native).resolve()
        assert job.name == RUN and (job.parent.parent / 'project/synthetic.json').is_file()
        plan = json.loads((job / 'plan.json').read_bytes())
        receipt = json.loads((job / 'receipt.json').read_bytes())
        assert plan['groups'] == ['groupA', 'groupB'] and plan['target'] == 'H3K27ac'
        app = fixture(root, source_samples=plan['samples'])
        plan.update(slurm=differential.profile(root), folder='')
        displayed = job / 'results'
    else:
        app = fixture(root)
        plan = plan_for(app)
        receipt = receipt_for(plan)
        source = os.environ.get('PAIRED_UI_FILES')
        displayed = Path(source).resolve() if source else root / 'generated'
        if not source:
            synthetic_files(displayed)
        for p in displayed.iterdir():
            receipt['files'][p.name].update(
                bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()
            )
    mock_collect(root, plan, receipt)
    app.watch_remote_comparison = Mock()
    app.supercomputer_connection = lambda: {
        'connection': 'connected',
        'login': {'phase': 'idle'},
        'config': '',
        'account': '',
        'directories': ['synthetic'],
        'directory_issue': '',
        'team_login': False,
    }

    def read(self, name, stamp, offset, length):
        assert name in receipt['files'] and self.directory.endswith('/' + RUN + '/results')
        with (displayed / name).open('rb') as raw:
            raw.seek(offset)
            return raw.read(length)

    with (
        patch.object(RemoteDirectory, 'read_range', read),
        patch.object(SupercomputerSSH, 'control', return_value=True),
        patch.object(RemoteDirectory, 'execute', side_effect=AssertionError('No real SSH allowed')),
        ThreadingHTTPServer(('127.0.0.1', 0), handler_for(app, ROOT / 'web/dist')) as server,
    ):
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            subprocess.run(
                ['node', str(Path(__file__).with_suffix('.cjs'))],
                env=dict(os.environ, MATCHED_PORT=str(server.server_port)),
                check=True,
                timeout=120,
            )
        finally:
            server.shutdown()
            thread.join()
    app.watch_remote_comparison.assert_called_once()
    (run,) = app.runs.values()
    submitted = run['remote_comparison']['plan']
    assert submitted['groups'] == ['groupA', 'groupB'] and submitted['target'] == 'H3K27ac'
    assert (
        submitted['matched']['peak_modes'] == ['broad', 'narrow']
        and submitted['samples'][1]['igg_spike'] == 10120
    )
    print('Browser confirmed the plan and displayed the paired result. Submission was intercepted.')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as temp:
        main(Path(temp).resolve())
