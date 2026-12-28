"""Run the paired web UI on isolated synthetic records. Does not submit any job."""

import json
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

ROOT = Path(differential.__file__).resolve().parents[1]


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
    else:
        app = fixture(root)
        plan = plan_for(app)
        receipt = receipt_for(plan)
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
        assert native and name in receipt['files'] and self.directory.endswith('/' + RUN + '/results')
        with (job / 'results' / name).open('rb') as raw:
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
