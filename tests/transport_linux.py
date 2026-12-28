"""Exercise the Linux side of submission/collection under an isolated synthetic HOME.

Only the scheduler and SSH transport are substituted. No shell from a data file
is sourced, no network service is contacted, and no real job is submitted.
"""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

from cuttag_web import differential, matched
from cuttag_web.supercomputer_files import RemoteDirectory, RemoteFileUnavailable
from test_matched import RUN, fixture, plan_for, receipt_for
from tools.slurm_publish_delivery import publish


def exercise(root):
    client, home = root / 'client', root / 'home'
    project = home / 'test/project'
    source = project / 'results'
    task = home / 'test/project_agent_reruns' / RUN
    binaries = home / 'bin'
    for path in (client, source, project / 'delivery', binaries):
        path.mkdir(parents=True)

    scheduler = binaries / 'sbatch'
    scheduler.write_text(
        '#!/bin/bash\nset -eu\ntest -f worker.py && test -f publish.py\n'
        'printf "%s\\n" "$@" >> fake-scheduler.log\necho 1234\n'
    )
    scheduler.chmod(0o700)
    env = dict(HOME=str(home), LC_ALL='C', PATH=f'{binaries}:/usr/bin:/bin', TMPDIR=str(root))
    assert shutil.which('sbatch', path=env['PATH']) == str(scheduler)
    app = fixture(client)
    plan = dict(plan_for(app), publish_delivery=True)
    job = differential.Job(client, plan)
    remote_commands = []

    def run_here(remote, script, *, timeout, data=None, stream=None):
        command = remote.command(script)[-1]
        remote_commands.append(command)
        return subprocess.run(
            ['/bin/bash', '-c', command],
            cwd=home,
            env=env,
            input=data,
            stdout=stream or subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout,
        )

    with patch.object(RemoteDirectory, 'execute', run_here):
        assert job.submit() == job.submit() == '1234'
        assert (task / 'worker.py').read_bytes() == matched.bundle()
        assert json.loads((task / 'plan.json').read_bytes()) == plan
        calls = (task / 'fake-scheduler.log').read_text()
        assert calls.count('--parsable') == 1
        assert '--job-name=' + RUN in calls and '--wrap=' in calls and 'publish.py' in calls
        (task / 'worker.job').write_text('1234\n')
        (task / 'progress.json').write_text(json.dumps(dict(message='testProgress')))
        assert job.progress_message('1234') == 'testProgress'
        # Use correctly sized synthetic records to exercise the real checksum, row,
        # POSIX path and archive checks. Native tool output is tested separately.
        receipt = receipt_for(plan)
        rows = matched.checked_tables(plan, receipt, '1234')
        out = task / 'results'
        out.mkdir()
        for name, meta in receipt['files'].items():
            data = (name + '\n').encode() * rows.get(name, 1)
            (out / name).write_bytes(data)
            meta.update(bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
        for mode, details in receipt['summary']['modes'].items():
            details['replicate_qc']['counts_sha256'] = receipt['files'][mode + '.counts.tsv']['sha256']
        (task / 'receipt.json').write_text(json.dumps(receipt))
        publication = publish(task)
        (task / 'publication.json').write_text(json.dumps(publication))
        record = job.collect('1234', [])
        assert record['summary']['publication'] == publication
        local = differential.index_path(client, RUN)
        assert local.is_file()
        local.unlink()
        response = {'errors': []}
        differential.sync(client, response)
        assert response == {'errors': [], 'differential': [RUN]}, response
        name = 'narrow.normalized_counts.tsv'
        data = (out / name).read_bytes()
        remote = differential.file(client, RUN, name)
        assert remote.read_range(3, 17) == data[3:20]
        with remote.open('rb', block_size=8) as raw:
            assert raw.read() == data
        assert not list(client.rglob('*.bam')) and not list(client.rglob('*.bw'))
        (out / name).write_bytes(b'corrupt')
        for check in (lambda: remote.read_range(0, 3), lambda: job.collect('1234', [])):
            try:
                check()
            except RemoteFileUnavailable:
                pass
            else:
                raise AssertionError('The modified table was accepted.')
        assert (project / 'results').is_dir() and not list(source.iterdir())
    print(
        'Verified isolated Linux submission, deduplication, publication, sync, byte ranges and changed-file rejection.'
    )
    print(len(remote_commands), 'local shell checks with a simulated scheduler and no remote connections.')


if __name__ == '__main__':
    if not sys.platform.startswith('linux'):
        raise SystemExit('Requires a Linux test machine with GNU utilities.')
    with tempfile.TemporaryDirectory() as d:
        exercise(Path(d).resolve())
