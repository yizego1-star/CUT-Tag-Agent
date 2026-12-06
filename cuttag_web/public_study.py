"""One curated real-data validation, with its design pinned to public source records."""

import json
from pathlib import Path

from tools.differential_design import digest

TOOLS = Path(__file__).resolve().parents[1] / 'tools'


def study():
    return json.loads((TOOLS / 'public_cuttag.json').read_text())


def input_id(dataset):
    return 'run-' + digest([s['files'] for s in dataset['samples']])[:12]


def prepare(job, dataset):
    source = (TOOLS / 'public_inputs.py').read_bytes() + b'\nstage(sys.argv[1],json.loads(sys.argv[2]))\n'
    location = job.plan['slurm']['directory'] + '/' + input_id(dataset)
    job.ssh(
        'exec ../software/envs/analysis/bin/python -IB - "$1" "$2"',
        [location, json.dumps(dataset)],
        data=source,
        timeout=3800,
    )


def design(dataset):
    # A shared missing-value label causes validate() to select the no-batch formula.
    return [
        dict(
            sample_id=row['sample_id'],
            side=row['side'],
            group=row['group'],
            biological_replicate=row['sample_id'],
            condition=row['group'],
            batch='not_reported',
            protocol=dataset['protocol'],
            antibody=dataset['antibody'],
            target=dataset['target'],
            confirmed='yes',
        )
        for row in dataset['samples']
    ]
