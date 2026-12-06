"""Read-only QC of a completed multi-sample job at result collection."""

import csv
import hashlib
import itertools
import json
import math
import re
import subprocess
import sys
from pathlib import Path

from scipy.stats import spearmanr


def sample_peaks(job, sample):
    identifier = r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}'
    sid = sample['sample_id']
    if not re.fullmatch(identifier, sid):
        raise ValueError('样本名无效')
    if 'history' in sample:
        return job / 'tmp' / sid / 'peaks.bed'
    run = sample['first_pass_run']
    if run:
        if not re.fullmatch(r'run-[0-9a-f]{12}', run):
            raise ValueError('首算编号无效')
        source = job.parent / run / 'results'
    else:
        folder = sample['folder']
        if folder and not re.fullmatch(identifier, folder):
            raise ValueError('交付包名无效')
        source = Path.home() / sys.argv[1] / folder
    return source / 'peaks' / 'without_IgG.bed'


def assess():
    job = Path.cwd()
    folder = job / 'results'
    receipt = json.loads((job / 'receipt.json').read_text())
    summary = receipt['summary']

    def artifact(name):
        path = folder / name
        if (
            path.resolve() != path
            or hashlib.sha256(path.read_bytes()).hexdigest() != receipt['files'][name]['sha256']
        ):
            raise ValueError(f'重复核验时结果已变动 {name}')
        return path

    source = json.loads(artifact('provenance.json').read_text())['samples']
    ids = [s['sample_id'] for s in source]
    n = summary['consensus_peaks']
    if ids != summary['sample_ids'] or len(set(ids)) != len(ids):
        raise ValueError('样本与计数矩阵不匹配')
    columns = {i: [] for i in ids}
    peak_ids = set()
    with artifact('counts.tsv').open() as f:
        reader = csv.DictReader(f, delimiter='\t')
        if reader.fieldnames != ['peak_id', *ids]:
            raise ValueError('统一峰矩阵缺少样本')
        for row in reader:
            peak_ids.add(row['peak_id'])
            for i in ids:
                columns[i].append(int(row[i]))
    if len(peak_ids) != n or any(len(c) != n for c in columns.values()):
        raise ValueError('统一峰数量不匹配')
    union = artifact('consensus_peaks.bed')
    supports = {}
    for sample in source:
        sid = sample['sample_id']
        path = sample_peaks(job, sample)
        if not path.exists():
            continue
        if path.resolve() != path or len(path.read_bytes().splitlines()) != sample['peak_count']:
            raise ValueError('样本峰集与原始记录不匹配')
        tool = Path(sys.executable).parent / 'bedtools'
        hits = subprocess.check_output([tool, 'intersect', '-a', union, '-b', path, '-u'], text=True)
        supports[sid] = {r.split('\t')[3] for r in hits.splitlines()}
    if len(supports) == len(ids) and set.union(*supports.values()) != peak_ids:
        raise ValueError('逐样本峰未覆盖统一峰集')
    pairs = []
    for a, b in itertools.combinations(source, 2):
        i, j = a['sample_id'], b['sample_id']
        rho = float(spearmanr(columns[i], columns[j])[0])
        pair = dict(
            samples=[i, j], groups=[a['group'], b['group']], spearman=rho if math.isfinite(rho) else None
        )
        if i in supports and j in supports:
            pair.update(both=len(supports[i] & supports[j]), either=len(supports[i] | supports[j]))
        pairs.append(pair)
    return dict(regions=n, pairs=pairs, counts_sha256=receipt['files']['counts.tsv']['sha256'])


if __name__ == '__main__':
    print(json.dumps(assess(), allow_nan=False))
