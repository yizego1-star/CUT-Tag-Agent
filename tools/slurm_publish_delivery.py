"""Publish a completed Slurm task next to the team's original archive."""

import hashlib
import json
import os
import re
import tarfile
import tempfile
from pathlib import Path


def checksum(stream):
    sha = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b''):
        sha.update(chunk)
    return sha.hexdigest()


def digest(path):
    with path.open('rb') as stream:
        return checksum(stream)


def member_path(source, key):
    path = source / key
    if (
        Path(key).is_absolute()
        or path.resolve(strict=True) != path
        or source not in path.parents
        or not path.is_file()
    ):
        raise ValueError(f'交付文件路径无效 {key}')
    return path


def inventory(job, receipt):
    source = job / 'results'
    if 'summary' in receipt:
        name = 'comparison_' + '_'.join(receipt['summary']['sample_ids'])
        if receipt['summary'].get('analysis') == 'differential':
            mode = 'synthetic' if receipt['summary']['synthetic'] else 'confirmed'
            if receipt['summary'].get('public_study'):
                mode = 'public'
            name = f'differential_{mode}'
        expected = {key: info['sha256'] for key, info in receipt['files'].items()}
    elif 'metadata_sha256' in receipt:
        name = receipt['target'] + ('_IgG' if receipt['control'] else '_target-only') + '_hg38_cuttag'
        manifest = member_path(source, 'SHA256SUMS')
        expected = {'SHA256SUMS': digest(manifest)}
        for line in manifest.read_text().splitlines():
            value, key = line.split('  ./', 1)
            if key in expected:
                raise ValueError('交付清单有重复文件')
            expected[key] = value
        if any(expected.get(key) != value for key, value in receipt['metadata_sha256'].items()):
            raise ValueError('交付清单与作业回执不一致')
    else:
        name = f'rerun_{receipt["target"]}_q{receipt["qvalue"]}'
        expected = {key: info['sha256'] for key, info in receipt['files'].items()}
        for path in sorted(job.glob('with_IgG_*')):
            expected[path.name] = digest(member_path(job, path.name))
        expected['receipt.json'] = digest(job / 'receipt.json')
        return job, name, expected
    actual = {p.relative_to(source).as_posix() for p in source.rglob('*') if p.is_file() or p.is_symlink()}
    if not expected or actual != expected.keys():
        raise ValueError('交接目录内容与回执不一致')
    return source, name, expected


def verify_tar(archive, expected):
    remaining = expected.copy()
    with tarfile.open(archive, 'r|', bufsize=1024 * 1024) as tar:
        for member in tar:
            key = member.name.removeprefix('./')
            if not member.isfile() or key not in remaining:
                raise ValueError(f'归档条目与回执不符 {key}')
            with tar.extractfile(member) as stream:
                if checksum(stream) != remaining.pop(key):
                    raise ValueError(f'归档文件校验失败 {key}')
    if remaining:
        raise ValueError('归档缺少回执所列文件')


def install(source, destination):
    try:
        os.link(source, destination)
    except FileExistsError:
        if destination.is_symlink() or digest(destination) != digest(source):
            raise ValueError(f'已有同名交付且版本不同 {destination.name}') from None


def publish(job):
    if (
        not job.parent.name.endswith('_agent_reruns')
        or job.resolve(strict=True) != job
        or not re.fullmatch(r'run-[0-9a-f]{12}', job.name)
    ):
        raise ValueError('归档作业目录无效')
    project = job.parent.with_name(job.parent.name.removesuffix('_agent_reruns'))
    destination = project / 'delivery'
    if not destination.is_dir() or destination.resolve(strict=True) != destination:
        raise ValueError('团队交接目录无效')
    receipt = json.loads(member_path(job, 'receipt.json').read_text())
    job_id = member_path(job, 'worker.job').read_text().strip()
    if (
        job_id != receipt.get('summary', receipt)['job_id']
        or receipt.get('exit_code', 0) != 0
        or receipt.get('run_id', job.name) != job.name
    ):
        raise ValueError('归档作业与回执不一致')
    source, label, expected = inventory(job, receipt)
    name = f'{label}_{job.name}'
    if not re.fullmatch(r'[A-Za-z0-9._-]{1,240}', name):
        raise ValueError('归档名称无效')
    final = destination / (name + '.tar')
    with tempfile.TemporaryDirectory(prefix='.packing-', dir=job) as tmp:
        archive = Path(tmp) / final.name
        with tarfile.open(archive, 'w', dereference=True) as tar:
            for key in sorted(expected):
                tar.add(member_path(source, key), arcname='./' + key, recursive=False)
        verify_tar(archive, expected)
        value = digest(archive)
        sidecar = Path(tmp) / (final.name + '.sha256')
        sidecar.write_text(f'{value}  {final.name}\n')
        install(archive, final)
        if source != job:
            link = project / ('results_' + name)
            try:
                link.symlink_to(os.path.relpath(source, project), target_is_directory=True)
            except FileExistsError:
                if not link.is_symlink() or link.resolve(strict=True) != source:
                    raise ValueError('展开包已有其他同名入口') from None
        install(sidecar, destination / sidecar.name)
    return {'archive': final.name, 'files': len(expected), 'bytes': final.stat().st_size, 'sha256': value}


if __name__ == '__main__':
    print(json.dumps(publish(Path.cwd())), flush=True)
