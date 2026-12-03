"""Recompute one accepted peak call in its own Slurm job directory."""
import hashlib
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def source_file(folder, name):
    path = folder / name
    if path.resolve(strict=True) != path or not path.is_file():
        raise ValueError(f'输入文件路径不符合交付清单 {name}')
    return path


def check_original_call(line, project, source, files, old_q):
    args = shlex.split(line)
    opts = dict(zip(args[1::2], args[2::2]))
    expected = {'-t': files['target', 'bam'], '-c': files['igg', 'bam'], '--outdir': source / 'peaks'}
    flags = {'-f': 'BAMPE', '-g': 'hs', '--keep-dup': 'all', '-n': 'with_IgG'}
    if (args[:1] != ['callpeak'] or len(args) != 1 + 2 * len(opts) or set(opts) != {*expected, *flags, '-q'}
            or any(opts[k] != v for k, v in flags.items()) or float(opts['-q']) != old_q
            or any(not any((base / opts[k]).resolve() == path for base in (project, source, source.parent))
                   for k, path in expected.items())):
        raise ValueError('首包 MACS3 实际命令与已接入的找峰方式不一致')


def main():
    job = Path.cwd()
    source, env = map(Path, sys.argv[1:3])
    plan = json.loads((job / 'plan.json').read_text())
    if job.name != plan['run_id'] or job.resolve() != job or source.resolve() != source:
        raise ValueError('作业和输入目录与任务不匹配')
    os.umask(0o077)
    temp = job / 'tmp'
    temp.mkdir(exist_ok=True)
    os.environ.update(PATH=f"{env}/bin:{os.environ['PATH']}", TMPDIR=str(temp), TMP=str(temp), TEMP=str(temp),
                      XDG_CACHE_HOME=str(temp), XDG_CONFIG_HOME=str(temp), MPLCONFIGDIR=str(temp),
                      PYTHONDONTWRITEBYTECODE='1', PYTHONNOUSERSITE='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                      LC_ALL='C', LANG='C')
    metadata = ['samples.tsv', 'run_manifest.tsv', 'qc.tsv', 'peak_qc.tsv', 'SHA256SUMS']
    snapshot = hashlib.sha256(b'\0'.join(source_file(source, name).read_bytes() for name in metadata)).hexdigest()
    if snapshot != plan['source_digest']:
        raise ValueError('超算首包在确认后已有变化')
    sums = {}
    for line in (source / 'SHA256SUMS').read_text().splitlines():
        checksum, name = line.split(maxsplit=1)
        sums[name.lstrip('*').removeprefix('./')] = checksum
    target, control = plan['target'], plan['control']
    files, totals = {}, {}
    for role, sample in [('target', target), ('igg', control)]:
        base = f'samples/{sample}'
        for kind, suffix in [('bam', f'alignment/{sample}.bam'), ('fragments', f'fragments/{sample}.bed.gz'),
                             ('count', 'fragments/count.txt')]:
            name = f'{base}/{suffix}'
            path = source_file(source, name)
            if digest(path) != sums.get(name):
                raise ValueError(f'原始交付文件校验失败 {name}')
            files[role, kind] = path
        totals[role] = int(files[role, 'count'].read_text().strip())
        if totals[role] != plan['before'][role]['fragments']:
            raise ValueError('有效片段数与已确认首包不一致')

    tools = {name: str(env / 'bin' / name) for name in ('macs3', 'bedtools')}
    versions = {name: subprocess.check_output([path, '--version'], text=True).strip().split()[-1].lstrip('v')
                for name, path in tools.items()}
    if versions != plan['versions']:
        raise ValueError('计算环境版本与首包不一致')
    header = source_file(source, 'peaks/with_IgG_peaks.xls')
    with header.open() as stream:
        first_lines = stream.read(3500).splitlines()
    actual = next(line.split(': ', 1)[1] for line in first_lines if line.startswith('# Command line: '))
    check_original_call(actual, env.parents[2], source, files, plan['before']['qvalue'])
    args = [tools['macs3'], 'callpeak', '-t', str(files['target', 'bam']), '-c', str(files['igg', 'bam']),
            '-f', 'BAMPE', '-g', 'hs', '-q', str(plan['qvalue']), '--keep-dup', 'all', '-n', 'with_IgG',
            '--outdir', str(job)]
    commands = [args]
    with (job / 'macs3.log').open('wb') as log:
        subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, check=True)
    bed = job / 'rerun.bed'
    peaks = 0
    with (job / 'with_IgG_peaks.narrowPeak').open() as inp, bed.open('w') as out:
        for line in inp:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 4:
                raise ValueError('MACS3 返回的峰格式无效')
            out.write('\t'.join(fields[:4]) + '\n')
            peaks += 1
    with (job / 'peak_qc.tsv').open('w') as out:
        out.write('peak_set\tsample_id\tpeak_count\tfragments_in_peaks\teffective_fragments\tfrip\n')
        for role, sample in [('target', target), ('igg', control)]:
            hits = 0
            if peaks:
                intersect = [tools['bedtools'], 'intersect', '-u', '-a', str(files[role, 'fragments']), '-b', str(bed)]
                commands.append(intersect)
                with subprocess.Popen(intersect, stdout=subprocess.PIPE) as proc:
                    count = subprocess.run(['wc', '-l'], stdin=proc.stdout, capture_output=True, check=True)
                    hits = int(count.stdout)
                    if proc.wait():
                        raise ValueError('BEDTools 落峰统计失败')
            total = totals[role]
            if not 0 <= hits <= total or total <= 0:
                raise ValueError('片段统计无效')
            out.write(f'rerun\t{sample}\t{peaks}\t{hits}\t{total}\t{hits / total:.9f}\n')
    receipt = {key: plan[key] for key in ('run_id', 'package_id', 'target', 'control', 'reference', 'source_digest', 'qvalue', 'before')}
    receipt.update(job_id=os.environ['SLURM_JOB_ID'], versions=versions, exit_code=0, commands=commands,
                   files={name: {'bytes': (job / name).stat().st_size, 'sha256': digest(job / name)}
                          for name in ('rerun.bed', 'peak_qc.tsv', 'macs3.log')})
    staged = job / 'receipt.tmp'
    staged.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + '\n')
    staged.replace(job / 'receipt.json')


if __name__ == '__main__':
    main()
