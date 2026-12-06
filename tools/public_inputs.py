"""Stage the pinned paired FASTQs in the isolated public input directory on the cluster."""

import fcntl
import hashlib
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def verify(path, record):
    if path.is_symlink() or not path.is_file() or path.stat().st_size != record['bytes']:
        return False
    checksum = hashlib.md5()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest() == record['md5']


def download(record):
    url = record['url']
    if not re.fullmatch(
        r'https://ftp\.sra\.ebi\.ac\.uk/vol1/fastq/SRR\d+/\d+/SRR\d+/SRR\d+_[12]\.fastq\.gz', url
    ):
        raise ValueError('来源必须是已登记的 ENA 双端测序文件')
    dest = Path(url.rsplit('/', 1)[1])
    if verify(dest, record):
        return
    part = dest.with_suffix('.partial')
    if dest.exists() or dest.is_symlink() or part.is_symlink():
        raise ValueError('输入目录有冲突文件')
    for _ in range(8):
        if verify(part, record):
            break
        if part.exists() and part.stat().st_size >= record['bytes']:
            part.unlink()
        subprocess.run(
            [
                'curl',
                '-q',
                '-fsS',
                '--connect-timeout',
                '15',
                '--max-time',
                '900',
                '--speed-time',
                '35',
                '--speed-limit',
                '120000',
                '-C',
                '-',
                '-o',
                str(part),
                url,
            ],
            check=False,
        )
    if not verify(part, record):
        raise ValueError(f'公开文件未通过 ENA 大小和 MD5 核对 {dest}')
    part.replace(dest)


def stage(directory, dataset):
    os.umask(0o077)
    directory = Path(directory)
    if not directory.is_absolute():
        directory = Path.home() / directory
    if (
        directory.resolve() != directory
        or not directory.parent.name.endswith('_agent_reruns')
        or not re.fullmatch(r'run-[0-9a-f]{12}', directory.name)
    ):
        raise ValueError('公开输入目录越界')
    directory.mkdir(parents=True, exist_ok=True)
    os.chdir(directory)
    with open(os.open('download.lock', os.O_RDONLY | os.O_CREAT | os.O_NOFOLLOW, 0o600), 'rb') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        files = [f for s in dataset['samples'] for f in s['files']]
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(download, files))


def align_public(plan, samples, tmp):
    import shlex

    inputs = tmp.parent.parent / plan['public_input_id']
    if inputs.resolve() != inputs or not re.fullmatch(r'run-[0-9a-f]{12}', inputs.name):
        raise ValueError('公开输入位置无效')
    index = Path(plan['bowtie_index'])
    if not index.is_absolute():
        index = Path.home() / index
    if not Path(f'{index}.1.bt2').is_file():
        raise ValueError('请配置 hg38_noalt Bowtie2 索引')
    raw = {s['sample_id']: s for s in plan['public_study']['samples']}
    cpus = int(os.environ['SLURM_CPUS_PER_TASK'])
    workers = min(len(samples), max(1, cpus // 6))
    threads = max(1, cpus // workers - 2)

    def align(sample):
        sid = sample['sample_id']
        record = raw[sid]
        fastq = []
        for file in record['files']:
            path = inputs / file['url'].split('/')[-1]
            if not verify(path, file):
                raise ValueError(f'{sid} 输入与 ENA 校验不一致')
            fastq.append(path)
        history = tmp / 'public' / sid
        (history / 'bam').mkdir(parents=True)
        bam = history / 'bam' / f'{sid}.hg38.filtered.bam'
        commands = []

        def cmd(*args):
            return shlex.join(str(x) for x in args)

        with (history / 'alignment.log').open('wb') as log:

            def run(line):
                commands.append(line)
                subprocess.run(
                    ['bash', '-o', 'pipefail', '-c', line], stdout=log, stderr=log, check=True, cwd=history
                )

            run(
                cmd(
                    'fastp',
                    '-i',
                    fastq[0],
                    '-I',
                    fastq[1],
                    '-o',
                    'clean1.fq.gz',
                    '-O',
                    'clean2.fq.gz',
                    '--detect_adapter_for_pe',
                    '--length_required',
                    20,
                    '--thread',
                    min(4, threads),
                )
            )
            qc = json.loads((history / 'fastp.json').read_text())['summary']
            if qc['before_filtering']['total_reads'] != 2 * record['pairs']:
                raise ValueError(f'{sid} 读对数量与 ENA 记录不一致')
            select = 'mapq >= 30 && [MQ] >= 30 && tlen != 0 && tlen >= -1000 && tlen <= 1000 && rname =~ "^chr([1-9]|1[0-9]|2[0-2]|X|Y)$"'
            run(
                ' | '.join(
                    [
                        cmd(
                            'bowtie2',
                            '--very-sensitive-local',
                            '--no-mixed',
                            '--no-discordant',
                            '--dovetail',
                            '--reorder',
                            '-I',
                            10,
                            '-X',
                            1000,
                            '-p',
                            threads,
                            '-x',
                            index,
                            '-1',
                            'clean1.fq.gz',
                            '-2',
                            'clean2.fq.gz',
                        ),
                        'samtools fixmate -u - -',
                        cmd(
                            'samtools', 'view', '-b', '-f', 2, '-F', 2828, '-e', select, '-o', 'name.bam', '-'
                        ),
                    ]
                )
            )
            run(
                cmd(
                    'samtools',
                    'sort',
                    '-@',
                    min(3, threads),
                    '-m',
                    '800M',
                    '-T',
                    'sort',
                    '-o',
                    bam,
                    'name.bam',
                )
            )
            run(cmd('samtools', 'quickcheck', '-v', bam))
            run(cmd('samtools', 'index', bam))
        sample.update(
            history=str(history), bam_bytes=bam.stat().st_size, alignment_commands=commands, fastp=qc
        )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(align, samples))
