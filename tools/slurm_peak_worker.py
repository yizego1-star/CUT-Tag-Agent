"""Recompute one accepted peak call in its own Slurm job directory."""
import hashlib
import csv
import json
import os
import shlex
import shutil
import subprocess
import sys
from decimal import Decimal, InvalidOperation
from itertools import zip_longest
from pathlib import Path


DOWNSTREAM_VERSION = 'cuttag_rerun_downstream_v1'
# Same annotation and matched-background recipes as the verified first pass.
RECIPES = {
    'annotation.R': '8f4dd1107f44e12ce6006b144fb9cb8f65f851e4ceaaf74e7baf6f918c0f1cb6',
    'motif_input.py': '231ee8a0d1a65ae8aca0a904a57488e3ebd10c2a64a7a9b013d2ff2cf8fdda15',
}
ANNOTATION_COLUMNS = ('peak_set', 'peak_id', 'chrom', 'start', 'end', 'region',
                      'nearest_gene_id', 'nearest_gene', 'distance_to_tss')
MOTIF_COLUMNS = ('peak_set', 'motif', 'fdr', 'p_value', 'log_p_value', 'matched_target_windows')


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


def checked_recipe(project, name):
    data = source_file(project, 'workflow/r2/' + name).read_bytes()
    if hashlib.sha256(data).hexdigest() != RECIPES[name]:
        raise ValueError(f'首算配方版本不匹配 {name}')
    return data.decode('utf-8')


def write_header(path, columns):
    path.write_text('\t'.join(columns) + '\n', encoding='utf-8')


def annotate(project, work, job, source, sums, variables, log):
    shutil.copyfile(source_file(project, 'reference/gencode44.txdb.sqlite'),
                    work / 'reference/gencode44.txdb.sqlite')
    symbols = 'reference/gene_symbols.tsv'
    gene_names = source_file(source, symbols)
    if digest(gene_names) != sums.get(symbols):
        raise ValueError('首算基因名称表未通过校验')
    shutil.copyfile(gene_names, work / 'results' / symbols)
    script = checked_recipe(project, 'annotation.R').replace('c("with_IgG","without_IgG")', 'c("with_IgG")')
    (work / 'annotation.R').write_text(script, encoding='utf-8')
    subprocess.run([str(project / 'software/envs/annotation/bin/Rscript'), '--vanilla', 'annotation.R'],
                   env=variables, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
    table = work / 'results/peak_annotation.tsv'
    count = 0
    with table.open(encoding='utf-8', newline='') as text, (job / 'rerun.bed').open() as bed:
        rows = csv.DictReader(text, delimiter='\t')
        if tuple(rows.fieldnames or ()) != ANNOTATION_COLUMNS:
            raise ValueError('注释表列名与首算口径不一致')
        for row, peak in zip_longest(rows, bed):
            if (row is None or peak is None or row['peak_set'] != 'with_IgG' or not row['region']
                    or [row[k] for k in ('chrom', 'start', 'end', 'peak_id')] != peak.rstrip('\n').split('\t')):
                raise ValueError('注释行与本次重跑的峰不一致')
            count += 1
    table.replace(job / table.name)
    return {'status': 'ready', 'rows': count}


def enrich_motifs(project, work, job, env, variables, log):
    fasta = source_file(project, 'reference/hg38.fa')
    (work / 'reference/hg38.fa').symlink_to(fasta)
    shutil.copyfile(source_file(project, 'reference/hg38.fa.fai'), work / 'reference/hg38.fa.fai')
    (work / 'motif_input.py').write_text(checked_recipe(project, 'motif_input.py'), encoding='utf-8')
    subprocess.run([str(env / 'bin/python'), '-B', 'motif_input.py', 'with_IgG'],
                   env=variables, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
    tables = work / 'results/motif/with_IgG'
    with (tables / 'background_pairs.tsv').open(encoding='utf-8', newline='') as stream:
        windows = sum(row['status'] == 'matched' for row in csv.DictReader(stream, delimiter='\t'))
    table = work / 'motif_enrichment.tsv'
    if not windows:
        write_header(table, MOTIF_COLUMNS)
        table.replace(job / table.name)
        return {'status': 'empty', 'rows': 0, 'windows': 0}
    sequences = work / 'tmp/with_IgG'
    subprocess.run([str(env / 'bin/findMotifs.pl'), str(sequences / 'targets.fa'), 'fasta', str(tables / 'homer'),
                    '-fasta', str(sequences / 'background.fa'), '-nomotif', '-nogo', '-p', '6'],
                   env=variables, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
    raw = tables / 'homer/knownResults.txt'
    with raw.open(encoding='utf-8-sig', newline='') as stream, table.open('w', encoding='utf-8', newline='') as out:
        rows = csv.reader(stream, delimiter='\t', strict=True)
        if next(rows, [])[:5] != ['Motif Name', 'Consensus', 'P-value', 'Log P-value', 'q-value (Benjamini)']:
            raise ValueError('HOMER 原表格式与首算口径不一致')
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(MOTIF_COLUMNS)
        count = 0
        for row in rows:
            if len(row) != 9 or not row[0] or not all(0 <= Decimal(row[i]) <= 1 for i in (2, 4)):
                raise ValueError('HOMER 富集记录格式有误')
            writer.writerow(('with_IgG', row[0], row[4], row[2], row[3], windows))
            count += 1
        if not count:
            raise ValueError('有匹配窗口但 HOMER 没有返回检验结果')
    raw.replace(job / 'motif_knownResults.txt')
    table.replace(job / table.name)
    return {'status': 'ready', 'rows': count, 'windows': windows}


def downstream(job, env, source, sums, peaks):
    work = job / 'downstream'
    project = env.parents[2]
    for name in ('home', 'tmp', 'reference', 'results/reference', 'results/peaks', 'results/provenance',
                 'results/motif/with_IgG'):
        (work / name).mkdir(parents=True, exist_ok=True)
    for kind, target in [('bed', 'rerun.bed'), ('narrowPeak', 'with_IgG_peaks.narrowPeak')]:
        (work / f'results/peaks/with_IgG.{kind}').symlink_to(job / target)
    home, temp = work / 'home', work / 'tmp'
    variables = {**os.environ, 'ROOT': str(work), 'HOME': str(home), 'R_USER': str(home),
                 'PATH': os.pathsep.join((str(env / 'bin'), os.environ.get('PATH', os.defpath))),
                 'R_LIBS_USER': str(project / 'software/Rlibs'), 'R_ENVIRON_USER': '/dev/null',
                 'R_PROFILE_USER': '/dev/null', 'TMPDIR': str(temp), 'TMP': str(temp), 'TEMP': str(temp),
                 'XDG_CACHE_HOME': str(temp), 'XDG_CONFIG_HOME': str(temp), 'XDG_DATA_HOME': str(temp),
                 'MPLCONFIGDIR': str(temp), 'NUMBA_CACHE_DIR': str(temp), 'PYTHONNOUSERSITE': '1',
                 'PYTHONDONTWRITEBYTECODE': '1', 'LC_ALL': 'C', 'LANG': 'C'}
    status, artifacts = {}, []
    for kind, output, columns, compute in (
        ('annotation', 'peak_annotation.tsv', ANNOTATION_COLUMNS,
         lambda log: annotate(project, work, job, source, sums, variables, log)),
        ('motif', 'motif_enrichment.tsv', MOTIF_COLUMNS,
         lambda log: enrich_motifs(project, work, job, env, variables, log)),
    ):
        progress = job / 'downstream-stage'
        progress.write_text(kind + '\n')
        name = kind + '.log'
        artifacts.append(name)
        with (job / name).open('wb') as log:
            log.write(f'{kind}: 本次带 IgG 峰 {peaks}\n'.encode())
            log.flush()
            try:
                if peaks:
                    status[kind] = compute(log)
                else:
                    write_header(job / output, columns)
                    status[kind] = {'status': 'empty', 'rows': 0}
                    if kind == 'motif':
                        status[kind]['windows'] = 0
                artifacts.append(output)
                if kind == 'motif' and status[kind]['status'] == 'ready':
                    artifacts.append('motif_knownResults.txt')
            except (OSError, ValueError, KeyError, csv.Error, InvalidOperation, subprocess.SubprocessError) as exc:
                log.write((str(exc) + '\n').encode('utf-8', errors='replace'))
                status[kind] = {'status': 'failed'}
    return status, artifacts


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
    artifacts = ['rerun.bed', 'peak_qc.tsv', 'macs3.log']
    if plan.get('downstream_version') == DOWNSTREAM_VERSION:
        receipt['downstream_version'] = DOWNSTREAM_VERSION
        receipt['downstream'], extra = downstream(job, env, source, sums, peaks)
        artifacts.extend(extra)
    receipt.update(job_id=os.environ['SLURM_JOB_ID'], versions=versions, exit_code=0, commands=commands,
                   files={name: {'bytes': (job / name).stat().st_size, 'sha256': digest(job / name)}
                          for name in artifacts})
    staged = job / 'receipt.tmp'
    staged.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + '\n')
    staged.replace(job / 'receipt.json')


if __name__ == '__main__':
    main()
