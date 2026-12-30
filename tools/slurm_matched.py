"""Zipapp entry point. Only a user-confirmed matched study can run this workflow."""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

from matched_design import REFERENCES, ROLES, check_plan, expected_files
from matched_downstream import annotate, differential_table, reciprocal, statistics, write
from matched_processing import prepare, validate_sizes
from slurm_peak_comparison_worker import sha256, source_file


def atomic(path, data):
    stage = path.with_suffix('.incoming')
    stage.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False), encoding='utf-8')
    stage.replace(path)


def main(source, environment):
    os.umask(0o077)
    job = Path.cwd()
    plan = json.loads(source_file(job, 'plan.json').read_bytes())
    check_plan(plan)
    project = environment.parents[2]
    if (
        not re.fullmatch(r'run-[0-9a-f]{12}', job.name)
        or job.name != plan['run_id']
        or job.parent != project.with_name(project.name + '_agent_reruns')
        or source != project / 'results'
        or environment != project / 'software/envs/analysis'
        or sha256(Path(sys.argv[0])) != plan['worker_sha256']
    ):
        raise ValueError('配对任务路径或程序版本与提交不一致。')
    out, tmp = job / 'results', job / 'tmp'
    out.mkdir()
    tmp.mkdir()
    os.environ.update(
        {
            k: str(tmp)
            for k in (
                'HOME',
                'TMPDIR',
                'TMP',
                'TEMP',
                'XDG_CACHE_HOME',
                'XDG_CONFIG_HOME',
                'XDG_DATA_HOME',
                'MPLCONFIGDIR',
                'R_USER',
                'R_LIBS_USER',
                'NUMBA_CACHE_DIR',
            )
        }
    )
    os.environ.update(
        PATH=f'{environment}/bin:{os.environ["PATH"]}',
        R_ENVIRON_USER='/dev/null',
        R_PROFILE_USER='/dev/null',
        TZ='UTC',
        PYTHONNOUSERSITE='1',
        PYTHONDONTWRITEBYTECODE='1',
        OPENBLAS_NUM_THREADS='1',
        OMP_NUM_THREADS='1',
        LC_ALL='C',
        LANG='C',
    )
    import pysam
    import pyBigWig

    def step(label):
        atomic(job / 'progress.json', dict(message=label))

    step('核对配对设计、两份 hg38 参考及工具')
    with zipfile.ZipFile(sys.argv[0]) as archive:
        for name in ('differential.R', 'matched_annotation.R'):
            (tmp / name).write_bytes(archive.read(name))
        for name, checksum in REFERENCES.items():
            with (
                archive.open(name + '.gz') as raw,
                gzip.GzipFile(fileobj=raw) as src,
                (tmp / name).open('wb') as dst,
            ):
                shutil.copyfileobj(src, dst)
            if sha256(tmp / name) != checksum:
                raise ValueError(f'参考版本不匹配 {name}')
    reference = source_file(source, 'reference/chrom.sizes')
    sizes = validate_sizes(reference)
    shutil.copyfile(reference, out / 'reference.chrom.sizes')
    genome = source_file(project, 'reference/hg38.fa')
    ref_hashes = {
        name: sha256(source_file(root, 'reference/' + name))
        for root, name in (
            (project, 'hg38.fa.fai'),
            (project, 'gencode44.txdb.sqlite'),
            (source, 'gene_symbols.tsv'),
            (source, 'chrom.sizes'),
        )
    }
    threads = int(os.environ['SLURM_CPUS_PER_TASK'])
    samples, modes = plan['samples'], plan['matched']['peak_modes']
    summary = dict(
        schema=4,
        analysis='differential',
        synthetic=False,
        groups=plan['groups'],
        job_id=os.environ['SLURM_JOB_ID'],
        design=plan['design_digest'],
        target=plan['target'],
        sample_ids=[s['sample_id'] for s in samples],
        matched=plan['matched'],
        formula=plan['formula'],
        worker_sha256=plan['worker_sha256'],
        threads=threads,
        modes={},
        sizes=sizes,
    )
    commands = []

    def run(args, output=None, *, cwd=job, env=None):
        cmd = list(map(str, args))
        commands.append(dict(command=cmd, cwd=str(cwd.relative_to(job))))
        print(cmd[0], flush=True)
        if output:
            with output.open('wb') as f:
                subprocess.run(cmd, check=True, stdout=f, env=env, cwd=cwd)
        else:
            subprocess.run(cmd, check=True, env=env, cwd=cwd)

    versions = {'pysam': pysam.__version__, 'pyBigWig': pyBigWig.__version__}
    for program in ('bamCoverage', 'bedtools', 'macs3'):
        versions[program] = subprocess.check_output(
            [program, '--version'], text=True, stderr=subprocess.STDOUT
        ).strip()
    for program in ('featureCounts', 'findMotifs.pl'):
        if not shutil.which(program):
            raise ValueError(f'分析环境缺少 {program}')
    rscript = Path(plan['rscript'])
    env = dict(
        os.environ,
        PATH=f'{rscript.parent}:{os.environ["PATH"]}',
        LD_LIBRARY_PATH=str(rscript.parent.parent / 'lib'),
    )
    env.pop('R_HOME', None)
    env.pop('R_BIOC_VERSION', None)
    run([rscript, '--vanilla', tmp / 'differential.R', 'check-paired'], env=env)
    fields = (
        'sample_id side group biological_replicate batch condition antibody protocol target confirmed '
        'control control_batch package_id duplicate_mode target_spike igg_spike'
    )
    write(out / 'design.tsv', fields, ([s[k] for k in fields.split()] for s in samples))
    with pysam.FastaFile(str(genome)) as fasta:
        if any(fasta.get_reference_length(k) != v for k, v in sizes.items()):
            raise ValueError('FASTA 与分析参考长度不匹配。')
        bams = prepare(run, job, source, out, tmp, sizes, samples, summary, step)
        write(
            out / 'libraries.tsv',
            'library role sample_id input retained excluded spikein_fragments scale',
            (
                [
                    row['library'],
                    role,
                    row['sample_id' if role == 'target' else 'control'],
                    *[row[role][k] for k in ('input', 'retained', 'excluded', 'spike', 'scale')],
                ]
                for row in summary['libraries']
                for role in ROLES
            ),
        )
        fields = 'library sample_id control branch mode macs3 qvalue broad_cutoff peaks bed'
        write(out / 'peak_calls.tsv', fields, ([row[k] for k in fields.split()] for row in summary['calls']))
        for mode in modes:
            step(f'{mode} · 过滤后配对峰的统一峰集、双端片段计数和 DESeq2')
            result = statistics(run, out, tmp, mode, samples, bams, summary['libraries'], rscript, env)
            step(f'{mode} · 两组互作背景，HOMER 检验组和单样本')
            result['motifs'] = reciprocal(run, out, tmp, mode, samples, fasta)
            summary['modes'][mode] = result
    step('ChIPseeker 注释和 ENCODE 候选增强子交集')
    summary['annotations'] = annotate(run, project, source, out, tmp, modes, summary['calls'])
    for mode, result in summary['modes'].items():
        result.update(differential_table(out, tmp, mode, result['consensus_peaks']))
    step('核对结果文件并生成校验清单')
    atomic(
        out / 'provenance.json',
        dict(samples=samples, summary=summary, references=ref_hashes, versions=versions, commands=commands),
    )
    a, b = plan['groups']
    (out / 'README.md').write_text(
        f'# {plan["target"]} · {b} 相对 {a}\n\n'
        f'组 A 为 {a}，组 B 为 {b}。正 log2FC 表示 B 较高。模型 {plan["formula"]}。\n'
        '主分析在 hg38 上按整个双端片段与 hg38-blacklist.v2.bed 是否重叠过滤，两端共同保留或移除。'
        '未过滤分支仅指未应用本次黑名单。上游配对、重复策略和来源见 design.tsv。原始 BAM 保留在原交付。\n'
        'libraries.tsv 关联文库编号，CPM 与 10000 / 文库外标有效片段数的轨道均为 25 bp。'
        'peak_calls.tsv 对应 MACS3 BAMPE 的配对 IgG 调用，强区域 q≤0.05，宽峰扩展 q≤0.10。\n'
        '每种峰型仅合并过滤后的配对目标峰。featureCounts 按双端片段计数，DESeq2 使用原始计数。'
        '归一化矩阵来自 DESeq2 size factors，和外标轨道相互独立。显著条件为 BH FDR < 0.05，NA 单列。\n'
        'ChIPseeker 使用 GENCODE v44，TSS 上下游各 3 kb。独立 enhancer 列表示与 ENCODE3 pELS/dELS '
        '至少重叠 1 bp，仅为候选，不代表该样本功能验证。坐标为 BED 的零起点、右端不含。\n'
        'HOMER 对每份目标和每组峰并集做已知 Motif 富集。A 以 B 的组内峰并集作背景，B 以 A 为背景。'
        '使用中心 200 bp，跳过越界和含模糊碱基的窗口。互为背景允许有共享峰。\n',
        encoding='utf-8',
    )
    inventory = {p.name: dict(bytes=p.stat().st_size, sha256=sha256(p)) for p in out.iterdir()}
    if set(inventory) != expected_files(samples):
        raise ValueError('配对交付文件不完整。')
    atomic(job / 'receipt.json', dict(summary=summary, files=inventory))


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
