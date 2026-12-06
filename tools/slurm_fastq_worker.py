"""Use the verified CUT&Tag recipe in an independent Slurm directory."""
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


# Use the initial sample recipe, which runs fastp before validating FastQC counts.
# The subsequent steps use the collaborator's checked r2 recipes.
RECIPES = {
    'scripts/sample.sh': '87d76ab1dc4a80e0ee7d04292de945f08726cc2475a35fc2b3aa22be9821a6a7',
    'workflow/r2/check_qc.py': '3597173d5f9b8fb1a0f81a8e35ad4d912812c855dccaf394886b92243687e3be',
    'workflow/r2/downstream.sh': 'ac9f97b51133d7383bf46fe79c32f348fbd03ac3fbffbc53b48c7f0a7d80dea6',
    'workflow/r2/reference.py': 'fbe315a126774ca460a95929e6c13694877b5c22a8df171ae493f4e19238ec36',
    'workflow/r2/motif_input.py': '231ee8a0d1a65ae8aca0a904a57488e3ebd10c2a64a7a9b013d2ff2cf8fdda15',
    'workflow/r2/annotation.R': '8f4dd1107f44e12ce6006b144fb9cb8f65f851e4ceaaf74e7baf6f918c0f1cb6',
    'workflow/r2/package.py': 'ac99c930efab261c3f0709c0b7c6f9164edd377b560d8731f5bdbb1916c8a832',
}
EXPLICIT = ('analysis.explicit.txt', 'annotation.explicit.txt', 'sources/sources.tsv')
TABLES = ('samples.tsv', 'run_manifest.tsv', 'qc.tsv', 'peak_qc.tsv', 'SHA256SUMS')

BAM_SAMPLE_RECIPE = r'''#!/bin/bash
set -euo pipefail
s=$1
[[ $s == "$T" ]]
d=results/samples/$s
w=tmp/$s
mkdir -p "$d"/{qc/raw,qc/clean,alignment,signal,fragments} "$w"
(cd "$DATA" && md5sum -c -- "${s}_1.fq.gz.md5" "${s}_2.fq.gz.md5") > "$d/qc/input_md5.txt"
for report in fastp.json fastp.html fastp.log; do
  cp -- "$BAM_HISTORY_SOURCE/qc/$report" "$d/qc/$report"
done
fastqc -t 2 --noextract --outdir "$d/qc/raw" "$DATA/${s}_1.fq.gz" "$DATA/${s}_2.fq.gz" > "$d/qc/raw.fastqc.log" 2>&1
python workflow/r2/check_qc.py "$s" raw
fastqc -t 2 --noextract --outdir "$d/qc/clean" "$w/${s}.R1.clean.fq.gz" "$w/${s}.R2.clean.fq.gz" > "$d/qc/clean.fastqc.log" 2>&1
python workflow/r2/check_qc.py "$s" clean
input="$BAM_HISTORY_SOURCE/bam/$s.hg38.sorted.bam"
samtools quickcheck -v "$input"
samtools view -H "$input" > results/provenance/source-alignment.header.sam
samtools sort -n -@ 4 -m 1G -T "$w/name-sort" -u "$input" |
  samtools fixmate -u - - |
  samtools view -b -f 2 -F 2828 -e 'mapq >= 30 && [MQ] >= 30 && tlen != 0 && tlen >= -1000 && tlen <= 1000 && rname =~ "^chr([1-9]|1[0-9]|2[0-2]|X|Y)$"' -o "$w/name.bam" -
bam="$d/alignment/$s.bam"
samtools sort -@ 3 -m 800M -T "$w/sort" -o "$bam" "$w/name.bam"
samtools quickcheck -v "$bam"
samtools index -@ 2 "$bam"
samtools flagstat "$bam" > "$d/alignment/flagstat.txt"
bedtools bamtobed -bedpe -i "$w/name.bam" | awk 'BEGIN{OFS="\t"} $1!=$4 || $2<0 || $5<0 {exit 1} {s=($2<$5?$2:$5);e=($3>$6?$3:$6);if(e<=s || e-s>1000)exit 1;print $1,s,e}' | LC_ALL=C sort -T "$w" -S 1G -k1,1 -k2,2n -k3,3n | gzip -1c > "$d/fragments/$s.bed.gz"
n=$(gzip -dc "$d/fragments/$s.bed.gz" | wc -l); first=$(samtools view -c -f 64 "$bam")
[[ "$n" -gt 0 && "$n" -eq "$first" && $(samtools view -c "$bam") -eq $((2*n)) ]]
echo "$n" > "$d/fragments/count.txt"
bamCoverage -b "$bam" -o "$d/signal/$s.bw" --binSize 25 --normalizeUsing CPM --extendReads --samFlagInclude 64 --exactScaling -p 4 > "$d/signal/bamCoverage.log" 2>&1
'''


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def checked_file(root, name):
    path = root / name
    if path.resolve(strict=True) != path or not path.is_file() or not path.stat().st_size:
        raise ValueError(f'原文件不存在或超出已核对目录 {name}')
    return path


def single_target_recipe(filename, script):
    substitutions = {
        'downstream.sh': (
            ('for set in with_IgG without_IgG; do', 'for set in without_IgG; do'),
            ('for s in "$T" "$C"; do', 'for s in "$T"; do'),
            (' "results/samples/$C/signal/$C.bw" --samplesLabel "$T" "$C"', ' --samplesLabel "$T"'),
        ),
        'annotation.R': (('sets <- c("with_IgG","without_IgG")', 'sets <- c("without_IgG")'),),
        'package.py': (
            ('sets = ("with_IgG", "without_IgG")', 'sets = ("without_IgG",)'),
            ('((t,"target",c),(c,"IgG",""))', '((t,"target",""),)'),
            ('meta["sample_labels"] == [t,c]', 'meta["sample_labels"] == [t]'),
            ('bins == [0,120,240]', 'bins == [0,120]'),
            ('enumerate((t,c))', 'enumerate((t,))'),
            ('len(rows_at(out/"peak_qc.tsv"))==4', 'len(rows_at(out/"peak_qc.tsv"))==1'),
            ('f"目标文库 {t}；同批 IgG 对照 {c}。每组一份完整双端文库。"',
             'f"目标文库 {t}。匹配 IgG 待确认。复用历史双端比对，按首包参数重新筛片段、找峰和绘制轨道。原工具版本见样本来源记录。"'),
            ('peaks across both sets', 'peaks in the measured set'),
        ),
    }
    for before, after in substitutions.get(filename, ()):
        if before not in script:
            raise ValueError(f'无法核对单目标配方 {filename}')
        script = script.replace(before, after)
    return script


def prepare_recipes(job, project, plan):
    version = job / 'workflow/r2'
    version.mkdir(parents=True, exist_ok=True)
    for name, expected in RECIPES.items():
        path = checked_file(project, name)
        if path.stat().st_size > 32768:
            raise ValueError(f'计算配方超过大小限制 {name}')
        content = path.read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f'计算同学的流程版本已改变 {name}')
        script = content.decode('utf-8')
        filename = Path(name).name
        if filename.endswith('.sh'):
            relative = 'scripts/env.sh' if filename == 'sample.sh' else 'workflow/r2/env.sh'
            script, replacements = re.subn(rf'^source [^\n]+/{re.escape(relative)}\n', '', script,
                                           count=1, flags=re.MULTILINE)
            if replacements != 1:
                raise ValueError(f'无法核对配方的环境入口 {name}')
            script = script.replace('export PATH="$ROOT/software/envs/analysis/bin:$PATH"\n', '')
        if filename == 'sample.sh':
            script = script.replace('abs(tlen) > 0 && abs(tlen) <= 1000',
                                    'tlen != 0 && tlen >= -1000 && tlen <= 1000')
            for stage in ('raw', 'clean'):
                script = script.replace(f'wait "${stage}_pid"\n',
                                        f'wait "${stage}_pid"\npython workflow/r2/check_qc.py "$s" {stage}\n')
        elif filename == 'downstream.sh':
            script = re.sub(r'^if \[\[ ! -f reference/hg38\.fa\.fai \]\]; then\n.*?^fi\n', '',
                            script, count=1, flags=re.MULTILINE | re.DOTALL)
            script = re.sub(r'^  if \[\[ \$set == with_IgG.*?^  fi\n', '',
                            script, count=1, flags=re.MULTILINE | re.DOTALL)
            script = script.replace('"$ROOT/software/envs/annotation/bin/Rscript"', '"$ANNOTATION_RSCRIPT"')
        elif filename == 'package.py':
            sample_fields = re.compile(r'(sample_rows\.append\(\(s,role,control,)"[^"\n]+","[^"\n]+",')
            script, replacements = sample_fields.subn(
                lambda match: match[1] + json.dumps(plan.get('batch') or 'unregistered') + ',' + json.dumps(plan['reference']) + ',',
                script, count=1)
            if replacements != 1:
                raise ValueError('无法核对首轮交付表的批次和参考字段')
            script = re.sub(r'(?<=summary = \[)"#[^"\n]+"', '"# CUT&Tag 首轮计算"', script, count=1)
        if plan.get('stage') == 'bam':
            script = BAM_SAMPLE_RECIPE if filename == 'sample.sh' else single_target_recipe(filename, script)
        (version / filename).write_text(script, encoding='utf-8')


def atomic_json(path, data):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def isolated_environment(job, project, env, inputs, plan):
    home, temp, cache = (job / name for name in ('home', 'tmp', 'cache'))
    for path in (home, temp, cache, job / 'logs', job / 'results', job / 'reference'):
        path.mkdir(exist_ok=True)
    annotation = project / 'software/envs/annotation/bin/Rscript'
    return {
        'PATH': f'{env}/bin:/usr/bin:/bin', 'HOME': str(home), 'ROOT': str(job),
        'TMPDIR': str(temp), 'TMP': str(temp), 'TEMP': str(temp),
        'XDG_CACHE_HOME': str(cache), 'XDG_CONFIG_HOME': str(home / '.config'),
        'XDG_DATA_HOME': str(home / '.local/share'), 'MPLCONFIGDIR': str(cache / 'matplotlib'),
        'NUMBA_CACHE_DIR': str(cache / 'numba'), 'PYTHONNOUSERSITE': '1', 'PYTHONDONTWRITEBYTECODE': '1',
        'R_USER': str(home), 'R_LIBS_USER': str(project / 'software/Rlibs'),
        'R_ENVIRON_USER': '/dev/null', 'R_PROFILE_USER': '/dev/null',
        'ANNOTATION_RSCRIPT': str(annotation), 'LC_ALL': 'C', 'LANG': 'C',
        'JAVA_TOOL_OPTIONS': f'-Djava.io.tmpdir={temp} -Duser.home={home} -XX:-UsePerfData',
        'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
        'DATA': str(inputs['data']), 'REF': str(inputs['index']), 'GTF': str(inputs['gtf']),
        'T': plan['target'], 'C': plan['control'],
    }


def run_step(job, variables, script, log, *args):
    with (job / 'logs' / log).open('wb') as stream:
        subprocess.run(['/bin/bash', '-eux', '-o', 'pipefail', f'workflow/r2/{script}', *args],
                       env=variables, cwd=job, check=True, stdout=stream, stderr=subprocess.STDOUT)


def prepare_bam_source(job, data, plan):
    sample = plan['target']
    history = Path(plan['bam_history'])
    if (history.resolve(strict=True) != history or history.name != sample
            or history.parent.parent != data.parent or not history.parent.name.startswith('results_dedup_')):
        raise ValueError('历史 BAM 目录与已核对的样本和测序项目不一致')
    alignment = checked_file(history, f'bam/{sample}.hg38.sorted.bam')
    if alignment.stat().st_size != plan['bam_bytes']:
        raise ValueError('历史 BAM 大小与核对记录不一致')
    report = checked_file(history, 'qc/fastp.json')
    if report.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('历史 fastp 记录超过读取上限')
    fastp = json.loads(report.read_text(encoding='utf-8'))
    arguments = shlex.split(fastp['command'])
    scratch = job / 'tmp' / sample
    scratch.mkdir(parents=True, exist_ok=True)
    clean_reads = []
    for mate, option in enumerate(('-i', '-I'), 1):
        if arguments[arguments.index(option) + 1] != str(data / f'{sample}_{mate}.fq.gz'):
            raise ValueError('历史比对和当前选用的 FASTQ 不是同一份测序交付')
        name = f'{sample}.R{mate}.clean.fq.gz'
        source_name = name if (history / 'clean' / name).is_file() else f'{sample}.R{mate}.fq.gz'
        source = checked_file(history, f'clean/{source_name}')
        alias = scratch / name
        if not alias.is_symlink():
            alias.symlink_to(source)
        if alias.resolve(strict=True) != source:
            raise ValueError('清理后读段链接与历史文库不匹配')
        clean_reads.append(str(source))
    for report_name in ('qc/fastp.html', 'qc/fastp.log'):
        checked_file(history, report_name)
    provenance = job / 'results/provenance'
    provenance.mkdir(exist_ok=True)
    atomic_json(provenance / 'bam_input.json', {'source_bam': str(alignment), 'bytes': plan['bam_bytes'],
                 'clean_reads': clean_reads,
                 'source_fastp_version': fastp['summary']['fastp_version'],
                 'source_raw_read_pairs': fastp['summary']['before_filtering']['total_reads'] // 2,
                 'source_batch': plan['batch'], 'reference': plan['reference'],
                 'control': None, 'control_status': 'unconfirmed', 'sample_role': 'candidate_repeat'})
    return str(history)


def main():
    os.umask(0o077)
    job = Path.cwd()
    source, env = map(Path, sys.argv[1:3])
    project = source.parent
    plan = json.loads((job / 'plan.json').read_text(encoding='utf-8'))
    job_id = os.environ['SLURM_JOB_ID']
    stage = plan['stage']
    if (job.resolve() != job or job != project.with_name(project.name + '_agent_reruns') / plan['run_id']
            or source.resolve(strict=True) != source or env != project / 'software/envs/analysis'
            or not re.fullmatch(r'run-[0-9a-f]{12}', job.name) or stage not in ('fastq', 'bam')):
        raise ValueError('超算输入或作业目录与首轮计划不匹配')

    if stage == 'bam' and plan['control']:
        raise ValueError('本入口只接收一份历史目标 BAM')
    samples = (plan['target'], plan['control']) if stage == 'fastq' else (plan['target'],)
    if len(set(samples)) != len(samples) or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', s) for s in samples):
        raise ValueError('目标与 IgG 样本名无效')
    inputs = {}
    account = Path(os.environ['HOME']).resolve(strict=True)
    for key, parent in (('data', 'project'), ('index', 'reference'), ('gtf', 'reference')):
        path = Path(plan[key])
        parts = path.parts[1:] if path.is_absolute() else path.parts
        if (not parts or path.as_posix() != plan[key]
                or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}', part) for part in parts)
                or (not path.is_absolute() and parts[0] != parent)):
            raise ValueError('FASTQ 或参考位置超出首轮计划')
        inputs[key] = account / path
    data = inputs['data']
    for sample in samples:
        for mate in (1, 2):
            name = f'{sample}_{mate}.fq.gz'
            checked_file(data, name)
            checksum = checked_file(data, name + '.md5')
            if checksum.stat().st_size > 1024 or not re.fullmatch(
                    r'[a-fA-F0-9]{32}\s+\*?' + re.escape(name), checksum.read_text(encoding='ascii').strip()):
                raise ValueError(f'FASTQ 校验文件与输入不匹配 {name}')

    variables = isolated_environment(job, project, env, inputs, plan)
    if stage == 'bam':
        variables['BAM_HISTORY_SOURCE'] = prepare_bam_source(job, data, plan)
    prepare_recipes(job, project, plan)
    # The FASTA is opened read-only with an existing index. SQLite and the
    # copied index are private to the job in case a tool opens them for writing.
    genome = job / 'reference/hg38.fa'
    origin = checked_file(project, 'reference/hg38.fa')
    if not genome.is_symlink():
        genome.symlink_to(origin)
    if genome.resolve(strict=True) != origin:
        raise ValueError('任务参考 FASTA 与首包来源不匹配')
    for name in ('reference/hg38.fa.fai', 'reference/gencode44.txdb.sqlite',
                 *(f'software/{name}' for name in EXPLICIT)):
        destination = job / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(checked_file(project, name), destination)

    atomic_json(job / 'progress.json', {'phase': 'libraries', 'job_id': job_id})
    with ThreadPoolExecutor(max_workers=2) as workers:
        tasks = [workers.submit(run_step, job, variables, 'sample.sh', f'{sample}.log', sample) for sample in samples]
        for task in tasks:
            task.result()
    atomic_json(job / 'progress.json', {'phase': 'downstream', 'job_id': job_id})
    run_step(job, variables, 'downstream.sh', 'downstream.log')

    results = job / 'results'
    atomic_json(job / 'progress.json', {'phase': 'checksums', 'job_id': job_id})
    files = sorted(path for path in results.rglob('*') if path.is_file() and path.name != 'SHA256SUMS')
    with (results / 'SHA256SUMS').open('w', encoding='utf-8') as out:
        for path in files:
            out.write(f'{sha256(path)}  ./{path.relative_to(results)}\n')
    receipt = {
        'run_id': plan['run_id'], 'job_id': job_id, 'target': samples[0], 'control': plan['control'],
        'reference': plan['reference'], 'source_job': plan['slurm']['source_job'], 'exit_code': 0,
        'recipe_sha256': RECIPES, 'metadata_sha256': {name: sha256(results / name) for name in TABLES},
    }
    atomic_json(job / 'receipt.json', receipt)
    atomic_json(job / 'progress.json', {'phase': 'complete', 'job_id': job_id})
    print(f'Slurm {job_id} complete. {len(files)} files checksummed.', flush=True)


if __name__ == '__main__':
    main()
