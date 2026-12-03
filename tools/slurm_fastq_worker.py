"""Reproduce the verified CUT&Tag first pass in an independent Slurm directory."""
import hashlib
import json
import os
import re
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


def main():
    os.umask(0o077)
    job = Path.cwd()
    source, env = map(Path, sys.argv[1:3])
    project = source.parent
    plan = json.loads((job / 'plan.json').read_text(encoding='utf-8'))
    job_id = os.environ['SLURM_JOB_ID']
    if (job.resolve() != job or job != project.with_name(project.name + '_agent_reruns') / plan['run_id']
            or source.resolve(strict=True) != source or env != project / 'software/envs/analysis'
            or not re.fullmatch(r'run-[0-9a-f]{12}', job.name) or plan.get('stage') != 'fastq'):
        raise ValueError('超算输入或作业目录与首轮计划不匹配')

    samples = (plan['target'], plan['control'])
    if len(set(samples)) != 2 or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', s) for s in samples):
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
        'run_id': plan['run_id'], 'job_id': job_id, 'target': samples[0], 'control': samples[1],
        'reference': plan['reference'], 'source_job': plan['slurm']['source_job'], 'exit_code': 0,
        'recipe_sha256': RECIPES, 'metadata_sha256': {name: sha256(results / name) for name in TABLES},
    }
    atomic_json(job / 'receipt.json', receipt)
    atomic_json(job / 'progress.json', {'phase': 'complete', 'job_id': job_id})
    print(f'Slurm {job_id} complete. {len(files)} files checksummed.', flush=True)


if __name__ == '__main__':
    main()
