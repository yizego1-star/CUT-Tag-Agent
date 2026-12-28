"""Use the verified CUT&Tag recipe in an independent Slurm directory."""
import hashlib
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tokenize
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path, PurePosixPath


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
PAIRED_BAM = 'paired_bam'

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
input="$BAM_INPUT"
samtools quickcheck -v "$input"
samtools view -H "$input" > results/provenance/source-alignment.header.sam
awk -F '\t' '
  NR == FNR { if ($1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/) lengths[$1]=$2; next }
  $1 == "@SQ" {
    name=""; len=0
    for (i=2; i<=NF; i++) {
      if ($i ~ /^SN:/) name=substr($i,4)
      if ($i ~ /^LN:/) len=substr($i,4)
    }
    if (name in lengths) {
      if (seen[name]++ || len != lengths[name]) bad=1
      matched++
    }
  }
  END { if (matched != 24 || bad) { print "BAM reference differs from hg38" > "/dev/stderr"; exit 1 } }
' reference/hg38.fa.fai results/provenance/source-alignment.header.sam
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


PROCESSING_RECORD = 'provenance/processing.json'
PROCESSING_KEYS = ('target', 'control', 'batch', 'reference', 'stage', 'peak_mode',
                   'duplicate_mode', 'normalization', 'spikein_fragments')


def processing_revision(plan):
    """Bind the selected host policy and each library's independent scale to its identity."""
    if plan.get('duplicate_mode') not in ('mark', 'remove') or plan.get('peak_mode') not in ('narrow', 'broad'):
        raise ValueError('请选择标记或移除宿主重复，并选择窄峰或宽峰。')
    if plan.get('normalization') not in ('CPM', 'Spike-in'):
        raise ValueError('覆盖轨道请选择 CPM 或 Spike-in。')
    ids = [sid for sid in (plan['target'], plan['control']) if sid]
    counts = plan.get('spikein_fragments')
    expected = set(ids) if plan['normalization'] == 'Spike-in' else set()
    if (not isinstance(counts, dict) or set(counts) != expected
            or any(type(n) is not int or not 0 < n <= 10**10 for n in counts.values())):
        raise ValueError('Spike-in 需要每份文库各自的有效外标片段数（正整数）。CPM 请留空。')
    record = {key: plan[key] for key in PROCESSING_KEYS}
    return hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()


def coverage_settings(plan, sid):
    processing_revision(plan)
    if sid not in (plan['target'], plan['control']) or not sid:
        raise ValueError('轨道与首算样本不匹配。')
    fragments = plan['spikein_fragments'].get(sid)
    return dict(duplicate_mode=plan['duplicate_mode'], normalization=plan['normalization'], bin_bp=25,
                spikein_fragments=fragments, scale_factor=10000 / fragments if fragments else None)


# The checked recipe supplies its filtered, paired host BAM. The new index,
# fragment BED, QC and signal must all be derived from the same final alignments.
HOST_RECIPE = r'''#!/bin/bash
set -euo pipefail
s=$1
d="results/samples/$s"
w="tmp/$s/host"
mkdir -p "$w"
bam="$d/alignment/$s.bam"
[[ -s "$bam" && ! -L "$bam" ]]
before=$(samtools view -c -f 64 "$bam")
[[ "$before" -gt 0 && $(samtools view -c "$bam") -eq $((2*before)) ]]
samtools sort -n -@ 2 -m 512M -T "$w/name" -u "$bam" |
  samtools fixmate -m -u - - |
  samtools sort -@ 2 -m 512M -T "$w/pos" -u - |
  samtools markdup -c -s __REMOVE__ -T "$w/dup" - "$w/final.bam" 2> "$d/alignment/markdup.log"
samtools quickcheck -v "$w/final.bam"
mv -- "$w/final.bam" "$bam"
samtools index -@ 2 "$bam" "$bam.bai"
samtools flagstat "$bam" > "$d/alignment/flagstat.txt"
samtools stats "$bam" > "$d/alignment/stats.txt"
marked=$(samtools view -c -f 1088 "$bam")
samtools sort -n -@ 2 -m 512M -T "$w/fragments" -o "$w/pairs.bam" "$bam"
bedtools bamtobed -bedpe -i "$w/pairs.bam" |
  awk 'BEGIN{OFS="\t"} $1!=$4 || $2<0 || $5<0 {exit 1} {s=($2<$5?$2:$5);e=($3>$6?$3:$6);if(e<=s || e-s>1000)exit 1;print $1,s,e}' |
  LC_ALL=C sort -T "$w" -S 1G -k1,1 -k2,2n -k3,3n |
  gzip -1c > "$d/fragments/$s.bed.gz"
n=$(gzip -dc "$d/fragments/$s.bed.gz" | wc -l)
[[ "$n" -gt 0 && $(samtools view -c -f 64 "$bam") -eq "$n" && $(samtools view -c "$bam") -eq $((2*n)) ]]
echo "$n" > "$d/fragments/count.txt"
printf '%d\t%d\t%d\n' "$before" "$n" "$marked" > "$w/counts.tsv"
bamCoverage -b "$bam" -o "$d/signal/$s.bw" --binSize 25 __SCALE__ --extendReads --samFlagInclude 64 --exactScaling -p 4 > "$d/signal/bamCoverage.log" 2>&1
[[ -s "$d/signal/$s.bw" ]]
rm -- "$w/pairs.bam"
'''


def host_recipe(plan, sid, *, legacy=False):
    settings = coverage_settings(plan, sid)
    factor = settings['scale_factor']
    scale = '--normalizeUsing CPM' if factor is None else f'--normalizeUsing None --scaleFactor {factor:.17g}'
    recipe = HOST_RECIPE.replace('__REMOVE__', '-r' if settings['duplicate_mode'] == 'remove' else '').replace('__SCALE__', scale)
    if legacy:  # Exact byte comparison for pre-upgrade deliveries.
        return recipe
    # deepTools 3 exposes --exactScaling. 4 no longer accepts this option.
    probe = 'coverage_help=$(bamCoverage --help)\noptions=(-p 4)\nif [[ $coverage_help == *--exactScaling* ]]; then options+=(--exactScaling); fi\n'
    return recipe.replace('bamCoverage -b', probe + 'bamCoverage -b').replace(' --exactScaling -p 4', ' "${options[@]}"')


def apply_host_recipe(script):
    """Replace just the coverage call in a version-checked recipe, in the private job copy."""
    pattern = r'^[ \t]*bamCoverage[ \t]+[^\n]*--normalizeUsing[ \t]+CPM(?=[ \t]|$)[^\n]*$'
    calls = re.findall(pattern, script, flags=re.MULTILINE)
    if (len(calls) != 1 or calls[0].rstrip().endswith('\\')
            or re.search(r'[;|`]|\&\&', calls[0]) or len(re.findall(r'\bbamCoverage[ \t]+', script)) != 1):
        raise ValueError('原始覆盖轨道步骤无法与已核对的首算配方匹配。')
    return re.sub(pattern, 'bash workflow/r2/host-"$s".sh "$s"', script, flags=re.MULTILINE)


def spikein_labels(filename, script):
    """Change report and plot labels only. Keep variable names, paths and commands intact."""
    unit = re.compile(r'(?<![a-zA-Z0-9_.$/{-])CPM(?![a-zA-Z0-9_./}-])')
    if filename == 'downstream.sh':
        label = r"""(--(?:zLabel|yAxisLabel|plotTitle|regionsLabel)(?:=|[ \t]+))("[^"\n]*"|'[^'\n]*'|CPM\b)"""
        return re.sub(label, lambda m: m[1] + unit.sub('Spike-in', m[2]), script)
    if filename == 'package.py':
        def labels():
            for token in tokenize.generate_tokens(io.StringIO(script).readline):
                if token.type in (tokenize.STRING, getattr(tokenize, 'FSTRING_MIDDLE', -1)):
                    token = token._replace(string=unit.sub('Spike-in', token.string))
                yield token
        return tokenize.untokenize(labels())
    return script


def check_counts(mode, before, effective, marked):
    if (any(type(n) is not int for n in (before, effective, marked))
            or not 0 < effective <= before or not 0 <= marked <= effective
            or mode == 'mark' and effective != before or mode == 'remove' and marked != 0):
        raise ValueError('宿主重复处理与有效片段计数不一致。')


def record_processing(job, plan, samples):
    if processing_revision(plan) != plan.get('peak_setting_revision'):
        raise ValueError('首算处理设置版本不一致。')
    record = {key: plan[key] for key in (*PROCESSING_KEYS, 'peak_setting_revision')}
    record['libraries'] = {}
    provenance = job / 'results/provenance'
    provenance.mkdir(exist_ok=True)
    for sid in samples:
        script = job / 'workflow/r2' / f'host-{sid}.sh'
        if script.read_bytes() != host_recipe(plan, sid).encode():
            raise ValueError('本次实际执行的轨道脚本与确认设置不一致。')
        shutil.copyfile(script, provenance / script.name)
        counts = (job / 'tmp' / sid / 'host/counts.tsv').read_text().split()
        before, effective, marked = map(int, counts)
        check_counts(plan['duplicate_mode'], before, effective, marked)
        record['libraries'][sid] = dict(**coverage_settings(plan, sid), input_fragments=before,
                                       effective_fragments=effective, marked_fragments=marked)
    atomic_json(job / 'results' / PROCESSING_RECORD, record)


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
             'f"目标文库 {t}。本次未使用 IgG 对照。复用历史双端比对，按首包参数重新筛片段、找峰和绘制轨道。原工具版本见样本来源记录。"'),
            ('peaks across both sets', 'peaks in the measured set'),
        ),
    }
    for before, after in substitutions.get(filename, ()):
        if before not in script:
            raise ValueError(f'无法核对单目标配方 {filename}')
        script = script.replace(before, after)
    return script


def prepare_recipes(job, project, plan):
    stage = plan.get('stage')
    mode = plan.get('peak_mode', 'narrow')
    if mode not in ('broad', 'narrow'):
        raise ValueError('首算找峰模式无效。')
    version = job / 'workflow/r2'
    version.mkdir(parents=True, exist_ok=True)
    selected = 'duplicate_mode' in plan
    single = stage == 'bam' or stage == 'fastq' and not plan.get('control')
    if selected:
        if processing_revision(plan) != plan.get('peak_setting_revision'):
            raise ValueError('首算设置与审批版本不一致。')
        for sid in filter(None, (plan['target'], plan['control'])):
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', sid):
                raise ValueError('首算样本名无效。')
            (version / f'host-{sid}.sh').write_text(host_recipe(plan, sid), encoding='utf-8')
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
            for qc_phase in ('raw', 'clean'):
                script = script.replace(f'wait "${qc_phase}_pid"\n',
                                        f'wait "${qc_phase}_pid"\npython workflow/r2/check_qc.py "$s" {qc_phase}\n')
        elif filename == 'downstream.sh':
            script = re.sub(r'^if \[\[ ! -f reference/hg38\.fa\.fai \]\]; then\n.*?^fi\n', '',
                            script, count=1, flags=re.MULTILINE | re.DOTALL)
            script = re.sub(r'^  if \[\[ \$set == with_IgG.*?^  fi\n', '',
                            script, count=1, flags=re.MULTILINE | re.DOTALL)
            script = script.replace('"$ROOT/software/envs/annotation/bin/Rscript"', '"$ANNOTATION_RSCRIPT"')
            if mode == 'broad':
                call = 'macs3 callpeak "${args[@]}" -f BAMPE -g hs -q 0.05'
                if script.count(call) != 1 or script.count('.narrowPeak') != 3:
                    raise ValueError('首包找峰命令或峰文件与已核对的配方不符。')
                script = script.replace(call, call + ' --broad --broad-cutoff 0.10').replace('.narrowPeak', '.broadPeak')
        elif filename == 'motif_input.py' and mode == 'broad':
            # broadPeak has no summit column. The verified recipe already uses the
            # interval midpoint when an offset is absent.
            if script.count('int(row[9])') != 1 or script.count('.narrowPeak') != 1:
                raise ValueError('无法核对宽峰 Motif 的输入和中心位置。')
            script = script.replace('.narrowPeak', '.broadPeak').replace('int(row[9])', '-1')
        elif filename == 'package.py':
            sample_fields = re.compile(r'(sample_rows\.append\(\(s,role,control,)"[^"\n]+","[^"\n]+",')
            batch = json.dumps(plan.get('batch') or 'unregistered')
            if stage == PAIRED_BAM or plan.get('control_data'):
                batch = f'({batch} if s == t else {json.dumps(plan["control_batch"])})'
                script = script.replace('同批 IgG 对照', '匹配 IgG 对照')
            script, replacements = sample_fields.subn(
                lambda match: match[1] + batch + ',' + json.dumps(plan['reference']) + ',',
                script, count=1)
            if replacements != 1:
                raise ValueError('无法核对首轮交付表的批次和参考字段')
            script = re.sub(r'(?<=summary = \[)"#[^"\n]+"', '"# CUT&Tag 首轮计算"', script, count=1)
            if mode == 'broad':
                script = script.replace('q ≤ 0.05。', '使用宽峰，强信号 q ≤ 0.05，宽峰区域 q ≤ 0.10。')
                script = script.replace('在峰顶附近 200 bp', '在宽峰区间中心的 200 bp')
        if single:
            if filename == 'sample.sh':
                if stage == 'bam':
                    script = BAM_SAMPLE_RECIPE
            else:
                script = single_target_recipe(filename, script)
                if stage == 'fastq':
                    script = script.replace('复用历史双端比对，按首包参数重新筛片段、找峰和绘制轨道。原工具版本见样本来源记录。',
                                            '从原始双端 FASTQ 质控和比对，筛片段、找峰和绘制轨道。')
        if stage == PAIRED_BAM and filename == 'sample.sh':
            bam_script = apply_host_recipe(BAM_SAMPLE_RECIPE) if selected else BAM_SAMPLE_RECIPE
            (version / 'sample-bam.sh').write_text(bam_script, encoding='utf-8')
        if selected and filename == 'sample.sh':
            script = apply_host_recipe(script)
        if selected and plan['normalization'] == 'Spike-in':
            script = spikein_labels(filename, script)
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


def bam_input_name(sample, kind='sorted'):
    if kind not in ('sorted', 'filtered'):
        raise ValueError('历史 BAM 类型无效。')
    return f'bam/{sample}.hg38.{kind}.bam'


def history_folder_matches(name):
    return bool(re.fullmatch(r'results_(?:dedup_)?[A-Za-z0-9][A-Za-z0-9_.-]*', name))


def fastp_source(report, sample):
    try:
        args = shlex.split(report['command'])
        paths = [PurePosixPath(args[args.index(flag) + 1]) for flag in ('-i', '-I')]
        if (not paths[0].is_absolute() or paths[0].parent != paths[1].parent
                or any(path.name != f'{sample}_{i}.fq.gz' for i, path in enumerate(paths, 1))):
            raise ValueError
        return paths[0].parent
    except (KeyError, ValueError, TypeError, AttributeError, IndexError) as exc:
        raise ValueError('历史 fastp 记录无法对应此样本的两份原始读段，请核对测序批次。') from exc


def prepare_bam_source(job, data, plan):
    sample = plan['target']
    history = Path(plan['bam_history'])
    if (history.resolve(strict=True) != history or history.name != sample
            or history.parent.parent != data.parent or not history_folder_matches(history.parent.name)):
        raise ValueError('历史 BAM 目录与已核对的样本和测序项目不一致')
    alignment = checked_file(history, bam_input_name(sample, plan.get('bam_kind', 'sorted')))
    if alignment.stat().st_size != plan['bam_bytes']:
        raise ValueError('历史 BAM 大小与核对记录不一致')
    report = checked_file(history, 'qc/fastp.json')
    if report.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('历史 fastp 记录超过读取上限')
    if 'history_files' in plan:
        if (any(checked_file(history, key).stat().st_size != size for key, size in plan['history_files'].items())
                or sha256(report) != plan['fastp_sha256']):
            raise ValueError('历史 BAM 或质控文件与首算登记时不一致。')
    fastp = json.loads(report.read_text(encoding='utf-8'))
    if fastp_source(fastp, sample) != data:
        raise ValueError('历史比对和当前选用的 FASTQ 不是同一份测序交付')
    scratch = job / 'tmp' / sample
    scratch.mkdir(parents=True, exist_ok=True)
    clean_reads = []
    for mate in (1, 2):
        name = f'{sample}.R{mate}.clean.fq.gz'
        source_name = name if (history / 'clean' / name).is_file() else f'{sample}.R{mate}.fq.gz'
        if 'history_files' in plan and f'clean/{source_name}' not in plan['history_files']:
            raise ValueError('清理后的双端文件与首算登记时不一致。')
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
                 'control': plan.get('control') or None, 'control_status': 'confirmed' if plan.get('control') else 'unconfirmed',
                 'sample_role': 'target'})
    return str(history)


def stage_approved_reads(job, samples, data, control_data, expected):
    reads, sources = {}, {}
    for index, sample in enumerate(samples):
        directory = control_data if index else data
        for mate in (1, 2):
            name = f'{sample}_{mate}.fq.gz'
            checksum_name = name + '.md5'
            fastq = checked_file(directory, name)
            checksum = checked_file(directory, checksum_name)
            limit = checksum.stat().st_size
            match = (re.fullmatch(r'([a-fA-F0-9]{32})\s+\*?' + re.escape(name),
                                  checksum.read_text(encoding='ascii').strip()) if 0 < limit <= 1024 else None)
            if not match:
                raise ValueError(f'FASTQ 校验文件与输入不匹配 {name}')
            reads[name] = {'bytes': fastq.stat().st_size, 'md5': match[1].lower()}
            sources.update({name: fastq, checksum_name: checksum})
    if reads != expected:
        raise ValueError('配对 FASTQ 或校验文件与确认时不一致')
    link_dir = job / 'paired_reads'
    if link_dir.resolve() != link_dir:
        raise ValueError('任务的读段链接目录不在同一作业下')
    link_dir.mkdir(exist_ok=True)
    for name, origin in sources.items():
        link = link_dir / name
        if not link.is_symlink():
            link.symlink_to(origin)
        if link.resolve(strict=True) != origin:
            raise ValueError(f'任务的读段链接与已核对目录不一致 {name}')
    return link_dir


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
            or not re.fullmatch(r'run-[0-9a-f]{12}', job.name) or stage not in ('fastq', 'bam', PAIRED_BAM)):
        raise ValueError('超算输入或作业目录与首轮计划不匹配')

    if stage == 'bam' and plan['control']:
        raise ValueError('本入口只接收一份历史目标 BAM')
    if stage == PAIRED_BAM and not plan['control']:
        raise ValueError('配对首算缺少 IgG。')
    samples = (plan['target'], plan['control']) if plan['control'] else (plan['target'],)
    if len(set(samples)) != len(samples) or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', s) for s in samples):
        raise ValueError('目标与 IgG 样本名无效')
    inputs = {}
    account = Path(os.environ['HOME']).resolve(strict=True)
    locations = [('data', 'project'), ('index', 'reference'), ('gtf', 'reference')]
    if plan.get('control_data'):
        locations.append(('control_data', 'project'))
    for key, parent in locations:
        path = Path(plan[key])
        parts = path.parts[1:] if path.is_absolute() else path.parts
        if (not parts or path.as_posix() != plan[key]
                or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}', part) for part in parts)
                or (not path.is_absolute() and parts[0] != parent)):
            raise ValueError('FASTQ 或参考位置超出首轮计划')
        inputs[key] = account / path
    data = inputs['data']
    if 'reads' in plan:
        control_data = inputs.get('control_data')
        if control_data and data.parent not in control_data.parents:
            raise ValueError('IgG FASTQ 超出目标的测序项目目录')
        inputs['data'] = stage_approved_reads(job, samples, data, control_data, plan['reads'])
    else:
        for sample in samples:
            for mate in (1, 2):
                name = f'{sample}_{mate}.fq.gz'
                checked_file(data, name)
                checksum = checked_file(data, name + '.md5')
                if checksum.stat().st_size > 1024 or not re.fullmatch(
                        r'[a-fA-F0-9]{32}\s+\*?' + re.escape(name), checksum.read_text(encoding='ascii').strip()):
                    raise ValueError(f'FASTQ 校验文件与输入不匹配 {name}')

    variables = isolated_environment(job, project, env, inputs, plan)
    if 'peak_mode' in plan:
        if not re.fullmatch(r'[0-9a-f]{64}', plan.get('peak_setting_revision', '')):
            raise ValueError('缺少已核对的首算设置版本。')
        provenance = job / 'results/provenance'
        provenance.mkdir(exist_ok=True)
        atomic_json(provenance / 'peak_setting.json', {key: plan[key] for key in (
            'target', 'control', 'batch', 'reference', 'peak_mode', 'peak_setting_revision')})
    if stage in ('bam', PAIRED_BAM):
        variables['BAM_HISTORY_SOURCE'] = prepare_bam_source(job, data, plan)
        variables['BAM_INPUT'] = str(Path(variables['BAM_HISTORY_SOURCE']) / bam_input_name(
            plan['target'], plan.get('bam_kind', 'sorted')))
    if plan.get('pairing_id'):
        atomic_json(job / 'results/provenance/igg_pairing.json', {
            key: plan[key] for key in ('pairing_id', 'paired_source', 'paired_source_digest', 'target',
                                       'control', 'control_batch', 'control_data', 'reads')
        })
    if 'registration_id' in plan:
        destination = job / 'results/provenance'
        destination.mkdir(exist_ok=True)
        record = {key: plan[key] for key in ('registration_id', 'target', 'control', 'batch', 'reference', 'stage', 'reads')}
        if 'version_of' in plan:
            record['version_of'] = plan['version_of']
        if 'duplicate_mode' in plan:
            record['processing_revision'] = plan['peak_setting_revision']
            record['job_id'] = job_id
        atomic_json(destination / 'first_pass.json', {**record, 'control_batch': plan.get('control_batch', '')})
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
        tasks = []
        for sample in samples:
            recipe = 'sample-bam.sh' if stage == PAIRED_BAM and sample == plan['target'] else 'sample.sh'
            tasks.append(workers.submit(run_step, job, variables, recipe, f'{sample}.log', sample))
        for task in tasks:
            task.result()
    if 'duplicate_mode' in plan:
        record_processing(job, plan, samples)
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
    if plan.get('pairing_id'):
        receipt['pairing_id'] = plan['pairing_id']
    if 'registration_id' in plan:
        receipt['registration_id'] = plan['registration_id']
    if 'peak_mode' in plan:
        receipt.update(peak_mode=plan['peak_mode'], peak_setting_revision=plan['peak_setting_revision'])
    if 'duplicate_mode' in plan:
        receipt['processing_sha256'] = sha256(results / PROCESSING_RECORD)
    atomic_json(job / 'receipt.json', receipt)
    atomic_json(job / 'progress.json', {'phase': 'complete', 'job_id': job_id})
    print(f'Slurm {job_id} complete. {len(files)} files checksummed.', flush=True)


if __name__ == '__main__':
    main()
