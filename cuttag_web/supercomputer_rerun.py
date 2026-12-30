"""Submit an accepted peak adjustment and register the verified Slurm results."""
import base64
import csv
import hashlib
import json
import math
import re
import shlex
import subprocess
import tempfile
from pathlib import Path, PurePosixPath

from tools.slurm_peak_worker import DOWNSTREAM_VERSION

from . import hospital_pair_review as review
from .package_intake import software_versions
from .pipeline import sha256
from .result_packages import IDENTIFIER, ResultPackage, chrom_sizes, peak_bed
from .supercomputer_files import REMOTE_INDEX, RemoteDirectory, RemoteFile, SSHUnavailable, read_config, read_index, task_directory
from .supercomputer_results import DISPLAY_LIMIT, TABLE_LIMIT, SupercomputerResults, relative_path


RUN_ID = r'run-[0-9a-f]{12}'
FILE_TYPES = {'rerun.bed': 'text/tab-separated-values', 'peak_qc.tsv': 'text/tab-separated-values',
              'receipt.json': 'application/json', 'macs3.log': 'text/plain'}
DOWNSTREAM_TABLES = {'annotation': 'peak_annotation.tsv', 'motif': 'motif_enrichment.tsv'}
DOWNSTREAM_FILES = {name: 'text/tab-separated-values; charset=utf-8' for name in (
    *DOWNSTREAM_TABLES.values(), 'motif_knownResults.txt')}
DOWNSTREAM_FILES.update({name: 'text/plain; charset=utf-8' for name in ('annotation.log', 'motif.log')})
OUTPUT = Path('outputs/supercomputer_reruns')


class ConnectionUnavailable(Exception):
    """Reconnect and retry the same run ID."""


def profile(root):
    config = read_config(root)
    settings = config.get('rerun', {})
    if (not task_directory(config)
            or not re.fullmatch(IDENTIFIER, settings.get('partition', ''))
            or type(settings.get('cpus')) is not int or not 1 <= settings['cpus'] <= 256
            or not re.fullmatch(r'[1-9]\d{0,3}G', settings.get('memory', ''))
            or not re.fullmatch(r'\d{1,2}:[0-5]\d:[0-5]\d', settings.get('time', ''))
            or not re.fullmatch(r'[1-9]\d*', settings.get('source_job', ''))):
        raise ValueError('本机未配置与首包一致的独立 Slurm 重算目录和资源')
    source = config['directory']
    return {**settings, 'project': str(PurePosixPath(source).parent), 'source': source}


def package_profile(package):
    settings = profile(package.root)
    if package.supercomputer.get('storage') == 'remote':
        remote = RemoteDirectory.from_record(package.root, package.supercomputer)
        first_pass = package.supercomputer.get('first_pass_run', '')
        expected = f"{settings['directory']}/{first_pass}/results" if first_pass else settings['source']
        if remote.directory != expected:
            raise ValueError('结果来源与当前超算计算目录不一致，请核对接入设置。')
    return settings


def eligible(package, case):
    if not package.from_supercomputer or not case.get('summary') or case['summary']['settings']['peak_mode'] != 'narrow':
        return False
    try:
        package_profile(package)
    except (OSError, ValueError, KeyError, TypeError):
        return False
    versions = software_versions(package, case['sample_id'])
    return (all({'bam', 'fragments'} <= set(package.retained_kinds(sid)) for sid in (case['sample_id'], case['control_id']))
            and bool(versions.get('MACS3') and versions.get('BEDTools')))


def confirmed_plan(package, case, run):
    evidence = run['track_review']['evidence']
    if (not eligible(package, case) or case['summary'] != evidence or run['result_package'] != package.id
            or case['sample_id'] != run['sample_id'] or not re.fullmatch(RUN_ID, run['id'])):
        raise ValueError('待重算的首包、样本或复核统计已发生变化')
    advice = review.validate_decision(run['track_review']['answer']['decision'], evidence, adaptive=True)
    if advice['action'] != 'tune_igg_qvalue':
        raise ValueError('当前复核没有具体的找峰调参建议')
    old = evidence['comparison']
    before = {key: old[key] for key in ('peak_count', 'target', 'igg')}
    versions = software_versions(package, case['sample_id'])
    first_pass = package.supercomputer.get('first_pass_run', '')
    return {'run_id': run['id'], 'package_id': package.id, 'target': case['sample_id'], 'control': case['control_id'],
            'reference': case['reference'], 'source_digest': package.supercomputer['digest'],
            'folder': package.supercomputer.get('folder', ''), 'qvalue': advice['qvalue'],
            'first_pass_run': first_pass, 'downstream_version': DOWNSTREAM_VERSION,
            'before': {**before, 'qvalue': evidence['settings']['qvalue']},
            'versions': {'macs3': versions['MACS3'], 'bedtools': versions['BEDTools']}, 'slurm': package_profile(package)}


# Record intent before sbatch. If SSH drops, recover the same named job from
# Slurm or the worker's receipt instead of issuing a second submission.
SUBMIT = r"""
set -euo pipefail
umask 077
src=$PWD
account=$(realpath -e -- "$HOME")
configured_path() {
    case $1 in
        /*) printf '%s\n' "$1" ;;
        *) printf '%s/%s\n' "$account" "$1" ;;
    esac
}
expected=$(configured_path "$1")
[[ $src == "$expected" ]]
project=$(configured_path "$2")
[[ $project == "$(realpath -e -- "$project")" ]]
dest="$(dirname -- "$project")/$(basename -- "$project")_agent_reruns"
[[ $dest == "$(configured_path "$3")" && ! -L $dest ]]
mkdir -p -- "$dest"
run=$4
dir="$dest/$run"
[[ ! -L $dir ]]
mkdir -p -- "$dir"
cd -P -- "$dir"
[[ $PWD == "$dir" ]]
exec 9>submit.lock
flock -x 9
if [[ -f plan.json ]]; then
    printf '%s' "$5" | base64 -d | cmp -s - plan.json
else
    printf '%s' "$5" | base64 -d > plan.incoming
    mv plan.incoming plan.json
fi
if [[ -s job.id ]]; then cat >/dev/null; cat job.id; exit 0; fi
if [[ -e submit.intent ]]; then
    cat >/dev/null
    id=$(squeue -h -u "$(id -un)" -n "$run" -o '%A' | head -n 1)
    if [[ -z $id ]]; then
        id=$(sacct -nX -P -u "$(id -un)" -S "$(date -r submit.intent +%F)" --name "$run" -o JobID,JobName |
             awk -F'|' -v name="$run" '$2 == name && $1 ~ /^[0-9]+$/ {print $1;exit}')
    fi
    if [[ -z $id && -s worker.job ]]; then read -r id < worker.job; fi
    if [[ ! $id =~ ^[0-9]+$ ]]; then echo RECOVERING; exit 0; fi
else
    cat > worker.incoming
    mv worker.incoming worker.py
    printf -v command 'printf "%%s\\n" "$SLURM_JOB_ID" > worker.job; exec %q -B %q %q %q' \
        "$project/software/envs/analysis/bin/python" "$dir/worker.py" "$src" "$project/software/envs/analysis"
    if [[ -n ${10:-} ]]; then
        [[ -d "$project/delivery" && -w "$project/delivery" && ! -L "$project/delivery" && -w "$project" ]]
        printf '%s' "${10}" | base64 -d > publish.py
        printf -v command '(%s) && %q -IB publish.py > publication.tmp && mv publication.tmp publication.json' \
            "$command" "$project/software/envs/analysis/bin/python"
    fi
    touch submit.intent
    if ! id=$(sbatch --parsable --job-name="$run" --partition="$6" --nodes=1 --ntasks=1 --cpus-per-task="$7" \
            --mem="$8" --time="$9" --chdir="$dir" --output="$dir/slurm-%j.log" --error="$dir/slurm-%j.log" --wrap="$command"); then
        mv submit.intent submit.rejected
        exit 1
    fi
    id=${id%%;*}
fi
[[ $id =~ ^[0-9]+$ ]]
printf '%s\n' "$id" > job.tmp
mv job.tmp job.id
cat job.id
"""


class SlurmRerun:
    def __init__(self, root, plan, *, ssh_identity=None):
        self.plan = plan
        self.root = root
        if not re.fullmatch(RUN_ID, plan['run_id']) or profile(root) != plan['slurm']:
            raise ValueError('超算任务配置与确认记录不一致')
        self.remote = SupercomputerResults(root, plan['folder'])
        first_pass_run = plan.get('first_pass_run')
        if first_pass_run:
            if not re.fullmatch(RUN_ID, first_pass_run) or plan['folder'] or first_pass_run == plan['run_id']:
                raise ValueError('超算首轮输入目录与重算记录不一致')
            self.remote.directory = f"{plan['slurm']['directory']}/{first_pass_run}/results"
        if ssh_identity is not None and self.remote.identity != ssh_identity:
            raise ValueError('SSH 连接配置与确认重算时不一致，请检查原连接。')
        self.directory = f"{plan['slurm']['directory']}/{plan['run_id']}"

    def ssh(self, fragment, arguments, *, data=None, stream=None, timeout=35):
        script = shlex.join(['bash', '-c', fragment, 'cuttag-agent', *map(str, arguments)])
        try:
            result = self.remote.execute(script, data=data, stream=stream, timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ConnectionUnavailable('等待超算连接恢复，将继续同一任务。') from exc
        if result.returncode == 255:
            raise ConnectionUnavailable('等待重新登录超算，将继续同一任务。')
        if result.returncode:
            lines = result.stderr.decode(errors='replace').strip().splitlines()
            raise ValueError('超算操作失败。' + (lines[-1][:350] if lines else '请查看独立任务目录的日志。'))
        return result.stdout

    def submit(self):
        worker = Path(__file__).resolve().parents[1] / 'tools' / 'slurm_peak_worker.py'
        return self.submit_worker(worker.read_bytes())

    def submit_worker(self, data):
        p = self.plan
        settings = p['slurm']
        source = str(PurePosixPath(self.remote.directory) / self.remote.folder)
        encoded = base64.b64encode(json.dumps(p, sort_keys=True).encode()).decode()
        args = [source, settings['project'], settings['directory'], p['run_id'], encoded,
                settings['partition'], settings['cpus'], settings['memory'], settings['time']]
        if p.get('publish_delivery') is True or read_config(self.root).get('publish_delivery') is True:
            publisher = Path(__file__).resolve().parents[1] / 'tools/slurm_publish_delivery.py'
            args.append(base64.b64encode(publisher.read_bytes()).decode())
        # Large reference bundles travel on stdin and can exceed the short control timeout.
        answer = self.ssh(SUBMIT, args, data=data, **({'timeout': 300} if p.get('matched') else {})).decode().strip()
        if answer == 'RECOVERING':
            raise ConnectionUnavailable('正在核对原提交的 Slurm 作业编号。')
        if not re.fullmatch(r'[1-9]\d*', answer):
            raise ValueError('Slurm 返回了无效的作业编号')
        return answer

    def in_job(self, command, job_id, *args, **kwargs):
        if not re.fullmatch(r'[1-9]\d*', job_id):
            raise ValueError('Slurm 作业编号无效')
        enter = ('set -eu; dir=$1; if [[ "$dir" != /* ]]; then dir="$(realpath -e -- "$HOME")/$dir"; fi; cd -P -- "$dir"; '
                 '[[ "$PWD" == "$dir" && "$(cat job.id)" == "$2" ]]; ')
        return self.ssh(enter + command, [self.directory, job_id, *args], **kwargs)

    def status(self, job_id):
        state = self.in_job(
            'state=$(sacct -nX -P -j "$2" -o JobID,State | awk -F"|" -v id="$2" \'$1==id {print $2;exit}\'); '
            'if [[ -z "$state" ]]; then state=$(squeue -h -j "$2" -o "%T" 2>/dev/null || true); fi; '
            'if [[ "$state" == COMPLETED && ! -s receipt.json ]]; then echo MISSING_RECEIPT; '
            'elif [[ "$state" == RUNNING && -f downstream-stage && ! -L downstream-stage ]]; then '
            'case "$(head -c 16 downstream-stage)" in annotation) echo ANNOTATING;; motif) echo ENRICHING;; *) echo RUNNING;; esac; '
            'else printf "%s\\n" "$state"; fi', job_id).decode().strip().split()
        return state[0].rstrip('+') if state else 'PENDING'

    def check_publication(self, job_id):
        published = json.loads(self.in_job('test ! -L publication.json; head -c 4096 publication.json', job_id))
        name, checksum = published['archive'], published['sha256']
        if (
            not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,239}\.tar', name)
            or not name.endswith('_' + self.plan['run_id'] + '.tar')
            or not re.fullmatch('[a-f0-9]{64}', checksum)
            or published['bytes'] <= 0
        ):
            raise ValueError('交接归档回执无效')
        self.in_job(
            'cd -P -- "../../$3/delivery"; [[ ! -L "$4" && -f "$4" && ! -L "$4.sha256" '
            '&& "$(cat -- "$4.sha256")" == "$5  $4" && "$(stat -c %s -- "$4")" == "$6" ]]',
            job_id,
            Path(self.plan['slurm']['project']).name,
            name,
            checksum,
            published['bytes'],
        )
        return published

    def read(self, job_id, name, limit, stream=None):
        if name not in FILE_TYPES:
            raise ValueError('未知的超算回传文件')
        return self.in_job('[[ ! -L "$3" && -f "$3" && $(stat -c %s -- "$3") -le "$4" ]]; head -c "$4" -- "$3"',
                           job_id, name, limit, stream=stream, timeout=180)

    def collect(self, job_id, package):
        root = self.root / OUTPUT
        if root.resolve() != root:
            raise ValueError('本地回传目录路径无效')
        root.mkdir(parents=True, exist_ok=True)
        destination = root / self.plan['run_id']
        if destination.is_symlink():
            raise ValueError('本地回传目录路径无效')

        def registered():
            if (destination / REMOTE_INDEX).is_file():
                check_package(package, self.plan)
                receipt_files(json.loads((destination / 'receipt.json').read_text()), self.plan, job_id)
                return read_index(destination / REMOTE_INDEX)['after']
            return verify_return(destination, self.plan, job_id, package)

        if destination.exists():
            return registered()
        check_package(package, self.plan)
        raw = self.read(job_id, 'receipt.json', 65536)
        receipt = json.loads(raw)
        files = receipt_files(receipt, self.plan, job_id)
        if receipt.get('downstream') and read_config(self.root).get('publish_delivery') is True:
            self.check_publication(job_id)
        scope = {**self.remote.source_record(), 'directory': self.directory, 'folder': ''}
        remote = RemoteDirectory.from_record(self.root, scope)
        verified = remote.verify_files(files)
        qc = self.read(job_id, 'peak_qc.tsv', TABLE_LIMIT)
        if hashlib.sha256(qc).hexdigest() != verified['peak_qc.tsv']['sha256']:
            raise ValueError('超算落峰统计未通过校验')
        with tempfile.TemporaryDirectory(dir=root, prefix='.incoming-') as tmp:
            stage = Path(tmp) / self.plan['run_id']
            stage.mkdir()
            (stage / 'receipt.json').write_bytes(raw)
            table = stage / 'peak_qc.tsv'
            table.write_bytes(qc)
            bed = RemoteFile(remote, 'rerun.bed', verified['rerun.bed'])
            after = verify_metrics(table, bed, self.plan, package)
            index = {'source': scope, 'files': verified, 'after': after}
            if 'downstream' in receipt:
                checked_downstream_counts(receipt['downstream'], after['peak_count'])
                index['downstream'] = receipt['downstream']
            (stage / REMOTE_INDEX).write_text(json.dumps(index, ensure_ascii=False), encoding='utf-8')
            try:
                stage.rename(destination)
            except OSError:
                if not destination.is_dir() or destination.is_symlink():
                    raise
                return registered()
            return after


def receipt_files(receipt, plan, job_id):
    expected = {key: plan[key] for key in ('run_id', 'source_digest', 'package_id', 'target', 'control',
                                          'reference', 'qvalue', 'versions', 'before')}
    if (any(receipt.get(k) != v for k, v in expected.items()) or receipt.get('job_id') != job_id
            or receipt.get('exit_code') != 0):
        raise ValueError('回传作业、输入、版本或参数与确认记录不一致')
    files = receipt.get('files', {})
    expected_files = FILE_TYPES.keys() - {'receipt.json'}
    version = plan.get('downstream_version')
    if version != receipt.get('downstream_version') or (version is None and 'downstream' in receipt):
        raise ValueError('重跑下游回执与确认的任务版本不符')
    if version is not None:
        if version != DOWNSTREAM_VERSION:
            raise ValueError('重跑下游版本暂不支持')
        status = receipt.get('downstream')
        if not isinstance(status, dict) or status.keys() != DOWNSTREAM_TABLES.keys():
            raise ValueError('重跑下游回执缺少注释或 Motif 状态')
        for kind, item in status.items():
            expected_files.add(kind + '.log')
            if not isinstance(item, dict) or item.get('status') not in ('ready', 'empty', 'failed'):
                raise ValueError('重跑下游文件状态无效')
            state = item['status']
            if state != 'failed':
                expected_files.add(DOWNSTREAM_TABLES[kind])
                counts = {'rows'} if kind == 'annotation' else {'rows', 'windows'}
                if set(item) != counts | {'status'} or any(
                    type(item[k]) is not int or (item[k] <= 0 if state == 'ready' else item[k] != 0) for k in counts
                ):
                    raise ValueError('重跑下游条目计数无效')
            elif set(item) != {'status'}:
                raise ValueError('重跑下游失败的记录无效')
            if kind == 'motif' and state == 'ready':
                expected_files.add('motif_knownResults.txt')
    if (set(files) != expected_files
            or any(type(row.get('bytes')) is not int or not 0 <= row['bytes'] <= DISPLAY_LIMIT
                   or not re.fullmatch(r'[0-9a-f]{64}', row.get('sha256', '')) for row in files.values())):
        raise ValueError('回传文件清单无效')
    return files


def checked_downstream_counts(status, peaks):
    annotation, motif = status['annotation'], status['motif']
    if (annotation.get('rows', peaks) != peaks or motif.get('windows', 0) > peaks):
        raise ValueError('重跑下游统计与本次峰集不一致')


def check_package(package, plan):
    if package.id != plan['package_id'] or package.supercomputer.get('digest') != plan['source_digest']:
        raise ValueError('回传与当前首包版本不匹配')


def verify_return(folder, plan, job_id, package):
    check_package(package, plan)
    receipt = json.loads((folder / 'receipt.json').read_text())
    files = receipt_files(receipt, plan, job_id)
    for name, row in files.items():
        path = folder / name
        if path.resolve() != path or path.stat().st_size != row['bytes'] or sha256(path) != row['sha256']:
            raise ValueError(f'回传文件校验失败 {name}')
    after = verify_metrics(folder / 'peak_qc.tsv', folder / 'rerun.bed', plan, package)
    if 'downstream' in receipt:
        checked_downstream_counts(receipt['downstream'], after['peak_count'])
    return after


def verify_metrics(table, bed, plan, package):
    sizes = chrom_sizes(package.asset(plan['target'], 'reference.chrom.sizes')[0])
    count, _, _ = peak_bed(bed, sizes)
    with table.open(encoding='utf-8') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if len(rows) != 2 or {row['sample_id'] for row in rows} != {plan['target'], plan['control']}:
        raise ValueError('回传统计缺少匹配的两个样本')
    after = {'qvalue': plan['qvalue'], 'peak_count': count}
    for row in rows:
        role = 'target' if row['sample_id'] == plan['target'] else 'igg'
        total, hits = int(row['effective_fragments']), int(row['fragments_in_peaks'])
        if (row['peak_set'] != 'rerun' or count != int(row['peak_count']) or not 0 <= hits <= total
                or total != plan['before'][role]['fragments'] or total <= 0
                or not math.isclose(hits / total, float(row['frip']), rel_tol=0, abs_tol=1e-9)):
            raise ValueError('回传峰数、有效片段或落峰比例与原始数据不一致')
        after[role] = {'fragments': total, 'frip': hits / total}
    return after


def result_file(root, run, name):
    remote = run['remote_rerun']
    folder = root / OUTPUT / run['id']
    path = folder / name
    plan = remote['plan']
    if path.resolve() != path:
        raise ValueError('超算回传文件路径无效')
    if path.is_file():
        return path
    if not (folder / REMOTE_INDEX).is_file():
        if not remote.get('after') or not remote.get('job_id') or plan['run_id'] != run['id']:
            raise ValueError('超算回传文件不可用')
        try:
            package = ResultPackage(root, plan['package_id'])
        except ValueError as exc:
            raise SSHUnavailable('请连接超算并刷新同步，恢复这条重算记录的首包索引。') from exc
        try:
            job = SlurmRerun(root, plan, ssh_identity=remote.get('ssh_identity', 'legacy'))
            if job.collect(remote['job_id'], package) != remote['after']:
                raise ValueError('超算重算产物与已验收记录不一致')
        except ConnectionUnavailable as exc:
            raise SSHUnavailable(str(exc)) from exc
        if path.is_file():
            return path
    index = read_index(folder / REMOTE_INDEX)
    source = index['source']
    expected = f"{plan['slurm']['directory']}/{run['id']}"
    if (source['directory'] != expected or source.get('folder') or index['after'] != remote['after']
            or source['ssh_identity'] != remote.get('ssh_identity', 'legacy') or name not in index['files']):
        raise ValueError('登记的超算产物与重算记录不一致')
    return RemoteFile(RemoteDirectory.from_record(root, source), name, index['files'][name])


def downstream_result(root, run_id, name=None):
    """Use the same verified file index on the submitting or a freshly synced client."""
    if not re.fullmatch(RUN_ID, run_id):
        raise ValueError('重跑编号无效')
    folder = root / OUTPUT / run_id
    receipt_path = folder / 'receipt.json'
    if receipt_path.resolve() != receipt_path or not receipt_path.is_file() or receipt_path.stat().st_size > 65536:
        raise ValueError('请先同步这次超算重跑的结果')
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    index = read_index(folder / REMOTE_INDEX)
    if receipt['run_id'] != run_id or not index.get('downstream') or receipt.get('downstream') != index['downstream']:
        raise ValueError('这次历史重跑没有新峰注释和 Motif 结果')
    source = index['source']
    package = ResultPackage(root, receipt['package_id'])
    check_package(package, receipt)
    if (source['directory'] != f"{profile(root)['directory']}/{run_id}" or source.get('folder')
            or source['ssh_identity'] != package.supercomputer.get('ssh_identity')
            or package.pair(receipt['target'])['target']['control_id'] != receipt['control']):
        raise ValueError('超算重跑下游索引与原交付不一致')
    remote = RemoteDirectory.from_record(root, source)
    files = receipt_files(receipt, receipt, receipt['job_id'])

    def asset(key):
        info = index['files'].get(key)
        if key not in DOWNSTREAM_FILES or key not in files or not info or any(
                info.get(field) != files[key][field] for field in ('bytes', 'sha256')):
            raise ValueError('这次重跑没有登记此文件')
        return RemoteFile(remote, key, info)

    if name is not None:
        return asset(name), DOWNSTREAM_FILES[name]

    from .downstream_results import DownstreamResults, PREVIEW_LIMIT

    base = f'/api/rerun-downstream/{run_id}'
    raw = {'with_IgG': asset('motif_knownResults.txt')} if 'motif_knownResults.txt' in files else {}
    inspector = DownstreamResults(package, receipt['target'], homer_originals=raw)
    checked_downstream_counts(index['downstream'], index['after']['peak_count'])
    results = []
    for step, kind, label in [('annotation', 'peak_annotation', '新峰注释'),
                              ('motif', 'motif_enrichment', '新峰 Motif 富集')]:
        status = index['downstream'][step]
        row = {'kind': kind, 'label': label, **status, 'log': f'{base}/{step}.log'}
        if status['status'] != 'failed':
            table = DOWNSTREAM_TABLES[step]
            preview = step == 'annotation' and status['rows'] > PREVIEW_LIMIT
            inspected = inspector.table(kind, asset(table), None, limit=PREVIEW_LIMIT if preview else None)
            if inspected['count'] != (PREVIEW_LIMIT if preview else status['rows']):
                raise ValueError(f'{label}表与回执计数不一致')
            row.update(inspected, url=f'{base}/{table}', filename=table)
            if preview:
                row['status'] = 'preview'
            if step == 'motif' and raw:
                row['raw_url'] = f'{base}/motif_knownResults.txt'
        results.append(row)
    return results
