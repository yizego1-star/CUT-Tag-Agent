"""Start registered FASTQ pairs with the established Slurm workflow."""
import csv
import hashlib
import json
import re
import shlex
from pathlib import Path, PurePosixPath

from tools.slurm_fastq_worker import PROCESSING_RECORD, bam_input_name, history_folder_matches

from .result_packages import IDENTIFIER, TABLES, ResultPackage, value
from .supercomputer_files import SSHUnavailable, configured_path, read_config
from .supercomputer_results import (
    FIRST_PASS_RECORD, PAIRING_RECORD, PEAK_SETTING_RECORD, TABLE_LIMIT, SupercomputerResults, confirmed_peak_matches, delivery_checksums,
    delivery_metadata, peak_parameters, read_rows, receive_results,
)
from .supercomputer_rerun import RUN_ID, SlurmRerun, package_profile, profile


PAIRED_BAM = 'paired_bam'
SAMPLE_NAME = r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}'
# A generated <sample>.R1.clean_fastqc.html must also fit a 120-character delivery path component.
NEW_SAMPLE_LIMIT = 120 - len('.R1.clean_fastqc.html')


def configured_samples(root):
    try:
        config = read_config(root)
    except FileNotFoundError:
        return {}, []
    settings = config.get('first_pass') or {}
    if not isinstance(settings, dict):
        raise ValueError('首轮计算配置 first_pass 需要一个 JSON 对象。')
    rows = config.get('samples')
    if rows is None:
        rows = []
        if settings and 'package_id' in settings:
            target = settings['sample_id']
            package = ResultPackage(root, settings['package_id'])
            control = package.pair(target).get('igg', {}).get('sample_id')
            rows.append({'sample_id': target, 'control_id': control, 'reference': settings.get('reference')})
    if not isinstance(rows, list):
        raise ValueError('超算样本配置需要一个 samples 列表')
    ids = set()
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError('超算样本清单中的记录无效')
        sid = row.get('sample_id', '')
        if not isinstance(sid, str) or not re.fullmatch(SAMPLE_NAME, sid) or sid in ids:
            raise ValueError('超算样本编号无效或重复')
        ids.add(sid)
    return settings, rows


PEAK_PROMPT = '请选择这次用窄峰还是宽峰。保存后就可以开始生信处理。'
LEGACY_PEAK_BLOCK = re.compile(r'(?:实验表登记为 [^。\n]{1,160}。)?请核定本次找峰用宽峰还是窄峰，再提交首算。')


def peak_option(settings, row, saved=None):
    reason = row.get('start_block') or ''
    explicit = row.get('required_setting')
    if (reason and not LEGACY_PEAK_BLOCK.fullmatch(reason)
            or explicit not in (None, 'peak_mode') or not reason and not explicit):
        return None
    merged = {**settings, **row}
    basis = hashlib.sha256(json.dumps(merged, sort_keys=True).encode()).hexdigest()
    mode = saved['mode'] if saved and saved.get('basis') == basis and saved.get('mode') in ('broad', 'narrow') else ''
    revision = hashlib.sha256(f'{basis}:{mode}'.encode()).hexdigest() if mode else ''
    return {'basis': basis, 'mode': mode, 'revision': revision}


def sample_plan(root, settings, row, *, target_only=False, saved=None):
    option = peak_option(settings, row, saved)
    if not option and (row.get('start_block') or row.get('required_setting')):
        raise ValueError(row.get('start_block') or '请核对团队登记的首算配置。')
    settings = {**settings, **row}
    target = row['sample_id']
    control = '' if target_only else settings.get('control_id') or ''
    reference = settings.get('reference') or ''
    if not target_only and (not re.fullmatch(SAMPLE_NAME, control) or control == target):
        raise ValueError('待登记已核对的 IgG 对照')
    if not re.fullmatch(IDENTIFIER, reference):
        raise ValueError('待登记参考基因组')
    fields = {}
    for key, prefix in (('data', 'project/'), ('index', 'reference/'), ('gtf', 'reference/')):
        if not settings.get(key):
            raise ValueError('待登记超算 FASTQ、比对索引和注释路径')
        fields[key] = configured_path(settings[key])
        if not fields[key].startswith(('/', prefix)):
            raise ValueError('首轮 FASTQ 或参考超出已配置的输入目录')
    slurm = profile(root)
    if slurm['source_job'] != settings.get('source_job'):
        raise ValueError('首轮计算配置与已核对的作业不一致')
    batch = settings.get('batch') or ''
    if batch and not re.fullmatch(IDENTIFIER, batch):
        raise ValueError('测序批次标识无效')
    plan = {**fields, 'target': target, 'control': control, 'reference': reference, 'batch': batch, 'slurm': slurm,
            'folder': '', 'stage': 'bam' if target_only else 'fastq'}
    if option:
        if not option['mode']:
            raise ValueError(PEAK_PROMPT)
        plan.update(peak_mode=option['mode'], peak_setting_revision=option['revision'])
    return plan


def plan_inputs(root, sample_id=None, stored=None):
    settings, rows = configured_samples(root)
    if sample_id is None and 'package_id' in settings and len(rows) == 1:
        sample_id = rows[0]['sample_id']
    row = next((row for row in rows if row['sample_id'] == sample_id), None)
    if row:
        saved = stored(sample_id) if stored and peak_option(settings, row) else None
        plan = sample_plan(root, settings, row, saved=saved)
        if read_config(root).get('publish_delivery') is True:
            plan['publish_delivery'] = True
        return plan


def sample_input(root, settings, row, saved=None):
    item = {'sample_id': row['sample_id'], 'control_id': row.get('control_id') or settings.get('control_id'),
            'batch': row.get('batch') or settings.get('batch') or '',
            'reference': row.get('reference') or settings.get('reference'), 'can_start': False}
    option = peak_option(settings, row, saved)
    # A missing default control only blocks the legacy fixed pair, not explicit registration.
    item['can_configure'] = bool(option or not (row.get('start_block') or row.get('required_setting')))
    if option:
        item['peak_setting'] = option
    try:
        sample_plan(root, settings, row, saved=saved)
        item['can_start'] = True
    except ValueError as exc:
        item['issue'] = str(exc)
        if item['can_configure'] and not item['control_id'] and not option:
            item['issue'] = '请选择是否使用匹配 IgG，再核对输入和设置。'
    except (OSError, KeyError, TypeError):
        item['issue'] = '待核对超算计算配置'
    return item


def input_status(root, stored=None):
    settings, rows = configured_samples(root)
    return [sample_input(root, settings, row, stored(row['sample_id']) if stored and peak_option(settings, row) else None)
            for row in rows]


def can_add_igg(package, sample_id):
    source = package.supercomputer
    return bool(
        package.from_supercomputer and package.remote_index and source.get('storage') == 'remote'
        and re.fullmatch(RUN_ID, source.get('first_pass_run', ''))
        and len(package.targets()) == 1 and (sample_id,) in package.samples
        and 'igg' not in package.pair(sample_id)
        and not source.get('processing')
        and {'bam', 'bai', 'fragments'} <= set(package.retained_kinds(sample_id))
    )


def fastq_inventory(remote, samples):
    names = [f'{sample}_{mate}.fq.gz' for sample in samples for mate in (1, 2)]
    files = remote.file_sizes([item for name in names for item in (name, name + '.md5')])
    inputs = {}
    for name in names:
        if not files.get(name) or not 0 < files.get(name + '.md5', 0) <= 1024:
            raise ValueError(f'超算缺少双端输入或校验文件（{name}）')
        recorded = remote.read(name + '.md5', 1024).decode('ascii').strip()
        match = re.fullmatch(r'([a-fA-F0-9]{32})\s+\*?' + re.escape(name), recorded)
        if not match:
            raise ValueError(f'FASTQ 校验文件与输入不匹配（{name}）')
        inputs[name] = {'bytes': files[name], 'md5': match[1].lower()}
    return inputs


def paired_fastq_inventory(root, plan):
    remote = SupercomputerResults(root)
    reads = {}
    locations = [(plan['target'], plan['data'])]
    if plan['control']:
        locations.append((plan['control'], plan['control_data']))
    for sample, directory in locations:
        remote.directory = directory
        remote.read_only('test "$PWD" = ' + shlex.quote(directory), timeout=15,
                         error='请输入已核对的超算实际数据目录。')
        reads.update(fastq_inventory(remote, (sample,)))
    return reads


def control_batch_name(directory, data, batch):
    if directory == data:
        return batch
    match = re.match(r'E[0-9]+(?=-|$)', directory.relative_to(data.parent).parts[0])
    return match[0] if match else 'unregistered'


def paired_bam_plan(package, sample_id, control, directory):
    if not can_add_igg(package, sample_id):
        raise ValueError('请打开一份有原始比对记录的无 IgG 交付。')
    if not re.fullmatch(SAMPLE_NAME, control) or control == sample_id:
        raise ValueError('请填写实际的 IgG 测序名。')
    directory = PurePosixPath(configured_path(directory))
    root = package.root
    source = SupercomputerResults(root)
    if not source.connected():
        raise ValueError('请先连接超算，再核对 IgG 文件。')
    slurm = package_profile(package)
    target = package.pair(sample_id)['target']
    first_pass = package.supercomputer['first_pass_run']
    job = f"{slurm['directory']}/{first_pass}"
    source.directory = job + '/results'
    tables = delivery_metadata(source)
    original_digest = hashlib.sha256(b'\0'.join(tables.values())).hexdigest()
    if original_digest != package.supercomputer['digest']:
        raise ValueError('目标交付版本已变化，请先刷新同步。')
    provenance_path = 'provenance/bam_input.json'
    provenance_bytes = source.read(provenance_path, 65536)
    checksums = delivery_checksums(tables['SHA256SUMS'])
    if hashlib.sha256(provenance_bytes).hexdigest() != checksums.get(provenance_path):
        raise ValueError('目标历史比对来源未通过校验。')
    provenance = json.loads(provenance_bytes)
    source.directory = job
    previous = json.loads(source.read('plan.json', 65536))
    expected = {'run_id': first_pass, 'target': sample_id, 'control': '', 'stage': 'bam',
                'reference': target['reference'], 'batch': value(target, 'batch')}
    if any(previous.get(key) != expected[key] for key in expected):
        raise ValueError('原始交付没有与当前样本版本相符的历史比对任务。')
    history = PurePosixPath(configured_path(previous['bam_history']))
    bam_kind = previous.get('bam_kind', 'sorted')
    old_bam = bam_input_name(sample_id, bam_kind)
    if (not history.is_absolute() or history.name != sample_id or not history_folder_matches(history.parent.name)
            or provenance['source_bam'] != str(history / old_bam)
            or type(provenance['bytes']) is not int or provenance['bytes'] < 1
            or previous['bam_bytes'] != provenance['bytes']
            or provenance['source_batch'] != expected['batch'] or provenance['reference'] != expected['reference']):
        raise ValueError('历史比对文件与原交付批次不一致。')
    project = history.parent.parent
    data = PurePosixPath(configured_path(previous['data']))
    if not data.is_absolute():
        if data.parts[0] != 'project' or tuple(project.parts[-len(data.parent.parts):]) != data.parent.parts:
            raise ValueError('目标 FASTQ 路径与原交付的测序项目不一致。')
        data = project / data.name
    if data.parent != project or project not in directory.parents:
        raise ValueError('请填写这批样本所属超算项目下的 IgG 数据目录。')
    settings = read_config(root).get('first_pass')
    if not isinstance(settings, dict) or settings.get('reference') != expected['reference']:
        raise ValueError('团队首算参考与目标交付的参考基因组不一致。')
    plan = sample_plan(root, settings, {
        'sample_id': sample_id, 'control_id': control, 'data': str(data),
        'batch': expected['batch'], 'reference': expected['reference'],
    })
    source.directory = str(history)
    if source.file_sizes([old_bam]).get(old_bam) != provenance['bytes']:
        raise ValueError('无法读取已核对的历史比对文件，或文件大小已经变化。')
    plan.update(stage=PAIRED_BAM, control_data=str(directory), control_batch=control_batch_name(directory, data, plan['batch']),
                bam_history=str(history), bam_bytes=provenance['bytes'],
                paired_source=package.id, paired_source_digest=original_digest)
    if 'bam_kind' in previous:
        plan.update(bam_kind=bam_kind, history_files=previous['history_files'], fastp_sha256=previous['fastp_sha256'])
    plan['reads'] = paired_fastq_inventory(root, plan)
    plan['pairing_id'] = hashlib.sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest()
    return plan


def expected_delivery(plan):
    return tuple(plan[key] for key in ('target', 'control', 'reference'))


def find_existing_delivery(root, remote, plan):
    failures = []
    for name, source in remote.completed_packages():
        try:
            samples = read_rows(source.read('samples.tsv', 256 * 1024), ('sample_id', 'role'), 'samples.tsv')
            target = next((row for row in samples if row['role'].lower() == 'target' and row['sample_id'] == plan['target']), None)
            if not target:
                continue
            if plan.get('registration_id'):
                record = FIRST_PASS_RECORD
                if source.file_sizes([record]):
                    content = source.read(record, 65536)
                    checksums = delivery_checksums(source.read('SHA256SUMS', TABLE_LIMIT))
                    if hashlib.sha256(content).hexdigest() != checksums.get(record):
                        raise ValueError('首算登记记录未通过校验。')
                    if json.loads(content).get('registration_id') == plan['registration_id']:
                        return receive_results(root, source, complete=True, expected=expected_delivery(plan),
                                               registration_id=plan['registration_id'],
                                               peak_plan=plan if 'peak_mode' in plan else None)
                if not plan.get('version_of'):
                    failures.append('已有同名原始交付，请刷新同步后从样本页核对')
                continue
            if plan.get('peak_mode'):
                if ((target.get('igg_sample_id'), target.get('reference_id'), target.get('batch')) !=
                        (plan['control'], plan['reference'], plan['batch'])):
                    continue
                if source.file_sizes([PEAK_SETTING_RECORD]):
                    raw = source.read(PEAK_SETTING_RECORD, 65536)
                    checksums = delivery_checksums(source.read('SHA256SUMS', TABLE_LIMIT))
                    if hashlib.sha256(raw).hexdigest() != checksums.get(PEAK_SETTING_RECORD):
                        raise ValueError('已有交付的首算设置记录未通过校验。')
                    if json.loads(raw).get('peak_setting_revision') != plan['peak_setting_revision']:
                        continue
                    return receive_results(root, source, complete=True, expected=expected_delivery(plan), peak_plan=plan)
                if any(not confirmed_peak_matches(peak_parameters(source, k), plan['peak_mode']) for k in ('without_IgG', 'with_IgG')):
                    continue
            if plan.get('pairing_id'):
                if ((target.get('igg_sample_id'), target.get('reference_id'), target.get('batch'))
                        != (plan['control'], plan['reference'], plan['batch']) or not source.file_sizes([PAIRING_RECORD])):
                    continue
                pairing = source.read(PAIRING_RECORD, 65536)
                if json.loads(pairing).get('pairing_id') != plan['pairing_id']:
                    continue
                checksums = delivery_checksums(source.read('SHA256SUMS', TABLE_LIMIT))
                if hashlib.sha256(pairing).hexdigest() != checksums.get(PAIRING_RECORD):
                    raise ValueError('配对记录未通过交付校验。')
            return receive_results(root, source, complete=True, expected=expected_delivery(plan))
        except SSHUnavailable:
            raise
        except (OSError, ValueError, KeyError, csv.Error) as exc:
            failures.append(f'{name}（{exc}）')
    if failures:
        raise ValueError('有交付无法核对，请先刷新同步并检查目录：' + '、'.join(failures[:3]))
    return None


class FirstPassResults(SupercomputerResults):
    """Use the ordinary result validator for the completed isolated package."""

    def __init__(self, root, run_id, checksums):
        super().__init__(root)
        if not re.fullmatch(RUN_ID, run_id):
            raise ValueError('首轮作业编号无效')
        self.directory = f"{profile(root)['directory']}/{run_id}/results"
        self.first_pass_run = run_id
        self.checksums = checksums

    def read(self, name, limit, *, prefix_only=False):
        data = super().read(name, limit, prefix_only=prefix_only)
        if name in self.checksums and hashlib.sha256(data).hexdigest() != self.checksums[name]:
            raise ValueError(f'回传的首轮清单与 Slurm 回执不一致 {name}')
        return data


class FastqJob(SlurmRerun):
    def check_inputs(self):
        if self.plan.get('reads') is not None:
            if paired_fastq_inventory(self.root, self.plan) != self.plan['reads']:
                raise ValueError('FASTQ 或校验文件已改变，请重新核对后提交。')
            return
        remote = SupercomputerResults(self.root)
        remote.directory = self.plan['data']
        fastq_inventory(remote, (sid for sid in (self.plan['target'], self.plan['control']) if sid))

    def submit(self):
        worker = Path(__file__).resolve().parents[1] / 'tools/slurm_fastq_worker.py'
        return self.submit_worker(worker.read_bytes())

    def phase(self, job_id):
        raw = self.in_job('if [[ -s progress.json ]]; then head -c 4096 progress.json; fi', job_id)
        return json.loads(raw).get('phase', '') if raw else ''

    def collect(self, job_id):
        receipt = json.loads(self.in_job('[[ -f receipt.json && ! -L receipt.json ]]; head -c 65536 receipt.json', job_id))
        expected = {name: self.plan[name] for name in ('run_id', 'target', 'control', 'reference')}
        expected.update(job_id=job_id, exit_code=0, source_job=self.plan['slurm']['source_job'])
        if self.plan.get('pairing_id'):
            expected['pairing_id'] = self.plan['pairing_id']
        if self.plan.get('registration_id'):
            expected['registration_id'] = self.plan['registration_id']
        if 'peak_mode' in self.plan:
            expected.update(peak_mode=self.plan['peak_mode'], peak_setting_revision=self.plan['peak_setting_revision'])
        checksums = receipt.get('metadata_sha256', {})
        if (any(receipt.get(key) != value for key, value in expected.items())
                or set(checksums) != set(TABLES) | {'SHA256SUMS'}
                or any(not re.fullmatch('[0-9a-f]{64}', checksum) for checksum in checksums.values())):
            raise ValueError('首轮回执的输入、作业或校验值不一致')
        if self.plan.get('publish_delivery'):
            receipt['publication'] = self.check_publication(job_id)
        remote = FirstPassResults(self.root, self.plan['run_id'], checksums)
        if 'duplicate_mode' in self.plan:
            proof = remote.read(PROCESSING_RECORD, 65536)
            if hashlib.sha256(proof).hexdigest() != receipt.get('processing_sha256'):
                raise ValueError('宿主重复处理和轨道缩放记录与 Slurm 回执不一致。')
        result = receive_results(self.root, remote, complete=True, expected=expected_delivery(self.plan),
                                 registration_id=self.plan.get('registration_id'), peak_plan=self.plan if 'peak_mode' in self.plan else None)
        return {**result, 'receipt': receipt}
