"""Start registered FASTQ pairs with the established Slurm workflow."""
import csv
import hashlib
import json
import re
from pathlib import Path

from .result_packages import IDENTIFIER, TABLES, ResultPackage
from .supercomputer_files import SSHUnavailable, configured_path, read_config
from .supercomputer_results import SupercomputerResults, read_rows, receive_results
from .supercomputer_rerun import RUN_ID, SlurmRerun, profile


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
        if not isinstance(sid, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', sid) or sid in ids:
            raise ValueError('超算样本编号无效或重复')
        ids.add(sid)
    return settings, rows


def sample_plan(root, settings, row):
    if row.get('start_block'):
        raise ValueError(row['start_block'])
    settings = {**settings, **row}
    target, control = row['sample_id'], settings.get('control_id') or ''
    reference = settings.get('reference') or ''
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,107}', control) or control == target:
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
    return {**fields, 'target': target, 'control': control, 'reference': reference, 'batch': batch, 'slurm': slurm,
            'folder': '', 'stage': 'fastq'}


def plan_inputs(root, sample_id=None):
    settings, rows = configured_samples(root)
    if sample_id is None and 'package_id' in settings and len(rows) == 1:
        sample_id = rows[0]['sample_id']
    row = next((row for row in rows if row['sample_id'] == sample_id), None)
    return sample_plan(root, settings, row) if row else None


def input_status(root):
    settings, rows = configured_samples(root)
    result = []
    for row in rows:
        item = {'sample_id': row['sample_id'], 'control_id': row.get('control_id') or settings.get('control_id'),
                'reference': row.get('reference') or settings.get('reference'), 'can_start': False}
        try:
            sample_plan(root, settings, row)
            item['can_start'] = True
        except ValueError as exc:
            item['issue'] = str(exc)
        except (OSError, KeyError, TypeError):
            item['issue'] = '待核对超算计算配置'
        result.append(item)
    return result


def expected_delivery(plan):
    return tuple(plan[key] for key in ('target', 'control', 'reference'))


def find_existing_delivery(root, remote, plan):
    failures = []
    for name, source in remote.completed_packages():
        try:
            samples = read_rows(source.read('samples.tsv', 256 * 1024), ('sample_id', 'role'), 'samples.tsv')
            if any(row['role'].lower() == 'target' and row['sample_id'] == plan['target'] for row in samples):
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
        remote = SupercomputerResults(self.root)
        remote.directory = self.plan['data']
        names = [f'{sid}_{mate}.fq.gz' for sid in (self.plan['target'], self.plan['control']) if sid for mate in (1, 2)]
        files = remote.file_sizes([item for name in names for item in (name, name + '.md5')])
        for name in names:
            if not files.get(name) or not 0 < files.get(name + '.md5', 0) <= 1024:
                raise ValueError(f'超算缺少双端输入或校验文件（{name}）')
            recorded = remote.read(name + '.md5', 1024).decode('ascii').strip()
            if not re.fullmatch(r'[a-fA-F0-9]{32}\s+\*?' + re.escape(name), recorded):
                raise ValueError(f'FASTQ 校验文件与输入不匹配（{name}）')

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
        checksums = receipt.get('metadata_sha256', {})
        if (any(receipt.get(key) != value for key, value in expected.items())
                or set(checksums) != set(TABLES) | {'SHA256SUMS'}
                or any(not re.fullmatch('[0-9a-f]{64}', checksum) for checksum in checksums.values())):
            raise ValueError('首轮回执的输入、作业或校验值不一致')
        remote = FirstPassResults(self.root, self.plan['run_id'], checksums)
        result = receive_results(self.root, remote, complete=True, expected=expected_delivery(self.plan))
        return {**result, 'receipt': receipt}
