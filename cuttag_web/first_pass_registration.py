"""Verify a sample's selected first-pass inputs without writing to the cluster."""
import hashlib
import json
import re
import shlex
from pathlib import PurePosixPath

from tools.slurm_fastq_worker import bam_input_name, fastp_source, history_folder_matches, processing_revision
from . import sample_library, supercomputer_fastq as fastq
from .result_packages import ResultPackage, package_ids
from .supercomputer_files import configured_path, read_config
from .supercomputer_results import SupercomputerResults


def checked_directory(remote, directory):
    remote.directory = str(directory)
    remote.read_only('test "$PWD" = ' + shlex.quote(str(directory)), timeout=15,
                     error='目录无法读取或指向了别处，请核对超算上的实际目录。')


def project_directory(remote, settings, history):
    if not settings.get('data') and history and history.is_absolute() and history_folder_matches(history.parent.name):
        return history.parent.parent
    base = PurePosixPath(configured_path(settings.get('data'))).parent
    if base.is_absolute():
        return base
    if base.parts and base.parts[0] == 'project':
        if history and history.parent.parent.parts[-len(base.parts):] == base.parts:
            return history.parent.parent
        remote.directory = str(base)
        path = remote.read_only('pwd -P', timeout=15, error='无法读取团队登记的测序项目目录。')
        resolved = PurePosixPath(configured_path(path.decode().strip()))
        if resolved.is_absolute():
            return resolved
    raise ValueError('请核对团队配置中的测序项目目录。')


def belongs_to_batch(directory, batch):
    return directory.name == batch or directory.name.startswith(batch + '-')


def target_directory(remote, project, batch, specified):
    if specified:
        data = PurePosixPath(configured_path(specified))
    else:
        checked_directory(remote, project)
        listing = remote.read_only(
            "find -P . -mindepth 1 -maxdepth 1 -type d \\( -name " + shlex.quote(batch)
            + ' -o -name ' + shlex.quote(batch + '-*') + " \\) -printf '%f\\n'",
            timeout=20, error='无法列出本批测序的目录，请在窗口填入目标 FASTQ 目录。')
        matches = [PurePosixPath(configured_path(name)) for name in listing.decode().splitlines()]
        if len(matches) != 1 or len(matches[0].parts) != 1:
            raise ValueError('未找到唯一的目标测序目录，请在窗口填入本批目标 FASTQ 所在目录。')
        data = project / matches[0]
    if data.parent != project or (re.fullmatch(r'E\d+', batch) and not belongs_to_batch(data, batch)):
        raise ValueError('目标 FASTQ 目录与样本登记的项目或测序批次不一致。')
    return data


def bam_inputs(remote, project, sample, batch, history, registered_size, target_data):
    if (not history or history.parent.parent != project or history.name != sample
            or not history_folder_matches(history.parent.name)):
        raise ValueError('请填写本项目内以目标测序名命名的历史比对目录，其中应有 bam、qc 和 clean。')
    checked_directory(remote, history)
    sorted_bam, filtered_bam = (bam_input_name(sample, kind) for kind in ('sorted', 'filtered'))
    reports = ('qc/fastp.json', 'qc/fastp.html', 'qc/fastp.log')
    clean = [[f'clean/{sample}.R{mate}{ending}.fq.gz' for ending in ('.clean', '')] for mate in (1, 2)]
    sizes = remote.file_sizes([sorted_bam, filtered_bam, *reports, *clean[0], *clean[1]])
    if registered_size is not None and filtered_bam in sizes and sizes[filtered_bam] != registered_size:
        raise ValueError('历史 BAM 与团队登记的样本版本不一致，请核对历史比对目录。')
    kind = 'sorted' if sizes.get(sorted_bam) else 'filtered'
    bam = bam_input_name(sample, kind)
    selected = [bam, *reports]
    if registered_size is not None and filtered_bam in sizes:
        selected.append(filtered_bam)
    for names in clean:
        selected.append(next((name for name in names if sizes.get(name)), names[0]))
    missing = [name for name in selected if not sizes.get(name)]
    if missing:
        raise ValueError('单样本首算缺少历史文件：' + '、'.join(missing))
    report = remote.read('qc/fastp.json', 2 * 1024 * 1024)
    parsed = json.loads(report)
    original = fastp_source(parsed, sample)
    summary = parsed.get('summary', {})
    total = summary.get('before_filtering', {}).get('total_reads')
    if not summary.get('fastp_version') or type(total) is not int or total < 2:
        raise ValueError('历史 fastp 记录缺少版本或原始双端读段数，请核对这份质控报告。')
    data = target_directory(remote, project, batch, target_data or str(original))
    if data != original:
        raise ValueError('选择的目标 FASTQ 与历史 BAM 的 fastp 记录来自不同测序交付。')
    return data, dict(bam_history=str(history), bam_kind=kind, bam_bytes=sizes[bam],
                      history_files={name: sizes[name] for name in selected},
                      fastp_sha256=hashlib.sha256(report).hexdigest())


def _approved_recipe(fields, mode):
    """Older clients use their registered fixed recipe. The new form confirms all choices."""
    if 'options' not in fields:
        return {}, 'fastq' if mode == 'paired' else 'bam'
    options = fields.pop('options')
    if (not isinstance(options, dict)
            or set(options) != {'source', 'peak_mode', 'duplicate_mode', 'normalization', 'spikein_fragments'}
            or options['source'] not in ('fastq', 'bam')):
        raise ValueError('请核对输入方式、重复片段处理、覆盖轨道和峰型。')
    result = dict(options)
    source = result.pop('source')
    return result, source


def checked_control(root, control, sample, sheet, configured, config):
    if not re.fullmatch(fastq.SAMPLE_NAME, control) or control.casefold() == sample.casefold():
        raise ValueError('请核实配对 IgG 的测序名，不能使用目标样本编号。')
    sources = [*configured, *config.get('differential', {}).get('samples', [])]
    targets = {r['sample_id'].casefold() for r in sources}
    targets.update(sid.casefold() for sid, row in sheet.items() if row.get('role') != 'igg')
    for pid in package_ids(root):
        package = ResultPackage(root, pid)
        targets.update(row['sample_id'].casefold() for row in package.targets())
    if control.casefold() in targets or any(sid != control and sid.casefold() == control.casefold() for sid in sheet):
        raise ValueError('请核实配对 IgG 的测序名，不能使用目标样本编号。')


def version_available(package, sample):
    if not package.remote_index or not package.from_supercomputer or len(package.targets()) != 1:
        return False
    try:
        settings, configured = fastq.configured_samples(package.root)
        preset = next((row for row in configured if row['sample_id'] == sample), {})
        if (preset.get('start_block') or preset.get('required_setting')) and not fastq.peak_option(settings, preset):
            return False
        sheet = sample_library.catalog(package.root).get('samples', {})
        history = read_config(package.root).get('differential', {}).get('samples', [])
        profile = sheet.get(sample) or next((row for row in history if row['sample_id'] == sample), {})
        target = package.pair(sample)['target']
        settings = {**settings, **preset}
        return bool((profile or preset) and profile.get('role', 'target') == 'target'
                    and target.get('batch') == profile.get('batch', settings.get('batch'))
                    and target['reference'] == settings.get('reference') == 'hg38_noalt'
                    and fastq.package_profile(package) == fastq.profile(package.root))
    except (AttributeError, OSError, ValueError, TypeError, KeyError):
        return False


def checked_plan(root, sample, fields):
    fields = dict(fields)
    mode = fields.get('mode')
    options, source = _approved_recipe(fields, mode)
    version = fields.pop('version_of', '')
    required = {'mode', 'data'}
    if mode == 'paired':
        required.update(('control_id', 'directory'))
    if source == 'bam':
        required.add('history')
    if (mode not in ('paired', 'single') or set(fields) != required
            or not all(isinstance(v, str) and len(v) <= 1024 for v in fields.values())
            or not isinstance(version, str) or version and not options):
        raise ValueError('请选择是否有匹配 IgG，并填写相应的输入。')
    sheet = sample_library.catalog(root).get('samples', {})
    config = read_config(root)
    settings, configured = fastq.configured_samples(root)
    preset = next((r for r in configured if r['sample_id'] == sample), {})
    if preset:
        if not options:
            raise ValueError('此样本已有首算设置，请回到样本页查看。')
        if (preset.get('start_block') or preset.get('required_setting')) and not fastq.peak_option(settings, preset):
            raise ValueError(preset.get('start_block') or '待核对团队登记的首算设置。')
        settings = {**settings, **preset}
    record = next((r for r in config.get('differential', {}).get('samples', []) if r['sample_id'] == sample), {})
    row = sheet.get(sample) or record or (settings if preset else {})
    if not re.fullmatch(fastq.SAMPLE_NAME, sample) or not row or row.get('role', 'target') != 'target':
        raise ValueError('请选择样本库中待登记首算的目标样本。')
    batch = row.get('batch', '')
    if (not re.fullmatch(fastq.IDENTIFIER, batch) or (record and record['batch'] != batch)
            or preset and settings.get('batch') != batch):
        raise ValueError('样本登记批次与历史比对记录不一致，请先核对。')
    if settings.get('reference') != 'hg38_noalt':
        raise ValueError('请核对团队首算的 hg38_noalt 参考设置。')
    extra = {}
    if version:
        package = ResultPackage(root, version)
        target = package.pair(sample)['target']
        if (not version_available(package, sample) or target.get('batch') != batch
                or target['reference'] != settings['reference']):
            raise ValueError('原交付与当前测序名、批次、参考或超算配置不匹配。')
        extra.update(version_of=version, version_digest=package.supercomputer['digest'])
    control = fields.get('control_id', '').strip()
    if mode == 'paired':
        checked_control(root, control, sample, sheet, configured, config)
    stage = fastq.PAIRED_BAM if source == 'bam' and control else source
    if options:
        if max(len(sample), len(control)) > fastq.NEW_SAMPLE_LIMIT:
            raise ValueError(f'测序名最长为 {fastq.NEW_SAMPLE_LIMIT} 位，以便写入质控文件名。')
        extra.update(options)
        extra['peak_setting_revision'] = processing_revision(dict(
            options, target=sample, control=control, batch=batch, reference=settings['reference'], stage=stage))
    remote = SupercomputerResults(root)
    if not remote.connected():
        raise ValueError('请先连接超算，再核对首算文件。')
    history = PurePosixPath(configured_path(record['history'])) if record else None
    project = project_directory(remote, settings, history)
    data_field = fields['data'].strip() or (row.get('data_directory', '') if options else '')
    if preset and not data_field and settings.get('data'):
        registered = PurePosixPath(configured_path(settings['data']))
        data_field = str(registered if registered.is_absolute() else project / registered.name)
    if source == 'bam':
        supplied = fields['history'].strip()
        if supplied:
            selected = PurePosixPath(configured_path(supplied))
            if history is not None and history != selected:
                raise ValueError('所填历史目录与此样本已登记的位置不一致。')
            history = selected
        data, existing = bam_inputs(remote, project, sample, batch, history, record.get('bam_bytes'), data_field)
        extra.update(existing)
    else:
        data = target_directory(remote, project, batch, data_field)
    if mode == 'paired':
        location = fields['directory'].strip()
        if not location and options:
            location = sheet.get(control, {}).get('data_directory', '') or str(data)
        directory = PurePosixPath(configured_path(location))
        if project not in directory.parents:
            raise ValueError('IgG 的 FASTQ 目录须在这批样本所属的超算项目内。')
        control_batch = fastq.control_batch_name(directory, data, batch)
        registered = sheet.get(control, {}).get('batch', '')
        if registered and registered != control_batch and control_batch != 'unregistered':
            raise ValueError('IgG 目录与该对照的登记批次不匹配。')
        extra.update(control_data=str(directory), control_batch=registered or control_batch)
    plan = fastq.sample_plan(root, settings, dict(sample_id=sample, control_id=control, data=str(data), batch=batch),
                             target_only=not control)
    plan.update(extra, stage=stage, publish_delivery=config.get('publish_delivery') is True)
    plan['reads'] = fastq.paired_fastq_inventory(root, plan)
    approval = plan
    if options:
        # A changed target, antibody, or pairing proposal must be reviewed again.
        # No additional experiment fields are sent to the worker.
        approval = [plan, sheet.get(sample, {}), sheet.get(control, {})]
    plan['registration_id'] = hashlib.sha256(json.dumps(approval, sort_keys=True).encode()).hexdigest()
    return plan
