"""Preview and apply small sample sheets without changing any analysis input or result."""
import base64
import binascii
import csv
import hashlib
import io
import json
import re
import zipfile
import zlib
from pathlib import PurePosixPath
from xml.etree import ElementTree as ET

from . import sample_library, supercomputer_fastq
from .sample_context import write_private
from .supercomputer_files import IDENTIFIER, configured_path

MAX_FILE = 1024 * 1024
MAX_ROWS = 1000
COLUMNS = {
    'sample_id': '测序样本名', 'batch': '测序批次', 'role': '角色', 'target': '靶点', 'alias': '实验编号',
    'cell_type': '细胞或组织来源', 'condition': '处理条件', 'antibody': '抗体', 'group': '实验分组',
    'biological_replicate': '独立来源编号', 'control_id': '拟配对IgG', 'data_directory': 'FASTQ目录',
}
HEADERS = {**{v: k for k, v in COLUMNS.items()}, **{k: k for k in COLUMNS},
           '测序名': 'sample_id', '样本名': 'sample_id', '样本编号': 'sample_id', '批次': 'batch',
           '实验批次': 'batch', '组别': 'group', '分组': 'group', '细胞来源': 'cell_type', '细胞系': 'cell_type',
           '独立来源': 'biological_replicate', '实验条件': 'condition', 'IgG': 'control_id',
           'igg_sample_id': 'control_id', 'IgG对照': 'control_id'}
ROLES = {'target': 'target', '目标': 'target', '目标样本': 'target', 'igg': 'igg', '对照': 'igg', 'igg对照': 'igg'}


def _xml(book, name):
    info = book.getinfo(name)
    if info.file_size > 4 * MAX_FILE:
        raise ValueError('表格内容过大，请仅保留样本表后重试。')
    with book.open(info) as stream:
        raw = stream.read(4 * MAX_FILE + 1)
    if len(raw) != info.file_size:
        raise ValueError('表格大小与文件目录不符。')
    if b'<!' in raw or b'\x00' in raw:
        raise ValueError('请另存为标准 Excel 或 CSV 文件。')
    return ET.fromstring(raw)


def xlsx_rows(data):
    """Read values only from the first sheet. No formula evaluation, external links or extraction."""
    def strings(node):
        return ''.join(t.text or '' for t in node.findall('.//{*}t'))

    try:
        with zipfile.ZipFile(io.BytesIO(data)) as book:
            names = book.namelist()
            if len(names) != len(set(names)) or len(names) > 2000:
                raise ValueError('Excel 内有重复或过多条目，请另存为单张样本表。')
            sheet = _xml(book, 'xl/workbook.xml').find('./{*}sheets/{*}sheet')
            if sheet is None:
                raise ValueError('Excel 中没有工作表。')
            rel_id = next(v for k, v in sheet.attrib.items() if k.endswith('}id'))
            rels = _xml(book, 'xl/_rels/workbook.xml.rels')
            link = next(r for r in rels if r.get('Id') == rel_id and r.get('TargetMode') != 'External')
            target = link.attrib['Target']
            path = target[1:] if target.startswith('/') else 'xl/' + target
            if not re.fullmatch(r'xl/worksheets/[A-Za-z0-9_.-]+\.xml', path):
                raise ValueError('无法识别 Excel 的首个工作表。')
            shared = []
            if 'xl/sharedStrings.xml' in book.namelist():
                shared = [strings(si) for si in _xml(book, 'xl/sharedStrings.xml').findall('./{*}si')]
            root = _xml(book, path)
            for row in root.findall('./{*}sheetData/{*}row'):
                values = []
                for cell in row.findall('./{*}c'):
                    if cell.find('{*}f') is not None:
                        raise ValueError('样本表包含公式。请粘贴为值后重试。')
                    typ, text = cell.get('t'), cell.findtext('{*}v', '')
                    if typ == 'inlineStr':
                        text = strings(cell)
                    elif typ == 's':
                        if not text.isdecimal() or int(text) >= len(shared):
                            raise ValueError('Excel 文本索引无效。')
                        text = shared[int(text)]
                    if not text:
                        continue
                    if typ in ('b', 'e'):
                        raise ValueError('请将样本表中的布尔值或错误值改为文本。')
                    match = re.fullmatch(r'([A-Z])\d+', cell.get('r', ''))
                    if not match or ord(match[1]) - 65 < len(values):
                        raise ValueError('请检查样本表的列顺序或多余列。')
                    index = ord(match[1]) - 65
                    values.extend([''] * (index - len(values)))
                    values.append(text)
                yield values
    except (zipfile.BadZipFile, StopIteration, KeyError, ET.ParseError, RuntimeError,
            OSError, EOFError, LookupError, zlib.error) as exc:
        raise ValueError('Excel 文件无法读取，请使用未加密的 .xlsx 或 UTF-8 表格。') from exc


def sheet_rows(source):
    if not isinstance(source, dict) or len(source) != 1:
        raise ValueError('请填写样本或选择一张样本表。')
    if 'sample' in source:
        row = source['sample']
        if not isinstance(row, dict) or set(row) - COLUMNS.keys() or not all(isinstance(v, str) for v in row.values()):
            raise ValueError('单个样本的字段无效。')
        return [(1, {k: v.strip() for k, v in row.items() if v.strip()})]
    if 'file' in source and isinstance(source['file'], str):
        try:
            raw = base64.b64decode(source['file'], validate=True)
        except (ValueError, binascii.Error) as exc:
            raise ValueError('样本文件编码无效。') from exc
    elif 'text' in source and isinstance(source['text'], str):
        raw = source['text'].encode()
    else:
        raise ValueError('请上传 Excel、CSV、TSV 文件或粘贴带表头的样本表。')
    if not 0 < len(raw) <= MAX_FILE:
        raise ValueError('样本表不能为空，最大 1 MB。')
    if raw.startswith(b'PK\x03\x04'):
        rows = xlsx_rows(raw)
    else:
        try:
            text = raw.decode('utf-8-sig')
        except UnicodeDecodeError:
            try:
                text = raw.decode('gb18030')
            except UnicodeDecodeError as exc:
                raise ValueError('请将样本表另存为 UTF-8。') from exc
        text = text.strip('\r\n ')
        delim = '\t' if '\t' in text.partition('\n')[0] else ','
        rows = csv.reader(io.StringIO(text, newline=''), delimiter=delim, strict=True)
    headers, result = [], []
    try:
        for number, row in enumerate(rows, 1):
            if not any(v.strip() for v in row):
                continue
            if not headers:
                while row and not row[-1].strip():
                    row.pop()
                headers = [HEADERS.get(v.strip()) for v in row]
                if None in headers or 'sample_id' not in headers or len(set(headers)) != len(headers):
                    raise ValueError('表头有重复、未知列或缺少测序样本名。请使用模板中的列名。')
                continue
            if any(v.strip() for v in row[len(headers):]):
                raise ValueError(f'第 {number} 行比表头多出内容，请检查分隔符。')
            result.append((number, {k: v.strip() for k, v in zip(headers, row) if v.strip()}))
            if len(result) > MAX_ROWS:
                raise ValueError(f'每次最多导入 {MAX_ROWS} 份样本。')
    except csv.Error as exc:
        raise ValueError('表格分隔符或引号有误。') from exc
    if not result:
        raise ValueError('表头下没有样本。')
    return result


def _known(app):
    rows = sample_library.library(app)['samples']
    known = {row['sampleId']: row for row in rows}
    settings, configured = supercomputer_fastq.configured_samples(app.root)
    for spec in configured:
        source = {**settings, **spec}
        for key, role in (('sample_id', 'target'), ('control_id', 'igg')):
            sid = source.get(key)
            if sid:
                known.setdefault(sid, dict(role=role, profile={'batch': source.get('batch', '')}))
    return known


def _checked_row(fields, previous, known, bound):
    sid = fields.get('sample_id', '')
    if not re.fullmatch(supercomputer_fastq.SAMPLE_NAME, sid) or len(sid) > supercomputer_fastq.NEW_SAMPLE_LIMIT:
        raise ValueError(f'测序样本名须以字母或数字开头，最多 {supercomputer_fastq.NEW_SAMPLE_LIMIT} 位，可含点、短横线、下划线。')
    for key, val in fields.items():
        if not val.isprintable() or len(val) > (1024 if key == 'data_directory' else 160 if key in ('antibody', 'condition') else 120):
            raise ValueError(f'{COLUMNS[key]}过长或有控制字符。')
    changes = {k: v for k, v in fields.items() if k != 'sample_id'}
    role = ROLES.get(fields.get('role', known.get('role', 'target')).casefold())
    if not role or (known and role != known['role']):
        raise ValueError('角色应为目标或 IgG。已登记的目标和对照不能互换。')
    if 'role' in fields or not previous:
        changes['role'] = role
    if previous and role == 'target' and 'role' not in previous:
        changes.pop('role', None)
    if 'control_id' in changes:
        if (role != 'target' or not re.fullmatch(supercomputer_fastq.SAMPLE_NAME, changes['control_id'])
                or len(changes['control_id']) > supercomputer_fastq.NEW_SAMPLE_LIMIT
                or changes['control_id'].casefold() == sid.casefold()):
            raise ValueError('拟配对 IgG 须使用另一份对照的测序名。')
        changes['suggested_control'] = changes.pop('control_id')
    if role == 'igg':
        if fields.get('target', 'igg').lower() != 'igg':
            raise ValueError('IgG 对照的靶点请填 IgG 或留空。')
        changes['target'] = 'IgG'
    if 'data_directory' in changes:
        directory = PurePosixPath(configured_path(changes['data_directory']))
        if not directory.is_absolute():
            raise ValueError('FASTQ 目录请填超算上的绝对路径。')
    profile = known.get('profile', {})
    registered = previous.get('batch') or profile.get('batch')
    batches = {record.get('batch') for record in known.get('originals', []) if record.get('batch')}
    batch = changes.get('batch') or registered or (next(iter(batches)) if len(batches) == 1 else '')
    if not re.fullmatch(IDENTIFIER, batch):
        raise ValueError('请填写测序批次编号，可用字母、数字、点、短横线和下划线。')
    verified = known.get('verification', {})
    if (registered and registered != batch and (not previous.get('supplemental') or bound or
            known.get('history_registered') or verified.get('updated_at') or known.get('controls'))
            or batches and batch not in batches):
        raise ValueError('批次与现有交付或登记不一致。请核对测序名，不能替换已绑定的样本。')
    if not previous:
        changes.update(batch=batch, supplemental=True)
        if not changes.get('target') and profile.get('target'):
            changes['target'] = profile['target']
    if not (changes.get('target') or previous.get('target')):
        raise ValueError('新目标样本需要填写靶点。')
    if registered and registered != batch:
        if not changes.get('data_directory'):
            changes['data_directory'] = ''
        if not changes.get('suggested_control'):
            changes['suggested_control'] = ''
    changed = {k: v for k, v in changes.items() if previous.get(k, '') != v}
    protected = set()
    if 'biological_replicates' in verified.get('confirmed', []):
        protected.update(('group', 'cell_type', 'condition', 'biological_replicate'))
    if 'target_antibody' in verified.get('confirmed', []):
        protected.update(('target', 'antibody'))
    if 'control_design' in verified.get('confirmed', []):
        protected.add('suggested_control')
    if any((key in protected or key in verified.get('values', {})) and
           v != verified.get('values', {}).get(key, previous.get(key)) for key, v in changed.items()):
        raise ValueError('与已保存的人工核对冲突。请先在「核对实验信息」核实或更正。')
    return changed


def import_samples(app, payload, *, apply=False):
    expected = {'source', 'revision', 'confirmed'} if apply else {'source'}
    if not isinstance(payload, dict) or set(payload) != expected or apply and payload['confirmed'] is not True:
        raise ValueError('请先预览变更并确认导入。')
    rows = sheet_rows(payload['source'])
    with app.lock:
        sheet = sample_library.catalog(app.root) or {'id': 'workbench', 'samples': {}}
        known = _known(app)
        names = {sid.casefold(): sid for sid in known}
        bound = {run.get('sample_id') for run in app.runs.values()}
        seen, changes = set(), []
        for line, fields in rows:
            sid = fields.get('sample_id', '')
            key = sid.casefold()
            if key in seen or key in names and names[key] != sid:
                raise ValueError(f'第 {line} 行的测序名重复或与已登记名称仅大小写不同。')
            seen.add(key)
            before = sheet['samples'].get(sid, {})
            try:
                update = _checked_row(fields, before, known.get(sid, {}), sid in bound)
            except ValueError as exc:
                raise ValueError(f'第 {line} 行 · {exc}') from exc
            sheet['samples'][sid] = {**before, **update}
            changes.append(dict(sample_id=sid, action='unchanged' if not update else 'update' if sid in known else 'add',
                                fields=[dict(name=COLUMNS.get(k, '拟配对IgG'), before=before.get(k, ''), after=v)
                                        for k, v in update.items() if k != 'supplemental']))
        roles = {sid: row['role'] for sid, row in known.items()}
        roles.update({sid: row.get('role', 'target') for sid, row in sheet['samples'].items()})
        canonical = {sid.casefold(): sid for sid in roles}
        for sid, row in sheet['samples'].items():
            igg = row.get('suggested_control')
            if igg and igg.casefold() in canonical and roles.get(igg) != 'igg':
                raise ValueError(f"{sid} 的拟配对 IgG 与已登记角色或名称不符。")
        path = app.root / '.local/experiment_catalog.json'
        data = (json.dumps(sheet, ensure_ascii=False, indent=2) + '\n').encode()
        if path.is_symlink() or path.resolve() != path or len(data) > 2 * MAX_FILE:
            raise ValueError('实验目录路径不安全或更新后超过 2 MB。')
        revision = hashlib.sha256(data + json.dumps(changes, sort_keys=True).encode()).hexdigest()
        if apply:
            if payload['revision'] != revision:
                raise ValueError('预览后样本表或登记记录已变化，请重新预览。')
            if any(item['action'] != 'unchanged' for item in changes):
                write_private(path, data)
        return {'revision': revision, 'changes': changes}
