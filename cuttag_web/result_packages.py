"""Read and check local result packages returned by the calculation team."""
import csv
import gzip
import json
import math
import re
import shutil
import struct
import tempfile
from bisect import bisect_right
from collections import defaultdict
from copy import deepcopy
from itertools import accumulate
from pathlib import Path

from . import hospital_pair_review as pair_review
from .delivery_reports import PACKAGE_REPORTS, SAMPLE_REPORTS
from .supercomputer_files import IDENTIFIER, REMOTE_INDEX, RemoteDirectory, RemoteFile, SSHUnavailable, read_index


PACKAGE_HOME = Path('data/result_packages')
TABLES = {
    'samples.tsv': ('sample_id', 'role', 'control_id', 'reference'),
    'run_manifest.tsv': ('sample_id', 'kind', 'path', 'reference', 'scope'),
    'qc.tsv': ('sample_id', 'effective_fragments'),
    'peak_qc.tsv': ('peak_set_id', 'sample_id', 'peak_count', 'overlapping_fragments', 'total_fragments', 'frip'),
}
DISPLAY_FILES = {
    'reference.chrom.sizes': ('reference', 'chrom_sizes', 'text/plain; charset=utf-8'),
    'target.bw': ('target', 'coverage', 'application/octet-stream'),
    'igg.bw': ('igg', 'coverage', 'application/octet-stream'),
    'baseline.bed': ('target', 'baseline_peaks', 'text/tab-separated-values; charset=utf-8'),
    'with-igg.bed': ('target', 'with_igg_peaks', 'text/tab-separated-values; charset=utf-8'),
    'rerun.bed': ('target', 'rerun_peaks', 'text/tab-separated-values; charset=utf-8'),
    'target-tss.png': ('target', 'tss_heatmap', 'image/png'),
    'igg-tss.png': ('igg', 'tss_heatmap', 'image/png'),
}
BASE_PEAK_SETS = (('baseline', 'baseline.bed'), ('comparison', 'with-igg.bed'))


def package_ids(root):
    home = root / PACKAGE_HOME
    if not home.is_dir() or home.resolve() != home:
        return []
    return sorted(path.name for path in home.iterdir()
                  if re.fullmatch(IDENTIFIER, path.name) and path.is_dir() and not path.is_symlink()
                  and any((path / name).is_file() for name in ('samples.tsv', 'run_manifest.tsv')))


def install_demo_package(root):
    """Install the bundled fixture when starting the demo."""
    home = root / PACKAGE_HOME
    destination = home / 'synthetic-demo'
    if home.resolve() != home or destination.is_symlink():
        raise ValueError('演示结果包目录越界')
    if destination.is_dir():
        return
    home.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.demo-', dir=home) as folder:
        staged = Path(folder) / destination.name
        shutil.copytree(root / 'examples' / destination.name, staged)
        staged.rename(destination)


def supercomputer_source(folder):
    path = folder / 'source.json'
    try:
        if path.resolve() != path or path.stat().st_size > 8192:
            return {}
        source = json.loads(path.read_text(encoding='utf-8'))
        digest = source.get('digest') if isinstance(source, dict) and source.get('source') == 'supercomputer' else None
        if isinstance(digest, str) and re.fullmatch(r'[0-9a-f]{64}', digest) and folder.name.endswith('-' + digest[:12]):
            return source
    except (OSError, ValueError):
        pass
    return {}


def value(row, key):
    item = row.get(key, '')
    return '' if item == 'NA' else item


def indexed(rows, *keys):
    result = {}
    for row in rows:
        key = tuple(row[column] for column in keys)
        if key in result:
            raise ValueError(f'{row["_table"]} 第 {row["_line"]} 行的标识重复')
        result[key] = row
    return result


def source(row):
    columns = {
        'samples.tsv': ('sample_id', 'control_id', 'spikein_addition_stage', 'spikein_dose_pg', 'spikein_cells_per_dose', 'input_cells'),
        'run_manifest.tsv': ('sample_id', 'kind', 'scope', 'normalization', 'bin_bp', 'qvalue', 'peak_mode', 'blacklist_applied'),
        'qc.tsv': ('sample_id', 'effective_fragments', 'spikein_fragments'),
        'peak_qc.tsv': TABLES['peak_qc.tsv'],
    }
    return {'table': row['_table'], 'line': row['_line'],
            'values': {key: row[key] for key in columns[row['_table']] if value(row, key)}}


def chrom_sizes(path, *, fasta_index=False):
    if path.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('染色体长度表过大')
    sizes = {}
    with path.open(encoding='utf-8') as stream:
        for line in stream:
            fields = line.split()
            chrom, size = fields[:2] if fasta_index else fields
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', chrom) or chrom in sizes or int(size) <= 0:
                raise ValueError('染色体长度表无效')
            sizes[chrom] = int(size)
    if not sizes:
        raise ValueError('染色体长度表为空')
    return sizes


def bigwig_chroms(path, expected):
    """Read only the chromosome B+ tree, not the coverage or indexes of intervals."""
    # Index layout: https://github.com/ucscGenomeBrowser/kent/blob/master/src/lib/bPlusTree.c
    size = path.stat().st_size
    with path.open('rb') as stream:
        header = stream.read(64)
        magic = 0x888FFC26
        order = '<' if int.from_bytes(header[:4], 'little') == magic else '>'
        if len(header) != 64 or struct.unpack_from(order + 'I', header)[0] != magic:
            raise ValueError('BigWig 文件头无效')
        tree, data, index = struct.unpack_from(order + 'QQQ', header, 8)
        if not 64 <= tree < data < index < size:
            raise ValueError('BigWig 的数据或索引不完整')
        stream.seek(tree)
        signature, block, key_width, value_width, count, _ = struct.unpack(order + 'IIIIQQ', stream.read(32))
        if (signature != 0x78CA8C91 or not 0 < block <= 65536 or not 0 < key_width <= 1024
                or value_width != 8 or not 0 < count <= len(expected)):
            raise ValueError('BigWig 染色体索引无效')
        pending, seen, chroms = [stream.tell()], set(), {}
        while pending:
            offset = pending.pop()
            if offset in seen or not tree + 32 <= offset <= data - 4 or len(seen) > 2 * count:
                raise ValueError('BigWig 染色体索引无效')
            seen.add(offset)
            stream.seek(offset)
            leaf, _, children = struct.unpack(order + 'BBH', stream.read(4))
            if leaf not in (0, 1) or not 0 < children <= min(block, count) or stream.tell() + children * (key_width + 8) > data:
                raise ValueError('BigWig 染色体结点无效')
            for _ in range(children):
                key = stream.read(key_width).split(b'\0', 1)[0]
                raw = stream.read(8)
                if not leaf:
                    pending.append(struct.unpack(order + 'Q', raw)[0])
                    continue
                chrom = key.decode('ascii')
                _, length = struct.unpack(order + 'II', raw)
                if chrom in chroms or expected.get(chrom) != length:
                    raise ValueError('BigWig 染色体名称或长度与参考不一致')
                chroms[chrom] = length
        if len(chroms) != count:
            raise ValueError('BigWig 染色体索引项数不一致')
    return chroms


def bam_header(path, expected):
    # SAM/BAM header only. No alignment records are scanned.
    with gzip.open(path, 'rb') as stream:
        magic, header_length = struct.unpack('<4sI', stream.read(8))
        if magic != b'BAM\1' or header_length > 8 * 1024 * 1024:
            raise ValueError('BAM 文件头无效')
        header = stream.read(header_length).decode('utf-8')
        count, = struct.unpack('<I', stream.read(4))
        if not 0 < count <= len(expected):
            raise ValueError('BAM 参考序列数无效')
        seen = set()
        for _ in range(count):
            width, = struct.unpack('<I', stream.read(4))
            if not 1 < width <= 1024:
                raise ValueError('BAM 参考名称无效')
            name = stream.read(width)
            length, = struct.unpack('<I', stream.read(4))
            chrom = name[:-1].decode('ascii')
            if not name.endswith(b'\0') or chrom in seen or expected.get(chrom) != length:
                raise ValueError('BAM 染色体名称或长度与参考不一致')
            seen.add(chrom)
    return count, header


def indexed_bam_header(bam, bai, expected):
    count, header = bam_header(bam, expected)
    with bai.open('rb') as stream:
        if struct.unpack('<4sI', stream.read(8)) != (b'BAI\1', count):
            raise ValueError('BAI 文件头或参考数与 BAM 不一致')
    return header


def bed_intervals(path, expected):
    with path.open(encoding='utf-8') as stream:
        for line in stream:
            if not line.strip() or line.startswith(('#', 'browser ', 'track ')):
                continue
            chrom, lo, hi = line.split()[:3]
            start, end = int(lo), int(hi)
            if not 0 <= start < end <= expected.get(chrom, 0):
                raise ValueError('峰区间超出交付的参考坐标')
            yield chrom, start, end


def peak_bed(path, expected):
    count, total_width = 0, 0
    locus = None
    for chrom, start, end in bed_intervals(path, expected):
        count += 1
        total_width += end - start
        if locus is None:
            locus = f'{chrom}:{max(1, start - 799)}-{min(expected[chrom], end + 800)}'
    return count, locus, total_width / count if count else None


def peak_examples(before_path, after_path, sizes):
    """Pick real examples from two BEDs. Touching half-open intervals do not overlap."""
    def by_chromosome(path):
        peaks = defaultdict(list)
        for chrom, start, end in bed_intervals(path, sizes):
            peaks[chrom].append((start, end))
        return peaks

    def matches(peaks, other):
        # Prefix maxima also handle nested intervals in an unsorted source BED.
        ends = list(accumulate((end for _, end in other), max))
        for start, end in peaks:
            index = bisect_right(ends, start)
            overlap = other[index] if index < len(other) and other[index][0] < end else None
            yield (start, end), overlap

    before, after = by_chromosome(before_path), by_chromosome(after_path)
    examples = {}
    for chrom in sizes:
        old, new = sorted(before.get(chrom, ())), sorted(after.get(chrom, ()))
        if 'lost' not in examples:
            for peak, overlap in matches(old, new):
                if overlap is None:
                    examples['lost'] = (chrom, *peak)
                    break
        exact = set(old)
        for peak, overlap in matches(new, old):
            if overlap is None:
                kind = 'added'
            elif peak in exact:
                kind = 'same'
            else:
                kind = 'changed'
                # Prefer a boundary change that can be seen at this zoom.
                start, end = peak
                shift = max(abs(start - overlap[0]), abs(end - overlap[1]))
                if shift >= (max(end, overlap[1]) - min(start, overlap[0])) / 5:
                    examples.setdefault('visible_change', (chrom, *peak))
            examples.setdefault(kind, (chrom, *peak))

    if 'visible_change' in examples:
        examples['changed'] = examples['visible_change']
    windows = []
    for kind in ('added', 'lost', 'same', 'changed'):
        if kind in examples:
            chrom, start, end = examples[kind]
            flank = max(200, min(800, end - start))
            locus = f'{chrom}:{max(1, start + 1 - flank)}-{min(sizes[chrom], end + flank)}'
            windows.append({'kind': kind, 'locus': locus})
    return windows


class ResultPackage:
    def __init__(self, root, package_id, *, remote=None):
        self.root = Path(root).resolve()
        if not isinstance(package_id, str) or not re.fullmatch(IDENTIFIER, package_id):
            raise ValueError('结果包编号无效')
        self.id = package_id
        self.folder = self.root / PACKAGE_HOME / package_id
        if self.folder.resolve() != self.folder or not self.folder.is_dir():
            raise ValueError('找不到本地结果包')
        self.supercomputer = supercomputer_source(self.folder)
        self.from_supercomputer = bool(self.supercomputer)
        self.remote_index = (read_index(self.folder / REMOTE_INDEX)
                             if self.supercomputer.get('storage') == 'remote' else {})
        if recorded := self.remote_index.get('source'):
            if recorded.get('digest') != self.supercomputer.get('digest'):
                raise ValueError('超算结果索引与交付版本不一致')
            self.supercomputer = recorded
        self.remote = remote
        self.samples = indexed(self.table('samples.tsv'), 'sample_id')
        for (sample_id,), row in self.samples.items():
            if (not re.fullmatch(IDENTIFIER, sample_id) or not re.fullmatch(IDENTIFIER, row['reference'])
                    or row['role'] not in ('target', 'igg')):
                raise ValueError(f'samples.tsv 第 {row["_line"]} 行的样本、角色或参考无效')
        if not self.targets():
            raise ValueError('samples.tsv 缺少目标样本（role=target）')
        for sample in self.targets():
            self.pair(sample['sample_id'])
        self.manifest = indexed(self.table('run_manifest.tsv'), 'sample_id', 'kind', 'reference')
        references = {entry['reference'] for entry in self.samples.values()}
        for (sample_id, kind, ref), row in self.manifest.items():
            if sample_id and self.samples.get((sample_id,), {}).get('reference') != ref:
                raise ValueError(f'run_manifest.tsv 第 {row["_line"]} 行的样本或参考与样本表不一致')
            if kind == 'chrom_sizes' and (sample_id or ref not in references):
                raise ValueError(f'run_manifest.tsv 第 {row["_line"]} 行的参考长度文件登记无效')
            self.file_path(row)

    def table(self, name, *, optional=False):
        path = self.folder / name
        if path.resolve() != path or path.is_symlink():
            raise ValueError(f'{name} 路径越界')
        if optional and not path.exists():
            return []
        if not path.is_file():
            raise ValueError(f'结果包缺少 {name}')
        if path.stat().st_size > 8 * 1024 * 1024:
            raise ValueError(f'{name} 超出结果包小型汇总表大小')
        try:
            with path.open(encoding='utf-8-sig', newline='') as stream:
                reader = csv.reader(stream, delimiter='\t', strict=True)
                fields = next(reader, [])
                if not set(TABLES[name]) <= set(fields) or len(fields) != len(set(fields)) or any(key.startswith('_') for key in fields):
                    raise ValueError(f'{name} 列名有误，需要 {"、".join(TABLES[name])}')
                rows = []
                previous = reader.line_num
                while True:
                    row = next(reader, None)
                    if row is None:
                        return rows
                    line, previous = previous + 1, reader.line_num
                    if not row:
                        continue
                    if len(row) != len(fields):
                        raise ValueError(f'{name} 第 {line} 行的列数有误')
                    rows.append({**dict(zip(fields, (item.strip() for item in row))), '_table': name, '_line': line})
        except (UnicodeError, csv.Error):
            raise ValueError(f'{name} 需要 UTF-8 编码的 TSV') from None

    def targets(self):
        return [{'sample_id': row['sample_id'], 'control_id': value(row, 'control_id'), 'reference': row['reference']}
                for row in self.samples.values() if row['role'] == 'target']

    def pair(self, sample_id):
        target = self.samples.get((sample_id,))
        if not target or target['role'] != 'target':
            raise ValueError('请选择结果包里的目标样本')
        control_id = value(target, 'control_id')
        if not control_id:
            return {'target': target}
        control = self.samples.get((control_id,))
        if not control or control['role'] != 'igg' or control['reference'] != target['reference']:
            raise ValueError(f'samples.tsv 第 {target["_line"]} 行的匹配 IgG 不存在或参考不一致')
        return {'target': target, 'igg': control}

    def file_path(self, row):
        relative = Path(row['path'])
        where = value(row, 'path_base') or 'package'
        base = {'package': self.folder, 'project': self.root}.get(where)
        if (base is None or not relative.parts or relative.anchor or '..' in relative.parts
                or (where == 'project' and relative.parts[0] not in ('data', 'outputs'))):
            raise ValueError(f'run_manifest.tsv 第 {row["_line"]} 行的文件路径越界')
        path = base / relative
        if not path.is_relative_to(base) or path.resolve() != path or any(part.startswith('.') for part in relative.parts):
            raise ValueError(f'run_manifest.tsv 第 {row["_line"]} 行的文件路径越界')
        return path

    def files(self, sample_id):
        pair = self.pair(sample_id)
        ref = pair['target']['reference']
        roles = {role: sample['sample_id'] for role, sample in pair.items()}
        roles['reference'] = ''
        return {alias: self.manifest[(roles[role], kind, ref)]
                for alias, (role, kind, _) in DISPLAY_FILES.items()
                if role in roles and (roles[role], kind, ref) in self.manifest}

    def asset(self, sample_id, name):
        row = self.files(sample_id).get(name)
        if name in TABLES:
            path, mime = self.folder / name, 'text/tab-separated-values; charset=utf-8'
        elif row:
            path, mime = self.finished_file(row), DISPLAY_FILES[name][2]
        else:
            raise ValueError('该文件未在当前结果包登记')
        if not isinstance(path, RemoteFile) and (path.resolve() != path or not path.is_file()):
            raise ValueError('结果包文件缺失')
        suffix = path.suffix.lower()
        if isinstance(path, RemoteFile) and 'case' in self.remote_index:
            return path, mime
        if name.endswith('.bw'):
            with path.open('rb') as stream:
                magic = stream.read(4)
            if suffix not in ('.bw', '.bigwig') or magic not in (b'\x26\xfc\x8f\x88', b'\x88\x8f\xfc\x26'):
                raise ValueError('登记的 BigWig 文件格式不符')
        elif name.endswith('.png'):
            with path.open('rb') as stream:
                if suffix != '.png' or stream.read(8) != b'\x89PNG\r\n\x1a\n':
                    raise ValueError('登记的 PNG 文件格式不符')
        elif name.endswith('.bed') and suffix not in ('.bed', '.narrowpeak', '.broadpeak'):
            raise ValueError('登记的峰文件格式不符')
        elif name == 'reference.chrom.sizes':
            chrom_sizes(path)
        return path, mime

    def finished_file(self, row):
        if value(row, 'exit_code') not in ('', '0'):
            raise ValueError('文件对应的计算步骤未成功')
        path = self.file_path(row)
        entry = self.remote_index.get('files', {}).get(row['path'])
        if entry is not None and value(row, 'path_base') in ('', 'package'):
            if self.remote is None:
                self.remote = RemoteDirectory.from_record(self.root, self.supercomputer)
            return RemoteFile(self.remote, row['path'], entry)
        if not path.is_file():
            raise ValueError('结果包文件缺失')
        return path

    def delivery_asset(self, sample_id, role, kind):
        pair = self.pair(sample_id)
        reference = pair['target']['reference']
        if role == 'package' and kind in PACKAGE_REPORTS:
            artifact = self.manifest.get(('', kind, reference))
        elif role in pair and kind in SAMPLE_REPORTS:
            artifact = self.manifest.get((pair[role]['sample_id'], kind, reference))
        else:
            artifact = None
        if not artifact:
            raise ValueError('该交付文件未登记')
        return self.finished_file(artifact)

    def delivery_reports(self, sample_id):
        pair = self.pair(sample_id)
        prefix = f'/api/result-packages/{self.id}/{sample_id}/delivered'
        tables = {'package': PACKAGE_REPORTS, **dict.fromkeys(pair, SAMPLE_REPORTS)}
        reports = []
        for role, entries in tables.items():
            for kind, (_, _, label) in entries.items():
                try:
                    path = self.delivery_asset(sample_id, role, kind)
                except ValueError:
                    continue
                reports.append({'role': role, 'kind': kind, 'label': label, 'url': f'{prefix}/{role}/{kind}',
                                'bytes': path.stat().st_size})
        return reports

    def retained_kinds(self, sample_id):
        retained = self.supercomputer.get('retained', {})
        kinds = retained.get(sample_id) if isinstance(retained, dict) else None
        return kinds if isinstance(kinds, list) else []

    def peak_comparison_view(self, sample_id, view, before, after, comparison):
        sizes = chrom_sizes(self.asset(sample_id, 'reference.chrom.sizes')[0])
        examples = peak_examples(before, after, sizes)
        return {**view, 'comparison': comparison, 'peak_examples': examples,
                'loci': [example['locus'] for example in examples] or view['loci']}

    def inspect(self, sample_id):
        pair = self.pair(sample_id)
        cached = self.remote_index.get('cases', {}).get(sample_id) or self.remote_index.get('case', {})
        if cached.get('sample_id') == sample_id:
            return deepcopy(cached)
        ref = pair['target']['reference']
        control_id = value(pair['target'], 'control_id')
        prefix = f'/api/result-packages/{self.id}/{sample_id}'
        files = self.files(sample_id)
        available, issues, tracks, counts, widths, loci = {}, [], [], {}, {}, []
        missing = self.supercomputer.get('missing_reports')
        if isinstance(missing, list):
            issues.extend(f'交付清单已登记，超算暂未找到 {Path(name).name}' for name in missing if isinstance(name, str))
        for name in files:
            try:
                available[name] = self.asset(sample_id, name)[0]
            except SSHUnavailable:
                raise
            except ValueError as exc:
                issues.append(f'{name}：{exc}')
        sizes = chrom_sizes(available['reference.chrom.sizes']) if 'reference.chrom.sizes' in available else {}
        if not sizes:
            issues.append('缺少参考染色体长度表')
        for alias, role, label, color in (
            ('target.bw', 'target', '目标', '#244c6d'), ('igg.bw', 'igg', 'IgG', '#218981'),
            ('baseline.bed', 'target', '无 IgG 候选峰', '#738095'),
            ('with-igg.bed', 'target', '带 IgG 候选峰', '#c97526'),
            ('rerun.bed', 'target', '重算候选峰', '#8955a3'),
        ):
            if role not in pair:
                continue
            if alias not in available or not sizes:
                if alias not in files and alias != 'rerun.bed' and (alias != 'with-igg.bed' or control_id):
                    issues.append(f'缺少 {label}{" BigWig" if alias.endswith(".bw") else " BED"}')
                continue
            row = files[alias]
            try:
                if alias.endswith('.bw'):
                    chromosomes = bigwig_chroms(available[alias], sizes)
                    if not loci:
                        chrom, size = next(iter(chromosomes.items()))
                        loci.append(f'{chrom}:1-{min(size, 2000)}')
                    norm = value(row, 'normalization')
                    name = f'{label} {norm}'.strip()
                    track = {'name': name, 'format': 'bigwig', 'color': color, 'url': f'{prefix}/files/{alias}',
                             'autoscaleGroup': f'{norm}/{value(row, "bin_bp")}/{row["scope"]}' if norm and value(row, 'bin_bp') else label}
                else:
                    controlled = alias != 'baseline.bed'
                    if value(row, 'control_id') != (control_id if controlled else '') or (controlled and not control_id):
                        raise ValueError('峰文件登记的 IgG 与样本表不一致')
                    counts[alias], locus, widths[alias] = peak_bed(available[alias], sizes)
                    if locus:
                        loci.append(locus)
                    track = {'name': label, 'format': 'bed', 'color': color, 'url': f'{prefix}/files/{alias}'}
                tracks.append(track)
            except SSHUnavailable:
                raise
            except (OSError, ValueError, struct.error) as exc:
                issues.append(f'{label}：{exc}')
        alignment_errors, retained_files = [], []
        for sample in pair.values():
            sid = sample['sample_id']
            retained = self.retained_kinds(sid)
            for kind, label in (('fragments', '片段 BED'), ('fastqc_before', '清理前 FastQC'), ('fastqc_after', '清理后 FastQC')):
                row = self.manifest.get((sid, kind, ref))
                mates = tuple(self.manifest.get((sid, f'{kind}_r{mate}_html', ref)) for mate in (1, 2)) if kind.startswith('fastqc_') else ()
                if not row and mates and all(mates):
                    try:
                        for item in mates:
                            self.finished_file(item)
                    except ValueError as exc:
                        issues.append(f'{sid} {label}：{exc}')
                    continue
                if not row and kind in retained:
                    retained_files.append(f'{sid} {label}')
                    continue
                try:
                    if not row:
                        raise ValueError('未登记')
                    self.finished_file(row)
                except ValueError as exc:
                    issues.append(f'{sid} 缺少{label}' if not row else f'{sid} {label}：{exc}')
            bam, bai = (self.manifest.get((sid, kind, ref)) for kind in ('bam', 'bai'))
            if not bam or not bai:
                if not (bam or bai) and 'bam' in retained and 'bai' in retained:
                    retained_files.append(f'{sid} BAM/BAI')
                else:
                    issues.append(f'{sid} 缺少 BAM 或 BAI')
            elif sizes:
                try:
                    indexed_bam_header(self.finished_file(bam), self.finished_file(bai), sizes)
                except (EOFError, OSError, ValueError, struct.error) as exc:
                    alignment_errors.append(f'{sid} BAM/BAI：{exc}')
        issues.extend(alignment_errors)
        multiqc = self.manifest.get(('', 'multiqc', ref))
        if not multiqc and 'multiqc' in self.retained_kinds(''):
            retained_files.append('MultiQC 汇总')
        else:
            try:
                if not multiqc:
                    raise ValueError('未登记')
                self.finished_file(multiqc)
            except ValueError as exc:
                issues.append('缺少 MultiQC 汇总' if not multiqc else f'MultiQC 汇总：{exc}')
        for name in ('qc.tsv', 'peak_qc.tsv'):
            if not (self.folder / name).is_file():
                issues.append(f'缺少 {name}')
        qc = indexed(self.table('qc.tsv', optional=True), 'sample_id')
        peak_qc = indexed(self.table('peak_qc.tsv', optional=True), 'peak_set_id', 'sample_id')
        if any(key not in self.samples for key in qc) or any((sid,) not in self.samples for _, sid in peak_qc):
            raise ValueError('质控表含有样本表未登记的样本')
        metrics, evidence = {}, {}
        try:
            metrics, evidence = self.peak_statistics(pair, files, counts, qc, peak_qc)
            if alignment_errors:
                raise ValueError('登记的 BAM 或 BAI 有错误，请先核对')
            summary, comparison = self.review_inputs(pair, files, metrics, qc, tracks, evidence)
            reason = ''
        except (ValueError, KeyError) as exc:
            summary, comparison = None, None
            reason = str(exc) if isinstance(exc, ValueError) else '缺少配对复核所需的表格字段或行'
        rerun = None
        if 'rerun.bed' in counts:
            try:
                rerun = self.compare_rerun(pair, files, counts, qc, peak_qc, metrics)
            except (ValueError, KeyError) as exc:
                message = str(exc) if isinstance(exc, ValueError) else '缺少重算前后的落峰统计'
                issues.append(f'重算结果：{message}')
                tracks = [track for track in tracks if track['name'] != '重算候选峰']
        view = {'loci': list(dict.fromkeys(loci[1:] + loci[:1])), 'tracks': tracks,
                'reference': {'id': ref, 'name': ref, 'format': 'chromsizes', 'url': f'{prefix}/files/reference.chrom.sizes'}} if tracks else None
        return {'sample_id': sample_id, 'control_id': control_id, 'reference': ref, 'issues': issues,
                'retained_files': retained_files,
                'reports': self.delivery_reports(sample_id),
                'run_parameters': {alias: {key: value(row, key) for key in (
                    'bin_bp', 'normalization', 'qvalue', 'peak_mode', 'tool_version', 'scope', 'broad_cutoff',
                    'duplicate_mode', 'spikein_fragments', 'scale_factor', 'input_fragments',
                    'effective_fragments', 'marked_fragments',
                ) if value(row, key)} for alias, row in files.items() if alias in available and alias.endswith(('.bw', '.bed'))},
                'source': 'supercomputer' if self.from_supercomputer else 'local',
                'storage': self.supercomputer.get('storage', 'local'),
                'sample_metadata': {key: value(pair['target'], key) for key in (
                    'organism', 'cell_type', 'cell_or_organoid_background', 'biological_target',
                    'target', 'antibody', 'batch', 'condition', 'biological_replicate',
                ) if value(pair['target'], key)},
                'metrics': metrics, 'peak_widths': {label: widths[alias] for label, alias in BASE_PEAK_SETS if alias in widths},
                'summary': summary, 'comparison': comparison, 'rerun': rerun,
                'evidence_sources': evidence, 'review_issue': reason,
                'tables': {name: f'{prefix}/files/{name}' for name in TABLES if (self.folder / name).is_file()},
                'images': {name: f'{prefix}/files/{name}' for name in available if name.endswith('.png')},
                'view': view}

    def peak_statistics(self, pair, files, counts, qc, peak_qc, peak_sets=BASE_PEAK_SETS):
        metrics, evidence = {}, {}
        for label, alias in peak_sets:
            if alias not in counts:
                continue
            peak_count, peak_set = counts[alias], value(files[alias], 'peak_set_id')
            stats = {'peak_count': peak_count}
            evidence[label] = []
            for role, sample in pair.items():
                sid = sample['sample_id']
                row = peak_qc[(peak_set, sid)]
                total, overlaps = int(row['total_fragments']), int(row['overlapping_fragments'])
                ratio = float(row['frip'])
                if (int(row['peak_count']) != peak_count or total != int(qc[(sid,)]['effective_fragments'])
                        or not 0 <= overlaps <= total or total <= 0 or not 0 <= ratio <= 1
                        or not math.isclose(ratio, overlaps / total, rel_tol=0, abs_tol=0.00005)):
                    raise ValueError(f'peak_qc.tsv 第 {row["_line"]} 行的峰数、片段计数或比例不一致')
                stats[role] = {'fragments': total, 'frip': overlaps / total}
                evidence[label].append(source(row))
            metrics[label] = stats
        return metrics, evidence

    def compare_rerun(self, pair, files, counts, qc, peak_qc, metrics):
        before = metrics['comparison']
        old, new = files['with-igg.bed'], files['rerun.bed']
        if any(value(old, key) != value(new, key) for key in ('control_id', 'scope', 'peak_mode', 'blacklist_applied')):
            raise ValueError('重算前后的范围、对照或找峰口径不一致')
        run_id = value(new, 'source_run_id')
        if not re.fullmatch(r'run-[0-9a-f]{12}', run_id):
            raise ValueError('重算清单缺少原任务编号')
        if not value(new, 'peak_set_id') or new['peak_set_id'] in (value(old, 'peak_set_id'), value(files.get('baseline.bed', {}), 'peak_set_id')):
            raise ValueError('重算结果需要独立的峰集编号')
        old_q, new_q = float(old['qvalue']), float(new['qvalue'])
        if not 0 < old_q <= 1 or not 0 < new_q <= 1:
            raise ValueError('重算前后的 q 值无效')
        after, sources = self.peak_statistics(pair, files, counts, qc, peak_qc, (('rerun', 'rerun.bed'),))
        return {'source_run_id': run_id, 'before': {**before, 'qvalue': old_q},
                'after': {**after['rerun'], 'qvalue': new_q}, 'sources': sources['rerun']}

    def review_inputs(self, pair, files, metrics, qc, tracks, evidence):
        if 'igg' not in pair:
            raise ValueError('样本表未登记匹配 IgG')
        if set(metrics) != {'baseline', 'comparison'} or sum(row['format'] == 'bigwig' for row in tracks) != 2:
            raise ValueError('复核需要两条通过检查的 BigWig 和两套候选峰')
        names = ('target.bw', 'igg.bw', 'baseline.bed', 'with-igg.bed')
        track, other_track, baseline, compared = (files[name] for name in names)
        blacklist = value(baseline, 'blacklist_applied')
        if (any(files[name]['scope'] != 'whole_genome' for name in names)
                or any(value(track, key) != value(other_track, key) for key in ('bin_bp', 'normalization', 'duplicate_mode'))
                or any(value(baseline, key) != value(compared, key)
                       for key in ('peak_mode', 'qvalue', 'broad_cutoff', 'blacklist_applied'))
                or (blacklist not in ('true', 'false') and (blacklist or not self.from_supercomputer))):
            raise ValueError('配对轨道或两套峰的范围和计算口径不一致')
        if not value(baseline, 'peak_set_id') or not value(compared, 'peak_set_id') or baseline['peak_set_id'] == compared['peak_set_id']:
            raise ValueError('两套峰需要分别登记峰集编号')

        evidence.update(settings=[source(track), source(other_track), source(baseline), source(compared)],
                        experiment_context=[source(sample) for sample in pair.values()])
        comparison = {'action': 'compare_igg', **metrics['comparison']}
        payload = {
            'data_source': pair_review.DELIVERY_SCHEMA if self.from_supercomputer else pair_review.SCHEMA,
            'settings': {'bin_bp': int(track['bin_bp']), 'normalization': track['normalization'],
                         'peak_mode': baseline['peak_mode'], 'qvalue': float(baseline['qvalue']),
                         'blacklist_applied': {'true': True, 'false': False}.get(blacklist)},
            'baseline': metrics['baseline'],
            'experiment_context': {'matched_igg': 'confirmed', **dict.fromkeys(sorted(pair_review.PENDING), 'unconfirmed')},
        }
        if self.from_supercomputer:
            payload['comparison'] = comparison
            pair_review.validate_payload(payload)
            return payload, comparison

        qc_rows = {role: qc[(sample['sample_id'],)] for role, sample in pair.items()}

        target, igg = pair['target'], pair['igg']
        spike_fields = ('spikein_addition_stage', 'spikein_dose_pg', 'spikein_cells_per_dose')
        if any(value(target, key) != value(igg, key) or not value(target, key) for key in spike_fields):
            raise ValueError('两份样本的外标信息不完整或不同，暂不生成当前配对模型摘要')
        payload['spikein'] = {'addition_stage': target['spikein_addition_stage'], 'dose_pg': float(target['spikein_dose_pg']),
                              'cells_per_dose': int(target['spikein_cells_per_dose']),
                              'actual_counts_known': all(value(sample, 'input_cells').isdigit() and int(sample['input_cells']) > 0 for sample in pair.values()),
                              **{role: int(row['spikein_fragments']) for role, row in qc_rows.items()}}
        evidence['spikein'] = [source(row) for row in (*pair.values(), *qc_rows.values())]
        pair_review.validate_payload({**payload, 'comparison': comparison})
        return payload, comparison
