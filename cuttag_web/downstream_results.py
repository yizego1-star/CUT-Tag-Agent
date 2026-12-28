"""Validate and report downstream results delivered in a local result package."""
import csv
import math
import heapq
from collections import defaultdict, deque
from decimal import Decimal, InvalidOperation

from .result_packages import chrom_sizes, value
from .supercomputer_files import READ_BLOCK, RemoteFile, RemoteFileUnavailable


DELIVERABLES = {
    'replicate_qc': '重复一致性',
    'consensus_peaks': '统一峰集',
    'counts': '原始片段计数矩阵',
    'descriptive_peaks': '探索性区域比较',
    'diff_peaks': '组间差异峰',
    'peak_annotation': '峰注释',
    'motif_enrichment': 'Motif 富集',
    'pathway_enrichment': '通路富集（可选）',
}
TABLE_COLUMNS = {
    'descriptive_peaks': (
        'peak_id',
        'chrom',
        'start',
        'end',
        'count_A',
        'count_B',
        'CPM_A',
        'CPM_B',
        'CPM_B_minus_A',
    ),
    'replicate_qc': ('sample_a', 'sample_b', 'correlation'),
    'diff_peaks': ('peak_id', 'log2FC', 'fdr'),
    'peak_annotation': ('peak_id', 'region', 'nearest_gene', 'distance_to_tss'),
    'motif_enrichment': ('motif', 'fdr'),
    'pathway_enrichment': ('term', 'fdr'),
}
COLUMN_ALIASES = {'log2FoldChange': 'log2FC', 'padj': 'fdr', 'FDR': 'fdr'}
PREVIEW_LIMIT = 8
REMOTE_ANNOTATION_PREVIEW_BYTES = 8 * READ_BLOCK
MOTIF_COLUMNS = ('peak_set', 'motif', 'fdr', 'p_value', 'log_p_value', 'matched_target_windows')
HOMER_COLUMNS = ('consensus', 'target_windows', 'target_percent', 'background_windows', 'background_percent')


def numeric(text, low, high, *, allow_missing=False):
    if allow_missing and text in ('', 'NA'):
        return
    number = float(text)
    if not math.isfinite(number) or not low <= number <= high:
        raise ValueError('数值范围无效')


class DownstreamResults:
    def __init__(self, package, sample_id, *, homer_originals=None):
        self.package, self.sample_id = package, sample_id
        self.homer_originals = homer_originals
        self.reference = package.pair(sample_id)['target']['reference']
        self.prefix = f'/api/result-packages/{package.id}/{sample_id}'
        self.samples = {sid for (sid,), row in package.samples.items() if row['reference'] == self.reference}

    def registered(self, kind):
        return self.package.manifest.get((self.sample_id, kind, self.reference)) or self.package.manifest.get(('', kind, self.reference))

    def artifact(self, kind):
        row = self.registered(kind) if kind in DELIVERABLES else None
        if not row:
            raise ValueError('该下游产物尚未登记')
        path = self.package.finished_file(row)
        extension = '.bed' if kind == 'consensus_peaks' else '.tsv'
        if path.suffix.lower() != extension:
            raise ValueError(f'此项需要 {extension} 文件')
        return path, f'{kind}{extension}'

    def consensus(self, path):
        reference, _ = self.package.asset(self.sample_id, 'reference.chrom.sizes')
        sizes = chrom_sizes(reference)
        peaks, preview = set(), []
        with path.open(encoding='utf-8') as stream:
            for line_number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith(('#', 'browser ', 'track ')):
                    continue
                fields = line.split()
                if len(fields) < 4:
                    raise ValueError(f'第 {line_number} 行缺少坐标或 peak_id')
                chrom, start, end, peak_id = fields[:4]
                if peak_id in peaks or peak_id == 'NA' or not 0 <= int(start) < int(end) <= sizes.get(chrom, 0):
                    raise ValueError(f'第 {line_number} 行的峰编号或坐标无效')
                peaks.add(peak_id)
                if len(preview) < PREVIEW_LIMIT:
                    preview.append(fields[:4])
        return peaks, {'count': len(peaks), 'columns': ['染色体', '起点', '终点', '峰编号'], 'preview': preview}

    def motif_details(self, rows, columns):
        originals = {'with_IgG': 'homer_with_igg', 'without_IgG': 'homer_without_igg'}
        groups = {}
        for row in rows:
            group = groups.setdefault(row.get('peak_set', ''), {'rows': 0, 'zero_fdr': 0, 'nonzero_fdr': 0})
            group['rows'] += 1
            if value(row, 'fdr'):
                group['zero_fdr' if Decimal(row['fdr']).is_zero() else 'nonzero_fdr'] += 1
        paths = self.homer_originals
        if paths is None:
            paths = {set_id: self.package.delivery_asset(self.sample_id, 'package', kind)
                     for set_id, kind in originals.items()} if all(
                self.package.manifest.get(('', kind, self.reference)) for kind in originals.values()) else {}
        if paths:
            expected = defaultdict(deque)
            keys = ('motif', 'p_value', 'log_p_value', 'fdr')
            for set_id, path in paths.items():
                with path.open(encoding='utf-8-sig', newline='') as stream:
                    reader = csv.reader(stream, delimiter='\t', strict=True)
                    fields = next(reader, [])
                    if len(fields) != 9 or fields[:5] != ['Motif Name', 'Consensus', 'P-value', 'Log P-value', 'q-value (Benjamini)']:
                        raise ValueError('HOMER 原始表的列名不符合交付格式')
                    for row in reader:
                        if len(row) != 9:
                            raise ValueError('HOMER 原始表列数不一致')
                        expected[(set_id, row[0].strip(), *(field.strip() for field in row[2:5]))].append(row)
            for row in rows:
                matches = expected.get((row.get('peak_set', ''), *(row.get(key, '') for key in keys)))
                if not matches:
                    raise ValueError('Motif 汇总表与对应峰集的 HOMER 原表不一致')
                match = matches.popleft()
                row.update(zip(HOMER_COLUMNS, (match[1], *match[5:9])))
            if any(expected.values()):
                raise ValueError('Motif 汇总表缺少 HOMER 原始条目')
            columns = [*columns, *HOMER_COLUMNS]
        return {'groups': groups, 'columns': columns, 'rows': [[row.get(key, '') for key in columns] for row in rows],
                'from_homer': bool(paths)}

    def table(self, kind, path, peaks, *, limit=None):
        if kind in ('counts', 'diff_peaks', 'descriptive_peaks') and peaks is None:
            raise ValueError('请先交付可核对的统一峰集 BED')
        preview, seen, count = [], set(), 0
        motif_rows = []
        extremes = {'A': [], 'B': []}
        summary = self.package.remote_index.get('exploration') if kind == 'descriptive_peaks' else None
        directions = {'A': 0, 'B': 0, 'equal': 0}
        totals = [0, 0]
        options = {'block_size': 64 * 1024} if limit is not None and isinstance(path, RemoteFile) else {}
        with path.open(encoding='utf-8-sig', newline='', **options) as stream:
            reader = csv.reader(stream, delimiter='\t', strict=True)
            fields = next(reader, [])
            if kind != 'counts':
                fields = [COLUMN_ALIASES.get(key, key) for key in fields]
            if not fields or len(fields) != len(set(fields)):
                raise ValueError('表头为空或包含重复列')
            if kind == 'counts':
                if fields[0] != 'peak_id' or len(fields) < 2 or not set(fields[1:]) <= self.samples:
                    raise ValueError('计数表首列应为 peak_id，其余列需为已登记的样本')
                shown = fields[:7]
            else:
                required = TABLE_COLUMNS[kind]
                if not set(required) <= set(fields):
                    raise ValueError(f'需要列 {"、".join(required)}')
                shown = [*required, *[key for key in ('contrast', 'baseMean', 'pvalue', 'peak_overlap') if key in fields]]
                if kind == 'peak_annotation':
                    shown = [key for key in ('peak_set', 'peak_id', 'chrom', 'start', 'end', 'region', 'nearest_gene',
                                             'nearest_gene_id', 'distance_to_tss') if key in fields]
                elif kind == 'motif_enrichment':
                    shown = [key for key in MOTIF_COLUMNS if key in fields]
            for items in reader:
                if not items:
                    continue
                if len(items) != len(fields):
                    raise ValueError(f'第 {reader.line_num} 行的列数不一致')
                row = dict(zip(fields, (item.strip() for item in items)))
                try:
                    if kind == 'counts':
                        peak_id = row['peak_id']
                        if peak_id not in peaks or peak_id in seen or any(int(row[key]) < 0 for key in fields[1:]):
                            raise ValueError('峰编号重复、超出统一峰集或计数无效')
                        seen.add(peak_id)
                    elif kind == 'descriptive_peaks':
                        key = row['peak_id']
                        if (
                            key not in peaks
                            or key in seen
                            or not 0 <= int(row['start']) < int(row['end'])
                            or min(int(row['count_A']), int(row['count_B'])) < 0
                        ):
                            raise ValueError('探索性结果的峰编号、坐标或计数无效')
                        seen.add(key)
                        for field in ('CPM_A', 'CPM_B'):
                            numeric(row[field], 0, 1e6)
                        if not math.isclose(
                            float(row['CPM_B']) - float(row['CPM_A']), float(row['CPM_B_minus_A']), abs_tol=2e-9
                        ):
                            raise ValueError('CPM 变化与两列 CPM 不符')
                        change = float(row['CPM_B_minus_A'])
                        if summary:
                            first, second = summary['effective_fragments']
                            a, b = int(row['count_A']), int(row['count_B'])
                            totals[0] += a
                            totals[1] += b
                            if (first < 1 or second < 1
                                    or abs(float(row['CPM_A']) - a * 1e6 / first) > 1e-9
                                    or abs(float(row['CPM_B']) - b * 1e6 / second) > 1e-9):
                                raise ValueError('区域 CPM 与样本有效片段数不符')
                            delta = b * first - a * second
                            directions['B' if delta > 0 else 'A' if delta < 0 else 'equal'] += 1
                        if change:
                            top = extremes['A' if change < 0 else 'B']
                            heapq.heappush(top, (abs(change), key, row))
                            if len(top) > 3:
                                heapq.heappop(top)
                    elif kind == 'diff_peaks':
                        if row['peak_id'] not in peaks:
                            raise ValueError('峰编号未在统一峰集登记')
                        numeric(row['log2FC'], -math.inf, math.inf, allow_missing=True)
                        for key, high in (('fdr', 1), ('pvalue', 1), ('baseMean', math.inf)):
                            numeric(row.get(key, ''), 0, high, allow_missing=True)
                    elif kind == 'replicate_qc':
                        if row['sample_a'] == row['sample_b'] or not {row['sample_a'], row['sample_b']} <= self.samples:
                            raise ValueError('重复一致性表的样本未登记或相同')
                        numeric(row['correlation'], -1, 1, allow_missing=True)
                    elif kind == 'peak_annotation':
                        if not row['peak_id'] or not row['region']:
                            raise ValueError('峰编号或注释区域缺失')
                        if value(row, 'distance_to_tss'):
                            distance = Decimal(row['distance_to_tss'])
                            if not distance.is_finite() or distance != distance.to_integral_value():
                                raise ValueError('距 TSS 的碱基数应为整数')
                    elif kind == 'motif_enrichment':
                        for key in ('fdr', 'p_value'):
                            if value(row, key):
                                number = Decimal(row[key])
                                if not number.is_finite() or not 0 <= number <= 1:
                                    raise ValueError(f'{key} 无效')
                        motif_rows.append({key: row[key] for key in shown})
                    else:
                        numeric(row['fdr'], 0, 1, allow_missing=True)
                except (ValueError, OverflowError, InvalidOperation) as exc:
                    raise ValueError(f'第 {reader.line_num} 行：{exc}') from None
                count += 1
                if len(preview) < PREVIEW_LIMIT:
                    preview.append([row[key] for key in shown])
                if limit is not None and count >= limit:
                    break
        if kind in ('counts', 'descriptive_peaks') and seen != peaks:
            raise ValueError('计数矩阵的峰编号未覆盖统一峰集')
        result = {'count': count, 'columns': shown, 'preview': preview}
        if kind == 'descriptive_peaks':
            if summary and (directions != summary['directions'] or totals != summary['counted_fragments']):
                raise ValueError('区域比较与计算汇总不一致')
            result['examples'] = [r for top in extremes.values() for _, _, r in sorted(top, reverse=True)]
        if kind == 'motif_enrichment':
            result['motif'] = self.motif_details(motif_rows, shown)
        return result

    def inspect(self):
        cached = self.package.remote_index.get('downstream', {}).get(self.sample_id)
        if cached is not None:
            results = []
            for entry in cached:
                kind = entry['kind']
                if entry['status'] in ('ready', 'preview'):
                    try:
                        path, _ = self.artifact(kind)
                        if isinstance(path, RemoteFile):
                            path.read_range(0, 0)
                    except (RemoteFileUnavailable, OSError, ValueError) as exc:
                        entry = {'kind': kind, 'label': entry['label'], 'status': 'unavailable', 'message': str(exc)}
                results.append(entry)
            return results
        results, peaks = [], None
        for kind, label in DELIVERABLES.items():
            if kind == 'descriptive_peaks' and not self.registered(kind):
                continue
            if kind == 'replicate_qc' and self.registered('descriptive_peaks'):
                label = '样本间信号相似度'
            entry = {'kind': kind, 'label': label}
            if not self.registered(kind):
                results.append({**entry, 'status': 'missing'})
                continue
            try:
                path, filename = self.artifact(kind)
                preview_only = (kind == 'peak_annotation' and isinstance(path, RemoteFile)
                                and path.size > REMOTE_ANNOTATION_PREVIEW_BYTES)
                if kind == 'consensus_peaks':
                    peaks, preview = self.consensus(path)
                else:
                    preview = self.table(kind, path, peaks, limit=PREVIEW_LIMIT if preview_only else None)
                results.append({**entry, **preview, 'status': 'preview' if preview_only else 'ready',
                                'url': f'{self.prefix}/downstream/{kind}', 'filename': filename})
            except RemoteFileUnavailable as exc:
                results.append({**entry, 'status': 'unavailable', 'message': str(exc)})
            except (ValueError, OSError, csv.Error, InvalidOperation) as exc:
                results.append({**entry, 'status': 'invalid', 'message': str(exc)})
        return results


def result_report(package_id, case, downstream):
    """Export the checked local numbers without introducing scientific conclusions."""
    metric_rows = {'baseline': '无 IgG 找峰', 'comparison': '带 IgG 找峰'}

    def stats(label, row):
        igg = row.get('igg')
        return f'| {label} | {row["peak_count"]:,} | {row["target"]["frip"]:.2%} | {format(igg["frip"], ".2%") if igg else "—"} |'

    report = [f'# CUT&Tag 结果报告 {package_id}', '', f'- 目标样本 {case["sample_id"]}',
              f'- 参考基因组 {case["reference"]}', f'- 匹配 IgG {case["control_id"] or "未登记"}']
    if case.get('version_of'):
        report.append(f'- 保留的原始交付 {case["version_of"]}')
    processing = case.get('processing', {})
    if processing:
        mode = '标记并保留' if processing['duplicate_mode'] == 'mark' else '移除'
        start = '双端 FASTQ' if processing['stage'] == 'fastq' else '历史目标 BAM'
        report.extend(['', '## 处理设置', '', f'从{start}开始，{mode}宿主重复片段。'])
        for sid, library in processing['libraries'].items():
            total, kept = library['input_fragments'], library['effective_fragments']
            duplicates = library['marked_fragments'] if processing['duplicate_mode'] == 'mark' else total - kept
            scale = (f'用户核对的外标片段数为 {library["spikein_fragments"]:,}，'
                     f'缩放系数为 10,000 ÷ {library["spikein_fragments"]:,} = {library["scale_factor"]:.8g}。'
                     if library['spikein_fragments'] else '')
            report.append(f'- {sid} 处理前有 {total:,} 对片段，{mode} {duplicates:,} 对重复，最终保留 {kept:,} 对。'
                          f'覆盖轨道使用 {library["normalization"]}，分箱 {library["bin_bp"]} bp。{scale}')
        report.append('轨道缩放仅用于展示。找峰使用处理后的宿主 BAM。外标计数由使用者提供，跨样本可比性仍需核对。'
                      if processing['normalization'] == 'Spike-in' else '覆盖轨道用于展示。找峰使用处理后的宿主 BAM。')
    report.extend(['', '## 候选峰和落峰比例', ''])
    parameters = case.get('run_parameters', {})
    for filename, title in (('baseline.bed', '无 IgG'), ('with-igg.bed', '带 IgG')):
        row = parameters.get(filename)
        if not row:
            continue
        mode = {'narrow': '窄峰', 'broad': '宽峰'}.get(row.get('peak_mode'), '峰型待核对')
        rule = [title, 'MACS3 BAMPE' if case.get('source') == 'supercomputer' else '', mode]
        rule.append('q ≤ ' + row['qvalue'] if row.get('qvalue') else 'q 阈值未登记')
        if row.get('peak_mode') == 'broad':
            rule.append('宽区域 q ≤ ' + row['broad_cutoff'] if row.get('broad_cutoff') else '宽区域阈值未登记')
        report.append('- ' + ' · '.join(filter(None, rule)))
    if parameters:
        report.extend(['', 'IGV 中的峰区间来自 BED 文件，不能从覆盖曲线高度推算阈值。', ''])
    header = ['| 结果 | 候选峰数 | 目标落峰比例 | IgG 落峰比例 |', '| --- | ---: | ---: | ---: |']
    if case['metrics']:
        report.extend(header + [stats(metric_rows[key], row) for key, row in case['metrics'].items()])
        report.extend(['', '峰数和片段计数来自结果包 `peak_qc.tsv`。落峰比例为落峰片段数除以有效片段总数。'])
        widths = [f'{metric_rows[key]} {width:,.1f} bp' for key, width in case['peak_widths'].items() if width is not None]
        if widths:
            report.extend(['', '从峰 BED 读取的平均峰宽为' + '，'.join(widths) + '。'])
    else:
        report.append('候选峰与落峰统计待交付或核对。')
    if case.get('rerun'):
        rerun = case['rerun']
        report.extend(['', '## 重算前后', '', f'{rerun["source_label"]}，关联任务 `{rerun["source_run_id"]}`。', '', *header,
                       stats(f'重算前 q={rerun["before"]["qvalue"]:g}', rerun['before']),
                       stats(f'重算后 q={rerun["after"]["qvalue"]:g}', rerun['after']), '',
                       '目标信号和 IgG 背景的取舍待结合代表位点复核。'])
    if case['view'] or case['images']:
        tracks = len(case['view']['tracks']) if case['view'] else 0
        report.extend(['', '## 轨道与热图', '', f'工作台已读取 {tracks} 条轨道和 {len(case["images"])} 张基因起点信号热图。'])
    report.extend(['', '## 下游产物', '', '| 产物 | 状态 |', '| --- | --- |'])
    for item in downstream:
        status = (f'已读入 {item["count"]:,} 行' if item['status'] == 'ready' else
                  f'预览前 {item["count"]:,} 行，完整表留在超算' if item['status'] == 'preview' else
                  {'invalid': '待修正', 'unavailable': '暂不可读'}.get(item['status'], '待交付'))
        report.append(f'| {item["label"]} | {status} |')
    if case['issues']:
        report.extend(['', '## 文件缺项与核对事项', '', *[f'- {issue}' for issue in case['issues']]])
    report.extend(['', '## 复核范围', '', '这份报告汇总已登记的计算产物。组间差异与实验判断以真实分组结果和生信复核为准。', ''])
    return '\n'.join(report)


def project_report(package_id, design, samples, target_reports):
    def count(number):
        return '—' if number is None else f'{number:,}'

    report = [
        f'# CUT&Tag 项目报告 {package_id}', '',
        f'目标样本 {design["targets"]} 个，IgG 对照 {design["controls"]} 个。',
        f'已登记 {design["conditions"]} 个实验条件；同时有条件及生物学重复编号的目标样本 {design["targets_with_group_and_replicate"]} 个。', '',
        '## 样本与质控', '',
        '| 样本 | 角色 | 可用入口 | 清理前读段 | 清理后读段 | 清理后 Q30 | 宿主片段 | 外标片段 |',
        '| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |',
    ]
    for sample in samples:
        metrics = sample['fastp'] or {}
        q30 = f'{metrics["clean_q30"]:.2%}' if metrics else '—'
        label = '目标' if sample['role'] == 'target' else 'IgG'
        report.append(f'| {sample["sample_id"]} | {label} | {sample["source"] or "待交付"} | {count(metrics.get("raw_reads"))} | '
                      f'{count(metrics.get("clean_reads"))} | {q30} | {count(sample["host_fragments"])} | {count(sample["spikein_fragments"])} |')
    heatmaps = [(sample['sample_id'], sample['tss']) for sample in samples if sample['tss']]
    if heatmaps:
        report.extend(['', '## 热图矩阵', '', '| 样本 | 基因起点区间数 | 上游 / 下游（bp） | 分箱（bp） |', '| --- | ---: | ---: | ---: |'])
        report.extend(f'| {sid} | {count(row["regions"])} | {row["upstream_bp"]:,} / {row["downstream_bp"]:,} | {row["bin_bp"]:,} |'
                      for sid, row in heatmaps)
    issues = [(sample['sample_id'], item) for sample in samples for item in sample['issues']]
    if issues:
        report.extend(['', '## 输入核对事项', '', *[f'- {sid} {issue}' for sid, issue in issues]])
    for sample_id, report_text in target_reports:
        result = report_text.splitlines()
        report.extend(['', f'## {sample_id}', *['#' + line if line.startswith('## ') else line for line in result[1:]]])
    report.append('')
    return '\n'.join(report)
