"""Check result-package entry points and existing QC evidence without running analysis."""
import gzip
import json
import math
import re
import shlex
import struct

from .result_packages import bigwig_chroms, chrom_sizes, indexed, indexed_bam_header, value


def small_json(path):
    if path.stat().st_size > 8 * 1024 * 1024:
        raise ValueError('质控 JSON 超出大小限制')
    return json.loads(path.read_text(encoding='utf-8'))


def fastp_metrics(path, qc):
    summary = small_json(path)['summary']
    metrics = {}
    for prefix, phase in (('raw', 'before_filtering'), ('clean', 'after_filtering')):
        reads, q30 = (summary[phase][key] for key in ('total_reads', 'q30_rate'))
        saved_reads, saved_q30 = (value(qc, f'{prefix}_{key}') for key in ('reads', 'q30'))
        if (type(reads) is not int or reads <= 0 or type(q30) not in (int, float) or not 0 <= q30 <= 1
                or (saved_reads and int(saved_reads) != reads)
                or (saved_q30 and not math.isclose(float(saved_q30), q30, rel_tol=0, abs_tol=0.000001))):
            raise ValueError('fastp 的读段数或 Q30 与登记统计不一致')
        metrics.update({f'{prefix}_reads': reads, f'{prefix}_q30': q30})
    if metrics['clean_reads'] > metrics['raw_reads']:
        raise ValueError('清理后的读段数超出清理前')
    return metrics


def flagstat_fragments(path):
    labels = ('total', 'primary mapped', 'properly paired', 'read1', 'read2')
    if path.suffix.lower() == '.json':
        record = small_json(path)
        row = record['QC-passed reads']
        failed = record['QC-failed reads']['total']
    else:
        if path.stat().st_size > 1024 * 1024:
            raise ValueError('flagstat 超出大小限制')
        row = {}
        failed = 0
        for line in path.read_text(encoding='utf-8').splitlines():
            match = re.match(r'^(\d+)\s+\+\s+(\d+) (in total|primary mapped|properly paired|read1|read2)\b', line)
            if match:
                count, rejected, key = match.groups()
                row['total' if key == 'in total' else key] = int(count)
                failed += int(rejected)
    values = [row[key] for key in labels]
    if failed or any(type(count) is not int or count < 0 for count in values):
        raise ValueError('过滤 BAM 的片段计数无效')
    pairs = row['read1']
    if row['read2'] != pairs or any(row[key] != 2 * pairs for key in labels[:3]):
        raise ValueError('过滤 BAM 的 read1、read2 和成对计数不一致')
    return pairs


def bowtie2_input(header):
    for line in header.splitlines():
        if not line.startswith('@PG\t'):
            continue
        fields = dict(token.split(':', 1) for token in line.split('\t')[1:] if ':' in token)
        if fields.get('PN') != 'bowtie2' or not fields.get('CL'):
            continue
        args = shlex.split(fields['CL'])
        if len(args) == 1:
            args = shlex.split(args[0])
        if all(flag in args and args.index(flag) + 1 < len(args) for flag in ('-1', '-2')):
            return tuple(args[args.index(flag) + 1] for flag in ('-1', '-2'))
    return None


def tss_matrix_settings(path):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        header = stream.readline(512 * 1024)
    if not header.startswith('@'):
        raise ValueError('缺少 deepTools 矩阵头')
    row = json.loads(header[1:])
    if row['ref point'] != ['TSS']:
        raise ValueError('此矩阵需要按 TSS 对齐')
    left, right, step = (row[key][0] for key in ('upstream', 'downstream', 'bin size'))
    regions, bins = (row[key][-1] for key in ('group_boundaries', 'sample_boundaries'))
    if (any(type(n) is not int or n <= 0 for n in (left, right, step, regions, bins))
            or row['sample_boundaries'] != [0, bins] or bins * step != left + right):
        raise ValueError('基因起点矩阵的窗口或分箱不一致')
    return {'upstream_bp': left, 'downstream_bp': right, 'bin_bp': step, 'regions': regions}


def fastq_file(path):
    if path.name.lower().endswith(('.fastq.gz', '.fq.gz')):
        magic = b'\x1f\x8b'
    elif path.suffix.lower() in ('.fastq', '.fq'):
        magic = b'@'
    else:
        raise ValueError('需要 FASTQ 或 gzip FASTQ 文件')
    with path.open('rb') as stream:
        if stream.read(len(magic)) != magic:
            raise ValueError('FASTQ 文件头无效')


class PackageIntake:
    def __init__(self, package):
        self.package = package
        self.qc = indexed(package.table('qc.tsv', optional=True), 'sample_id')

    def design(self):
        targets = [row for row in self.package.samples.values() if row['role'] == 'target']
        conditions = {value(row, 'condition') for row in targets} - {''}
        replicate_rows = sum(bool(value(row, 'condition') and value(row, 'biological_replicate')) for row in targets)
        return {'targets': len(targets), 'controls': len(self.package.samples) - len(targets),
                'conditions': len(conditions), 'targets_with_group_and_replicate': replicate_rows}

    def sample(self, sample_id):
        row = self.package.samples[(sample_id,)]
        ref = row['reference']
        qc = self.qc.get((sample_id,), {})
        sources, issues = self.package.manifest, {}
        states = {}

        def check(key, label, kinds, validate, shared=()):
            items = [sources.get((sample_id, kind, ref)) for kind in kinds]
            if not any(items):
                states[key] = 'missing'
                return None
            states[key] = 'invalid'
            try:
                items.extend(sources.get(('', kind, ref)) for kind in shared)
                if any(item is None for item in items):
                    raise ValueError('缺少成套文件')
                result = validate(*(self.package.finished_file(item) for item in items))
            except (ValueError, OSError, KeyError, IndexError, TypeError, EOFError, struct.error) as exc:
                issues[key] = f'{label}待核对（{exc if isinstance(exc, ValueError) else "文件或格式不完整"}）'
                return None
            states[key] = 'ready'
            return result

        def validate_fastq(first, second):
            if first == second:
                raise ValueError('R1 和 R2 需要分别登记')
            fastq_file(first)
            fastq_file(second)

        def validate_bam(bam, bai, sizes):
            return indexed_bam_header(bam, bai, chrom_sizes(sizes))

        def validate_spikein(bam, bai, stats, sizes):
            spike_header = indexed_bam_header(bam, bai, chrom_sizes(sizes, fasta_index=sizes.suffix == '.fai'))
            original = bowtie2_input(host_header or '')
            if original is None or original != bowtie2_input(spike_header):
                raise ValueError('宿主和外标 BAM 的两份清理后输入缺少记录或不一致')
            return checked_fragments(stats, 'spikein_fragments')

        def checked_fragments(stats, key):
            fragments = flagstat_fragments(stats)
            saved = value(qc, key)
            if not saved or fragments != int(saved):
                raise ValueError('过滤 BAM 的片段数与 qc.tsv 不一致或未登记')
            return fragments

        check('fastq', '原始双端 FASTQ', ('fastq_r1', 'fastq_r2'), validate_fastq)
        host_header = check('bam', '宿主 BAM/BAI', ('bam', 'bai'), validate_bam, ('chrom_sizes',))
        check('bigwig', 'BigWig 轨道', ('coverage',), lambda track, sizes: bigwig_chroms(track, chrom_sizes(sizes)), ('chrom_sizes',))
        fastp = check('fastp', 'fastp 质控', ('fastp',), lambda path: fastp_metrics(path, qc))
        host = check('host_qc', '宿主片段计数', ('alignment_qc',), lambda path: checked_fragments(path, 'effective_fragments'))
        spike = check('spikein', '外标比对', ('spikein_bam', 'spikein_bai', 'spikein_alignment_qc'),
                      validate_spikein, ('spikein_reference',))
        matrix = check('tss', '基因起点热图矩阵', ('tss_matrix',), tss_matrix_settings)
        source = next((label for key, label in (('fastq', 'FASTQ'), ('bam', 'BAM'), ('bigwig', 'BigWig'))
                       if states[key] == 'ready'), '')
        return {
            'sample_id': sample_id, 'role': row['role'], 'reference': ref, 'source': source,
            'states': states, 'issues': list(issues.values()), 'fastp': fastp, 'tss': matrix,
            'host_fragments': host if host_header is not None else None, 'spikein_fragments': spike,
        }

    def case(self, sample_id):
        pair = self.package.pair(sample_id)
        return {'design': self.design(), 'samples': [self.sample(row['sample_id']) for row in pair.values()]}
