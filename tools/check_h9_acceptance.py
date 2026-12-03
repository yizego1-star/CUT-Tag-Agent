"""Verify a public H9 run from its recorded inputs, tools and model decisions."""
import argparse
import json
from pathlib import Path

from cuttag_web.h9_review import CONTEXT, validate_decision, validate_payload
from tools import run_h9
from tools.h9_samples import SAMPLES, TARGETS


H100_OUTPUT = run_h9.OUTPUT / 'h100-H9/full'


def checked_stage(folder, artifacts, tools):
    receipt = run_h9.read(folder / 'stage.json')
    for name in artifacts:
        size = (folder / name).stat().st_size
        if size != receipt['outputs'][name] or (size == 0 and not name.endswith('.bed')):
            raise ValueError(f'产物校验失败：{folder / name}')
    commands = run_h9.read(folder / 'commands.json')
    if (any(entry['exit_code'] != 0 for entry in commands)
            or not tools.issubset(Path(entry['argv'][0]).name for entry in commands)
            or (folder / 'tool.log').stat().st_size == 0):
        raise ValueError(f'工具执行记录不完整：{folder}')
    return receipt


def check_baseline(output, pair_limit, *, h100=False):
    scope = 'full' if pair_limit is None else 'prefix_smoke'
    sources = run_h9.local_inputs()
    if h100:
        checked = run_h9.read(output / 'h100-fastq-validation.json')
        remote_files = checked.pop('h100_transfer_verification')['size_and_mtime_ns']
        if checked != run_h9.read(run_h9.DATA / 'metadata/fastq_validation.json') or len(remote_files) != 8:
            raise ValueError('H100 的 FASTQ 校验清单与本机下载记录不符')
        for source in sources.values():
            for name, (size, _) in source['files'].items():
                relative = str((run_h9.ROOT / name).relative_to(run_h9.DATA))
                remote_size, remote_mtime = remote_files[relative]
                if size != remote_size:
                    raise ValueError(f'H100 的公开输入大小不符：{relative}')
                source['files'][name] = [remote_size, remote_mtime]
    experiment = run_h9.read(output / 'experiment.json')
    if experiment != {'context': CONTEXT, 'samples': sources, 'input_scope': scope}:
        raise ValueError('实验清单与输入或运行范围不一致')

    pair_counts, bams = [], {}
    for sample in SAMPLES:
        folder = output / 'samples' / sample
        bam = checked_stage(folder, ('prepared.json', 'analysis.bam', 'analysis.bam.bai'), {'fastp', 'bowtie2', 'samtools'})
        info = run_h9.read(folder / 'prepared.json')
        input_pairs = pair_limit if pair_limit is not None else sources[sample]['read_pairs']
        raw_reads = run_h9.read(folder / 'fastp.json')['summary']['before_filtering']['total_reads']
        if (bam['inputs']['sample'] != sources[sample] or bam['inputs']['pair_limit'] != pair_limit
                or info['pair_limit'] != pair_limit or info['sample'] != sample
                or info['raw_read_pairs'] != input_pairs or raw_reads != 2 * input_pairs):
            raise ValueError(f'{sample} 的实际读段数与清单不符')
        folder = output / 'tracks' / sample
        track = checked_stage(folder, ('track.json', 'coverage.cpm.bw'), {'bamCoverage'})
        normalization = run_h9.read(folder / 'track.json')
        if (track['inputs']['bam'] != bam or normalization['normalization'] != 'CPM'
                or normalization['fragments'] != info['human_fragments']
                or (normalization['scope'] == 'whole_genome') != (scope == 'full')):
            raise ValueError(f'{sample} 的轨道记录与 BAM 或运行范围不符')
        pair_counts.append(input_pairs)
        bams[sample] = bam

    peak_files = ('metrics.json', *(sample + '.peaks.bed' for sample in TARGETS))
    baseline = checked_stage(output / 'baseline', peak_files, {'macs3'})
    if baseline['inputs']['samples'] != bams:
        raise ValueError('基线峰没有使用本次已核对的 BAM')
    if h100:
        receipt = run_h9.read(output / 'BASELINE.json')
        if receipt != {'status': 'completed', 'scope': 'full', 'recipe': baseline['inputs']['native']}:
            raise ValueError('H100 基线完成记录与实际工具配置不符')
    metrics = run_h9.model_metrics(output / 'baseline/metrics.json')
    validate_payload(run_h9.model_summary(scope, pair_counts, metrics, 0))
    return scope, pair_counts, baseline, metrics


def check(output, pair_limit, review_id, *, h100=False):
    path = run_h9.review_path(output, review_id)
    record = run_h9.read(path)
    if record['status'] not in ('completed', 'awaiting_acceptance'):
        raise ValueError(f'模型审阅状态为 {record["status"]}，见 {path}')
    scope, pair_counts, baseline, metrics = check_baseline(output, pair_limit, h100=h100)
    if record['input_scope'] != scope:
        raise ValueError('模型审阅范围与实际运行不一致')
    rounds = record['rounds']
    first_summary = run_h9.model_summary(scope, pair_counts, metrics, 0)
    first = validate_decision(rounds[0]['answer']['decision'], 0)
    if rounds[0]['summary'] != first_summary or record['model_requests'] < len(rounds):
        raise ValueError('模型首轮记录与实际基线不符')

    second, comparison = None, None
    fresh = record['tool_comparisons'] == 1 and record.get('reused_comparison') is False
    reused = record['tool_comparisons'] == 0 and record.get('reused_comparison') is True
    if record['status'] == 'completed' and first['action'] == 'compare_igg':
        if len(rounds) != 2 or not (fresh or reused) or (record.get('approval_required') and not record.get('user_accepted')):
            raise ValueError('比较执行或模型复评记录不完整')
        peak_files = ('metrics.json', *(sample + '.peaks.bed' for sample in TARGETS))
        after = checked_stage(output / 'with-igg', peak_files, {'macs3'})
        if after['inputs'] != baseline['inputs']:
            raise ValueError('两轮找峰没有使用同一份 BAM 和工具配置')
        if h100:
            receipt = {**run_h9.read(output / 'BASELINE.json'), 'review_id': review_id, 'fresh_comparison': fresh}
            if run_h9.read(output / 'COMPLETE.json') != receipt:
                raise ValueError('H100 重跑完成记录与审阅编号或执行状态不符')
        comparison = run_h9.model_metrics(output / 'with-igg/metrics.json')
        second_summary = run_h9.model_summary(scope, pair_counts, metrics, 1, comparison)
        validate_payload(second_summary)
        if rounds[1]['summary'] != second_summary:
            raise ValueError('模型复评记录与实际重跑统计不符')
        second = validate_decision(rounds[1]['answer']['decision'], 1)
    elif len(rounds) != 1 or record['tool_comparisons'] != 0:
        raise ValueError('此模型决定的执行记录不完整')

    if record['status'] == 'awaiting_acceptance':
        if record.get('approval_required') is not True or first['action'] != 'compare_igg':
            raise ValueError('待接受记录没有可执行建议')
    elif record['final_action'] != (second or first)['action']:
        raise ValueError('模型最终决定与审阅记录不符')

    print('H9 全量验收' if scope == 'full' else 'H9 限量联调证据，仅用于工程检查')
    print(f'审阅编号 {review_id}')
    print('FASTQ、BAM、轨道和基线通过。各文库读对数 ' + '，'.join(f'{sample} {count:,}' for sample, count in zip(SAMPLES, pair_counts)))
    print(f'首轮 {first["action"]}，{json.dumps(first["reason"], ensure_ascii=False)}')
    if comparison is not None:
        print('工具动作通过，本条记录新跑 MACS3' if fresh else '工具结果与复评已核对，本条记录复用了比较结果')
        print(f'候选峰数（两个目标重复）  {metrics["peak_counts"]} → {comparison["peak_counts"]}')
        for field, label in (('target_frip', '目标落峰比例（目标 1、2）'),
                             ('igg_overlap', 'IgG 落峰比例（每个 IgG 在目标 1、2 的峰内）')):
            before, after = (' / '.join(f'{value:.2%}' for value in result[field]) for result in (metrics, comparison))
            print(f'{label}  {before} → {after}')
        before, after = ('无可比峰' if value is None else f'{value:.2%}'
                         for value in (metrics['replicate_peak_jaccard'], comparison['replicate_peak_jaccard']))
        print(f'目标重复的峰区域重叠（Jaccard）  {before} → {after}')
        print(f'复评 {second["action"]}，{json.dumps(second["reason"], ensure_ascii=False)}')
    elif record['status'] == 'awaiting_acceptance':
        print('等待用户接受，当前记录尚无重跑与复评。')
    else:
        print('首轮复核已结束，当前记录没有发起工具重跑。')
    print('生物学判断留待 IGV 人工复核。')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument('--pairs-per-sample', type=int, help='检查限量联调证据')
    scope.add_argument('--h100', action='store_true', help='检查从 H100 H9 目录取回的全量资料')
    parser.add_argument('--review-id', help='指定审阅编号，默认检查最近写入的审阅记录')
    args = parser.parse_args()
    output = run_h9.OUTPUT / ('full' if args.pairs_per_sample is None else f'prefix-{args.pairs_per_sample}')
    if args.h100:
        output = H100_OUTPUT
    try:
        review_id = args.review_id
        if review_id is None:
            latest = max((output / 'reviews').glob('*.json'), key=lambda path: path.stat().st_mtime_ns, default=None)
            if latest is None:
                raise ValueError('当前范围还没有模型审阅记录')
            review_id = latest.stem
        check(output, args.pairs_per_sample, review_id, h100=args.h100)
    except (ValueError, OSError, KeyError, IndexError, TypeError) as exc:
        parser.exit(1, f'验收未完成。{exc}\n')


if __name__ == '__main__':
    main()
