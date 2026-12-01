"""Prepare a local handoff for a validated paired find-peaks adjustment."""
from . import hospital_pair_review as pair_review
from .hospital_pair import CONTROL, TARGET


def peak_metrics(row):
    if not isinstance(row, dict):
        raise ValueError('缺少可核对的候选峰和落峰统计')
    metrics = {key: row.get(key) for key in ('peak_count', 'target', 'igg')}
    pair_review.validate_metrics(metrics)
    return metrics


def requested_change(run):
    review = run.get('track_review', {})
    advice = review.get('answer', {}).get('decision', {})
    threshold = advice.get('qvalue')
    if (run.get('sample_id') != TARGET or not run.get('paired_adaptive')
            or advice.get('action') != 'tune_igg_qvalue' or threshold not in pair_review.QVALUES):
        raise ValueError('这条记录没有可交接的找峰建议')
    evidence = review.get('evidence', {})
    before = peak_metrics(evidence.get('comparison', {}))
    old_q = evidence.get('settings', {}).get('qvalue')
    if old_q != 0.01:
        raise ValueError('找峰建议缺少原始阈值')
    return {'qvalue': threshold, 'before': {'qvalue': old_q, **before}}


def handoff_note(run):
    request = run.get('calculation_handoff')
    history = request is None
    if history:
        if not run.get('paired_rerun_accepted') or not run.get('track_review', {}).get('rerun'):
            raise ValueError('请先人工确认这项计算')
        request = requested_change(run)
    old = request['before']['qvalue']
    new = request['qvalue']
    run_id = run['id']
    return '\n'.join((
        f'# CUT&Tag 计算交接单 {run_id}', '',
        '此单用于追溯已完成的重算。' if history else '请在获准的可写计算位置完成此单。', '',
        f'- 目标样本 `{TARGET}`', f'- 匹配 IgG `{CONTROL}`',
        f'- 找峰阈值 q 从 {old:g} 改为 {new:g}', '',
        '用已登记的目标和 IgG 过滤 BAM、原参考及原参数运行 MACS3 BAMPE。仅调整上述 q 值。', '',
        '## 回传文件', '',
        '- 重算峰 BED、工具版本、实际参数、退出码和日志。峰使用 0 起点的半开区间。',
        '- 在 `run_manifest.tsv` 登记 `kind=rerun_peaks`，另用新的 `peak_set_id`。同时填参考、范围、IgG、峰型和 q 值。',
        f'- 在该行填 `source_run_id={run_id}`。随包保留原带 IgG 峰和它的统计。',
        '- 在 `peak_qc.tsv` 分别提供目标和 IgG 的峰数、落峰片段数、有效片段总数和落峰比例。', '',
        '资料齐后从样本库的导入入口查看前后结果。是否采纳由生信同学结合轨道复核。', '',
    ))
