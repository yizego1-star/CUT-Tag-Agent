"""Fixed, identifier-free model inputs for the registered target and IgG pair."""
from math import isfinite
import re


SCHEMA = 'cuttag_paired_qc_v1'
AUTH_GROUPS = {'settings', 'baseline', 'spikein', 'experiment_context', 'comparison'}
DELIVERY_SCHEMA = 'cuttag_delivered_pair_qc_v1'
DELIVERY_GROUPS = AUTH_GROUPS - {'spikein'}
PENDING = {'target_antibody', 'biological_replicates', 'control_design', 'igv_review', 'spikein_quantitation'}
VERIFICATION_PROMPT = ('experiment_context 中的 confirmed 表示人员已核对该项。将核对状态与实际峰和片段统计一起考虑。'
                       '仅凭核对状态不能推断抗体名称、独立样本数量、图像结论或科学验收。')
PEAK_SETS_PROMPT = (
    'baseline 的 peak_count 是目标样本未使用 IgG 对照找出的目标峰数，'
    'comparison 的 peak_count 是同一目标样本使用 IgG 对照找出的目标峰数。'
    '两者都是目标样本的候选峰，不是分别对 IgG 样本找出的峰数。'
    '未使用 IgG 对照不代表峰数为零，也不代表没有 IgG 片段。'
    'target.frip 和 igg.frip 分别是目标片段和 IgG 片段落入该套目标峰的比例。'
    '输入未提供 IgG 样本单独找峰的数量，不能声称 IgG 样本的峰从无到有或从零增加。'
    '这里没有提供用于组间差异的统计检验结果。描述变化时使用升高或降低，'
    '不要判断是否达到统计显著性，也不要把峰数或落峰比例的变化写成统计学显著。'
)
QVALUES = (0.005, 0.02)
SYSTEM = """你负责复核一组 CUT&Tag 目标与匹配 IgG。用中文具体说明已知结果支持什么，以及下一步需要什么。
settings 描述已经完成的候选窄峰试算。baseline 是无 IgG 找峰。target 和 igg 分别代表目标和对照的双端片段数及落在候选峰内的比例。
若选择 compare_igg，本地程序会读取已算好的 IgG 对照结果，并将它作为 comparison 给你复评。两套峰的范围不同，单凭峰数或落峰比例不能宣布哪套科学上更好。结合 IgG 背景、目标信号保留和待做的人工 IGV 检查。匹配关系已知，实验对照设计细节可能待确认。
当前 CPM 用于浏览。Spike-in 是历史过滤计数，标称用量相同也不能消除投入量和计数口径的不确定性。不要将 CPM 与历史 Spike-in 差异归因于标准化，也不要因定量未确认而阻止观察性的候选峰复核。不要编造实验信息。
只输出 JSON，恰好六项：action（keep、request_evidence 或 compare_igg）、bin_size（null）、assessment（中文评估）、reason（中文理由）、missing_information（只填 experiment_context 中确有必要且为 unconfirmed 的字段名）、evidence_used（实际引用的输入组名）。keep 表示保留供探索。request_evidence 需指出至少一个影响下一步的待确认项。只有首轮可选 compare_igg，复评必须引用 comparison。不要输出命令、路径或额外参数。"""


def qvalue_options(current):
    candidates = (float(f'{current / 2:.8g}'), min(1.0, float(f'{current * 2:.8g}')))
    return tuple(q for q in candidates if q > 0 and q != current)


def review_prompt(payload, adaptive=False, *, trial=False):
    remaining = ', '.join(sorted(pending_fields(payload)))
    missing = (f'missing_information 仅可从本次待核对项中选必要的英文原字段名 {remaining}，无项目时填写 []。'
               if remaining else '本次待核对项为空，missing_information 填 []，选择非 request_evidence 的动作。')
    if payload['data_source'] == DELIVERY_SCHEMA:
        if adaptive:
            old = payload['settings']['qvalue']
            if 'rerun' in payload['comparison']:
                return (
                    '超算找峰和结果回传均已完成。baseline 是未使用 IgG 对照的目标峰，comparison 是使用 IgG 对照的目标峰，'
                    'comparison.rerun 是同一批片段重跑的结果。比较两轮带 IgG 的峰数、目标和 IgG 落峰比例。'
                    '放宽阈值时目标落峰比例有增加，或收紧阈值时 IgG 落峰比例有下降，且目标仍有落峰，才可倾向新版。'
                    '解释信号与背景的取舍，科学验收留给人工。已执行的 q 值可在理由中引用。'
                    '只输出六字段 JSON。action 可填 keep、prefer_rerun 或 request_evidence。bin_size 填 null。'
                    'assessment 和 reason 各用一句中文说明依据，引用关键数值。直接给结果。'
                    'missing_information 填必要的待核对字段。'
                    'evidence_used 至少包含 baseline 和 comparison，可含 settings、experiment_context。'
                    f'{VERIFICATION_PROMPT}{missing}')
            choices = ' 或 '.join(f'{q:g}' for q in qvalue_options(old))
            phase = (f'用户请求一次参数敏感性试算。根据现有统计选一个可以验证的方向及阈值 {choices}，说明预期变化和代价。'
                     if trial else f'根据证据可保留、补证据，或建议一次阈值试算，可选 q 为 {choices}。')
            phase += '可选动作 keep、request_evidence、tune_igg_qvalue。'
            return (f'复核真实 CUT&Tag 配对交付。baseline 是未使用 IgG 对照的目标峰，comparison 是使用 IgG 对照的目标峰，原 q={old:g}。'
                    f'{phase}只改带 IgG 找峰的 q，其余设置和有效片段保持一致。科学验收留给人工。'
                    '根据数据独立决定。确认前不会执行。只发七个字段的 JSON 对象。action 填所选动作，bin_size 填 null，'
                    'qvalue 只在建议试算时填数值，其余填 null。assessment 和 reason 用中文，引用实际数值。'
                    'evidence_used 至少含 baseline 和 comparison，可含 settings、experiment_context。'
                    f'{VERIFICATION_PROMPT}{missing}')
        return (
            '用中文复核一组 CUT&Tag 目标与匹配 IgG。baseline 是未使用 IgG 对照的目标峰，comparison 是使用 IgG 对照的目标峰；'
            '两套使用同一对双端片段。settings 是这次交付的实际参数。结合两套峰数、目标落峰比例和 IgG 落峰比例，说明信号保留和背景降低的取舍。'
            '轨道按 settings.normalization 缩放，用于浏览。跨样本外标可比性需另核对。实验背景以 experiment_context 为准。勿编造信息或据单个指标宣布科学验收。'
            '只输出含六项的 JSON 对象。action 填 keep 或 request_evidence。bin_size 填 null。assessment 和 reason 用中文。'
            'evidence_used 至少包含 baseline 和 comparison，可同时引用 settings 和 experiment_context。'
            f'{VERIFICATION_PROMPT}{missing}'
            'request_evidence 需指出至少一项影响下一步的证据。'
        )
    if adaptive:
        screen = payload['comparison'].get('igv_screen')
        igv = ('comparison.igv_screen 是启动时已准备好的全基因组区域统计。igv_examples_reviewed 是另有人工查看记录的窗口数，0 表示仅做自动统计。'
               'removed 是原无 IgG 峰与任一带 IgG 峰完全不重叠的区间，overlaps_controlled 是其余原峰。'
               'target_higher、igg_higher 分别是对应峰内均值至少为另一轨道 2 倍，similar 表示两者均未达到 2 倍。'
               'target_local_peak 是 target_higher 中目标还至少为等长相邻侧翼平均值 2 倍的个数。'
               '这些是用于阈值探索的 CPM 分组。抗体、重复及实验记录的未知项留到生信验收，勿要求用户补资料后才能继续动作。'
               '如果当前统计没有支持重跑的收益，选择 keep 并解释数值依据。' if screen else '')
        evidence = sorted(AUTH_GROUPS | ({'igv_screen'} if igv else set()))
        pending_action = '' if screen else '、request_evidence'
        phase = ('已经重跑一次。comparison.rerun 是实际新结果。'
                 f'action 只可选 keep（保留原结果）、prefer_rerun（新版在明确指标上有收益）{pending_action}。'
                 'qvalue 填 null。对照写清目标与 IgG 的落峰比例怎样变化和代价。'
                 '如果有 igv_changes，removed_now_overlapping 是原先完全被筛掉后来与新峰重叠的区间；'
                 'overlapping_now_missing 是原先和带 IgG 峰重叠、重跑后完全不重叠的区间。结合这两组的目标局部峰与 IgG 偏强数说明取舍。'
                 'median_igg_cpm_in_rerun_overlap 与 igv_screen.overlaps_controlled.median_igg_cpm 按同一方法统计重跑前后的原峰重叠队列。'
                 if 'rerun' in payload['comparison'] else
                 f'action 可选 keep、compare_igg、tune_igg_qvalue{pending_action}。'
                 'keep 是完成复核后保留当前结果。compare_igg 是比较已有的无 IgG 和带 IgG 候选峰，引用 baseline 与 comparison，解释两套结果的差异。'
                 '只有存在可检验的问题和两套峰的具体数据依据时才选 tune_igg_qvalue。'
                 '调参时 qvalue 只可选 0.005（检验能否进一步减少 IgG 背景）或 0.02（检验能否保留更多目标信号），其他动作填 null。'
                 '理由写出依据、预期变化和要检查的取舍。信息不足或现有结果已足够时直接停止。')
        return (f'你复核已有 CUT&Tag 候选窄峰，两份 BAM 和匹配 IgG 固定。baseline 为未使用 IgG 对照的目标峰，comparison 为使用 IgG 对照的目标峰，q=0.01。'
                f'只允许改变带 IgG 找峰的 MACS3 q 值，最多真跑一次。{igv}{phase}'
                '不得把峰变多、变少或 FRiP 单项变化当作科学验收。对照目标信号保留与 IgG 背景的取舍。'
                'Spike-in 定量待确认，与本次候选峰阈值探索无关。禁止推断实验事实、输出命令或路径。'
                '只输出一个 JSON 对象，恰好七项：action、bin_size（null）、qvalue、assessment、reason、missing_information、evidence_used。'
                f'assessment 和 reason 都写中文。evidence_used 必须引用 comparison，可附加 igv_screen（如有）。'
                f'组名只可选 {", ".join(evidence)}。'
                f'{VERIFICATION_PROMPT}{missing}')
    actions = ['keep', 'request_evidence']
    if 'comparison' not in payload:
        actions.append('compare_igg')
    evidence = sorted(AUTH_GROUPS.intersection(payload))
    return (SYSTEM + f'\n本轮 action 可选 {", ".join(actions)}。evidence_used 只能从 {", ".join(evidence)} 选取组名。'
            f'{VERIFICATION_PROMPT}{missing}')


def peak_metrics(pair, key):
    return {'peak_count': pair['peak_counts'][key],
            **{role: {'fragments': pair['fragments'][role],
                      'frip': pair['fragment_overlap'][role][key]['fraction']} for role in ('target', 'igg')}}


def make_payload(pair):
    spike = pair['spikein']
    settings = pair['peak_settings']
    if settings['mode'] != 'exploratory_narrow' or settings['blacklist_filter'] != 'not_applied':
        raise ValueError('配对找峰设置与已登记的复核基线不符')
    return {
        'data_source': SCHEMA,
        'settings': {'bin_bp': pair['bin_size'], 'qvalue': settings['qvalue'],
                     'peak_mode': 'narrow', 'normalization': 'CPM', 'blacklist_applied': False},
        'baseline': peak_metrics(pair, 'baseline'),
        'spikein': {'addition_stage': spike['addition_stage'], 'dose_pg': spike['dose_pg'],
                    'cells_per_dose': spike['cells_per_dose'], 'actual_counts_known': spike['actual_cell_counts'] is not None,
                    **{role: spike['historical_fragments'][role] for role in ('target', 'igg')}},
        'experiment_context': {'matched_igg': 'confirmed', **{key: 'unconfirmed' for key in sorted(PENDING)}},
    }


def compare_pair(pair, decision):
    if decision['action'] != 'compare_igg':
        return None
    return {'action': 'compare_igg', **peak_metrics(pair, 'with-igg')}


def adaptive_payload(pair):
    payload = {**make_payload(pair), 'comparison': compare_pair(pair, {'action': 'compare_igg'})}
    if pair.get('igv_screen'):
        payload['comparison']['igv_screen'] = pair['igv_screen']
        payload['experiment_context']['igv_review'] = screen_status(pair['igv_screen'])
    return payload


def pending_fields(payload):
    return {key for key in PENDING if payload['experiment_context'].get(key) == 'unconfirmed'}


def screen_status(screen):
    return 'exploratory_reviewed' if screen['igv_examples_reviewed'] else 'automated_screened'


def validate_igv(screen, peak_count):
    fields = {'ratio_threshold', 'igv_examples_reviewed', 'removed', 'overlaps_controlled'}
    categories = {'target_higher', 'igg_higher', 'similar', 'unscored'}
    if (not isinstance(screen, dict) or set(screen) != fields or screen['ratio_threshold'] != 2
            or type(screen['igv_examples_reviewed']) is not int or not 0 <= screen['igv_examples_reviewed'] <= 100):
        raise ValueError('IGV 探索复核汇总格式无效')
    for group in ('removed', 'overlaps_controlled'):
        row = screen[group]
        counts = categories | {'total', 'target_local_peak'}
        medians = {'median_target_cpm', 'median_igg_cpm'}
        if (not isinstance(row, dict) or set(row) != counts | medians
                or any(type(row[key]) is not int or not 0 <= row[key] <= peak_count for key in counts)
                or any((row[key] is not None if row['total'] == row['unscored'] else
                        type(row[key]) not in (int, float) or not 0 <= row[key] <= 1e6) for key in medians)
                or sum(row[key] for key in categories) != row['total'] or row['target_local_peak'] > row['target_higher']):
            raise ValueError('IGV 峰区间计数不一致')
    if screen['removed']['total'] + screen['overlaps_controlled']['total'] != peak_count:
        raise ValueError('IGV 复核汇总与原始候选峰数不一致')


def validate_igv_changes(changes, screen):
    groups = {'removed_now_overlapping': 'removed', 'overlapping_now_missing': 'overlaps_controlled'}
    categories = {'target_higher', 'igg_higher', 'similar', 'unscored'}
    fields = categories | {'total', 'target_local_peak'}
    median_key = 'median_igg_cpm_in_rerun_overlap'
    if not isinstance(changes, dict) or set(changes) != set(groups) | {median_key}:
        raise ValueError('新阈值的 IGV 区间比较缺失')
    for key, group in groups.items():
        row = changes[key]
        if (not isinstance(row, dict) or set(row) != fields
                or any(type(row[field]) is not int or not 0 <= row[field] <= screen[group][field] for field in fields)
                or row['total'] != sum(row[field] for field in categories) or row['target_local_peak'] > row['target_higher']):
            raise ValueError('新阈值的 IGV 区间统计不一致')
    def scored(row):
        return row['total'] - row['unscored']

    count = scored(screen['overlaps_controlled']) + scored(changes['removed_now_overlapping']) - scored(changes['overlapping_now_missing'])
    value = changes[median_key]
    if (count == 0 and value is not None) or (count > 0 and (type(value) not in (int, float) or not 0 <= value <= 1e6)):
        raise ValueError('新阈值的 IgG 区间信号中位数无效')


def validate_delivery(payload, adaptive=False):
    if set(payload) != {'data_source', *DELIVERY_GROUPS}:
        raise ValueError('超算交付包的复核摘要字段不符合约定')
    settings = payload['settings']
    if (not isinstance(settings, dict) or set(settings) != {'bin_bp', 'qvalue', 'peak_mode', 'normalization', 'blacklist_applied'}
            or type(settings['bin_bp']) is not int or not 0 < settings['bin_bp'] <= 10000
            or type(settings['qvalue']) not in (int, float) or not 0 < settings['qvalue'] <= 1
            or settings['peak_mode'] not in ('narrow', 'broad') or settings['normalization'] not in ('CPM', 'Spike-in')
            or (settings['blacklist_applied'] is not None and type(settings['blacklist_applied']) is not bool)):
        raise ValueError('超算交付包的轨道或找峰参数无效')
    validate_metrics(payload['baseline'])
    comparison = payload['comparison']
    if not isinstance(comparison, dict) or comparison.get('action') != 'compare_igg':
        raise ValueError('超算交付包缺少带 IgG 候选峰的复核统计')
    exclude = {'action', 'rerun'} if adaptive else {'action'}
    validate_metrics({key: value for key, value in comparison.items() if key not in exclude})
    if any(comparison[role]['fragments'] != payload['baseline'][role]['fragments'] for role in ('target', 'igg')):
        raise ValueError('两套候选峰对应的片段总数不一致')
    validate_experiment_context(payload['experiment_context'])
    if adaptive and 'rerun' in comparison:
        rerun = comparison['rerun']
        if not isinstance(rerun, dict) or rerun.get('qvalue') not in qvalue_options(settings['qvalue']):
            raise ValueError('超算回传阈值与基线不匹配')
        validate_metrics({k: v for k, v in rerun.items() if k != 'qvalue'})
        if any(rerun[role]['fragments'] != comparison[role]['fragments'] for role in ('target', 'igg')):
            raise ValueError('超算回传的有效片段数与首包不一致')


def validate_experiment_context(actual, igv='unconfirmed'):
    expected = {'matched_igg': 'confirmed', **dict.fromkeys(PENDING, 'unconfirmed'), 'igv_review': igv}
    if (not isinstance(actual, dict) or set(actual) != set(expected)
            or any(state != expected[key] and (key not in PENDING or state != 'confirmed')
                   for key, state in actual.items())):
        raise ValueError('配对复核实验状态不符合约定')


def validate_payload(payload, adaptive=False):
    if isinstance(payload, dict) and payload.get('data_source') == DELIVERY_SCHEMA:
        return validate_delivery(payload, adaptive)
    fields = {'data_source', *(AUTH_GROUPS - {'comparison'})}
    if (not isinstance(payload, dict) or set(payload) not in (fields, fields | {'comparison'})
            or payload['data_source'] != SCHEMA):
        raise ValueError('配对复核摘要字段不符合约定')
    if payload['settings'] != {'bin_bp': 25, 'qvalue': 0.01, 'peak_mode': 'narrow', 'normalization': 'CPM', 'blacklist_applied': False}:
        raise ValueError('配对复核参数与已校验试算不符')
    igv = 'unconfirmed'
    metrics = payload['baseline']
    validate_metrics(metrics)
    if adaptive and 'comparison' not in payload:
        raise ValueError('自动调参需要已完成的带 IgG 对照基线')
    if 'comparison' in payload:
        comparison = payload['comparison']
        if not isinstance(comparison, dict) or comparison.get('action') != 'compare_igg':
            raise ValueError('配对复评类型不符合约定')
        excluded = {'action', 'rerun', 'igv_screen'} if adaptive else {'action'}
        validate_metrics({key: value for key, value in comparison.items() if key not in excluded})
        if adaptive and 'igv_screen' in comparison:
            validate_igv(comparison['igv_screen'], metrics['peak_count'])
            igv = screen_status(comparison['igv_screen'])
        if any(comparison[role]['fragments'] != metrics[role]['fragments'] for role in ('target', 'igg')):
            raise ValueError('两套候选峰对应的片段总数不一致')
        if adaptive and 'rerun' in comparison:
            rerun = comparison['rerun']
            if not isinstance(rerun, dict) or rerun.get('qvalue') not in QVALUES:
                raise ValueError('新候选峰的调参阈值无效')
            excluded_rerun = {'qvalue'}
            if 'igv_screen' in comparison:
                validate_igv_changes(rerun.get('igv_changes'), comparison['igv_screen'])
                excluded_rerun.add('igv_changes')
            validate_metrics({key: value for key, value in rerun.items() if key not in excluded_rerun})
            if any(rerun[role]['fragments'] != metrics[role]['fragments'] for role in ('target', 'igg')):
                raise ValueError('新候选峰与原峰使用的配对片段总数不一致')
    validate_experiment_context(payload['experiment_context'], igv)
    spike = payload['spikein']
    if (not isinstance(spike, dict) or set(spike) != {'addition_stage', 'dose_pg', 'cells_per_dose', 'actual_counts_known', 'target', 'igg'}
            or spike['addition_stage'] != 'after_fragmentation' or spike['dose_pg'] != 1 or spike['cells_per_dose'] != 200000
            or type(spike['actual_counts_known']) is not bool
            or any(type(spike[role]) is not int or not 0 <= spike[role] <= 10**9 for role in ('target', 'igg'))):
        raise ValueError('配对复核 Spike-in 摘要不符合约定')


def validate_metrics(metrics):
    if (not isinstance(metrics, dict) or set(metrics) != {'peak_count', 'target', 'igg'}
            or type(metrics['peak_count']) is not int or not 0 <= metrics['peak_count'] <= 10**9):
        raise ValueError('配对复核的候选峰计数无效')
    for role in ('target', 'igg'):
        values = metrics[role]
        if (not isinstance(values, dict) or set(values) != {'fragments', 'frip'}
                or type(values['fragments']) is not int or not 0 < values['fragments'] <= 10**9
                or type(values['frip']) not in (int, float) or not 0 <= values['frip'] <= 1 or not isfinite(values['frip'])):
            raise ValueError('配对复核的片段计数或落峰比例无效')


def resolve_evidence_groups(keys, payload):
    """Accept references to existing subfields and store their stable display group."""
    resolved = []
    for key in keys:
        if not isinstance(key, str):
            raise ValueError('配对复核只允许引用已提供的证据')
        if key == 'igv_screen':
            key = 'comparison.igv_screen'
        path = key.split('.')
        value = payload
        if path[0] not in AUTH_GROUPS:
            raise ValueError('配对复核只允许引用已提供的证据')
        for part in path:
            if not isinstance(value, dict) or part not in value:
                raise ValueError('配对复核只允许引用已提供的证据')
            value = value[part]
        group = 'igv_screen' if path[:2] == ['comparison', 'igv_screen'] else path[0]
        if group not in resolved:
            resolved.append(group)
    return resolved


def validate_decision(value, payload, adaptive=False):
    fields = {'action', 'bin_size', 'assessment', 'reason', 'missing_information', 'evidence_used'}
    rerun = payload.get('comparison', {}).get('rerun') if adaptive else None
    actions = {'keep', 'request_evidence'}
    if adaptive:
        fields.add('qvalue')
        actions.add('prefer_rerun' if rerun else 'tune_igg_qvalue')
        if not rerun and payload['data_source'] != DELIVERY_SCHEMA:
            actions.add('compare_igg')
        if 'igv_screen' in payload.get('comparison', {}):
            actions.discard('request_evidence')
    else:
        actions.add('compare_igg')
    if rerun and isinstance(value, dict) and set(value) == fields - {'qvalue'}:
        value = {**value, 'qvalue': None}
    if (not isinstance(value, dict) or set(value) != fields or value['bin_size'] is not None
            or not isinstance(value['action'], str) or value['action'] not in actions
            or any(not isinstance(value[key], str) or not 1 <= len(value[key].strip()) <= 2000 for key in ('assessment', 'reason'))):
        raise ValueError('配对复核的模型回复格式无效')
    if 'comparison' in payload:
        text = re.sub(r'[\s,，]', '', value['assessment'] + '。' + value['reason']).lower()
        misleading = (
            r'(?:baseline|基线).{0,18}(?:无|没有|不存在|未出现)igg峰',
            r'(?:comparison|比较组).{0,18}(?:出现|有|检出|检测到)igg峰',
            r'igg峰(?:数|数量)?.{0,45}(?:baseline|基线).{0,8}(?:的|为|是|=)?(?:0|零)(?:\D|$)',
        )
        zero_baseline = (payload['baseline']['peak_count'] > 0 and re.search(
            r'(?:baseline|基线)(?:的)?(?:目标|候选)?峰(?:数|数量)?(?:为|是|等于|=)(?:0|零)(?:\D|$)', text))
        if zero_baseline or any(re.search(pattern, text) for pattern in misleading):
            raise ValueError('模型混淆了是否使用 IgG 对照与 IgG 样本的峰，请按两套目标峰重新解释')
        counts = {(payload['baseline']['peak_count'], payload['comparison']['peak_count'])}
        if rerun:
            counts.add((payload['comparison']['peak_count'], rerun['peak_count']))
        reported = re.findall(r'(?:峰数|峰数量|peak_count)(?:从|由)(\d+)(?:下降|降低|减少|降|增加|上升|升|变化)(?:至|到|为)?(\d+)', text)
        if any((int(before), int(after)) not in counts for before, after in reported):
            raise ValueError('模型引用的前后峰数与交付统计不一致')
        known_counts = {payload['baseline']['peak_count'], payload['comparison']['peak_count']}
        if rerun:
            known_counts.add(rerun['peak_count'])
        stated_counts = re.findall(
            r'(?:峰数|峰数量|peak_count)(?:为|是|等于|=|:|：|约)?(\d+)(?![\d.万千百%])', text)
        if any(int(count) not in known_counts for count in stated_counts):
            raise ValueError('模型引用的峰数与交付统计不一致')
        significance = re.sub(r'(?:无|没有|尚无)证据(?:表明|证明)[^。；]{0,60}统计学.{0,4}(?:显著|意义)', '', text)
        if re.search(r'统计学.{0,4}(?:显著|意义)|统计(?:上|学上)?显著|差异显著|p值.{0,10}显著性|'
                     r'(?:峰数|peak_count|frip|落峰比例).{0,30}(?:未显著|不显著)|'
                     r'(?:未|未能|不)(?:达到|达|满足)(?:统计学)?显著(?:性)?(?:水平|标准)', significance):
            raise ValueError('当前输入没有提供组间差异的统计显著性检验')
    missing, evidence = value['missing_information'], value['evidence_used']
    pending = pending_fields(payload)
    if (not isinstance(missing, list) or any(not isinstance(key, str) or key not in pending for key in missing)
            or len(set(missing)) != len(missing) or (value['action'] == 'request_evidence' and not missing)):
        raise ValueError('模型所请求的信息超出当前待确认范围')
    available = AUTH_GROUPS.intersection(payload)
    has_igv_screen = adaptive and 'igv_screen' in payload.get('comparison', {})
    if (has_igv_screen or rerun) and isinstance(evidence, list):
        evidence = resolve_evidence_groups(evidence, payload)
        if has_igv_screen:
            available.add('igv_screen')
        value = {**value, 'evidence_used': evidence}
    if (not isinstance(evidence, list) or not evidence or any(not isinstance(key, str) or key not in available for key in evidence)
            or len(set(evidence)) != len(evidence)):
        raise ValueError('配对复核只允许引用已提供的证据')
    cited_comparison = 'comparison' in evidence or ('igv_screen' in evidence and not rerun)
    if ('comparison' in payload and (not cited_comparison or (not adaptive and value['action'] == 'compare_igg'))
            or (value['action'] == 'compare_igg' or payload['data_source'] == DELIVERY_SCHEMA) and 'baseline' not in evidence):
        raise ValueError('比较仅可执行一次，且必须引用已提供的峰证据')
    if adaptive:
        tuning = value['action'] == 'tune_igg_qvalue'
        old_q = payload['settings']['qvalue']
        if rerun and type(value['qvalue']) in (int, float) and value['qvalue'] in (old_q, rerun['qvalue']):
            value = {**value, 'qvalue': None}
        choices = qvalue_options(old_q) if payload['data_source'] == DELIVERY_SCHEMA else QVALUES
        if (tuning and (type(value['qvalue']) not in (int, float) or value['qvalue'] not in choices)) or (not tuning and value['qvalue'] is not None):
            raise ValueError('调参只能选择允许的 q 值，结束动作不可再改参数')
        if value['action'] == 'prefer_rerun':
            previous = payload['comparison']
            moves_in_goal_direction = (rerun['igg']['frip'] < previous['igg']['frip'] if rerun['qvalue'] < old_q else
                                       rerun['target']['frip'] > previous['target']['frip'])
            if rerun['qvalue'] > old_q and 'igv_changes' in rerun:
                moves_in_goal_direction = moves_in_goal_direction and rerun['igv_changes']['removed_now_overlapping']['target_higher'] > 0
            if not moves_in_goal_direction or not rerun['target']['frip']:
                raise ValueError('实际统计没有支持新阈值的预期收益')
    return value
