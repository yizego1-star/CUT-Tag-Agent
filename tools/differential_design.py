"""Shared checks before submitting and before counting biological samples."""

import hashlib
import json
import re


UNKNOWN_VALUES = {
    'na',
    'n/a',
    'none',
    'null',
    'unknown',
    'unconfirmed',
    '待确认',
    '未知',
    '待核对',
    '未确认',
    '无',
    '-',
    '?',
}


def digest(samples):
    return hashlib.sha256(json.dumps(samples, sort_keys=True).encode()).hexdigest()


def validate(samples):
    fields = (
        'sample_id',
        'side',
        'group',
        'biological_replicate',
        'batch',
        'condition',
        'target',
        'antibody',
        'protocol',
    )
    if not isinstance(samples, list) or len(samples) < 4:
        raise ValueError('每组至少需要两份独立生物样本')
    for s in samples:
        if s.get('confirmed') != 'yes':
            raise ValueError('请核对每份样品的原始来源与分组')
        for key in fields:
            v = s.get(key)
            if (
                not isinstance(v, str)
                or not v.strip()
                or v != v.strip()
                or len(v) > 160
                or v.casefold() in UNKNOWN_VALUES
                or any(ord(c) < 32 for c in v)
            ):
                raise ValueError('请填全样本分组、独立来源编号、处理、批次、抗体和方案')
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,90}', s['sample_id']):
            raise ValueError('测序编号无效')
    for key in ('sample_id', 'biological_replicate'):
        if len({s[key].casefold() for s in samples}) != len(samples):
            raise ValueError('测序编号或独立来源编号重复。请合并同源技术重复，并核对独立培养或取样记录')
    if {s['side'] for s in samples} != {'A', 'B'}:
        raise ValueError('请选择两个组')
    pair = [[s for s in samples if s['side'] == key] for key in ('A', 'B')]
    if min(map(len, pair)) < 2:
        raise ValueError('每组至少需要两份独立生物样本')
    if any(len({s[k].casefold() for s in samples}) != 1 for k in ('target', 'antibody', 'protocol')):
        raise ValueError('请选择靶点、抗体和实验方案一致的样本')
    if len({s.get('duplicate_mode', '') for s in samples}) > 1:
        raise ValueError('宿主重复处理方式不一致或未登记。请使用同一处理方式的原交付样本。')
    if any(len({s[k] for s in group}) != 1 for group in pair for k in ('condition', 'group')):
        raise ValueError('每组内部的处理条件和组名需要一致')
    if pair[0][0]['group'].casefold() == pair[1][0]['group'].casefold():
        raise ValueError('两个比较组需要不同组名')
    batches = [{s['batch'] for s in group} for group in pair]
    total = len(set.union(*batches))
    if not set.intersection(*batches) or total + 1 >= len(samples):
        raise ValueError('批次与分组无法分开估计，或缺少可估计的重复')
    return '~ batch + side' if total > 1 else '~ side'
