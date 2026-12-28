"""The same contract runs on the workstation and inside the submitted zipapp."""

import re

if __package__:
    from .differential_design import digest, validate
else:
    from differential_design import digest, validate

WORKFLOW = 'matched-hg38-v1'
BRANCHES = ('filtered', 'unfiltered')
MARKS = {'H3K4me1': ['broad'], 'H3K27ac': ['broad', 'narrow']}
ROLES = ('target', 'igg')
SCALES = ('CPM', 'Spike-in')
REFERENCES = {
    'hg38-blacklist.v2.bed': '31c69342df43bbc19dd8ef2886611a8150cb53e90f341de14d30e742c9251737',
    'hg38-encode3-els.bed': '7a2355367781869440245b918c02483b56a53df9b5fb0f394d222628d9efeeaf',
}
HG38 = dict(
    zip(
        ('chr' + str(n) for n in [*range(1, 23), 'X', 'Y']),
        (
            248956422,
            242193529,
            198295559,
            190214555,
            181538259,
            170805979,
            159345973,
            145138636,
            138394717,
            133797422,
            135086622,
            133275309,
            114364328,
            107043718,
            101991189,
            90338345,
            83257441,
            80373285,
            58617616,
            64444167,
            46709983,
            50818468,
            156040895,
            57227415,
        ),
    )
)
SID = r'[a-zA-Z0-9][a-zA-Z0-9_.-]{0,107}'
HASH = r'[0-9a-f]{64}'


def mark(value):
    return next((name for name in MARKS if name.casefold() == value.strip().casefold()), '')


def index(i):
    # Never construct a result path from a sample name or an experimental label.
    return f'L{i + 1:02d}'


def method(target):
    return dict(
        version=WORKFLOW,
        reference='hg38_noalt',
        peak_modes=MARKS[target],
        primary='filtered',
        branches=list(BRANCHES),
        bin_bp=25,
        spike_reference=10000,
        qvalue=0.05,
        broad_cutoff=0.1,
        control='matched_IgG',
        motif_background='opposite_group_union',
        motif_window=200,
        references=REFERENCES,
    )


def check_samples(samples):
    formula = validate(samples)
    if len(samples) > 16:
        raise ValueError('一次配对分析最多选择 16 份目标样本。')
    target = samples[0]['target']
    if target not in MARKS or any(s['target'] != target for s in samples):
        raise ValueError('请分别选择 H3K4me1 或 H3K27ac，同一任务只分析一种靶点。')
    targets = {s['sample_id'].casefold() for s in samples}
    counts = {}
    for row in samples:
        sid, igg = row['sample_id'], row.get('control')
        if (
            not isinstance(igg, str)
            or not re.fullmatch(SID, igg)
            or igg.casefold() in targets
            or not re.fullmatch(HASH, str(row.get('digest', '')))
            or row['package_id'] != sid + '-' + row['digest'][:12]
        ):
            raise ValueError('样本、匹配 IgG 或交付版本无效。')
        folder, run = row['folder'], row['first_pass_run']
        if (
            folder
            and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}', folder)
            or run
            and (folder or not re.fullmatch(r'run-[0-9a-f]{12}', run))
        ):
            raise ValueError('无法确定配对交付的来源。')
        if row.get('duplicate_mode') not in ('mark', 'remove', 'original'):
            raise ValueError('请核对宿主重复处理方式。')
        for role, name in zip(ROLES, (sid, igg)):
            n = row.get(role + '_spike')
            if type(n) is not int or not 0 < n <= 10**10:
                raise ValueError(f'{name} 需要经核实的有效外标片段数（正整数）。')
            if counts.setdefault(name.casefold(), n) != n:
                raise ValueError(f'共用的 IgG {name} 填写了不同的外标片段数。')
            original = row.get(role + '_fragments')
            if type(original) is not int or original < 1:
                raise ValueError('配对交付缺少有效片段数。')
    return formula


def check_plan(plan):
    samples = plan['samples']
    formula = check_samples(samples)
    groups = [next(s['group'] for s in samples if s['side'] == k) for k in ('A', 'B')]
    if (
        plan.get('matched') != method(samples[0]['target'])
        or plan.get('stage') != 'differential'
        or plan.get('confirmed') is not True
        or plan.get('synthetic') is not False
        or plan.get('public_study')
        or plan['target'] != samples[0]['target']
        or plan['groups'] != groups
        or plan['formula'] != formula
        or digest(samples) != plan['design_digest']
        or samples != sorted(samples, key=lambda s: (s['side'], s['sample_id']))
    ):
        raise ValueError('配对分析的版本、分组、参考或参数与确认信息不符。')


def expected_files(samples):
    names = {
        'design.tsv',
        'libraries.tsv',
        'reference.chrom.sizes',
        'provenance.json',
        'README.md',
        'R_session.txt',
        'annotation_session.txt',
        'peak_calls.tsv',
    }
    for i, row in enumerate(samples):
        lib = index(i)
        for role in ROLES:
            base = f'filtered.{lib}.{role}'
            names.update({base + ext for ext in ('.bam', '.bam.bai', '.fragments.bed.gz')})
            for branch in BRANCHES:
                for scale in SCALES:
                    names.add(f'{branch}.{lib}.{role}.{scale}.bw')
        for branch in BRANCHES:
            for mode in MARKS[row['target']]:
                names.update({f'{branch}.{lib}.{mode}.{ext}' for ext in ('bed', 'xls', 'annotation.tsv')})
    for mode in MARKS[samples[0]['target']]:
        names.update(
            f'{mode}.{name}'
            for name in (
                'consensus_peaks.bed',
                'counts.tsv',
                'diff_peaks.tsv',
                'significant_peaks.tsv',
                'normalized_counts.tsv',
                'size_factors.tsv',
                'union_annotation.tsv',
                'group_A.bed',
                'group_B.bed',
                'motif_windows.tsv',
            )
        )
        for key in ['A', 'B', *map(index, range(len(samples)))]:
            names.update({f'{mode}.motif_{key}.tsv', f'{mode}.homer_{key}.tsv'})
    return names
