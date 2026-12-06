"""Paths and labels for the supporting files included in the result delivery."""

SAMPLE_REPORTS = {
    'fastp': ('fastp_json', 'qc/fastp.json', 'fastp JSON'),
    'fastp_html': ('fastp_html', 'qc/fastp.html', 'fastp 报告'),
    'alignment_qc': ('flagstat', 'alignment/flagstat.txt', 'SAMtools 比对统计'),
    'bowtie2_log': ('supporting_file', 'alignment/bowtie2.log', 'Bowtie 2 比对日志'),
    'fragment_count': ('supporting_file', 'fragments/count.txt', '有效片段计数'),
    'fastp_log': ('supporting_file', 'qc/fastp.log', 'fastp 日志'),
    'fastqc_before_log': ('supporting_file', 'qc/raw.fastqc.log', '清理前 FastQC 日志'),
    'fastqc_after_log': ('supporting_file', 'qc/clean.fastqc.log', '清理后 FastQC 日志'),
    'coverage_log': ('supporting_file', 'signal/bamCoverage.log', 'BigWig 运行日志'),
}
for phase, remote_phase, location, stem in (
    ('before', 'raw', 'raw', '{id}_{mate}'), ('after', 'clean', 'clean', '{id}.R{mate}.clean'),
):
    for mate in (1, 2):
        for extension in ('html', 'zip'):
            key = f'fastqc_{phase}_r{mate}_{extension}'
            path = f'qc/{location}/{stem.replace("{mate}", str(mate))}_fastqc.{extension}'
            label = f'{"清理前" if phase == "before" else "清理后"} FastQC R{mate} {extension.upper()}'
            SAMPLE_REPORTS[key] = (f'fastqc_{remote_phase}_{extension}', path, label)

PACKAGE_REPORTS = {
    'multiqc': ('multiqc_report', 'multiqc/multiqc_report.html', 'MultiQC 汇总报告'),
    'multiqc_fastqc': ('fastqc_multiqc_data_txt', 'multiqc/multiqc_data/multiqc_fastqc.txt', 'MultiQC 质控数据表'),
    'multiqc_log': ('supporting_file', 'multiqc/multiqc_data/multiqc.log', 'MultiQC 日志'),
    'tss_matrix': ('heatmap_matrix', 'signal/TSS.matrix.gz', 'TSS 热图矩阵'),
    'average_signal': ('average_signal', 'signal/average_signal.tsv', 'TSS 平均信号表'),
    'homer_with_igg': ('supporting_file', 'motif/with_IgG/homer/knownResults.txt', 'HOMER 原始表（带 IgG）'),
    'homer_without_igg': ('supporting_file', 'motif/without_IgG/homer/knownResults.txt', 'HOMER 原始表（无 IgG）'),
    'analysis_environment': ('supporting_file', 'provenance/analysis.explicit.txt', '分析工具版本清单'),
    'annotation_environment': ('supporting_file', 'provenance/annotation.explicit.txt', '注释工具版本清单'),
    'r_session': ('supporting_file', 'provenance/R_session.txt', 'R 会话和软件包版本'),
    'reference_index': ('supporting_file', 'reference/bowtie2_index.txt', '参考索引记录'),
    'sources': ('supporting_file', 'provenance/sources.tsv', '工具和参考来源'),
    'sample_command': ('supporting_file', 'provenance/scripts/sample.sh', '质控与比对参数记录'),
    'downstream_command': ('supporting_file', 'provenance/scripts/downstream.sh', '找峰与信号参数记录'),
    'annotation_command': ('supporting_file', 'provenance/scripts/annotation.R', '峰注释参数记录'),
    'delivery_notes': ('supporting_file', 'README.md', '计算与交付说明'),
    'comparison_report': ('comparison_html', 'comparison.html', '样本对比报告（Quarto）'),
    'source_manifest': ('', 'source-run_manifest.tsv', '超算原始交付清单'),
}
