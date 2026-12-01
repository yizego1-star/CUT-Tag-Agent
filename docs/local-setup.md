# 本地使用

## 导入已计算的结果

将一批获准使用的结果放在 `data/result_packages/<批次编号>/`，打开「样本库 → 导入计算结果」，点击「检查结果包」。先用仓库自带的 `examples/synthetic-demo/` 对照文件格式。表用 UTF-8 的 TSV，文件路径默认相对于同一结果包。

| 文件 | 常用列 |
| --- | --- |
| `samples.tsv` | `sample_id`、`role`（`target` 或 `igg`）、`control_id`、`reference`。匹配 IgG 用样本编号，缺项填 `NA`。可登记 `condition`、`biological_replicate`。 |
| `run_manifest.tsv` | `sample_id`、`kind`、`path`、`reference`、`scope`。批次共用的 `chrom_sizes` 行留空样本编号。全基因组结果用 `whole_genome`。 |
| `qc.tsv` | `sample_id`、`effective_fragments`，有外标时附 `spikein_fragments`。 |
| `peak_qc.tsv` | `peak_set_id`、`sample_id`、`peak_count`、`overlapping_fragments`、`total_fragments`、`frip`。每套峰分别记录目标和 IgG。 |

轨道用 `coverage` 登记，附 `normalization` 和 `bin_bp`。无 IgG 峰和带 IgG 峰分别用 `baseline_peaks` 和 `with_igg_peaks` 登记，附 `peak_set_id`、`control_id`、`peak_mode`、`qvalue`、`blacklist_applied`。双端 FASTQ 用 `fastq_r1` 和 `fastq_r2`，宿主 BAM 及索引用 `bam` 和 `bai`。热图用 `tss_heatmap`，矩阵用 `tss_matrix`。

| 下游 `kind` | 文件内容 |
| --- | --- |
| `replicate_qc` | TSV，含 `sample_a`、`sample_b`、`correlation` |
| `consensus_peaks`、`counts` | 统一峰 BED 的第四列为 `peak_id`。计数 TSV 第一列为同一个 `peak_id`，后面是各样本的原始整数计数。 |
| `diff_peaks` | TSV，含 `peak_id`、`log2FC`、`fdr`，可附 `contrast` |
| `peak_annotation`、`motif_enrichment` | 注释 TSV 含 `peak_id`、`region`、`nearest_gene`、`distance_to_tss`。Motif TSV 含 `motif`、`fdr`。 |

### 在自己的结果包上使用模型

导入、查看轨道和报告只在本机处理。需要模型复核时，用自己的 `.env` 配置并通过「接入设置」的连通检查。获得数据使用授权后，将范围登记到本机的 `.local/result_package_review_authorization.json`。下面的批次、样本、对照、服务地址和模型名应与获准使用的信息一致。

```json
{
  "schema": "cuttag_paired_qc_v1",
  "source": "explicit_user_reply",
  "package_id": "my-results",
  "sample_ids": ["my-target"],
  "control_id": "my-igg",
  "base_url": "https://your-model-provider.example/v1",
  "model": "your-model-name",
  "allowed": ["settings", "baseline", "spikein", "experiment_context", "comparison"]
}
```

可在结果页预览拟发送的统计。当前配对模型协议需要同口径的两条 BigWig、两套已计算候选峰、匹配 IgG 和登记过的 spike-in 信息。外标的 `spikein_addition_stage`、`spikein_dose_pg`、`spikein_cells_per_dose` 填在样本表，计数在 `qc.tsv`。模型复核使用统计摘要，身份、坐标、路径和原始文件留在本机。

## 基础分析

在项目根目录构建工具镜像。

```bash
docker build -t cuttag-deeptools:3.5.6 tools/deeptools
docker build -t cuttag-pipeline:2026-11-17 tools/pipeline
docker build -f tools/pipeline/Dockerfile.resume -t cuttag-pipeline-resume:2026-11-18 tools/pipeline
```

将获准使用的样本放入 `data/private/<样本ID>/`。文件名中的 `<样本ID>` 与目录名一致。

| 输入 | 本地相对路径 |
| --- | --- |
| 双端 FASTQ | `raw/<样本ID>_1.fq.gz`、`raw/<样本ID>_2.fq.gz` |
| 已过滤和去重的 BAM | `processed/<样本ID>.hg38.dedup.bam` 及同名 `.bai` |
| 可选质控报告 | `qc/fastp.json`、`qc/summary.tsv` |
| 可选文件清单和核对记录 | `provenance/source_manifest.json`、`provenance/verification.json` |

样本配套参考放入 `data/support/<样本ID>/`。流程需要匹配的 `reference/hg38/hg38.bam-compatible.chrom.sizes`、`annotation/gencode.v44.genes.bam-compatible.bed` 和完成核对后的 `provenance/reference_compatibility.json`。FASTQ 入口另需完整的 `reference/hg38/bowtie2/hg38_noalt.*.bt2`。以同一参考组装核对 BAM、索引和注释。网页支持从 FASTQ 开始。已有 BAM 可通过本地 API 发起基础分析。

用 `python3 app.py` 启动网页。独立本地任务记录保存在 `outputs/web_runs/`，分析结果保存在 `outputs/`。

例如从本地样本 `my-sample` 的已有 BAM 开始，不请求模型。

```bash
curl -fsS http://127.0.0.1:8766/api/runs \
  -H 'Content-Type: application/json' \
  -d '{"sample_id":"my-sample","mode":"pipeline","source":"bam","model_review":false}'
```

`tools.resume_pipeline` 用于从已停止的 FASTQ 任务的可验证 BAM 检查点续跑。独立 Spike-in 轨道入口见 `python3 -m tools.spikein_track --help`。

## 模型与配对复核

可将 `.env.example` 复制为本机私有 `.env`，填写自己的 HTTPS 服务地址、模型名称和 API Key。接入设置里的连通测试使用合成摘要。使用真实摘要前需确认服务和数据的适用授权，再打开 `CUTTAG_ALLOW_MINIMAL_SUMMARY`。完整质控复核另外核对 `.local/` 中的样本、服务地址、模型和字段组。字段定义见 `cuttag_web/qc_evidence.py` 与 `cuttag_web/hospital_pair_review.py`。

配对入口使用两个本地固定角色 ID，`paired-target` 和 `paired-igg`。将通过核对的输入和清单放在 `data/support/paired-case/`，共享参考放在 `data/support/shared-reference/`。运行 `python3 -m tools.prepare_hospital_pair inventory` 先检查登记，使用 `pilot` 或 `full` 生成候选峰与轨道。当前配对页面还需要本地登记的 `spikein-context.json` 和两份历史 Spike-in 轨道。输入清单、角色校验与产物约定见下列实现。

- [清单和计算入口](../tools/prepare_hospital_pair.py)
- [配对网页证据](../cuttag_web/hospital_pair.py)

## 公开 H9 开发流程

`tools/run_h9.py` 保留了从 FASTQ 到候选峰和 IgG 对照比较的专用流程。参考与 FASTQ 需另行准备。公开数据来源为 [GSE200768](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200768)。

准备该流程所需的下载与校验清单后，可运行 `python3 -m tools.run_h9 --pairs-per-sample 100000 --compare-tools` 做限量工程检查。该入口需要上述 Docker 镜像、共享 hg38 参考及 `data/public/GSE200768_H9_H3K4me1/` 下的本地 FASTQ 和清单。输入检查及文件布局见 [H9 入口](../tools/run_h9.py)。

## 浏览器检查

`tests/browser_smoke.cjs` 检查空样本库时的导航、任务状态与响应式布局。先启动空白项目，再准备 Playwright 和 Chromium。

```bash
npm install --prefix .local/web-qa playwright
.local/web-qa/node_modules/.bin/playwright install chromium
node tests/browser_smoke.cjs
```

可用 `CUTTAG_TEST_URL` 指定测试服务，用 `CUTTAG_BROWSER_PATH` 选择已有 Chromium。其他浏览器脚本用于特定工具或既有运行记录的复查，其中早期区域试跑脚本依赖历史界面入口。
