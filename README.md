# CUT&Tag Agent

用本地网页导入 CUT&Tag 计算结果、查看质控和 IGV 轨道、下载报告，并按授权范围使用模型复核。也支持本地工具流程。

- 从双端 FASTQ 或已有 BAM 开始，用 fastp、Bowtie 2、SAMtools、deepTools 和 MACS3 生成质控、CPM 轨道和候选峰。
- 比较目标与匹配 IgG。模型可以根据结构化质控摘要建议调整 MACS3 的 q 值。人工确认后最多重跑一次，保留两轮记录。
- 导入计算同学交回的结果包，检查输入和缺项，预览注释和差异表，下载样本或项目报告。
- 在浏览器里查看 BigWig、BED 与重算前后的对照。科学判读需要结合实验设计和人工复核。

## 本地启动

需要 Git 和 Python 3.9 或更高版本。以下命令会打开可直接使用的合成演示，查看轨道和报告只需 Python。

```bash
git clone https://github.com/yizego1-star/CUT-Tag-Agent.git
cd CUT-Tag-Agent
python3 -B app.py --demo
```

打开[合成结果页](http://127.0.0.1:8766/#result-packages/synthetic-demo/synthetic-target)。可查看两条轨道、带和不带 IgG 的峰数与落峰比例、合成注释表以及项目报告。网页在各自电脑运行，停止时按 `Ctrl+C`。

已有仓库时在该目录运行 `git pull --ff-only`。使用自己的结果包时，放入 `data/result_packages/<批次编号>/`，打开「样本库 → 导入计算结果」。结果包格式、模型和 Docker 工具的用法见[本地使用说明](docs/local-setup.md)。

## 代码与验证

| 路径 | 内容 |
| --- | --- |
| `app.py`、`cuttag_web/` | 本地 API、任务编排、质控与模型复核 |
| `web/dist/` | 原生网页和随附的 IGV.js |
| `tools/` | 容器配方、分析脚本和本地工具入口 |
| `tests/` | 合成输入测试与浏览器检查 |

```bash
python3 -m unittest discover -s tests -v
```

仓库提供项目源码和合成演示。真实测序数据、参考文件、运行结果、授权记录和凭据保存在各自本地。随附的 IGV.js 使用 [MIT 许可证](web/dist/vendor/igv-3.8.9-LICENSE.txt)。
