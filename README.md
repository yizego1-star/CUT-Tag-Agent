# CUT&Tag Agent

在本地网页接收 CUT&Tag 计算交付，查看样本质控、候选峰和 IGV 轨道。模型可依据获准的统计提出复核建议，由使用者确认计算任务。

- 导入单个样本或批量导入 Excel、CSV 和 TSV 样本表。
- 比较目标与匹配 IgG，查看黑名单过滤前后的 CPM 和 Spike-in 轨道。
- 按独立生物学重复分组，用统一峰集做 DESeq2 差异分析，并查看峰注释、Motif 和 GO 富集。
- 核对交付清单、任务进度和重跑前后的结果，在同一位置比较多条 IGV 轨道。

## 本地启动

Mac 或 Linux 需要 Git、Python 3.9+ 和浏览器。使用 SSH 同步交付时还需要 OpenSSH。

```bash
git clone https://github.com/yizego1-star/CUT-Tag-Agent.git
cd CUT-Tag-Agent
./start.sh --demo
```

打开终端显示的地址，即可查看合成样本的轨道和报告。已有仓库可运行 `git pull --ff-only` 更新。

Windows 64 位可从 [GitHub Actions](https://github.com/yizego1-star/CUT-Tag-Agent/actions/workflows/windows-portable.yml?query=branch%3Amain) 下载最近一次成功运行的 `CUTTag-Windows-x64` 构建产物。下载后展开压缩文件，双击 `启动工作台.cmd`。首次体验也可使用 [Windows 首版安装包](https://github.com/yizego1-star/CUT-Tag-Agent/releases/tag/windows-portable-v1)。

## 配置与验证

使用真实结果时，按[本地部署指南](docs/超算工作台部署.md)配置自己的 SSH 账号、获准访问的交付目录和模型。补充配置可参考[示例](examples/supercomputer_results.example.json)。提交计算前，按实验记录核对 IgG 匹配、外标和生物学重复。

```bash
python3 -B -m unittest discover -s tests
```

仓库包含源码、公开 hg38 参考注释、合成演示和测试。实验数据、运行产物和凭据保存在使用者的授权环境。随附的 IGV.js 使用 [MIT 许可证](web/dist/vendor/igv-3.8.9-LICENSE.txt)。
