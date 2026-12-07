# CUT&Tag 工作台

生信同学打开「样本库 → 院内待补」，可按测序名核对分组、登记新找到的独立样本、附实验记录并导出核对表。团队私下提供实验目录，核对可离线完成。同步计算输入后，可以先检查两组设计，再确认提交超算。 [实验核对与超算部署指南](docs/超算工作台部署.md)

「样本库 → 公开验收」可让 Agent 从公开双端 FASTQ 起步，在超算计算两组 H3K27ac 的差异峰与 Motif、GO 富集，自动收回结果。每组有两个生物学重复。 [公开验收步骤](docs/超算工作台部署.md#用公开真实数据验收)

在自己的电脑上连接超算，同步交付，查看质控、IGV 轨道、候选峰和项目报告。Agent 可提交已登记样本的首算和双样本共同峰计数，并自动核验与收包。模型依据获准的质控统计给出建议，人工确认后提交超算重跑，再查看两轮结果。

## 1. 下载并启动

**Windows 10 / 11（64 位 Intel 或 AMD）**　拿到团队的 Windows 工作台 ZIP，右键选「全部解压」，在解压后的文件夹双击「启动工作台.cmd」。浏览器会自动打开。点「接入设置 → 超算连接」，填自己的用户名，按提示输入密码和验证码。看到「超算已连接」后点「刷新同步」。下次双击同一个文件。只核对分组可以直接打开「样本库 → 院内待补」。

团队版已包含运行环境、超算地址和结果目录。公开版供试用及配置。[下载 Windows 公开版](https://github.com/yizego1-star/CUT-Tag-Agent/releases/tag/windows-portable-v1)

**Mac 或 Linux**　准备 Git、Python 3.9+、OpenSSH 和浏览器，然后运行下方命令。

```bash
git clone https://github.com/yizego1-star/CUT-Tag-Agent.git
cd CUT-Tag-Agent
./start.sh --demo
```

打开终端显示的地址，可查看合成轨道、峰比较和报告。按 `Ctrl+C` 结束演示。已有仓库时，可在仓库目录运行 `git pull --ff-only` 更新。

## 2. 配置团队交付目录

在仓库根目录建好本机配置目录。

```bash
mkdir -p .local
```

将团队提供的配置保存为 `.local/supercomputer_results.json`。如果只读取已经完成的交付，可用下面的结构。把示例路径换成团队给出的**超算端共享绝对路径**。

```json
{
  "directory": "/shared/cuttag/demo_project/results",
  "additional_deliveries": []
}
```

每位同学用自己的账号读取团队授予访问权限的 `directory`。同步会检查这个目录和它的直接子目录。已经放在其他位置的完整交付，可将每个包所在的目录填入 `additional_deliveries`。使用同一个交付包编号可以确认读取的是同一版本。 [首算与重跑配置示例](examples/supercomputer_results.example.json)

## 3. 用自己的 SSH 账号连接

1. 在仓库目录运行 `./start.sh`。打开终端显示的地址，进入「接入设置」。默认端口是 `8766`，端口被占用时可用 `./start.sh --port 8767`。
2. 新电脑若尚未信任超算主机，可先在终端用下面的格式连接。用团队提供的指纹核对提示，确认后按 `Ctrl+C` 回到网页。

   ```bash
   ssh -NT -p 22 your_account@hpc.example.org
   ```

   在「接入设置」的「SSH 配置」填写相同的主机、端口和自己的账号。

   ```sshconfig
   Host cuttag
       HostName hpc.example.org
       User your_account
       Port 22
   ```

3. 点击「保存并连接」。按提示分别输入自己的 SSH 密码和验证码。登录后检查页面显示的账号和交付目录。
4. 打开「导入计算结果」并点「刷新同步」。在「样本库」打开已有交付，核对目标样本、匹配 IgG 和包编号，再查看质控、峰和 IGV 轨道。

## 4. 使用模型复核和计算

使用最新版组内配置包部署后，在「接入设置 → 模型服务」核对团队模型，填自己的 API Key，点「验证并保存密钥」。通过后回到工作台即可复核已授权的交付摘要。首算、共同峰计算和重跑使用团队提供的 Slurm 配置及获准的提交目录。 [上手指南、验收步骤和自动化范围](docs/超算工作台部署.md)

在「分析工作台 → 多样本差异分析」选择同靶点样本，填写每组的独立生物样本编号，核对后点「确认并提交超算」。Agent 自动完成片段计数、DESeq2 检验、已知 Motif 和 GO 生物过程富集，结果回到同一页面。可以在「样本库 → 模拟验收」点「运行合成验收」检查个人账号和工具。[多样本部署步骤](docs/超算工作台部署.md#多样本差异分析)

## 开发检查

```bash
python3 -B -m unittest discover -s tests
```

仓库包含应用源码、合成示例和测试。真实数据留在超算，团队配置、`.env`、模型授权文件和运行记录留在各自获准的环境。前端随附的 IGV.js 使用 [MIT 许可证](web/dist/vendor/igv-3.8.9-LICENSE.txt)。
