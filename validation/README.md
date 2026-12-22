# v28 验收

在 Linux x86_64 上从本版本源码根目录运行。需要 Pixi、Bash、curl、GNU tar、sha256sum、pdfinfo（Poppler）和 DejaVu Sans。Pixi 默认在本目录的 `.pixi/envs/` 安装环境。安装时需要网络，测试使用本地生成的合成数据。测试会创建临时项目，运行时间取决于 CPU、内存、磁盘与并发任务。

```bash
bash install_envs.sh --locked
bash scripts/install_cytoscape_plot_env.sh
bash scripts/pathway_pub/install_pathway_pub_env.sh
bash validation/run_all.sh
```

脚本逐套检查，失败时返回非零并打印日志末尾。启动时打印日志目录，里面的 `status.txt` 记录每套退出状态，R 和 Python 工具的诊断信息保存在分开的日志中。定位单组问题可运行 `bash validation/run_all.sh core` 等命令。发布验收覆盖下表 7 组、37 套检查。每套都必须返回成功，报告跳过的套件会判为失败。

| 组 | 核对内容 |
| --- | --- |
| `slurm` | 校验两台 64 CPU 的资源换算、分配检查与节点内存限制、共享路径、单节点输入不可见时保护已有结果、配置优先级、任务落点、失败重试与续跑、完整和局部入口。常规测试不提交真实作业。 |
| `inputs` | 独立源码复制、已有目录保护、双端发现、切换参考与注释库、离线报告及覆盖保护、五个环境、样本与比较、设计预检、参考 ID、质控错误、Snakemake 的执行计划与续跑。包含真实多分块网络绘图，覆盖单节点、7 个模块和缺少第一个分块。调度测试在隔离目录用替身模拟部分工具，核对参数、依赖及失败恢复。 |
| `core` | 真实 samtools 索引、FastQC、fastp、HISAT2、featureCounts、MultiQC、DESeq2、严格质量报告，R1/R2 交换后的增量重算与干净目录对照，以及另一参考的 24 样本双因素实验。 |
| `statistics` | 独立与配对双因素交互、预过滤、零显著基因绘图、计数、表达矩阵、TMM、4 个设计下 77 个比较、ashr、主比较联合 BH、PCA 与图表。 |
| `annotation` | 模拟两套 mapper 输出，实际构建 OrgDb，单比较及交集 ORA 核对背景、方向、超几何概率、BH、空结果、绘图失败与恢复。 |
| `network` | WGCNA 软阈值、分块 TOM、模块与性状、剔除样本、固定模块的留一稳定性、hub 筛选、导出与局部重跑。 |
| `pathways` | 实际 fgsea、GSVA 和 limma，正反比较，通路筛选、合成 KGML/PNG 离线 Pathview 与发表图数据一致性。 |

## 在真实 Slurm 作业内核验

`bash validation/run_all.sh` 的 `slurm` 组使用隔离的 Slurm 命令替身和真实 Snakemake，无需队列。发布时另运行 `validation/slurm_live.py`，它需要真实的两节点资源分配、共享文件系统及已安装的核心工具。此测试创建一个新目录，内含两个独立的合成项目，原始数据总量很小。以下命令会占用计算资源，替换分区和路径后从源码目录执行。

```bash
export PIXI_BIN=/shared/bin/pixi
sbatch --wait --partition=your_partition --nodes=2 --ntasks-per-node=1 \
  --cpus-per-task=2 --mem=8G --time=01:00:00 \
  --output=/shared/work/slurm-v28-check-%j.log <<'JOB'
#!/bin/bash
set -euo pipefail
cd /shared/plant-rnaseq-pipeline
.pixi/envs/workflow/bin/python -u validation/slurm_live.py /shared/work/new-v28-check
JOB
```

站点采用默认内存时，去掉申请资源命令中的 `--mem=8G`，在 Python 命令后加 `--memory-mode internal`，并确保每节点默认配额至少为 8 GiB。

- 脚本在第一台分配节点运行本地基线，随后复用同一份分配运行双节点流程，核对实际节点与作业步记录、两节点任务时间重叠、各节点并发 CPU 和内存申请峰值、每一步资源和退出码。
- 两次都进行严格质控。比较原始计数、TPM、CPM、DESeq2 标准化计数、差异总表、逐比较差异表与 PCA 坐标的文件内容。随后检查双节点原样续跑、切换为本地模式、缺少 PCA 图时仅重新绘制。
- 本版发布测试使用同一云主机上隔离容器中的真实 Slurm 22.05.8 控制器与多个 slurmd 服务。该环境用于验证调度、错误处理和数值一致性。生产集群的文件系统吞吐、资源隔离、排队时间和物理节点加速比要在实际硬件上测量。

## 火山图验收

- `test_volcano.py` 验证配置、GFF3 与压缩 GTF、前导零、名称冲突和回退、名称表摘要、分组顺序、通路子集、增量重画及历史结果隔离。
- `volcano_verify.R` 检查阈值边界、效应为零、极小校正 P、长名称、重名、同分排序、非有限值与空表。`volcano_checks.py` 从原始统计表独立重算预期标注，并读取 SVG 散点坐标、PNG 文件头和 PDF 页数。
- `gsea_gsva_orchestration_v28.py` 实际执行 DESeq2、fgsea、GSVA 和 limma，覆盖正反比较、两套注释来源、KEGG、GO 和空集合。删除单图、变更拼图顺序或关闭标注均核对统计表未被改写。
- `v28_multifactor.py --test-report` 在新建的 24 样本模拟项目中追加完整报告测试。外部 mapper 的输出由 `volcano_report.py` 在隔离目录模拟。真实运行 OrgDb 构建、统计检验、火山图和质量检查。核对 21 个单图、3 个双页拼图、全部 27 个预览入口及未重复拟合的表达量矩阵。真实研究中请勿使用测试注释。

## v28 合成数据核对结果

- 绘图中断测试分别模拟样本关系图、比较热图、火山图和 OrgDB 图失败，逐次校验模型、PCA 坐标、样本相关性、各比较差异基因表及绘图数据的摘要。恢复时只启动相应绘图任务及依赖它的拼图。独立的 R 验证还核对 DESeq2 的 PCA 坐标与 VST 样本相关系数。

- 四样本测试把一个样本的双端列互换后，该样本计数从 800 变为 200，与新建项目重算一致。其他三个样本均为 800，BAM 未重建。此数值只适用于测试里的链特异构造。
- 独立的六样本测试有 1,500 个基因、192,127 对读段。44 个计算步骤和 1 个汇总步骤完成，原样续跑没有改写分析产物，严格质量检查 55 项通过。预设的 100 个上调、100 个下调均被检出且方向正确，另检出 1 个下调。该结果用于检查流程行为，不能作为实际研究的检出率或误报率估计。
- `validation/v28_multifactor.py` 使用另一套合成基因组、压缩 GTF、3 个带中文和空格的数据目录、6 个材料、2 个时间点、各 2 个独立重复。用每条原始 R1 的唯一前缀确定真实基因来源，按保留的片段逐项核对 24 × 1,200 个计数。比较 6 个材料内变化和 1 个变化之差，逐基因核对交互效应、热图样本范围、全部双端记录和报告刷新。可用 `.pixi/envs/workflow/bin/python validation/v28_multifactor.py --project /path/to/new-fixture` 保留测试项目。
- 统计对照见 [定量与差异分析](quant_de_results.md)。更换参考、物种、建库方法或统计设计后应重新核对结果。
- 实际生产规模的 eggNOG 5/7 搜索库、用户研究数据和在线 KEGG 下载不在测试中。真实研究需自行核实数据库版本、实验设计、重复独立性和质量阈值。

`mock_workflow_tools.py` 和 `pixi_fixture.py` 是测试辅助文件。`code_size.tsv` 是历史开发记录，未参与验收。
