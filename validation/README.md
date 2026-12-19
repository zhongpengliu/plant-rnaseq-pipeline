# v25 验收

在 Linux x86_64 上从本版本源码根目录运行。需要 Pixi、Bash、curl、GNU tar、sha256sum、pdfinfo（Poppler）和 DejaVu Sans。Pixi 默认在本目录的 `.pixi/envs/` 安装环境。安装时需要网络，测试使用本地生成的合成数据。测试会创建临时项目，运行时间取决于 CPU、内存、磁盘与并发任务。

```bash
bash install_envs.sh --locked
bash scripts/install_cytoscape_plot_env.sh
bash scripts/pathway_pub/install_pathway_pub_env.sh
bash validation/run_all.sh
```

脚本逐套检查，失败时返回非零并打印日志末尾。启动时打印日志目录，里面的 `status.txt` 记录每套退出状态，R 和 Python 工具的诊断信息保存在分开的日志中。定位单组问题可运行 `bash validation/run_all.sh core` 等命令。发布验收覆盖下表全部组。

| 组 | 核对内容 |
| --- | --- |
| `inputs` | 五个环境、样本与比较、设计预检、参考 ID、质控错误、Snakemake 的执行计划与续跑。包含真实多分块网络绘图，覆盖单节点、7 个模块和缺少第一个分块。调度测试在隔离目录用替身模拟部分工具，核对参数、依赖及失败恢复。 |
| `core` | 真实 samtools 索引、FastQC、fastp、HISAT2、featureCounts、MultiQC、DESeq2、严格质量报告，以及 R1/R2 交换后的增量重算与干净目录对照。 |
| `statistics` | 计数、表达矩阵、TMM、4 个设计下 77 个比较、ashr、主比较联合 BH、PCA 与图表。 |
| `annotation` | 模拟两套 mapper 输出，实际构建 OrgDb，单比较及交集 ORA 核对背景、方向、超几何概率、BH、空结果、绘图失败与恢复。 |
| `network` | WGCNA 软阈值、分块 TOM、模块与性状、剔除样本、固定模块的留一稳定性、hub 筛选、导出与局部重跑。 |
| `pathways` | 实际 fgsea、GSVA 和 limma，正反比较，通路筛选、合成 KGML/PNG 离线 Pathview 与发表图数据一致性。 |

## v25 合成数据核对结果

- 四样本测试把一个样本的双端列互换后，该样本计数从 800 变为 200，与新建项目重算一致。其他三个样本均为 800，BAM 未重建。此数值只适用于测试里的链特异构造。
- 独立的六样本测试有 1,500 个基因、192,127 对读段。40 个任务完成，原样续跑没有改写分析产物，严格质量检查 54 项通过。预设的 100 个上调、100 个下调均被检出且方向正确，另检出 1 个下调。该结果用于检查流程行为，不能作为实际研究的检出率或误报率估计。
- 统计对照见 [定量与差异分析](quant_de_results.md)。更换参考、物种、建库方法或统计设计后应重新核对结果。
- 实际生产规模的 eggNOG 5/7 搜索库、用户研究数据和在线 KEGG 下载不在测试中。真实研究需自行核实数据库版本、实验设计、重复独立性和质量阈值。

`mock_workflow_tools.py` 和 `pixi_fixture.py` 是测试辅助文件。`code_size.tsv` 是历史开发记录，未参与验收。
