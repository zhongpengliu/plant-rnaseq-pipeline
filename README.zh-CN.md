# 植物转录组 RNA-seq 流程 v28

英文总览见 [README.md](README.md)。本页为完整中文说明。

**v28 新增 [火山图、自动标注与多组拼图](docs/volcano.md)**。DESeq2 自动输出基因图。启用 GSEA 和 GSVA 后，分别输出 NES 与评分差火山图。打开 `final_results/report.html` 可切换比较、查看拼图或下载完整名称表。

## 一个项目一份源码

每个项目只分析一套参考基因组。源码放在项目的 `pipeline/`，项目根目录保存 `config.yaml`、`samples.tsv` 和 `contrasts.tsv`。换植物时用同一发行包新建项目，在配置中换参考和物种相关参数，按实际实验填写样本和比较。无需改源码、维护物种列表、安装旧版本或复制旧项目结果。

### 已有测序数据目录

在包含原始数据的目录执行以下命令。首次初始化只需 Bash、Python 3 与 Git。已下载压缩包的用户可直接将解压后的源码目录命名为 `pipeline`，省略克隆步骤。

```bash
cd /data/experiment
git clone --depth 1 --branch v28 https://github.com/zhongpengliu/plant-rnaseq-pipeline.git pipeline
bash pipeline/new_project.sh --existing . --dry-run
bash pipeline/new_project.sh --existing .
```

原有数据可保留在各自子目录。`--existing` 先校验发布文件，再补齐缺失的项目文件。若源码被修改或下载不完整，初始化会停止。现有配置会保留，请核对其字段和版本。预览初始化使用 `--dry-run`，不会写文件。

### 新建空白项目

在已下载的源码目录运行以下命令。选择这条路径即可，无需重复上面的初始化。

```bash
bash new_project.sh /data/experiment
cd /data/experiment
```

程序按 `SHA256SUMS.txt` 校验并复制发布文件到 `pipeline/`，排除本地环境、结果、日志、私有配置及 Git 历史。样本表和比较表只有表头。默认配置保留参数，长注释见 [完整中文模板](config/config.example.yaml)。初始化时加 `--full-comments` 可保留完整注释。

### 安装、填表与启动

以下命令从项目目录执行。需 Linux x86_64 及 [Pixi](https://pixi.sh/)，可用 `PIXI_BIN` 指定程序路径。首次安装需要联网。

```bash
bash pipeline/install_envs.sh --locked
bash pipeline/check_envs.sh
bash pipeline/metadata.sh --config config.yaml --discover --raw-dir . --dry-run
bash pipeline/metadata.sh --config config.yaml --discover --raw-dir .
```

1. 在 `config.yaml` 填写项目名、实际建库方向、`reference.genome`、`reference.annotation` 和资源预算。基因组与 GFF3/GTF 必须匹配。路径相对于配置文件所在目录解析。核对 fastp 日志和建库接头。若高丰度转录本被误推断为接头，可设 `fastp.detect_adapter_for_pe: false` 关闭额外推断，仍保留重叠修剪。
2. 核对 `metadata/samples.draft.tsv`，补充真实分组和协变量后将确认内容保存为 `samples.tsv`。可直接手填，跳过发现命令。自动发现递归识别双端命名，默认留空 `condition`。缺端、重复使用或多条候选会中止。技术 lane 请先按生物样本合并。示例见 [文件名及分组](config/README.md#fastq-discovery)。
3. 在 `contrasts.tsv` 填写确实需要的比较。分子相对分母的正效应表示上调。要判断不同材料随时间的变化是否不同，请使用 [交互设计](#交互设计)，不能仅比较两个显著基因名单。
4. 核对 `resources` 的各规则内存。下面示例使用已分配的单节点资源，按实际调整。检查通过再运行。最后两条命令进行独立质量检查并将本次结论写入汇总报告。

```bash
bash pipeline/run.sh --config config.yaml --core-only --local --cores 64 --memory-gb 256 --dry-run
bash pipeline/run.sh --config config.yaml --core-only --local --cores 64 --memory-gb 256
bash pipeline/check_quality.sh --config config.yaml --core-only
bash pipeline/run.sh --config config.yaml --report-only
```

`--core-only` 从双端 FASTQ 跑到表达矩阵、样本关系与差异分析。去掉该选项可运行配置中启用的全部模块，质检也要选择相同范围。默认 `annotation_mode: none`。有匹配数据库时可以选 `eggnog5`、`eggnog7` 或 `both`，并补齐所选库路径、物种分类和 OrgDB 信息。依赖注释的富集、通路和 Hub 分析需要先启用注释。只做 WGCNA 建网可保持 Hub 关闭。

### 交互设计

`~ condition` 适用于单因素比较。加性设计可写 `~ batch + condition`。两因素实验可用 `~ genotype * time`，见 [样本示例](config/samples.interaction.example.tsv) 和 [比较示例](config/contrasts.interaction.example.tsv)。比较表中 `factor=time`、`numerator=late`、`denominator=early`、`by=genotype` 时有两种读法。

| at | baseline | 在 log2 尺度上估计的效应 |
| --- | --- | --- |
| B | 留空 | B 晚期 − B 早期 |
| B | A | (B 晚期 − B 早期) − (A 晚期 − A 早期) |

同一个体跨时间重复取样时，应记录全局唯一的个体编号。对于个体嵌套在材料内的完整配对，可设 `design: '~ subject + genotype * time'`、`biological_unit: subject`、`paired_within: time`。该模型支持材料内的时间变化及变化之差。不同时间点若取自独立植株，不能仅按相同重复号配对。预检会检查独立重复、混杂、设计矩阵秩和剩余自由度。每组两个独立重复是默认下限，仍须评估统计功效。

`differential_expression.prefilter` 可按总计数、达到指定计数的样本数过滤或关闭预过滤。默认总计数 ≥ 21。保留原始 log2FC 和可选收缩值。每个比较默认按 `padj < 0.05` 且 `|log2FC| ≥ 1` 选 DEG。`primary_comparisons` 可预先指定跨比较的联合 BH 校正范围，另输出 `padj_primary`。逐比较图表和下游模块不会自动切换至联合校正。

### Slurm 多节点

同一项目只启动一次。各节点须以相同的绝对路径访问源码、环境、输入及项目输出。以下示例用两台节点，每台 64 CPU、256 GiB。样本间并行，全部 BAM 就绪后统一计数与建模。

```bash
bash pipeline/run.sh --config config.yaml --core-only --slurm \
  --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --memory-mode internal --dry-run
```

核对后把 `--dry-run` 换成 `--wait` 提交并等待完成。`internal` 适用于禁止显式申请内存的集群，流程按内部预算限制并发并检查站点实际配额。默认 `explicit` 会显式向 Slurm 申请内存。详见 [Slurm 指南](docs/slurm.md)。

### 首先看哪些结果

```text
experiment/
├── pipeline/                 本项目独立源码与安装的环境
├── config.yaml
├── samples.tsv
├── contrasts.tsv
├── metadata/                 可选草稿
├── logs/
├── results/                  完整分析、中间产物、质量核验与运行记录
└── final_results/
    ├── report.html           离线打开，检索比较、浏览图和表
    ├── README.txt
    ├── manifest.json         来源和文件校验值
    ├── 01_QC/
    ├── 02_Expression/
    ├── 03_Sample_relationship/
    ├── 04_DEG/
    │   ├── <比较名>/         tested_genes、all、up、down、summary、火山图、标注清单、热图
    │   └── _panels/<组名>/   多页 PDF、逐页 PNG/SVG 和比较索引
    ├── 05_Annotation/        按选中的数据库分开保存
    ├── 06_Venn_UpSet/
    ├── 07_GO_KEGG/
    ├── 08_GSEA_GSVA/         GSEA、GSVA 统计表，各自的 volcano/ 和 volcano_panels/
    ├── 09_Pathways/
    ├── 10_WGCNA/
    ├── 11_Hub_genes/
    └── 12_Statistics/        比较与样本汇总、基因名称、过滤、设计矩阵和比较权重
```

`05` 至 `11` 只汇总当前启用且产出文件的模块。`tested_genes.tsv` 包括预过滤后进入模型的基因，部分行的 padj 可能为 NA。`all.tsv` 仅含通过当前阈值的 DEG，`up.tsv` 与 `down.tsv` 按方向拆开。无 DEG 时保留表头和说明图。离线分享请整体复制 `final_results/`，先检查样本名、路径等隐私信息。

核心或完整运行成功时默认生成汇总。`final_results: false` 可关闭自动生成。局部运行后请用相同配置续跑核心或完整流程，以确认结果一致。`--report-only` 检查最近一次成功运行的范围与配置、样本及比较表摘要，还会比对参考和原始读段的路径、大小、修改时间及可选基因名称表的文件摘要。若上次汇总内有人手动增加或修改文件，程序会停止替换，请先另存。独立质检与来源记录见 [质量核验](docs/quality.md)。

### 火山图如何设置

基因图使用所选的原始或收缩 log₂FC，GSEA 使用 NES，GSVA 使用 limma 估计的评分差。三者纵轴均为 −log₁₀（校正 P 值）。基因的倍数阈值不参与通路筛选。通路图需要配置注释库、开启 `gsea_gsva.enabled`、填写 `gsea_gsva.comparisons` 并运行完整流程。

- 每侧默认最多标注 4 个显著项。`volcano.labels_per_direction: 0` 关闭标注。基因优先读取可选的 `volcano.gene_names` 表，再读取参考 GFF3/GTF，缺失或冲突时显示 ID。通路使用统计表中的名称。
- 两项及以上比较默认按 2 列 × 3 行分页。`volcano.groups` 可设置具名分组和顺序。各组在所有页共享坐标，方法、注释来源和集合分开绘制。配置示例、标注规则和具体路径见[火山图指南](docs/volcano.md)。

### 作图中断后如何续跑

样本统计、各比较的差异表与火山图分开生成。字体或图形设备出错时，先查看 `logs/volcano/`、`logs/deseq2.plot.log` 或 `logs/de.<比较名>.figures.log`，解决问题后重新执行原命令。无需删除模型和数值表，也无需使用 `--force-all`。如果 PCA 坐标表为空，请先查看 `logs/sample_statistics.log`。

## 范围与边界

本公开源码包提供流程程序、可复用配置模板、轻量校验脚本和文档。它**不含** FASTQ、基因组 FASTA/GTF、比对索引、eggNOG 数据库、真实测序产物、分析表格、私有报告、pixi / Python 运行环境或凭据。

`/path/to/genome.fa`、`/path/to/project`、`CHANGE_ME`、`your_partition` 都是未配置的占位符，不是可运行的假数据路径。请先把源码复制到可写工程，填写模板（见 [config/README.md](config/README.md)），安装文档中的工具，再做环境和预运行检查。仅有模板并不等于已经完成一个项目。本版本不声称可一键复现任何私有研究、不做湿实验验证，也不保证不存在任何软件错误。

第三方工具保留各自许可证和引用要求，见 [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md)。版本演进见 [VERSIONING.md](VERSIONING.md)。环境与验收边界见 [PORTABILITY_VALIDATION.md](PORTABILITY_VALIDATION.md)。模块输入/输出契约见 [MODULE_INTERFACE.md](MODULE_INTERFACE.md)。

## 模块总览

| 阶段 | 主要工具 | 启用后的输出（位于项目目录下） |
| --- | --- | --- |
| 参考处理 | gffread、最长 CDS 选择、`map_fasta_ids` | `results/reference/` |
| 质控与清洗 | FastQC、fastp、MultiQC | `results/qc/` |
| 比对 | HISAT2、samtools | `results/aligned/` |
| 定量 | featureCounts、edgeR TMM 辅助脚本 | `results/quanti/` |
| 差异分析 | DESeq2 | `results/de/` |
| 功能注释 | 可选 eggNOG 5、eggNOG 7 或两版，按版本构建 OrgDB | `results/annotations/` |
| 交集图 | Venn / UpSet | `results/venn/` |
| ORA 富集 | clusterProfiler（GO / KEGG，含交集富集） | `results/enrichment/` |
| GSEA / GSVA | Wald `stat` 排序的 fgsea，标准化表达量的 GSVA + limma | `results/gsea_gsva/` |
| Pathview 通路图 | pathview（首次需要访问 KEGG） | `results/pathways/` |
| 发表级通路示意图 | 离线 matplotlib 矢量图 | `results/pathways_pub/` |
| 共表达 | 单块或分块 WGCNA、性状相关、Cytoscape 导出、同心环网络、hub 注释 | `results/wgcna/` |

下游筛选默认使用 `padj < 0.05` 且 `|log2FC| >= 1`，可在 `config.yaml` 中修改。WGCNA 独立过滤原始 counts 再建网，默认采用 signed 网络。

## 流程结构

[中文矢量路线图](docs/assets/plant_rnaseq_workflow_zh.svg) · [高清 PNG](docs/assets/plant_rnaseq_workflow_zh.png)

![v28 从测序数据和参考文件到样本质控、差异分析与可选模块的技术路线](docs/assets/plant_rnaseq_workflow_zh.png)

基因计数分别供差异分析和 WGCNA 使用。功能注释从参考序列提取的蛋白开始。富集、通路图或 Hub 注释需要相应的基因映射。上图按模块归类，实际执行顺序由 Snakemake 依据数据依赖决定。

唯一分析入口是 `run.sh`。`install_envs.sh` 与 `check_envs.sh` 管理五个 pixi 环境（`workflow`、`tools`、`r`、`eggnog5`、`eggnog7`）。发表级通路图使用独立的 `.venv_pathway_pub`，由 `scripts/pathway_pub/install_pathway_pub_env.sh` 创建，不得写入任何 pixi 环境前缀。`new_project.sh` 初始化项目内源码和配置。`metadata.sh --discover` 仅写样本草稿，其他模式见 `bash pipeline/metadata.sh --help`。`check_run.sh` 做运行后的轻量文件检查。

Snakemake 规则在 `rules/*.smk`。失败后可用同一条 `run.sh` 命令续跑。`--dry-run` 只做计划，但仍可能在项目目录写入 `.snakemake`，请不要在已冻结的正式结果树上直接预运行。

可选绘图环境从 `pipeline/` 内安装。

```bash
bash scripts/install_cytoscape_plot_env.sh
bash scripts/pathway_pub/install_pathway_pub_env.sh
```

## 常用 `--*-only` 运行模式

这些选项互斥。除核心模式外，局部模式要求文档所述的上游文件已经存在，不会启动全量原始数据重跑。

| 选项 | 运行内容 | 典型前提 |
| --- | --- | --- |
| （无） | 按 `config.yaml` 启用的完整 DAG | 已填写配置、FASTQ 和参考 |
| `--core-only` | 核心流程至 DESeq2 和作图 | 双端 FASTQ、参考、设计表 |
| `--report-only` | 重新生成离线报告和汇总文件 | 最近一次为成功的核心或完整流程，输入和配置保持一致 |
| `--eggnog5-only` | eggNOG 5 注释与 OrgDB 图 | 参考处理得到的蛋白 FASTA |
| `--eggnog7-only` | eggNOG 7 注释与 OrgDB 图 | 参考处理得到的蛋白 FASTA |
| `--orgdb-only {eggnog5\|eggnog7\|both}` | 重建 OrgDB / 作图 | 已有 mapper 注释文件 |
| `--venn-only` | Venn / UpSet | 差异比较表 |
| `--enrichment-only` | ORA 富集及交集作图 | 差异表 + OrgDB |
| `--intersection-enrichment-only` | 仅交集富集 | 差异表 + OrgDB |
| `--gsea-gsva-only` | GSEA 与 GSVA | `normalized_counts.tsv`、比较表、OrgDB 映射；需填写 `gsea_gsva.comparisons` |
| `--pathway-only` | Pathview 与官方热图 | 差异表 + KO 映射；首次下载 KEGG 底图需要外网 |
| `--pathway-pub-only` | 离线发表级矢量示意图 | 已有 `results/pathways/{eggnog5,eggnog7}/{contrast}/gene_ko.tsv` 和 `pathway_genes.tsv` |
| `--wgcna-only` | 建网 + 性状 + 可选作图 | `results/quanti/genes.counts.tsv`、样本表和性状表；`wgcna.enabled: true` |
| `--wgcna-export-only` | Cytoscape 导出（作图视配置而定） | `network.rds` 与分块 TOM |
| `--wgcna-figures-only` | 仅同心环网络图 | `results/wgcna/cytoscape/` 导出表 |
| `--wgcna-hub-only` | hub 注释 | `trait_analysis.rds` 及所选 eggNOG 注释文件 |

`--pathway-pub-only` 在启动 pixi 或 Snakemake 之前处理，绝不写入 `results/pathways/`。也可同时传入 `--project-dir`、`--input-dir`、`--output-dir`。

`--force-all` 会重跑允许的规则。若交集输出路径是符号链接、不是目录，或目录中有本规则以外的文件，启动器会停止，以免覆盖无关内容。

## 集群、登录节点与离线计算

- **计算节点常常没有外网。** 只要 pixi 环境和数据库已经装好，HISAT2、featureCounts、DESeq2、eggNOG、富集、WGCNA 以及 `--pathway-pub-only` 都可以离线运行。
- **Pathview 第一次获取通路底图时需要访问 KEGG**（缓存目录为 `pathway_visualization.kegg_cache`）。请在登录节点或有外网的分区运行 `--pathway-only`（或包含该步骤的全流程）。缓存存在后，后续 Pathview 作业可以复用。
- **不要在无外网的计算节点上指望 Pathview 现下底图。** 发表级示意图应先在可访问 KEGG 的环境生成 `results/pathways/` 表，再把 `templates/submit_pathway_pub.slurm` 提交到离线计算节点。
- eggNOG 7 会把数据库复制到 `eggnog7.scratch_dir`。优先使用节点本地盘；启动器会在注释尚不存在时检查可用空间。
- 填写了现场路径的 Slurm 脚本不要提交到公开仓库。

## 目录说明

```
run.sh、install_envs.sh、check_envs.sh、check_run.sh、new_project.sh、metadata.sh
pixi.toml、pixi.lock、Snakefile
config/          配置模板与 config/README.md
rules/           Snakemake 模块
scripts/         分析脚本，含 scripts/pathway_pub/
templates/       通用 Slurm 模板
resources/       本地 KEGG/COG 名称表与作图字体（不是蛋白注释库）
docs/            说明书、模拟图预览与技术路线图（docs/assets/）
validation/      轻量检查脚本（不含运行日志或私有结果）
```

随附的 `scripts/map_fasta_ids` 与 `scripts/support_scripts/run_TMM_scale_matrix.pl` 保持原样，不改动其科学计算逻辑。

图预览见 `docs/论文风格绘图预览.html` 与 `docs/plot_previews/`（均为模拟数据）。规则与脚本的阅读辅助见 `docs/Snakefile开头逐层讲解.html`、`docs/scripts文件作用与调用顺序.html`、`docs/使用手册.html` 和 `docs/技术与来源.md`。

## 科学解释上的限制

eggNOG 功能注释（含 IEA 的 GO）、富集、GSEA/GSVA、共表达枢纽和自绘通路示意图都属于计算证据，不能代替调控关系的实验验证。WGCNA 模块与性状的相关是关联，不是因果。发表级通路图的颜色是酶对应 KO 集合中基因 log2FC 的不加权均值；灰色虚线框表示未检测到，或在所设阈值下未达到差异表达。
