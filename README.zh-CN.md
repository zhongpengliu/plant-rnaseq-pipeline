# 植物转录组 RNA-seq 流程 v26

英文总览见 [README.md](README.md)。本页为完整中文说明。

## 单节点与 Slurm 多节点

v26 默认在当前节点运行。选择 `--slurm` 后，一个 Snakemake 主控在同一次分配里给不同节点派发任务。两种运行方式使用相同的样本表、分析参数和结果目录。完整设置见 [Slurm 多节点指南](docs/slurm.md)。

```bash
# 从已配置好本版环境和项目的提交节点启动
CFG=/shared/project/config.yaml
bash run.sh --config "$CFG" --slurm --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --core-only --dry-run
bash run.sh --config "$CFG" --slurm --nodes 2 --cpus-per-node 64 --memory-gb-per-node 256 --core-only
```

两台节点各 64 CPU、256 GiB。若每个样本的比对与排序申请 16 CPU、64 GiB，且没有其他任务占用，最多可同时比对 8 个样本。按实际资源修改示例，使用 `--partition` 指定分区，使用 `--wait` 等待完成。节点之间须共享项目、源码、环境和输入文件。完整运行请配置两套注释库并去掉 `--core-only`。在已分配的单台机器用 `--local --cores 64 --memory-gb 256` 明确指定本地运行。

```mermaid
flowchart TD
    A["run.sh · 一个项目一个主控"] --> B["local · 当前机器"]
    A --> C["slurm · 一次资源分配"]
    C --> D["节点 1 · 64 CPU / 256 GiB"]
    C --> E["节点 2 · 64 CPU / 256 GiB"]
    D --> F["共享项目目录"]
    E --> F
    B --> F
    F --> G["全部样本就绪后统一计数和建模"]
```

[历史分析路线图（v24）](docs/assets/plant_rnaseq_workflow_zh.png) · [v26 模块与输入要求](MODULE_INTERFACE.md)

## v26 独立运行

在新的可写目录检出 v26 或解压源码。使用本版附带的模板和锁文件创建新项目。可复用原始测序数据、参考文件和对应的官方数据库。无需旧版源码、环境、索引或中间结果。保留原项目以便比对。

```bash
bash install_envs.sh --locked
bash check_envs.sh
bash new_project.sh /path/to/project
# 编辑项目中的 config.yaml、samples.tsv、contrasts.tsv，核对建库方向与分组
bash run.sh --config /path/to/project/config.yaml --core-only --dry-run
bash run.sh --config /path/to/project/config.yaml --core-only
bash check_quality.sh --core-only /path/to/project
```

核心流程从双端 FASTQ 运行至差异分析，保留模板中的其他配置段即可。完整流程须填写两个 eggNOG 数据库、物种和 OrgDB 信息，运行时去掉 `--core-only`。

- 样本表明确指定 R1、R2 及实验组。仅在确认文件名规则后开启 `metadata.allow_inferred_groups`。交换读段顺序会重建受影响的清洗、比对、计数和依赖结果。外源蛋白映射必须能对应计数所用的基因和选定转录本。
- 建模前检查分组、重复、混杂和设计矩阵秩。正 log2FC 表示分子组较高。差异表区分 `significant`、`is_DEG` 与 `regulation`，保留原始及可选收缩值。可用 `primary_comparisons` 预先指定联合 BH 校正范围。各下游模块的阈值应逐项核对。
- 单比较和交集富集均要求背景基因的 padj 和所选 log2FC 有限。汇总表列出未匹配 ID 及匹配后无对应注释的数量。WGCNA 默认按 signed 扫描和建网，自动选幂要求两者一致。`assess_stability` 在固定模块成员的前提下逐个去掉样本，评估模块特征向量的稳定性。
- 正式运行 Snakemake 的配置快照、输入表、锁文件摘要、工具版本、参考文件及数据库信息见项目内 `results/provenance/`。建议填写各 `release`，这些记录可能包含私有路径及样本信息。详见[质量核验](docs/quality.md)和[测试说明](validation/README.md)。


## 范围与边界

本公开源码包提供流程程序、可复用配置模板、轻量校验脚本和文档。它**不含** FASTQ、基因组 FASTA/GTF、比对索引、eggNOG 数据库、真实测序产物、分析表格、私有报告、pixi / Python 运行环境或凭据。

`/path/to/genome.fa`、`/path/to/project`、`CHANGE_ME`、`your_partition` 都是未配置的占位符，不是可运行的假数据路径。请先把源码复制到可写工程，填写模板（见 [config/README.md](config/README.md)），安装文档中的工具，再做环境和预运行检查。仅有模板并不等于已经完成一个项目。本版本不声称可一键复现任何私有研究、不做湿实验验证，也不保证不存在任何软件错误。

第三方工具保留各自许可证和引用要求，见 [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md)。版本演进见 [VERSIONING.md](VERSIONING.md)。环境与验收边界见 [PORTABILITY_VALIDATION.md](PORTABILITY_VALIDATION.md)。模块输入/输出契约见 [MODULE_INTERFACE.md](MODULE_INTERFACE.md)。

## 模块总览

| 阶段 | 主要工具 | 默认输出（位于项目目录下） |
| --- | --- | --- |
| 参考处理 | gffread、最长 CDS 选择、`map_fasta_ids` | `results/reference/` |
| 质控与清洗 | FastQC、fastp、MultiQC | `results/qc/` |
| 比对 | HISAT2、samtools | `results/aligned/` |
| 定量 | featureCounts、edgeR TMM 辅助脚本 | `results/quanti/` |
| 差异分析 | DESeq2 | `results/de/` |
| 功能注释 | eggNOG-mapper v2（eggNOG 5）与 v3（eggNOG 7）、自建 OrgDB | `results/annotations/` |
| 交集图 | Venn / UpSet | `results/venn/` |
| ORA 富集 | clusterProfiler（GO / KEGG，含交集富集） | `results/enrichment/` |
| GSEA / GSVA | Wald `stat` 排序的 fgsea，标准化表达量的 GSVA + limma | `results/gsea_gsva/` |
| Pathview 通路图 | pathview（首次需要访问 KEGG） | `results/pathways/` |
| 发表级通路示意图 | 离线 matplotlib 矢量图 | `results/pathways_pub/` |
| 共表达 | 单块 signed WGCNA、性状相关、Cytoscape 导出、同心环网络、hub 注释 | `results/wgcna/` |

下游筛选默认使用 `padj < 0.05` 且 `|log2FC| >= 1`，可在 `config.yaml` 中修改。WGCNA 是对独立过滤后 counts 的 signed 网络，不以差异基因名单为输入。

## 流程结构

```
FASTQ + 基因组/注释
        │
        ▼
  QC / fastp / HISAT2 / featureCounts
        │
        ▼
     DESeq2 ──────────────────────────► Venn / UpSet
        │
        ├─ eggNOG 5 和/或 eggNOG 7 ─► OrgDB ─► ORA 富集
        │                                 │
        │                                 ├─► GSEA / GSVA
        │                                 └─► Pathview（登录节点 / 需外网）
        │                                         │
        │                                         └─► pathway_pub（计算节点可离线）
        │
        └─ 原始 counts ─► signed WGCNA ─► 性状关联
                                      └─► 导出 / 同心环作图 / hub
```

唯一分析入口是 `run.sh`。`install_envs.sh` 与 `check_envs.sh` 管理五个 pixi 环境（`workflow`、`tools`、`r`、`eggnog5`、`eggnog7`）。发表级通路图使用独立的 `.venv_pathway_pub`，由 `scripts/pathway_pub/install_pathway_pub_env.sh` 创建，不得写入任何 pixi 环境前缀。`new_project.sh` 把通用模板复制到新项目目录。`metadata.sh` 可生成样本表和比较表。`check_run.sh` 做运行后的轻量文件检查。

Snakemake 规则在 `rules/*.smk`。失败后可用同一条 `run.sh` 命令续跑。`--dry-run` 只做计划，但仍可能在项目目录写入 `.snakemake`，请不要在已冻结的正式结果树上直接预运行。

## 快速开始

1. 在 Linux x86_64 上安装 [pixi](https://pixi.sh)，或用环境变量 `PIXI_BIN` 指定可执行文件。
2. 在流程根目录运行：`bash install_envs.sh --locked`，然后 `bash check_envs.sh`。
3. `bash new_project.sh /path/to/project`，编辑该目录中的 `config.yaml`、`samples.tsv`、`contrasts.tsv`。填写基因组、注释、eggNOG 数据库路径、文库链特异性和 OrgDB 分类信息。详见 [config/README.md](config/README.md)。
4. 预运行：`./run.sh --config /path/to/project/config.yaml --dry-run`
5. 单节点按已分配资源设置 `--cores`、`--memory-gb`。多节点使用 `--slurm` 和每节点参数，或复制 [多节点模板](templates/submit_multinode.slurm) 后修改并提交。
6. 核心步骤完成后：`bash check_run.sh /path/to/project`

可选环境：

```
bash scripts/install_cytoscape_plot_env.sh      # WGCNA 同心环作图
bash scripts/pathway_pub/install_pathway_pub_env.sh
```

## 常用 `--*-only` 运行模式

这些选项互斥。除核心模式外，局部模式要求文档所述的上游文件已经存在，不会启动全量原始数据重跑。

| 选项 | 运行内容 | 典型前提 |
| --- | --- | --- |
| （无） | 按 `config.yaml` 启用的完整 DAG | 已填写配置、FASTQ 和参考 |
| `--core-only` | 核心流程至 DESeq2 和作图 | 双端 FASTQ、参考、设计表 |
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
