# v28 运行与结果质量核验

多节点作业请先确认 Slurm 已运行结束。直接提交后返回作业 ID 只说明已入队。可用 `--wait` 接收退出状态。每次运行的 `manifest.json` 记录执行方式和分配预算。多节点的 `steps.jsonl` 逐次记录作业步、运行节点、线程、申请内存、耗时和返回码。重试过的同一任务可能有多条记录。资源申请值与实际内存峰值应分开核对。详见 [Slurm 指南](slurm.md)。

在流程仓库根目录执行，使用 Pixi 的 `workflow` 环境。项目参数默认为当前目录，也可用 `--config /path/to/project/custom.yaml` 指定配置。样本表、比较表及原始 FASTQ 的相对路径从配置文件所在目录解析。

```bash
bash check_run.sh /path/to/project
bash check_quality.sh /path/to/project
# run.sh --core-only 完成后只检查核心产物
bash check_quality.sh --core-only --config /path/to/project/config.yaml
```

- `check_run.sh` 只读检查最近的 Snakemake 日志、关键非空文件、逐个 BAM、配置指定的索引和差异比较文件。即使总文件数一致，过期或缺失 ID 也会失败。它不验证 BAM 二进制内容。局部任务的成功日志不能证明完整分析已运行。
- `check_quality.sh` 包含上述检查，并覆盖写入项目的 `results/quality/quality.tsv`、`summary.json` 和 `eggnog_comparison.tsv`。请在可写项目上运行。JSON 记录检查范围、时间、状态、阈值、明细、当前配置及输入表和锁文件 SHA256，并在明细中核对最近一次成功的全流程或核心流程快照。没有快照、输入变动或完整检查仅找到核心快照时给出警告。核心模式的注释比较表仅有表头。
- `FAIL` 或输入错误返回非零状态。只有 `WARNING` 时命令默认返回零，加 `--strict` 也会返回非零。先检查命令退出状态及报告时间，无法载入配置或表格时可能保留先前报告。任何状态都不会自动删样本、调整参数或触发重算。

## 火山图检查

核心流程逐比较核对 DESeq2 火山图。完整流程还会检查已启用的每类 GSEA 与 GSVA 火山图。质检重新读取统计表和基因名称表，按配置检查效应列、校正列、显著阈值、各方向数量、标注 ID、显示名称、方向、排名、效应量和校正 P 值。拼图按组选定的顺序检查页码、行列、公共坐标范围及文件是否存在。无合格结果时，允许空标注清单。名称表的 SHA-256 记录在运行快照中。

## 判读

`quality` 中比例均为 0 至 1。下表为示例筛查阈值，可按物种、文库和参考版本预先调整。低于第一值为 FAIL，低于第二值为 WARNING，其余为 PASS。仅 `grey` 相反，高于第二值为 FAIL，高于第一值为 WARNING。

| 配置键 | 默认值 | 指标 |
| --- | --- | --- |
| `retention` | [0.50, 0.80] | fastp 保留的双端记录比例 |
| `q30` | [0.60, 0.85] | fastp 清洗后 Q30 碱基比例 |
| `alignment` | [0.50, 0.75] | HISAT2 总比对率 |
| `assigned` | [0.30, 0.60] | featureCounts 的 Assigned 除以该样本所有状态计数之和 |
| `annotation` | [0.05, 0.40] | 各版 eggNOG 的唯一查询基因数除以代表蛋白基因数 |
| `grey` | [0.50, 0.90] | WGCNA 未分配基因比例 |

- 默认分别读取每个样本原始和清洗后 FASTQ 的前 10,000 对，检查四行格式、序列与质量长度、配对 ID 及常见端标记。将 `quality.fastq_pairs` 设为 `0` 可完整读取并核对 fastp 总数。报告中 `prefix only` 表示只检查了开头，无法排除尾部损坏。检查需要 FASTQ 文件可读。
- 核对 counts、TPM、标准化矩阵和 PCA 的样本身份，并逐样本核对 counts 总和与 featureCounts 的 Assigned。检查差异总表中的比较方向和基因集合，按 `differential_expression` 的 `alpha`、`min_abs_log2fc` 和 `lfc_source` 核对每个比较的差异标记及上下调数。若可检验基因全部达到或均未达到 padj 阈值会提醒复核。若整个比较都没有有效 padj 则判为 FAIL。
- PCA 坐标表为空，或某坐标偏离全体样本中位数超过 3 倍缩放 MAD（1.4826 × MAD，MAD 为零时跳过该轴），均会给出警告。处理组之间的真实差异也可能导致坐标极端。
- 完整模式仅核对 `annotation_mode` 选中的 eggNOG 库。`none` 跳过，单库只报告该库，双库时比较 EggNOG、GO、KEGG KO、KEGG Pathway 和 COG 的覆盖率。双库的差值是第 7 版减第 5 版，仅供核对覆盖范围，不能据此判断注释正确性。
- 仅当配置开启相应分支时，核对 ORA 的 3 个方向 × 4 种集合、汇总表中背景和前景数量的大小关系、前景与检验结果的行数，以及 WGCNA 排除样本后的实际样本集、性状、模块大小、关联表和软阈值诊断。空前景或没有可检验条目会提醒复核。结果表格一致性检查不替代统计模型审查或生物学验证。

开发回归命令为 `.pixi/envs/workflow/bin/python validation/quality_checks.py`，使用独立临时项目中的合成数据。

核验会比较近期核心或完整记录与当前输入的摘要，并核对参考和每对读段的路径、大小、修改时间。大文件未自动计算内容摘要。同路径、同大小且时间戳不变的内容替换需要外部校验文件才能发现。

## 将质检状态写入离线报告

在项目目录运行 `bash pipeline/run.sh --config config.yaml --report-only`。只有核验时间、模式及输入摘要与本次分析相符时，`final_results/report.html` 才会显示本次质量核验状态并收录 `01_QC/quality.tsv`。任何样本、比较或配置修改都应先重新运行分析及核验。核验未通过时应先检查问题，再解释结果。
