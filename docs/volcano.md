# v28 火山图与多组比较

每个项目使用一份 `pipeline/`、一个 `config.yaml` 和一套参考。换植物时，在新项目配置中切换参考、物种、注释库及可选名称表，按实验填写 `samples.tsv` 和 `contrasts.tsv`。无需编辑绘图源码。

## 先选要画的图

| 图 | 横轴 | 纵轴对应的校正 P 值 | 正向和负向的含义 |
|---|---|---|---|
| DESeq2 基因 | 原始或收缩后的 log₂FC | `padj` | 分子组高或低，须同时满足效应量阈值 |
| GSEA 通路 | 标准化富集分数 NES | fgsea 的 `padj` | 该基因集倾向于 Wald 排序的正端或负端 |
| GSVA 通路 | limma 的 `logFC` 列，即 GSVA 评分的模型估计差值 | `adj.P.Val` | 分子组评分较高或较低 |

纵轴均为 −log₁₀（校正 P 值）。橙红为显著正向，蓝色为显著负向，灰色为其余可绘制结果。交互比较的横轴对应两个变化量之差。GSEA 和 GSVA 在各注释来源、集合、比较内独立检验。拼图只改变展示方式，未进行额外的跨比较校正。GSVA 的评分差不能换算成表达倍数，通路显著也不能单独证明生物学上的激活或抑制。

## 配置示例

在项目已有的 `config.yaml` 中修改对应键，保留其他设置。以下假定 `contrasts.tsv` 有 `A_change`、`B_change` 和 `C_change` 三行。请用实际 `contrast_id`，例如把 `A_change` 定义为材料 A 的 48 h 相对 0 h。

```yaml
volcano:
  labels_per_direction: 4
  gene_names: null
  panels: true
  panel_columns: 2
  panel_rows: 3
  groups: {}
```

- 默认保留全部单图。至少有两项比较时，按 `contrasts.tsv` 的顺序生成基因拼图 `all`。通路图只处理 `gsea_gsva.comparisons`，默认按该列表顺序排列。可设 `panels: false` 关闭拼图。
- `panel_columns` 接受 1–3，`panel_rows` 接受 1–4，拼图每页至少有两个位置。默认 2 列 × 3 行，超过 6 项自动分页。最后一页会去掉末尾的整行或整列空白。每组跨页共享横纵坐标，保留各比较自己的显著性。
- 若要自定义对照顺序，替换 `groups: {}`。同一比较可以出现在不同组。组名以英文字母或数字开头，可含下划线、点、短横线。组内至少两个不同的有效 ID。数字形 ID 应加引号，保留前导零。

```yaml
  groups:
    time: [A_change, B_change, C_change]
    focus: [C_change, A_change]
```

每个 GSEA 或 GSVA 拼图只包含当前通路分析启用的比较。某组只剩一项时跳过该组的通路拼图，仍生成该项的通路单图。不会混合两套注释库、不同集合或不同方法。

### 如何开启通路火山图

新项目默认只运行不需要外部注释库的分析。完成参考、物种信息、OrgDB 与对应数据库路径的设置后，例如使用 eggNOG 5，修改以下部分。若只需基因图，无需启用注释。

```yaml
annotation_mode: eggnog5
gsea_gsva:
  enabled: true
  seed: 25
  alpha: 0.05
  annotation_sources: [eggnog5]
  comparisons: [A_change, B_change, C_change]
  collections: [KEGG, GO_BP]
  ranking_metric: stat
  min_size: 10
  max_size: 500
```

可选集合为 `GO_BP`、`GO_CC`、`GO_MF` 和 `KEGG`。如果只选一套注释库，`annotation_mode` 决定实际来源。选择 `both` 时，`gsea_gsva.annotation_sources` 可使用其中一个或两个来源。

从项目目录执行完整流程。调度方式与其他模块相同，集群参数见 [Slurm 指南](slurm.md)。

```bash
bash pipeline/run.sh --config config.yaml --dry-run
bash pipeline/run.sh --config config.yaml
bash pipeline/check_quality.sh --config config.yaml
bash pipeline/run.sh --config config.yaml --report-only
```

只需要基因图时可用 `--core-only`。已有匹配的标准化计数、Wald 比较表和 OrgDB 注释时，可用 `bash pipeline/run.sh --config config.yaml --gsea-gsva-only` 在 `results/gsea_gsva/` 生成通路图。局部运行不更新总报告。要更新 `final_results/`，请启用对应模块并用相同配置续跑完整流程。`--report-only` 只刷新已有、配置一致的核心或完整结果。

## 自动标注的规则

1. 基因使用 `differential_expression.lfc_source` 指定的效应量和原表的 `regulation` 或 `regulation_shrunk`。默认 `padj < 0.05`、`|log₂FC| ≥ 1`，并排除零效应。`padj_primary` 留给预先指定的跨比较检验。
2. 通路使用 `gsea_gsva.alpha`，默认校正 P 值严格小于 0.05，效应须非零。基因倍数阈值仅作用于基因图。
3. 在正负两个方向各自按校正 P 值升序、效应绝对值降序、原始 ID 升序选取。`labels_per_direction` 为每侧上限，允许 0–8，设为 0 仅关闭文字。显著项不足时不会补入其他点。
4. 缺失、非有限的校正 P 值或效应量计为 `excluded`。小于 10⁻³⁰⁰ 的校正 P 值仅在计算绘图高度时设下限，原始值保留在表中。无显著项时保留散点和空标注清单。无可绘制结果时输出说明图。

默认基因名称来自当前 GFF3 或 GTF 的基因属性。GFF3 使用 gene 或 pseudogene 特征的 `gene_name`、`gene_symbol`、`gene` 或 `Name`。GTF 按 `gene_id` 汇总 `gene_name` 或 `gene_symbol`。不会把转录本的 `Name` 当作基因名。无唯一对应时显示原始 ID。通路使用统计表 `term_name`，缺失时保留通路 ID。重名时显示 ID 以供区分。长名称在图中自动折行，必要时缩写，完整内容可在清单中查阅。

若已有更准确的基因简称，将 `volcano.gene_names` 设为项目相对路径，如 `reference/gene_names.tsv`。此表优先于参考注释。两列之间须为真正的 TAB，第一列应与 `results/quanti/genes.counts.tsv` 的 `gene_id` 精确对应。允许只覆盖部分基因。名称不能留空，ID 不能重复，完全没有匹配会报错。

```text
gene_id	gene_name
gene0001	ExampleA
gene0002	ExampleB
```

## 在哪里看结果

用浏览器打开 `final_results/report.html` 的“火山图与多组比较”。下拉框按方法、来源、集合、比较或拼图分页列出，每次只加载一张预览图。支持前后切换和下载 PDF、SVG、PNG、标注清单或拼图索引。无脚本环境可从“全部文件”直接打开。

```text
final_results/
├── 04_DEG/
│   ├── <比较>/volcano.{pdf,svg,png}
│   ├── <比较>/volcano.{labels,summary}.tsv
│   └── _panels/<组名>/
│       ├── panels.pdf
│       ├── page_001.png
│       ├── page_001.svg
│       └── index.tsv
├── 08_GSEA_GSVA/
│   ├── gsea/volcano/<来源>/<集合>/<比较>/volcano.*
│   ├── gsea/volcano_panels/<来源>/<集合>/<组名>/
│   ├── gsva/volcano/<来源>/<集合>/<比较>/volcano.*
│   └── gsva/volcano_panels/<来源>/<集合>/<组名>/
└── 12_Statistics/gene_names.tsv
```

- `volcano.labels.tsv` 逐条记录原 ID、名称、显示标签、名称来源、方向、方向内排名、效应量、校正 P 值和绘图高度。`volcano.summary.tsv` 记录来源、比较、效应列、检验阈值、点数、未绘制行数、标注数和坐标范围。
- `panels.pdf` 包含整组所有页，`index.tsv` 提供比较、页码、行、列、统计信息和公共坐标范围。单图 PNG 使用 `plotting.dpi`。拼图 PNG 最高 300 dpi。PDF、SVG 保留矢量元素。
- 工作目录中基因单图在 `results/de/deg/`，拼图在 `results/de/volcano_panels/`。通路单图和拼图的路径将上述 `08_GSEA_GSVA` 替换为 `results/gsea_gsva`。`final_results/` 只汇总当前配置选中的文件，历史中间产物可能仍在 `results/`。
- 改名称表、标注数量、组内顺序或图的布局后，重新运行原分析命令即可。Snakemake 追踪相关参数和名称表摘要。仅改拼图分组或布局时，直接读取已有单图的绘图数据。出错请先查 `logs/volcano/` 或 `logs/gene_names.log`，保留原统计结果。
