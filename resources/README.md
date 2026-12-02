# 功能分类资源

这里的两个 TSV 用于给功能分类结果补充名称和类别；eggNOG 蛋白注释数据库仍由项目 `config.yaml` 指定。

## 核对结果：2026-10-07

- `kegg_pathway_names.tsv`：已从 [KEGG 官方 br08901 分类](https://rest.kegg.jp/get/br:br08901/json) 更新为 587 条参考通路。相比旧案例的 437 条，新增 157 条、移除 7 条，21 条名称和 88 条分类有变化。另与 [官方 KO 通路清单](https://rest.kegg.jp/list/pathway/ko) 的 503 条通路逐条核对名称，全部一致。
- `cog_categories.tsv`：26 个类别的名称、所属大类和顺序与 [NCBI COG2024 官方类别表](https://ftp.ncbi.nih.gov/pub/COG/COG2024/data/cog-24.fun.tab) 完全一致，保留原 TSV 内容。[NCBI COG 页面](https://www.ncbi.nlm.nih.gov/research/cog/) 当前指向 COG2024 的增量更新。
- [provenance.json](provenance.json)：记录核对日期、来源地址、下载内容指纹、当前 TSV 指纹和 KEGG 变更编号。

KEGG 表的查表键统一为 `koNNNNN`，便于处理 eggNOG 输出中的 `mapNNNNN` 和 `koNNNNN`。587 条中包含 84 条没有对应 KO 专用图的参考通路；键名规范化不表示这些通路都具有 KO 专用图。原始通路 ID 仍保留在 OrgDB 和 `kegg_pathways.tsv`。

这些是有日期的本地快照，正式分析时不会联网自动更新。旧版 eggNOG 中已经撤下的 KEGG 编号会保留在 `kegg_unmapped.tsv`，不强行换成其他通路。更新分类字典可能改变名称、类别和分类统计，不会增加或改变 eggNOG 给出的基因注释关系。

## 以后怎样核对

先查看 `provenance.json` 的 `checked_on` 和官方来源，再判断是否需要新的快照。KEGG 保持四列 `Pathway / Pathway_Name / Pathway_Class / Pathway_Subclass`，COG 保持三列 `COG / COG_Name / COG_Class`，均使用真正 TAB 分隔，编号不得重复。替换时同时更新来源说明及验证记录，并重新生成分类结果；不要把新旧字典的统计混用。

两套 OrgDB 分类共用这些本地字典，注释关系仍由各自官方 mapper 给出。本精简模板不生成项目的 `manifest.json`，也不在每次运行时核对字典版本。这里的 `provenance.json` 是随模板保留的静态来源说明；替换字典后应同步修改这份说明，便于以后查阅。
