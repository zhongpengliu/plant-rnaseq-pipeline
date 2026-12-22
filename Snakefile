# 参照书中的 Snakemake 组织方式；按项目需求使用 fastp 和补充分析。
# 主入口：只保留全局设置、rule all 和各模块 include；规则按模块拆分在 rules/*.smk。
# 主线参考：https://book.bioinfo.info/manuscript/10-snakemake-and-reproducibility.html#sec-10-02
# 编辑项目 config.yaml / samples.tsv / contrasts.tsv，使用 run.sh 启动。
# include 顺序与原单文件规则顺序一致；实际运行顺序由 input/output 依赖决定。
#
# 目录：rules/common.smk     配置解析与输出清单
#       rules/reference.smk  01 参考与索引      rules/qc.smk          02 质控与清洗
#       rules/align.smk      03 比对与索引      rules/quantification.smk 04 计数与标准化
#       rules/deseq2.smk     05 差异表达        rules/annotation.smk  06 eggNOG/OrgDB
#       rules/multiqc.smk    07 MultiQC         rules/intersect.smk   08 Venn/UpSet
#       rules/wgcna.smk      09 WGCNA           rules/enrichment.smk  10 富集
#       rules/wgcna_hub.smk  09 补充：关键模块与候选基因筛选
#       rules/pathways.smk   11 KEGG 通路图
#       rules/gsea_gsva.smk  12 GSEA/GSVA
#       rules/volcano.smk    13 基因与通路火山图、标注和拼图
from pathlib import Path

ROOT = Path(workflow.basedir).resolve()

include: "rules/common.smk"

shell.executable("/bin/bash")
shell.prefix("set -euo pipefail; ")
wildcard_constraints:
    sample="[A-Za-z0-9][A-Za-z0-9_.-]*"

# input/output/log 声明告诉 Snakemake 依赖关系；shell 中直接写出文件名便于阅读。
# params.settings 中的配置记录用于检测参数变化，即使命令直接读 config，也不能删除这些追踪项。
# ENV_STAMP 是 pixi 锁文件的哈希，写在各规则的 params 里；更新软件环境后，受影响的步骤会重新运行。
rule all:
    input:
        final_targets


include: "rules/reference.smk"
include: "rules/qc.smk"
include: "rules/align.smk"
include: "rules/quantification.smk"
include: "rules/deseq2.smk"
include: "rules/annotation.smk"
include: "rules/multiqc.smk"
include: "rules/intersect.smk"
include: "rules/wgcna.smk"
include: "rules/wgcna_hub.smk"
include: "rules/enrichment.smk"
include: "rules/pathways.smk"
include: "rules/gsea_gsva.smk"
include: "rules/volcano.smk"
