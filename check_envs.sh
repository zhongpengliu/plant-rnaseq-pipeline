#!/usr/bin/env bash
# 检查 pixi、五个环境及其中的程序、R 包是否齐全：用法 bash check_envs.sh
# 只读检查，不安装也不修改任何东西；缺什么列什么，全部齐全时退出码为 0。
set -uo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/scripts/lib/pixi.sh"
[[ ${1:-} == -h || ${1:-} == --help ]] && { echo 'Usage: check_envs.sh'; exit 0; }
missing=0
need() { printf '[缺失] %s\n' "$1"; missing=$((missing + 1)); }

for tool in awk gzip tr od curl; do command -v "$tool" >/dev/null || need "系统命令 $tool"; done
if ! (find_pixi) 2>/dev/null; then
    need "pixi（https://pixi.sh；或用环境变量 PIXI_BIN 指定）"
    echo; echo "共缺 $missing 项。"; exit 1
fi
find_pixi
[[ -f $SCRIPT_DIR/pixi.lock ]] || need "pixi.lock（运行 install_envs.sh 生成）"

# 各环境的安装位置：优先问 pixi（用户可能配置了 detached-environments），失败时按默认位置 .pixi/envs/<名字>。
declare -A PREFIX
for name in workflow tools r eggnog5 eggnog7; do PREFIX[$name]="$SCRIPT_DIR/.pixi/envs/$name"; done
if command -v python3 >/dev/null; then
    while read -r name prefix; do
        [[ -n ${PREFIX[$name]+x} ]] && PREFIX[$name]=$prefix
    done < <("$PIXI" info --manifest-path "$PIXI_MANIFEST" --json 2>/dev/null | python3 -c '
import json, sys
for e in json.load(sys.stdin).get("environments_info", []): print(e["name"], e["prefix"])' 2>/dev/null)
fi

has_cmds() {  # 环境名  命令...
    local env=$1; shift
    [[ -d ${PREFIX[$env]}/conda-meta ]] || { need "环境 $env（${PREFIX[$env]}）"; return; }
    for cmd in "$@"; do [[ -x ${PREFIX[$env]}/bin/$cmd ]] || need "$env 环境中的程序 $cmd"; done
}
has_cmds workflow snakemake python
has_cmds tools fastqc fastp hisat2 hisat2-build hisat2_extract_splice_sites.py samtools featureCounts multiqc gffread perl python
has_cmds r R Rscript perl gs
has_cmds eggnog5 emapper.py diamond
has_cmds eggnog7 emapper.py diamond mmseqs

[[ -x ${PREFIX[workflow]}/bin/python ]] && { "${PREFIX[workflow]}/bin/python" -c 'import yaml, snakemake' 2>/dev/null || need "workflow 环境中的 Python 模块 yaml / snakemake"; }
if [[ -x ${PREFIX[r]}/bin/Rscript ]]; then
    # 用流程实际使用的 R 环境加载包，同时检查包依赖的数据和共享库。
    if failed=$(R_LIBS_USER='' R_LIBS_SITE='' bash "$SCRIPT_DIR/scripts/pixi_run.sh" \
        "$PIXI" "$PIXI_MANIFEST" r Rscript --vanilla -e '
      # Load GSVA before WGCNA, matching its standalone runtime.
      suppressPackageStartupMessages(library(GSVA, lib.loc = .Library))
      pk <- c("GSVA","DESeq2","edgeR","BiocParallel","SummarizedExperiment","AnnotationDbi","AnnotationForge","GO.db",
              "clusterProfiler","pathview","WGCNA","org.Hs.eg.db","fgsea","data.table","limma","ashr","ggplot2","scales","png","svglite","systemfonts",
              "pheatmap","ggvenn","ggVennDiagram","yaml","jsonlite","dynamicTreeCut","fastcluster",
              "matrixStats","Hmisc","impute","foreach","doParallel","preprocessCore","survival","Rcpp")
      for (pkg in pk) {
        tryCatch(invisible(capture.output(loadNamespace(pkg, lib.loc = .Library))), error = function(error) {
          message <- gsub("[\r\n]+", " ", conditionMessage(error))
          cat(pkg, "：", message, "\n", sep = "")
        })
      }'); then
        while IFS= read -r pkg; do [[ -n $pkg ]] && need "r 环境中的 R 包 $pkg"; done <<< "$failed"
    else
        need "r 环境的 Rscript 未完成加载检查"
    fi
fi

if ((missing)); then
    printf '\n共缺 %d 项。补装：bash install_envs.sh [--only workflow|tools|r|eggnog5|eggnog7]\n' "$missing"
    exit 1
fi
echo "[通过] pixi 及五个环境所需的程序、R 包齐全。"
