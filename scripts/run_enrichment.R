#!/usr/bin/env Rscript
# 一个比较运行 all/up/down × GO BP/CC/MF/KEGG；只使用已生成的本地注释。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))
defaults <- list("gene-padj-cutoff" = "0.05", "min-abs-log2fc" = "1",
                 "p-adjust-cutoff" = "0.05", "min-gs-size" = "10", "max-gs-size" = "500")
required <- c("de-results", "orgdb-library", "kegg-mapping", "kegg-dictionary", "outdir")
opt <- parse_cli_args(commandArgs(trailingOnly = TRUE), defaults = defaults,
                      allowed = c(names(defaults), required, "lfc-source"))
if (!all(required %in% names(opt))) stop("缺少输入文件或输出目录参数。")
for (key in names(defaults)) {
  opt[[key]] <- suppressWarnings(as.numeric(opt[[key]]))
  if (length(opt[[key]]) != 1L || !is.finite(opt[[key]])) stop("参数不是有限数值：", key)
}
if (any(unlist(opt[c("gene-padj-cutoff", "p-adjust-cutoff")]) < 0) ||
    any(unlist(opt[c("gene-padj-cutoff", "p-adjust-cutoff")]) > 1) ||
    opt[["min-abs-log2fc"]] < 0 || opt[["min-gs-size"]] < 1 ||
    opt[["max-gs-size"]] < opt[["min-gs-size"]] ||
    any(unlist(opt[c("min-gs-size", "max-gs-size")]) %% 1 != 0)) stop("阈值范围不合法。")
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(AnnotationDbi))
source(file.path(dirname(normalizePath(script_file)), "lib", "enrichment.R"))
de <- read_tsv(opt[["de-results"]])
sets <- enrichment_sets(de, "差异表", opt[["lfc-source"]], opt[["gene-padj-cutoff"]], opt[["min-abs-log2fc"]])
modes <- lapply(sets[c("all", "up", "down")], function(rows) de[rows, , drop = FALSE])
run_ora(opt, de$gene_id[sets$background], modes)
