#!/usr/bin/env Rscript
# 从 config.yaml 的 enrichment.intersections 读取比较组合，取共同差异/上调/下调基因做 GO 和 KEGG 富集。
# 结果目录为 项目/results/enrichment/注释来源/intersections/交集名，完成后查看 summary.tsv。
# 已有本规则结果时由 Snakemake 决定是否重跑；本脚本覆盖已管理的输出文件，但遇到无关文件或符号链接时停止。
# 用法：Rscript run_intersection_enrichment.R 配置文件 流程目录 交集名 eggnog5或eggnog7
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("用法：Rscript run_intersection_enrichment.R 配置文件 流程目录 交集名 eggnog5或eggnog7")
config_path <- normalizePath(args[[1L]], mustWork = TRUE)
project <- dirname(config_path)
workflow <- normalizePath(args[[2L]], mustWork = TRUE)
intersection_name <- args[[3L]]
annotation_source <- args[[4L]]
if (!grepl("^[A-Za-z0-9_.-]+$", intersection_name) || intersection_name %in% c(".", "..")) stop("交集名不合法：", intersection_name)
if (!annotation_source %in% c("eggnog5", "eggnog7")) stop("注释来源须为 eggnog5 或 eggnog7。")
source(file.path(workflow, "scripts", "lib", "common.R"))
config <- yaml::read_yaml(config_path)
orgdb <- file.path(project, "results", "annotations", annotation_source, "orgdb")
opt <- list(outdir = file.path(project, "results", "enrichment", annotation_source, "intersections", intersection_name),
  "orgdb-library" = file.path(orgdb, "R_Library"),
  "kegg-mapping" = file.path(orgdb, "kegg_pathways.tsv"),
  "kegg-dictionary" = file.path(workflow, "resources", "kegg_pathway_names.tsv"),
  "p-adjust-cutoff" = config$enrichment$p_adjust_cutoff,
  "min-gs-size" = config$enrichment$min_gs_size,
  "max-gs-size" = config$enrichment$max_gs_size)
# 与 scripts/lib/intersection_dir.py 的 MANAGED_FILES 保持一致。
managed <- c("summary.tsv", "background.DE.tsv",
             paste0("background.", c("GO_BP", "GO_CC", "GO_MF", "KEGG"), ".tsv"))
for (mode in c("all", "up", "down")) {
  managed <- c(managed, file.path(mode, "genes.tsv"))
  for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG")) {
    managed <- c(managed, file.path(mode, analysis, paste0(c("all", "significant", "foreground"), ".tsv")))
    for (kind in c("dotplot", "barplot")) {
      managed <- c(managed, file.path(mode, analysis, paste0(kind, ".", c("pdf", "svg", "png"))))
    }
  }
}
managed <- gsub("\\", "/", managed, fixed = TRUE)
# 不存在的目录在 Linux 上可能返回 NA。仅非空、非 NA 的目标表示符号链接。
paths <- c(opt$outdir, file.path(opt$outdir, unique(c(managed, dirname(managed), dirname(dirname(managed))))))
if (any(nzchar(Sys.readlink(paths), keepNA = TRUE), na.rm = TRUE)) {
  stop("交集输出路径是符号链接，拒绝写入以免覆盖链接目标：", opt$outdir)
}
if (file.exists(opt$outdir) && !dir.exists(opt$outdir)) {
  stop("交集输出路径已存在且不是目录：", opt$outdir)
}
if (dir.exists(opt$outdir)) {
  existing <- list.files(opt$outdir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  unexpected <- setdiff(existing, managed)
  if (length(unexpected)) {
    stop("交集输出目录含有非本规则管理的文件，已停止以免覆盖：", opt$outdir, "：",
         paste(unexpected, collapse = ", "))
  }
}
gene_padj <- config$enrichment$gene_padj_cutoff
gene_lfc <- config$enrichment$min_abs_log2fc
thresholds <- unlist(c(list(gene_padj, gene_lfc), opt[c("p-adjust-cutoff", "min-gs-size", "max-gs-size")]))
if (length(thresholds) != 5L || !is.numeric(thresholds) || any(!is.finite(thresholds)) ||
    any(thresholds[c(1L, 3L)] < 0 | thresholds[c(1L, 3L)] > 1) || gene_lfc < 0 ||
    opt[["min-gs-size"]] < 1 || opt[["max-gs-size"]] < opt[["min-gs-size"]] ||
    any(thresholds[4:5] %% 1 != 0)) stop("请核对 config.yaml 的 enrichment 筛选和富集阈值。")
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(AnnotationDbi))
source(file.path(workflow, "scripts", "lib", "enrichment.R"))
# 01 每个比较使用 enrichment 的阈值筛基因，全部比较求共同交集。
ids <- unlist(config$enrichment$intersections[[intersection_name]], use.names = FALSE)
if (!is.character(ids) || length(ids) < 2L || anyDuplicated(ids) ||
    any(!grepl("^[A-Za-z0-9_.-]+$", ids))) {
  stop("enrichment.intersections.", intersection_name, " 必须包含至少两个不同的比较 ID。")
}
compared <- lapply(ids, function(id) {
  de <- read_tsv(file.path(project, "results", "de", "contrasts", paste0(id, ".tsv")))
  sets <- enrichment_sets(de, id, config$differential_expression$lfc_source, gene_padj, gene_lfc)
  lapply(sets, function(rows) de$gene_id[rows])
})
eligible <- Reduce(intersect, lapply(compared, `[[`, "background"))
modes <- setNames(lapply(c("all", "up", "down"), function(mode) {
  Reduce(intersect, lapply(compared, `[[`, mode))
}), c("all", "up", "down"))

run_ora(opt, eligible, lapply(modes, gene_table))
message("交集富集完成：", opt$outdir)
