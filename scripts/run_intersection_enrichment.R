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
if (isTRUE(nzchar(Sys.readlink(opt$outdir)))) {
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
require_columns <- function(x, columns, label) {
  if (anyDuplicated(names(x)) || !all(columns %in% names(x))) stop(label, " 列不合法：需要 ", paste(columns, collapse = ", "))
}
numeric_column <- function(x, label) {
  value <- suppressWarnings(as.numeric(x))
  if (any(is.na(value) & !x %in% c("", "NA", "NaN"))) stop(label, " 含非数值内容。")
  value
}
gene_table <- function(ids) data.frame(gene_id = ids, stringsAsFactors = FALSE)
empty_result <- function() data.frame(ID = character(), Description = character(), GeneRatio = character(),
  BgRatio = character(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
  geneID = character(), Count = integer(), stringsAsFactors = FALSE)

# 01 每个比较使用 enrichment 的阈值筛基因，全部比较求共同交集。
ids <- unlist(config$enrichment$intersections[[intersection_name]], use.names = FALSE)
if (!is.character(ids) || length(ids) < 2L || anyDuplicated(ids) ||
    any(!grepl("^[A-Za-z0-9_.-]+$", ids))) {
  stop("enrichment.intersections.", intersection_name, " 必须包含至少两个不同的比较 ID。")
}
compared <- lapply(ids, function(id) {
  de <- read_tsv(file.path(project, "results", "de", "contrasts", paste0(id, ".tsv")))
  require_columns(de, c("gene_id", "padj", "log2FoldChange"), id)
  if (any(!nzchar(de$gene_id) | de$gene_id == "NA") || anyDuplicated(de$gene_id)) stop("gene_id 必须非空且唯一：", id)
  padj <- numeric_column(de$padj, paste(id, "padj"))
  lfc_name <- lfc_column(de, config$differential_expression$lfc_source)
  lfc <- numeric_column(de[[lfc_name]], paste(id, lfc_name))
  if (any(is.finite(padj) & (padj < 0 | padj > 1))) stop("padj 必须在 0–1 之间：", id)
  eligible <- is.finite(padj) & is.finite(lfc)
  selected <- eligible & padj < gene_padj & abs(lfc) >= gene_lfc
  list(background = de$gene_id[eligible], all = de$gene_id[selected],
       up = de$gene_id[selected & lfc > 0], down = de$gene_id[selected & lfc < 0])
})
eligible <- Reduce(intersect, lapply(compared, `[[`, "background"))
modes <- setNames(lapply(c("all", "up", "down"), function(mode) {
  Reduce(intersect, lapply(compared, `[[`, mode))
}), c("all", "up", "down"))

# 02 从同一个 OrgDB 的 GOALL 传播注释取各本体背景；没有 GO 表也是合法空注释。
sqlite <- list.files(opt[["orgdb-library"]], pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
if (length(sqlite) != 1L) stop("orgdb-library 中必须恰有一个 SQLite 数据库。")
database <- AnnotationDbi::loadDb(sqlite[[1L]])
if (!"GID" %in% AnnotationDbi::keytypes(database)) stop("OrgDB 缺少 GID 键。")
backgrounds <- setNames(rep(list(character()), 3L), paste0("GO_", c("BP", "CC", "MF")))
if (all(c("GOALL", "ONTOLOGYALL") %in% AnnotationDbi::columns(database))) {
  known <- intersect(eligible, AnnotationDbi::keys(database, keytype = "GID"))
  if (length(known)) {
    go <- suppressMessages(AnnotationDbi::select(database, keys = known, keytype = "GID",
      columns = c("GOALL", "ONTOLOGYALL")))
    # enrichGO 使用安装的 GO.db；与其相同地排除不在该版本中的 GO ID。
    terms <- AnnotationDbi::Ontology(GO.db::GOTERM)
    for (ontology in c("BP", "CC", "MF")) {
      annotated <- go$GID[!is.na(go$GOALL) & go$GOALL %in% names(terms)[terms == ontology] &
                           !is.na(go$ONTOLOGYALL) & go$ONTOLOGYALL == ontology]
      backgrounds[[paste0("GO_", ontology)]] <- eligible[eligible %in% annotated]
    }
  }
}

# 03 KEGG 只规范化 ID 并去重；分类字典缺失名称不影响通路参加统计。
canonical <- function(x) {
  if (any(!grepl("^(ko|map)?[0-9]{5}$", x))) stop("KEGG Pathway 必须是 ko/map 前缀或五位数字。")
  kegg_ko_id(x)
}
kegg <- read_tsv(opt[["kegg-mapping"]])
require_columns(kegg, c("GID", "Pathway"), "KEGG 映射")
if (any(!nzchar(kegg$GID) | kegg$GID == "NA")) stop("KEGG GID 不可为空。")
kegg <- unique(data.frame(Pathway = canonical(kegg$Pathway), GID = kegg$GID))
dictionary <- read_tsv(opt[["kegg-dictionary"]])
require_columns(dictionary, c("Pathway", "Pathway_Name"), "KEGG 字典")
dictionary$Pathway <- canonical(dictionary$Pathway)
pathways <- unique(kegg$Pathway)
descriptions <- dictionary$Pathway_Name[match(pathways, dictionary$Pathway)]
missing_name <- is.na(descriptions) | !nzchar(descriptions) | descriptions == "NA"
descriptions[missing_name] <- pathways[missing_name]
term_names <- data.frame(Pathway = pathways, Description = descriptions)
backgrounds$KEGG <- eligible[eligible %in% kegg$GID]

# 04 每种分析的背景在三种方向间固定；BH 在每次调用内单独校正。
if (!dir.exists(opt$outdir) && !dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)) {
  stop("无法创建新输出目录：", opt$outdir)
}
write_tsv(gene_table(eligible), file.path(opt$outdir, "background.DE.tsv"))
for (analysis in names(backgrounds))
  write_tsv(gene_table(backgrounds[[analysis]]), file.path(opt$outdir, paste0("background.", analysis, ".tsv")))
summary <- list()
for (mode in names(modes)) {
  input <- gene_table(modes[[mode]])
  dir.create(file.path(opt$outdir, mode), showWarnings = FALSE)
  write_tsv(input, file.path(opt$outdir, mode, "genes.tsv"))
  for (analysis in names(backgrounds)) {
    out <- file.path(opt$outdir, mode, analysis)
    dir.create(out, showWarnings = FALSE)
    background <- backgrounds[[analysis]]
    foreground <- input$gene_id[input$gene_id %in% background]
    write_tsv(gene_table(foreground), file.path(out, "foreground.tsv"))
    result <- empty_result()
    status <- if (!length(background)) "no_annotation" else if (!length(foreground)) "empty_foreground" else "ok"
    if (status == "ok") {
      fit <- if (analysis == "KEGG") {
        clusterProfiler::enricher(gene = foreground, universe = background, TERM2GENE = kegg,
          TERM2NAME = term_names, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
          minGSSize = opt[["min-gs-size"]], maxGSSize = opt[["max-gs-size"]])
      } else {
        clusterProfiler::enrichGO(gene = foreground, universe = background, OrgDb = database,
          keyType = "GID", ont = sub("GO_", "", analysis), readable = FALSE,
          pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
          minGSSize = opt[["min-gs-size"]], maxGSSize = opt[["max-gs-size"]])
      }
      # 官方只检验前景命中的 term；直接取 result，完整保留 p/q=NA 或不显著的检验行。
      if (!is.null(fit) && nrow(fit@result)) result <- fit@result[, names(result), drop = FALSE]
      if (!nrow(result)) status <- "no_tested_terms"
    }
    significant <- result[is.finite(result$p.adjust) & result$p.adjust < opt[["p-adjust-cutoff"]], , drop = FALSE]
    write_tsv(result, file.path(out, "all.tsv"))
    write_tsv(significant, file.path(out, "significant.tsv"))
    summary[[length(summary) + 1L]] <- data.frame(mode = mode, analysis = analysis,
      eligible_de_genes = length(eligible), input_genes = nrow(input), background_genes = length(background),
      foreground_genes = length(foreground), tested_terms = nrow(result), significant_terms = nrow(significant), status = status)
  }
}
write_tsv(do.call(rbind, summary), file.path(opt$outdir, "summary.tsv"))
message("交集富集完成：", opt$outdir)
