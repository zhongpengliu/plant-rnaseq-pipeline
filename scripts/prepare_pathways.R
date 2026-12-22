#!/usr/bin/env Rscript
# 模块11：整理通路、基因/KO和两组表达矩阵；复用DESeq2模型，不重新拟合。
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(AnnotationDbi))
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))
pathway_ids <- function(ids) {
  ids <- as.character(ids)
  if (anyNA(ids) || any(!grepl("^(ko|map)?[0-9]{5}$", ids)))
    stop("通路编号应为ko00010、map00010或五位数字；YAML中纯数字编号请加引号。")
  kegg_ko_id(ids)
}

main <- function() {
  opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  top_n <- as.numeric(opt[["top-n"]])
  alpha <- as.numeric(opt[["gene-padj-cutoff"]])
  min_fc <- as.numeric(opt[["min-abs-log2fc"]])
  heatmap_genes <- match.arg(opt[["heatmap-genes"]], c("differential", "all"))

  # 01 通路选择：手填编号优先；否则按模块10的all显著KEGG结果排序。
  dictionary <- read_tsv_missing(opt[["kegg-dictionary"]])
  dictionary$Pathway <- pathway_ids(dictionary$Pathway)
  manual <- nzchar(opt$pathways) && opt$pathways != "auto"
  if (manual) {
    ids <- unique(pathway_ids(trimws(strsplit(opt$pathways, ",", fixed = TRUE)[[1L]])))
    selected <- data.frame(Pathway = ids, Description = NA_character_, selection = "manual", p.adjust = NA_real_)
  } else {
    enriched <- read_tsv_missing(opt$enrichment)
    enriched$p.adjust <- as.numeric(enriched$p.adjust)
    enriched$pvalue <- as.numeric(enriched$pvalue)
    enriched$ID <- pathway_ids(enriched$ID)
    enriched <- enriched[is.finite(enriched$p.adjust), , drop = FALSE]
    enriched <- enriched[order(enriched$p.adjust, enriched$pvalue, enriched$ID, na.last = TRUE), , drop = FALSE]
    enriched <- head(enriched[!duplicated(enriched$ID), , drop = FALSE], top_n)
    selected <- data.frame(Pathway = enriched$ID, Description = enriched$Description,
      selection = rep("enrichment_all", nrow(enriched)), p.adjust = enriched$p.adjust)
  }
  names_local <- dictionary$Pathway_Name[match(selected$Pathway, dictionary$Pathway)]
  has_name <- !is.na(names_local) & nzchar(names_local)
  selected$Description[has_name] <- names_local[has_name]
  no_name <- is.na(selected$Description) | !nzchar(selected$Description)
  selected$Description[no_name] <- selected$Pathway[no_name]

  # 02 只选当前比较的两组样本；顺序沿用模型，不求重复平均。
  model <- readRDS(opt$model)
  samples <- as.data.frame(SummarizedExperiment::colData(model))
  samples$sample_id <- colnames(model)
  contrasts <- read_tsv_missing(opt$contrasts)
  contrast <- contrasts[contrasts$contrast_id == opt$contrast, , drop = FALSE]
  if (nrow(contrast) != 1L) stop("比较表中必须恰有一条指定contrast_id。")
  factor_name <- contrast$factor[[1L]]
  groups <- c(contrast$numerator[[1L]], contrast$denominator[[1L]])
  if (!factor_name %in% names(samples) || anyNA(groups) || length(unique(groups)) != 2L)
    stop("比较因子必须在模型样本信息中存在，且分子、分母为两个不同分组。")
  if (!all(groups %in% as.character(samples[[factor_name]]))) stop("比较中的分组在模型中不存在。")
  samples <- samples[as.character(samples[[factor_name]]) %in% groups, , drop = FALSE]
  if ("by" %in% names(contrast) && !is.na(contrast$by) && nzchar(contrast$by)) {
    strata <- na.omit(c(contrast$at, contrast$baseline))
    if (!contrast$by %in% names(samples) || !length(strata) ||
        !all(strata %in% samples[[contrast$by]])) stop("通路图缺少交互比较所需样本。")
    samples <- samples[samples[[contrast$by]] %in% strata, , drop = FALSE]
  }
  samples <- samples[, c("sample_id", setdiff(names(samples), "sample_id")), drop = FALSE]

  de <- read_tsv_missing(opt[["de-results"]])
  # --lfc-source shrunk 时，用收缩值替换 log2FoldChange 参与阈值、方向和后续输出。
  de$log2FoldChange <- as.numeric(de[[lfc_column(de, opt[["lfc-source"]])]])
  de$padj <- as.numeric(de$padj)
  de$significant <- is.finite(de$padj) & de$padj < alpha &
    is.finite(de$log2FoldChange) & abs(de$log2FoldChange) >= min_fc
  de$direction <- ifelse(!is.finite(de$log2FoldChange), "unknown",
    ifelse(de$log2FoldChange > 0, "up", ifelse(de$log2FoldChange < 0, "down", "unchanged")))

  # 03 路径映射用于选通路成员；自建OrgDB提供名称和完整KO对应关系。
  mapping <- read_tsv_missing(opt[["kegg-mapping"]])
  mapping$Pathway <- pathway_ids(mapping$Pathway)
  mapping <- unique(mapping[mapping$Pathway %in% selected$Pathway & mapping$GID %in% de$gene_id,
    c("Pathway", "GID"), drop = FALSE])
  names(mapping)[2L] <- "gene_id"
  sqlite <- list.files(opt[["orgdb-library"]], pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
  if (length(sqlite) != 1L) stop("对应版本OrgDB目录中应恰有一个SQLite数据库。")
  orgdb <- AnnotationDbi::loadDb(sqlite[[1L]])
  known <- intersect(unique(mapping$gene_id), AnnotationDbi::keys(orgdb, keytype = "GID"))
  info <- data.frame(GID = character())
  columns <- intersect(c("SYMBOL", "GENENAME", "KO"), AnnotationDbi::columns(orgdb))
  if (length(known) && length(columns)) info <- AnnotationDbi::select(orgdb, keys = known, keytype = "GID", columns = columns)
  genes <- merge(mapping, de[, c("gene_id", "log2FoldChange", "padj", "significant", "direction")], by = "gene_id", sort = FALSE)
  for (column in c("SYMBOL", "GENENAME")) {
    genes[[column]] <- if (column %in% names(info)) info[[column]][match(genes$gene_id, info$GID)] else rep(NA_character_, nrow(genes))
  }
  genes$in_heatmap <- if (heatmap_genes == "differential") genes$significant else rep(TRUE, nrow(genes))
  genes <- genes[order(match(genes$Pathway, selected$Pathway), genes$gene_id),
    c("Pathway", "gene_id", "SYMBOL", "GENENAME", "log2FoldChange", "padj", "significant", "direction", "in_heatmap"), drop = FALSE]

  ko_map <- data.frame(gene_id = character(), KO = character())
  if ("KO" %in% names(info)) {
    valid <- !is.na(info$KO) & nzchar(info$KO)
    ko_map <- unique(data.frame(gene_id = info$GID[valid], KO = sub("^ko:", "", info$KO[valid])))
  }
  gene_ko <- merge(genes[, c("Pathway", "gene_id", "log2FoldChange", "padj")], ko_map, by = "gene_id", sort = FALSE)
  gene_ko <- gene_ko[order(match(gene_ko$Pathway, selected$Pathway), gene_ko$KO, gene_ko$gene_id),
    c("Pathway", "gene_id", "KO", "log2FoldChange", "padj"), drop = FALSE]

  # 04 一个KO可能对应多基因：取|log2FC|最大者，保留正负；同值按gene_id决定。
  # 完整对应关系另存gene_ko.tsv，mixed_direction提示该KO下存在相反变化。
  ko_values <- data.frame(Pathway = character(), KO = character(), log2FoldChange = numeric(),
    representative_gene = character(), genes = character(), n_genes = integer(), mixed_direction = logical())
  finite <- gene_ko[is.finite(gene_ko$log2FoldChange), , drop = FALSE]
  if (nrow(finite)) {
    groups_ko <- split(seq_len(nrow(finite)), paste(finite$Pathway, finite$KO, sep = "/"))
    ko_values <- do.call(rbind, lapply(groups_ko, function(index) {
      rows <- finite[index, , drop = FALSE]
      rows <- rows[order(-abs(rows$log2FoldChange), rows$gene_id), , drop = FALSE]
      data.frame(Pathway = rows$Pathway[1L], KO = rows$KO[1L], log2FoldChange = rows$log2FoldChange[1L],
        representative_gene = rows$gene_id[1L], genes = paste(sort(unique(rows$gene_id)), collapse = ";"),
        n_genes = length(unique(rows$gene_id)), mixed_direction = any(rows$log2FoldChange > 0) && any(rows$log2FoldChange < 0))
    }))
    ko_values <- ko_values[order(match(ko_values$Pathway, selected$Pathway), ko_values$KO), , drop = FALSE]
  }

  # 05 对原模型的全部样本做VST，再取两组；VST本身不使用两组重新拟合。
  # Z-score仅按这次展示的样本逐行计算，常量基因置0，不改变差异分析表。
  heatmap_ids <- unique(genes$gene_id[genes$in_heatmap])
  values <- matrix(numeric(), nrow = 0L, ncol = nrow(samples), dimnames = list(character(), samples$sample_id))
  if (length(heatmap_ids)) {
    transformed <- varianceStabilizingTransformation(model, blind = FALSE)
    values <- SummarizedExperiment::assay(transformed)[heatmap_ids, samples$sample_id, drop = FALSE]
  }
  deviations <- if (nrow(values)) apply(values, 1L, sd) else numeric()
  constant <- !is.finite(deviations) | deviations == 0
  deviations[constant] <- 1
  zscore <- sweep(sweep(values, 1L, rowMeans(values), "-"), 1L, deviations, "/")
  zscore[constant, ] <- 0

  # 06 保存可核对的表格；空通路/空基因同样保留表头和样本列。
  dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
  write_tsv(selected, file.path(opt$outdir, "selected_pathways.tsv"))
  write_tsv(genes, file.path(opt$outdir, "pathway_genes.tsv"))
  write_tsv(gene_ko, file.path(opt$outdir, "gene_ko.tsv"))
  write_tsv(ko_values, file.path(opt$outdir, "ko_log2fc.tsv"))
  write_tsv(data.frame(gene_id = as.character(rownames(values)), values, check.names = FALSE), file.path(opt$outdir, "heatmap.vst.tsv"))
  write_tsv(data.frame(gene_id = as.character(rownames(zscore)), zscore, check.names = FALSE), file.path(opt$outdir, "heatmap.zscore.tsv"))
  write_tsv(samples, file.path(opt$outdir, "samples.tsv"))
  summary <- data.frame(Pathway = selected$Pathway, n_model_genes = integer(nrow(selected)),
    n_differential_genes = integer(nrow(selected)), n_heatmap_genes = integer(nrow(selected)),
    n_mapped_ko = integer(nrow(selected)), n_mixed_direction_ko = integer(nrow(selected)),
    n_constant_heatmap_genes = integer(nrow(selected)), selection = selected$selection)
  # 离线作图读取生成这些表时实际使用的比较方向与阈值，避免误用后来修改的配置。
  summary$contrast_id <- rep(opt$contrast, nrow(summary))
  summary$factor <- rep(factor_name, nrow(summary))
  summary$numerator <- rep(groups[1L], nrow(summary))
  summary$denominator <- rep(groups[2L], nrow(summary))
  for (field in intersect(c("by", "at", "baseline"), names(contrast)))
    summary[[field]] <- rep(contrast[[field]], nrow(summary))
  summary$gene_padj_cutoff <- rep(alpha, nrow(summary))
  summary$min_abs_log2fc <- rep(min_fc, nrow(summary))
  summary$lfc_source <- rep(if (is.null(opt[["lfc-source"]])) "raw" else opt[["lfc-source"]], nrow(summary))
  for (i in seq_len(nrow(summary))) {
    rows <- genes[genes$Pathway == summary$Pathway[i], , drop = FALSE]
    kos <- ko_values[ko_values$Pathway == summary$Pathway[i], , drop = FALSE]
    summary$n_model_genes[i] <- nrow(rows)
    summary$n_differential_genes[i] <- sum(rows$significant)
    summary$n_heatmap_genes[i] <- sum(rows$in_heatmap)
    summary$n_mapped_ko[i] <- nrow(kos)
    summary$n_mixed_direction_ko[i] <- sum(kos$mixed_direction)
    summary$n_constant_heatmap_genes[i] <- sum(rows$gene_id[rows$in_heatmap] %in% rownames(values)[constant])
  }
  write_tsv(summary, file.path(opt$outdir, "summary.tsv"))
  message("模块11数据已保存：", opt$outdir, "；", nrow(selected), "条通路，", nrow(samples), "个独立样本。")
}

if (sys.nframe() == 0L) main()
