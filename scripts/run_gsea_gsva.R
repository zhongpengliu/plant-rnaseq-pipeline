#!/usr/bin/env Rscript
# v28 使用现有 Wald 统计量做预排序 GSEA，使用相同实验设计比较 GSVA 得分。
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
lib <- file.path(dirname(normalizePath(script_file)), "lib")
for (file in c("common.R", "design.R", "gsea_gsva.R")) source(file.path(lib, file))

args <- commandArgs(TRUE)
smoke <- "--smoke" %in% args
opt <- parse_cli_args(args[args != "--smoke"], defaults = list(cores = "1"),
                      allowed = c("config", "project", "outdir", "samples",
                                  "contrasts", "cores", "min-size", "max-size"))
if (is.null(opt$config)) stop("必须指定 --config <项目配置>。")
if (!requireNamespace("GSVA", quietly = TRUE) || !"gsvaParam" %in% getNamespaceExports("GSVA"))
  stop("缺少 GSVA::gsvaParam，请先运行 bash scripts/install_gsea_gsva_env.sh。")
suppressPackageStartupMessages(library(ggplot2))
cfg <- yaml::read_yaml(opt$config)
gcfg <- cfg$gsea_gsva
if (isTRUE(cfg$annotation_mode %in% c("eggnog5", "eggnog7")))
  gcfg$annotation_sources <- cfg$annotation_mode
project <- normalizePath(if (is.null(opt$project)) dirname(opt$config) else opt$project, mustWork = TRUE)
metadata_path <- function(key) {
  if (!is.null(opt[[key]])) return(opt[[key]])
  path <- path.expand(cfg[[key]])
  if (startsWith(path, "/")) path else file.path(project, path)
}
result_name <- if (smoke) "gsea_gsva_smoke" else "gsea_gsva"
outdir <- if (is.null(opt$outdir)) file.path(project, "results", result_name) else opt$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir, mustWork = TRUE)
get_list <- function(name, default = NULL) {
  values <- gcfg[[name]]
  if (is.null(values)) values <- default
  values <- unlist(values, use.names = FALSE)
  if (!is.character(values) || !length(values) || anyNA(values) || any(!nzchar(values)) ||
      anyDuplicated(values) || (!is.null(default) && !all(values %in% default)))
    stop("gsea_gsva.", name, " 应为非空且无重复的有效名称列表。")
  values
}
positive_int <- function(value, default = NULL) {
  if (is.null(value)) value <- default
  value <- as.numeric(value)
  if (length(value) != 1L || !is.finite(value) || value <= 0 || value > .Machine$integer.max ||
      value != floor(value)) stop("核心数、基因集大小和随机种子必须是正整数。")
  as.integer(value)
}
comparisons <- get_list("comparisons")
sources <- get_list("annotation_sources", c("eggnog5", "eggnog7"))
collections <- get_list("collections", c("GO_BP", "GO_CC", "GO_MF", "KEGG"))
if (!is.null(gcfg$ranking_metric) && !identical(gcfg$ranking_metric, "stat"))
  stop("gsea_gsva.ranking_metric 仅支持 stat。")
if (smoke) {
  comparisons <- comparisons[1L]
  sources <- sources[1L]
  collections <- if ("KEGG" %in% collections) "KEGG" else collections[1L]
}
cores <- positive_int(opt$cores)
seed <- positive_int(gcfg$seed, 25L)
min_size <- positive_int(opt[["min-size"]], if (is.null(gcfg$min_size)) 10L else gcfg$min_size)
max_size <- positive_int(opt[["max-size"]], if (is.null(gcfg$max_size)) 500L else gcfg$max_size)
if (min_size > max_size) stop("min_size 不能超过 max_size。")
alpha <- if (is.null(gcfg$alpha)) 0.05 else gcfg$alpha
if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
  stop("gsea_gsva.alpha 须在 (0,1) 范围内。")
n_perm <- if (smoke) 1000L else 10000L
backend <- function(limit) {
  if (cores == 1L) BiocParallel::SerialParam(RNGseed = seed) else
    BiocParallel::MulticoreParam(workers = min(cores, limit), progressbar = FALSE, RNGseed = seed)
}
de_dir <- file.path(project, "results/de")
x <- gsva_inputs(read_tsv(file.path(de_dir, "normalized_counts.tsv")),
                 read_tsv(metadata_path("samples")), read_tsv(metadata_path("contrasts")),
                 cfg$differential_expression, comparisons)
ranks <- setNames(lapply(comparisons, function(id) {
  table <- read_tsv(file.path(de_dir, "contrasts", paste0(id, ".tsv")))
  gsea_ranks(table, rownames(x$expr))
}), comparisons)
gsea_root <- file.path(outdir, "gsea")
gsva_root <- file.path(outdir, "gsva")
for (path in c(gsea_root, file.path(gsva_root, c("scores", "limma", "heatmaps"))))
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
write_tsv(data.frame(sample_id = rownames(x$meta), x$meta, check.names = FALSE),
          file.path(gsva_root, "sample_annotation.tsv"))
transform_note <- c("GSVA input: log2(DESeq2 normalized_counts + 1); kcdf = Gaussian.",
                    sprintf("%d genes x %d samples before removing constant rows.", nrow(x$expr), ncol(x$expr)))
writeLines(transform_note, file.path(gsva_root, "expression_transform.txt"))

# 与 DE 表一样按字符读取标识符，保留 001。KEGG 无字典名称时仍允许有效编号参与统计。
read_catalog <- function(source) {
  org <- file.path(project, "results/annotations", source, "orgdb")
  catalog <- list()
  make_sets <- function(gene, term, label) {
    sets <- lapply(split(gene, term), unique)
    names <- setNames(label[match(names(sets), term)], names(sets))
    list(sets = sets, names = names)
  }
  if ("KEGG" %in% collections) {
    dt <- read_tsv(file.path(org, "kegg_pathways.tsv"))
    if (!all(c("GID", "Pathway") %in% names(dt)) ||
        any(!grepl("^(ko|map)?[0-9]{5}$", dt$Pathway)) || any(!nzchar(dt$GID)))
      stop("无效的 KEGG 映射表。")
    ids <- kegg_ko_id(dt$Pathway)
    label <- if ("Pathway_Name" %in% names(dt)) dt$Pathway_Name else ids
    missing <- !nzchar(label) | label == "NA"
    label[missing] <- ids[missing]
    catalog$KEGG <- make_sets(dt$GID, ids, label)
  }
  if (any(startsWith(collections, "GO_"))) {
    dt <- read_tsv(file.path(org, "gene2go.tsv"))
    if (!all(c("GID", "GO") %in% names(dt)) || any(!nzchar(dt$GID))) stop("无效的 GO 映射表。")
    known <- intersect(unique(dt$GO), AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"))
    if (length(known) < length(unique(dt$GO))) warning("GO.db 未识别的 GO ID 已排除。")
    go <- if (length(known)) {
      suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = known, keytype = "GOID",
                                              columns = c("TERM", "ONTOLOGY")))
    } else data.frame(GOID = character(), TERM = character(), ONTOLOGY = character())
    idx <- match(dt$GO, go$GOID)
    for (ontology in c("BP", "CC", "MF")) {
      keep <- which(go$ONTOLOGY[idx] == ontology)
      catalog[[paste0("GO_", ontology)]] <- make_sets(dt$GID[keep], dt$GO[keep], go$TERM[idx[keep]])
    }
  }
  catalog
}
filter_sets <- function(sets, universe) {
  selected <- lapply(sets, intersect, universe)
  selected[lengths(selected) >= min_size & lengths(selected) <= max_size]
}
run_gsea <- function(rank, sets, labels) {
  # fgsea 的 ES 需要集合之外至少有一个基因。
  selected <- filter_sets(sets, names(rank))
  selected <- selected[lengths(selected) < length(rank)]
  if (!length(selected))
    return(data.frame(pathway = character(), term_name = character(), pval = numeric(), padj = numeric(),
                      log2err = numeric(), ES = numeric(), NES = numeric(), size = integer(), leadingEdge = character()))
  set.seed(seed)
  result <- as.data.frame(fgsea::fgseaMultilevel(pathways = selected, stats = rank, minSize = min_size,
                           maxSize = max_size, eps = 1e-50, nPermSimple = n_perm, BPPARAM = backend(16L)))
  result$term_name <- unname(labels[result$pathway])
  result$leadingEdge <- vapply(result$leadingEdge, paste, collapse = ";", FUN.VALUE = "")
  result[order(result$padj, result$pval, -abs(result$NES), result$pathway),
         c("pathway", "term_name", "pval", "padj", "log2err", "ES", "NES", "size", "leadingEdge")]
}

plot_gsea <- function(tt, sets, rank, label, dest) {
  pdf(dest, width = 8, height = 5, useDingbats = FALSE)
  on.exit(dev.off())
  top <- tt[is.finite(tt$NES) & is.finite(tt$padj), , drop = FALSE]
  if (!nrow(top)) {
    plot.new()
    text(0.5, 0.5, "No gene sets with finite NES and adjusted P")
    return(invisible(NULL))
  }
  top <- if (any(top$padj < alpha)) head(top[top$padj < alpha, ], 20L) else head(top, 10L)
  for (i in seq_len(nrow(top))) {
    id <- top$pathway[i]
    print(fgsea::plotEnrichment(sets[[id]], rank) + theme_bw() +
            labs(title = paste(id, top$term_name[i]),
                 subtitle = sprintf("%s   NES = %.3f   BH = %.3g", label, top$NES[i], top$padj[i])))
  }
  top$pathway <- factor(top$pathway, levels = rev(top$pathway))
  print(ggplot(top, aes(x = NES, y = pathway, fill = padj < alpha)) +
          geom_col() + theme_bw() + labs(title = label, y = NULL, fill = sprintf("BH < %g", alpha)))
}

plot_scores <- function(scores, tests, labels, stem) {
  selected <- if (nrow(scores)) gsva_heatmap_rows(scores, tests, alpha) else list(ids = character())
  dest <- file.path(gsva_root, "heatmaps", stem)
  height <- max(6, 0.22 * length(selected$ids) + 3)
  for (ext in c("pdf", "png")) {
    path <- paste0(dest, ".", ext)
    if (ext == "pdf") pdf(path, width = 11, height = height, useDingbats = FALSE) else
      png(path, width = 11, height = height, units = "in", res = 150)
    tryCatch({
      if (!length(selected$ids)) {
        plot.new()
        text(0.5, 0.5, "No variable GSVA scores")
      } else {
        mat <- scores[selected$ids, , drop = FALSE]
        row_labels <- paste0(selected$ids, " ", labels[selected$ids])
        pheatmap::pheatmap(mat, labels_row = substr(row_labels, 1L, 80L), annotation_col = x$meta,
                           cluster_rows = nrow(mat) > 1L, scale = "row", fontsize_row = 6,
                           fontsize_col = 8, main = paste(stem, selected$title), border_color = NA)
      }
    }, finally = dev.off())
  }
}

# GSVA 会剔除常数行。先按同一条件过滤基因集，保证没有可检验集合时输出带表头的空表。
variable <- apply(x$expr, 1L, function(row) diff(range(row)) > 0)
expr <- x$expr[variable, , drop = FALSE]
gsea_summary <- gsva_summary <- list()
for (source in sources) {
  catalog <- read_catalog(source)
  for (collection in collections) {
    info <- catalog[[collection]]
    stem <- paste(source, collection, sep = "_")
    for (id in comparisons) {
      message("GSEA ", stem, " ", id)
      dir <- file.path(gsea_root, source, id)
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      rank <- ranks[[id]]
      tt <- run_gsea(rank, info$sets, info$names)
      write_tsv(tt, file.path(dir, paste0(collection, ".tsv")))
      plot_gsea(tt, info$sets, rank, paste(id, stem), file.path(dir, paste0(collection, "_plots.pdf")))
      gsea_summary[[length(gsea_summary) + 1L]] <- data.frame(
        contrast = id, annotation_source = source, collection = collection, n_genes_ranked = length(rank),
        n_ties_in_stat = sum(duplicated(rank) | duplicated(rank, fromLast = TRUE)),
        n_sets_input = length(info$sets), n_sets_tested = nrow(tt), n_finite_padj = sum(is.finite(tt$padj)),
        alpha = alpha, n_significant = sum(tt$padj < alpha, na.rm = TRUE),
        n_padj_lt_0.05 = sum(tt$padj < 0.05, na.rm = TRUE))
    }
    sets <- filter_sets(info$sets, rownames(expr))
    message("GSVA ", stem, " ", length(sets), " sets after size filtering")
    scores <- matrix(numeric(), 0L, ncol(expr), dimnames = list(NULL, colnames(expr)))
    if (length(sets)) {
      param <- GSVA::gsvaParam(exprData = expr, geneSets = sets, minSize = min_size,
                               maxSize = max_size, kcdf = "Gaussian")
      scores <- as.matrix(GSVA::gsva(param, verbose = !smoke, BPPARAM = backend(8L)))
      if (!setequal(rownames(scores), names(sets))) stop("GSVA 返回的通路 ID 与输入不一致。")
    }
    tests <- gsva_limma(scores, x$design, x$contrasts)
    if (!identical(names(tests), comparisons)) stop("GSVA 实际比较与配置不一致。")
    ids <- as.character(rownames(scores))
    write_tsv(data.frame(pathway = ids, term_name = unname(info$names[ids]), scores, check.names = FALSE),
              file.path(gsva_root, "scores", paste0(stem, ".tsv")))
    for (id in comparisons) {
      tt <- tests[[id]]
      tt$term_name <- unname(info$names[tt$pathway])
      tt$annotation_source <- rep(source, nrow(tt))
      tt$collection <- rep(collection, nrow(tt))
      tt$contrast <- rep(id, nrow(tt))
      write_tsv(tt, file.path(gsva_root, "limma", paste0(stem, "_", id, ".tsv")))
      gsva_summary[[length(gsva_summary) + 1L]] <- data.frame(
        annotation_source = source, collection = collection, contrast = id, n_sets = nrow(tt),
        alpha = alpha, n_significant = sum(tt$adj.P.Val < alpha, na.rm = TRUE),
        n_adj_p_lt_0.05 = sum(tt$adj.P.Val < 0.05, na.rm = TRUE))
    }
    plot_scores(scores, tests, info$names, stem)
  }
}
write_tsv(do.call(rbind, gsea_summary), file.path(gsea_root, "summary.tsv"))
write_tsv(do.call(rbind, gsva_summary), file.path(gsva_root, "limma_summary.tsv"))
pkgs <- c("fgsea", "GSVA", "limma", "BiocParallel", "ggplot2", "pheatmap")
if (any(startsWith(collections, "GO_"))) pkgs <- c(pkgs, "GO.db", "AnnotationDbi")
versions <- data.frame(package = pkgs,
                       version = vapply(pkgs, function(p) as.character(packageVersion(p)), ""),
                       lib = vapply(pkgs, find.package, ""), R = R.version.string)
write_tsv(versions, file.path(outdir, "software_versions.tsv"))
params <- list(project = project, outdir = outdir, smoke = smoke, contrasts = as.list(comparisons),
               annotation_sources = as.list(sources), collections = as.list(collections),
               design = x$design_formula,
               ranking_metric = "DESeq2 Wald stat", gsea_method = "fgsea::fgseaMultilevel",
               gsea_eps = 1e-50, gsea_nPermSimple = n_perm, min_size = min_size, max_size = max_size,
               gsva_interface = "GSVA::gsvaParam", gsva_kcdf = "Gaussian",
               gsva_expression = "log2(normalized_counts + 1)", multiple_testing = "BH",
               alpha = alpha, seed = seed, cores = cores)
yaml::write_yaml(params, file.path(outdir, "parameters.yaml"))
details <- vapply(seq_len(nrow(x$comparisons)), function(i) {
  row <- x$comparisons[i, ]
  if (nzchar(row$by)) {
    question <- sprintf("(%s / %s) in %s=%s", row$numerator, row$denominator, row$by, row$at)
    if (nzchar(row$baseline)) question <- paste0(question, " vs the same ratio in ", row$by, "=", row$baseline)
    return(paste("-", row$contrast_id, question))
  }
  values <- x$meta[[row$factor]]
  sprintf("- %s (%s) — %s (n=%d) / %s (n=%d)", row$contrast_id, row$factor, row$numerator,
          sum(values == row$numerator), row$denominator, sum(values == row$denominator))
}, "")
writeLines(c("# GSEA 与 GSVA（v28）", "",
  if (smoke) "本次为小规模验证。" else "本次按配置运行。请以两个 summary 表列出的结果为准，忽略旧配置留下的文件。",
  sprintf("纳入 %d 个样本，设计为 %s。以下列出分子组和分母组，n 为样本数。", ncol(x$expr), params$design),
  details, "",
  sprintf("注释来源为 %s，基因集为 %s，大小范围 %d–%d。", paste(sources, collapse = ", "),
          paste(collections, collapse = ", "), min_size, max_size),
  if (any(startsWith(collections, "GO_"))) "GO 采用 gene2go.tsv 的直接注释。",
  if ("KEGG" %in% collections) "KEGG 采用 kegg_pathways.tsv 的基因与通路对应关系。",
  sprintf("各来源、集合和比较分别进行 BH 校正，显著标准为校正 P < %g。", alpha),
  "GSEA 使用有限的 DESeq2 Wald stat 降序，正值偏向分子组。同分时按原始 log2FC 降序和基因 ID 排序。",
  sprintf("fgseaMultilevel 使用 eps=1e-50、nPermSimple=%d、seed=%d，汇总见 gsea/summary.tsv。", n_perm, seed),
  transform_note, "limma 沿用差异模型的设计和比较方向，logFC 为 GSVA 得分的调整后差值。",
  "汇总见 gsva/limma_summary.tsv。热图按通路 ID 对齐各比较，取任一比较显著的前 60 条可变通路。",
  "若无可展示显著通路则选标准差最大的 40 条，按行标准化。没有合格基因集时保留空表和说明图。",
  "通过 run.sh 运行时，火山图分别保存在 gsea/volcano/ 与 gsva/volcano/。按来源、集合和比较分开，标注清单为 volcano.labels.tsv。",
  "GSEA 横轴为 NES，GSVA 横轴为 limma 评分差。纵轴为 -log10(校正 P)。启用多组拼图后，符合条件的组写入各自的 volcano_panels/。",
  "参数和软件版本见 parameters.yaml 及 software_versions.tsv。"), file.path(outdir, "README.md"))
