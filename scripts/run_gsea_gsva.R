#!/usr/bin/env Rscript
# 官方模板 v23：用现有差异表与注释做 preranked GSEA（fgseaMultilevel，DESeq2 Wald stat）
# 和 GSVA（gsvaParam）。不重跑差异、注释、WGCNA 或 ORA 富集。

suppressPackageStartupMessages({
  library(methods)
})

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  opt <- list(
    project = NA_character_,
    outdir = NA_character_,
    lib = NA_character_,
    config = NA_character_,
    cores = 4L,
    min_size = 10L,
    max_size = 500L,
    smoke = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (key == "--smoke") {
      opt$smoke <- TRUE
      i <- i + 1L
      next
    }
    if (i == length(args)) stop("Missing value for ", key)
    val <- args[[i + 1L]]
    if (key == "--project") opt$project <- val
    else if (key == "--outdir") opt$outdir <- val
    else if (key == "--lib") opt$lib <- val
    else if (key == "--config") opt$config <- val
    else if (key == "--cores") opt$cores <- as.integer(val)
    else if (key == "--min-size") opt$min_size <- as.integer(val)
    else if (key == "--max-size") opt$max_size <- as.integer(val)
    else stop("Unknown argument: ", key)
    i <- i + 2L
  }
  if (is.na(opt$project) || is.na(opt$outdir)) {
    stop("Usage: run_gsea_gsva.R --project DIR --outdir DIR [--lib DIR] [--cores N] [--min-size 10] [--max-size 500] [--smoke]")
  }
  opt
}

opt <- parse_args()
if (!is.na(opt$lib) && dir.exists(opt$lib)) {
  lib <- normalizePath(opt$lib)
  if (grepl("\\.pixi(/|$)", lib)) stop("Refusing to use a .pixi library path")
  .libPaths(c(lib, .libPaths()))
}

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(ggplot2)
  library(GO.db)
  library(AnnotationDbi)
  library(limma)
  library(pheatmap)
  library(GSVA)
  library(BiocParallel)
})

stopifnot(exists("gsvaParam", where = asNamespace("GSVA"), inherits = FALSE))

project <- normalizePath(opt$project)
outdir <- opt$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir)
min_size <- opt$min_size
max_size <- opt$max_size
n_cores <- max(1L, opt$cores)
# GSVA/fgsea 不必占满作业的全部核；64 核时限制并行，避免过订阅。
n_gsea_proc <- min(n_cores, 16L)
n_gsva_proc <- min(n_cores, 8L)
smoke <- isTRUE(opt$smoke)

contrasts <- c("LL_1_vs_NL_1", "LL_2_vs_NL_2", "LL_3_vs_NL_3")
sources <- c("eggnog5", "eggnog7")
collections_all <- c("GO_BP", "GO_CC", "GO_MF", "KEGG")
if (!is.na(opt$config) && file.exists(opt$config)) {
  cfg <- yaml::read_yaml(opt$config)
  gcfg <- cfg$gsea_gsva
  if (!is.null(gcfg$comparisons) && length(gcfg$comparisons) > 0) {
    contrasts <- unlist(gcfg$comparisons)
  } else if (!is.null(cfg$enrichment$comparisons) && length(cfg$enrichment$comparisons) > 0) {
    contrasts <- unlist(cfg$enrichment$comparisons)
  }
  if (!is.null(gcfg$annotation_sources) && length(gcfg$annotation_sources) > 0) {
    sources <- unlist(gcfg$annotation_sources)
  }
  if (!is.null(gcfg$collections) && length(gcfg$collections) > 0) {
    collections_all <- unlist(gcfg$collections)
  }
  if (!is.null(gcfg$min_size)) min_size <- as.integer(gcfg$min_size)
  if (!is.null(gcfg$max_size)) max_size <- as.integer(gcfg$max_size)
}
if (smoke) {
  contrasts <- contrasts[1]
  sources <- sources[1]
  collections_all <- intersect(collections_all, "KEGG")
  if (length(collections_all) == 0) collections_all <- "KEGG"
}

log_file <- file.path(outdir, "run.log")
log_con <- file(log_file, open = "at")
sink(log_con, type = "output", split = TRUE)
sink(log_con, type = "message", append = TRUE)
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

msg <- function(...) cat(format(Sys.time(), "%F %T"), ..., "\n")
msg("Starting GSEA/GSVA; smoke=", smoke, " outdir=", outdir)

pkg_info <- function(pkgs) {
  rows <- lapply(pkgs, function(p) {
    loc <- tryCatch(find.package(p), error = function(e) NA_character_)
    data.frame(
      package = p,
      version = if (is.na(loc)) NA_character_ else as.character(utils::packageVersion(p)),
      lib = if (is.na(loc)) NA_character_ else loc,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

versions <- pkg_info(c(
  "fgsea", "GSVA", "clusterProfiler", "enrichplot", "GO.db", "AnnotationDbi",
  "limma", "ggplot2", "pheatmap", "data.table", "DESeq2", "BiocParallel", "BiocManager"
))
versions$R <- paste(R.version$major, R.version$minor, sep = ".")
write.table(versions, file.path(outdir, "software_versions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
msg("R ", paste(R.version$major, R.version$minor, sep = "."),
    " fgsea ", as.character(utils::packageVersion("fgsea")),
    " GSVA ", as.character(utils::packageVersion("GSVA")))

# ---------------------------------------------------------------------------
# Gene sets
# ---------------------------------------------------------------------------
go_annot <- AnnotationDbi::select(
  GO.db,
  keys = AnnotationDbi::keys(GO.db, keytype = "GOID"),
  columns = c("TERM", "ONTOLOGY"),
  keytype = "GOID"
)
setDT(go_annot)
setnames(go_annot, c("GOID", "TERM", "ONTOLOGY"), c("id", "name", "ontology"))
go_annot <- unique(go_annot, by = "id")

read_go_sets <- function(path) {
  dt <- fread(path, select = c("GID", "GO"))
  dt <- unique(dt[!is.na(GID) & GID != "" & !is.na(GO) & GO != ""])
  dt <- merge(dt, go_annot, by.x = "GO", by.y = "id", all.x = TRUE)
  unknown <- dt[is.na(ontology), unique(GO)]
  dt <- dt[!is.na(ontology)]
  split_ont <- split(dt, dt$ontology)
  out <- lapply(c("BP", "CC", "MF"), function(ont) {
    sub <- split_ont[[ont]]
    if (is.null(sub) || nrow(sub) == 0) {
      return(list(sets = list(), names = character(), ontology = ont, n_term = 0L, n_gene = 0L))
    }
    sets <- split(sub$GID, sub$GO)
    sets <- lapply(sets, unique)
    nms <- unique(sub[, .(GO, name)])
    name_map <- setNames(nms$name, nms$GO)
    list(sets = sets, names = name_map, ontology = ont,
         n_term = length(sets), n_gene = uniqueN(sub$GID),
         n_unmapped_go = length(unknown))
  })
  names(out) <- c("GO_BP", "GO_CC", "GO_MF")
  attr(out, "n_unmapped_go") <- length(unknown)
  out
}

read_kegg_sets <- function(path) {
  dt <- fread(path)
  if ("Mapping_Status" %in% names(dt)) {
    # 保留已映射通路；空状态也保留，避免误删。
    dt <- dt[is.na(Mapping_Status) | Mapping_Status == "" | Mapping_Status == "mapped"]
  }
  dt <- dt[!is.na(GID) & GID != "" & !is.na(Pathway) & Pathway != ""]
  dt <- unique(dt[, .(GID, Pathway, Pathway_Name)])
  sets <- split(dt$GID, dt$Pathway)
  sets <- lapply(sets, unique)
  nms <- dt[, .(name = Pathway_Name[!is.na(Pathway_Name) & Pathway_Name != ""][1]), by = Pathway]
  name_map <- setNames(nms$name, nms$Pathway)
  list(sets = sets, names = name_map, ontology = "KEGG",
       n_term = length(sets), n_gene = uniqueN(dt$GID))
}

filter_sets <- function(sets, universe, min_size, max_size) {
  out <- lapply(sets, function(genes) intersect(unique(genes), universe))
  keep <- vapply(out, function(x) length(x) >= min_size && length(x) <= max_size, logical(1))
  out[keep]
}

gene_set_catalog <- list()
for (src in sources) {
  orgdb <- file.path(project, "results/annotations", src, "orgdb")
  go <- read_go_sets(file.path(orgdb, "gene2go.tsv"))
  kegg <- read_kegg_sets(file.path(orgdb, "kegg_pathways.tsv"))
  gene_set_catalog[[src]] <- c(go, list(KEGG = kegg))
  msg(src, " gene sets: ",
      paste(sprintf("%s %d terms/%d genes",
                    names(gene_set_catalog[[src]]),
                    vapply(gene_set_catalog[[src]], `[[`, integer(1), "n_term"),
                    vapply(gene_set_catalog[[src]], `[[`, integer(1), "n_gene")),
            collapse = "; "),
      "; unmapped GO=", attr(go, "n_unmapped_go"))
}

collections <- collections_all

# ---------------------------------------------------------------------------
# GSEA
# ---------------------------------------------------------------------------
gsea_root <- file.path(outdir, "gsea")
dir.create(gsea_root, recursive = TRUE, showWarnings = FALSE)

read_ranks <- function(contrast) {
  f <- file.path(project, "results/de/contrasts", paste0(contrast, ".tsv"))
  dt <- fread(f)
  if (!all(c("gene_id", "stat", "log2FoldChange") %in% names(dt))) {
    stop("Contrast table missing expected columns: ", f)
  }
  dt <- dt[!is.na(gene_id) & gene_id != "" & is.finite(stat)]
  if (anyDuplicated(dt$gene_id)) {
    dt <- dt[!duplicated(gene_id)]
  }
  n_tie <- sum(duplicated(dt$stat) | duplicated(dt$stat, fromLast = TRUE))
  # 排序指标是 DESeq2 Wald stat。若有完全相同的 stat，用极小的 log2FC 分量稳定破同，
  # 其量级远小于可分辨的 stat 差异，不改变主排序。
  score <- dt$stat
  if (n_tie > 0) {
    score <- dt$stat + dt$log2FoldChange * 1e-9
    msg(contrast, ": ", n_tie, " genes share a tied Wald stat; applied 1e-9 * log2FC tie-break")
  }
  ranks <- setNames(score, dt$gene_id)
  ranks <- sort(ranks, decreasing = TRUE)
  attr(ranks, "n_tie") <- n_tie
  attr(ranks, "n_gene") <- length(ranks)
  ranks
}

run_one_gsea <- function(ranks, sets, set_names, dest_tsv) {
  sets_use <- filter_sets(sets, names(ranks), min_size, max_size)
  if (length(sets_use) == 0) {
    write.table(data.frame(), dest_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
    return(data.table())
  }
  res <- fgsea::fgseaMultilevel(
    pathways = sets_use,
    stats = ranks,
    minSize = min_size,
    maxSize = max_size,
    eps = 1e-50,
    nPermSimple = if (smoke) 1000L else 10000L,
    nproc = n_gsea_proc
  )
  setDT(res)
  if (nrow(res) == 0) {
    fwrite(res, dest_tsv, sep = "\t")
    return(res)
  }
  res[, term_name := set_names[pathway]]
  res[, leadingEdge := vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1))]
  setcolorder(res, c("pathway", "term_name", "pval", "padj", "log2err", "ES", "NES",
                     "size", "leadingEdge"))
  # setorder 不能解析 abs(NES)，会把 abs 当成列名。
  res <- res[order(padj, pval, -abs(NES))]
  fwrite(res, dest_tsv, sep = "\t")
  res
}

# Enrichment curve: fgsea::plotEnrichment uses base/grid in some versions and ggplot in others.
save_enrichment_plots <- function(res, sets, ranks, plot_pdf, plot_dir, prefix) {
  if (nrow(res) == 0) return(invisible(NULL))
  top <- res[padj < 0.05]
  if (nrow(top) == 0) top <- res[1:min(10L, nrow(res))]
  top <- head(top, 20L)
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  pdf(plot_pdf, width = 7, height = 4.8, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  for (i in seq_len(nrow(top))) {
    id <- top$pathway[i]
    title <- sprintf("%s  %s\nNES=%.3f  padj=%s",
                     id,
                     ifelse(is.na(top$term_name[i]) | top$term_name[i] == "", "", top$term_name[i]),
                     top$NES[i],
                     format(top$padj[i], digits = 3, scientific = TRUE))
    p <- try(fgsea::plotEnrichment(sets[[id]], ranks) +
               ggplot2::ggtitle(title) +
               ggplot2::theme_bw(base_size = 10) +
               ggplot2::theme(plot.title = ggplot2::element_text(size = 9)),
             silent = TRUE)
    if (inherits(p, "try-error") || !inherits(p, "ggplot")) {
      fgsea::plotEnrichment(sets[[id]], ranks)
      title(main = title, cex.main = 0.8)
    } else {
      print(p)
    }
  }
  # NES barplot of the same terms
  bar <- copy(top)
  bar[, label := ifelse(is.na(term_name) | term_name == "", pathway,
                        paste0(pathway, ": ", term_name))]
  bar[, label := factor(label, levels = rev(label))]
  bar[, sig := ifelse(!is.na(padj) & padj < 0.05, "padj < 0.05", "not significant")]
  gp <- ggplot(bar, aes(x = NES, y = label, fill = sig)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("padj < 0.05" = "#0072B2", "not significant" = "#999999")) +
    theme_bw(base_size = 10) +
    theme(axis.text.y = element_text(size = 7), legend.title = element_blank()) +
    labs(title = prefix, y = NULL, x = "NES")
  print(gp)
  invisible(NULL)
}

gsea_summary <- list()
for (contrast in contrasts) {
  ranks <- read_ranks(contrast)
  msg("Ranks ", contrast, ": ", attr(ranks, "n_gene"), " genes; ranking metric = DESeq2 Wald stat")
  for (src in sources) {
    for (coll in collections) {
      info <- gene_set_catalog[[src]][[coll]]
      dest_dir <- file.path(gsea_root, src, contrast)
      dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
      dest_tsv <- file.path(dest_dir, paste0(coll, ".tsv"))
      msg("GSEA ", contrast, " ", src, " ", coll)
      res <- run_one_gsea(ranks, info$sets, info$names, dest_tsv)
      n_sig <- if (nrow(res)) sum(!is.na(res$padj) & res$padj < 0.05) else 0L
      gsea_summary[[length(gsea_summary) + 1L]] <- data.table(
        contrast = contrast, annotation_source = src, collection = coll,
        n_genes_ranked = attr(ranks, "n_gene"),
        n_ties_in_stat = attr(ranks, "n_tie"),
        n_sets_input = length(info$sets),
        n_sets_tested = if (nrow(res)) nrow(res) else 0L,
        n_padj_lt_0.05 = n_sig
      )
      if (nrow(res) > 0) {
        save_enrichment_plots(
          res, info$sets, ranks,
          plot_pdf = file.path(dest_dir, paste0(coll, "_plots.pdf")),
          plot_dir = dest_dir,
          prefix = paste(contrast, src, coll)
        )
      }
    }
  }
}
gsea_summary_dt <- rbindlist(gsea_summary)
fwrite(gsea_summary_dt, file.path(gsea_root, "summary.tsv"), sep = "\t")

# ---------------------------------------------------------------------------
# GSVA: log2(normalized_counts + 1) on all genes in the DE normalized matrix
# ---------------------------------------------------------------------------
gsva_root <- file.path(outdir, "gsva")
dir.create(gsva_root, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(gsva_root, "scores"), showWarnings = FALSE)
dir.create(file.path(gsva_root, "limma"), showWarnings = FALSE)
dir.create(file.path(gsva_root, "heatmaps"), showWarnings = FALSE)

counts_file <- file.path(project, "results/de/normalized_counts.tsv")
counts <- fread(counts_file)
gene_ids <- counts$gene_id
expr <- as.matrix(counts[, -1, with = FALSE])
rownames(expr) <- gene_ids
storage.mode(expr) <- "double"
# 优先用全部基因的合理变换，不丢弃 WGCNA 过滤掉的基因。
# 输入是 DESeq2 size-factor 归一化计数（normalized_counts.tsv，29634 基因 × 27 样本）。
# 变换：log2(normalized + 1)。这不是 WGCNA 的 genes.vst.tsv（仅 26491 基因）。
expr_log <- log2(expr + 1)
transform_note <- paste(
  "GSVA expression: log2(normalized_counts + 1).",
  "Source: results/de/normalized_counts.tsv (DESeq2 size-factor normalized counts).",
  sprintf("Matrix: %d genes x %d samples.", nrow(expr_log), ncol(expr_log)),
  "WGCNA VST (results/wgcna/genes.vst.tsv) was not used, so genes filtered during WGCNA were retained.",
  "Because the values are continuous/log-like, gsvaParam(kcdf = 'Gaussian') was used."
)
writeLines(transform_note, file.path(gsva_root, "expression_transform.txt"))
msg(transform_note)

samples <- fread(file.path(project, "samples.tsv"), select = c("sample_id", "condition"))
if (!all(colnames(expr_log) %in% samples$sample_id)) {
  stop("normalized_counts sample names do not match samples.tsv")
}
samples <- samples[match(colnames(expr_log), sample_id)]
samples[, treatment := sub("_[0-9]+$", "", condition)]
samples[, timepoint := sub("^[A-Z]+_", "", condition)]
fwrite(samples, file.path(gsva_root, "sample_annotation.tsv"), sep = "\t")

# Primary contrasts: three LL vs NL time points; also ML vs NL (same n=3 caveat).
contrast_pairs <- list(
  LL_1_vs_NL_1 = c("LL_1", "NL_1"),
  LL_2_vs_NL_2 = c("LL_2", "NL_2"),
  LL_3_vs_NL_3 = c("LL_3", "NL_3"),
  ML_1_vs_NL_1 = c("ML_1", "NL_1"),
  ML_2_vs_NL_2 = c("ML_2", "NL_2"),
  ML_3_vs_NL_3 = c("ML_3", "NL_3")
)
if (smoke) {
  contrast_pairs <- contrast_pairs[c("LL_1_vs_NL_1")]
}

bpparam <- MulticoreParam(workers = n_gsva_proc, progressbar = FALSE)
gsva_summary <- list()

run_limma_contrasts <- function(score_mat, samples, pairs) {
  group <- factor(samples$condition)
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(score_mat, design)
  avail <- levels(group)
  keep <- vapply(pairs, function(x) all(x %in% avail), logical(1))
  pairs <- pairs[keep]
  if (length(pairs) == 0) return(list())
  expr <- paste0(
    "limma::makeContrasts(",
    paste(sprintf("%s = %s - %s", names(pairs),
                  vapply(pairs, `[[`, character(1), 1),
                  vapply(pairs, `[[`, character(1), 2)), collapse = ", "),
    ", levels = design)"
  )
  contr <- eval(parse(text = expr))
  fit2 <- contrasts.fit(fit, contr)
  fit2 <- eBayes(fit2)
  out <- list()
  for (nm in colnames(contr)) {
    tt <- topTable(fit2, coef = nm, number = Inf, sort.by = "P", adjust.method = "BH")
    tt$pathway <- rownames(tt)
    setDT(tt)
    setcolorder(tt, c("pathway", setdiff(names(tt), "pathway")))
    out[[nm]] <- tt
  }
  out
}

for (src in sources) {
  for (coll in collections) {
    info <- gene_set_catalog[[src]][[coll]]
    sets_use <- filter_sets(info$sets, rownames(expr_log), min_size, max_size)
    msg("GSVA ", src, " ", coll, ": ", length(sets_use), " sets after size filter")
    if (length(sets_use) == 0) next
    param <- GSVA::gsvaParam(
      exprData = expr_log,
      geneSets = sets_use,
      minSize = min_size,
      maxSize = max_size,
      kcdf = "Gaussian"
    )
    scores <- GSVA::gsva(param, verbose = !smoke, BPPARAM = bpparam)
    scores <- as.matrix(scores)
    # attach names
    term_names <- unname(info$names[rownames(scores)])
    score_dt <- data.table(pathway = rownames(scores), term_name = term_names)
    score_dt <- cbind(score_dt, as.data.table(scores, keep.rownames = FALSE))
    fwrite(score_dt, file.path(gsva_root, "scores", paste0(src, "_", coll, ".tsv")), sep = "\t")

    limma_res <- run_limma_contrasts(scores, samples, contrast_pairs)
    for (nm in names(limma_res)) {
      tt <- limma_res[[nm]]
      tt[, term_name := info$names[pathway]]
      tt[, annotation_source := src]
      tt[, collection := coll]
      tt[, contrast := nm]
      fwrite(tt, file.path(gsva_root, "limma", paste0(src, "_", coll, "_", nm, ".tsv")), sep = "\t")
      n_sig <- sum(!is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05)
      gsva_summary[[length(gsva_summary) + 1L]] <- data.table(
        annotation_source = src, collection = coll, contrast = nm,
        n_sets = nrow(tt), n_adj_p_lt_0.05 = n_sig
      )
    }

    # Heatmap: sets significant in any LL vs NL contrast, else top variable sets
    ll_names <- intersect(names(limma_res), c("LL_1_vs_NL_1", "LL_2_vs_NL_2", "LL_3_vs_NL_3"))
    sig_ids <- unique(unlist(lapply(ll_names, function(nm) {
      tt <- limma_res[[nm]]
      tt$pathway[!is.na(tt$adj.P.Val) & tt$adj.P.Val < 0.05]
    })))
    if (length(sig_ids) == 0) {
      varr <- apply(scores, 1, stats::sd, na.rm = TRUE)
      sig_ids <- names(sort(varr, decreasing = TRUE))[seq_len(min(40L, nrow(scores)))]
      heat_title <- paste(src, coll, "top variable GSVA scores (no LL vs NL set at adj.P < 0.05)")
    } else {
      if (length(sig_ids) > 60) {
        # keep the most significant by min adj.P across the three contrasts
        minp <- Reduce(pmin, lapply(ll_names, function(nm) {
          tt <- limma_res[[nm]]
          setNames(tt$adj.P.Val, tt$pathway)
        }))
        sig_ids <- names(sort(minp[sig_ids]))[seq_len(60)]
      }
      heat_title <- paste(src, coll, "GSVA scores, sets with adj.P < 0.05 in any LL vs NL timepoint")
    }
    ann <- data.frame(
      treatment = samples$treatment,
      timepoint = samples$timepoint,
      row.names = samples$sample_id,
      stringsAsFactors = FALSE
    )
    heat_mat <- scores[sig_ids, , drop = FALSE]
    rn <- ifelse(is.na(info$names[rownames(heat_mat)]) | info$names[rownames(heat_mat)] == "",
                 rownames(heat_mat),
                 paste0(rownames(heat_mat), ": ", info$names[rownames(heat_mat)]))
    # avoid huge labels
    rn <- vapply(rn, function(x) if (nchar(x) > 80) paste0(substr(x, 1, 77), "...") else x, character(1))
    rownames(heat_mat) <- make.unique(rn)
    annot_colors <- list(
      treatment = c(LL = "#0072B2", ML = "#E69F00", NL = "#009E73"),
      timepoint = c(`1` = "#F0F0F0", `2` = "#BDBDBD", `3` = "#636363")
    )
    pdf(file.path(gsva_root, "heatmaps", paste0(src, "_", coll, ".pdf")),
        width = 11, height = max(6, 0.22 * nrow(heat_mat) + 3), useDingbats = FALSE)
    pheatmap(
      heat_mat,
      annotation_col = ann,
      annotation_colors = annot_colors,
      cluster_cols = TRUE,
      cluster_rows = TRUE,
      scale = "row",
      fontsize_row = 6,
      fontsize_col = 8,
      main = heat_title,
      border_color = NA
    )
    dev.off()
    png(file.path(gsva_root, "heatmaps", paste0(src, "_", coll, ".png")),
        width = 11, height = max(6, 0.22 * nrow(heat_mat) + 3), units = "in", res = 150)
    pheatmap(
      heat_mat,
      annotation_col = ann,
      annotation_colors = annot_colors,
      cluster_cols = TRUE,
      cluster_rows = TRUE,
      scale = "row",
      fontsize_row = 6,
      fontsize_col = 8,
      main = heat_title,
      border_color = NA
    )
    dev.off()
  }
}
if (length(gsva_summary)) {
  fwrite(rbindlist(gsva_summary), file.path(gsva_root, "limma_summary.tsv"), sep = "\t")
}

# ---------------------------------------------------------------------------
# README
# ---------------------------------------------------------------------------
readme <- c(
  "# GSEA 与 GSVA（模板 v23）",
  "",
  paste0("生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "本目录是在已完成的差异表达与 eggNOG 注释上，按当前仍在维护的接口新做的基因集富集（GSEA）和基因集变异分析（GSVA）。",
  "没有重跑差异或注释，也没有改 `config.yaml`、官方 v21/v22 模板、`results/enrichment/`、WGCNA 或 Cytoscape 产品。",
  "",
  "## 软件版本",
  "",
  paste0("- R ", paste(R.version$major, R.version$minor, sep = "."), " (", R.version$nickname, ")"),
  paste0("- fgsea ", as.character(utils::packageVersion("fgsea")),
         "（直接调用 `fgseaMultilevel`，即当前推荐的预排序 GSEA 实现）"),
  paste0("- GSVA ", as.character(utils::packageVersion("GSVA")),
         "（`gsvaParam()` + `gsva(param)`，不使用已弃用的 `gsva(expr, gset, method=...)` 主接口）"),
  paste0("- GO.db ", as.character(utils::packageVersion("GO.db")),
         ", AnnotationDbi ", as.character(utils::packageVersion("AnnotationDbi")),
         ", limma ", as.character(utils::packageVersion("limma")),
         ", ggplot2 ", as.character(utils::packageVersion("ggplot2"))),
  paste0("- 完整列表见 `software_versions.tsv`。GSVA 若由本项目隔离库提供，库路径在该表的 `lib` 列，不在共享 `.pixi` 中。"),
  "",
  "## GSEA",
  "",
  "- 输入：`results/de/contrasts/LL_{1,2,3}_vs_NL_{1,2,3}.tsv`。",
  "- 排序指标：DESeq2 Wald 统计量 `stat`（越大表示更偏向分子组 LL）。不是 padj，也不是单纯的 log2FC。",
  "- 若存在完全相同的 `stat`，用 `stat + 1e-9 * log2FoldChange` 做稳定破同，并在日志中记录条数。",
  paste0("- 基因集：eggNOG5 与 eggNOG7 的 `gene2go.tsv`（按 GO.db 分成 BP / CC / MF）和 `kegg_pathways.tsv`。"),
  paste0("- 基因集大小：minSize = ", min_size, "，maxSize = ", max_size, "（与项目现有 ORA 富集 10–500 对齐）。"),
  "- 多重校正：fgsea 输出的 `padj` 为 Benjamini–Hochberg（BH）。",
  "- 其他：`eps = 1e-50`（fgseaMultilevel 当前默认量级），",
  paste0("  `nPermSimple = ", if (smoke) 1000L else 10000L, "`。"),
  "- 结果：`gsea/<注释来源>/<比较>/<集合>.tsv`，以及同目录下的 enrichment plot / NES 条形图 PDF。",
  "- `gsea/summary.tsv` 汇总每组测试的基因集数和 padj < 0.05 的条数。",
  "",
  "## GSVA",
  "",
  transform_note,
  paste0("- 基因集大小同样为 ", min_size, "–", max_size, "。"),
  "- 接口：`GSVA::gsvaParam(exprData, geneSets, minSize, maxSize, kcdf = \"Gaussian\")`，再 `GSVA::gsva(param)`。",
  "- 通路分矩阵：`gsva/scores/`。",
  "- 组间比较：对 9 组样本的 GSVA 分用 limma（`lmFit` + `contrasts.fit` + `eBayes`），BH 校正。",
  "  主要比较是三个时间点的 LL vs NL；同时给出同时间点的 ML vs NL，便于对照。",
  "  **每组只有 3 个生物学重复，检验力度有限**，不显著并不等于没有生物学差异；显著结果也应谨慎看待。",
  "- 热图：`gsva/heatmaps/`。优先画出任一 LL vs NL 比较中 adj.P < 0.05 的基因集（行标准化）；若没有则改画方差最大的基因集，并在图题中说明。",
  "",
  "## 目录结构",
  "",
  "```",
  "results/gsea_gsva/",
  "  README.md",
  "  software_versions.tsv",
  "  parameters.yaml",
  "  run.log",
  "  gsea/",
  "  gsva/",
  "```",
  "",
  if (smoke) "注意：这是 --smoke 小规模验证（仅 eggNOG5 / KEGG / LL_1_vs_NL_1，nPermSimple=1000），不是正式全量结果。" else "这是正式全量结果。"
)

writeLines(readme, file.path(outdir, "README.md"))

params <- list(
  project = project,
  outdir = outdir,
  smoke = smoke,
  contrasts = contrasts,
  annotation_sources = sources,
  collections = collections,
  ranking_metric = "DESeq2 Wald stat",
  gsea_method = "fgsea::fgseaMultilevel",
  gsea_eps = 1e-50,
  gsea_nPermSimple = if (smoke) 1000L else 10000L,
  min_size = min_size,
  max_size = max_size,
  gsva_interface = "GSVA::gsvaParam + GSVA::gsva",
  gsva_kcdf = "Gaussian",
  gsva_expression = "log2(normalized_counts + 1) from results/de/normalized_counts.tsv",
  multiple_testing = "BH",
  cores = n_cores,
  r = paste(R.version$major, R.version$minor, sep = "."),
  fgsea = as.character(utils::packageVersion("fgsea")),
  GSVA = as.character(utils::packageVersion("GSVA"))
)
writeLines(yaml::as.yaml(params), file.path(outdir, "parameters.yaml"))

msg("Finished successfully")
invisible(NULL)
