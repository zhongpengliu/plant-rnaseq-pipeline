# v26 GSEA/GSVA 使用同一批样本、比较和设计；这些函数可用模拟矩阵独立验证。
gsva_inputs <- function(counts, samples, comparisons, de_cfg, selected) {
  if (!nrow(counts) || !identical(names(counts)[1L], "gene_id") ||
      anyDuplicated(names(counts)) || anyDuplicated(counts$gene_id) ||
      any(!nzchar(counts$gene_id))) stop("normalized_counts.tsv 需要唯一的 gene_id 和样本列。")
  ids <- names(counts)[-1L]
  if (anyDuplicated(samples$sample_id) || !setequal(ids, samples$sample_id))
    stop("normalized_counts.tsv 的样本集合与样本表不一致。")
  samples <- samples[match(ids, samples$sample_id), , drop = FALSE]
  parsed <- validate_design(samples, comparisons, de_cfg)
  if (!length(selected) || anyDuplicated(selected) ||
      !all(selected %in% colnames(parsed$contrasts_matrix)))
    stop("gsea_gsva.comparisons 必须为比较表中实际存在且无重复的比较 ID。")
  expr <- as.matrix(counts[, -1L, drop = FALSE])
  storage.mode(expr) <- "double"
  if (any(!is.finite(expr)) || any(expr < 0)) stop("标准化计数必须是非负有限数值。")
  rownames(expr) <- counts$gene_id
  meta <- parsed$samples[, all.vars(parsed$design), drop = FALSE]
  rownames(meta) <- ids
  list(expr = log2(expr + 1), meta = meta, design = parsed$matrix, design_formula = deparse1(parsed$design),
       contrasts = parsed$contrasts_matrix[, selected, drop = FALSE],
       comparisons = comparisons[match(selected, comparisons$contrast_id), , drop = FALSE])
}

gsea_ranks <- function(de, genes) {
  if (anyDuplicated(names(de)) || !all(c("gene_id", "stat", "log2FoldChange") %in% names(de)) ||
      anyDuplicated(de$gene_id) || !setequal(de$gene_id, genes))
    stop("差异表需要 gene_id、stat、log2FoldChange 且基因集合须与标准化计数一致。")
  numeric_field <- function(values) {
    number <- suppressWarnings(as.numeric(values))
    if (any(is.na(number) & !is.na(values) & !values %in% c("", "NA", "NaN")))
      stop("Wald 统计量或 log2FoldChange 列含非法值。")
    number
  }
  stat <- numeric_field(de$stat)
  lfc <- numeric_field(de$log2FoldChange)
  keep <- which(is.finite(stat))
  if (length(keep) < 2L || all(stat[keep] == 0)) stop("没有可用的 Wald 排序。")
  # 只调整完全同分值的顺序，不扰动原始 Wald 统计量。
  idx <- keep[order(-stat[keep], -lfc[keep], de$gene_id[keep], method = "radix")]
  setNames(stat[idx], de$gene_id[idx])
}

gsva_limma <- function(scores, design, contrasts) {
  if (!identical(colnames(scores), rownames(design)) || any(!is.finite(scores)))
    stop("GSVA 得分无效或样本顺序与设计矩阵不一致。")
  if (!nrow(scores)) {
    empty <- data.frame(pathway = character(), logFC = numeric(), AveExpr = numeric(),
                        t = numeric(), P.Value = numeric(), adj.P.Val = numeric(), B = numeric())
    return(setNames(rep(list(empty), ncol(contrasts)), colnames(contrasts)))
  }
  fit <- limma::lmFit(scores, design)
  fit <- limma::eBayes(limma::contrasts.fit(fit, contrasts))
  setNames(lapply(seq_len(ncol(contrasts)), function(i) {
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "P", adjust.method = "BH")
    data.frame(pathway = rownames(tt), tt, row.names = NULL, check.names = FALSE)
  }), colnames(contrasts))
}

gsva_heatmap_rows <- function(scores, tests, alpha) {
  ids <- rownames(scores)
  # 每张表按自身 P 值排序，先按通路 ID 对齐再跨比较取最小校正 P 值。
  minimum <- rep(Inf, length(ids))
  for (tt in tests) {
    if (anyDuplicated(tt$pathway) || !setequal(tt$pathway, ids))
      stop("limma 表与 GSVA 得分的通路 ID 不一致。")
    minimum <- pmin(minimum, tt$adj.P.Val[match(ids, tt$pathway)], na.rm = TRUE)
  }
  sd_score <- apply(scores, 1L, stats::sd)
  variable <- is.finite(sd_score) & sd_score > 0
  hits <- which(variable & minimum < alpha)
  if (length(hits)) {
    idx <- head(hits[order(minimum[hits], ids[hits])], 60L)
    return(list(ids = ids[idx], title = sprintf("BH < %g in any requested contrast", alpha)))
  }
  idx <- which(variable)
  idx <- head(idx[order(-sd_score[idx], ids[idx])], 40L)
  list(ids = ids[idx], title = "Most variable scores (no significant variable sets)")
}
