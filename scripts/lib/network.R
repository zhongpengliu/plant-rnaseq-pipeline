# Automatic power is specific to the adjacency definition used in the scan.
network_settings <- function(scan, type = NULL, tom = NULL, power = "auto", estimate = NA_real_) {
  types <- c("unsigned", "signed", "signed hybrid")
  if (is.null(type)) type <- scan
  if (is.null(tom)) tom <- if (type == "unsigned") "unsigned" else "signed"
  if (!type %in% types || !scan %in% types) stop("network_type 无效。")
  if (!tom %in% c("unsigned", "signed")) stop("tom_type 必须为 unsigned 或 signed。")
  automatic <- identical(power, "auto")
  if (automatic && type != scan)
    stop("自动选幂要求 soft_threshold_network_type 与 network_type 相同，请重新扫描或指定手动 power。")
  value <- if (automatic) estimate else suppressWarnings(as.numeric(power))
  if (length(value) != 1L || !is.finite(value) || value <= 0 || value != floor(value)) {
    stop("自动软阈值未找到或手动 power 无效。请查看 soft_threshold.tsv 和 PDF 后指定正整数。")
  }
  list(type = type, tom = tom, power = value, source = if (automatic) "auto" else "manual")
}

# Leave one sample out, keep module membership fixed, and re-estimate standardized PC1.
# Absolute correlations remove arbitrary sign flips. This does not test module preservation.
eigengene_stability <- function(expr, colors, eigengenes, enabled) {
  modules <- sort(setdiff(unique(as.character(colors)), "grey"))
  result <- data.frame(module = modules, evaluated = rep(enabled, length(modules)),
                       valid_folds = integer(length(modules)), total_folds = rep(nrow(expr), length(modules)),
                       median_abs_cor = rep(NA_real_, length(modules)), min_abs_cor = rep(NA_real_, length(modules)))
  if (!enabled) return(result)
  for (k in seq_along(modules)) {
    x <- expr[, colors == modules[k], drop = FALSE]
    me <- eigengenes[, paste0("ME", modules[k])]
    values <- vapply(seq_len(nrow(expr)), function(i) {
      scaled <- scale(x[-i, , drop = FALSE])
      if (any(!is.finite(scaled)) || stats::sd(me[-i]) == 0) return(NA_real_)
      axis <- eigen(tcrossprod(scaled), symmetric = TRUE)$vectors[, 1L]
      abs(stats::cor(axis, me[-i]))
    }, numeric(1L))
    good <- values[is.finite(values)]
    result$valid_folds[k] <- length(good)
    if (length(good)) {
      result$median_abs_cor[k] <- stats::median(good)
      result$min_abs_cor[k] <- min(good)
    }
  }
  result
}
