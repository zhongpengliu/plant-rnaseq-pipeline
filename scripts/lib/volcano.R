# Volcanoes use the adjusted probabilities and signed effects of the original tests.
# Nothing in this module estimates a new model or adjusts a second time.
volcano_numeric <- function(x, field) {
  values <- suppressWarnings(as.numeric(x))
  if (any(is.na(values) & !is.na(x) & !x %in% c("NA", "NaN", "")))
    stop("非数值的火山图列 ", field)
  values
}

volcano_names <- function(ids, labels, source) {
  missing <- is.na(labels) | toupper(trimws(labels)) %in% c("", "-", ".", "NA", "N/A", "NULL", "NAN")
  labels[missing] <- ids[missing]
  source[missing] <- "id"
  duplicate <- duplicated(labels) | duplicated(labels, fromLast=TRUE)
  title <- labels
  both <- duplicate & labels != ids
  title[both] <- paste0(labels[both], " [", ids[both], "]")
  data.frame(id=ids, name=labels, label=title, name_source=source, stringsAsFactors=FALSE)
}

volcano_data <- function(plan) {
  method <- plan$method
  stopifnot(method %in% c("gene", "gsea", "gsva"))
  cutoff <- NA_real_
  if (method == "gene") {
    test <- readRDS(plan$table)
    stat <- test$stat
    stopifnot(identical(as.character(stat$contrast_id), plan$contrast))
    ids <- test$id
    effect <- test$effect
    q <- test$q
    alpha <- stat$alpha
    cutoff <- stat$min_abs_log2fc
    effect_field <- if (stat$lfc_source == "shrunk") "log2FoldChange_shrunk" else "log2FoldChange"
    q_field <- "padj"
    definition <- stat$definition
    excluded <- stat$untested
    group <- as.character(test$group)
    group[group == "not_DEG"] <- "other"
    stopifnot(length(group) == length(ids), all(group %in% c("up", "down", "other")),
              sum(group=="up") == stat$up, sum(group=="down") == stat$down)
    map <- read_tsv(plan$names)
    pos <- match(ids, map$gene_id)
    if (anyNA(pos) || anyDuplicated(map$gene_id)) stop("基因名称表与比较结果的 ID 不匹配。")
    names <- volcano_names(ids, map$gene_name[pos], map$source[pos])
  } else {
    tt <- read_tsv(plan$table)
    effect_field <- if (method == "gsea") "NES" else "logFC"
    q_field <- if (method == "gsea") "padj" else "adj.P.Val"
    if (!all(c("pathway", "term_name", effect_field, q_field) %in% names(tt)) ||
        anyDuplicated(names(tt)) || anyDuplicated(tt$pathway) || any(!nzchar(tt$pathway)))
      stop("通路表的列或 pathway ID 不正确。")
    if (method == "gsva") {
      expected <- c(annotation_source=plan$source, collection=plan$collection, contrast=plan$contrast)
      for (key in names(expected)) {
        if (!key %in% names(tt) || any(tt[[key]] != expected[[key]])) stop("GSVA 通路来源或比较不匹配。")
      }
    }
    definition <- plan$definition
    q <- volcano_numeric(tt[[q_field]], q_field)
    effect <- volcano_numeric(tt[[effect_field]], effect_field)
    ok <- is.finite(q) & is.finite(effect)
    excluded <- sum(!ok)
    ids <- tt$pathway[ok]
    names <- volcano_names(ids, tt$term_name[ok], ifelse(tt$term_name[ok] == ids, "id", "term_name"))
    q <- q[ok]
    effect <- effect[ok]
    alpha <- plan$alpha
    group <- rep("other", length(q))
    group[q < alpha & effect < 0] <- "down"
    group[q < alpha & effect > 0] <- "up"
  }
  stopifnot(is.finite(alpha), alpha > 0, alpha < 1, length(effect) == length(ids),
            length(q) == length(ids), !anyDuplicated(ids), all(nzchar(ids)),
            all(is.finite(q) & q >= 0 & q <= 1), all(is.finite(effect)))
  # Per-direction ordering is deterministic, including ties and numeric-looking IDs.
  pick <- function(direction) {
    k <- which(group == direction)
    head(k[order(q[k], -abs(effect[k]), ids[k], method="radix")], plan$count)
  }
  neg <- pick("down")
  pos <- pick("up")
  selected <- c(neg, pos)
  points <- data.frame(effect=effect, score=-log10(pmax(q, 1e-300)), direction=group)
  labels <- data.frame(names[selected, , drop=FALSE], direction=group[selected],
                       rank=c(seq_along(neg), seq_along(pos)), effect=effect[selected],
                       adjusted_p=q[selected], score=points$score[selected], row.names=NULL)
  stat <- data.frame(method=method, annotation_source=plan$source, collection=plan$collection,
                     contrast_id=plan$contrast, definition=definition, effect_column=effect_field,
                     adjusted_column=q_field, alpha=alpha, min_abs_log2fc=cutoff,
                     tested=length(q), excluded=excluded, negative=sum(group=="down"),
                     positive=sum(group=="up"), other=sum(group=="other"), labels=nrow(labels),
                     score_floor=1e-300, floored=sum(q < 1e-300), stringsAsFactors=FALSE)
  list(stat=stat, points=points, labels=labels)
}

volcano_axes <- function(items) {
  x <- y <- 0
  for (item in items) {
    x <- max(x, abs(item$points$effect), item$stat$min_abs_log2fc, na.rm=TRUE)
    y <- max(y, item$points$score, -log10(item$stat$alpha))
  }
  if (x == 0) x <- 1
  # Keep headroom for all points. A single coordinate system applies to every page of a group.
  xt <- pretty(c(0, x * 1.045), n=3)
  yt <- pretty(c(0, y * 1.065), n=5)
  list(x=max(xt), y=max(yt), xt=c(-rev(xt[-1L]), xt), yt=yt)
}
