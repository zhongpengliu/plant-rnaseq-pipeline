#!/usr/bin/env Rscript
# 只读取显著富集表；排序、换行和绘图不改变统计结果。
# 嵌套 source(手动脚本) 时取最内层文件，不能误取外层手动脚本的路径。
source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else frame$ofile, "")
source_files <- source_files[nzchar(source_files)]
script_file <- if (length(source_files)) tail(source_files, 1L) else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

plot_enrichment <- function(path, analysis, mode, top_n, style) {
  table <- read.delim(file.path(path, "significant.tsv"), sep = "\t", quote = "", comment.char = "",
                      colClasses = "character", check.names = FALSE, na.strings = c("", "NA"), fill = FALSE)
  columns <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count")
  if (!all(columns %in% names(table))) stop("significant.tsv 缺少标准富集列：", path)
  title <- paste(analysis, "enrichment -", mode)
  if (!nrow(table)) {
    plot <- paper_message("No significant enrichment terms passed the configured thresholds.", style, title)
    for (type in c("dotplot", "barplot"))
      save_paper_plot(file.path(path, paste0(type, ".pdf")), plot, style, height_mm = 120)
    return(invisible(list(data = table, dotplot = plot, barplot = plot, height_mm = 120)))
  }
  if (anyNA(table$ID) || anyDuplicated(table$ID)) stop("富集条目 ID 必须非空且唯一：", path)
  table$p.adjust <- as.numeric(table$p.adjust)
  table$pvalue <- as.numeric(table$pvalue)
  table$Count <- as.numeric(table$Count)
  if (any(!is.finite(table$Count) | table$Count < 0) ||
      any(!is.na(table$p.adjust) & (!is.finite(table$p.adjust) | table$p.adjust < 0 | table$p.adjust > 1)))
    stop("富集表 Count 或 p.adjust 无效：", path)
  # 显著性相同时按原始 P 值、ID 排序；只截取显示行。
  selected <- table[head(order(table$p.adjust, table$pvalue, table$ID, na.last = TRUE,
                               method = "radix"), top_n), , drop = FALSE]
  ratios <- strsplit(selected$GeneRatio, "/", fixed = TRUE)
  selected$Ratio <- vapply(ratios, function(parts) {
    if (length(parts) != 2L) return(NA_real_)
    values <- suppressWarnings(as.numeric(parts))
    if (any(!is.finite(values)) || values[2L] <= 0 || values[1L] < 0) return(NA_real_)
    values[1L] / values[2L]
  }, 0)
  if (any(!is.finite(selected$Ratio))) stop("GeneRatio 必须是有效的非负分数：", path)
  labels <- selected$Description
  missing <- is.na(labels) | !nzchar(trimws(labels))
  labels[missing] <- selected$ID[missing]
  labels <- vapply(labels, function(label) {
    # 连续长单词也拆行，避免术语越过画布边缘。
    words <- strsplit(label, "[[:space:]]+")[[1L]]
    words <- vapply(words, function(word) paste(substring(word,
      seq.int(1L, max(1L, nchar(word)), 36L),
      seq.int(1L, max(1L, nchar(word)), 36L) + 35L), collapse = " "), "")
    paste(strwrap(paste(words, collapse = " "), width = 36L), collapse = "\n")
  }, "")
  # 使用 ID 作为坐标，避免同名条目被 ggplot 合并。
  selected$Term <- factor(selected$ID, levels = rev(selected$ID))
  axis_labels <- setNames(labels, selected$ID)
  # 按每个标签的行数分配间距，避免一条长名称撑高所有行。
  row_height <- lengths(strsplit(labels, "\n", fixed = TRUE)) * .95 + .85
  selected$Position <- sum(row_height) - cumsum(row_height) + row_height / 2
  height <- max(120, 55 + sum(row_height) * style$font_size * 25.4 / 72)
  y_scale <- ggplot2::scale_y_continuous(breaks = selected$Position, labels = axis_labels,
    limits = c(0, sum(row_height)), expand = ggplot2::expansion(mult = 0))
  subtitle <- sprintf("Top %d of %d significant terms", nrow(selected), nrow(table))
  theme <- paper_theme(style) + ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(), legend.box = "vertical",
    legend.spacing.y = grid::unit(1.5, "mm"),
    axis.text.y = ggplot2::element_text(lineheight = .95))
  dot <- ggplot2::ggplot(selected, ggplot2::aes(Ratio, Position, group = Term)) +
    ggplot2::geom_point(ggplot2::aes(size = Count, colour = p.adjust)) +
    y_scale +
    ggplot2::scale_size_continuous(name = "Gene count", range = c(2, 5)) +
    # 直接显示校正 P 值，零值无需取对数或替换。
    ggplot2::scale_colour_gradient(name = "Adjusted P value", low = "#BB3344", high = "#4477AA",
      na.value = "#999999", breaks = function(x) pretty(x, n = 3),
      labels = function(x) format(x, scientific = TRUE, digits = 2)) +
    ggplot2::guides(size = ggplot2::guide_legend(order = 1, nrow = 1),
      colour = ggplot2::guide_colourbar(order = 2, direction = "horizontal",
        barwidth = grid::unit(50, "mm"), barheight = grid::unit(2.5, "mm"))) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.08, .12))) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Gene ratio", y = NULL) + theme
  bar <- ggplot2::ggplot(selected, ggplot2::aes(Count, Position, group = Term)) +
    ggplot2::geom_col(width = .9, fill = "#4477AA", orientation = "y") +
    ggplot2::geom_text(ggplot2::aes(label = Count), hjust = -.15,
      size = style$font_size / ggplot2::.pt, family = style$font_family) +
    y_scale +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .25))) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Number of genes", y = NULL) + theme
  save_paper_plot(file.path(path, "dotplot.pdf"), dot, style, height_mm = height)
  save_paper_plot(file.path(path, "barplot.pdf"), bar, style, height_mm = height)
  invisible(list(data = selected, dotplot = dot, barplot = bar, height_mm = height))
}

main <- function() {
  opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (is.null(opt$outdir) || !dir.exists(opt$outdir)) stop("--outdir 必须是已存在的富集结果目录。")
  top_n <- suppressWarnings(as.numeric(opt[["top-n"]] %||% "20"))
  if (length(top_n) != 1L || !is.finite(top_n) || top_n < 1 || top_n != floor(top_n))
    stop("--top-n 必须是正整数。")
  style <- read_plot_settings(opt[["plot-config"]])
  for (mode in c("all", "up", "down")) for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG"))
    plot_enrichment(file.path(opt$outdir, mode, analysis), analysis, mode, top_n, style)
}

if (sys.nframe() == 0L) main()
