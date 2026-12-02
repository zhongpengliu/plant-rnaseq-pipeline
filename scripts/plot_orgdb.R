#!/usr/bin/env Rscript
# 读取 OrgDB 模块输出的分类表，保留全部非零类别和原分页方式。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

main <- function() {
  opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  plot_settings <- read_plot_settings(opt[["plot-config"]])
  # 分类表由 emapperx.R 以空字符串写出缺失值；按字符读取空单元格为缺失，
  # 保留类别代码和名称原文。不要改用会把字面量 "NA" 也当成缺失的读法。
  read_classification <- function(name) {
    table <- read.delim(file.path(opt$outdir, name), sep = "\t", quote = "", comment.char = "",
                        colClasses = "character", check.names = FALSE, na.strings = "", fill = FALSE)
    table$Count <- as.numeric(table$Count)
    table$Percentage <- as.numeric(table$Percentage)
    table
  }
  go <- read_classification("go_level2.tsv")
  plot_classes(file.path(opt$outdir, "go_level2.pdf"), go, "Description", "GO level 2 classification", "Ontology",
               style = plot_settings)
  kegg <- read_classification("kegg_classification.tsv")
  plot_classes(file.path(opt$outdir, "kegg_classification.pdf"), kegg, "Pathway_Subclass",
               "KEGG classification", "Pathway_Class", "Percentage", style = plot_settings)
  cog <- read_classification("cog_classification.tsv")
  plot_classes(file.path(opt$outdir, "cog_classification.pdf"), cog, "COG_Name", "COG classification",
               "COG_Class", style = plot_settings)
}

plot_classes <- function(path, table, label, title, facet = NULL, value = "Count", style = read_plot_settings()) {
  selected <- table[table$Count > 0L, , drop = FALSE]
  if (!nrow(selected)) {
    save_paper_pages(path, list(paper_message("No classified genes", style, title)), style)
    return(invisible(NULL))
  }
  selected$Label <- selected[[label]]
  missing <- is.na(selected$Label) | !nzchar(selected$Label)
  selected$Label[missing] <- paste("Unknown category", selected$COG[missing])
  selected$Value <- selected[[value]]
  # 按原本体/分类分页，每页最多 20 类；不截取“前几名”，所有非零类别均保留。
  categories <- if (is.null(facet)) rep("Classification", nrow(selected)) else as.character(selected[[facet]])
  categories[is.na(categories) | !nzchar(categories)] <- "Unclassified"
  pages <- list()
  page_heights <- numeric()
  # 每个类别（GO 本体、KEGG/COG 大类）一种颜色；类别数超过色板时回退到 hcl。
  category_colors <- setNames(paper_palette(length(unique(categories))), unique(categories))
  for (category in unique(categories)) {
    rows <- selected[categories == category, , drop = FALSE]
    rows <- rows[order(rows$Value, rows$Label, decreasing = TRUE), , drop = FALSE]
    # 长名称需要多行时减少每页类别数，保持实际字号，不靠放大画布再缩小。
    rows$Wrapped <- vapply(rows$Label, function(x) {
      words <- strsplit(x, " ", fixed = TRUE)[[1L]]
      words <- vapply(words, function(word) paste(substring(word,
        seq.int(1L, max(1L, nchar(word)), by = 40L),
        seq.int(1L, max(1L, nchar(word)), by = 40L) + 39L), collapse = " "), "")
      paste(strwrap(paste(words, collapse = " "), width = 40L), collapse = "\n")
    }, "")
    lines <- max(lengths(strsplit(rows$Wrapped, "\n", fixed = TRUE)))
    row_height <- style$font_size * 25.4 / 72 * (lines + .6)
    per_page <- max(1L, min(20L, floor(125 / row_height)))
    parts <- split(seq_len(nrow(rows)), ceiling(seq_len(nrow(rows)) / per_page))
    for (part in seq_along(parts)) {
      page <- rows[parts[[part]], , drop = FALSE]
      # 独立的行编号避免同名类别被合并；名称只在图片中换行，不改输出表。
      page$Row <- factor(seq_len(nrow(page)), levels = rev(seq_len(nrow(page))))
      labels <- page$Wrapped
      page_heights <- c(page_heights, max(80, 42 + nrow(page) * row_height))
      page$EndLabel <- if (value == "Percentage") sprintf("%.1f%%", page$Value) else as.character(page$Count)
      subtitle <- if (is.null(facet)) NULL else paste(strwrap(category, width = 65L), collapse = "\n")
      if (length(parts) > 1L) subtitle <- paste(subtitle, sprintf("(%d/%d)", part, length(parts)))
      pages[[length(pages) + 1L]] <- ggplot2::ggplot(page, ggplot2::aes(x = Value, y = Row)) +
        ggplot2::geom_col(width = .72, fill = category_colors[[category]]) +
        ggplot2::geom_text(ggplot2::aes(label = EndLabel), hjust = -.15,
                          size = style$font_size / ggplot2::.pt, family = style$font_family) +
        ggplot2::scale_y_discrete(labels = setNames(labels, as.character(page$Row))) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .22))) +
        ggplot2::labs(title = title, subtitle = subtitle, y = NULL,
          x = if (value == "Percentage") "Classified KEGG genes (%)" else "Number of genes") +
        paper_theme(style) + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
    }
  }
  save_paper_pages(path, pages, style, height_mm = max(page_heights))
}


if (sys.nframe() == 0L) main()
