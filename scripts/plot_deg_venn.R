#!/usr/bin/env Rscript
# 差异结果 → all/up/down 集合 → 数字及易读区域表 → Venn 或 UpSet。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))
wrap_label <- function(label, width = 26L) {
  starts <- seq.int(1L, nchar(label), by = width)
  paste(substring(label, starts, starts + width - 1L), collapse = "\n")
}

# A region has one stable binary ID and, when nonempty, one readable alias.
named_region_files <- function(masks, ids) {
  names <- vapply(masks, function(mask) {
    present <- ids[strsplit(mask, "", fixed = TRUE)[[1L]] == "1"]
    if (length(present) == length(ids)) return("common_to_all.tsv")
    paste0("only_", paste(present, collapse = "_AND_"), ".tsv")
  }, "")
  fallback <- paste0("only_region_", masks, ".tsv")
  too_long <- nchar(names, type = "bytes") > 180L
  names[too_long] <- fallback[too_long]
  # IDs may contain "_AND_"; resolve ambiguous aliases without losing the mapping.
  while (anyDuplicated(names)) {
    collisions <- duplicated(names) | duplicated(names, fromLast = TRUE)
    names[collisions] <- fallback[collisions]
  }
  names
}

run_overlap <- function(options) {
  style <- read_plot_settings(options[["plot-config"]])
  options$comparisons <- strsplit(options$comparisons, ",", fixed = TRUE)[[1L]]
  options$padj <- as.numeric(options$padj)
  options[["min-abs-log2fc"]] <- as.numeric(options[["min-abs-log2fc"]])
  outdir <- options$outdir
  ids <- options$comparisons
  chart <- options[["plot-type"]]
  if (is.null(chart) || chart == "auto") chart <- if (length(ids) <= 4L) "venn" else "upset"
  if (chart == "venn" && length(ids) > 4L) stop("ggvenn supports at most four sets; select upset.")
  data <- read.delim(options[["de-results"]], colClasses = "character", check.names = FALSE, quote = "", comment.char = "",
                     na.strings = c("NA", ""), fileEncoding = "UTF-8-BOM")
  if (nrow(data) > 0L && !all(ids %in% data$contrast_id)) {
    stop("Unknown comparisons: ", paste(setdiff(ids, data$contrast_id), collapse = ", "))
  }
  lfc_col <- lfc_column(data, options[["lfc-source"]])
  lfc_label <- if (lfc_col == "log2FoldChange") "log2FC" else "shrunken log2FC"
  for (column in c("padj", lfc_col)) data[[column]] <- as.numeric(data[[column]])
  data <- data[data$contrast_id %in% ids, , drop = FALSE]
  modes <- c("all", "up", "down")
  masks <- vapply(seq_len(2^length(ids) - 1L), function(i) paste0(rev(as.integer(intToBits(i))[seq_along(ids)]), collapse = ""), "")
  readable_names <- named_region_files(masks, ids)
  direction <- data[match(ids, data$contrast_id), intersect(c("contrast_id", "numerator", "denominator", "by", "at", "baseline"), names(data)), drop = FALSE]
  eligible <- !is.na(data$padj) & !is.na(data[[lfc_col]]) & data$padj < options$padj & abs(data[[lfc_col]]) >= options[["min-abs-log2fc"]]
  for (mode in modes) {
    destination <- file.path(outdir, mode)
    # 只移除上次区域表列出的基因文件；用户自己放入的其他文件保留。
    previous <- file.path(destination, "regions.tsv")
    if (file.exists(previous)) {
      old <- read.delim(previous, colClasses = "character", check.names = FALSE)
      for (column in c("gene_file", "named_gene_file")) {
        relative <- old[[column]][!is.na(old[[column]]) & nzchar(old[[column]])]
        unlink(file.path(destination, if (column == "gene_file") "regions" else "regions_named", basename(relative)))
      }
    }
    dir.create(file.path(destination, "regions"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(destination, "regions_named"), showWarnings = FALSE)
    unlink(file.path(destination, paste0(if (chart == "venn") "upset" else "venn", c(".pdf", ".svg", ".png"))))
    keep <- eligible & switch(mode, all = rep(TRUE, nrow(data)), up = data[[lfc_col]] > 0, down = data[[lfc_col]] < 0)
    selected <- data[which(keep), , drop = FALSE]
    sets <- setNames(lapply(ids, function(id) sort(unique(selected$gene_id[selected$contrast_id == id]))), ids)
    genes <- sort(as.character(unique(unlist(sets, use.names = FALSE))))
    membership <- data.frame(gene_id = genes, check.names = FALSE)
    for (id in ids) membership[[id]] <- genes %in% sets[[id]]
    membership$region_id <- if (length(genes)) apply(membership[, ids, drop = FALSE], 1L, function(x) paste0(as.integer(x), collapse = "")) else character()
    set_table <- direction
    set_table$n_genes <- lengths(sets)
    region_table <- data.frame(
      region_id = masks,
      sets = vapply(masks, function(mask) paste(ids[strsplit(mask, "", fixed = TRUE)[[1L]] == "1"], collapse = ";"), ""),
      excluded_sets = vapply(masks, function(mask) paste(ids[strsplit(mask, "", fixed = TRUE)[[1L]] == "0"], collapse = ";"), ""),
      n_genes = integer(length(masks)), gene_file = rep("", length(masks)),
      named_gene_file = rep("", length(masks)))
    for (i in seq_along(masks)) {
      region_genes <- membership$gene_id[membership$region_id == masks[i]]
      region_table$n_genes[i] <- length(region_genes)
      if (!length(region_genes)) next
      region_table$gene_file[i] <- paste0("regions/", masks[i], ".tsv")
      region_table$named_gene_file[i] <- paste0("regions_named/", readable_names[i])
      gene_table <- data.frame(gene_id = region_genes)
      write_tsv(gene_table, file.path(destination, region_table$gene_file[i]))
      write_tsv(gene_table, file.path(destination, region_table$named_gene_file[i]))
    }
    write_tsv(set_table, file.path(destination, "sets.tsv"))
    write_tsv(membership, file.path(destination, "membership.tsv"))
    write_tsv(region_table, file.path(destination, "regions.tsv"))
    # 名称仅在图片中换行；表格始终保留真实 comparison ID。
    display_sets <- sets
    names(display_sets) <- vapply(ids, wrap_label, "")
    label_lines <- max(lengths(strsplit(names(display_sets), "\n", fixed = TRUE)))
    # UpSet 的多行集合名需要足够的矩阵行高；仍固定 180 mm 宽、保持真实字号。
    matrix_height <- length(ids) * (label_lines + .6) * style$font_size * 25.4 / 72
    plot_height <- if (chart == "venn") 135 else max(135, 85 + 8 * length(ids), 60 + matrix_height * 1.8)
    if (length(genes)) {
      plot_sets <- display_sets
      if (chart == "venn") {
        # ggvenn 0.1.19 的下方名称顶端紧贴圆边，多行时留一空行防止文字压到图形。
        if (label_lines > 1L && length(ids) >= 3L) {
          bottom <- if (length(ids) == 3L) 3L else c(1L, 4L)
          names(plot_sets)[bottom] <- paste0("\n", names(plot_sets)[bottom])
        }
        plot <- ggvenn::ggvenn(plot_sets, columns = names(plot_sets), show_stats = "c", show_set_totals = "c", auto_scale = FALSE,
          fill_color = c("#4477AA", "#EE7733", "#228833", "#AA3377")[seq_along(ids)], fill_alpha = .24,
          stroke_color = "#444444", stroke_size = .45,
          set_name_size = style$font_size / ggplot2::.pt, text_size = style$font_size / ggplot2::.pt,
          padding = if (label_lines > 1L) .2 + .1 * label_lines else .2)
        plot <- plot + ggplot2::theme(text = ggplot2::element_text(family = style$font_family,
          size = style$font_size), plot.margin = grid::unit(c(4, 4, 4, 4), "mm"))
      } else {
        # The chart shows at most 20 nonempty exclusive regions; regions.tsv exports all 2^n-1 masks.
        plot <- ggVennDiagram::plot_upset(ggVennDiagram::Venn(plot_sets), specific = TRUE,
          nintersects = min(20L, sum(region_table$n_genes > 0L)), order.intersect.by = "size",
          order.set.by = "none", relative_height = if (label_lines > 1L) 1.2 else 2.5, relative_width = .5,
          top.bar.color = "#4477AA", sets.bar.color = "#667788", intersection.matrix.color = "#333333",
          top.bar.numbers.size = style$font_size / ggplot2::.pt, sets.bar.show.numbers = TRUE,
          sets.bar.numbers.size = style$font_size / ggplot2::.pt,
          top.bar.y.label = "Genes in exclusive intersection",
          sets.bar.x.label = "Genes per comparison")
        # UpSet 由三个 ggplot 组成；逐图设置字体，保留软件原来的轴与集合顺序。
        plot$plotlist <- lapply(plot$plotlist, function(part) {
          for (layer in part$layers) if (inherits(layer$geom, "GeomText")) {
            layer$aes_params$family <- style$font_family
          }
          for (layer in part$layers) {
            if (inherits(layer$geom, "GeomPoint")) layer$aes_params$size <- 1.5
            if (inherits(layer$geom, "GeomPath")) layer$aes_params$linewidth <- .4
          }
          if (identical(part$labels$x, "Genes per comparison")) {
            # 横向集合柱的外侧数字也要留白；四位数不能超出整页边界。
            padding <- max(.4, .16 * nchar(as.character(max(part$data$size))) * style$font_size / 9)
            part <- part + ggplot2::scale_x_reverse(expand = ggplot2::expansion(mult = c(padding, .04)))
          }
          # 柱状部分去掉灰色网格线；交集矩阵保留行线以便对齐。
          if (!is.null(part$labels$y) && part$labels$y %in% "Genes in exclusive intersection")
            part <- part + ggplot2::theme(panel.grid = ggplot2::element_blank())
          part + ggplot2::theme(text = ggplot2::element_text(family = style$font_family, size = style$font_size),
            axis.text = ggplot2::element_text(size = style$font_size, color = "#222222"),
            axis.title = ggplot2::element_text(size = style$font_size),
            plot.margin = grid::unit(c(3, 3, 3, 7), "mm"))
        })
        # 数字比柱宽更宽时旋转标注，避免四位数在 20 根柱之间互相覆盖。
        shown <- min(20L, sum(region_table$n_genes > 0L))
        digit_width <- nchar(as.character(max(region_table$n_genes))) * style$font_size * 25.4 / 72 / 2
        if (digit_width > 90 / shown) {
          for (layer in plot$plotlist[[2L]]$layers) if (inherits(layer$geom, "GeomText")) {
            layer$aes_params$angle <- 90
            layer$aes_params$hjust <- 0
            layer$aes_params$vjust <- .5
          }
        }
        maximum <- max(region_table$n_genes)
        plot$plotlist[[2L]] <- plot$plotlist[[2L]] + ggplot2::scale_y_continuous(
          limits = c(0, maximum * 1.15), expand = c(0, 0),
          breaks = if (maximum <= 5L) 0:maximum else scales::breaks_pretty(n = 4))
      }
    } else {
      plot_height <- max(plot_height, 60 + 4 * sum(lengths(strsplit(names(display_sets), "\n", fixed = TRUE))))
      plot <- paper_message(paste(c("No genes pass these thresholds", "", paste0(names(display_sets), ": 0")),
                                 collapse = "\n"), style)
    }
    subtitle <- paste0("padj < ", options$padj, "; |", lfc_label, "| >= ", options[["min-abs-log2fc"]],
                       switch(mode, all = "", up = paste0("; ", lfc_label, " > 0"), down = paste0("; ", lfc_label, " < 0")))
    if (chart == "venn" || !length(genes))
      plot <- plot + ggplot2::labs(title = paste(wrap_label(options[["plot-id"]], 48L), mode, sep = " - "),
        subtitle = subtitle, caption = if (chart == "venn") "Schematic areas; labels give exact counts." else NULL) +
        ggplot2::theme(plot.title = ggplot2::element_text(size = style$font_size + 1, face = "bold"),
          plot.subtitle = ggplot2::element_text(size = style$font_size),
          plot.caption = ggplot2::element_text(size = style$font_size, hjust = 0),
          plot.margin = grid::unit(c(4, 4, 4, 4), "mm"))
    if (chart == "upset" && length(genes)) {
      plot$plotlist[[2L]] <- plot$plotlist[[2L]] + ggplot2::labs(
        title = paste(wrap_label(options[["plot-id"]], 48L), mode, sep = " - "), subtitle = subtitle) +
        ggplot2::theme(plot.title = ggplot2::element_text(size = style$font_size + 1, face = "bold"),
                      plot.subtitle = ggplot2::element_text(size = style$font_size))
      # aplot 的原生 print 保留 UpSet 的布局和集合顺序。
      draw <- local({ figure <- plot; function() print(figure) })
    } else {
      # ggvenn 内部 textGrob 没有 family 参数；父 grob 提供字体，避免静默回到 sans。
      draw <- grid::grobTree(ggplot2::ggplotGrob(plot), gp = grid::gpar(fontfamily = style$font_family))
    }
    save_paper_plot(file.path(destination, paste0(chart, ".pdf")), draw, style, height_mm = plot_height)
  }
  message("[OK] Wrote all/up/down intersections to ", outdir)
}

main <- function() {
  options <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  run_overlap(options)
}
if (sys.nframe() == 0L) main()
