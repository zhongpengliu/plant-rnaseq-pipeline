# 公共绘图样式：只读 plotting，不读取或修改任何分析参数。
# 各分析脚本仍负责统计计算；这里统一显示映射、字号和 PDF/SVG/PNG 导出。
# 默认字体为 Times New Roman；Linux 未安装时回退到 DejaVu Sans / Noto Sans /
# Liberation Serif，最后使用 R 通用族 sans，避免因缺新罗马而中断。
GENERIC_FONT_FAMILIES <- c("sans", "serif", "mono")
PLOT_FONT_FALLBACKS <- c("Times New Roman", "DejaVu Sans", "Noto Sans",
                         "Liberation Serif", "sans-serif", "sans")

normalize_plot_font <- function(name) {
  if (identical(name, "sans-serif")) "sans" else name
}

font_is_available <- function(name) {
  name <- normalize_plot_font(name)
  if (name %in% GENERIC_FONT_FAMILIES) {
    return(TRUE)
  }
  installed <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) character())
  name %in% installed
}

# 用户显式指定且不在回退列表中的缺失字体仍报错，避免把拼写错误悄悄换成别的字体。
resolve_plot_font <- function(requested) {
  if (is.null(requested) || !nzchar(requested)) {
    requested <- "Times New Roman"
  }
  if (font_is_available(requested)) {
    return(normalize_plot_font(requested))
  }
  if (requested %in% PLOT_FONT_FALLBACKS) {
    for (candidate in PLOT_FONT_FALLBACKS) {
      if (font_is_available(candidate)) {
        resolved <- normalize_plot_font(candidate)
        message("未安装绘图字体「", requested, "」，已回退到「", resolved,
                "」。可在 plotting.font_family 中指定已安装字体；",
                "建议在 Linux 安装 Times New Roman、DejaVu Sans、Noto Sans 或 Liberation 字体。")
        return(resolved)
      }
    }
  }
  stop("未安装绘图字体：", requested,
       "。默认 Times New Roman 的回退顺序为 DejaVu Sans / Noto Sans / Liberation Serif / sans。",
       "请安装其中一种，或把 plotting.font_family 改为已安装的字体族（也可填写 sans / serif / mono）。")
}

read_plot_settings <- function(path = NULL) {
  defaults <- list(font_family = "Times New Roman", font_size = 9, dpi = 600,
                   pca_labels = FALSE, sample_annotations = list(),
                   treatment_colors = list(), time_shapes = list())
  supplied <- if (is.null(path) || !nzchar(path)) list() else yaml::read_yaml(path)$plotting
  style <- utils::modifyList(defaults, supplied %||% list())
  if (!is.character(style$font_family) || length(style$font_family) != 1L ||
      !nzchar(style$font_family) || !is.numeric(style$font_size) ||
      length(style$font_size) != 1L || !is.finite(style$font_size) || style$font_size <= 0 ||
      !is.numeric(style$dpi) || length(style$dpi) != 1L || !is.finite(style$dpi) ||
      style$dpi <= 0 || !is.logical(style$pca_labels) || length(style$pca_labels) != 1L) {
    stop("plotting 的字体、字号、dpi 或 pca_labels 无效。")
  }
  # 默认新罗马缺失时自动回退；用户指定的其他缺失字体仍明确报错。
  style$font_family <- resolve_plot_font(style$font_family)
  # pheatmap/grid 在导出前也要测量文字；默认设备同样使用真实字体。
  # 测量设备写到 R 临时目录，避免默认的 Rplots.pdf 污染项目目录。
  options(device = function(...) grDevices::cairo_pdf(
    filename = tempfile("plot_metrics_", fileext = ".pdf"), family = style$font_family,
    pointsize = style$font_size, width = 180 / 25.4, height = 120 / 25.4))
  style
}
`%||%` <- function(x, y) if (is.null(x)) y else x

# pheatmap 1.0.13 内部固定用 pdf(NULL) 测字宽；它不支持系统 TrueType 字体。
# 只为这次调用改用 Cairo 测量设备，保持官方函数的矩阵、聚类及布局代码原样。
paper_heatmap <- function(..., style) {
  draw <- pheatmap::pheatmap
  metrics <- new.env(parent = environment(draw))
  metrics$pdf <- function(...) grDevices::cairo_pdf(
    filename = tempfile("heatmap_metrics_", fileext = ".pdf"),
    family = style$font_family, pointsize = style$font_size)
  environment(draw) <- metrics
  draw(...)
}

# 分类颜色：9 类以内用 Paul Tol “muted” 色板（色觉异常友好，相邻颜色反差大）；更多类别回退到 hcl Dark 3。
paper_palette <- function(n) {
  tol <- c("#332288", "#CC6677", "#117733", "#DDCC77", "#88CCEE", "#882255", "#44AA99", "#999933", "#AA4499")
  if (n <= length(tol)) tol[seq_len(n)] else grDevices::hcl.colors(n, "Dark 3")
}

# 给 pheatmap 的 gtable 右侧留白：图例文字超出画布时不会被截断；单元格宽度相应收窄。
paper_pad <- function(grob, right_mm = 8) {
  grid::grobTree(grob, vp = grid::viewport(x = 0, just = "left",
    width = grid::unit(1, "npc") - grid::unit(right_mm, "mm")))
}

paper_theme <- function(style) {
  ggplot2::theme_classic(base_size = style$font_size, base_family = style$font_family) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = .35, colour = "#333333"),
      axis.ticks = ggplot2::element_line(linewidth = .3),
      axis.text = ggplot2::element_text(colour = "#333333", size = style$font_size),
      axis.title = ggplot2::element_text(size = style$font_size),
      legend.position = "bottom", legend.title = ggplot2::element_text(size = style$font_size),
      legend.text = ggplot2::element_text(size = style$font_size),
      plot.title = ggplot2::element_text(size = style$font_size + 1, face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(size = style$font_size, colour = "#555555"),
      plot.margin = ggplot2::margin(8, 10, 8, 8, unit = "pt"))
}

paper_sample_annotations <- function(samples, style) {
  conditions <- as.character(samples$condition)
  levels <- unique(conditions)
  mapping <- style$sample_annotations
  if (length(mapping)) {
    missing <- setdiff(levels, names(mapping))
    if (length(missing)) stop("plotting.sample_annotations 缺少 condition：", paste(missing, collapse = ", "))
    values <- lapply(conditions, function(condition) mapping[[condition]])
    if (any(!vapply(values, function(x) is.list(x) &&
                   all(c("treatment", "time") %in% names(x)) &&
                   all(vapply(x[c("treatment", "time")], function(z)
                     is.character(z) && length(z) == 1L && !is.na(z) && nzchar(z), TRUE)), TRUE))) {
      stop("每个 condition 必须填写 treatment 和 time 两个非空显示名称。")
    }
    data <- data.frame(Treatment = vapply(values, `[[`, "", "treatment"),
                       Time = vapply(values, `[[`, "", "time"), row.names = samples$sample_id)
    colors <- unlist(style$treatment_colors)
    shapes <- unlist(style$time_shapes)
    if (!all(unique(data$Treatment) %in% names(colors)) ||
        !all(unique(data$Time) %in% names(shapes)) ||
        any(!is.finite(as.numeric(shapes))) || any(!as.numeric(shapes) %in% 0:25)) {
      stop("plotting 的 treatment_colors/time_shapes 必须覆盖全部显示名称；形状填写 0–25。")
    }
    colors <- colors[unique(data$Treatment)]
    shapes <- setNames(as.numeric(shapes[unique(data$Time)]), unique(data$Time))
    grDevices::col2rgb(colors) # 提前报告无效颜色，不改变计算。
    for (column in names(data)) data[[column]] <- factor(data[[column]], levels = unique(data[[column]]))
    time_colors <- setNames(grDevices::hcl.colors(nlevels(data$Time), "Grays"), levels(data$Time))
    return(list(data = data, colors = list(Treatment = colors, Time = time_colors), shapes = shapes))
  }
  colors <- setNames(paper_palette(length(levels)), levels)
  list(data = data.frame(Condition = factor(conditions, levels = levels), row.names = samples$sample_id),
       colors = list(Condition = colors), shapes = NULL)
}

paper_pca <- function(coords, percentages, samples, style, title = "Principal component analysis") {
  info <- paper_sample_annotations(samples, style)
  display <- info$data[match(coords$sample_id, rownames(info$data)), , drop = FALSE]
  values <- cbind(coords, display)
  if ("Treatment" %in% names(display)) {
    plot <- ggplot2::ggplot(values, ggplot2::aes(PC1, PC2, colour = Treatment, shape = Time)) +
      ggplot2::scale_colour_manual(values = info$colors$Treatment) +
      ggplot2::scale_shape_manual(values = info$shapes)
  } else {
    plot <- ggplot2::ggplot(values, ggplot2::aes(PC1, PC2, fill = Condition)) +
      ggplot2::scale_fill_manual(values = info$colors$Condition)
  }
  # 有处理/时间映射时按颜色+形状区分；否则用带深色描边的填充点，重叠的重复样本仍可分辨。
  points <- if ("Treatment" %in% names(display)) ggplot2::geom_point(size = 2.6, alpha = .9) else
    ggplot2::geom_point(shape = 21, size = 2.8, colour = "#333333", stroke = .4)
  plot <- plot + points +
    ggplot2::labs(x = sprintf("PC1 (%.1f%%)", percentages[1L]),
                  y = sprintf("PC2 (%.1f%%)", percentages[2L]), title = title) + paper_theme(style)
  if (style$pca_labels) plot <- plot + ggplot2::geom_text(
    ggplot2::aes(label = sample_id), family = style$font_family,
    size = style$font_size / ggplot2::.pt, vjust = -0.8, show.legend = FALSE)
  plot
}

paper_message <- function(text, style, title = "No data to display") {
  ggplot2::ggplot() + ggplot2::annotate("text", x = .5, y = .5,
    label = paste(strwrap(text, width = 85), collapse = "\n"),
    family = style$font_family, size = style$font_size / ggplot2::.pt) +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) + ggplot2::labs(title = title) +
    ggplot2::theme_void(base_family = style$font_family, base_size = style$font_size) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = style$font_size + 1, face = "bold", hjust = 0),
      plot.margin = ggplot2::margin(8, 10, 8, 10, unit = "pt"))
}

# 一个对象可以是 ggplot、grid grob，或负责画一页的 function()。
paper_draw <- function(plot, style) {
  graphics::par(family = style$font_family, cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1.1)
  if (is.function(plot)) plot() else if (inherits(plot, "grob")) {
    grid::grid.newpage()
    grid::grid.draw(plot)
  } else print(plot)
}

paper_device <- function(path, style, width_mm, height_mm, draw) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  switch(tolower(tools::file_ext(path)),
    pdf = grDevices::cairo_pdf(path, width = width_mm / 25.4, height = height_mm / 25.4,
                             family = style$font_family, pointsize = style$font_size),
    svg = svglite::svglite(path, width = width_mm / 25.4, height = height_mm / 25.4,
                          bg = "white", pointsize = style$font_size),
    png = grDevices::png(path, width = width_mm, height = height_mm, units = "mm",
                        res = style$dpi, type = "cairo", bg = "white", pointsize = style$font_size),
    stop("不支持的绘图格式：", path))
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device), add = TRUE)
  draw()
  invisible(path)
}

save_paper_plot <- function(path, plot, style, width_mm = 180, height_mm = 120) {
  base <- sub("\\.pdf$", "", path)
  for (extension in c("pdf", "svg", "png"))
    paper_device(paste0(base, ".", extension), style, width_mm, height_mm,
                 function() paper_draw(plot, style))
  invisible(path)
}

# PDF 保留原文件名和全部页；同名 SVG/PNG 是第一页，.pages/ 包含每一页。
# 即使只有一页也创建 .pages，便于 Snakemake 明确声明目录依赖。
save_paper_pages <- function(path, plots, style, width_mm = 180, height_mm = 120) {
  if (!length(plots)) plots <- list(paper_message("No data to display.", style))
  base <- sub("\\.pdf$", "", path)
  destination <- paste0(base, ".pages")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(destination, pattern = "^page_[0-9]+\\.(svg|png)$", full.names = TRUE))
  paper_device(path, style, width_mm, height_mm,
               function() for (plot in plots) paper_draw(plot, style))
  for (i in seq_along(plots)) {
    for (extension in c("svg", "png")) {
      output <- file.path(destination, sprintf("page_%03d.%s", i, extension))
      paper_device(output, style, width_mm, height_mm, function() paper_draw(plots[[i]], style))
      if (i == 1L) file.copy(output, paste0(base, ".", extension), overwrite = TRUE)
    }
  }
  invisible(path)
}
