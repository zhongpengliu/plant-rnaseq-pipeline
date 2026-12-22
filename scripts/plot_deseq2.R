#!/usr/bin/env Rscript
# 只读取已计算的坐标、距离和相关矩阵。绘图失败不影响任何统计表。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

plot_samples <- function(data, outdir, plot_settings) {
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  if (!is.null(data$reason)) {
    for (name in c("pca.pdf", "sample_distances.pdf", "sample_correlations.pdf")) {
      save_paper_plot(file.path(outdir, name), paper_message(data$reason, plot_settings), plot_settings)
    }
    return(invisible(NULL))
  }
  samples <- data$samples
  coordinates <- data$coordinates
  percentages <- data$percentages
  distances <- data$distances
  correlations <- data$correlations
  # 显示映射只改变颜色/形状；不改变 PCA 坐标，也不按处理求平均。
  save_paper_plot(file.path(outdir, "pca.pdf"),
                  paper_pca(coordinates, percentages, samples, plot_settings, "PCA of RNA-seq samples"),
                  plot_settings)
  # 保留原 stats::heatmap 的算法：对距离矩阵各行算 dist，complete 聚类，
  # 再按 rowMeans 重排树叶。这里不改成直接对 VST 样本距离做其他聚类。
  tree <- as.hclust(reorder(as.dendrogram(hclust(dist(distances))), rowMeans(distances)))
  annotations <- paper_sample_annotations(samples, plot_settings)
  heatmap <- paper_heatmap(style = plot_settings, distances, cluster_rows = tree, cluster_cols = tree, scale = "none",
    color = rev(grDevices::hcl.colors(64, "Blues 3")), border_color = NA,
    annotation_col = annotations$data, annotation_row = annotations$data,
    annotation_colors = annotations$colors, annotation_names_row = FALSE,
    fontsize = plot_settings$font_size, fontsize_row = plot_settings$font_size,
    fontsize_col = plot_settings$font_size, angle_col = "90", treeheight_row = 25, treeheight_col = 25,
    fontfamily = plot_settings$font_family,
    main = "Euclidean sample distances (VST)", silent = TRUE)
  save_paper_plot(file.path(outdir, "sample_distances.pdf"), heatmap$gtable, plot_settings,
                  height_mm = 180)
  if (all(is.finite(correlations))) {
    lower <- min(0.95, floor(min(correlations)*100)/100)
    plot <- paper_heatmap(style = plot_settings, correlations, scale = "none",
      color = grDevices::colorRampPalette(c("#FFF9E9", "#BFE4DA", "#6099BE"))(80),
      breaks = seq(lower,1,length.out=81), cluster_rows = tree, cluster_cols = tree,
      display_numbers = nrow(correlations) <= 10L, number_color = "#102C43",
      border_color = NA, annotation_col = annotations$data, annotation_colors = annotations$colors,
      fontfamily = plot_settings$font_family, fontsize = plot_settings$font_size,
      main = "Pearson correlation (VST)", silent = TRUE)$gtable
  } else plot <- paper_message("Correlation undefined for a constant sample.", plot_settings)
  save_paper_plot(file.path(outdir, "sample_correlations.pdf"), plot, plot_settings, height_mm=180)
}

if (sys.nframe() == 0L) {
  opt <- parse_cli_args(commandArgs(trailingOnly=TRUE))
  plot_samples(readRDS(opt$statistics), opt$outdir, read_plot_settings(opt[["plot-config"]]))
}
