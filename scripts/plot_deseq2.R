#!/usr/bin/env Rscript
# 读取保存的 DESeq2 模型，绘制 PCA 和样本距离图；不重新拟合。
library(DESeq2)
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

main <- function() {
  opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  plot_settings <- read_plot_settings(opt[["plot-config"]])
  dds <- readRDS(opt$model)
  samples <- as.data.frame(SummarizedExperiment::colData(dds))
  dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
  make_plots(dds, samples, opt$outdir, plot_settings)
}

# PCA 坐标由 DESeq2 官方 plotPCA() 计算；直接使用已经拟合的模型。
make_plots <- function(dds, samples, outdir, plot_settings) {
  # 样本顺序和分组来自模型的 colData，与拟合时保持一致。
  # VST 让低表达与高表达基因的波动更适合画图，不作为差异检验输入。
  # blind=FALSE 使用已有设计估计变异；不会扣除 batch/subject 效应。
  # 若 VST 失败或有效数据太少，仍保存说明图和空坐标表，保留已完成的差异结果。
  empty_plots <- function(reason) {
    message(reason)
    for (name in c("pca.pdf", "sample_distances.pdf")) {
      save_paper_plot(file.path(outdir, name), paper_message(reason, plot_settings), plot_settings)
    }
    write_tsv(data.frame(sample_id = character(), PC1 = numeric(), PC2 = numeric(), condition = character()),
              file.path(outdir, "pca_scores.tsv"))
  }
  transformed <- tryCatch(varianceStabilizingTransformation(dds, blind = FALSE), error = function(error) error)
  if (inherits(transformed, "error")) return(empty_plots(paste("Plots skipped: variance stabilization failed:", conditionMessage(transformed))))
  values <- SummarizedExperiment::assay(transformed)
  # 逐基因计算 VST 后的方差，排除不能用于 PCA 的常量/无效行。
  variances <- apply(values, 1L, var)
  informative <- which(is.finite(variances) & variances > 0)
  if (length(informative) < 2L || ncol(values) < 3L) return(empty_plots("Plots skipped: fewer than two variable genes or three samples after filtering."))
  # 官方函数选最多 500 个高变异基因；returnData=TRUE 返回样本坐标和解释比例。
  pca <- DESeq2::plotPCA(transformed[informative, ], intgroup = "condition",
                        ntop = 500L, returnData = TRUE)
  percentages <- 100 * attr(pca, "percentVar")
  groups <- factor(samples$condition, levels = unique(as.character(samples$condition)))
  coordinates <- data.frame(sample_id = samples$sample_id, PC1 = pca$PC1, PC2 = pca$PC2,
                            condition = as.character(groups), check.names = FALSE)
  # 显示映射只改变颜色/形状；不改变 PCA 坐标，也不按处理求平均。
  save_paper_plot(file.path(outdir, "pca.pdf"),
                  paper_pca(coordinates, percentages, samples, plot_settings, "PCA of RNA-seq samples"),
                  plot_settings)
  # t(values) 将样本放到行上；dist 算所有 VST 基因的样本间欧氏距离。
  # 距离越小，整体表达越接近；距离图使用全部过滤后基因，不只 PCA 的 500 个。
  distances <- as.matrix(dist(t(values)))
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
  # 坐标表顺序与样本表一致，便于核对标签和后续画图。
  write_tsv(coordinates, file.path(outdir, "pca_scores.tsv"))
}

if (sys.nframe() == 0L) main()
