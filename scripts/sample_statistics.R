#!/usr/bin/env Rscript
# 模型只读。保存独立于绘图主题、字体和图形设备的样本统计量。
suppressPackageStartupMessages(library(DESeq2))
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

sample_statistics <- function(dds, samples) {
  unavailable <- function(reason) {
    message(reason)
    list(reason=reason, coordinates=data.frame(sample_id=character(), PC1=numeric(),
         PC2=numeric(), condition=character()), correlations=NULL)
  }
  # 使用已有设计做 VST，不移除批次或个体效应。仅 PCA 选高变异基因。
  transformed <- tryCatch(varianceStabilizingTransformation(dds, blind = FALSE), error = function(error) error)
  if (inherits(transformed, "error")) return(unavailable(paste("Plots skipped: variance stabilization failed:", conditionMessage(transformed))))
  values <- SummarizedExperiment::assay(transformed)
  # 逐基因计算 VST 后的方差，排除不能用于 PCA 的常量/无效行。
  variances <- apply(values, 1L, var)
  informative <- which(is.finite(variances) & variances > 0)
  if (length(informative) < 2L || ncol(values) < 3L) return(unavailable("Plots skipped: fewer than two variable genes or three samples after filtering."))
  # 官方函数选最多 500 个高变异基因；returnData=TRUE 返回样本坐标和解释比例。
  pca <- DESeq2::plotPCA(transformed[informative, ], intgroup = "condition",
                        ntop = 500L, returnData = TRUE)
  percentages <- 100 * attr(pca, "percentVar")
  groups <- factor(samples$condition, levels = unique(as.character(samples$condition)))
  coordinates <- data.frame(sample_id = samples$sample_id, PC1 = pca$PC1, PC2 = pca$PC2,
                            condition = as.character(groups), check.names = FALSE)
  list(samples=samples, coordinates=coordinates, percentages=percentages,
       distances=as.matrix(dist(t(values))), correlations=cor(values, method="pearson"))
}

write_sample_statistics <- function(data, outdir) {
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  write_tsv(data$coordinates, file.path(outdir, "pca_scores.tsv"))
  corr <- data$correlations
  table <- if (is.null(corr)) data.frame(sample_id=character()) else
    data.frame(sample_id=rownames(corr), corr, check.names=FALSE)
  write_tsv(table, file.path(outdir, "sample_correlations.tsv"))
  saveRDS(data, file.path(outdir, "sample_statistics.rds"))
}

if (sys.nframe() == 0L) {
  opt <- parse_cli_args(commandArgs(trailingOnly=TRUE))
  dds <- readRDS(opt$model)
  samples <- as.data.frame(SummarizedExperiment::colData(dds))
  write_sample_statistics(sample_statistics(dds, samples), opt$outdir)
}
