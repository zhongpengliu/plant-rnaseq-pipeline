#!/usr/bin/env Rscript
# WGCNA 准备：完整原始 counts → 独立低表达过滤 → DESeq2 VST → 软阈值诊断。
# 这里不读取差异基因名单、不调用 DESeq()，也不对样本取组平均。
# WGCNA 官方 RNA-seq 建议：https://edo98811.github.io/WGCNA_official_documentation/faq.html

# 公共文件只负责字体、配色和导出；不会参与过滤、VST 或网络计算。
# source() 验收与 Rscript 直接启动都从当前脚本所在目录寻找该文件。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1)$ofile)) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

# 01 读取命令参数。兼容 --参数 值 和 --参数=值，后者可明确传入空排除名单。
args <- commandArgs(trailingOnly = TRUE)
opt <- parse_cli_args(args, defaults = list("min-count" = "10", "min-samples" = "3", "network-type" = "signed",
                        "r2-cutoff" = "0.8", "max-block-size" = "5000", seed = "10",
                        "exclude-samples" = "", threads = "1"))
for (key in c("counts", "samples", "outdir")) {
  if (is.null(opt[[key]]) || !nzchar(opt[[key]])) stop("缺少 --", key)
}
plot_style <- read_plot_settings(opt[["plot-config"]])
integer_option <- function(key, minimum = 1L) {
  value <- suppressWarnings(as.numeric(opt[[key]]))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
      value < minimum || value > .Machine$integer.max) stop("--", key, " 必须是合法整数。")
  as.integer(value)
}
min_count <- integer_option("min-count")
min_samples <- integer_option("min-samples")
max_block_size <- integer_option("max-block-size", 4L)
seed <- integer_option("seed", 0L)
threads <- integer_option("threads")
r2_cutoff <- suppressWarnings(as.numeric(opt[["r2-cutoff"]]))
if (!is.finite(r2_cutoff) || r2_cutoff <= 0 || r2_cutoff >= 1) stop("r2-cutoff 必须在 0 与 1 之间。")
# 此脚本的 --network-type 来自 config 的 soft_threshold_network_type，只控制选β。
if (!opt[["network-type"]] %in% c("unsigned", "signed", "signed hybrid")) {
  stop("soft_threshold_network_type 必须为 unsigned、signed 或 signed hybrid。")
}

# 限制底层 BLAS，避免 BLAS 与 WGCNA 各自开启线程造成超额使用。
Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(WGCNA))
if (threads > 1L) enableWGCNAThreads(nThreads = threads) else disableWGCNAThreads()
set.seed(seed)
# 输出写到 --outdir 下；格式由 lib/common.R 的 write_tsv 统一。
write_out <- function(values, name) write_tsv(values, file.path(opt$outdir, name))

# 02 样本名对齐。counts 是基因×样本；样本表指定顺序，condition 指定实际处理组。
raw <- read_tsv(opt$counts)
samples <- read_tsv(opt$samples)
if (!all(c("sample_id", "condition") %in% names(samples))) stop("样本表需要 sample_id 和 condition 列。")
if (!nrow(samples) || any(!nzchar(samples$sample_id)) || anyDuplicated(samples$sample_id) ||
    any(!nzchar(samples$condition))) stop("样本名必须非空且唯一；condition 不能留空。")
if (names(raw)[1L] != "gene_id" || !nrow(raw) || any(!nzchar(raw$gene_id)) || anyDuplicated(raw$gene_id)) {
  stop("counts 首列必须是非空且唯一的 gene_id。")
}
if (anyDuplicated(names(raw)) || !setequal(names(raw)[-1L], samples$sample_id)) {
  stop("counts 的样本列必须与 samples.tsv 的 sample_id 完全对应。")
}
counts <- as.matrix(raw[, samples$sample_id, drop = FALSE])
suppressWarnings(storage.mode(counts) <- "numeric")
if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts)) ||
    any(counts > .Machine$integer.max)) stop("counts 必须是非负、有限且未归一化的整数计数。")
rownames(counts) <- raw$gene_id
excluded <- if (nzchar(opt[["exclude-samples"]])) strsplit(opt[["exclude-samples"]], ",", fixed = TRUE)[[1L]] else character()
if (anyDuplicated(excluded) || any(!excluded %in% samples$sample_id)) stop("exclude_samples 包含重复或未知样本名。")
samples <- samples[!samples$sample_id %in% excluded, , drop = FALSE]
counts <- counts[, samples$sample_id, drop = FALSE]
if (nrow(samples) < 15L) stop("WGCNA 至少需要 15 个样本；请勿以组平均替代独立重复。")
if (nrow(samples) < 20L) warning("WGCNA 样本数不足 20，模块稳定性需谨慎解释。")
if (min_samples > nrow(samples)) stop("min_samples 不能超过保留的样本数。")
samples$condition <- factor(samples$condition, levels = unique(samples$condition))
rownames(samples) <- samples$sample_id
if (nlevels(samples$condition) >= nrow(samples)) stop("每个样本都有独立 condition，无法估计用于 VST 的组内离散度。")

# 03 独立过滤：至少 min_samples 个样本的 counts ≥ min_count。
# 不要求全部 27 个样本都非零，避免把只在部分处理下表达的基因排除。
n_expressed <- rowSums(counts >= min_count)
expressed <- n_expressed >= min_samples
gene_filter <- data.frame(gene_id = rownames(counts), samples_at_min_count = n_expressed,
                          pass_expression = expressed, retained = FALSE,
                          reason = ifelse(expressed, "pending_vst", "low_expression"), check.names = FALSE)
count_filtered <- counts[expressed, , drop = FALSE]
if (nrow(count_filtered) < 4L) stop("低表达过滤后少于 4 个基因，无法建立网络。")
if (any(colSums(count_filtered) == 0)) stop("过滤后有样本的全部 counts 为零；请检查数据。")

# 04 独立创建 DESeq2 对象，只估计 size factors 并执行完整 VST。
# 默认 ratio 方法；blind=FALSE 使用 ~condition 估计变异，但不扣除处理效应。
dds <- DESeqDataSetFromMatrix(countData = count_filtered, colData = samples, design = ~ condition)
dds <- estimateSizeFactors(dds, type = "ratio")
vst <- varianceStabilizingTransformation(dds, blind = FALSE)
values <- SummarizedExperiment::assay(vst)
variances <- apply(values, 1L, stats::var)
variable <- is.finite(variances) & variances > 0
gene_filter$reason[match(rownames(values)[!variable], gene_filter$gene_id)] <- "zero_variance"
datExpr <- t(values[variable, , drop = FALSE])
if (ncol(datExpr) < 4L) stop("VST 后少于 4 个非恒定基因，无法建立网络。")
quality <- goodSamplesGenes(datExpr, verbose = 3)
if (any(!quality$goodSamples)) stop("goodSamplesGenes 检测到异常样本：",
                                   paste(rownames(datExpr)[!quality$goodSamples], collapse = ", "),
                                   "。不会自动删除；请检查后明确配置 exclude_samples。")
gene_filter$reason[match(colnames(datExpr)[!quality$goodGenes], gene_filter$gene_id)] <- "wgcna_near_zero_variance"
datExpr <- datExpr[, quality$goodGenes, drop = FALSE]
gene_filter$retained <- gene_filter$gene_id %in% colnames(datExpr)
gene_filter$reason[gene_filter$retained] <- "retained"
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
write_out(gene_filter, "gene_filter.tsv")
write_out(samples, "samples_used.tsv")
write_out(data.frame(sample_id = colnames(dds), size_factor = sizeFactors(dds)), "size_factors.tsv")
write_out(data.frame(gene_id = colnames(datExpr), t(datExpr), check.names = FALSE), "genes.vst.tsv")

# 05 样本诊断仅供检查，不根据聚类或 PCA 自动剔除样本，也不自动校正未知批次。
sample_tree <- stats::hclust(stats::dist(datExpr), method = "average")
sample_annotation <- paper_sample_annotations(samples, plot_style)
annotation_colors <- vapply(names(sample_annotation$data), function(column) {
  unname(sample_annotation$colors[[column]][as.character(sample_annotation$data[[column]])])
}, character(nrow(samples)))
legend_colors <- unlist(lapply(names(sample_annotation$colors), function(column) {
  values <- sample_annotation$colors[[column]]
  setNames(values, paste(column, names(values), sep = ": "))
}))
# 树仍采用原来的 VST 欧氏距离和 average 聚类；下方色带只标记样本，不改变树。
save_paper_plot(file.path(opt$outdir, "sample_clustering.pdf"), function() {
  graphics::layout(matrix(1:3, ncol = 1L), heights = c(0.80, 0.08, 0.12))
  graphics::par(cex = 1) # layout 会自动缩字号；恢复配置中的实际字号。
  plotDendroAndColors(sample_tree, annotation_colors, names(sample_annotation$data),
                     setLayout = FALSE, dendroLabels = samples$sample_id, addGuide = FALSE,
                     cex.dendroLabels = 1, cex.colorLabels = 1,
                     marAll = c(1, 4, 3, 1), main = "Sample clustering (VST)")
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::legend("center", legend = names(legend_colors), fill = unname(legend_colors),
                    ncol = 3, bty = "n", border = NA, cex = 1)
}, plot_style, height_mm = 145)
pca <- stats::prcomp(datExpr, center = TRUE, scale. = FALSE)
percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)
groups <- as.character(samples$condition)
pca_scores <- data.frame(sample_id = samples$sample_id, condition = groups,
                         PC1 = pca$x[, 1L], PC2 = pca$x[, 2L])
# PCA 继续使用全部合格基因，不抖动、不合并样本，也不添加默认置信椭圆。
save_paper_plot(file.path(opt$outdir, "pca.pdf"),
                paper_pca(pca_scores, percent, samples, plot_style, "WGCNA samples (VST)"),
                plot_style)
write_out(pca_scores, "pca_scores.tsv")

# 06 按案例扫描 1–20；扫描网络类型独立配置，相关性仍采用 Pearson。
# RsquaredCut 显式传入，图上使用同一个 R² 阈值；采用 WGCNA 官方 powerEstimate。
# 自动未找到 power 仍保存诊断，后续建网单独提示手动填写，不丢掉准备结果。
sft <- pickSoftThreshold(datExpr, powerVector = 1:20, networkType = opt[["network-type"]],
                         RsquaredCut = r2_cutoff, corFnc = WGCNA::cor,
                         corOptions = list(use = "p", method = "pearson"),
                         blockSize = min(max_block_size, ncol(datExpr)), verbose = 5)
write_out(sft$fitIndices, "soft_threshold.tsv")
# 两个面板使用原始 fitIndices；虚线仍是实际 r2_cutoff，而不是硬编码 0.8。
save_paper_plot(file.path(opt$outdir, "soft_threshold.pdf"), function() {
  graphics::par(mfrow = c(1L, 2L), mar = c(4, 4, 3, 1), mgp = c(2.5, 0.7, 0),
                las = 1, bty = "l", tcl = -0.25)
  plot(sft$fitIndices$Power, sft$fitIndices$SFT.R.sq, type = "b", pch = 19,
       col = "#0072B2", cex = 0.8, lwd = 1,
       xlab = "Soft threshold (power)", ylab = "Scale-free fit (R squared)",
       main = paste0("Scale-free topology\n(", opt[["network-type"]], " network)"), ylim = c(0, 1))
  abline(h = r2_cutoff, col = "#D55E00", lty = 2, lwd = 1)
  legend("bottomright", legend = paste("R squared =", format(r2_cutoff)),
         col = "#D55E00", lty = 2, bty = "n", cex = 0.9)
  plot(sft$fitIndices$Power, sft$fitIndices$mean.k., type = "b", pch = 19,
       col = "#0072B2", cex = 0.8, lwd = 1,
       xlab = "Soft threshold (power)", ylab = "Mean connectivity",
       main = paste0("Mean connectivity\n(", opt[["network-type"]], " network)"))
}, plot_style, height_mm = 85)
saveRDS(list(datExpr = datExpr, samples = samples, power_estimate = as.numeric(sft$powerEstimate),
             soft_threshold_network_type = opt[["network-type"]], cor_type = "pearson", sft = sft),
        file.path(opt$outdir, "prepared.rds"))
message("保留 ", nrow(datExpr), " 个样本、", ncol(datExpr), " 个基因；软阈值诊断类型 = ",
        opt[["network-type"]], "；自动 power = ", sft$powerEstimate)
