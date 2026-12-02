#!/usr/bin/env Rscript
# WGCNA 建网：读取准备好的 VST → blockwiseModules → 保存模块、ME 和分块 TOM。
# 基于 GenekTV_WGCNA/step1.network_construction.R，去掉固定 power=13 和全核线程。
# 不再次过滤、取对数或估计 VST；改变 power 只需要重新运行本步骤及下游。

# 公共样式不改变模块或 ME；无论 Rscript 还是 source()，都从本脚本目录加载。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1)$ofile)) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

# 01 命令参数可写 --参数 值 或 --参数=值。
args <- commandArgs(trailingOnly = TRUE)
opt <- parse_cli_args(args, defaults = list(power = "auto", "network-type" = "unsigned", "tom-type" = "unsigned", "max-block-size" = "5000",
                        "min-module-size" = "30", "deep-split" = "2", "merge-cut-height" = "0.15",
                        seed = "10", threads = "1"))
for (key in c("prepared", "outdir")) {
  if (is.null(opt[[key]]) || !nzchar(opt[[key]])) stop("缺少 --", key)
}
plot_style <- read_plot_settings(opt[["plot-config"]])
integer_option <- function(key, minimum = 1L) {
  value <- suppressWarnings(as.numeric(opt[[key]]))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
      value < minimum || value > .Machine$integer.max) stop("--", key, " 必须是合法整数。")
  as.integer(value)
}
max_block_size <- integer_option("max-block-size", 4L)
min_module_size <- integer_option("min-module-size", 2L)
deep_split <- integer_option("deep-split", 0L)
if (deep_split > 4L) stop("deep_split 必须为 0–4。")
seed <- integer_option("seed", 0L)
threads <- integer_option("threads")
merge_cut_height <- suppressWarnings(as.numeric(opt[["merge-cut-height"]]))
if (!is.finite(merge_cut_height) || merge_cut_height < 0 || merge_cut_height > 1) stop("merge_cut_height 必须在 0–1 范围内。")
if (!opt[["network-type"]] %in% c("unsigned", "signed", "signed hybrid")) {
  stop("network_type 必须为 unsigned、signed 或 signed hybrid。")
}
if (!opt[["tom-type"]] %in% c("unsigned", "signed")) {
  stop("tom_type 必须为 unsigned 或 signed。")
}
prepared <- readRDS(opt$prepared)
# 新对象明确记录扫描类型；老 prepared.rds 使用 network_type 保存这一信息。
soft_threshold_network_type <- prepared$soft_threshold_network_type
if (is.null(soft_threshold_network_type)) soft_threshold_network_type <- prepared$network_type
if (length(soft_threshold_network_type) != 1L ||
    !soft_threshold_network_type %in% c("unsigned", "signed", "signed hybrid") ||
    !identical(prepared$cor_type, "pearson")) {
  stop("准备对象的扫描类型或 Pearson 相关性记录无效，请重新运行准备步骤。")
}
power_source <- if (opt$power == "auto") "auto" else "manual"
power <- if (power_source == "auto") prepared$power_estimate else suppressWarnings(as.numeric(opt$power))
if (length(power) != 1L || !is.finite(power) || power <= 0 || power != floor(power)) {
  stop("自动软阈值未找到或手动 power 无效。诊断已保留在 results/wgcna/soft_threshold.tsv 和 PDF；",
       "请查看后在 config.yaml 的 wgcna.power 填写正整数，再续跑。")
}
message("软阈值诊断类型：", soft_threshold_network_type, "；正式建网类型：", opt[["network-type"]],
        "；TOM 类型：", opt[["tom-type"]], "；power 来源：", power_source, "；实际 power：", power)
if (soft_threshold_network_type != opt[["network-type"]]) {
  message("[提示] 选β类型与正式建网类型不同；",
          if (power_source == "auto") paste0("自动 power 来自 ", soft_threshold_network_type, " 扫描。") else "本次使用手动 power。",
          "该诊断不代表正式 ", opt[["network-type"]], " 网络，按配置继续建网。")
}

# 02 控制 WGCNA 与底层 BLAS 线程；固定随机种子使分块划分可重复。
Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(WGCNA))
if (threads > 1L) enableWGCNAThreads(nThreads = threads) else disableWGCNAThreads()
set.seed(seed)
datExpr <- prepared$datExpr
samples <- prepared$samples
if (!is.matrix(datExpr) || any(!is.finite(datExpr)) || ncol(datExpr) < 4L || nrow(datExpr) < 15L ||
    !identical(rownames(datExpr), as.character(samples$sample_id))) stop("prepared.rds 的表达矩阵或样本顺序无效。")
dir.create(file.path(opt$outdir, "TOM"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$outdir, "modules"), recursive = TRUE, showWarnings = FALSE)
# 清理本规则之前生成的模块名单和 TOM，避免参数修改后遗留旧分块文件。
unlink(list.files(file.path(opt$outdir, "TOM"), pattern = "^blockwiseTOM-block\\.[0-9]+\\.RData$", full.names = TRUE))
unlink(list.files(file.path(opt$outdir, "modules"), pattern = "\\.tsv$", full.names = TRUE))
# 输出写到 --outdir 下；格式由 lib/common.R 的 write_tsv 统一。
write_out <- function(values, name) write_tsv(values, file.path(opt$outdir, name))

# 03 完整网络由 WGCNA 官方函数计算。maxBlockSize 控制分块目标，不截取前 5000 个。
# networkType 控制邻接矩阵；TOMType 控制拓扑重叠，二者独立读取配置。
# saveTOMs 保存分块 TOM，后续 Cytoscape 读取它，不重新计算全基因 TOM。
net <- blockwiseModules(datExpr, corType = "pearson", power = power,
                        networkType = opt[["network-type"]], TOMType = opt[["tom-type"]],
                        maxBlockSize = max_block_size, deepSplit = deep_split,
                        minModuleSize = min_module_size, mergeCutHeight = merge_cut_height,
                        numericLabels = TRUE, randomSeed = seed, nThreads = threads,
                        saveTOMs = TRUE, loadTOM = FALSE,
                        saveTOMFileBase = file.path(opt$outdir, "TOM", "blockwiseTOM"),
                        verbose = 3)
module_colors <- setNames(labels2colors(net$colors), colnames(datExpr))
# ME 是模块表达的第一主成分；按颜色命名并保留 grey，供诊断与单独输出。
MEs <- orderMEs(moduleEigengenes(datExpr, colors = module_colors, excludeGrey = FALSE)$eigengenes)
# orderMEs 只排序模块列；单列时可能丢失行名，样本顺序仍是 datExpr 的行顺序。
rownames(MEs) <- rownames(datExpr)
MEs <- as.matrix(MEs)
block_id <- integer(ncol(datExpr))
for (block in seq_along(net$blockGenes)) block_id[net$blockGenes[[block]]] <- block
membership <- stats::cor(datExpr, MEs, use = "pairwise.complete.obs", method = "pearson")
membership_p <- corPvalueStudent(membership, nrow(datExpr))
own_me <- match(paste0("ME", module_colors), colnames(MEs))
genes <- data.frame(gene_id = colnames(datExpr), module = unname(module_colors), block_id = block_id,
                    kME = membership[cbind(seq_len(ncol(datExpr)), own_me)],
                    p_kME = membership_p[cbind(seq_len(ncol(datExpr)), own_me)], check.names = FALSE)
write_out(genes, "module_genes.tsv")
sizes <- as.data.frame(table(module = module_colors), stringsAsFactors = FALSE)
names(sizes)[2L] <- "gene_count"
sizes$assigned <- sizes$module != "grey"
write_out(sizes, "module_sizes.tsv")
write_out(data.frame(sample_id = rownames(MEs), MEs, check.names = FALSE), "module_eigengenes.tsv")
for (color in unique(module_colors)) {
  write_out(genes[genes$module == color, , drop = FALSE], file.path("modules", paste0(color, ".tsv")))
}

# 04 每个分块各画一页，避免只画案例中的第一块。灰色表示未分配基因。
# 闭包逐页保存原来的树和原来的颜色；不会因美化重新聚类或替换模块颜色。
block_pages <- lapply(seq_along(net$dendrograms), function(block) {
  force(block)
  function() {
    plotDendroAndColors(net$dendrograms[[block]], module_colors[net$blockGenes[[block]]],
                       "Module colors", dendroLabels = FALSE, addGuide = TRUE,
                       autoColorHeight = FALSE, colorHeight = 0.08,
                       cex.colorLabels = 1, marAll = c(1, 5, 3, 1),
                       main = paste("Block", block, "(grey: unassigned)"))
  }
})
save_paper_pages(file.path(opt$outdir, "module_dendrograms.pdf"), block_pages,
                 plot_style, height_mm = 125)
assigned <- setdiff(colnames(MEs), "MEgrey")
if (length(assigned) >= 2L) {
  # 保留官方函数原来的 ME 聚类和顺序；热图仍是 (1+r)/2，范围为 0–1。
  # 这里的 signed=TRUE 描述 ME 图的显示方式，不改变前面所选的基因网络类型。
  save_paper_plot(file.path(opt$outdir, "eigengene_network.pdf"), function() {
    plotEigengeneNetworks(list(All = list(data = as.data.frame(MEs))),
                          setLabels = "Module eigengene network",
                          excludeGrey = TRUE, plotDendrograms = TRUE, plotHeatmaps = TRUE,
                          signed = TRUE, plotAdjacency = TRUE, colorLabels = FALSE,
                          marDendro = c(2, 4, 2, 1), marHeatmap = c(6, 9, 3, 6),
                          heatmapColors = grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
                          xSymbols = assigned, ySymbols = assigned,
                          cex.lab = 1, cex.legendLabel = 0.9,
                          legendLabel = "ME similarity\n(1 + r) / 2")
  }, plot_style, height_mm = 155)
} else {
  save_paper_plot(file.path(opt$outdir, "eigengene_network.pdf"),
                  paper_message(if (length(assigned))
                    "Only one assigned module. At least two modules are needed for an eigengene network." else
                    "No assigned modules. All genes are grey (unassigned).",
                    plot_style, "Module eigengene network"), plot_style)
}
saveRDS(list(datExpr = datExpr, samples = samples, net = net, module_colors = module_colors,
             MEs = MEs, genes = genes,
             settings = list(power = power, network_type = opt[["network-type"]],
                             soft_threshold_network_type = soft_threshold_network_type,
                             power_source = power_source, cor_type = "pearson", TOM_type = opt[["tom-type"]],
                             max_block_size = max_block_size, min_module_size = min_module_size,
                             deep_split = deep_split, merge_cut_height = merge_cut_height, seed = seed)),
        file.path(opt$outdir, "network.rds"))
message("网络完成；power = ", power, "，分块数 = ", length(net$blockGenes),
        "，非灰色模块数 = ", length(assigned))
