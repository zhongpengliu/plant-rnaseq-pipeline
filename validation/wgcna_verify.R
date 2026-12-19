#!/usr/bin/env Rscript
# 开发验收：真实 DESeq2/WGCNA 计算，不是日常运行规则，也不安装软件。
# 可从任何目录执行：Rscript /path/to/validation/wgcna_verify.R --lib /path/to/R/library
# --work 可选，指定验收数据/各子任务日志目录；默认使用 R 临时目录。
# --plot-config 可选，使用项目 plotting 显示映射；不改变下方数值参考计算。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) %% 2L) stop("验收参数请使用 --lib 路径 或 --work 路径。")
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)],
    sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) {
  if (!dir.exists(opt$lib)) stop("R 库目录不存在：", opt$lib)
  .libPaths(c(normalizePath(opt$lib), .libPaths()))
}
Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", BLIS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(WGCNA))
disableWGCNAThreads()
stopifnot(as.character(packageVersion("WGCNA")) == "1.74")
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
ROOT <- dirname(dirname(normalizePath(self)))
scripts <- file.path(ROOT, "scripts")
work <- if (is.null(opt$work)) tempfile("wgcna scientific verification ") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE,
                                          row.names = FALSE, na = "NA")
read_tsv <- function(path) read.delim(path, colClasses = "character", check.names = FALSE,
                                     quote = "", comment.char = "", na.strings = "NA")
near <- function(actual, reference, tolerance = 1e-12) {
  stopifnot(isTRUE(all.equal(actual, reference, tolerance = tolerance, check.attributes = FALSE)))
}
run <- function(script, options, success = TRUE) {
  if (!is.null(opt[["plot-config"]]) && script != "wgcna_export.R") {
    options <- c(options, "--plot-config", opt[["plot-config"]])
  }
  log <- tempfile(paste0(script, "-"), tmpdir = work)
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(file.path(scripts, script)), shQuote(options)),
    stdout = log, stderr = log,
    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))))
  output <- paste(readLines(log, warn = FALSE), collapse = "\n")
  if ((status == 0L) != success) stop(script, " 返回码不符合预期：", status, "\n", output)
  output
}
cat("WGCNA scientific validation\n",
    "R: ", R.version.string, "\nDESeq2: ", as.character(packageVersion("DESeq2")),
    "\nWGCNA: ", as.character(packageVersion("WGCNA")), "\nWork: ", work, "\n", sep = "")
for (script in c("wgcna_prepare.R", "wgcna_network.R", "wgcna_traits.R", "wgcna_export.R")) {
  invisible(parse(file.path(scripts, script)))
}

# 01 三处理×三时间×三重复：所有 27 样本独立保留，counts 列故意倒序。
# 合成三组共表达信号，不使用真实性状；特殊基因名检验数字前导零与 # 保留。
set.seed(42)
design <- expand.grid(replicate = 1:3, time = 1:3, group = c("LL", "ML", "NL"))
samples <- data.frame(sample_id = paste(design$group, design$time, design$replicate, sep = "-"),
                      condition = paste(design$group, design$time, sep = "_"))
latent <- matrix(rnorm(27L * 3L), 27L, 3L)
ids <- paste0("G", seq_len(360L))
ids[c(5L, 360L)] <- c("gene#005", "001")
counts <- matrix(0, 360L, 27L, dimnames = list(ids, samples$sample_id))
for (gene in seq_len(nrow(counts))) {
  counts[gene, ] <- rnbinom(27L, mu = exp(4.8 + 0.9 * latent[, (gene - 1L) %/% 120L + 1L]), size = 20)
}
counts["G1", ] <- 0
counts["G2", ] <- c(10, 10, 10, rep(0, 24L))
counts["G3", ] <- c(10, 10, rep(0, 25L))
counts["G4", ] <- c(9, 9, 9, rep(0, 24L))
sample_file <- file.path(work, "samples.tsv")
count_file <- file.path(work, "counts.tsv")
write_tsv(samples, sample_file)
write_tsv(data.frame(gene_id = rownames(counts), counts[, rev(samples$sample_id)],
                     check.names = FALSE), count_file)
prepared_dir <- file.path(work, "prepared results")
prepare_options <- c("--counts", count_file, "--samples", sample_file, "--min-count=10",
                     "--min-samples", "3", "--network-type", "unsigned", "--r2-cutoff", "0.8",
                     "--threads", "1")
invisible(run("wgcna_prepare.R", c(prepare_options, "--outdir", prepared_dir)))
prepared_file <- file.path(prepared_dir, "prepared.rds")
p <- readRDS(prepared_file)
stopifnot(nrow(p$datExpr) == 27L, identical(rownames(p$datExpr), samples$sample_id),
          all(c("001", "gene#005", "G2") %in% colnames(p$datExpr)),
          !any(c("G1", "G3", "G4") %in% colnames(p$datExpr)))
filtered <- read_tsv(file.path(prepared_dir, "gene_filter.tsv"))
stopifnot(filtered$retained[filtered$gene_id == "G2"] == "TRUE",
          all(filtered$retained[filtered$gene_id %in% c("G1", "G3", "G4")] == "FALSE"))
reference_samples <- samples
rownames(reference_samples) <- reference_samples$sample_id
reference_samples$condition <- factor(reference_samples$condition, levels = unique(reference_samples$condition))
dds <- DESeqDataSetFromMatrix(counts[rowSums(counts >= 10) >= 3L, , drop = FALSE],
                              reference_samples, ~ condition)
dds <- estimateSizeFactors(dds, type = "ratio")
reference_vst <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
near(p$datExpr, t(reference_vst[colnames(p$datExpr), , drop = FALSE]))
near(as.numeric(read_tsv(file.path(prepared_dir, "size_factors.tsv"))$size_factor), sizeFactors(dds))
stopifnot(p$soft_threshold_network_type == "unsigned", is.null(p$network_type), p$cor_type == "pearson")
reference_sft <- pickSoftThreshold(p$datExpr, powerVector = 1:20, RsquaredCut = 0.8,
                                  networkType = "unsigned", corFnc = WGCNA::cor,
                                  corOptions = list(use = "p", method = "pearson"),
                                  blockSize = min(5000L, ncol(p$datExpr)), verbose = 0)
near(p$sft$fitIndices, reference_sft$fitIndices)
near(p$power_estimate, reference_sft$powerEstimate)
cat("PASS 01: 27 samples, reordered counts, special IDs, filtering boundary, VST/size factors/SFT direct reference.\n")

# 02 自动失败保留准备数据；另造具有选定阈值的准备对象，验证 auto 确实读取阈值。
fail <- p
fail$power_estimate <- NA_real_
fail_file <- file.path(work, "auto power missing.rds")
saveRDS(fail, fail_file)
before <- tools::md5sum(prepared_file)
error <- run("wgcna_network.R", c("--prepared", fail_file, "--power=auto", "--outdir", file.path(work, "auto failed")), FALSE)
stopifnot(grepl("自动软阈值未找到", error), identical(before, tools::md5sum(prepared_file)),
          file.exists(file.path(prepared_dir, "soft_threshold.pdf")))
selected <- p
selected$power_estimate <- 6
selected_file <- file.path(work, "selected auto power.rds")
saveRDS(selected, selected_file)
network_dir <- file.path(work, "network results")
network_options <- c("--max-block-size", "100", "--min-module-size", "15", "--threads=1")
invisible(run("wgcna_network.R", c("--prepared", selected_file, "--power=auto", network_options, "--outdir", network_dir)))
network_file <- file.path(network_dir, "network.rds")
n <- readRDS(network_file)
stopifnot(n$settings$power == 6, n$settings$power_source == "auto",
          n$settings$soft_threshold_network_type == "unsigned",
          n$settings$network_type == "unsigned", n$settings$TOM_type == "unsigned",
          length(n$net$blockGenes) > 1L)
manual_dir <- file.path(work, "manual override")
invisible(run("wgcna_network.R", c("--prepared", fail_file, "--power", "6", network_options, "--outdir", manual_dir)))
manual <- readRDS(file.path(manual_dir, "network.rds"))
stopifnot(manual$settings$power_source == "manual",
          identical(n$net$colors, manual$net$colors), identical(n$net$blockGenes, manual$net$blockGenes))
reference_net <- blockwiseModules(p$datExpr, corType = "pearson", power = 6,
  networkType = "unsigned", TOMType = "unsigned", maxBlockSize = 100,
  deepSplit = 2, minModuleSize = 15, mergeCutHeight = 0.15, numericLabels = TRUE,
  randomSeed = 10, nThreads = 1, saveTOMs = FALSE, loadTOM = FALSE, verbose = 0)
stopifnot(identical(n$net$colors, reference_net$colors), identical(n$net$blockGenes, reference_net$blockGenes))
reference_colors <- labels2colors(reference_net$colors)
reference_mes <- orderMEs(moduleEigengenes(p$datExpr, reference_colors, excludeGrey = FALSE)$eigengenes)
near(n$MEs, as.matrix(reference_mes))
for (block in seq_along(n$net$blockGenes)) {
  saved <- new.env()
  load(n$net$TOMFiles[block], envir = saved)
  actual <- as.matrix(saved$TOM)
  reference <- TOMsimilarityFromExpr(p$datExpr[, n$net$blockGenes[[block]], drop = FALSE],
                                     corType = "pearson", power = 6, networkType = "unsigned",
                                     TOMType = "unsigned", nThreads = 1, verbose = 0)
  diag(reference) <- 0  # 保存的 dist 不保存对角线，因此恢复后对角线为零。
  near(actual, reference)
}
# 自身模块 kME 按稳定的 stats::cor Pearson 实现核对，与性状分析一致。
own <- stats::cor(n$datExpr, n$MEs, use = "pairwise.complete.obs", method = "pearson")
index <- cbind(seq_len(ncol(n$datExpr)), match(paste0("ME", n$genes$module), colnames(n$MEs)))
near(n$genes$kME, own[index])
near(n$genes$p_kME, corPvalueStudent(own, 27L)[index])
cat("PASS 02: auto failure preserves preparation; auto/manual power; unsigned Pearson blocks, labels, ME, TOM and own-module kME reference.\n")

# 02b 不改变上方 unsigned 科学基准；另外逐种核对扫描类型。
# signed hybrid 中间含空格，run() 必须把整个类型作为一个命令参数传入。
scan_files <- list(unsigned = prepared_file)
for (scan_type in c("signed", "signed hybrid")) {
  scan_dir <- file.path(work, paste0("scan ", scan_type))
  scan_options <- prepare_options
  scan_options[match("--network-type", scan_options) + 1L] <- scan_type
  invisible(run("wgcna_prepare.R", c(scan_options, "--outdir", scan_dir)))
  scan_file <- file.path(scan_dir, "prepared.rds")
  scan <- readRDS(scan_file)
  stopifnot(identical(scan$soft_threshold_network_type, scan_type), is.null(scan$network_type))
  near(scan$datExpr, p$datExpr)
  scan_reference <- pickSoftThreshold(p$datExpr, powerVector = 1:20, RsquaredCut = 0.8,
    networkType = scan_type, corFnc = WGCNA::cor,
    corOptions = list(use = "p", method = "pearson"),
    blockSize = min(5000L, ncol(p$datExpr)), verbose = 0)
  near(scan$sft$fitIndices, scan_reference$fitIndices)
  near(scan$power_estimate, scan_reference$powerEstimate)
  scan_files[[scan_type]] <- scan_file
}

# 真正的自动选择端到端：由 signed 扫描计算有限 beta，仅允许用于 signed 自动建网。
# 低 R² 门槛仅用于验收数据，不作为真实项目推荐值；此处不手工改写 power_estimate。
auto_dir <- file.path(work, "actual signed automatic scan")
auto_options <- prepare_options
auto_options[match("--network-type", auto_options) + 1L] <- "signed"
auto_options[match("--r2-cutoff", auto_options) + 1L] <- "0.01"
invisible(run("wgcna_prepare.R", c(auto_options, "--outdir", auto_dir)))
auto_prepared_file <- file.path(auto_dir, "prepared.rds")
auto_prepared <- readRDS(auto_prepared_file)
auto_reference <- pickSoftThreshold(auto_prepared$datExpr, powerVector = 1:20,
  RsquaredCut = 0.01, networkType = "signed", corFnc = WGCNA::cor,
  corOptions = list(use = "p", method = "pearson"),
  blockSize = min(5000L, ncol(auto_prepared$datExpr)), verbose = 0)
stopifnot(is.finite(auto_prepared$power_estimate), auto_prepared$power_estimate > 0)
near(auto_prepared$power_estimate, auto_prepared$sft$powerEstimate)
near(auto_prepared$power_estimate, auto_reference$powerEstimate)
near(auto_prepared$sft$fitIndices, auto_reference$fitIndices)
auto_network_dir <- file.path(work, "actual automatic signed network")
mismatch <- run("wgcna_network.R", c("--prepared", auto_prepared_file, "--power=auto",
  "--network-type", "unsigned", network_options, "--outdir", auto_network_dir), FALSE)
stopifnot(grepl("soft_threshold_network_type", mismatch), !dir.exists(auto_network_dir))
auto_log <- run("wgcna_network.R", c("--prepared", auto_prepared_file, "--power=auto",
  "--network-type", "signed", network_options, "--outdir", auto_network_dir))
auto_network <- readRDS(file.path(auto_network_dir, "network.rds"))
stopifnot(auto_network$settings$power_source == "auto",
          auto_network$settings$soft_threshold_network_type == "signed",
          auto_network$settings$network_type == "signed",
          auto_network$settings$TOM_type == "signed")
near(auto_network$settings$power, auto_reference$powerEstimate)

# 三种邻接网络 × 两种 TOM：用同一小型准备矩阵、相同参数直接调用 WGCNA。
# 只检验新类型接口；保留原来完整矩阵的多分块验收以覆盖分块行为。
# 这里人为给定已知估计值 6，仅核对参数传递；真实自动选择已由上段单独验收。
small <- readRDS(scan_files$signed)
small$datExpr <- small$datExpr[, head(colnames(small$datExpr), 60L), drop = FALSE]
small$power_estimate <- 6
small_file <- file.path(work, "signed scan small prepared.rds")
saveRDS(small, small_file)
for (network_type in c("unsigned", "signed", "signed hybrid")) {
  for (tom_type in c("unsigned", "signed")) {
    type_dir <- file.path(work, paste("network", network_type, "TOM", tom_type))
    power_mode <- if (network_type == "signed") "auto" else "manual"
    log <- run("wgcna_network.R", c("--prepared", small_file, "--power", if (power_mode == "auto") "auto" else "6",
      "--network-type", network_type, "--tom-type", tom_type,
      "--min-module-size", "10", "--threads=1", "--outdir", type_dir))
    actual <- readRDS(file.path(type_dir, "network.rds"))
    stopifnot(actual$settings$soft_threshold_network_type == "signed",
              actual$settings$network_type == network_type, actual$settings$TOM_type == tom_type,
              actual$settings$power == 6, actual$settings$power_source == power_mode,
              grepl(paste0("power 来源：", power_mode), log, fixed = TRUE))
    if (network_type != "signed") {
      stopifnot(grepl("选β类型与正式建网类型不同", log, fixed = TRUE),
                grepl("手动 power", log, fixed = TRUE), grepl(network_type, log, fixed = TRUE))
    }
    reference <- blockwiseModules(small$datExpr, corType = "pearson", power = 6,
      networkType = network_type, TOMType = tom_type, maxBlockSize = 5000,
      deepSplit = 2, minModuleSize = 10, mergeCutHeight = 0.15, numericLabels = TRUE,
      randomSeed = 10, nThreads = 1, saveTOMs = FALSE, loadTOM = FALSE, verbose = 0)
    stopifnot(identical(actual$net$colors, reference$colors),
              identical(actual$net$blockGenes, reference$blockGenes))
    expected_mes <- orderMEs(moduleEigengenes(small$datExpr,
      labels2colors(reference$colors), excludeGrey = FALSE)$eigengenes)
    near(actual$MEs, as.matrix(expected_mes))
    for (block in seq_along(actual$net$blockGenes)) {
      saved <- new.env()
      load(actual$net$TOMFiles[block], envir = saved)
      expected_tom <- TOMsimilarityFromExpr(
        small$datExpr[, actual$net$blockGenes[[block]], drop = FALSE],
        corType = "pearson", power = 6, networkType = network_type,
        TOMType = tom_type, nThreads = 1, verbose = 0)
      diag(expected_tom) <- 0
      near(as.matrix(saved$TOM), expected_tom)
    }
  }
}

# 旧 prepared.rds 将扫描类型写在 network_type；读取时必须仍识别，且允许混用。
legacy <- small
legacy$network_type <- legacy$soft_threshold_network_type
legacy$soft_threshold_network_type <- NULL
legacy_file <- file.path(work, "legacy prepared.rds")
saveRDS(legacy, legacy_file)
legacy_dir <- file.path(work, "legacy mixed network")
invisible(run("wgcna_network.R", c("--prepared", legacy_file, "--power=6",
  "--network-type", "unsigned", "--min-module-size", "10", "--threads=1", "--outdir", legacy_dir)))
legacy_result <- readRDS(file.path(legacy_dir, "network.rds"))
mixed_result <- readRDS(file.path(work, "network unsigned TOM unsigned", "network.rds"))
stopifnot(legacy_result$settings$soft_threshold_network_type == "signed",
          legacy_result$settings$TOM_type == "unsigned", legacy_result$settings$power_source == "manual")
stopifnot(identical(legacy_result$net$colors, mixed_result$net$colors))
near(legacy_result$MEs, mixed_result$MEs)
manual_mixed <- run("wgcna_network.R", c("--prepared", small_file, "--power", "7",
  "--network-type", "unsigned", "--tom-type", "signed", "--min-module-size", "10",
  "--threads=1", "--outdir", file.path(work, "mixed manual network")))
manual_mixed_result <- readRDS(file.path(work, "mixed manual network", "network.rds"))
stopifnot(manual_mixed_result$settings$power == 7, manual_mixed_result$settings$power_source == "manual",
          manual_mixed_result$settings$soft_threshold_network_type == "signed",
          grepl("power 来源：manual", manual_mixed, fixed = TRUE))

# 非法值在正式计算前明确停止；错误提示必须指出对应参数。
for (script in c("wgcna_prepare.R", "wgcna_network.R")) {
  options <- if (script == "wgcna_prepare.R") prepare_options else c("--prepared", small_file, "--power", "6")
  if ("--network-type" %in% options) {
    options[match("--network-type", options) + 1L] <- "not-a-network"
  } else options <- c(options, "--network-type", "not-a-network")
  options <- c(options, "--outdir", file.path(work, paste0(script, " invalid type")))
  error <- run(script, options, FALSE)
  stopifnot(grepl("network", error, ignore.case = TRUE))
}
error <- run("wgcna_network.R", c("--prepared", small_file, "--power", "6", "--tom-type", "bad-tom",
  "--outdir", file.path(work, "invalid TOM")), FALSE)
stopifnot(grepl("tom", error, ignore.case = TRUE))
cat("PASS 02b: three scan types, three network types x two TOM direct references, matched automatic and mixed manual beta, legacy prepared, invalid types, spaced arguments.\n")

# 03 性状样本顺序故意倒序，与独立 cor/Student/BH 计算逐项核对。
set.seed(18)
traits <- data.frame(sample_id = samples$sample_id, trait_1 = rnorm(27L),
                     trait_2 = seq_len(27L) + rnorm(27L), check.names = FALSE)
trait_file <- file.path(work, "traits.simulated.example.tsv")
write_tsv(traits[27:1, ], trait_file)
traits_dir <- file.path(work, "traits results")
trait_options <- c("--network", network_file, "--traits", trait_file)
invisible(run("wgcna_traits.R", c(trait_options, "--outdir", traits_dir)))
t <- readRDS(file.path(traits_dir, "trait_analysis.rds"))
reference_traits <- as.matrix(traits[, -1L, drop = FALSE])
rownames(reference_traits) <- traits$sample_id
mes <- n$MEs[, colnames(n$MEs) != "MEgrey", drop = FALSE]
correlations <- stats::cor(mes, reference_traits)
pvalues <- corPvalueStudent(correlations, 27L)
near(t$datTraits, reference_traits)
near(t$moduleTraitCor, correlations)
near(t$moduleTraitPvalue, pvalues)
near(as.vector(t$moduleTraitPadj), p.adjust(as.vector(pvalues), "BH"))
near(t$geneModuleMembership, stats::cor(n$datExpr, mes))
near(t$MMPvalue, corPvalueStudent(stats::cor(n$datExpr, mes), 27L))
near(t$geneTraitSignificance, stats::cor(n$datExpr, reference_traits))
near(t$GSPvalue, corPvalueStudent(stats::cor(n$datExpr, reference_traits), 27L))
write_tsv(traits[sample(27L), ], trait_file)
invisible(run("wgcna_traits.R", c(trait_options, "--outdir", file.path(work, "traits shuffled again"))))
near(readRDS(file.path(work, "traits shuffled again", "trait_analysis.rds"))$moduleTraitCor, correlations)
stopifnot(!"MEgrey" %in% rownames(t$moduleTraitCor))
cat("PASS 03: trait sample alignment, repeated shuffle, MM/GS, Pearson/Student/BH direct reference, grey excluded.\n")

# 04 选择跨分块模块，按全模块 |kME| 排序后截取 topN；边权直接对照保存 TOM。
modules <- setdiff(unique(n$genes$module), "grey")
cross <- modules[vapply(modules, function(color) length(unique(n$genes$block_id[n$genes$module == color])) > 1L, logical(1))]
stopifnot(length(cross) > 0L)
color <- cross[1L]
ranked <- n$genes[n$genes$module == color, , drop = FALSE]
ranked <- ranked[order(-abs(ranked$kME), ranked$gene_id), , drop = FALSE]
first_other_block <- which(ranked$block_id != ranked$block_id[1L])[1L]
top_n <- min(nrow(ranked), max(10L, first_other_block + 2L))
export_dir <- file.path(work, "Cytoscape topN")
export_options <- c("--network", network_file, "--modules", color, "--top-genes", as.character(top_n))
invisible(run("wgcna_export.R", c(export_options, "--threshold", "0.02", "--outdir", export_dir)))
index_table <- read_tsv(file.path(export_dir, "index.tsv"))
stopifnot(nrow(index_table) >= 2L)
nodes <- do.call(rbind, lapply(index_table$node_file, function(path) read_tsv(file.path(export_dir, path))))
stopifnot(setequal(nodes$gene_id, head(ranked$gene_id, top_n)), nrow(nodes) == top_n,
          all(as.integer(nodes$block_id) == n$genes$block_id[match(nodes$gene_id, n$genes$gene_id)]))
for (row in seq_len(nrow(index_table))) {
  block <- as.integer(index_table$block_id[row])
  saved <- new.env()
  load(n$net$TOMFiles[block], envir = saved)
  tom <- as.matrix(saved$TOM)
  dimnames(tom) <- rep(list(colnames(n$datExpr)[n$net$blockGenes[[block]]]), 2L)
  selected_nodes <- read_tsv(file.path(export_dir, index_table$node_file[row]))$gene_id
  subset <- tom[selected_nodes, selected_nodes, drop = FALSE]
  edges <- read_tsv(file.path(export_dir, index_table$edge_file[row]))
  stopifnot(nrow(edges) == sum(subset[lower.tri(subset)] > 0.02))
  if (nrow(edges)) near(as.numeric(edges$weight), tom[cbind(edges$fromNode, edges$toNode)])
}
empty_dir <- file.path(work, "Cytoscape empty edges")
invisible(run("wgcna_export.R", c(export_options, "--threshold", "1", "--outdir", empty_dir)))
empty_index <- read_tsv(file.path(empty_dir, "index.tsv"))
stopifnot(all(as.integer(empty_index$edges) == 0L), sum(as.integer(empty_index$genes)) == top_n)
for (file in empty_index$edge_file) stopifnot(nrow(read_tsv(file.path(empty_dir, file))) == 0L)
single_dir <- file.path(work, "Cytoscape one node")
invisible(run("wgcna_export.R", c("--network", network_file, "--modules", color,
  "--top-genes", "1", "--outdir", single_dir)))
single_index <- read_tsv(file.path(single_dir, "index.tsv"))
stopifnot(nrow(single_index) == 1L, as.integer(single_index$genes) == 1L, as.integer(single_index$edges) == 0L)
moved <- file.path(work, "moved project", "results", "wgcna")
dir.create(file.path(moved, "TOM"), recursive = TRUE)
stopifnot(all(file.copy(n$net$TOMFiles, file.path(moved, "TOM"))))
moved_network <- n
moved_network$net$TOMFiles <- file.path("/unavailable/original/TOM", basename(n$net$TOMFiles))
saveRDS(moved_network, file.path(moved, "network.rds"))
invisible(run("wgcna_export.R", c("--network", file.path(moved, "network.rds"), "--modules", color,
  "--top-genes", "all", "--outdir", file.path(moved, "cytoscape"))))
cat("PASS 04: saved-TOM edge reference, cross-block module, global topN/node block, empty edges/single node, movable TOM.\n")

# 05 全灰仍是有效输出：有基因名单/MEgrey，关联表为空而 GS 表仍完整。
grey_dir <- file.path(work, "all grey")
invisible(run("wgcna_network.R", c("--prepared", prepared_file, "--power", "6", "--min-module-size", "1000",
  "--threads", "1", "--outdir", grey_dir)))
grey <- readRDS(file.path(grey_dir, "network.rds"))
stopifnot(all(grey$module_colors == "grey"), "MEgrey" %in% colnames(grey$MEs),
          identical(rownames(grey$MEs), rownames(grey$datExpr)), all(is.finite(grey$MEs)),
          file.exists(file.path(grey_dir, "modules", "grey.tsv")), file.exists(file.path(grey_dir, "eigengene_network.pdf")))
invisible(run("wgcna_traits.R", c("--network", file.path(grey_dir, "network.rds"), "--traits", trait_file,
                                 "--outdir", grey_dir)))
stopifnot(nrow(read_tsv(file.path(grey_dir, "module_trait_correlations.tsv"))) == 0L,
          nrow(read_tsv(file.path(grey_dir, "gene_trait_significance.tsv"))) == ncol(p$datExpr))
cat("PASS 05: all-grey network/plots/module list, empty trait association, complete GS.\n")

# 单个非灰模块且没有 grey：真实 blockwiseModules 调用，覆盖 orderMEs 单列退化。
# 这里单独构造高度共表达的准备矩阵，用于网络接口验收，不声称它经过 RNA-seq VST。
set.seed(404)
strong <- p
signal <- rnorm(27L)
strong$datExpr <- sapply(seq_len(20L), function(gene) 6 + signal + rnorm(27L, sd = 0.01))
dimnames(strong$datExpr) <- list(samples$sample_id, paste0("strong_gene_", seq_len(20L)))
strong$power_estimate <- 6
strong_file <- file.path(work, "one-module prepared.rds")
saveRDS(strong, strong_file)
one_dir <- file.path(work, "one non-grey module")
invisible(run("wgcna_network.R", c("--prepared", strong_file, "--power", "6", "--assess-stability", "true", "--min-module-size", "2",
  "--deep-split", "0", "--merge-cut-height", "0.99", "--threads", "1", "--outdir", one_dir)))
one <- readRDS(file.path(one_dir, "network.rds"))
stability <- read_tsv(file.path(one_dir, "module_stability.tsv"))
stopifnot(nrow(stability) == 1L, stability$valid_folds == "27", as.numeric(stability$min_abs_cor) > 0.99)
stopifnot(length(unique(one$module_colors)) == 1L, !any(one$module_colors == "grey"),
          ncol(one$MEs) == 1L, all(is.finite(one$MEs)),
          identical(rownames(one$MEs), samples$sample_id))
invisible(run("wgcna_traits.R", c("--network", file.path(one_dir, "network.rds"), "--traits", trait_file,
                                 "--outdir", one_dir)))
one_traits <- readRDS(file.path(one_dir, "trait_analysis.rds"))
stopifnot(identical(rownames(one_traits$datTraits), samples$sample_id))
near(one_traits$moduleTraitCor, stats::cor(one$MEs, reference_traits))
cat("PASS 05b: one non-grey module/no-grey, finite single-column ME and exact 27-sample rownames, real trait analysis.\n")

# 06 错误输入必须拒绝；手动排除只改变 WGCNA 的样本集，不修改原始 counts/samples。
for (case in c("negative", "noninteger")) {
  bad <- counts
  bad[6L, 1L] <- if (case == "negative") -1 else 10.5
  file <- file.path(work, paste0("counts-", case, ".tsv"))
  write_tsv(data.frame(gene_id = rownames(bad), bad, check.names = FALSE), file)
  error <- run("wgcna_prepare.R", c("--counts", file, "--samples", sample_file, "--threads", "1",
    "--outdir", file.path(work, case)), FALSE)
  stopifnot(grepl("整数计数", error))
}
for (case in c("missing", "duplicate", "na", "constant")) {
  bad <- traits
  if (case == "missing") bad <- bad[-1L, ]
  if (case == "duplicate") bad$sample_id[1L] <- bad$sample_id[2L]
  if (case == "na") bad$trait_1[1L] <- NA_real_
  if (case == "constant") bad$trait_1 <- 1
  file <- file.path(work, paste0("traits-", case, ".tsv"))
  write_tsv(bad, file)
  invisible(run("wgcna_traits.R", c("--network", network_file, "--traits", file,
    "--outdir", file.path(work, paste0("bad-", case))), FALSE))
}
input_hash <- tools::md5sum(c(count_file, sample_file, network_file))
exclude_dir <- file.path(work, "manual sample exclusion")
excluded <- samples$sample_id[27L]
invisible(run("wgcna_prepare.R", c(prepare_options, paste0("--exclude-samples=", excluded), "--outdir", exclude_dir)))
excluded_prepared <- readRDS(file.path(exclude_dir, "prepared.rds"))
stopifnot(nrow(excluded_prepared$datExpr) == 26L, !excluded %in% rownames(excluded_prepared$datExpr),
          identical(input_hash, tools::md5sum(c(count_file, sample_file, network_file))),
          identical(rownames(n$datExpr), samples$sample_id))
cat("PASS 06: negative/noninteger counts and missing/duplicate/NA/constant traits rejected; manual exclusion changes only WGCNA.\n")

# 07 新版输出格式验收：普通图三种格式齐全，多页目录不遗漏任何分块。
# 数值验收在上面独立完成；这些检查不把图像文件当作统计结果。
for (directory in c(prepared_dir, network_dir, traits_dir, grey_dir, one_dir)) {
  for (pdf in list.files(directory, pattern = "\\.pdf$", full.names = TRUE)) {
    base <- sub("\\.pdf$", "", pdf)
    files <- paste0(base, c(".pdf", ".svg", ".png"))
    stopifnot(all(file.exists(files)), all(file.info(files)$size > 0))
  }
}
block_pages <- file.path(network_dir, "module_dendrograms.pages")
stopifnot(length(list.files(block_pages, pattern = "\\.svg$")) == length(n$net$dendrograms),
          length(list.files(block_pages, pattern = "\\.png$")) == length(n$net$dendrograms),
          dir.exists(file.path(traits_dir, "module_trait_relationships.pages")),
          dir.exists(file.path(grey_dir, "module_trait_relationships.pages")))
reference_pca <- prcomp(p$datExpr, center = TRUE, scale. = FALSE)
scores <- read_tsv(file.path(prepared_dir, "pca_scores.tsv"))
stopifnot(identical(scores$sample_id, samples$sample_id))
near(as.numeric(scores$PC1), reference_pca$x[, 1L])
near(as.numeric(scores$PC2), reference_pca$x[, 2L])
cat("PASS 07: PDF/SVG/PNG, all block pages, grey/no-module pages, all-gene PCA coordinates unchanged.\n")
cat("PASS: complete real-tool WGCNA scientific verification (single-thread, 27 independent samples, paths with spaces).\n")
