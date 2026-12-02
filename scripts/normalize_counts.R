#!/usr/bin/env Rscript
# 原始 counts → 书中过滤 → edgeR TMM；这些输出不作为 DESeq2 输入。
# TMM 调整不同样本的组成差异，不校正基因长度；它与旧 TPM/CPM 缩放是两条独立分支。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
library(edgeR)

# 01 读取原始计数，保留字符 gene_id 和 samples.tsv 已确定的列顺序。
raw <- read.delim(opt$counts, colClasses = "character", check.names = FALSE,
                  quote = "", comment.char = "", na.strings = character(),
                  fill = FALSE, fileEncoding = "UTF-8-BOM")
counts <- as.matrix(raw[, -1L, drop = FALSE])
storage.mode(counts) <- "numeric"
rownames(counts) <- raw$gene_id

# 02 与书中 DESeq2 分支采用相同过滤：总和严格大于 20，且每个样本都大于零。
# 任何样本为零就删除该基因；27 个样本各为 1 时总和为 27，因此会保留。
# 此处只改变本 TMM 分支，genes.counts.tsv/普通 TPM/CPM 不删行。
counts <- counts[rowSums(counts) > 20 & apply(counts, 1L, function(x) all(x > 0)), , drop = FALSE]
if (!nrow(counts)) stop("书中过滤条件后没有基因，无法估计 TMM。")

# 03 DGEList 的文库大小使用过滤后 counts 总和；TMM 系数校正样本组成。
# 有效文库大小 = 文库大小 × TMM 系数；CPM 用该大小归一到一百万。
dge <- calcNormFactors(DGEList(counts = counts), method = "TMM")
tmm_cpm <- cpm(dge, normalized.lib.sizes = TRUE, log = FALSE)
# logCPM 由 edgeR 计算（prior.count=2），不是简单对上面的 CPM 取对数。
tmm_logcpm <- cpm(dge, normalized.lib.sizes = TRUE, log = TRUE, prior.count = 2)
factors <- data.frame(
  sample_id = colnames(dge$counts), library_size = dge$samples$lib.size,
  normalization_factor = dge$samples$norm.factors,
  effective_library_size = dge$samples$lib.size * dge$samples$norm.factors,
  check.names = FALSE)

# 04 仅输出通过过滤的基因；系数表说明每个样本如何得到有效文库大小。
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
write_matrix <- function(values, name) {
  write.table(data.frame(gene_id = rownames(values), values, check.names = FALSE),
              file.path(opt$outdir, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_matrix(tmm_cpm, "genes.tmm.cpm.tsv")
write_matrix(tmm_logcpm, "genes.tmm.logcpm.tsv")
write.table(factors, file.path(opt$outdir, "tmm_factors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
