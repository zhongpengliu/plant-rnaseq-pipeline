#!/usr/bin/env Rscript
# 将命令行 featureCounts 的全样本结果整理为表达矩阵；不重新计数、不使用 TMM。
# 书中使用 featureCounts 计数；以下样本名对齐、兼容旧文件名属于本项目适配。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
write_tsv <- function(values, name) write.table(values, file.path(opt$outdir, name),
                                               sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# 01 读取：前六列是 Geneid/Chr/Start/End/Strand/Length，其余列是各 BAM 的 counts。
# 全部先按字符读取，避免把基因编号 001 变成数字 1；仅 counts 和长度转成数值。
# 只跳过 featureCounts 首行的 # Program 说明；基因 ID 中的 # 不是注释。
program_line <- readLines(opt[["feature-counts"]], n = 1L, warn = FALSE)
fc <- read_tsv(opt[["feature-counts"]], skip = as.integer(grepl("^#\\s*Program:", program_line)))
summary <- read_tsv(opt$summary)
samples <- read_tsv(opt$samples)$sample_id
bam_names <- names(fc)[-(1:6)]
bam_ids <- sub("\\.bam$", "", basename(bam_names))
positions <- match(samples, bam_ids)
summary_ids <- sub("\\.bam$", "", basename(names(summary)[-1L]))
summary_positions <- match(samples, summary_ids)
if (anyDuplicated(samples) || anyDuplicated(bam_ids) || anyNA(positions) ||
    anyDuplicated(summary_ids) || length(samples) != length(bam_ids) || anyNA(summary_positions))
  stop("samples.tsv 的 sample_id 必须与 featureCounts 的 BAM 文件名一一对应。")

# 02 按样本表重排：不能按列的位置直接改名，否则文件顺序改变会混淆样本。
counts <- as.matrix(fc[, positions + 6L, drop = FALSE])
storage.mode(counts) <- "numeric"
dimnames(counts) <- list(fc$Geneid, samples)
lengths <- as.numeric(fc$Length)
if (any(!is.finite(counts) | counts < 0) || any(!is.finite(lengths) | lengths <= 0))
  stop("counts 必须是非负有限数值，Length 必须是正数。")

# 03 普通表达量：文库大小是该样本全部基因的 counts 总和，不是 FASTQ reads 总数。
# CPM = counts / 文库大小 × 1e6；FPKM 再除以 exon 合并长度（bp）并乘 1000。
# TPM 先除以长度，再以本样本所有基因的 counts/length 之和归一到一百万。
library_sizes <- colSums(counts)
zero_libraries <- library_sizes == 0
if (any(zero_libraries))
  message("这些样本的计数总和为零，CPM/FPKM/TPM 输出 NA：", paste(samples[zero_libraries], collapse = ", "))
library_sizes[zero_libraries] <- NA_real_
cpm <- sweep(counts, 2L, library_sizes, "/") * 1e6
fpkm <- cpm / lengths * 1000
rates <- counts / lengths
rate_sums <- colSums(rates)
rate_sums[zero_libraries] <- NA_real_
tpm <- sweep(rates, 2L, rate_sums, "/") * 1e6

# 04 保存：矩阵首列统一叫 gene_id；单样本表保留旧流程的六列接口。
# 普通矩阵保留所有基因，包括全零基因；书中的低表达过滤在 TMM 和 DESeq2 中执行。
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
options(digits = 15)
for (name in c("counts", "tpm", "cpm"))
  write_tsv(data.frame(gene_id = fc$Geneid, get(name), check.names = FALSE), paste0("genes.", name, ".tsv"))
write_tsv(data.frame(gene_id = fc$Geneid, exonic_length_bp = lengths), "gene_lengths.tsv")
for (i in seq_along(samples)) {
  write_tsv(data.frame(gene_id = fc$Geneid, counts = counts[, i], fpkm = fpkm[, i],
                      tpm = tpm[, i], cpm = cpm[, i], exonic_length_bp = lengths),
            paste0(samples[i], ".counts.tsv"))
  # summary 第二列保留原 BAM 路径，便于查 Assigned/Unassigned 各项计数。
  stats <- summary[, c(1L, summary_positions[i] + 1L), drop = FALSE]
  write_tsv(stats, paste0(samples[i], ".counts.tsv.summary"))
}
