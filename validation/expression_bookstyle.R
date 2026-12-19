#!/usr/bin/env Rscript
# 制作时独立验证：不属于正式分析规则，不安装软件。
# Rscript expression_bookstyle.R --lib /path/to/R/library [--work /path/to/output]
args <- commandArgs(trailingOnly = TRUE)
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)],
                       sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(opt$lib, .libPaths()))
library(edgeR)
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
scripts <- file.path(dirname(dirname(normalizePath(self))), "scripts")
work <- if (is.null(opt$work)) tempfile("bookstyle-expression-") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
for (name in c("expression_matrices.R", "normalize_counts.R")) parse(file.path(scripts, name))
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
read_tsv <- function(path) read.delim(path, colClasses = "character", check.names = FALSE,
                                     quote = "", comment.char = "", na.strings = "NA")
matrix_from <- function(path) {
  table <- read_tsv(path)
  values <- as.matrix(table[, -1L, drop = FALSE])
  storage.mode(values) <- "numeric"
  rownames(values) <- table[[1L]]
  values
}
near <- function(actual, expected, tolerance = 1e-8)
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance, check.attributes = FALSE)))
run <- function(name, options, success = TRUE) {
  log <- tempfile(pattern = "run-", tmpdir = work)
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(file.path(scripts, name)), shQuote(options)), stdout = log, stderr = log,
    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))))
  if ((status == 0L) != success) stop(name, " unexpected status: ", paste(readLines(log), collapse = "\n"))
  invisible(paste(readLines(log), collapse = "\n"))
}

# 01 制作真实 featureCounts 列结构；BAM、summary、样本表故意使用不同顺序。
set.seed(20261012)
ids <- c("001", "zero", "one", "g#004", sprintf("g%03d", 5:250))
counts <- matrix(sample(20:300, 250L * 3L, replace = TRUE), 250L,
                 dimnames = list(ids, c("S1", "S2", "S3")))
counts["001", ] <- c(3, 2, 5)
counts["zero", ] <- 0
counts["one", ] <- 1
lengths <- c(100, 200, 300, sample(100:1000, 247L, replace = TRUE))
samples <- c("S2", "S3", "S1")
sample_path <- file.path(work, "samples.tsv")
fc_path <- file.path(work, "featureCounts.txt")
summary_path <- paste0(fc_path, ".summary")
write_tsv(data.frame(sample_id = samples, condition = c("B", "C", "A")), sample_path)
fc <- data.frame(Geneid = ids, Chr = "chr1", Start = 1L, End = lengths,
                 Strand = "+", Length = lengths, counts[, c("S3", "S1", "S2")], check.names = FALSE)
names(fc)[7:9] <- paste0("/another/project/", c("S3", "S1", "S2"), ".bam")
connection <- file(fc_path, "w")
writeLines("# Program:featureCounts synthetic table for parser and formula validation", connection)
write.table(fc, connection, sep = "\t", quote = FALSE, row.names = FALSE)
close(connection)
summary <- data.frame(Status = c("Assigned", "Unassigned_NoFeatures"), check.names = FALSE)
for (id in c("S1", "S2", "S3")) summary[[paste0("/another/project/", id, ".bam")]] <- c(sum(counts[, id]), 7)
write_tsv(summary, summary_path)
out <- file.path(work, "expression")
run("expression_matrices.R", c("--feature-counts", fc_path, "--summary", summary_path,
                               "--samples", sample_path, "--outdir", out))
expected <- counts[, samples]
actual <- matrix_from(file.path(out, "genes.counts.tsv"))
stopifnot(identical(rownames(actual), ids), identical(colnames(actual), samples))
near(actual, expected)
# 独立按单样本公式计算，不使用生产脚本的矩阵除法步骤。
for (i in seq_along(samples)) {
  values <- counts[, samples[i]]
  expected_cpm <- values / sum(values) * 1e6
  expected_tpm <- (values / lengths) / sum(values / lengths) * 1e6
  near(matrix_from(file.path(out, "genes.cpm.tsv"))[, i], expected_cpm)
  near(matrix_from(file.path(out, "genes.tpm.tsv"))[, i], expected_tpm)
  single <- read_tsv(file.path(out, paste0(samples[i], ".counts.tsv")))
  stopifnot(identical(names(single), c("gene_id", "counts", "fpkm", "tpm", "cpm", "exonic_length_bp")),
            identical(single$gene_id, ids))
  near(as.numeric(single$fpkm), values / sum(values) / lengths * 1e9)
  near(as.numeric(single$exonic_length_bp), lengths)
  stats <- read_tsv(file.path(out, paste0(samples[i], ".counts.tsv.summary")))
  stopifnot(identical(names(stats), c("Status", paste0("/another/project/", samples[i], ".bam"))))
  near(as.numeric(stats[[2L]]), c(sum(values), 7))
}
near(colSums(matrix_from(file.path(out, "genes.tpm.tsv"))), rep(1e6, 3L))
stopifnot(all(matrix_from(file.path(out, "genes.tpm.tsv"))["zero", ] == 0))
near(as.numeric(read_tsv(file.path(out, "gene_lengths.tsv"))$exonic_length_bp), lengths)
cat("[PASS] BAM basename mapping, reordered sample/summary columns, character 001 and g#004, Length, TPM/CPM/FPKM, all-zero gene.\n")

# 02 零文库是有效的空计数结果：保留 counts=0，普通表达量明确输出 NA。
fc_zero <- fc
fc_zero[["/another/project/S2.bam"]] <- 0L
zero_path <- file.path(work, "zero_featureCounts.txt")
write_tsv(fc_zero, zero_path)
message <- run("expression_matrices.R", c("--feature-counts", zero_path, "--summary", summary_path,
               "--samples", sample_path, "--outdir", file.path(work, "zero_expression")))
stopifnot(grepl("S2", message), all(matrix_from(file.path(work, "zero_expression/genes.counts.tsv"))[, "S2"] == 0))
for (name in c("tpm", "cpm")) stopifnot(all(is.na(matrix_from(file.path(work, "zero_expression", paste0("genes.", name, ".tsv")))[, "S2"])))
bad_samples <- file.path(work, "bad_samples.tsv")
write_tsv(data.frame(sample_id = c("S2", "S3", "wrong")), bad_samples)
run("expression_matrices.R", c("--feature-counts", fc_path, "--summary", summary_path,
                               "--samples", bad_samples, "--outdir", file.path(work, "bad_expression")), success = FALSE)
cat("[PASS] Zero library produces NA expression with a message; unmatched sample names fail.\n")

# 03 TMM 的过滤边界及参考计算；这里只对通过过滤的原始 counts 使用 edgeR。
boundary <- rbind(sum20 = c(7, 7, 6), sum21 = c(7, 7, 7), has_zero = c(20, 20, 0))
tmm_counts <- rbind(expected, boundary[, c(2, 3, 1)])
path <- file.path(work, "tmm_counts.tsv")
write_tsv(data.frame(gene_id = rownames(tmm_counts), tmm_counts, check.names = FALSE), path)
tmm_out <- file.path(work, "tmm")
run("normalize_counts.R", c("--counts", path, "--outdir", tmm_out))
filtered <- tmm_counts[apply(tmm_counts, 1L, min) > 0 & rowSums(tmm_counts) > 20, , drop = FALSE]
dge <- edgeR::calcNormFactors(edgeR::DGEList(counts = filtered), method = "TMM")
actual_tmm <- matrix_from(file.path(tmm_out, "genes.tmm.cpm.tsv"))
stopifnot(identical(rownames(actual_tmm), rownames(filtered)), "sum21" %in% rownames(actual_tmm),
          !any(c("sum20", "has_zero", "zero", "one") %in% rownames(actual_tmm)))
near(actual_tmm, edgeR::cpm(dge, normalized.lib.sizes = TRUE))
near(matrix_from(file.path(tmm_out, "genes.tmm.logcpm.tsv")),
     edgeR::cpm(dge, normalized.lib.sizes = TRUE, log = TRUE, prior.count = 2))
factors <- read_tsv(file.path(tmm_out, "tmm_factors.tsv"))
stopifnot(identical(factors$sample_id, samples))
near(as.numeric(factors$normalization_factor), dge$samples$norm.factors)
near(as.numeric(factors$library_size), colSums(filtered))
near(as.numeric(factors$effective_library_size), colSums(filtered) * dge$samples$norm.factors)
counts27 <- matrix(1, 3L, 27L, dimnames = list(c("001", "zero_one", "all_one"), sprintf("S%02d", 1:27)))
counts27["001", ] <- 10
counts27["zero_one", 27L] <- 0
path27 <- file.path(work, "counts27.tsv")
write_tsv(data.frame(gene_id = rownames(counts27), counts27, check.names = FALSE), path27)
run("normalize_counts.R", c("--counts", path27, "--outdir", file.path(work, "tmm27")))
stopifnot(identical(rownames(matrix_from(file.path(work, "tmm27/genes.tmm.cpm.tsv"))), c("001", "all_one")))
write_tsv(data.frame(gene_id = "none", S1 = 0, S2 = 1), path)
run("normalize_counts.R", c("--counts", path, "--outdir", file.path(work, "tmm_none")), success = FALSE)
cat("[PASS] Real edgeR TMM/CPM/logCPM/factors, sum20 excluded/sum21 kept, any zero excluded, 27 all-one kept, empty filter fails.\n")

# 04 原 Perl 辅助工具分别接收普通 TPM/CPM；先取整估计因子，再缩放原浮点矩阵。
original_dir <- getwd()
for (name in c("tpm", "cpm")) {
  legacy_work <- file.path(work, paste0("legacy_", name))
  dir.create(legacy_work, showWarnings = FALSE)
  input <- normalizePath(file.path(out, paste0("genes.", name, ".tsv")))
  output <- file.path(normalizePath(legacy_work), "legacy.tsv")
  setwd(legacy_work)
  status <- system2(Sys.which("perl"), c(shQuote(file.path(scripts, "support_scripts/run_TMM_scale_matrix.pl")),
                    "--matrix", shQuote(input)), stdout = output, stderr = "legacy.log",
                    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))))
  setwd(original_dir)
  stopifnot(status == 0L)
  values <- matrix_from(input)
  reference <- edgeR::calcNormFactors(edgeR::DGEList(round(values)), method = "TMM")
  expected_legacy <- sweep(values, 2L, reference$samples$norm.factors, "/")
  expected_legacy <- matrix(as.numeric(sprintf("%.3f", expected_legacy)), nrow(values), dimnames = dimnames(values))
  actual_legacy <- matrix_from(output)
  stopifnot(identical(rownames(actual_legacy), ids), identical(colnames(actual_legacy), samples))
  near(actual_legacy, expected_legacy)
  legacy_factors <- read_tsv(paste0(input, ".TMM_info.txt"))
  near(as.numeric(legacy_factors$norm.factors), reference$samples$norm.factors)
}
cat("[PASS] Unmodified original Perl legacy TPM/CPM scaling and factors match rounded-input edgeR references.\n")
cat("[PASS] All expression tests completed. Work directory:", normalizePath(work), "\n")
