#!/usr/bin/env Rscript
# DESeq2 与 TMM 均对照独立书中流程（真实 DESeq2 / edgeR，不使用旧运行脚本）。
# 计数及 TMM 过滤规则变化，不要求新旧模板数值一致；不安装软件。
# Rscript validation/quant_de_regression.R
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  opt <- list()
  if (length(args)) opt <- as.list(setNames(args[seq(2L, length(args), 2L)],
                                           sub("^--", "", args[seq(1L, length(args), 2L)])))
  if (!is.null(opt$lib)) .libPaths(c(opt$lib, .libPaths()))
  packages <- c("DESeq2", "edgeR", "jsonlite", "BiocParallel", "SummarizedExperiment")
  missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) stop("Missing real packages: ", paste(missing, collapse = ", "))
  self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  root <- dirname(dirname(normalizePath(self)))
  work <- if (is.null(opt$workdir)) tempfile("rnaseq-quant-de-regression-") else opt$workdir
  dir.create(work, recursive = TRUE)
  if (is.null(opt$workdir)) on.exit(unlink(work, recursive = TRUE), add = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  child_env <- paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))
  write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  run_new <- function(script, options, log) {
    status <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(root, "scripts", script)),
                                                  shQuote(options)), stdout = log, stderr = log, env = child_env))
    if (status != 0L) stop(script, " failed:\n", paste(readLines(log, warn = FALSE), collapse = "\n"))
  }
  compared <- 0L
  maximum_difference <- 0
  verified_models <- 0L
  verified_contrasts <- 0L
  near <- function(actual, expected, label) {
    difference <- all.equal(actual, expected, tolerance = 1e-12, check.attributes = FALSE)
    if (!isTRUE(difference)) stop(label, ": ", paste(difference, collapse = "; "))
  }
  compare_tsv <- function(old, new, label) {
    a <- read_tsv(old)
    b <- read_tsv(new)
    difference <- all.equal(a, b, tolerance = 1e-12, check.attributes = TRUE)
    if (!isTRUE(difference)) stop(label, ": ", paste(difference, collapse = "; "))
    for (name in names(a)[vapply(a, is.numeric, logical(1L))]) {
      finite <- is.finite(a[[name]]) & is.finite(b[[name]])
      if (any(finite)) maximum_difference <<- max(maximum_difference, max(abs(a[[name]][finite] - b[[name]][finite])))
    }
    compared <<- compared + 1L
  }
  fixture <- function(label, samples, contrasts, design, seed, continuous = character(),
                      primary = character(), shrink = FALSE) {
    folder <- file.path(work, label)
    dir.create(folder)
    set.seed(seed)
    expression <- exp(runif(1400, log(100), log(1600)))
    conditions <- unique(samples$condition)
    counts <- vapply(seq_len(nrow(samples)), function(i) {
      effect <- rep(1, length(expression))
      if (samples$condition[i] == conditions[1L]) { effect[1:80] <- 4; effect[81:160] <- .25 }
      if (samples$condition[i] == conditions[2L]) effect[161:220] <- 1.8
      covariate <- if ("batch" %in% names(samples) && samples$batch[i] == "b2") 1.3 else 1
      if ("subject" %in% names(samples)) covariate <- covariate * c(.8, 1.1, 1.2, .9)[match(samples$subject[i], unique(samples$subject))]
      rnbinom(length(expression), mu = expression * effect * covariate * rep(c(.82, 1.04, 1.2), length.out = nrow(samples))[i],
              size = 1 / (.04 + 20 / expression))
    }, numeric(length(expression)))
    dimnames(counts) <- list(sprintf("gene%04d", seq_len(nrow(counts))), samples$sample_id)
    special <- matrix(0, 5L, ncol(counts), dimnames = list(c("zero", "low", "one_at_ten", "two_at_ten", "first_group_only"), colnames(counts)))
    special["low", ] <- 3
    special["one_at_ten", 1L] <- 10
    special["two_at_ten", c(1L, which(samples$condition == conditions[2L])[1L])] <- 10
    special["first_group_only", samples$condition == conditions[1L]] <- 50
    counts <- rbind(counts, special)
    counts_path <- file.path(folder, "counts.tsv")
    samples_path <- file.path(folder, "samples.tsv")
    contrasts_path <- file.path(folder, "contrasts.tsv")
    write_tsv(data.frame(gene_id = rownames(counts), counts[, rev(samples$sample_id)], check.names = FALSE), counts_path)
    write_tsv(samples, samples_path)
    write_tsv(contrasts, contrasts_path)
    arguments <- c("--counts", counts_path, "--samples", samples_path, "--contrasts", contrasts_path,
                    "--design", design, "--alpha", ".05", "--threads", "1")
    config_path <- file.path(folder, "config.yaml")
    yaml::write_yaml(list(differential_expression = list(continuous = as.list(continuous),
      primary_comparisons = as.list(primary), min_abs_log2fc = 1.2)), config_path)
    arguments <- c(arguments, "--config", config_path, "--lfc-shrink", as.character(shrink))
    new_out <- file.path(folder, "new_de")
    run_new("run_deseq2.R", c(arguments, "--outdir", new_out), file.path(folder, "new_de.log"))
    run_new("sample_statistics.R", c("--model", file.path(new_out, "deseq2_dataset.rds"), "--outdir", new_out),
            file.path(folder, "new_statistics.log"))
    run_new("plot_deseq2.R", c("--statistics", file.path(new_out, "sample_statistics.rds"), "--outdir", new_out),
            file.path(folder, "new_plots.log"))
    # 按书中规则对完整矩阵过滤，然后全部样本一次拟合；不用生产脚本生成参考模型。
    # 2026-11-10 起 DESeq2 只保留总 counts > 20；原“各样本 > 0”条件已停用。
    # 原写法：retained <- rownames(counts)[rowSums(counts) > 20 & apply(counts, 1L, function(x) all(x > 0))]
    retained <- rownames(counts)[rowSums(counts) > 20]
    reference_samples <- samples
    rownames(reference_samples) <- reference_samples$sample_id
    formula <- as.formula(design)
    for (variable in setdiff(all.vars(formula), continuous)) {
      reference_samples[[variable]] <- factor(reference_samples[[variable]], levels = unique(reference_samples[[variable]]))
    }
    reference_dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts[retained, samples$sample_id, drop = FALSE],
                                                   colData = reference_samples, design = formula)
    reference_dds <- DESeq2::DESeq(reference_dds, quiet = TRUE)
    new_dds <- readRDS(file.path(new_out, "deseq2_dataset.rds"))
    stopifnot(identical(colnames(new_dds), samples$sample_id),
              identical(rownames(new_dds), retained),
              identical(as.character(DESeq2::design(new_dds)), as.character(formula)),
              # 原断言：!any(c("zero", "one_at_ten", "two_at_ten", "first_group_only") %in% retained)
              # 2026-11-10 起只在一组表达的开关型基因 first_group_only 应保留。
              "low" %in% retained, "first_group_only" %in% retained,
              !any(c("zero", "one_at_ten", "two_at_ten") %in% retained))
    near(DESeq2::counts(new_dds), DESeq2::counts(reference_dds), paste(label, "reference counts"))
    near(DESeq2::sizeFactors(new_dds), DESeq2::sizeFactors(reference_dds), paste(label, "reference size factors"))
    near(DESeq2::dispersions(new_dds), DESeq2::dispersions(reference_dds), paste(label, "reference dispersions"))
    normalized <- read_tsv(file.path(new_out, "normalized_counts.tsv"))
    factors <- read_tsv(file.path(new_out, "size_factors.tsv"))
    stopifnot(identical(normalized$gene_id, retained), identical(names(normalized)[-1L], samples$sample_id),
              identical(factors$sample_id, samples$sample_id))
    near(as.matrix(normalized[, samples$sample_id]), DESeq2::counts(reference_dds, normalized = TRUE),
         paste(label, "reference normalized counts"))
    near(factors$size_factor, DESeq2::sizeFactors(reference_dds), paste(label, "size-factor TSV"))
    combined <- read_tsv(file.path(new_out, "de_results.tsv"))
    stopifnot(identical(unique(combined$contrast_id), contrasts$contrast_id),
              nrow(combined) == length(retained) * nrow(contrasts))
    stopifnot(identical(combined$primary, combined$contrast_id %in% primary))
    included <- combined$primary & is.finite(combined$pvalue)
    if (any(included)) {
      near(combined$padj_primary[included], p.adjust(combined$pvalue[included], "BH"), "primary BH")
      stopifnot(identical(combined$is_DEG_primary[included],
                          combined$padj_primary[included] < .05 & abs(combined$log2FoldChange[included]) >= 1.2))
    }
    stopifnot(all(is.na(combined$padj_primary[!included])),
              all(is.na(combined$is_DEG_primary[!combined$primary])))
    for (i in seq_len(nrow(contrasts))) {
      contrast <- contrasts[i, , drop = FALSE]
      actual <- read_tsv(file.path(new_out, "contrasts", paste0(contrast$contrast_id, ".tsv")))
      expected <- as.data.frame(DESeq2::results(reference_dds,
                                contrast = c(contrast$factor, contrast$numerator, contrast$denominator), alpha = .05))
      stopifnot(nrow(actual) == length(retained), setequal(actual$gene_id, retained),
                identical(actual$significant, !is.na(actual$padj) & actual$padj < .05))
      stopifnot(identical(actual$is_DEG, actual$significant & abs(actual$log2FoldChange) >= 1.2),
                identical(actual$regulation, ifelse(is.na(actual$padj), "untested",
                  ifelse(actual$is_DEG, ifelse(actual$log2FoldChange > 0, "up", "down"), "not_DEG"))))
      if (shrink) {
        stopifnot(identical(actual$is_DEG_shrunk, actual$significant & abs(actual$log2FoldChange_shrunk) >= 1.2),
                  any(actual$log2FoldChange != actual$log2FoldChange_shrunk, na.rm = TRUE))
      }
      near(as.matrix(actual[, names(expected)]), as.matrix(expected[actual$gene_id, ]),
           paste(label, contrast$contrast_id, "independent reference results"))
      joined <- combined[combined$contrast_id == contrast$contrast_id, , drop = FALSE]
      stopifnot(identical(joined$gene_id, actual$gene_id),
                all(joined$factor == contrast$factor), all(joined$numerator == contrast$numerator),
                all(joined$denominator == contrast$denominator))
      near(as.matrix(joined[, names(expected)]), as.matrix(actual[, names(expected)]),
           paste(label, contrast$contrast_id, "combined results"))
      verified_contrasts <<- verified_contrasts + 1L
    }
    for (i in seq_len(nrow(contrasts))) {
      j <- which(contrasts$numerator == contrasts$denominator[i] & contrasts$denominator == contrasts$numerator[i])
      if (length(j) == 1L && j > i) {
        forward <- read_tsv(file.path(new_out, "contrasts", paste0(contrasts$contrast_id[i], ".tsv")))
        reverse <- read_tsv(file.path(new_out, "contrasts", paste0(contrasts$contrast_id[j], ".tsv")))
        reverse <- reverse[match(forward$gene_id, reverse$gene_id), , drop = FALSE]
        near(forward$log2FoldChange, -reverse$log2FoldChange, paste(label, "reverse fold change"))
        near(forward$pvalue, reverse$pvalue, paste(label, "reverse p-value"))
        near(forward$padj, reverse$padj, paste(label, "reverse adjusted p-value"))
      }
    }
    scores <- read_tsv(file.path(new_out, "pca_scores.tsv"))
    stopifnot(identical(names(scores), c("sample_id", "PC1", "PC2", "condition")),
              identical(scores$sample_id, samples$sample_id),
              all(is.finite(scores$PC1)), all(is.finite(scores$PC2)))
    for (name in c("pca.pdf", "sample_distances.pdf")) {
      stopifnot(identical(readChar(file.path(new_out, name), 4L, useBytes = TRUE), "%PDF"))
    }
    verified_models <<- verified_models + 1L
    old_norm <- file.path(folder, "reference_tmm")
    new_norm <- file.path(folder, "new_tmm")
    dir.create(old_norm)
    # 参考计算独立采用相同过滤；列顺序对齐生产输入文件，而非样本表。
    # TMM 分支未改，仍按书中原两条件过滤；不能复用上面 DESeq2 的 retained。
    tmm_retained <- rownames(counts)[rowSums(counts) > 20 & apply(counts, 1L, function(x) all(x > 0))]
    tmm_counts <- counts[tmm_retained, rev(samples$sample_id), drop = FALSE]
    reference_dge <- edgeR::calcNormFactors(edgeR::DGEList(tmm_counts), method = "TMM")
    for (metric in c("cpm", "logcpm")) {
      values <- edgeR::cpm(reference_dge, normalized.lib.sizes = TRUE,
                          log = metric == "logcpm", prior.count = 2)
      write_tsv(data.frame(gene_id = rownames(values), values, check.names = FALSE),
                file.path(old_norm, paste0("genes.tmm.", metric, ".tsv")))
    }
    write_tsv(data.frame(sample_id = colnames(reference_dge$counts),
                        library_size = reference_dge$samples$lib.size,
                        normalization_factor = reference_dge$samples$norm.factors,
                        effective_library_size = reference_dge$samples$lib.size * reference_dge$samples$norm.factors),
              file.path(old_norm, "tmm_factors.tsv"))
    run_new("normalize_counts.R", c("--counts", counts_path, "--outdir", new_norm), file.path(folder, "new_tmm.log"))
    for (file in c("genes.tmm.cpm.tsv", "genes.tmm.logcpm.tsv", "tmm_factors.tsv")) {
      compare_tsv(file.path(old_norm, file), file.path(new_norm, file), paste(label, file))
    }
    cat("[PASS] Independent book-method DESeq2 and filtered edgeR TMM references:",
        label, "samples=", nrow(samples), "design=", design, "\n")
  }
  samples <- data.frame(sample_id = sprintf("S%02d", 1:27), read1 = "unused", read2 = "unused",
                        condition = rep(paste0("group", 1:9), each = 3L))
  directions <- expand.grid(numerator = paste0("group", 1:9), denominator = paste0("group", 1:9),
                            stringsAsFactors = FALSE)
  directions <- directions[directions$numerator != directions$denominator, , drop = FALSE]
  contrasts <- data.frame(contrast_id = paste0(directions$numerator, "_vs_", directions$denominator),
                          factor = "condition", numerator = directions$numerator, denominator = directions$denominator)
  stopifnot(nrow(contrasts) == 72L, !anyDuplicated(contrasts$contrast_id))
  fixture("all_27_samples", samples, contrasts, "~ condition", 2026101101)
  samples <- data.frame(sample_id = paste0("B", 1:12), read1 = "unused", read2 = "unused",
                        condition = rep(c("control", "treated", "third"), each = 4L), batch = rep(c("b1", "b2"), 6L))
  contrasts <- data.frame(contrast_id = c("T_vs_C", "X_vs_C"), factor = "condition",
                          numerator = c("treated", "third"), denominator = "control")
  fixture("batch_design", samples, contrasts, "~ batch + condition", 2026101102,
          primary = contrasts$contrast_id)
  samples$age <- rep(c(1.25, 2.5, 1.75, 1), 3L)
  fixture("continuous_design", samples, contrasts, "~ batch + age + condition", 2026101104,
          continuous = "age", primary = "T_vs_C", shrink = TRUE)
  samples <- data.frame(sample_id = paste0("P", 1:8), read1 = "unused", read2 = "unused",
                        condition = rep(c("control", "treated"), each = 4L), subject = rep(paste0("subject", 1:4), 2L))
  contrasts <- data.frame(contrast_id = "T_vs_C", factor = "condition", numerator = "treated", denominator = "control")
  fixture("paired_design", samples, contrasts, "~ subject + condition", 2026101103)
  cat("[PASS] Independent book-method DESeq2 reference:", verified_models, "global models;", verified_contrasts, "contrasts.\n")
  cat("[PASS] Independent filtered edgeR TMM comparison:", compared, "TSV files; maximum absolute numeric difference=", maximum_difference,
      "; all.equal tolerance=1e-12.\n")
}
main()
