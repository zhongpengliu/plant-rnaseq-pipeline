#!/usr/bin/env Rscript
# 独立科学验证：Rscript quant_de_verify.R [--lib EXISTING_R_LIBRARY]；不安装软件。
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args)) .libPaths(c(args[2L], .libPaths()))
  self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  scripts <- file.path(dirname(dirname(normalizePath(self))), "scripts")
  names <- c("expression_matrices.R", "normalize_counts.R", "run_deseq2.R", "sample_statistics.R", "plot_deseq2.R")
  for (name in names) parse(file = file.path(scripts, name))
  cat("[PASS] Five R scripts parse.\n")
  work <- tempfile("rnaseq-quant-de-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  child_env <- paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))
  write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  run <- function(script, options, success = TRUE) {
    log <- tempfile(tmpdir = work)
    status <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(file.path(scripts, script)),
                                                  shQuote(options)), stdout = log, stderr = log, env = child_env))
    output <- paste(readLines(log, warn = FALSE), collapse = "\n")
    if ((status == 0L) != success) stop(script, " unexpected exit status:\n", output)
    output
  }
  available <- function(packages) {
    missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
    if (length(missing)) cat("[SKIP] Missing real R packages:", paste(missing, collapse = ", "), "\n")
    !length(missing)
  }
  near <- function(actual, expected, tolerance = 1e-8) {
    stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance, check.attributes = FALSE)))
  }

  # 执行生产代码的输入适配部分，不模拟任何科学包；无 Bioconductor 也可运行。
  adapter_counts <- file.path(work, "adapter_counts.tsv")
  adapter_samples <- file.path(work, "adapter_samples.tsv")
  adapter_contrasts <- file.path(work, "adapter_contrasts.tsv")
  adapter_ids <- c("001", "two", "low", "zero", "sum20_positive", "sum21_positive", "sum21_with_zero")
  write_tsv(data.frame(gene_id = adapter_ids,
                       S1 = c(11, 10, 3, 0, 7, 7, 11),
                       S4 = c(0,0,1,0,0,0,0), S5 = c(0,0,1,0,0,0,0), S6 = c(0,0,1,0,0,0,0),
                       S3 = c(2, 0, 3, 0, 6, 7, 0),
                       S2 = c(10.5, 10, 3, 0, 7, 7, 10)), adapter_counts)
  write_tsv(data.frame(sample_id = c("S2", "S1", "S3", "S5", "S4", "S6"),
                       condition = rep(c("treated", "control", "third"), 2)), adapter_samples)
  write_tsv(data.frame(contrast_id = "T_vs_C", factor = "condition",
                       numerator = "treated", denominator = "control"), adapter_contrasts)
  prepare <- function(script, options, before_name) {
    scope <- new.env(parent = globalenv())
    # 生产脚本用 commandArgs(FALSE) 的 --file= 定位 lib/common.R；模拟时一并提供，否则路径为 NA。
    script_path <- file.path(scripts, script)
    scope$commandArgs <- function(trailingOnly = FALSE) {
      if (trailingOnly) options else c("R", paste0("--file=", script_path), "--args", options)
    }
    for (expression in parse(file = file.path(scripts, script))) {
      if (is.call(expression) && identical(expression[[1L]], as.name("library"))) next
      if (is.call(expression) && identical(expression[[1L]], as.name("<-")) &&
          identical(expression[[2L]], as.name(before_name))) break
      eval(expression, scope)
    }
    scope
  }
  de_input <- prepare("run_deseq2.R", c("--counts", adapter_counts, "--samples", adapter_samples,
                         "--contrasts", adapter_contrasts, "--outdir", file.path(work, "adapter_de")), "deseq2.obj")
  stopifnot(identical(colnames(de_input$count_df), c("S2", "S1", "S3", "S5", "S4", "S6")),
            identical(rownames(de_input$count_df), adapter_ids),
            # 2026-11-10 起 DESeq2 只要求总 counts > 20；sum21_with_zero 含零也保留（原期望不含它）。
            identical(rownames(de_input$count_df.filter), c("001", "sum21_positive", "sum21_with_zero")),
            identical(colnames(de_input$count_df.filter), c("S2", "S1", "S3", "S5", "S4", "S6")),
            identical(levels(de_input$sample_df$condition), c("treated", "control", "third")),
            de_input$count_df["001", "S2"] == 10.5)
  # 27 个正整数的总和至少为 27；单独验证每样本仅 1 count 也符合书中规则。
  ids27 <- sprintf("S%02d", 1:27)
  counts27 <- matrix(1, 2L, 27L, dimnames = list(c("all_one", "one_zero"), ids27))
  counts27["one_zero", 27L] <- 0
  write_tsv(data.frame(gene_id = rownames(counts27), counts27[, rev(ids27)], check.names = FALSE), adapter_counts)
  write_tsv(data.frame(sample_id = ids27, condition = rep(c("control", "treated", "third"), each = 9L)), adapter_samples)
  de_input27 <- prepare("run_deseq2.R", c("--counts", adapter_counts, "--samples", adapter_samples,
                           "--contrasts", adapter_contrasts, "--outdir", file.path(work, "adapter_de27")), "deseq2.obj")
  stopifnot(identical(colnames(de_input27$count_df.filter), ids27),
            # 原期望只保留 all_one；停用“各样本 > 0”后 one_zero（总和 26）也保留。
            identical(rownames(de_input27$count_df.filter), c("all_one", "one_zero")))
  write_tsv(data.frame(gene_id = adapter_ids,
                       S1 = c(11, 10, 3, 0, 7, 7, 11),
                       S3 = c(2, 0, 3, 0, 6, 7, 0),
                       S2 = c(10.5, 10, 3, 0, 7, 7, 10)), adapter_counts)
  tmm_input <- prepare("normalize_counts.R", c("--counts", adapter_counts, "--outdir", work), "dge")
  stopifnot(identical(colnames(tmm_input$counts), c("S1", "S3", "S2")),
            identical(rownames(tmm_input$counts), c("001", "sum21_positive")),
            tmm_input$counts["001", "S2"] == 10.5)
  cat("[PASS] Actual production adapters: gene IDs, sample reordering, DESeq2 total>20 filter keeps zeros (TMM still drops them), 27-sample counts, factor order, no fractional truncation.\n")
  plot_scope <- new.env(parent = globalenv())
  source(file.path(scripts, "plot_style.R"), local = plot_scope)
  source(file.path(scripts, "lib", "common.R"), local = plot_scope)
  for (script in c("sample_statistics.R", "plot_deseq2.R")) {
    for (expression in parse(file = file.path(scripts, script))) {
      if (is.call(expression) && identical(expression[[1L]], as.name("<-")) && is.symbol(expression[[2L]]) &&
          as.character(expression[[2L]]) %in% c("sample_statistics", "write_sample_statistics", "plot_samples"))
        eval(expression, plot_scope)
    }
  }
  plot_scope$varianceStabilizingTransformation <- function(...) stop("validation injected VST failure")
  fallback <- file.path(work, "optional_plots")
  dir.create(fallback)
  data <- plot_scope$sample_statistics(NULL, NULL)
  plot_scope$write_sample_statistics(data, fallback)
  stopifnot(grepl("validation injected VST failure", data$reason, fixed=TRUE))
  plot_scope$plot_samples(readRDS(file.path(fallback, "sample_statistics.rds")), fallback,
                          plot_scope$read_plot_settings(NULL))
  stopifnot(nrow(read_tsv(file.path(fallback, "sample_correlations.tsv"))) == 0L)
  scores <- read_tsv(file.path(fallback, "pca_scores.tsv"))
  stopifnot(nrow(scores) == 0L, identical(names(scores), c("sample_id", "PC1", "PC2", "condition")))
  for (name in c("pca.pdf", "sample_distances.pdf", "sample_correlations.pdf")) {
    stopifnot(identical(readChar(file.path(fallback, name), 4L, useBytes = TRUE), "%PDF"))
  }
  cat("[PASS] Optional plotting: injected VST failure returns explanatory PDFs and header-only PCA scores.\n")

  if (available("edgeR")) {
    base <- c(100:339, 100:109, 0, 0)
    ids <- c("C1", "C2", "T1", "T2")
    counts <- vapply(seq_along(ids), function(i) {
      effects <- rep(1, length(base))
      if (i > 2L) effects[241:250] <- 30
      base * c(1, 2, 1, 2)[i] * effects
    }, numeric(length(base)))
    dimnames(counts) <- list(sprintf("gene%04d", seq_along(base)), ids)
    count_path <- file.path(work, "tmm_counts.tsv")
    write_tsv(data.frame(gene_id = rownames(counts), counts, check.names = FALSE), count_path)
    outdir <- file.path(work, "tmm")
    run("normalize_counts.R", c("--counts", count_path, "--outdir", outdir))
    factors <- read_tsv(file.path(outdir, "tmm_factors.tsv"))
    cpm <- read_tsv(file.path(outdir, "genes.tmm.cpm.tsv"))
    logcpm <- read_tsv(file.path(outdir, "genes.tmm.logcpm.tsv"))
    retained <- rowSums(counts) > 20 & apply(counts, 1L, function(x) all(x > 0))
    counts <- counts[retained, , drop = FALSE]
    stopifnot(identical(cpm$gene_id, rownames(counts)), identical(names(cpm)[-1L], ids),
              identical(factors$sample_id, ids), abs(prod(factors$normalization_factor) - 1) < 1e-8)
    expected_cpm <- sweep(counts, 2L, factors$effective_library_size, "/") * 1e6
    near(as.matrix(cpm[, -1L]), expected_cpm)
    near(factors$effective_library_size, colSums(counts) * factors$normalization_factor)
    near(cpm[1:240, "T1"] / cpm[1:240, "C1"], rep(1, 240))
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
    near(as.matrix(logcpm[, -1L]), edgeR::cpm(dge, log = TRUE, normalized.lib.sizes = TRUE, prior.count = 2))
    stopifnot(nrow(cpm) == 250L, all(is.finite(as.matrix(logcpm[, -1L]))))
    cat("[PASS] Counts-TMM: book filter removes zeros, composition correction, factor convention, prior.count=2.\n")
  }

  if (available(c("DESeq2", "BiocParallel", "SummarizedExperiment"))) {
    set.seed(20261011)
    samples <- data.frame(sample_id = paste0(rep(c("C", "T", "X"), each = 3L), 1:3),
                          read1 = "unused", read2 = "unused",
                          condition = rep(c("control", "treated", "third"), each = 3L),
                          batch = rep(c("b1", "b2", "b1"), 3L))
    expression <- exp(runif(1400, log(60), log(1600)))
    counts <- vapply(seq_len(nrow(samples)), function(i) {
      effect <- rep(1, length(expression))
      if (samples$condition[i] == "treated") { effect[1:140] <- 4; effect[141:280] <- .25 }
      if (samples$condition[i] == "third") effect[281:400] <- 2
      rnbinom(length(expression), mu = expression * effect * rep(c(.85, 1.1, 1.15), 3L)[i],
              size = 1 / (.03 + 20 / expression))
    }, numeric(length(expression)))
    dimnames(counts) <- list(sprintf("gene%04d", seq_len(nrow(counts))), samples$sample_id)
    special <- matrix(0, 4L, ncol(counts), dimnames = list(c("zero", "low", "one_at_ten", "two_at_ten"), colnames(counts)))
    special["low", ] <- 3
    special["one_at_ten", 1L] <- 10
    special["two_at_ten", c(1L, 4L)] <- 10
    counts <- rbind(counts, special)
    contrasts <- data.frame(contrast_id = c("T_vs_C", "C_vs_T", "X_vs_C"), factor = "condition",
                            numerator = c("treated", "control", "third"), denominator = c("control", "treated", "control"))
    count_path <- file.path(work, "de_counts.tsv")
    sample_path <- file.path(work, "samples.tsv")
    contrast_path <- file.path(work, "contrasts.tsv")
    write_counts <- function(x) write_tsv(data.frame(gene_id = rownames(x), x[, rev(samples$sample_id)], check.names = FALSE), count_path)
    write_counts(counts)
    write_tsv(samples, sample_path)
    write_tsv(contrasts, contrast_path)
    outdir <- file.path(work, "de")
    options <- c("--counts", count_path, "--samples", sample_path, "--contrasts", contrast_path,
                  "--design", "~ batch + condition", "--outdir", outdir, "--alpha", ".05",
                  "--threads", "1")
    run("run_deseq2.R", options)
    run("sample_statistics.R", c("--model", file.path(outdir, "deseq2_dataset.rds"), "--outdir", outdir))
    run("plot_deseq2.R", c("--statistics", file.path(outdir, "sample_statistics.rds"), "--outdir", outdir))
    dds <- readRDS(file.path(outdir, "deseq2_dataset.rds"))
    # 2026-11-10 起 DESeq2 只保留总 counts > 20；原“各样本 > 0”条件已停用（TMM 分支不变）。
    # 原断言：retained <- rownames(counts)[rowSums(counts) > 20 & apply(counts, 1L, function(x) all(x > 0))]
    retained <- rownames(counts)[rowSums(counts) > 20]
    stopifnot(identical(colnames(dds), samples$sample_id), identical(rownames(dds), retained),
              identical(as.character(DESeq2::design(dds)), as.character(~ batch + condition)),
              "low" %in% retained, !any(c("zero", "one_at_ten", "two_at_ten") %in% retained))
    near(DESeq2::counts(dds), counts[retained, samples$sample_id])
    # 独立执行书中的直接 DESeq 流程，作为采用新过滤后的科学基线。
    reference_samples <- samples
    rownames(reference_samples) <- reference_samples$sample_id
    for (variable in c("batch", "condition")) {
      reference_samples[[variable]] <- factor(reference_samples[[variable]], levels = unique(reference_samples[[variable]]))
    }
    reference_dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts[retained, samples$sample_id, drop = FALSE],
                                                   colData = reference_samples, design = ~ batch + condition)
    reference_dds <- DESeq2::DESeq(reference_dds, quiet = TRUE)
    near(DESeq2::sizeFactors(dds), DESeq2::sizeFactors(reference_dds))
    near(DESeq2::dispersions(dds), DESeq2::dispersions(reference_dds))
    normalized <- read_tsv(file.path(outdir, "normalized_counts.tsv"))
    stopifnot(identical(normalized$gene_id, retained))
    near(as.matrix(normalized[, samples$sample_id]), DESeq2::counts(reference_dds, normalized = TRUE))
    combined <- read_tsv(file.path(outdir, "de_results.tsv"))
    stopifnot(setequal(unique(combined$contrast_id), contrasts$contrast_id),
              nrow(combined) == length(retained) * nrow(contrasts))
    for (i in seq_len(nrow(contrasts))) {
      contrast <- contrasts[i, , drop = FALSE]
      actual <- read_tsv(file.path(outdir, "contrasts", paste0(contrast$contrast_id, ".tsv")))
      expected <- as.data.frame(DESeq2::results(reference_dds,
                                contrast = c(contrast$factor, contrast$numerator, contrast$denominator), alpha = .05))
      stopifnot(setequal(actual$gene_id, retained),
                identical(actual$significant, !is.na(actual$padj) & actual$padj < .05))
      near(as.matrix(actual[, names(expected)]), as.matrix(expected[actual$gene_id, ]))
    }
    forward <- read_tsv(file.path(outdir, "contrasts", "T_vs_C.tsv"))
    reverse <- read_tsv(file.path(outdir, "contrasts", "C_vs_T.tsv"))
    reverse <- reverse[match(forward$gene_id, reverse$gene_id), ]
    near(forward$log2FoldChange, -reverse$log2FoldChange)
    stopifnot(median(forward$log2FoldChange[forward$gene_id %in% rownames(counts)[1:140]], na.rm = TRUE) > 1,
              median(forward$log2FoldChange[forward$gene_id %in% rownames(counts)[141:280]], na.rm = TRUE) < -1)
    scores <- read_tsv(file.path(outdir, "pca_scores.tsv"))
    stopifnot(identical(scores$sample_id, samples$sample_id))
    for (name in c("pca.pdf", "sample_distances.pdf", "sample_correlations.pdf")) {
      stopifnot(identical(readChar(file.path(outdir, name), 4L, useBytes = TRUE), "%PDF"))
    }
    counts[retained[1L], 1L] <- counts[retained[1L], 1L] + .5
    write_counts(counts)
    error <- run("run_deseq2.R", options, success = FALSE)
    stopifnot(grepl("integer", error, ignore.case = TRUE))
    cat("[PASS] DESeq2: nine reordered samples, DESeq2 total>20 filter, independent direct-DESeq reference, batch design, all model contrasts, effects, PDFs, native fractional-count rejection.\n")
  }
}
main()
