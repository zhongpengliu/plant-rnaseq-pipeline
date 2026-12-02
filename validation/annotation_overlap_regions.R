#!/usr/bin/env Rscript
# 开发验收：真实绘图与明确的交集名单；不参与正式流程。
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
template <- dirname(dirname(script_path))
script <- file.path(template, "scripts", "plot_deg_venn.R")
baseline <- Sys.getenv("RNASEQ_BASELINE", file.path(dirname(template), "rnaseq_template"))
old_script <- file.path(baseline, "modules", "09_deg_overlap", "plot_deg_venn.R")
work <- tempfile("singlefile-overlap-", tmpdir = "/tmp")
dir.create(work)
ids <- c("LL_1_vs_NL_1", "LL_2_vs_NL_2", "LL_3_vs_NL_3")
genes <- c("g111", "g110", "g101", "g011", "g100", "g010", "g001", "padj_boundary", "small_fc", "na_padj", "na_fc", "zero_fc")
lfc <- rbind(c(2, 2, 2), c(1, -1, 0), c(-1, 0, -2), c(0, 1, 1), c(1, 0, 0), c(0, -1, 0), c(0, 0, -1),
             c(2, 2, 2), c(.9999, .9999, .9999), c(2, 2, 2), c(NA, NA, NA), c(0, 0, 0))
fixture <- do.call(rbind, lapply(seq_along(ids), function(i) data.frame(
  gene_id = genes, contrast_id = ids[i], numerator = paste0("LL_", i), denominator = paste0("NL_", i),
  padj = c(rep(.01, 7), .05, .01, NA, .01, .01), log2FoldChange = lfc[, i], significant = FALSE)))
read_tsv <- function(path) read.delim(path, check.names = FALSE, colClasses = "character", na.strings = character())
run_fixture <- function(name, data = fixture, comparisons = ids, chart = "venn", implementation = "new") {
  folder <- file.path(work, paste(name, implementation, sep = "_"))
  dir.create(folder, showWarnings = FALSE)
  input <- file.path(work, paste0(name, ".input.tsv"))
  write.table(data, input, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  command <- c(if (implementation == "new") script else old_script, "--de-results", input,
    "--comparisons", paste(comparisons, collapse = ","), "--padj", "0.05", "--min-abs-log2fc", "1", "--plot-id", name,
    "--plot-type", chart, "--outdir", folder)
  log <- file.path(work, paste0(name, "_", implementation, ".log"))
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(command), stdout = log, stderr = log)
  if (status != 0L) stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
  if (implementation == "new") stopifnot(!file.exists(file.path(folder, "report.json")))
  for (mode in c("all", "up", "down")) {
    destination <- file.path(folder, mode)
    regions <- read_tsv(file.path(destination, "regions.tsv"))
    membership <- read_tsv(file.path(destination, "membership.tsv"))
    stopifnot(nrow(regions) == 2^length(comparisons) - 1L, sum(as.integer(regions$n_genes)) == nrow(membership),
      identical(names(membership), c("gene_id", comparisons, "region_id")),
      identical(names(regions), c("region_id", "sets", "excluded_sets", "n_genes", "gene_file", "named_gene_file")))
    for (i in seq_len(nrow(regions))) if (as.integer(regions$n_genes[i])) {
      stopifnot(identical(readLines(file.path(destination, regions$gene_file[i])),
                          readLines(file.path(destination, regions$named_gene_file[i]))))
    }
    for (extension in c("pdf", "png")) stopifnot(file.info(file.path(destination, paste0(chart, ".", extension)))$size > 1000)
  }
  folder
}
assert_parity <- function(name, data = fixture, comparisons = ids, chart = "venn") {
  result <- run_fixture(name, data, comparisons, chart)
  if (file.exists(old_script)) {
    reference <- run_fixture(name, data, comparisons, chart, "old")
    tables <- list.files(result, pattern = "\\.tsv$", recursive = TRUE)
    for (table in tables) stopifnot(identical(readLines(file.path(result, table)), readLines(file.path(reference, table))))
  }
  result
}
known <- assert_parity("known3")
membership <- read_tsv(file.path(known, "all", "membership.tsv"))
stopifnot(setequal(membership$gene_id, genes[1:7]),
  identical(membership$region_id[match(genes[1:7], membership$gene_id)], substring(genes[1:7], 2)),
  identical(read_tsv(file.path(known, "all", "regions", "111.tsv"))$gene_id, "g111"),
  setequal(read_tsv(file.path(known, "up", "regions", "100.tsv"))$gene_id, c("g110", "g100")),
  setequal(read_tsv(file.path(known, "down", "regions", "010.tsv"))$gene_id, c("g110", "g010")))
regions <- read_tsv(file.path(known, "all", "regions.tsv"))
stopifnot(regions$named_gene_file[regions$region_id == "011"] == "regions_named/only_LL_2_vs_NL_2_AND_LL_3_vs_NL_3.tsv")
assert_parity("known2", fixture[fixture$contrast_id %in% ids[1:2], ], ids[1:2])
fourth <- fixture[fixture$contrast_id == ids[1], ]
fourth$contrast_id <- "LL_4_vs_NL_4"
fourth$numerator <- "LL_4"
fourth$denominator <- "NL_4"
assert_parity("known4", rbind(fixture, fourth), c(ids, fourth$contrast_id[1]))
reverse <- fixture
reverse$contrast_id <- sub("LL_(.)_vs_NL_(.)", "NL_\\2_vs_LL_\\1", reverse$contrast_id)
reverse$numerator <- fixture$denominator
reverse$denominator <- fixture$numerator
reverse$log2FoldChange <- -fixture$log2FoldChange
reversed <- run_fixture("reverse", reverse, unique(reverse$contrast_id))
for (mode in c("all", "up", "down")) {
  corresponding <- switch(mode, all = "all", up = "down", down = "up")
  actual <- read_tsv(file.path(reversed, mode, "membership.tsv"))
  expected <- read_tsv(file.path(known, corresponding, "membership.tsv"))
  stopifnot(identical(actual$gene_id, expected$gene_id), identical(actual$region_id, expected$region_id))
}
# 九集合的每一个非零掩码都有一个基因：共511个独占区域，图片只显示最多40个。
nine_ids <- paste0("comparison_", seq_len(9))
masks <- vapply(seq_len(511), function(i) paste0(rev(as.integer(intToBits(i))[seq_len(9)]), collapse = ""), "")
nine <- do.call(rbind, lapply(seq_along(nine_ids), function(i) data.frame(
  gene_id = paste0("mask_", masks), contrast_id = nine_ids[i], numerator = paste0("T", i), denominator = paste0("C", i),
  padj = .01, log2FoldChange = ifelse(substring(masks, i, i) == "1", 2, 0))))
nine_result <- assert_parity("nine_sets", nine, nine_ids, "upset")
stopifnot(nrow(read_tsv(file.path(nine_result, "all", "regions.tsv"))) == 511L,
  length(list.files(file.path(nine_result, "all", "regions"), pattern = "\\.tsv$")) == 511L,
  all(read_tsv(file.path(nine_result, "all", "regions.tsv"))$n_genes == "1"),
  identical(read_tsv(file.path(nine_result, "all", "regions", "111111111.tsv"))$gene_id, "mask_111111111"))
empty <- fixture
empty$log2FoldChange <- 0
empty_result <- run_fixture("empty", empty)
stopifnot(nrow(read_tsv(file.path(empty_result, "all", "membership.tsv"))) == 0L)
# 直接重跑仅清理旧区域文件，并保留用户的额外笔记。
notes <- file.path(known, "all", "regions_named", "notes.tsv")
writeLines("user notes", notes)
run_fixture("known3", empty)
stopifnot(file.exists(notes), length(list.files(file.path(known, "all", "regions"), pattern = "\\.tsv$")) == 0L)
# 纯数字但含前导零的 gene_id 不应被转换成整数。
leading <- fixture
leading$gene_id <- sprintf("%03d", match(leading$gene_id, genes))
leading_result <- run_fixture("leading_zero_ids", leading)
stopifnot(all(nchar(read_tsv(file.path(leading_result, "all", "membership.tsv"))$gene_id) == 3L))
cat("[PASS] Real 2/3/4-set Venn and 9-set UpSet; 511 regions and aliases, boundaries/NA, reverse up/down, empty output, rerun cleanup and gene_id preservation.\n")
if (file.exists(old_script)) cat("[PASS] All intersection TSVs match the previous template in 2/3/4/9-set fixtures.\n")
cat("[ARTIFACTS]", work, "\n")
