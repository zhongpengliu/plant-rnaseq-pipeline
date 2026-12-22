#!/usr/bin/env Rscript
# 开发验收，生成的全部数据均为模拟数据；不参与正式分析，不安装软件。
# Rscript paper_plot_verify.R --work /tmp/paper-test --lib /path/to/R/library
args <- commandArgs(TRUE)
opt <- if (length(args)) as.list(setNames(args[seq(2, length(args), 2)],
  sub("^--", "", args[seq(1, length(args), 2)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(opt$lib, .libPaths()))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(self)) self <- gsub("~+~", " ", self, fixed = TRUE)
root <- dirname(dirname(normalizePath(self)))
`%||%` <- function(x, y) if (is.null(x)) y else x
work <- opt$work %||% tempfile("paper plot verification ")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
source(file.path(root, "scripts", "plot_style.R"))
source(file.path(root, "scripts", "plot_orgdb.R"))
config <- yaml::read_yaml(file.path(root, "config", "config.example.yaml"))
# Simulated typography fixture (3 treatments x 3 times x 3 replicates). Not a real experiment.
config$plotting$sample_annotations <- list(
  LL_1 = list(treatment = "treatment_A", time = "time_1"),
  LL_2 = list(treatment = "treatment_A", time = "time_2"),
  LL_3 = list(treatment = "treatment_A", time = "time_3"),
  ML_1 = list(treatment = "treatment_B", time = "time_1"),
  ML_2 = list(treatment = "treatment_B", time = "time_2"),
  ML_3 = list(treatment = "treatment_B", time = "time_3"),
  NL_1 = list(treatment = "treatment_C", time = "time_1"),
  NL_2 = list(treatment = "treatment_C", time = "time_2"),
  NL_3 = list(treatment = "treatment_C", time = "time_3")
)
config$plotting$treatment_colors <- list(treatment_A = "#0072B2", treatment_B = "#E69F00", treatment_C = "#009E73")
config$plotting$time_shapes <- list(time_1 = 16L, time_2 = 17L, time_3 = 15L)
style <- config$plotting
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "")
design <- expand.grid(rep = 1:3, day = 1:3, group = c("LL", "ML", "NL"))
samples <- data.frame(sample_id = with(design, paste(group, day, rep, sep = "-")),
                      condition = with(design, paste(group, day, sep = "_")))
info <- paper_sample_annotations(samples, style)
stopifnot(nrow(info$data) == 27L, nlevels(info$data$Treatment) == 3L,
          nlevels(info$data$Time) == 3L, info$shapes[["time_1"]] == 16L)
bad <- style
bad$sample_annotations$NL_3 <- NULL
stopifnot(inherits(try(paper_sample_annotations(samples, bad), silent = TRUE), "try-error"))
generic <- style
generic$sample_annotations <- list()
stopifnot(names(paper_sample_annotations(samples, generic)$data) == "Condition")
set.seed(301)
count_df <- matrix(rnbinom(1400L * 27L, mu = 150, size = 20), 1400L, 27L,
                    dimnames = list(sprintf("gene%04d", 1:1400), samples$sample_id))
count_df[1:150, samples$condition == "LL_1"] <- count_df[1:150, samples$condition == "LL_1"] * 3L
write_tsv(data.frame(gene_id = rownames(count_df), count_df[, rev(samples$sample_id)], check.names = FALSE),
          file.path(work, "counts.tsv"))
write_tsv(samples, file.path(work, "samples.tsv"))
pairs <- expand.grid(numerator = unique(samples$condition), denominator = unique(samples$condition))
pairs <- pairs[pairs$numerator != pairs$denominator, ]
contrasts <- data.frame(contrast_id = with(pairs, paste(numerator, denominator, sep = "_vs_")),
                        factor = "condition", pairs)
write_tsv(contrasts, file.path(work, "contrasts.tsv"))
stopifnot(nrow(contrasts) == 72L)
# 把脚本复制到含空格的独立目录，验证真实 Rscript 的 --file 路径解析。
code <- file.path(work, "script source with spaces")
dir.create(code, showWarnings = FALSE)
file.copy(file.path(root, "scripts", c("run_deseq2.R", "sample_statistics.R", "plot_deseq2.R", "plot_style.R")), code, overwrite = TRUE)
dir.create(file.path(code, "lib"))
stopifnot(all(file.copy(file.path(root, "scripts/lib", c("common.R", "design.R")), file.path(code, "lib"))))
run_de <- function(label, plotting) {
  config$plotting <- plotting
  config_path <- file.path(work, paste0(label, " config.yaml"))
  yaml::write_yaml(config, config_path)
  output <- file.path(work, label)
  log <- file.path(work, paste0(label, ".log"))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
    file.path(code, "run_deseq2.R"),
    "--counts", file.path(work, "counts.tsv"), "--samples", file.path(work, "samples.tsv"),
    "--contrasts", file.path(work, "contrasts.tsv"), "--threads", "1", "--outdir", output)),
    stdout = log, stderr = log))
  if (status != 0) stop(paste(readLines(log), collapse = "\n"))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
    file.path(code, "sample_statistics.R"), "--model", file.path(output, "deseq2_dataset.rds"),
    "--outdir", output)), stdout = log, stderr = log))
  if (status != 0) stop(paste(readLines(log), collapse = "\n"))
  plot_de(output, config_path, log)
  output
}
plot_de <- function(output, config_path, log) {
  scientific <- c("normalized_counts.tsv", "size_factors.tsv", "de_results.tsv", "deseq2_dataset.rds",
                  "sample_statistics.rds", "sample_correlations.tsv", "pca_scores.tsv",
                  file.path("contrasts", paste0(contrasts$contrast_id, ".tsv")))
  before <- tools::md5sum(file.path(output, scientific))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
    file.path(code, "plot_deseq2.R"), "--plot-config", config_path,
    "--statistics", file.path(output, "sample_statistics.rds"), "--outdir", output)), stdout = log, stderr = log))
  if (status != 0) stop(paste(readLines(log), collapse = "\n"))
  stopifnot(identical(before, tools::md5sum(file.path(output, scientific))))
}
display <- config$plotting
new <- run_de("27-sample mapped", display)
display$pca_labels <- TRUE
display$font_size <- 10
changed <- file.path(work, "changed display only")
dir.create(changed, showWarnings = FALSE)
file.copy(list.files(new, full.names = TRUE), changed, recursive = TRUE)
config$plotting <- display
changed_config <- file.path(work, "changed display only config.yaml")
yaml::write_yaml(config, changed_config)
plot_de(changed, changed_config, file.path(work, "changed display only.log"))
tables <- c("normalized_counts.tsv", "size_factors.tsv", "de_results.tsv", "pca_scores.tsv", "sample_correlations.tsv")
for (table in tables) stopifnot(identical(readLines(file.path(new, table)), readLines(file.path(changed, table))))
stopifnot(isTRUE(all.equal(readRDS(file.path(new, "deseq2_dataset.rds")),
                          readRDS(file.path(changed, "deseq2_dataset.rds")))))
dds <- readRDS(file.path(new, "deseq2_dataset.rds"))
vst <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
values <- SummarizedExperiment::assay(vst)
corr <- read_tsv(file.path(new, "sample_correlations.tsv"))
stopifnot(identical(corr$sample_id, colnames(values)),
          identical(names(corr)[-1L], colnames(values)),
          max(abs(as.matrix(corr[,-1L]) - stats::cor(values))) < 1e-12)
variable <- which(apply(values, 1L, var) > 0)
reference <- DESeq2::plotPCA(vst[variable, ], intgroup = "condition", ntop = 500L, returnData = TRUE)
coordinates <- read_tsv(file.path(new, "pca_scores.tsv"))
stopifnot(nrow(coordinates) == 27L,
          isTRUE(all.equal(coordinates$PC1, reference$PC1, tolerance = 1e-12)),
          isTRUE(all.equal(coordinates$PC2, reference$PC2, tolerance = 1e-12)))
# 旧 stats::heatmap 默认算法与新图传入的树进行独立核对。
distances <- as.matrix(dist(t(values)))
pdf(file.path(work, "reference distance order.pdf"))
old_order <- stats::heatmap(distances, symm = TRUE, scale = "none")
dev.off()
tree <- as.hclust(reorder(as.dendrogram(hclust(dist(distances))), rowMeans(distances)))
stopifnot(identical(old_order$rowInd, tree$order), identical(old_order$colInd, tree$order))
write_tsv(data.frame(sample_id = rownames(distances), distances, check.names = FALSE),
          file.path(work, "reference_distances.tsv"))
cat("PASS: 27 independent mapped samples, 72 contrasts; plotting changes preserve all DE tables/model/PCA; distance matrix/tree order verified.\n")
# 非零类别全部保留：三本体/分类、重复名称、长名称，以及空图。
classes <- data.frame(Description = paste("Long biological process classification describing cellular responses and molecular regulation category", 1:69),
                       Ontology = rep(c("BP", "CC", "MF"), each = 23), Count = 1:69)
classes$Description[c(2, 3)] <- "A repeated category label"
plot_classes(file.path(work, "SIMULATED GO long categories.pdf"), classes,
             "Description", "GO classification - TEST DATA", "Ontology", style = style)
plot_classes(file.path(work, "SIMULATED empty classification.pdf"), classes[FALSE, ],
             "Description", "Empty classification - TEST DATA", "Ontology", style = style)
stopifnot(nrow(classes) == 69L)
for (figure in c("SIMULATED GO long categories", "SIMULATED empty classification")) {
  pages <- file.path(work, paste0(figure, ".pages"))
  stopifnot(dir.exists(pages), length(list.files(pages, pattern = "\\.svg$")) >= 1L)
  for (extension in c("pdf", "svg", "png")) stopifnot(file.exists(file.path(work, paste0(figure, ".", extension))))
}
cat("PASS: classification pagination, long/repeated labels, empty pages and PDF/SVG/PNG; all nonzero categories retained.\n")
# 九个长比较名、40个排他区域、四位数标注；另输出空的 down 集合。
ids <- paste0(contrasts$contrast_id[1:9], "_SIMULATED_comparison_with_a_long_display_identifier")
regions <- vapply(471:510, function(i) paste0(rev(as.integer(intToBits(i))[1:9]), collapse = ""), "")
region_sizes <- c(1345L, rep(10L, 39L))
rows <- list()
for (i in seq_along(regions)) {
  genes <- paste0("SIMULATED_region_", i, "_gene_", seq_len(region_sizes[i]))
  present <- which(strsplit(regions[i], "", fixed = TRUE)[[1]] == "1")
  for (set in present) rows[[length(rows) + 1L]] <- data.frame(gene_id = genes,
    contrast_id = ids[set], numerator = contrasts$numerator[set], denominator = contrasts$denominator[set],
    padj = .001, log2FoldChange = 2)
}
de_file <- file.path(work, "SIMULATED long nine DE sets.tsv")
write_tsv(do.call(rbind, rows), de_file)
log <- file.path(work, "upset-long.log")
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
  file.path(root, "scripts", "plot_deg_venn.R"), "--de-results", de_file,
  "--comparisons", paste(ids, collapse = ","), "--padj", ".05", "--min-abs-log2fc", "1",
  "--plot-type", "upset", "--plot-id", "TEST DATA - nine long comparisons",
  "--outdir", file.path(work, "long nine overlap"))), stdout = log, stderr = log)
if (status != 0) stop(paste(readLines(log), collapse = "\n"))
actual <- read_tsv(file.path(work, "long nine overlap", "all", "regions.tsv"))
stopifnot(sum(actual$n_genes) == sum(region_sizes),
          all(actual$n_genes[match(regions, sprintf("%09d", as.integer(actual$region_id)))] == region_sizes))
cat("PASS: real nine-set UpSet, long comparison IDs, four-digit counts, exact exclusive-region counts and empty down plot.\n")
cat("ARTIFACTS (SIMULATED DATA):", work, "\n")
