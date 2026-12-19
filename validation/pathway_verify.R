#!/usr/bin/env Rscript
# Synthetic scientific fixture; uses real DESeq2/AnnotationForge, no mock scientific methods.
# Rscript validation/pathway_verify.R --lib /path/to/R/library --work '/tmp/pathway scientific with spaces'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) %% 2L) stop("Use paired --lib PATH --work PATH options.")
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)], sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(normalizePath(opt$lib), .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(AnnotationForge))
suppressPackageStartupMessages(library(AnnotationDbi))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script <- file.path(dirname(dirname(normalizePath(self))), "scripts", "prepare_pathways.R")
work <- if (is.null(opt$work)) tempfile("pathway scientific ") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
read_tsv <- function(path) read.delim(path, check.names = FALSE, quote = "", comment.char = "", colClasses = "character")
near <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-10, check.attributes = FALSE)))
cat("SYNTHETIC scientific validation; not a full Linux/server acceptance.\n", R.version.string,
    "\nDESeq2 ", as.character(packageVersion("DESeq2")), "; AnnotationForge ",
    as.character(packageVersion("AnnotationForge")), "\nFixture: ", work, "\n", sep = "")

# Fit once across 27 independent samples and nine conditions; retain original interleaved order.
set.seed(20261025)
ids <- c("001", sprintf("G%04d", 2:1200))
samples <- data.frame(sample_id = sprintf("S%02d", 1:27),
  condition = factor(rep(paste0("C", 1:9), 3L), levels = paste0("C", 1:9)),
  batch = rep(paste0("B", 1:3), each = 9L))
base <- exp(runif(length(ids), log(100), log(1800)))
counts <- vapply(seq_len(nrow(samples)), function(i) {
  effect <- rep(1, length(ids))
  if (samples$condition[i] == "C2") {effect[1:80] <- 5; effect[81:160] <- .2}
  rnbinom(length(ids), mu = base * effect, size = 20)
}, numeric(length(ids)))
dimnames(counts) <- list(ids, samples$sample_id)
rownames(samples) <- samples$sample_id
dds <- DESeq2::DESeqDataSetFromMatrix(counts, samples, ~ batch + condition)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
saveRDS(dds, file.path(work, "model.rds"))
model_hash <- tools::md5sum(file.path(work, "model.rds"))
write_tsv(data.frame(gene_id = ids, counts, check.names = FALSE), file.path(work, "counts.tsv"))
write_tsv(samples, file.path(work, "samples.tsv"))
contrasts <- data.frame(contrast_id = c("C2_vs_C1", "C1_vs_C2"), factor = "condition",
  numerator = c("C2", "C1"), denominator = c("C1", "C2"))
write_tsv(contrasts, file.path(work, "contrasts.tsv"))
de <- data.frame(gene_id = ids, as.data.frame(DESeq2::results(dds, contrast = c("condition", "C2", "C1"))))
write_tsv(de, file.path(work, "de.actual.tsv"))
reverse <- data.frame(gene_id = ids, as.data.frame(DESeq2::results(dds, contrast = c("condition", "C1", "C2"))))
near(de$log2FoldChange, -reverse$log2FoldChange)
write_tsv(reverse, file.path(work, "de.reverse.tsv"))
# Explicit boundary values supplement real fitted-model DE; this is labelled synthetic.
de$log2FoldChange[1:13] <- c(2, -3, 3, -3, 1, -1, .999, 2, NA, Inf, 0, 4, -4)
de$padj[1:13] <- c(.001, .001, .8, .001, .049, .049, .001, .05, .001, .001, .001, NA, .9)
write_tsv(de, file.path(work, "de.tsv"))
gene_info <- data.frame(GID = ids, SYMBOL = c("shared", "shared", ids[-(1:2)]), GENENAME = paste("synthetic", ids))
ko <- data.frame(GID = ids[c(1, 1, 2, 3, 4, 5:13)],
  KO = c("K00844", "K00844", "K00844", "K00844", "K00844", sprintf("K%05d", 2:10)))
# One gene -> multiple KOs; duplicated KO rows must be deduplicated.
ko <- rbind(ko, data.frame(GID = ids[1], KO = "K12407"))
build_db <- function(label, include_ko = TRUE) {
  stage <- tempfile("pathway-orgdb-"); dir.create(stage)
  tables <- list(gene_info = gene_info)
  if (include_ko) tables$ko <- unique(ko) # AnnotationForge rejects duplicate DB rows.
  package <- do.call(AnnotationForge::makeOrgPackage, c(tables, list(version = "0.1",
    maintainer = "Fixture <fixture@example.org>", author = "Synthetic fixture", outputDir = stage,
    tax_id = "39947", genus = "Oryza", species = "sativa", verbose = FALSE, goTable = NULL)))
  destination <- file.path(work, label, "R_Library", basename(package), "extdata")
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  existing <- list.files(destination, pattern = "\\.sqlite$", full.names = TRUE)
  if (length(existing)) Sys.chmod(existing, "0644")
  stopifnot(all(file.copy(list.files(package, pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE), destination, overwrite = TRUE)))
  dirname(dirname(destination))
}
library_dir <- build_db("orgdb")
no_ko_dir <- build_db("orgdb-no-ko", FALSE)
mapping <- rbind(data.frame(GID = ids[1:20], Pathway = "ko00010"),
  data.frame(GID = ids[1:20], Pathway = "map00010"),
  data.frame(GID = ids[21:30], Pathway = "00020"),
  data.frame(GID = ids[31:40], Pathway = "ko00030"))
write_tsv(mapping, file.path(work, "kegg_pathways.tsv"))
dictionary <- data.frame(Pathway = c("ko00010", "ko00020", "ko00030"),
  Pathway_Name = c("Synthetic glycolysis", "Synthetic second", "Synthetic third"))
write_tsv(dictionary, file.path(work, "dictionary.tsv"))
enriched <- data.frame(ID = c("map00020", "ko00010", "00030", "ko00010"),
  Description = "synthetic", pvalue = c(.0003, .0001, .0001, .0005), p.adjust = c(.002, .001, .001, .003))
write_tsv(enriched, file.path(work, "significant.tsv"))
write_tsv(enriched[FALSE, ], file.path(work, "empty-significant.tsv"))
defaults <- c("--model" = file.path(work, "model.rds"), "--de-results" = file.path(work, "de.tsv"),
  "--contrasts" = file.path(work, "contrasts.tsv"), "--contrast" = "C2_vs_C1", "--orgdb-library" = library_dir,
  "--kegg-mapping" = file.path(work, "kegg_pathways.tsv"), "--kegg-dictionary" = file.path(work, "dictionary.tsv"),
  "--pathways" = "auto", "--enrichment" = file.path(work, "significant.tsv"), "--top-n" = "5",
  "--heatmap-genes" = "differential", "--gene-padj-cutoff" = ".05", "--min-abs-log2fc" = "1")
run <- function(label, overrides = character(), success = TRUE) {
  options <- defaults; options[names(overrides)] <- overrides
  out <- file.path(work, label); options["--outdir"] <- out
  log <- file.path(work, paste0(label, ".log"))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(script), shQuote(as.vector(rbind(names(options), unname(options))))),
    stdout = log, stderr = log, env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))))
  if ((status == 0L) != success) stop(label, " unexpected status ", status, "\n", paste(readLines(log), collapse = "\n"))
  out
}
out <- run("auto results")
selected <- read_tsv(file.path(out, "selected_pathways.tsv"))
stopifnot(identical(selected$Pathway, c("ko00010", "ko00030", "ko00020")))
cat("PASS 01: actual 27-sample nine-condition DESeq2 fit and reverse contrast; automatic pathway ordering and duplicate normalization.\n")
check_matrix <- function(directory) {
  vst <- read_tsv(file.path(directory, "heatmap.vst.tsv"))
  z <- read_tsv(file.path(directory, "heatmap.zscore.tsv"))
  actual_samples <- read_tsv(file.path(directory, "samples.tsv"))
  expected_samples <- samples$sample_id[samples$condition %in% c("C1", "C2")]
  stopifnot(identical(actual_samples$sample_id, expected_samples), identical(names(vst)[-1L], expected_samples),
    ncol(dds) == 27L, nrow(actual_samples) == 6L)
  expected <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds, blind = FALSE))[vst$gene_id, expected_samples, drop = FALSE]
  near(matrix(as.numeric(as.matrix(vst[, -1L])), nrow = nrow(vst)), expected)
  expected_z <- t(scale(t(expected)))
  expected_z[!is.finite(expected_z)] <- 0
  near(matrix(as.numeric(as.matrix(z[, -1L])), nrow = nrow(z)), expected_z)
  invisible(vst)
}
check_matrix(out)
stopifnot(identical(tools::md5sum(file.path(work, "model.rds")), model_hash))
cat("PASS 02: direct all-27-sample blind=FALSE VST reference; two groups, six separate samples in original order; two-group row Z-score; model RDS unchanged.\n")
genes <- read_tsv(file.path(out, "pathway_genes.tsv"))
g <- genes[genes$Pathway == "ko00010", ]
stopifnot(nrow(g) == 20L, !anyDuplicated(g$gene_id))
expected_sig <- is.finite(de$padj) & de$padj < .05 & is.finite(de$log2FoldChange) & abs(de$log2FoldChange) >= 1
stopifnot(identical(g$significant == "TRUE", expected_sig[match(g$gene_id, de$gene_id)]),
  all(g$in_heatmap == g$significant), all(ids[c(5, 6)] %in% g$gene_id[g$in_heatmap == "TRUE"]),
  !any(ids[c(7, 8, 9, 10, 11, 12)] %in% g$gene_id[g$in_heatmap == "TRUE"]))
kos <- read_tsv(file.path(out, "ko_log2fc.tsv"))
k <- kos[kos$Pathway == "ko00010" & kos$KO == "K00844", ]
stopifnot(nrow(k) == 1L, k$representative_gene == ids[2], as.numeric(k$log2FoldChange) == -3,
  k$n_genes == "4", k$mixed_direction == "TRUE", "K12407" %in% kos$KO,
  any(kos$representative_gene == ids[13] & as.numeric(kos$log2FoldChange) == -4))
links <- read_tsv(file.path(out, "gene_ko.tsv"))
stopifnot(sum(links$gene_id == ids[1] & links$Pathway == "ko00010") == 2L)
cat("PASS 03: strict padj/inclusive absolute-FC boundaries, finite-value handling, distinct gene IDs sharing symbols; all-KO relations, signed max-absolute KO selection, lexical tie, opposite-direction flag, non-DEG KO values retained.\n")
manual <- run("manual all", c("--pathways" = "map00010,00010,ko00020", "--enrichment" = "none", "--heatmap-genes" = "all"))
stopifnot(identical(read_tsv(file.path(manual, "selected_pathways.tsv"))$Pathway, c("ko00010", "ko00020")))
check_matrix(manual)
stopifnot(all(read_tsv(file.path(manual, "pathway_genes.tsv"))$in_heatmap == "TRUE"))
no_ko <- run("no KO", c("--pathways" = "00010", "--enrichment" = "none", "--orgdb-library" = no_ko_dir))
stopifnot(nrow(read_tsv(file.path(no_ko, "ko_log2fc.tsv"))) == 0L)
empty <- run("no pathways", c("--enrichment" = file.path(work, "empty-significant.tsv")))
stopifnot(nrow(read_tsv(file.path(empty, "selected_pathways.tsv"))) == 0L,
  nrow(read_tsv(file.path(empty, "heatmap.zscore.tsv"))) == 0L,
  length(names(read_tsv(file.path(empty, "heatmap.zscore.tsv")))) == 7L)
no_genes <- run("no heatmap genes", c("--pathways" = "00010", "--enrichment" = "none", "--min-abs-log2fc" = "100"))
stopifnot(nrow(read_tsv(file.path(no_genes, "heatmap.zscore.tsv"))) == 0L,
  nrow(read_tsv(file.path(no_genes, "ko_log2fc.tsv"))) > 0L)
cat("PASS 04: manual pathways override enrichment dependency, all-gene heatmaps, no KO, no selected pathways, no heatmap genes with preserved sample headers.\n")
forward_out <- run("actual forward", c("--pathways" = "00010", "--enrichment" = "none", "--de-results" = file.path(work, "de.actual.tsv")))
reverse_out <- run("actual reverse", c("--pathways" = "00010", "--enrichment" = "none",
  "--de-results" = file.path(work, "de.reverse.tsv"), "--contrast" = "C1_vs_C2"))
forward_genes <- read_tsv(file.path(forward_out, "pathway_genes.tsv"))
reverse_genes <- read_tsv(file.path(reverse_out, "pathway_genes.tsv"))
reverse_metadata <- read_tsv(file.path(reverse_out, "summary.tsv"))
stopifnot(identical(reverse_metadata$contrast_id, "C1_vs_C2"),
          identical(reverse_metadata$factor, "condition"),
          identical(reverse_metadata$numerator, "C1"),
          identical(reverse_metadata$denominator, "C2"),
          identical(reverse_metadata$lfc_source, "raw"))
reverse_genes <- reverse_genes[match(forward_genes$gene_id, reverse_genes$gene_id), ]
near(as.numeric(forward_genes$log2FoldChange), -as.numeric(reverse_genes$log2FoldChange))
stopifnot(all(reverse_genes$direction == ifelse(forward_genes$direction == "up", "down", "up")))
check_matrix(reverse_out)
# Deliberately construct an additional constant-expression branch from the fitted fixture.
# Equal size factors and equal counts give exactly equal VST values without re-fitting DESeq.
constant_dds <- dds
DESeq2::sizeFactors(constant_dds) <- rep(1, ncol(constant_dds))
SummarizedExperiment::assay(constant_dds, "counts")[1L, ] <- 100L
saveRDS(constant_dds, file.path(work, "constant-model.rds"))
constant_out <- run("constant heatmap row", c("--model" = file.path(work, "constant-model.rds"),
  "--pathways" = "00010", "--enrichment" = "none", "--heatmap-genes" = "all"))
constant_z <- read_tsv(file.path(constant_out, "heatmap.zscore.tsv"))
stopifnot(all(as.numeric(constant_z[constant_z$gene_id == ids[1L], -1L]) == 0),
  as.numeric(read_tsv(file.path(constant_out, "summary.tsv"))$n_constant_heatmap_genes) >= 1)
cat("PASS 05: actual forward/reverse prepared LFC signs and directions; separate constant-expression fixture yields finite zero Z-scores with summary count.\n")
invisible(run("missing model", c("--model" = file.path(work, "absent.rds")), FALSE))
invisible(run("missing contrast", c("--contrast" = "absent"), FALSE))
invisible(run("bad pathway", c("--pathways" = "hsa00010"), FALSE))
zero_alpha <- run("zero alpha", c("--gene-padj-cutoff" = "0"))
stopifnot(all(read_tsv(file.path(zero_alpha, "summary.tsv"))$gene_padj_cutoff == "0"),
          all(read_tsv(file.path(no_genes, "summary.tsv"))$min_abs_log2fc == "100"))
stopifnot(!any(as.logical(read_tsv(file.path(zero_alpha, "pathway_genes.tsv"))$significant)))
cat("PASS 06: missing model/contrast and invalid pathway fail nonzero; zero gene cutoff yields no differential genes.\nALL SYNTHETIC SCIENTIFIC CHECKS PASSED.\n")
