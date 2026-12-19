#!/usr/bin/env Rscript
# 使用 enrichment_verify.R 的真实 SQLite 和正反向比较。
root <- normalizePath(".")
fixture <- normalizePath(commandArgs(TRUE)[1L], mustWork = TRUE)
project <- tempfile("intersection project ")
db <- file.path(project, "results/annotations/eggnog5/orgdb")
de <- file.path(project, "results/de/contrasts")
dir.create(file.path(db, "R_Library"), recursive = TRUE)
dir.create(de, recursive = TRUE)
stopifnot(file.copy(list.files(file.path(fixture, "R Library"), pattern = "sqlite$",
                               recursive = TRUE, full.names = TRUE), file.path(db, "R_Library")),
          file.copy(file.path(fixture, "kegg pathways.tsv"), file.path(db, "kegg_pathways.tsv")),
          file.copy(file.path(fixture, "DE contrast.tsv"), file.path(de, "forward.tsv")),
          file.copy(file.path(fixture, "reversed.tsv"), file.path(de, "reverse.tsv")))
cfg <- file.path(project, "config.yaml")
yaml::write_yaml(list(differential_expression = list(lfc_source = "raw"),
                      enrichment = list(gene_padj_cutoff = .05, min_abs_log2fc = 1,
                        p_adjust_cutoff = .05, min_gs_size = 3, max_gs_size = 70,
                        intersections = list(pair = c("forward", "reverse")))), cfg)
out <- file.path(project, "results/enrichment/eggnog5/intersections/pair")
script <- file.path(root, "scripts/run_intersection_enrichment.R")
stopifnot(!dir.exists(out), system2(file.path(R.home("bin"), "Rscript"),
          shQuote(c(script, cfg, root, "pair", "eggnog5"))) == 0L)
ids <- function(base, name) read.delim(file.path(base, name), colClasses = "character",
                                        quote = "", comment.char = "")$gene_id
for (name in c("background.DE.tsv", "background.KEGG.tsv", "background.GO_BP.tsv", "all/genes.tsv"))
  stopifnot(identical(ids(out, name), ids(file.path(fixture, "main results"), name)))
summary <- read.delim(file.path(out, "summary.tsv"))
stopifnot(nrow(summary) == 12L, all(summary$status[summary$mode == "all"] == "ok"),
          all(summary$status[summary$mode != "all"] == "empty_foreground"),
          !length(ids(out, "up/genes.tsv")), !length(ids(out, "down/genes.tsv")))
cat("PASS: real intersection ORA, new output, identical universe and all genes, opposite directions.\n")
