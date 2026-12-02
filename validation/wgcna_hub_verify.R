#!/usr/bin/env Rscript
# 小型合成数据：阈值边界、方向、DEG标记、空结果、手选和直接注释富集。
args <- commandArgs(TRUE)
root <- normalizePath(args[1L])
source(file.path(root, "scripts/lib/common.R"))
work <- tempfile("hub-verify-"); dir.create(work)
net <- file.path(work, "network"); dir.create(net)
annotations <- file.path(work, "annotations/eggnog5"); dir.create(annotations, recursive = TRUE)
org <- file.path(annotations, "orgdb"); dir.create(org)
ids <- paste0("g", seq_len(24L))
genes <- data.frame(gene_id = ids, module = rep(c("blue", "grey"), each = 12L))
write_tsv(genes, file.path(net, "module_genes.tsv"))
write_tsv(data.frame(module = c("blue", "grey"), trait = "Trait/A", correlation = c(-0.6, 0.99),
  pvalue = 0.001, padj = 0.01, n_samples = 27), file.path(net, "module_trait_correlations.tsv"))
mm <- data.frame(genes, MM.blue = c(0.8, -0.9, 0.79, NA, rep(0.9, 20)), p.MM.blue = 0.001, check.names = FALSE)
gs <- data.frame(genes, check.names = FALSE)
gs[["GS.Trait/A"]] <- c(-0.2, 0.3, 0.5, 0.5, 0.19, rep(0.3, 19))
gs[["p.GS.Trait/A"]] <- 0.002
write_tsv(mm, file.path(net, "gene_module_membership.tsv"))
write_tsv(gs, file.path(net, "gene_trait_significance.tsv"))
de <- data.frame(gene_id = ids, contrast_id = "Shade_vs_Control", padj = c(0.049, 0.05, rep(0.01, 22)),
  log2FoldChange = c(-1, 2, rep(0.9, 22)))
write_tsv(de, file.path(work, "de.tsv"))
writeLines(c("## synthetic", "#query\tPreferred_name\tDescription\tKEGG_ko",
  "g1\tTEST\tSynthetic protein\tko:K00001", "## footer"), file.path(annotations, "genes.emapper.annotations"))
write_tsv(data.frame(GID = ids, GO = rep(c("GO:0000001", "GO:0000002"), each = 12L)), file.path(org, "gene2go.tsv"))
write_tsv(data.frame(GO = c("GO:0000001", "GO:0000002"), Description = c("Synthetic term 1", "Synthetic term 2"),
  Ontology = "BP"), file.path(org, "go_term_names.tsv"))
write_tsv(data.frame(GID = ids, Pathway = rep(c("map00010", "ko00020"), each = 12L)), file.path(org, "kegg_pathways.tsv"))
write_tsv(data.frame(Pathway = c("ko00010", "ko00020"), Pathway_Name = c("Synthetic path 1", "Synthetic path 2")), file.path(work, "dictionary.tsv"))
run <- function(label, settings = list(), expected = 0L) {
  cfg <- list(wgcna = list(hub = settings), plotting = list(font_family = "sans", dpi = 72))
  config <- file.path(work, paste0(label, ".yaml")); yaml::write_yaml(cfg, config)
  out <- file.path(work, label)
  cmd <- c(shQuote(file.path(root, "scripts/wgcna_hub.R")), "--plot-config", shQuote(config),
    "--wgcna-dir", shQuote(net), "--de-results", shQuote(file.path(work, "de.tsv")),
    "--annotation-root", shQuote(file.path(work, "annotations")), "--kegg-dictionary", shQuote(file.path(work, "dictionary.tsv")),
    "--outdir", shQuote(out))
  status <- system2(file.path(R.home("bin"), "Rscript"), cmd)
  stopifnot(status == expected)
  out
}
out <- run("defaults")
selected <- read_tsv(file.path(out, "selected_modules.tsv")); candidates <- read_tsv(file.path(out, "all_candidates.tsv"))
stopifnot(nrow(selected) == 1L, selected$module == "blue", as.numeric(selected$r) == -0.6,
  nrow(candidates) == 9L, "g1" %in% candidates$gene_id, "g2" %in% candidates$gene_id,
  !any(c("g3", "g4", "g5") %in% candidates$gene_id), sum(candidates$is_DEG == "TRUE") == 1L,
  candidates$Preferred_name[candidates$gene_id == "g1"] == "TEST",
  file.exists(file.path(out, "hub_Trait_2F_A_blue.png")))
enrichment <- read_tsv(file.path(out, "enrichment/blue/GO_BP/all.tsv"))
stopifnot(nrow(enrichment) == 1L, as.numeric(enrichment$p.adjust) < 0.05)
empty <- run("empty", list(module_min_abs_r = 0.99, enrichment = FALSE))
stopifnot(nrow(read_tsv(file.path(empty, "selected_modules.tsv"))) == 0L,
  nrow(read_tsv(file.path(empty, "all_candidates.tsv"))) == 0L)
manual <- run("manual", list(modules = list("blue"), module_min_abs_r = 0.99, enrichment = FALSE,
  deg_comparisons = list("Shade_vs_Control")))
stopifnot(nrow(read_tsv(file.path(manual, "selected_modules.tsv"))) == 1L)
run("invalid_trait", list(traits = list("Missing"), enrichment = FALSE), expected = 1L)
run("invalid_module", list(modules = list("grey"), enrichment = FALSE), expected = 1L)
# 描述缺省不影响候选，富集关闭无需注释表。
unlink(file.path(annotations, "genes.emapper.annotations"))
missing <- run("missing_annotation", list(enrichment = FALSE))
stopifnot(nrow(read_tsv(file.path(missing, "all_candidates.tsv"))) == 9L)
cat("PASS: defaults/boundaries/signed values/DEG/annotation/footer/enrichment/empty/manual/invalid/missing annotation\n")
cat("Synthetic fixtures:", work, "\n")
