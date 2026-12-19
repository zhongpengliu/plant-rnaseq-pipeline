#!/usr/bin/env Rscript
# 真正的 OrgDb/GOALL、模块富集、阈值边界、方向、DEG 标记、空结果与手选。
# 在仓库根目录运行 Rscript validation/wgcna_hub_verify.R
args <- commandArgs(TRUE)
root <- normalizePath(if (length(args)) args[1L] else ".", mustWork = TRUE)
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
# 真实执行 enrichGO，需要带 GID 和 GOALL 的 SQLite，只有 gene2go.tsv 不足以验证传播后的背景。
library_dir <- file.path(org, "R_Library")
dir.create(library_dir)
go <- data.frame(GID = ids, GO = rep(c("GO:0006096", "GO:0006412"), each = 12L), EVIDENCE = "IEA")
invisible(AnnotationForge::makeOrgPackage(
  gene_info = data.frame(GID = ids, SYMBOL = ids, GENENAME = paste("fixture", ids)),
  go = go, goTable = "go", version = "0.1", maintainer = "Test <test@example.org>", author = "Test",
  outputDir = library_dir, tax_id = "39947", genus = "Oryza", species = "sativa", verbose = FALSE))
stopifnot(length(list.files(library_dir, pattern = "\\.sqlite$", recursive = TRUE)) == 1L)
write_tsv(data.frame(GID = ids, Pathway = rep(c("map00010", "ko00020"), each = 12L)), file.path(org, "kegg_pathways.tsv"))
write_tsv(data.frame(Pathway = c("ko00010", "ko00020"), Pathway_Name = c("Synthetic path 1", "Synthetic path 2")), file.path(work, "dictionary.tsv"))
run <- function(label, settings = list(), error = NULL) {
  cfg <- list(wgcna = list(hub = settings), plotting = list(font_family = "sans", dpi = 72))
  config <- file.path(work, paste0(label, ".yaml")); yaml::write_yaml(cfg, config)
  out <- file.path(work, label)
  cmd <- c(shQuote(file.path(root, "scripts/wgcna_hub.R")), "--plot-config", shQuote(config),
    "--wgcna-dir", shQuote(net), "--de-results", shQuote(file.path(work, "de.tsv")),
    "--annotation-root", shQuote(file.path(work, "annotations")), "--kegg-dictionary", shQuote(file.path(work, "dictionary.tsv")),
    "--outdir", shQuote(out))
  log <- file.path(work, paste0(label, ".log"))
  status <- system2(file.path(R.home("bin"), "Rscript"), cmd, stdout = log, stderr = log)
  output <- paste(readLines(log, warn = FALSE), collapse = "\n")
  if (is.null(error) && status != 0L) stop(label, " failed: ", output)
  if (!is.null(error) && (status != 1L || !grepl(error, output, fixed = TRUE)))
    stop(label, " expected error containing ", error, ", got ", output)
  invisible(out)
}
out <- run("defaults")
selected <- read_tsv(file.path(out, "selected_modules.tsv")); candidates <- read_tsv(file.path(out, "all_candidates.tsv"))
stopifnot(nrow(selected) == 1L, selected$module == "blue", as.numeric(selected$r) == -0.6,
  nrow(candidates) == 9L, "g1" %in% candidates$gene_id, "g2" %in% candidates$gene_id,
  !any(c("g3", "g4", "g5") %in% candidates$gene_id), sum(candidates$is_DEG == "TRUE") == 1L,
  candidates$Preferred_name[candidates$gene_id == "g1"] == "TEST",
  file.exists(file.path(out, "hub_Trait_2F_A_blue.png")))
# GO 传播祖先会新增检验项。逐项核对 BH，并检查直接注释项和 KEGG 的超几何尾概率。
for (analysis in c("GO_BP", "KEGG")) {
  folder <- file.path(out, "enrichment", "blue", analysis)
  enrichment <- read_tsv(file.path(folder, "all.tsv"))
  expected_id <- if (analysis == "GO_BP") "GO:0006096" else "ko00010"
  hit <- enrichment[enrichment$ID == expected_id, , drop = FALSE]
  stopifnot(setequal(read_tsv(file.path(folder, "foreground.tsv"))$gene_id, ids[1:12]),
            setequal(read_tsv(file.path(folder, "background.tsv"))$gene_id, ids),
            nrow(hit) == 1L, as.numeric(hit$Count) == 12L, as.numeric(hit$p.adjust) < 0.05,
            isTRUE(all.equal(as.numeric(hit$pvalue), phyper(11, 12, 12, 12, lower.tail = FALSE),
                             tolerance = 1e-12)),
            isTRUE(all.equal(as.numeric(enrichment$p.adjust),
                             p.adjust(as.numeric(enrichment$pvalue), "BH"), tolerance = 1e-12)),
            expected_id %in% read_tsv(file.path(folder, "significant.tsv"))$ID)
}
status <- read_tsv(file.path(out, "enrichment_summary.tsv"))
stopifnot(nrow(status) == 4L,
          all(status$status[status$analysis %in% c("GO_MF", "GO_CC")] == "no_annotation"))
empty <- run("empty", list(module_min_abs_r = 0.99, enrichment = FALSE))
stopifnot(nrow(read_tsv(file.path(empty, "selected_modules.tsv"))) == 0L,
  nrow(read_tsv(file.path(empty, "all_candidates.tsv"))) == 0L)
manual <- run("manual", list(modules = list("blue"), module_min_abs_r = 0.99, enrichment = FALSE,
  deg_comparisons = list("Shade_vs_Control")))
stopifnot(nrow(read_tsv(file.path(manual, "selected_modules.tsv"))) == 1L)
run("invalid_trait", list(traits = list("Missing"), enrichment = FALSE), error = "指定的性状不存在")
run("invalid_module", list(modules = list("grey"), enrichment = FALSE), error = "指定模块不存在或为 grey")
# 描述缺省不影响候选，富集关闭无需注释表。
unlink(file.path(annotations, "genes.emapper.annotations"))
missing <- run("missing_annotation", list(enrichment = FALSE))
stopifnot(nrow(read_tsv(file.path(missing, "all_candidates.tsv"))) == 9L)
cat("PASS: defaults/boundaries/signed values/DEG/annotation/footer/enrichment/empty/manual/invalid/missing annotation\n")
