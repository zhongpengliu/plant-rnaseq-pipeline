#!/usr/bin/env Rscript
# 开发验收：合成本地 OrgDB，对照官方 API 与手工超几何/BH；不联网、不安装软件。
# Rscript validation/enrichment_verify.R --work '/private/tmp/enrichment scientific with spaces'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) %% 2L) stop("验收参数请使用 --work 路径 或 --lib 路径。")
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)],
  sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(normalizePath(opt$lib), .libPaths()))
suppressPackageStartupMessages(library(AnnotationForge))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(AnnotationDbi))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script <- file.path(dirname(dirname(normalizePath(self))), "scripts", "run_enrichment.R")
work <- if (is.null(opt$work)) tempfile("enrichment scientific ") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
read_tsv <- function(path) read.delim(path, colClasses = "character", check.names = FALSE,
  quote = "", comment.char = "", na.strings = "NA")
near <- function(a, b) stopifnot(isTRUE(all.equal(a, b, tolerance = 1e-12, check.attributes = FALSE)))
schema <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count")
cat("Enrichment scientific validation\nR: ", R.version.string,
  "\nclusterProfiler: ", as.character(packageVersion("clusterProfiler")),
  "\nAnnotationForge: ", as.character(packageVersion("AnnotationForge")), "\nWork: ", work, "\n", sep = "")
invisible(parse(script))

# 01 使用真实 AnnotationForge SQLite，特意保留数字前导零与 # 基因名。
ids <- sprintf("G%03d", 1:100)
ids[c(1L, 100L)] <- c("001", "gene#100")
gene_info <- data.frame(GID = ids, SYMBOL = ids, GENENAME = paste("fixture", ids))
go <- do.call(rbind, lapply(c("BP", "CC", "MF"), function(ontology) {
  terms <- switch(ontology, BP = c("GO:0006096", "GO:0006412"),
    CC = c("GO:0005739", "GO:0005634"), MF = c("GO:0004672", "GO:0005488"))
  data.frame(GID = ids[1:80], GO = rep(terms, c(12L, 68L)), EVIDENCE = "IEA")
}))
make_db <- function(label, include_go = TRUE) {
  directory <- file.path(work, label)
  dir.create(directory, showWarnings = FALSE)
  # AnnotationForge 的 chmod 未引用空格路径；先在临时目录构建，再复制 SQLite 验证带空格输入。
  build <- tempfile("enrichment-orgdb-")
  dir.create(build)
  tables <- list(gene_info = gene_info)
  if (include_go) tables$go <- go
  invisible(do.call(AnnotationForge::makeOrgPackage, c(tables, list(version = "0.1",
    maintainer = "Test <test@example.org>", author = "Test", outputDir = build,
    tax_id = "39947", genus = "Oryza", species = "sativa", verbose = FALSE,
    goTable = if (include_go) "go" else NULL))))
  sqlite <- list.files(build, pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
  destination <- file.path(directory, substring(sqlite, nchar(build) + 2L))
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(destination)) Sys.chmod(destination, mode = "0644")
  stopifnot(file.copy(sqlite, destination, overwrite = TRUE))
  directory
}
library_dir <- make_db("R Library")
database <- AnnotationDbi::loadDb(list.files(library_dir, pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)[[1L]])
de <- data.frame(gene_id = ids, baseMean = 100, log2FoldChange = 0, padj = 0.8)
de$padj[c(1:20, 22:24, 26:27, 81)] <- 0.001
de$log2FoldChange[c(1:10, 21, 25:29, 81)] <- 2
de$log2FoldChange[11:20] <- -2
de$log2FoldChange[22:24] <- c(0.999, 1, -1)
de$padj[21] <- 0.05
de$padj[25:29] <- c(NA, 0.001, 0.001, Inf, NaN)
de$log2FoldChange[26:27] <- c(NA, Inf)
de_file <- file.path(work, "DE contrast.tsv")
write_tsv(de, de_file)
# 重复、map/ko/裸数字与 unmapped 行不能增加计数，也不能丢失有效通路。
kegg <- rbind(data.frame(GID = ids[1:12], Pathway = "map00010", Mapping_Status = "mapped"),
  data.frame(GID = ids[13:40], Pathway = "ko00020", Mapping_Status = "mapped"),
  data.frame(GID = ids[c(24, 41:65)], Pathway = "99999", Mapping_Status = "unmapped"),
  data.frame(GID = ids[66:80], Pathway = "00030", Mapping_Status = "mapped"),
  data.frame(GID = ids[1:80], Pathway = "ko00040", Mapping_Status = "mapped"),
  data.frame(GID = ids[81], Pathway = "00400", Mapping_Status = "unmapped"),
  data.frame(GID = ids[1:12], Pathway = "00010", Mapping_Status = "mapped"))
dictionary <- data.frame(Pathway = c("ko00010", "ko00020", "ko00030", "ko00040"),
  Pathway_Name = c("Fixture glycolysis", "Fixture B", "No foreground hits", "Too large"))
kegg_file <- file.path(work, "kegg pathways.tsv")
dictionary_file <- file.path(work, "kegg dictionary.tsv")
write_tsv(kegg, kegg_file)
write_tsv(dictionary, dictionary_file)
defaults <- c("--de-results" = de_file, "--orgdb-library" = library_dir,
  "--kegg-mapping" = kegg_file, "--kegg-dictionary" = dictionary_file,
  "--gene-padj-cutoff" = ".05", "--min-abs-log2fc" = "1", "--p-adjust-cutoff" = ".05",
  "--min-gs-size" = "3", "--max-gs-size" = "70")
run <- function(label, overrides = character(), success = TRUE) {
  options <- defaults
  options[names(overrides)] <- overrides
  out <- file.path(work, label)
  options["--outdir"] <- out
  log <- file.path(work, paste0(label, ".log"))
  values <- as.vector(rbind(names(options), unname(options)))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(script), shQuote(values)), stdout = log, stderr = log,
    env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep)))))
  if ((status == 0L) != success) stop(label, " 返回码不符合预期：", status, "\n", paste(readLines(log), collapse = "\n"))
  out
}
out <- run("main results")
eligible <- ids[is.finite(de$padj) & is.finite(de$log2FoldChange)]
selected <- which(is.finite(de$padj) & is.finite(de$log2FoldChange) &
  de$padj < .05 & abs(de$log2FoldChange) >= 1)
expected <- list(all = selected, up = selected[de$log2FoldChange[selected] > 0],
  down = selected[de$log2FoldChange[selected] < 0])
stopifnot(identical(read_tsv(file.path(out, "background.DE.tsv"))$gene_id, eligible),
  !ids[21] %in% ids[selected], !ids[22] %in% ids[selected], all(ids[23:24] %in% ids[selected]))
cat("PASS 01: local synthetic OrgDB, finite padj and LFC universe, strict padj and inclusive absFC boundary.\n")

# 02 官方 enrichGO/enricher 与手工超几何参考均逐行核对；BH 只覆盖官方命中 term。
canonical_kegg <- unique(data.frame(Pathway = sub("^(ko|map)?([0-9]{5})$", "ko\\2", kegg$Pathway), GID = kegg$GID))
pathways <- unique(canonical_kegg$Pathway)
names_kegg <- dictionary$Pathway_Name[match(pathways, dictionary$Pathway)]
names_kegg[is.na(names_kegg)] <- pathways[is.na(names_kegg)]
names_kegg <- data.frame(Pathway = pathways, Description = names_kegg)
summary <- read_tsv(file.path(out, "summary.tsv"))
stopifnot(nrow(summary) == 12L, all(as.integer(summary$matched_orgdb_genes) == length(eligible)),
          all(as.integer(summary$unmatched_ids) == 0L),
          all(as.integer(summary$without_annotation) == length(eligible) - as.integer(summary$background_genes)))
for (mode in names(expected)) {
  saved_genes <- read_tsv(file.path(out, mode, "genes.tsv"))
  stopifnot(identical(saved_genes$gene_id, ids[expected[[mode]]]))
  near(as.numeric(saved_genes$log2FoldChange), de$log2FoldChange[expected[[mode]]])
  for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG")) {
    background <- read_tsv(file.path(out, paste0("background.", analysis, ".tsv")))$gene_id
    foreground <- read_tsv(file.path(out, mode, analysis, "foreground.tsv"))$gene_id
    stopifnot(identical(foreground, intersect(ids[expected[[mode]]], background)),
      identical(background, intersect(eligible, if (analysis == "KEGG") canonical_kegg$GID else go$GID)))
    fit <- if (analysis == "KEGG") {
      clusterProfiler::enricher(foreground, universe = background, TERM2GENE = canonical_kegg,
        TERM2NAME = names_kegg, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 3, maxGSSize = 70)
    } else {
      clusterProfiler::enrichGO(foreground, universe = background, OrgDb = database, keyType = "GID",
        ont = sub("GO_", "", analysis), readable = FALSE, pAdjustMethod = "BH",
        pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 3, maxGSSize = 70)
    }
    actual <- read_tsv(file.path(out, mode, analysis, "all.tsv"))
    reference <- fit@result[match(actual$ID, fit@result$ID), schema]
    stopifnot(identical(names(actual), schema), setequal(actual$ID, fit@result$ID))
    for (column in c("ID", "Description", "GeneRatio", "BgRatio", "geneID"))
      stopifnot(identical(actual[[column]], reference[[column]]))
    for (column in c("pvalue", "p.adjust", "qvalue", "Count")) near(as.numeric(actual[[column]]), reference[[column]])
    # 直接由背景中的 term 成员、前景大小计算 P(X >= hit)。
    manual <- vapply(actual$ID, function(id) {
      members <- intersect(fit@geneSets[[id]], background)
      phyper(length(intersect(members, foreground)) - 1L, length(members),
        length(background) - length(members), length(foreground), lower.tail = FALSE)
    }, numeric(1L))
    near(as.numeric(actual$pvalue), unname(manual))
    near(as.numeric(actual$p.adjust), unname(p.adjust(manual, "BH")))
    significant <- read_tsv(file.path(out, mode, analysis, "significant.tsv"))
    stopifnot(identical(significant$ID, actual$ID[is.finite(as.numeric(actual$p.adjust)) & as.numeric(actual$p.adjust) < .05]))
    row <- summary[summary$mode == mode & summary$analysis == analysis, ]
    stopifnot(as.integer(row$background_genes) == length(background),
      as.integer(row$foreground_genes) == length(foreground), as.integer(row$tested_terms) == nrow(actual),
      as.integer(row$significant_terms) == nrow(significant), row$status == "ok")
  }
}
kegg_all <- read_tsv(file.path(out, "all", "KEGG", "all.tsv"))
stopifnot("ko99999" %in% kegg_all$ID, kegg_all$Description[kegg_all$ID == "ko99999"] == "ko99999",
  !any(c("ko00030", "ko00040", "ko00400") %in% kegg_all$ID),
  any(as.numeric(kegg_all$p.adjust) >= .05),
  any(as.numeric(read_tsv(file.path(out, "all", "GO_BP", "all.tsv"))$p.adjust) < .05))
cat("PASS 02: all 12 official API references, manual hypergeometric/BH, fixed backgrounds, signed modes, deduplication, unmapped fallback, no-hit/size filters.\n")

# 03 反转方向交换 up/down；零阈值保留全部检验但显著表为空。
reversed <- de
reversed$log2FoldChange <- -de$log2FoldChange
reverse_file <- file.path(work, "reversed.tsv")
write_tsv(reversed, reverse_file)
reverse_out <- run("reversed results", c("--de-results" = reverse_file, "--p-adjust-cutoff" = "0"))
for (mode in c("up", "down")) for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG")) {
  other <- if (mode == "up") "down" else "up"
  stopifnot(identical(read_tsv(file.path(reverse_out, mode, analysis, "all.tsv")),
    read_tsv(file.path(out, other, analysis, "all.tsv"))),
    nrow(read_tsv(file.path(reverse_out, mode, analysis, "significant.tsv"))) == 0L)
}
boundary <- run("strict enrichment boundary", c("--p-adjust-cutoff" = "1"))
found_boundary <- FALSE
for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG")) {
  x <- read_tsv(file.path(boundary, "all", analysis, "all.tsv"))
  sig <- read_tsv(file.path(boundary, "all", analysis, "significant.tsv"))
  stopifnot(identical(sig$ID, x$ID[is.finite(as.numeric(x$p.adjust)) & as.numeric(x$p.adjust) < 1]))
  found_boundary <- found_boundary || any(as.numeric(x$p.adjust) == 1)
}
stopifnot(found_boundary)
# 此通路 raw p 与 q 均小于 .10，但 BH 大于 .10，不能误入显著表。
bh_only <- run("BH only significance", c("--p-adjust-cutoff" = ".10"))
bh_all <- read_tsv(file.path(bh_only, "all", "KEGG", "all.tsv"))
bh_sig <- read_tsv(file.path(bh_only, "all", "KEGG", "significant.tsv"))
contrast <- bh_all[bh_all$ID == "ko00020", ]
stopifnot(as.numeric(contrast$pvalue) < .10, as.numeric(contrast$qvalue) < .10,
  as.numeric(contrast$p.adjust) > .10, !"ko00020" %in% bh_sig$ID)
# 只剩一个 KEGG term 时 qvalue 无法估计；BH 仍须决定显著性。
one_term <- run("single term qvalue NA", c("--min-gs-size" = "12", "--max-gs-size" = "12"))
one_all <- read_tsv(file.path(one_term, "all", "KEGG", "all.tsv"))
one_sig <- read_tsv(file.path(one_term, "all", "KEGG", "significant.tsv"))
stopifnot(nrow(one_all) == 1L, all(is.na(one_all$qvalue)), identical(one_sig$ID, one_all$ID))
cat("PASS 03: reverse comparison swaps directions; enrichment uses strict BH cutoff independent of raw p/q.\n")

# 04 空前景、空注释、无合格 term 都输出相同列定义与明确状态。
check_empty <- function(directory, statuses) {
  rows <- read_tsv(file.path(directory, "summary.tsv"))
  stopifnot(all(rows$status %in% statuses))
  for (mode in names(expected)) for (analysis in c("GO_BP", "GO_CC", "GO_MF", "KEGG"))
    for (name in c("all.tsv", "significant.tsv")) {
      x <- read_tsv(file.path(directory, mode, analysis, name))
      stopifnot(nrow(x) == 0L, identical(names(x), schema))
    }
}
empty <- run("empty foreground", c("--gene-padj-cutoff" = "0"))
check_empty(empty, "empty_foreground")
no_terms <- run("no tested terms", c("--min-gs-size" = "1000", "--max-gs-size" = "2000"))
check_empty(no_terms, "no_tested_terms")
empty_kegg <- file.path(work, "empty kegg.tsv")
write_tsv(kegg[FALSE, ], empty_kegg)
no_go <- make_db("No GO Library", FALSE)
none <- run("no annotation", c("--orgdb-library" = no_go, "--kegg-mapping" = empty_kegg))
check_empty(none, "no_annotation")
# 背景只含无注释基因时，GO/KEGG 背景也为空。
unannotated <- de[100L, , drop = FALSE]
unannotated$padj <- .001
unannotated$log2FoldChange <- 2
unannotated_file <- file.path(work, "unannotated DE.tsv")
write_tsv(unannotated, unannotated_file)
check_empty(run("unannotated eligible genes", c("--de-results" = unannotated_file)), "no_annotation")
cat("PASS 04: empty foreground, no eligible term, GO-free OrgDB, empty KEGG, unannotated eligible genes.\n")

# 05 文件损坏或输入格式错误应在本次分析中失败，不伪装成空结果。
mismatch <- file.path(work, "incompatible DE.tsv")
write_tsv(data.frame(gene_id = "unknown", padj = .001, log2FoldChange = 2), mismatch)
invisible(run("incompatible IDs", c("--de-results" = mismatch), FALSE))
bad <- file.path(work, "malformed DE.tsv")
write_tsv(data.frame(gene_id = "G001", padj = "bad", log2FoldChange = 2), bad)
invisible(run("malformed input", c("--de-results" = bad), FALSE))
missing_db <- file.path(work, "missing database")
dir.create(missing_db, showWarnings = FALSE)
invisible(run("missing database error", c("--orgdb-library" = missing_db), FALSE))
broken_db <- file.path(work, "broken database")
dir.create(broken_db, showWarnings = FALSE)
writeLines("not sqlite", file.path(broken_db, "broken.sqlite"))
invisible(run("corrupt database error", c("--orgdb-library" = broken_db), FALSE))
cat("PASS 05: malformed input and missing/corrupt DB fail normally.\nALL ENRICHMENT SCIENTIFIC CHECKS PASSED\n")
