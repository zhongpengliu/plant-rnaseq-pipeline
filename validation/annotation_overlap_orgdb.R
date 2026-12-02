#!/usr/bin/env Rscript
# 开发验收：真实构建 OrgDB，不参与用户日常运行，不下载 R 包。
script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
template <- dirname(dirname(script_path))
script <- file.path(template, "scripts", "emapperx.R")
baseline <- Sys.getenv("RNASEQ_BASELINE", file.path(dirname(template), "rnaseq_template"))
old_script <- file.path(baseline, "modules", "07_annotation", "emapperx.R")
work <- tempfile("singlefile-orgdb-", tmpdir = "/tmp")
dir.create(work)
read_tsv <- function(path) read.delim(path, sep = "\t", quote = "", comment.char = "", check.names = FALSE,
                                    colClasses = "character", na.strings = character())
expected_tables <- c("gene2go.tsv", "go_term_names.tsv", "annotation_stats.tsv", "go_level2.tsv",
  "kegg_pathways.tsv", "kegg_classification.tsv", "kegg_unmapped.tsv", "cog_annotations.tsv",
  "cog_classification.tsv", "cog_unmapped.tsv", "stats.tsv", "go_dropped.tsv")
run_fixture <- function(name, records, implementation = "new") {
  folder <- file.path(work, paste(name, implementation, sep = "_"))
  dir.create(folder)
  map <- file.path(folder, "protein_map.tsv")
  ann <- file.path(folder, "genes.emapper.annotations")
  writeLines(c("gene_id\tsource_id\taa_length", "g1\tt1\t100", "g2\tt2\t120", "g3\tt3\t80", "g4\tt4\t90"), map)
  writeLines(c("#query\tPreferred_name\tGOs\tKEGG_ko\tKEGG_Pathway\tCOG_category", records), ann)
  output <- file.path(folder, "orgdb")
  command <- c(if (implementation == "new") script else old_script, "--annotations", ann,
    "--protein-map", map, "--outdir", output, "--tax-id", "39947", "--genus", "Oryza", "--species", "singlefiletest",
    "--author", "Template Test", "--maintainer", "Template Test <test@example.org>")
  log <- file.path(folder, "build.log")
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(command), stdout = log, stderr = log)
  if (status != 0L) stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
  if (implementation == "new") {
    scientific <- list.files(output, pattern = "\\.(tsv|tar.gz|sqlite)$", recursive = TRUE, full.names = TRUE)
    before <- tools::md5sum(scientific)
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
      file.path(template, "scripts", "plot_orgdb.R"), "--outdir", output)), stdout = log, stderr = log)
    if (status != 0L) stop(paste(readLines(log, warn = FALSE), collapse = "\n"))
    stopifnot(identical(before, tools::md5sum(scientific)))
  }
  stopifnot(all(file.exists(file.path(output, expected_tables))))
  if (implementation == "new") stopifnot(!file.exists(file.path(output, "manifest.json")))
  database_path <- list.files(file.path(output, "R_Library"), pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
  stopifnot(length(database_path) == 1L, file.info(file.path(output, "custom_orgdb.tar.gz"))$size > 0L)
  database <- AnnotationDbi::loadDb(database_path)
  stopifnot(setequal(AnnotationDbi::keys(database, keytype = "GID"), c("g1", "g2", "g3", "g4")))
  for (name in c("go_level2.pdf", "kegg_classification.pdf", "cog_classification.pdf")) {
    handle <- file(file.path(output, name), "rb")
    stopifnot(readChar(handle, 5L, useBytes = TRUE) == "%PDF-")
    close(handle)
  }
  list(output = output, database = database)
}
fixtures <- list(
  full = c("g1\tA\tGO:0006096,GO:0005737,GO:0003824,GO:9999999\tko:K00844\tko00010,map00010,ko00020,ko99999\tJJU",
           "g2\tB\tGO:0006096,GO:0005737\tko:K00844\tko00010,ko00020\tJ?", "g3\t-\t-\t-\tko99999\t-"),
  mapper7 = c("g1\tA\tGO:0006096\tK00844\t00010,00020\tJ", "g2\tB\t-\t-\t00010\tCOG0012"),
  empty = character(), root_only = "g1\tA\tGO:0008150\t-\t-\t-")
results <- list()
for (name in names(fixtures)) {
  results[[name]] <- run_fixture(name, fixtures[[name]])
  if (file.exists(old_script)) {
    reference <- run_fixture(name, fixtures[[name]], "old")
    for (table in expected_tables) stopifnot(identical(readLines(file.path(results[[name]]$output, table)),
                                                       readLines(file.path(reference$output, table))))
  }
}
full <- results$full
retained_go <- read_tsv(file.path(full$output, "gene2go.tsv"))
stopifnot(nrow(retained_go) == 5L, all(retained_go$EVIDENCE == "IEA"),
          nrow(read_tsv(file.path(full$output, "go_dropped.tsv"))) == 1L)
installed <- AnnotationDbi::select(full$database, keys = c("g1", "g2", "g3", "g4"), keytype = "GID", columns = c("GO", "EVIDENCE"))
installed <- unique(installed[!is.na(installed$GO), c("GID", "GO", "EVIDENCE")])
stopifnot(setequal(do.call(paste, installed), do.call(paste, retained_go)))
profile <- read_tsv(file.path(full$output, "go_level2.tsv"))
for (ontology in c("BP", "CC", "MF")) {
  official <- as.data.frame(clusterProfiler::groupGO(gene = c("g1", "g2", "g3", "g4"), OrgDb = full$database,
    keyType = "GID", ont = ontology, level = 2L, readable = FALSE))
  actual <- profile[profile$Ontology == ontology, ]
  actual <- actual[match(official$ID, actual$ID), ]
  stopifnot(identical(as.integer(actual$Count), official$Count), identical(actual$GeneRatio, official$GeneRatio),
            identical(actual$GeneIDs, official$geneID), all(as.numeric(actual$Percentage) == 100 * official$Count / 4))
}
source(script)
ids <- paste0("example_gene", seq_len(1000L))
pathways <- data.frame(GID = ids[seq_len(200L)], PATHWAY = c(rep("ko00010", 40L), rep("ko00020", 160L)))
pathways <- rbind(pathways, pathways[1L, ], data.frame(GID = ids[[201L]], PATHWAY = "ko99999"))
dictionary <- read_dictionary(file.path(template, "resources", "kegg_pathway_names.tsv"))
dictionary$Pathway_Subclass[dictionary$Pathway == "ko00010"] <- "example_class_A"
dictionary$Pathway_Subclass[dictionary$Pathway == "ko00020"] <- "example_class_B"
example <- classify_kegg(pathways, dictionary, ids)$classification
category <- example[example$Pathway_Subclass == "example_class_A", ]
stopifnot(category$Count == 40L, category$Annotated_Genes == 200L, category$Coding_Genes == 1000L, category$Percentage == 20)
stopifnot(nrow(read_tsv(file.path(results$empty$output, "go_level2.tsv"))) == 0L,
          all(read_tsv(file.path(results$empty$output, "annotation_stats.tsv"))$Annotated_Genes == "0"),
          all(as.numeric(read_tsv(file.path(results$root_only$output, "go_level2.tsv"))$Count) == 0))
cat("[PASS] Real OrgDB builds, eggNOG5/7 tables, IEA and dropped GO, official BP/CC/MF groupGO, KEGG 40/200=20%, empty/root-only outputs.\n")
if (file.exists(old_script)) cat("[PASS] Every scientific TSV is identical to the previous template across four fixtures.\n")
cat("[ARTIFACTS]", work, "\n")
