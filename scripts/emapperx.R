#!/usr/bin/env Rscript
# 蛋白注释 → OrgDB → 官方 GO 二级分类、KEGG 和 COG 分类。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

main <- function() {
  args <- parse_cli_args(commandArgs(trailingOnly = TRUE), defaults = list(version = "1.0.0"))
  if (!is.null(args[["annotation-source"]]) && nzchar(args[["annotation-source"]])) {
    message("注释来源标签：", args[["annotation-source"]])
  }
  dir.create(args$outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- normalizePath(args$outdir, mustWork = TRUE)
  script_dir <- dirname(normalizePath(script_file))
  for (name in c("kegg-dictionary", "cog-dictionary")) if (is.null(args[[name]])) {
    args[[name]] <- file.path(script_dir, "..", "resources",
                             if (name == "kegg-dictionary") "kegg_pathway_names.tsv" else "cog_categories.tsv")
  }

  # 1. 按官方表头读取 eggNOG 5/7 注释；保留全部有代表蛋白的基因。
  protein_map <- read.delim(args[["protein-map"]], sep = "\t", quote = "", comment.char = "",
                            colClasses = "character", check.names = FALSE, na.strings = character())
  annotations <- read_emapper(args$annotations)
  coding_ids <- validate_annotation_ids(protein_map, annotations)
  index <- match(coding_ids, annotations$query)

  # 2. 整理基因信息、GO 和其他注释；无注释的编码基因仍保留。
  symbol <- annotations$Preferred_name[index]
  symbol[!is_value(symbol)] <- coding_ids[!is_value(symbol)]
  description <- if ("Description" %in% names(annotations)) annotations$Description[index] else rep("", length(coding_ids))
  description[!is_value(description)] <- ""
  tables <- list(gene_info = data.frame(GID = coding_ids, SYMBOL = symbol, GENENAME = description,
                                        SOURCE_ID = protein_map$source_id, AA_LENGTH = protein_map$aa_length))
  optional <- list(ko = multivalue_table(annotations, "KEGG_ko", "KO", strip_ko = TRUE),
                   pathway = multivalue_table(annotations, "KEGG_Pathway", "PATHWAY"),
                   module = multivalue_table(annotations, "KEGG_Module", "MODULE"),
                   cog = multivalue_table(annotations, "COG_category", "COG", split_cog = TRUE),
                   ec = multivalue_table(annotations, "EC", "EC"))
  tables <- c(tables, optional[vapply(optional, nrow, integer(1L)) > 0L])
  go_input <- multivalue_table(annotations, "GOs", "GO")
  valid_go <- grepl("^GO:[0-9]{7}$", go_input$GO)
  keep <- valid_go & go_input$GO %in% AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID")
  dropped <- go_input[!keep, , drop = FALSE]
  dropped$reason <- ifelse(!valid_go[!keep], "invalid_GO_ID", "absent_from_installed_GO.db")
  go <- go_input[keep, , drop = FALSE]
  go$EVIDENCE <- rep("IEA", nrow(go))
  if (nrow(go)) tables$go <- go

  # 3. 构建可安装的 OrgDB；临时目录只是 R 包的构建工作目录。
  stage <- tempfile(pattern = ".orgdb-build-", tmpdir = outdir)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  package_dir <- do.call(AnnotationForge::makeOrgPackage, c(tables, list(
    version = args$version, maintainer = args$maintainer, author = args$author, outputDir = stage,
    tax_id = args[["tax-id"]], genus = args$genus, species = args$species, goTable = if (nrow(go)) "go" else NULL)))
  package_name <- unname(read.dcf(file.path(package_dir, "DESCRIPTION"))[[1L, "Package"]])
  previous_dir <- getwd()
  on.exit(setwd(previous_dir), add = TRUE)
  setwd(stage)
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "build", "--no-build-vignettes", "--no-manual", shQuote(package_dir)))
  setwd(previous_dir)
  staged_tarball <- file.path(stage, paste0(package_name, "_", args$version, ".tar.gz"))
  if (status != 0L) quit(status = status)
  tarball <- file.path(outdir, basename(staged_tarball))
  stopifnot(file.copy(staged_tarball, tarball, overwrite = TRUE))
  stopifnot(file.copy(tarball, file.path(outdir, "custom_orgdb.tar.gz"), overwrite = TRUE))
  library_dir <- file.path(outdir, "R_Library")
  dir.create(library_dir, showWarnings = FALSE)
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", shQuote(paste0("--library=", library_dir)), shQuote(tarball)))
  if (status != 0L) quit(status = status)
  sqlite <- list.files(file.path(library_dir, package_name, "extdata"), pattern = "\\.sqlite$", full.names = TRUE)
  database <- AnnotationDbi::loadDb(sqlite[[1L]])

  # 4. 沿用案例：官方 groupGO 分别计算 BP、CC、MF 的二级分类。
  go_profile <- group_go_level2(database, coding_ids, go)
  write_tsv(go, file.path(outdir, "gene2go.tsv"))
  write_tsv(go_metadata(go), file.path(outdir, "go_term_names.tsv"))
  write_tsv(go_profile, file.path(outdir, "go_level2.tsv"))

  # 5. KEGG 分类：分母为可匹配到分类字典的 KEGG 基因，与案例一致。
  kegg_dictionary <- read_dictionary(args[["kegg-dictionary"]])
  kegg <- classify_kegg(optional$pathway, kegg_dictionary, coding_ids)
  write_tsv(kegg$annotations, file.path(outdir, "kegg_pathways.tsv"))
  write_tsv(kegg$classification, file.path(outdir, "kegg_classification.tsv"))
  write_tsv(kegg$unmapped, file.path(outdir, "kegg_unmapped.tsv"))

  # 6. 沿用案例的 COG 拆分类别和计数。
  cog_dictionary <- read_dictionary(args[["cog-dictionary"]])
  cog <- classify_cog(optional$cog, cog_dictionary, coding_ids)
  write_tsv(cog$annotations, file.path(outdir, "cog_annotations.tsv"))
  write_tsv(cog$classification, file.path(outdir, "cog_classification.tsv"))
  write_tsv(cog$unmapped, file.path(outdir, "cog_unmapped.tsv"))

  # 7. 注释覆盖率单独计算：已注释基因数 / 全部有代表蛋白的基因数。
  counts <- c(EggNOG = nrow(annotations), GO = length(unique(go$GID)), KEGG_KO = length(unique(optional$ko$GID)),
              KEGG_Pathway = length(unique(optional$pathway$GID)), COG = length(unique(optional$cog$GID)))
  write_tsv(data.frame(Database = names(counts), Annotated_Genes = unname(counts), Coding_Genes = length(coding_ids),
                       Percentage = percent(counts, length(coding_ids))), file.path(outdir, "annotation_stats.tsv"))
  stats <- c(coding_genes = length(coding_ids), annotated_genes = nrow(annotations), unannotated_coding_genes = sum(is.na(index)),
             go_input_mappings = nrow(go_input), go_retained_mappings = nrow(go), go_lost_mappings = nrow(dropped),
             go_input_terms = length(unique(go_input$GO)), go_lost_terms = length(unique(dropped$GO)),
             genes_with_GO = length(unique(go$GID)), vapply(optional, nrow, integer(1L)))
  write_tsv(data.frame(metric = names(stats), value = unname(stats)), file.path(outdir, "stats.tsv"))
  write_tsv(dropped, file.path(outdir, "go_dropped.tsv"))

  # 8. 留下简短方法说明；不生成 JSON 报告或版本记录。
  writeLines(c("GO evidence is IEA: computational transfer to query genes.",
    "GO level 2 uses clusterProfiler::groupGO(level=2) with all coding genes.",
    "KEGG classification Percentage uses dictionary-mapped KEGG genes.",
    "GO, COG and annotation_stats Percentage use all coding genes.",
    "Dropped GO terms and unmapped KEGG/COG categories are exported.",
    "Functional classification only; this is not an enrichment test."), file.path(outdir, "README.txt"))
  message("[OK] OrgDb and functional classifications: ", outdir)
}

# 以下函数只做注释拆分和分类。
# 分类/注释表继续用空字符串表示缺失，保持原科学输出；不要改用公共 write_tsv 的 "NA"。
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
percent <- function(count, total) if (total > 0L) 100 * count / total else rep(0, length(count))

validate_annotation_ids <- function(protein_map, annotations) {
  if (!all(c("gene_id", "source_id", "aa_length") %in% names(protein_map)) ||
      anyDuplicated(names(protein_map)) || !nrow(protein_map)) stop("蛋白映射缺少必要列或数据。")
  ids <- protein_map$gene_id
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("蛋白映射的 gene_id 必须非空且唯一。")
  queries <- annotations$query
  if (anyNA(queries) || any(!nzchar(trimws(queries))) || anyDuplicated(queries))
    stop("eggNOG 的 query 必须非空且唯一。")
  unknown <- setdiff(queries, ids)
  if (length(unknown)) stop("eggNOG query 与蛋白映射不一致：", paste(head(unknown), collapse = ", "))
  ids
}

read_emapper <- function(path) {
  connection <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(connection))
  lines <- readLines(connection, warn = FALSE, encoding = "UTF-8")
  # 官方文件的表头以 #query 开始；其余 # 行是软件说明。
  positions <- grep("^#query\t", lines)
  if (length(positions) != 1L) stop("eggNOG 注释需要且只能有一个 #query 表头。")
  header <- sub("^#", "", lines[positions])
  body <- lines[nzchar(lines) & !startsWith(lines, "#")]
  records <- read.delim(text = paste(c(header, body), collapse = "\n"), sep = "\t", quote = "",
                        comment.char = "", colClasses = "character", check.names = FALSE,
                        fill = FALSE, row.names = NULL, na.strings = character())
  if (anyDuplicated(names(records)) || names(records)[1L] != "query" ||
      !"Preferred_name" %in% names(records)) stop("eggNOG 表头或数据列数不合法。")
  records
}

is_value <- function(value) !is.na(value) & nzchar(value) & !value %in% c("-", "NA")

multivalue_table <- function(annotations, source, destination, strip_ko = FALSE, split_cog = FALSE) {
  empty <- data.frame(GID = character(), value = character(), stringsAsFactors = FALSE)
  names(empty)[[2L]] <- destination
  if (!source %in% names(annotations) || !nrow(annotations)) return(empty)
  selected <- which(is_value(annotations[[source]]))
  parts <- lapply(selected, function(i) {
    value <- annotations[[source]][[i]]
    values <- strsplit(value, ",", fixed = TRUE)[[1L]]
    if (split_cog) values <- unlist(lapply(values, function(token) {
      # The official v7 fixture also has COG IDs here; these are not category letters.
      if (grepl("^COG[0-9]+$", token)) token else strsplit(token, "", fixed = TRUE)[[1L]]
    }), use.names = FALSE)
    values <- values[is_value(values)]
    if (strip_ko) values <- sub("^ko:", "", values)
    data.frame(GID = rep(annotations$query[[i]], length(values)), value = values, stringsAsFactors = FALSE)
  })
  if (!length(parts)) return(empty)
  table <- unique(do.call(rbind, parts))
  names(table)[[2L]] <- destination
  rownames(table) <- NULL
  table
}


go_metadata <- function(go) {
  empty <- data.frame(GO = character(), Description = character(), Ontology = character())
  if (!nrow(go)) return(empty)
  result <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = sort(unique(go$GO)),
                                                  keytype = "GOID", columns = c("TERM", "ONTOLOGY")))
  names(result) <- c("GO", "Description", "Ontology")
  result <- unique(result)
  result[order(result$Ontology, result$GO), , drop = FALSE]
}


group_go_level2 <- function(database, coding_ids, go) {
  empty <- data.frame(ID = character(), Description = character(), Count = integer(),
                      GeneRatio = character(), GeneIDs = character(), Ontology = character(),
                      Level = integer(), Percentage = numeric())
  if (!nrow(go)) return(empty)
  present <- unique(go_metadata(go)$Ontology)
  do.call(rbind, lapply(c("BP", "CC", "MF"), function(ontology) {
    # groupGO cannot query an ontology with no GOALL keys in this OrgDb.
    if (!ontology %in% present) return(empty)
    x <- as.data.frame(clusterProfiler::groupGO(gene = coding_ids, OrgDb = database, keyType = "GID",
                                               ont = ontology, level = 2, readable = FALSE))
    names(x)[names(x) == "geneID"] <- "GeneIDs"
    x$Ontology <- rep(ontology, nrow(x))
    x$Level <- rep(2L, nrow(x))
    x$Percentage <- percent(x$Count, length(coding_ids))
    x
  }))
}

read_dictionary <- function(path) {
  read.delim(path, sep = "\t", quote = "", comment.char = "", colClasses = "character", na.strings = character())
}

classify_kegg <- function(pathway, dictionary, coding_ids) {
  # Mapper 5 uses ko/map prefixes; official mapper 7 can emit bare five-digit IDs.
  rows <- unique(data.frame(GID = pathway$GID, Raw_Pathway = pathway$PATHWAY,
                            Pathway = sub("^(map|ko)?([0-9]{5})$", "ko\\2", pathway$PATHWAY)))
  matched <- match(rows$Pathway, dictionary$Pathway)
  for (name in setdiff(names(dictionary), "Pathway")) rows[[name]] <- dictionary[[name]][matched]
  rows$Mapping_Status <- ifelse(is.na(matched), "unmapped", "mapped")
  rows <- rows[order(rows$GID, rows$Pathway, rows$Raw_Pathway), , drop = FALSE]
  # Derive the unknown table from the sorted status, avoiding raw/canonical duplicate counts.
  unmapped <- rows[rows$Mapping_Status == "unmapped", , drop = FALSE]
  known <- unique(rows[rows$Mapping_Status == "mapped", c("GID", "Pathway_Class", "Pathway_Subclass"), drop = FALSE])
  annotated_genes <- length(unique(known$GID))
  classification <- data.frame(Pathway_Class = character(), Pathway_Subclass = character(), Count = integer(),
                               Coding_Genes = integer(), Annotated_Genes = integer(), Percentage = numeric(), GeneIDs = character())
  if (nrow(known)) {
    categories <- unique(known[c("Pathway_Class", "Pathway_Subclass")])
    categories <- categories[order(categories$Pathway_Class, categories$Pathway_Subclass), , drop = FALSE]
    classification <- do.call(rbind, lapply(seq_len(nrow(categories)), function(i) {
      genes <- coding_ids[coding_ids %in% known$GID[known$Pathway_Class == categories$Pathway_Class[[i]] &
                                                    known$Pathway_Subclass == categories$Pathway_Subclass[[i]]]]
      data.frame(categories[i, , drop = FALSE], Count = length(genes), Coding_Genes = length(coding_ids), Annotated_Genes = annotated_genes,
                 Percentage = percent(length(genes), annotated_genes), GeneIDs = paste(genes, collapse = "/"))
    }))
  }
  list(annotations = rows, classification = classification, unmapped = unmapped)
}


classify_cog <- function(cog, dictionary, coding_ids) {
  rows <- unique(cog)
  matched <- match(rows$COG, dictionary$COG)
  rows$COG_Name <- dictionary$COG_Name[matched]
  rows$COG_Class <- dictionary$COG_Class[matched]
  rows$Mapping_Status <- ifelse(is.na(matched), "unmapped", "mapped")
  rows <- rows[order(rows$COG, rows$GID), , drop = FALSE]
  classification <- data.frame(COG = character(), COG_Name = character(), COG_Class = character(),
                               Mapping_Status = character(), Count = integer(), Coding_Genes = integer(),
                               Percentage = numeric(), GeneIDs = character())
  if (nrow(rows)) classification <- do.call(rbind, lapply(sort(unique(rows$COG)), function(category) {
    selected <- rows[rows$COG == category, , drop = FALSE]
    genes <- coding_ids[coding_ids %in% selected$GID]
    data.frame(selected[1L, c("COG", "COG_Name", "COG_Class", "Mapping_Status"), drop = FALSE],
               Count = length(genes), Coding_Genes = length(coding_ids),
               Percentage = percent(length(genes), length(coding_ids)), GeneIDs = paste(genes, collapse = "/"))
  }))
  list(annotations = rows, classification = classification,
       unmapped = rows[rows$Mapping_Status == "unmapped", , drop = FALSE])
}




if (sys.nframe() == 0L) main()
