# 单比较和交集富集共享基因筛选、注释匹配、背景和多重检验逻辑。
require_columns <- function(x, columns, label) {
  if (anyDuplicated(names(x)) || !all(columns %in% names(x))) stop(label, " 列不合法：需要 ", paste(columns, collapse = ", "))
}
numeric_column <- function(x, label) {
  value <- suppressWarnings(as.numeric(x))
  if (any(is.na(value) & !x %in% c("", "NA", "NaN"))) stop(label, " 含非数值内容。")
  value
}
gene_table <- function(ids) data.frame(gene_id = ids, stringsAsFactors = FALSE)
empty_result <- function() data.frame(ID = character(), Description = character(), GeneRatio = character(),
  BgRatio = character(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
  geneID = character(), Count = integer(), stringsAsFactors = FALSE)

enrichment_sets <- function(de, id, source, gene_padj, gene_lfc) {
  require_columns(de, c("gene_id", "padj", "log2FoldChange"), id)
  if (any(!nzchar(de$gene_id) | de$gene_id == "NA") || anyDuplicated(de$gene_id)) stop("gene_id 必须非空且唯一：", id)
  padj <- numeric_column(de$padj, paste(id, "padj"))
  lfc_name <- lfc_column(de, source)
  lfc <- numeric_column(de[[lfc_name]], paste(id, lfc_name))
  if (any(is.finite(padj) & (padj < 0 | padj > 1))) stop("padj 必须在 0–1 之间：", id)
  eligible <- is.finite(padj) & is.finite(lfc)
  selected <- eligible & padj < gene_padj & abs(lfc) >= gene_lfc & lfc != 0
  list(background = which(eligible), all = which(selected),
       up = which(selected & lfc > 0), down = which(selected & lfc < 0))
}

run_ora <- function(opt, eligible, modes) {
  # 02 从同一个 OrgDB 的 GOALL 传播注释取各本体背景；没有 GO 表也是合法空注释。
  sqlite <- list.files(opt[["orgdb-library"]], pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
  if (length(sqlite) != 1L) stop("orgdb-library 中必须恰有一个 SQLite 数据库。")
  database <- AnnotationDbi::loadDb(sqlite[[1L]])
  if (!"GID" %in% AnnotationDbi::keytypes(database)) stop("OrgDB 缺少 GID 键。")
  org_ids <- AnnotationDbi::keys(database, keytype = "GID")
  known <- intersect(eligible, org_ids)
  if (length(eligible) && !length(known)) stop("差异分析背景与 OrgDB 没有共同基因，请核对 gene_id 和注释来源。")
  backgrounds <- setNames(rep(list(character()), 3L), paste0("GO_", c("BP", "CC", "MF")))
  if (all(c("GOALL", "ONTOLOGYALL") %in% AnnotationDbi::columns(database))) {
    if (length(known)) {
      go <- suppressMessages(AnnotationDbi::select(database, keys = known, keytype = "GID",
        columns = c("GOALL", "ONTOLOGYALL")))
      # enrichGO 使用安装的 GO.db；与其相同地排除不在该版本中的 GO ID。
      terms <- AnnotationDbi::Ontology(GO.db::GOTERM)
      for (ontology in c("BP", "CC", "MF")) {
        annotated <- go$GID[!is.na(go$GOALL) & go$GOALL %in% names(terms)[terms == ontology] &
                             !is.na(go$ONTOLOGYALL) & go$ONTOLOGYALL == ontology]
        backgrounds[[paste0("GO_", ontology)]] <- eligible[eligible %in% annotated]
      }
    }
  }

  # 03 KEGG 只规范化 ID 并去重；分类字典缺失名称不影响通路参加统计。
  canonical <- function(x) {
    if (any(!grepl("^(ko|map)?[0-9]{5}$", x))) stop("KEGG Pathway 必须是 ko/map 前缀或五位数字。")
    kegg_ko_id(x)
  }
  kegg <- read_tsv(opt[["kegg-mapping"]])
  require_columns(kegg, c("GID", "Pathway"), "KEGG 映射")
  if (any(!nzchar(kegg$GID) | kegg$GID == "NA")) stop("KEGG GID 不可为空。")
  if (length(setdiff(kegg$GID, org_ids))) stop("KEGG 映射包含 OrgDB 中不存在的 GID。")
  kegg <- unique(data.frame(Pathway = canonical(kegg$Pathway), GID = kegg$GID))
  dictionary <- read_tsv(opt[["kegg-dictionary"]])
  require_columns(dictionary, c("Pathway", "Pathway_Name"), "KEGG 字典")
  dictionary$Pathway <- canonical(dictionary$Pathway)
  pathways <- unique(kegg$Pathway)
  descriptions <- dictionary$Pathway_Name[match(pathways, dictionary$Pathway)]
  missing_name <- is.na(descriptions) | !nzchar(descriptions) | descriptions == "NA"
  descriptions[missing_name] <- pathways[missing_name]
  term_names <- data.frame(Pathway = pathways, Description = descriptions)
  backgrounds$KEGG <- eligible[eligible %in% kegg$GID]

  # 04 每种分析的背景在三种方向间固定；BH 在每次调用内单独校正。
  if (!dir.exists(opt$outdir) && !dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)) {
    stop("无法创建新输出目录：", opt$outdir)
  }
  write_tsv(gene_table(eligible), file.path(opt$outdir, "background.DE.tsv"))
  for (analysis in names(backgrounds))
    write_tsv(gene_table(backgrounds[[analysis]]), file.path(opt$outdir, paste0("background.", analysis, ".tsv")))
  summary <- list()
  for (mode in names(modes)) {
    input <- modes[[mode]]
    dir.create(file.path(opt$outdir, mode), showWarnings = FALSE)
    write_tsv(input, file.path(opt$outdir, mode, "genes.tsv"))
    for (analysis in names(backgrounds)) {
      out <- file.path(opt$outdir, mode, analysis)
      dir.create(out, showWarnings = FALSE)
      background <- backgrounds[[analysis]]
      foreground <- input$gene_id[input$gene_id %in% background]
      write_tsv(gene_table(foreground), file.path(out, "foreground.tsv"))
      result <- empty_result()
      status <- if (!length(background)) "no_annotation" else if (!length(foreground)) "empty_foreground" else "ok"
      if (status == "ok") {
        fit <- if (analysis == "KEGG") {
          clusterProfiler::enricher(gene = foreground, universe = background, TERM2GENE = kegg,
            TERM2NAME = term_names, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
            minGSSize = opt[["min-gs-size"]], maxGSSize = opt[["max-gs-size"]])
        } else {
          clusterProfiler::enrichGO(gene = foreground, universe = background, OrgDb = database,
            keyType = "GID", ont = sub("GO_", "", analysis), readable = FALSE,
            pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
            minGSSize = opt[["min-gs-size"]], maxGSSize = opt[["max-gs-size"]])
        }
        # 官方只检验前景命中的 term；直接取 result，完整保留 p/q=NA 或不显著的检验行。
        if (!is.null(fit) && nrow(fit@result)) result <- fit@result[, names(result), drop = FALSE]
        if (!nrow(result)) status <- "no_tested_terms"
      }
      significant <- result[is.finite(result$p.adjust) & result$p.adjust < opt[["p-adjust-cutoff"]], , drop = FALSE]
      write_tsv(result, file.path(out, "all.tsv"))
      write_tsv(significant, file.path(out, "significant.tsv"))
      summary[[length(summary) + 1L]] <- data.frame(mode = mode, analysis = analysis,
        eligible_de_genes = length(eligible), matched_orgdb_genes = length(known),
        unmatched_ids = length(eligible) - length(known), without_annotation = length(known) - length(background),
        input_genes = nrow(input), background_genes = length(background),
        foreground_genes = length(foreground), tested_terms = nrow(result), significant_terms = nrow(significant), status = status)
    }
  }
  write_tsv(do.call(rbind, summary), file.path(opt$outdir, "summary.tsv"))
}
