#!/usr/bin/env Rscript
# WGCNA 关键模块与候选基因筛选：只读已有结果，不修改建网、性状关联或差异分析。
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
opt <- parse_cli_args(commandArgs(TRUE), defaults = list("wgcna-dir" = "results/wgcna",
  "annotation-root" = "results/annotations", outdir = "results/wgcna/hub"),
  allowed = c("plot-config", "wgcna-dir", "de-results", "annotation-root", "kegg-dictionary", "outdir"))
if (is.null(opt[["plot-config"]]) || is.null(opt[["de-results"]])) stop("需要 --plot-config 和 --de-results。")

# 01 默认阈值兼容没有 hub 段的旧项目。手选模块只跳过模块阈值，不改变候选基因阈值。
defaults <- list(enabled = TRUE, traits = list(), module_min_abs_r = 0.6, module_padj = 0.05,
  modules = list(), min_abs_mm = 0.8, min_abs_gs = 0.2, deg_comparisons = list(),
  deg_padj = 0.05, deg_min_abs_log2fc = 1, enrichment = TRUE, annotation_source = "eggnog5")
config <- yaml::read_yaml(opt[["plot-config"]])
hub <- utils::modifyList(defaults, config$wgcna$hub %||% list())
if (isTRUE(config$annotation_mode %in% c("eggnog5", "eggnog7")))
  hub$annotation_source <- config$annotation_mode
for (key in c("module_min_abs_r", "module_padj", "min_abs_mm", "min_abs_gs", "deg_padj", "deg_min_abs_log2fc")) {
  value <- hub[[key]]
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 ||
      (key != "deg_min_abs_log2fc" && value > 1)) stop("wgcna.hub 阈值不合法：", key)
}
for (key in c("enabled", "enrichment")) {
  if (!is.logical(hub[[key]]) || length(hub[[key]]) != 1L || is.na(hub[[key]])) stop("需要 true/false：", key)
}
for (key in c("traits", "modules", "deg_comparisons")) {
  value <- hub[[key]]
  if (!(is.list(value) || is.character(value)) ||
      (length(value) && any(!vapply(value, function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x), TRUE)))) {
    stop("wgcna.hub.", key, " 必须是名称列表。")
  }
  hub[[key]] <- unique(as.character(unlist(value)))
}
if (!hub$annotation_source %in% c("eggnog5", "eggnog7")) stop("注释来源只能是 eggnog5 / eggnog7。")
style <- read_plot_settings(opt[["plot-config"]])
suppressPackageStartupMessages(library(ggplot2))
require_columns <- function(x, columns, label) {
  if (anyDuplicated(names(x)) || !all(columns %in% names(x))) stop(label, " 缺少列：", paste(setdiff(columns, names(x)), collapse = ", "))
}
number <- function(x) suppressWarnings(as.numeric(x))
read_network <- function(name) read_tsv(file.path(opt[["wgcna-dir"]], name))
assoc <- read_network("module_trait_correlations.tsv")
mm <- read_network("gene_module_membership.tsv")
gs <- read_network("gene_trait_significance.tsv")
genes <- read_network("module_genes.tsv")
require_columns(assoc, c("module", "trait", "correlation", "pvalue", "padj"), "模块关联表")
require_columns(genes, c("gene_id", "module"), "模块基因表")
for (x in list(genes, mm, gs)) {
  require_columns(x, "gene_id", "基因表")
  if (anyDuplicated(x$gene_id) || any(!nzchar(x$gene_id))) stop("基因表 gene_id 为空或重复。")
  if (!setequal(genes$gene_id, x$gene_id)) stop("MM/GS 与网络基因集合不一致。")
}
mm <- mm[match(genes$gene_id, mm$gene_id), , drop = FALSE]
gs <- gs[match(genes$gene_id, gs$gene_id), , drop = FALSE]
if (anyDuplicated(assoc[c("module", "trait")])) stop("模块×性状记录重复。")
if (length(setdiff(hub$traits, unique(assoc$trait)))) stop("指定的性状不存在。")
if (length(setdiff(hub$modules, setdiff(unique(assoc$module), "grey")))) stop("指定模块不存在或为 grey。")
selected <- data.frame(module = assoc$module, trait = assoc$trait,
  r = number(assoc$correlation), p = number(assoc$pvalue), padj = number(assoc$padj))
keep <- selected$module != "grey"
if (length(hub$traits)) keep <- keep & selected$trait %in% hub$traits
if (length(hub$modules)) {
  keep <- keep & selected$module %in% hub$modules
  message("使用手选模块：不要求模块 r/padj 通过自动门槛，请自行核对显著性。")
} else keep <- keep & is.finite(selected$r) & abs(selected$r) >= hub$module_min_abs_r &
  is.finite(selected$padj) & selected$padj < hub$module_padj
selected <- selected[keep, , drop = FALSE]
selected <- selected[order(selected$trait, selected$padj, selected$module), , drop = FALSE]

# 02 DEG 只是附加标记；不要求候选基因必须差异表达，不以 DEG 重建网络。
de <- read_tsv(opt[["de-results"]])
require_columns(de, c("gene_id", "contrast_id", "padj", "log2FoldChange"), "合并差异表")
if (length(setdiff(hub$deg_comparisons, unique(de$contrast_id)))) stop("指定的 DEG 比较不存在。")
lfc <- number(de[[lfc_column(de, config$differential_expression$lfc_source)]])
pass <- is.finite(number(de$padj)) & number(de$padj) < hub$deg_padj &
  is.finite(lfc) & abs(lfc) >= hub$deg_min_abs_log2fc
if (length(hub$deg_comparisons)) pass <- pass & de$contrast_id %in% hub$deg_comparisons
hits <- unique(de[pass, c("gene_id", "contrast_id"), drop = FALSE])
deg_labels <- vapply(split(hits$contrast_id, hits$gene_id), function(x) paste(sort(unique(x)), collapse = ";"), "")
rm(de, hits, pass)

# 03 可选描述：官方 eggNOG 表头以 #query 开头；缺少注释保留空值，不删除候选基因。
annotation_dir <- file.path(opt[["annotation-root"]], hub$annotation_source)
annotation <- data.frame(gene_id = character(), Preferred_name = character(), Description = character(), KEGG_ko = character())
annotation_path <- file.path(annotation_dir, "genes.emapper.annotations")
if (file.exists(annotation_path)) {
  connection <- file(annotation_path, "r")
  skip <- 0L
  repeat {
    line <- readLines(connection, n = 1L, warn = FALSE)
    if (!length(line) || startsWith(line, "#query\t")) break
    skip <- skip + 1L
  }
  close(connection)
  if (!length(line)) stop("eggNOG 注释缺少 #query 表头。")
  header <- strsplit(sub("^#", "", line), "\t", fixed = TRUE)[[1L]]
  # 表头单独保存；数据区忽略官方文件结尾的 ## 说明行。
  raw <- read.delim(annotation_path, skip = skip + 1L, header = FALSE, col.names = header,
    colClasses = "character", check.names = FALSE, quote = "", comment.char = "#",
    na.strings = character(), fill = FALSE)
  require_columns(raw, c("query", "Preferred_name", "KEGG_ko"), "eggNOG 注释")
  # eggNOG 7（mapper v3）的 22 列输出没有 Description 列；缺失时留空，候选表的列保持一致。
  if (!"Description" %in% names(raw)) raw$Description <- ""
  annotation <- raw[, c("query", "Preferred_name", "Description", "KEGG_ko")]
  names(annotation)[1L] <- "gene_id"
  if (anyDuplicated(annotation$gene_id)) stop("eggNOG query 重复，不能唯一附加描述。")
} else message("未发现可选 eggNOG 注释；候选表仍输出，描述列留空。")

# 04 固定表头；没有模块或候选时也写空表并正常结束。
out <- opt$outdir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv(selected, file.path(out, "selected_modules.tsv"))
empty_candidates <- data.frame(trait = character(), module = character(), gene_id = character(),
  MM = numeric(), MM_p = numeric(), GS = numeric(), GS_p = numeric(), is_DEG = logical(),
  DEG_comparisons = character(), Preferred_name = character(), Description = character(), KEGG_ko = character())
summary <- data.frame(trait = character(), module = character(), module_genes = integer(), candidates = integer(), DEG_candidates = integer())
all_candidates <- list()
# 文件名逐个字符编码，避免不同性状中的标点被替换后覆盖同一文件。
safe_name <- function(x) paste(vapply(utf8ToInt(enc2utf8(x)), function(n) {
  ch <- intToUtf8(n)
  if (grepl("^[A-Za-z0-9.-]$", ch)) ch else sprintf("_%X_", n)
}, ""), collapse = "")
for (i in seq_len(nrow(selected))) {
  module <- selected$module[i]; trait <- selected$trait[i]
  cols_mm <- c(paste0("MM.", module), paste0("p.MM.", module))
  cols_gs <- c(paste0("GS.", trait), paste0("p.GS.", trait))
  require_columns(mm, cols_mm, "MM 表"); require_columns(gs, cols_gs, "GS 表")
  idx <- which(genes$module == module)
  values <- data.frame(gene_id = genes$gene_id[idx], MM = number(mm[[cols_mm[1L]]][idx]),
    MM_p = number(mm[[cols_mm[2L]]][idx]), GS = number(gs[[cols_gs[1L]]][idx]), GS_p = number(gs[[cols_gs[2L]]][idx]))
  values$is_hub <- is.finite(values$MM) & is.finite(values$GS) & abs(values$MM) >= hub$min_abs_mm & abs(values$GS) >= hub$min_abs_gs
  candidate <- values[values$is_hub, setdiff(names(values), "is_hub"), drop = FALSE]
  candidate$is_DEG <- candidate$gene_id %in% names(deg_labels)
  candidate$DEG_comparisons <- unname(deg_labels[candidate$gene_id])
  candidate$DEG_comparisons[is.na(candidate$DEG_comparisons)] <- ""
  descriptions <- annotation[match(candidate$gene_id, annotation$gene_id), -1L, drop = FALSE]
  descriptions[is.na(descriptions) | descriptions == "-"] <- ""
  candidate <- cbind(data.frame(trait = rep(trait, nrow(candidate)), module = rep(module, nrow(candidate))), candidate, descriptions)
  candidate <- candidate[order(-abs(candidate$MM), -abs(candidate$GS), candidate$gene_id), , drop = FALSE]
  prefix <- paste0("hub_", safe_name(trait), "_", safe_name(module))
  write_tsv(candidate, file.path(out, paste0(prefix, ".tsv")))
  all_candidates[[i]] <- candidate
  summary[i, ] <- list(trait, module, length(idx), nrow(candidate), sum(candidate$is_DEG))
  plot <- ggplot(values, aes(abs(MM), abs(GS))) + geom_point(aes(colour = is_hub), size = 1.2, alpha = 0.65) +
    scale_colour_manual(values = c("FALSE" = "#BDBDBD", "TRUE" = "#B2182B"), name = "Candidate") +
    geom_vline(xintercept = hub$min_abs_mm, linetype = "dashed", linewidth = 0.3) +
    geom_hline(yintercept = hub$min_abs_gs, linetype = "dashed", linewidth = 0.3) +
    labs(x = "|MM|", y = "|GS|", title = paste(trait, module, sep = " / "),
      subtitle = sprintf("Module r = %.3f; BH = %.3g; candidates = %d", selected$r[i], selected$padj[i], nrow(candidate))) + paper_theme(style)
  save_paper_plot(file.path(out, paste0(prefix, ".pdf")), plot, style)
}
write_tsv(if (length(all_candidates)) do.call(rbind, all_candidates) else empty_candidates, file.path(out, "all_candidates.tsv"))
write_tsv(summary, file.path(out, "summary.tsv"))
write_tsv(data.frame(gene_id = genes$gene_id), file.path(out, "network_universe.tsv"))

# 05 整个模块（不是候选子集）富集；相同模块多个性状只算一次。全网络为背景起点。
# 与 run_enrichment.R 同口径：GO 用 OrgDb 的 GOALL（传播祖先）调用 enrichGO，KEGG 用本地映射调用 enricher；
# BH 校正、基因集大小 10–500 一致，不访问网络。背景起点为全部建网基因，再与各本体/KEGG 可注释基因求交。
empty_enrichment <- function() data.frame(ID = character(), Description = character(), GeneRatio = character(),
  BgRatio = character(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())
enrich_summary <- data.frame(module = character(), analysis = character(), background_genes = integer(),
  foreground_genes = integer(), tested_terms = integer(), significant_terms = integer(), status = character())
if (hub$enrichment && nrow(selected)) {
  suppressPackageStartupMessages(library(clusterProfiler))
  org <- file.path(annotation_dir, "orgdb")
  kegg <- read_tsv(file.path(org, "kegg_pathways.tsv"))
  dictionary <- read_tsv(opt[["kegg-dictionary"]])
  require_columns(kegg, c("GID", "Pathway"), "KEGG 映射")
  require_columns(dictionary, c("Pathway", "Pathway_Name"), "KEGG 名称")
  canonical <- kegg_ko_id
  kegg <- kegg[grepl("^(ko|map)?[0-9]{5}$", kegg$Pathway), , drop = FALSE]
  kegg$Pathway <- canonical(kegg$Pathway); dictionary$Pathway <- canonical(dictionary$Pathway)
  kegg_map <- unique(kegg[, c("Pathway", "GID"), drop = FALSE])
  kegg_names <- unique(dictionary[, c("Pathway", "Pathway_Name")])
  # GO 背景：OrgDb 的 GOALL/ONTOLOGYALL（含祖先），并排除当前 GO.db 中不存在的 GO ID，与 run_enrichment.R 相同。
  sqlite <- list.files(file.path(org, "R_Library"), pattern = "\\.sqlite$", recursive = TRUE, full.names = TRUE)
  if (length(sqlite) != 1L) stop("orgdb/R_Library 中必须恰有一个 SQLite 数据库。")
  database <- AnnotationDbi::loadDb(sqlite[[1L]])
  if (!"GID" %in% AnnotationDbi::keytypes(database)) stop("OrgDB 缺少 GID 键。")
  go_background <- setNames(rep(list(character()), 3L), paste0("GO_", c("BP", "CC", "MF")))
  if (all(c("GOALL", "ONTOLOGYALL") %in% AnnotationDbi::columns(database))) {
    known <- intersect(genes$gene_id, AnnotationDbi::keys(database, keytype = "GID"))
    if (length(known)) {
      go_all <- suppressMessages(AnnotationDbi::select(database, keys = known, keytype = "GID",
        columns = c("GOALL", "ONTOLOGYALL")))
      terms <- AnnotationDbi::Ontology(GO.db::GOTERM)
      for (ontology in c("BP", "CC", "MF")) {
        annotated <- go_all$GID[!is.na(go_all$GOALL) & go_all$GOALL %in% names(terms)[terms == ontology] &
                                  !is.na(go_all$ONTOLOGYALL) & go_all$ONTOLOGYALL == ontology]
        go_background[[paste0("GO_", ontology)]] <- genes$gene_id[genes$gene_id %in% annotated]
      }
    }
  }
  analyses <- c(names(go_background), "KEGG")
  for (module in unique(selected$module)) for (analysis in analyses) {
    destination <- file.path(out, "enrichment", safe_name(module), analysis)
    dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    background <- if (analysis == "KEGG") intersect(genes$gene_id, kegg_map$GID) else go_background[[analysis]]
    foreground <- intersect(genes$gene_id[genes$module == module], background)
    write_tsv(data.frame(gene_id = background), file.path(destination, "background.tsv"))
    write_tsv(data.frame(gene_id = foreground), file.path(destination, "foreground.tsv"))
    result <- empty_enrichment()
    status <- if (!length(background)) "no_annotation" else if (!length(foreground)) "empty_foreground" else "ok"
    if (status == "ok") {
      fit <- if (analysis == "KEGG") {
        clusterProfiler::enricher(gene = foreground, universe = background, TERM2GENE = kegg_map,
          TERM2NAME = kegg_names, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
          minGSSize = 10, maxGSSize = 500)
      } else {
        clusterProfiler::enrichGO(gene = foreground, universe = background, OrgDb = database,
          keyType = "GID", ont = sub("GO_", "", analysis), readable = FALSE, pAdjustMethod = "BH",
          pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500)
      }
      if (!is.null(fit) && nrow(fit@result)) result <- fit@result[, names(result), drop = FALSE]
      if (!nrow(result)) status <- "no_tested_terms"
    }
    significant <- result[is.finite(result$p.adjust) & result$p.adjust < 0.05, , drop = FALSE]
    significant <- significant[order(significant$p.adjust, significant$pvalue, significant$ID), , drop = FALSE]
    write_tsv(result, file.path(destination, "all.tsv"))
    write_tsv(significant, file.path(destination, "significant.tsv"))
    shown <- utils::head(significant, 20L)
    plot <- if (nrow(shown)) {
      shown$label <- make.unique(paste(shown$Description, shown$ID, sep = " | "))
      shown$label <- factor(shown$label, levels = rev(shown$label))
      ggplot(shown, aes(-log10(pmax(p.adjust, .Machine$double.xmin)), label, size = Count, colour = p.adjust)) +
        geom_point() + labs(x = "-log10(BH adjusted P)", y = NULL, title = paste(module, analysis)) + paper_theme(style)
    } else paper_message("No significant enrichment terms (BH < 0.05).", style, paste(module, analysis))
    save_paper_plot(file.path(destination, "dotplot.pdf"), plot, style, height_mm = max(120, nrow(shown) * 6 + 35))
    enrich_summary[nrow(enrich_summary) + 1L, ] <- list(module, analysis, length(background), length(foreground), nrow(result), nrow(significant), status)
  }
}
write_tsv(enrich_summary, file.path(out, "enrichment_summary.tsv"))
message_text <- if (!nrow(selected)) "没有模块通过筛选；空表为正常结果，不自动放宽阈值。" else
  sprintf("筛选完成：%d 个模块×性状组合，%d 个不重复候选基因。", nrow(selected), length(unique(unlist(lapply(all_candidates, `[[`, "gene_id")))))
writeLines(c(message_text,
  "selected_modules.tsv: module/trait/r/p/padj；padj 沿用全部非灰模块×全部性状的BH值。",
  "手选 modules 非空时跳过模块 r/padj 门槛；请自行检查关联证据。",
  "hub_<trait>_<module>.tsv / all_candidates.tsv: MM和GS保留符号；MM_p、GS_p为未校正P值。",
  "候选要求同模块基因同时满足 |MM|>=min_abs_mm 和 |GS|>=min_abs_gs；不额外按基因P值筛选。",
  "is_DEG: 任一所选比较 padj<deg_padj 且 |log2FC|>=deg_min_abs_log2fc；DEG_comparisons以分号分隔。",
  "非DEG也可为候选；DE模型过滤可能让网络基因没有差异检验结果，FALSE不等于证明不差异。",
  "Preferred_name/Description/KEGG_ko为所选eggNOG版本预测注释，缺失留空。",
  "散点图显示同模块全部基因的|MM|和|GS|，红色为候选；表格仍保留正负号。",
  "summary.tsv汇总每对候选数和DEG候选数；all_candidates同基因可因不同性状重复。",
  "enrichment/<module>/{GO_BP,GO_CC,GO_MF,KEGG}: 整个模块富集，不是候选子集；同模块只算一次。",
  "背景起点为network_universe.tsv全部建网基因（含grey），实际背景取对应本体/KEGG可注释交集。",
  "GO使用OrgDb的GOALL（传播祖先）调用enrichGO，与主富集（模块10）口径一致。",
  "富集每模块每本体独立BH；minGSSize=10、maxGSSize=500、显著p.adjust<0.05，dotplot最多20项。",
  "关联与hub筛选属于探索性候选优先级，不证明调控、因果或网络枢纽；需结合生物学和实验验证。",
  "遮荫和时间可能共同驱动相关；unsigned网络内正负相关基因均可出现。",
  "下一步：选实际模块填wgcna.cytoscape.modules，再运行run.sh --wgcna-export-only。"), file.path(out, "README.txt"))
message(message_text)
