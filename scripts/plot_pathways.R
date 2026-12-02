#!/usr/bin/env Rscript
# 只读模块11统计表；原生KEGG底图和热图分别输出，不改变LFC符号。
# Pathview内部data(bods)依赖包已attach，不能仅用命名空间调用。
suppressPackageStartupMessages(library(pathview))
source_files <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) "" else frame$ofile, "")
source_files <- source_files[nzchar(source_files)]
script_file <- if (length(source_files)) tail(source_files, 1L) else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

read_pathway_table <- function(path) {
  read.delim(path, sep = "\t", quote = "", comment.char = "", colClasses = "character",
             check.names = FALSE, na.strings = c("", "NA"), fill = FALSE)
}

wrap_pathway_label <- function(text, width = 42L) {
  vapply(text, function(label) {
    words <- strsplit(label, "[[:space:]]+")[[1L]]
    words <- vapply(words, function(word) paste(substring(word,
      seq.int(1L, max(1L, nchar(word)), width),
      seq.int(1L, max(1L, nchar(word)), width) + width - 1L), collapse = " "), "")
    paste(strwrap(paste(words, collapse = " "), width = width), collapse = "\n")
  }, "")
}

# 一个完整目录作为缓存单元；并发任务不会读到尚未写完的文件。
pathway_cache <- function(pathway, cache) {
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  cache <- normalizePath(cache)
  destination <- file.path(cache, pathway)
  validate <- function(path) {
    nodes <- pathview::node.info(file.path(path, paste0(pathway, ".xml")))
    image <- png::readPNG(file.path(path, paste0(pathway, ".png")))
    if (!length(nodes$type) || length(dim(image)) < 2L) stop("KEGG缓存内容无效：", path)
  }
  if (dir.exists(destination)) {
    return(destination)
  }
  temporary <- tempfile(paste0(".", pathway, "-"), tmpdir = cache)
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  status <- pathview::download.kegg(pathway.id = sub("^ko", "", pathway), species = "ko",
                                   kegg.dir = temporary, file.type = c("xml", "png"))
  if (length(status) != 1L || is.na(status) || status != "succeed")
    stop("KEGG底图下载失败：", pathway)
  validate(temporary)
  if (!dir.exists(destination) && !file.rename(temporary, destination) && !dir.exists(destination))
    stop("不能原子写入KEGG缓存：", destination)
  destination
}

plot_pathway_native <- function(pathway, values, output, cache) {
  base <- pathway_cache(pathway, cache)
  files <- paste0(pathway, c(".xml", ".png"))
  if (!all(file.copy(file.path(base, files), output, overwrite = TRUE)))
    stop("不能复制KEGG底图：", pathway)
  limit <- max(1, abs(values$log2FoldChange))
  data <- setNames(values$log2FoldChange, values$KO)
  # pathview 读取kegg.dir，却把成图写入getwd()；必须进入本任务拥有的目录。
  previous <- setwd(output)
  on.exit(setwd(previous), add = TRUE)
  result <- pathview::pathview(gene.data = data, pathway.id = sub("^ko", "", pathway),
    species = "ko", gene.idtype = "KEGG", kegg.dir = ".", kegg.native = TRUE,
    node.sum = "max.abs", map.symbol = FALSE, map.cpdname = FALSE,
    limit = list(gene = limit, cpd = 1), both.dirs = list(gene = TRUE, cpd = TRUE),
    low = list(gene = "#2166AC", cpd = "#2166AC"),
    mid = list(gene = "#FFFFFF", cpd = "#FFFFFF"),
    high = list(gene = "#B2182B", cpd = "#B2182B"), out.suffix = "pathview")
  native <- paste0(pathway, ".pathview.png")
  if (!is.list(result) || !is.data.frame(result$plot.data.gene) || !file.exists(native))
    stop("Pathview未成功生成原生图：", pathway)
  png::readPNG(native) # 真实解码，不能把Pathview返回0或半成品当作成功。
  nodes <- result$plot.data.gene
  mapped <- sum(is.finite(nodes$mol.data))
  if (!mapped) stop("Pathview没有映射到任何输入KO节点：", pathway)
  write.table(cbind(node_id = rownames(nodes), nodes), "node_data.tsv", sep = "\t",
              quote = FALSE, row.names = FALSE, na = "")
  if (!file.rename(native, "pathway.png")) stop("不能保存Pathview成图：", pathway)
  list(limit = limit, mapped = mapped)
}

plot_pathway_heatmap <- function(pathway, description, genes, zscore, samples, output, style) {
  genes <- genes[genes$in_heatmap %in% c("TRUE", "True", "true", "1"), , drop = FALSE]
  if (!nrow(genes)) {
    save_paper_plot(file.path(output, "heatmap.pdf"), paper_message(
      "No genes met the configured heatmap selection for this pathway.", style), style)
    return(0L)
  }
  rows <- match(genes$gene_id, zscore$gene_id)
  matrix <- as.matrix(zscore[rows, samples$sample_id, drop = FALSE])
  storage.mode(matrix) <- "double"
  rownames(matrix) <- genes$gene_id
  # 行身份始终为gene_id；相同SYMBOL只作为显示标签，不合并基因。
  label <- genes$gene_id
  has_symbol <- !is.na(genes$SYMBOL) & nzchar(genes$SYMBOL) & genes$SYMBOL != genes$gene_id
  label[has_symbol] <- paste0(genes$gene_id[has_symbol], " (", genes$SYMBOL[has_symbol], ")")
  label <- wrap_pathway_label(label)
  info <- paper_sample_annotations(samples, style)
  limit <- max(1, abs(matrix))
  lines <- max(lengths(strsplit(label, "\n", fixed = TRUE)))
  row_height <- max(12, lines * style$font_size * 1.15)
  title <- wrap_pathway_label(paste(pathway, description, sep = ": "), 75L)
  heatmap <- paper_heatmap(matrix, style = style, scale = "none",
    color = grDevices::colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(100),
    breaks = seq(-limit, limit, length.out = 101L), border_color = NA,
    cluster_rows = nrow(matrix) > 1L, cluster_cols = ncol(matrix) > 1L,
    annotation_col = info$data, annotation_colors = info$colors,
    labels_row = label, labels_col = wrap_pathway_label(colnames(matrix), 22L),
    fontsize = style$font_size, fontsize_row = style$font_size,
    fontsize_col = style$font_size, fontfamily = style$font_family,
    cellheight = row_height, main = title, silent = TRUE)
  width <- max(220, 145 + ncol(matrix) * 8)
  height <- max(120, 70 + nrow(matrix) * row_height * 25.4 / 72)
  save_paper_plot(file.path(output, "heatmap.pdf"), heatmap$gtable, style,
                  width_mm = width, height_mm = height)
  nrow(matrix)
}

plot_pathways <- function(data_dir, outdir, cache, style) {
  selected <- read_pathway_table(file.path(data_dir, "selected_pathways.tsv"))
  genes <- read_pathway_table(file.path(data_dir, "pathway_genes.tsv"))
  ko <- read_pathway_table(file.path(data_dir, "ko_log2fc.tsv"))
  ko$log2FoldChange <- as.numeric(ko$log2FoldChange)
  zscore <- read_pathway_table(file.path(data_dir, "heatmap.zscore.tsv"))
  samples <- read_pathway_table(file.path(data_dir, "samples.tsv"))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir <- normalizePath(outdir)
  # 仅清理由本脚本拥有的绘图目录，统计TSV和共享缓存均保留。
  for (directory in c("pathview", "heatmaps")) {
    output <- file.path(outdir, directory)
    unlink(output, recursive = TRUE)
    dir.create(output)
  }
  status <- data.frame(Pathway = character(), Description = character(),
    pathview_status = character(), heatmap_status = character(), n_ko = integer(),
    n_heatmap_genes = integer(), mapped_nodes = integer(), color_limit = numeric(),
    message = character())
  status_file <- file.path(outdir, "plot_status.tsv")
  # 提前清空旧状态；任何失败由Rscript非零退出，不留下先前的成功标记。
  write.table(status, status_file, sep = "\t", quote = FALSE, row.names = FALSE)
  if (!nrow(selected)) for (directory in c("pathview", "heatmaps")) {
    output <- file.path(outdir, directory)
    text <- "No pathways were selected. No KEGG download or pathway heatmap was requested."
    writeLines(text, file.path(output, "README.txt"))
    save_paper_plot(file.path(output, "no_pathways.pdf"), paper_message(text, style), style)
  }
  for (i in seq_len(nrow(selected))) {
    pathway <- selected$Pathway[i]
    description <- selected$Description[i]
    if (is.na(description) || !nzchar(description)) description <- pathway
    native_dir <- file.path(outdir, "pathview", pathway)
    heatmap_dir <- file.path(outdir, "heatmaps", pathway)
    dir.create(native_dir)
    dir.create(heatmap_dir)
    values <- ko[ko$Pathway == pathway, , drop = FALSE]
    native <- list(limit = NA_real_, mapped = 0L)
    if (nrow(values)) native <- plot_pathway_native(pathway, values, native_dir, cache) else {
      text <- "No KO mapping is available for this selected pathway. The KEGG base map was not downloaded."
      writeLines(text, file.path(native_dir, "README.txt"))
      save_paper_plot(file.path(native_dir, "pathway.pdf"), paper_message(text, style), style)
    }
    count <- plot_pathway_heatmap(pathway, description,
      genes[genes$Pathway == pathway, , drop = FALSE], zscore, samples, heatmap_dir, style)
    status <- rbind(status, data.frame(Pathway = pathway, Description = description,
      pathview_status = if (nrow(values)) "success" else "no_ko",
      heatmap_status = if (count) "success" else "no_genes", n_ko = nrow(values),
      n_heatmap_genes = count, mapped_nodes = native$mapped, color_limit = native$limit,
      message = if (nrow(values)) "Native KEGG PNG; positive LFC red, negative LFC blue." else "No KO; no KEGG download."))
    write.table(status, status_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }
  invisible(status)
}

main <- function() {
  opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  style <- read_plot_settings(opt[["plot-config"]])
  plot_pathways(opt[["data-dir"]], opt$outdir, opt[["kegg-cache"]], style)
}
if (sys.nframe() == 0L) main()
