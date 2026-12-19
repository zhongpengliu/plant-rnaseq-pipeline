#!/usr/bin/env Rscript
# 开发验收：手写合成KGML+PNG，真实调用Pathview及热图设备；不联网、不安装包。
args <- commandArgs(TRUE)
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)],
  sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(opt$lib, .libPaths()))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(self)) self <- gsub("~+~", " ", self, fixed = TRUE)
root <- dirname(dirname(normalizePath(self)))
work <- if (is.null(opt$work)) tempfile("pathway-plot-check") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
started <- proc.time()[["elapsed"]]
code <- file.path(work, "source with spaces")
dir.create(code, showWarnings = FALSE)
stopifnot(all(file.copy(file.path(root, "scripts", c("plot_pathways.R", "plot_style.R")), code, overwrite = TRUE)))
dir.create(file.path(code, "lib"), showWarnings = FALSE)
stopifnot(file.copy(file.path(root, "scripts/lib/common.R"), file.path(code, "lib"), overwrite = TRUE))
nested <- file.path(work, "nested source.R")
writeLines(paste0("source(", deparse(file.path(code, "plot_pathways.R")), ", local = TRUE)"), nested)
local_env <- new.env(parent = globalenv())
source(nested, local = local_env)
stopifnot(exists("plot_pathways", envir = local_env, inherits = FALSE))
source(file.path(code, "plot_pathways.R"))
config <- file.path(work, "plot configuration.yaml")
writeLines(c("plotting:", "  font_family: DejaVu Sans", "  font_size: 9", "  dpi: 600"), config)
style <- read_plot_settings(config)
cache <- file.path(work, "cache")
dir.create(file.path(cache, "ko00010"), recursive = TRUE, showWarnings = FALSE)
xml <- c('<?xml version="1.0"?>',
  '<pathway name="path:ko00010" org="ko" number="00010" title="SYNTHETIC OFFLINE TEST" image="synthetic.png" link="https://www.kegg.jp/">',
  '<entry id="1" name="ko:K00001 ko:K00002" type="ortholog" link="https://www.kegg.jp/">',
  '<graphics name="mixed node" fgcolor="#000000" bgcolor="#FFFFFF" type="rectangle" x="180" y="180" width="90" height="25"/></entry>',
  '<entry id="2" name="ko:K00003" type="ortholog" link="https://www.kegg.jp/">',
  '<graphics name="down node" fgcolor="#000000" bgcolor="#FFFFFF" type="rectangle" x="360" y="180" width="90" height="25"/></entry>',
  '<entry id="3" name="ko:K00004" type="ortholog" link="https://www.kegg.jp/">',
  '<graphics name="unmapped node" fgcolor="#000000" bgcolor="#FFFFFF" type="rectangle" x="540" y="180" width="90" height="25"/></entry>',
  '<entry id="4" name="ko:K00005" type="ortholog" link="https://www.kegg.jp/">',
  '<graphics name="up node" fgcolor="#000000" bgcolor="#FFFFFF" type="rectangle" x="360" y="300" width="90" height="25"/></entry>',
  '<relation entry1="1" entry2="2" type="PPrel"><subtype name="activation" value="--&gt;"/></relation></pathway>')
writeLines(xml, file.path(cache, "ko00010", "ko00010.xml"))
grDevices::png(file.path(cache, "ko00010", "ko00010.png"), width = 800, height = 500)
graphics::par(mar = c(0, 0, 0, 0))
graphics::plot.new()
graphics::text(.5, .9, "SYNTHETIC OFFLINE TEST: not a KEGG biological result")
grDevices::dev.off()
write_tsv <- function(data, path) write.table(data, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
selected <- data.frame(Pathway = c("ko00010", "ko00020", "ko00030"),
  Description = c(paste(rep("Long synthetic pathway description", 3), collapse = " "),
                  "One gene without KO", "No selected heatmap genes"), selection = "manual", p.adjust = .01)
genes <- data.frame(Pathway = c(rep("ko00010", 4), "ko00020", "ko00030"),
  gene_id = c("gene_a", "gene_b", paste(rep("LongGeneIdentifier", 4), collapse = ""), "gene_excluded", "gene_one", "gene_none"),
  SYMBOL = c("SAME", "SAME", "LongSymbol", "excluded", "one", "none"), GENENAME = "Synthetic test gene",
  log2FoldChange = c(2, -3, -1, 1, 0, 0), padj = .01, significant = TRUE,
  direction = c("up", "down", "down", "up", "none", "none"), in_heatmap = c(TRUE, TRUE, TRUE, FALSE, TRUE, FALSE))
ko <- data.frame(Pathway = "ko00010", KO = c("K00001", "K00002", "K00003", "K00005"),
  log2FoldChange = c(2, -3, -1, 3), representative_gene = genes$gene_id[1:4],
  genes = genes$gene_id[1:4], n_genes = 1L, mixed_direction = FALSE)
samples <- data.frame(sample_id = c("control_rep1", "control_rep2", "treated_rep1", "treated_rep2"),
  condition = c("control", "control", "treated", "treated"))
zscore <- data.frame(gene_id = genes$gene_id, control_rep1 = c(-1, 1, 0, 0, 0, 0),
  control_rep2 = c(-1, 1, 0, 0, 0, 0), treated_rep1 = c(1, -1, 0, 0, 0, 0), treated_rep2 = c(1, -1, 0, 0, 0, 0))
fixture <- function(output, terms = selected) {
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write_tsv(terms, file.path(output, "selected_pathways.tsv"))
  write_tsv(genes, file.path(output, "pathway_genes.tsv"))
  write_tsv(ko, file.path(output, "ko_log2fc.tsv"))
  write_tsv(data.frame(Pathway = ko$Pathway, gene_id = ko$representative_gene, KO = ko$KO,
    log2FoldChange = ko$log2FoldChange, padj = .01), file.path(output, "gene_ko.tsv"))
  write_tsv(zscore, file.path(output, "heatmap.zscore.tsv"))
  write_tsv(zscore, file.path(output, "heatmap.vst.tsv"))
  write_tsv(samples, file.path(output, "samples.tsv"))
}
cli <- function(output, cfg = config, store = cache, name = basename(output)) {
  log <- file.path(work, paste0(name, ".log"))
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
    file.path(code, "plot_pathways.R"), "--data-dir", output, "--outdir", output,
    "--kegg-cache", store, "--plot-config", cfg)), stdout = log, stderr = log))
  list(status = status, text = paste(readLines(log, warn = FALSE), collapse = "\n"))
}
verify_plot <- function(base, width = NULL) {
  info <- system2("pdfinfo", shQuote(paste0(base, ".pdf")), stdout = TRUE)
  stopifnot(is.null(attr(info, "status")), any(grepl("^Pages: +1$", info)))
  connection <- file(paste0(base, ".pdf"), "rb")
  bytes <- readBin(connection, "raw", n = file.info(paste0(base, ".pdf"))$size)
  close(connection)
  pdf <- paste(rawToChar(bytes, multiple = TRUE), collapse = "")
  stopifnot(grepl("DejaVuSans", pdf, fixed = TRUE, useBytes = TRUE),
            grepl("/FontFile2", pdf, fixed = TRUE, useBytes = TRUE))
  svg <- paste(readLines(paste0(base, ".svg"), warn = FALSE), collapse = "\n")
  stopifnot(grepl("DejaVu Sans", svg, fixed = TRUE), grepl("font-size: 9.00px", svg, fixed = TRUE))
  image <- png::readPNG(paste0(base, ".png"))
  stopifnot(length(dim(image)) >= 2L)
  if (!is.null(width)) stopifnot(abs(dim(image)[2L] - width / 25.4 * 600) <= 1)
  invisible(svg)
}
output <- file.path(work, "populated")
fixture(output)
input_files <- file.path(output, c("selected_pathways.tsv", "pathway_genes.tsv", "ko_log2fc.tsv",
  "gene_ko.tsv", "heatmap.zscore.tsv", "heatmap.vst.tsv", "samples.tsv"))
before <- tools::md5sum(input_files)
cache_files <- list.files(cache, recursive = TRUE, full.names = TRUE)
cache_before <- tools::md5sum(cache_files)
run <- cli(output)
if (run$status) stop(run$text)
stopifnot(!grepl("Downloading", run$text), identical(before, tools::md5sum(input_files)),
          identical(cache_before, tools::md5sum(cache_files)))
status <- read.delim(file.path(output, "plot_status.tsv"))
stopifnot(identical(status$pathview_status, c("success", "no_ko", "no_ko")),
  identical(status$heatmap_status, c("success", "success", "no_genes")),
  identical(status$n_heatmap_genes, c(3L, 1L, 0L)), status$color_limit[1] == 3,
  status$mapped_nodes[1] == 3)
native <- file.path(output, "pathview", "ko00010")
stopifnot(all(dim(png::readPNG(file.path(native, "pathway.png")))[1:2] == c(500, 800)))
nodes <- read.delim(file.path(native, "node_data.tsv"))
stopifnot(nodes$mol.data[nodes$node_id == 1] == -3, nodes$mol.data[nodes$node_id == 2] == -1,
          toupper(nodes$mol.col[nodes$node_id == 1]) == "#2166AC",
          nodes$mol.data[nodes$node_id == 4] == 3,
          toupper(nodes$mol.col[nodes$node_id == 4]) == "#B2182B")
for (pathway in selected$Pathway) {
  svg <- verify_plot(file.path(output, "heatmaps", pathway, "heatmap"), if (pathway == "ko00010") 220 else NULL)
  if (pathway == "ko00010") stopifnot(grepl("gene_a", svg, fixed = TRUE), grepl("gene_b", svg, fixed = TRUE),
    !grepl("gene_excluded", svg, fixed = TRUE), grepl("LongGeneIdentifier", svg, fixed = TRUE))
}
for (pathway in c("ko00020", "ko00030")) verify_plot(file.path(output, "pathview", pathway, "pathway"))
# 重绘必须复用缓存，并移除本脚本拥有的旧图；输入表哈希保持不变。
writeLines("obsolete", file.path(output, "pathview", "obsolete.txt"))
run <- cli(output, name = "rerun")
stopifnot(run$status == 0L, !grepl("Downloading", run$text),
  !file.exists(file.path(output, "pathview", "obsolete.txt")), identical(before, tools::md5sum(input_files)))
empty <- file.path(work, "empty")
fixture(empty, selected[FALSE, ])
run <- cli(empty)
if (run$status) stop(run$text)
stopifnot(nrow(read.delim(file.path(empty, "plot_status.tsv"))) == 0L,
          !grepl("Downloading", run$text))
for (directory in c("pathview", "heatmaps")) {
  stopifnot(file.exists(file.path(empty, directory, "README.txt")))
  verify_plot(file.path(empty, directory, "no_pathways"))
}
# 缺字体与坏缓存必须非零退出，不能伪造成功说明图。
badfont <- file.path(work, "missing-font.yaml")
writeLines(c("plotting:", "  font_family: Deliberately Missing Test Font 123"), badfont)
run <- cli(output, cfg = badfont, name = "missing-font")
stopifnot(run$status != 0L, grepl("未安装绘图字体", run$text, fixed = TRUE))
badcache <- file.path(work, "badcache")
dir.create(file.path(badcache, "ko00010"), recursive = TRUE, showWarnings = FALSE)
writeLines("broken xml", file.path(badcache, "ko00010", "ko00010.xml"))
writeLines("broken png", file.path(badcache, "ko00010", "ko00010.png"))
badout <- file.path(work, "badcache-output")
fixture(badout)
run <- cli(badout, store = badcache)
stopifnot(run$status != 0L, !grepl("Downloading", run$text),
  !file.exists(file.path(badout, "pathview", "ko00010", "pathway.png")),
  nrow(read.delim(file.path(badout, "plot_status.tsv"))) == 0L)
# 合法但节点不足的KGML让Pathview返回0；脚本必须识别该静默失败。
smallcache <- file.path(work, "too-few-nodes-cache")
dir.create(file.path(smallcache, "ko00010"), recursive = TRUE, showWarnings = FALSE)
writeLines(c(xml[1:4], "</pathway>"), file.path(smallcache, "ko00010", "ko00010.xml"))
file.copy(file.path(cache, "ko00010", "ko00010.png"),
          file.path(smallcache, "ko00010", "ko00010.png"), overwrite = TRUE)
smallout <- file.path(work, "too-few-nodes-output")
fixture(smallout)
run <- cli(smallout, store = smallcache)
stopifnot(run$status != 0L, grepl("Pathview未成功生成原生图", run$text, fixed = TRUE),
          nrow(read.delim(file.path(smallout, "plot_status.tsv"))) == 0L)
cat("PASS: real offline Pathview with synthetic KGML+PNG; max.abs node keeps -3, blue negative / red positive scale; cache reused.\n")
cat("PASS: 0/1/multiple heatmap genes, duplicate SYMBOLs kept separate, long labels, zero-variance row already 0, no KO, empty pathways.\n")
cat("PASS: PDF/SVG/PNG, DejaVu Sans 9 pt / 600 dpi, unchanged input TSV hashes; missing font / corrupt cache / Pathview return 0 fail nonzero.\n")
cat(sprintf("Runtime %.1f seconds; ARTIFACTS (SYNTHETIC DATA): %s\n", proc.time()[["elapsed"]] - started, work))
