#!/usr/bin/env Rscript
# 开发验收：模拟富集表，不运行富集统计，不安装软件。
args <- commandArgs(TRUE)
opt <- if (length(args)) as.list(setNames(args[seq(2L, length(args), 2L)],
  sub("^--", "", args[seq(1L, length(args), 2L)]))) else list()
if (!is.null(opt$lib)) .libPaths(c(opt$lib, .libPaths()))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(self)) self <- gsub("~+~", " ", self, fixed = TRUE)
root <- dirname(dirname(normalizePath(self)))
work <- if (is.null(opt$work)) tempfile("enrichment-plot-check") else opt$work
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work)
started <- proc.time()[["elapsed"]]
code <- file.path(work, "script source with spaces")
dir.create(code, showWarnings = FALSE)
stopifnot(all(file.copy(file.path(root, "scripts", c("plot_enrichment.R", "plot_style.R")),
                       code, overwrite = TRUE)))
# RStudio source(手动脚本)会形成嵌套source，必须定位到最内层绘图脚本。
dir.create(file.path(code, "lib"), showWarnings = FALSE)
stopifnot(file.copy(file.path(root, "scripts/lib/common.R"), file.path(code, "lib"), overwrite = TRUE))
nested <- file.path(work, "nested source loader.R")
writeLines(paste0("source(", deparse(file.path(code, "plot_enrichment.R")), ", local = TRUE)"), nested)
nested_env <- new.env(parent = globalenv())
source(nested, local = nested_env)
stopifnot(exists("plot_enrichment", envir = nested_env, inherits = FALSE))
source(file.path(code, "plot_enrichment.R"))
config <- file.path(work, "plot configuration.yaml")
writeLines(c("plotting:", "  font_family: DejaVu Sans", "  font_size: 9", "  dpi: 600"), config)
style <- read_plot_settings(config)
stopifnot(style$font_family == "DejaVu Sans", style$font_size == 9, style$dpi == 600)
fixture <- data.frame(ID = sprintf("TEST:%03d", 1:27),
  Description = paste("Simulated enrichment term", 1:27), GeneRatio = paste0(1:27, "/2000"),
  BgRatio = "100/10000", pvalue = c(0, 1e-300, rep(.0005, 3), seq(.001, .022, length.out = 22)),
  p.adjust = c(0, 0, rep(.001, 3), seq(.002, .023, length.out = 22)),
  qvalue = .01, geneID = "gene_A/gene_B", Count = 1:27)
fixture$Description[c(1, 2)] <- c(NA, "")
fixture$Description[c(3, 4)] <- "Repeated description retains distinct term IDs"
fixture$Description[5] <- paste("Long biological process describing regulation of cellular responses",
  "during environmental stress and developmental changes in plant tissues")
fixture$Description[6] <- paste(rep("UnbrokenPathwayIdentifier", 3), collapse = "")
fixture$Count[1] <- 1450L
fixture$GeneRatio[1] <- "1450/2000"
fixture <- fixture[rev(seq_len(nrow(fixture))), ]
collections <- expand.grid(analysis = c("GO_BP", "GO_CC", "GO_MF", "KEGG"),
                           mode = c("all", "up", "down"), stringsAsFactors = FALSE)
for (run in c("default20", "top3")) {
  output <- file.path(work, run)
  paths <- file.path(output, collections$mode, collections$analysis)
  populated <- (seq_along(paths) %% 2L == if (run == "default20") 1L else 0L)
  for (i in seq_along(paths)) {
    dir.create(paths[i], recursive = TRUE, showWarnings = FALSE)
    write.table(if (populated[i]) fixture else fixture[FALSE, ],
      file.path(paths[i], "significant.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  }
  tables <- file.path(paths, "significant.tsv")
  before <- tools::md5sum(tables)
  log <- file.path(work, paste0(run, ".log"))
  cli <- c(file.path(code, "plot_enrichment.R"), "--outdir", output, "--plot-config", config)
  if (run == "top3") cli <- c(cli, "--top-n", "3")
  status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(cli), stdout = log, stderr = log))
  if (status != 0L) stop(paste(readLines(log), collapse = "\n"))
  stopifnot(identical(before, tools::md5sum(tables)))
  # 检查真实设备输出和物理尺寸，不仅检查文件存在。
  for (i in seq_along(paths)) for (type in c("dotplot", "barplot")) {
    base <- file.path(paths[i], type)
    pdf <- paste0(base, ".pdf")
    info <- system2("pdfinfo", shQuote(pdf), stdout = TRUE)
    stopifnot(is.null(attr(info, "status")), any(grepl("^Pages: +1$", info)))
    size <- as.numeric(strsplit(trimws(sub("^Page size: +", "", grep("^Page size:", info, value = TRUE))), " +")[[1L]][c(1L, 3L)])
    stopifnot(abs(size[1] - 180 / 25.4 * 72) < 1, size[2] >= 120 / 25.4 * 72 - 1)
    svg <- paste(readLines(paste0(base, ".svg"), warn = FALSE), collapse = "\n")
    stopifnot(grepl("<svg", svg, fixed = TRUE), grepl("</svg>", svg, fixed = TRUE),
              grepl("DejaVu Sans", svg, fixed = TRUE), grepl("font-size: 9.00px", svg, fixed = TRUE))
    if (!populated[i]) stopifnot(grepl("No significant enrichment terms", svg, fixed = TRUE))
    connection <- file(paste0(base, ".png"), "rb")
    signature <- readBin(connection, "raw", n = 8L)
    stopifnot(identical(signature, as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
    seek(connection, 16L)
    pixels <- readBin(connection, "integer", n = 2L, size = 4L, endian = "big")
    seek(connection, 0, origin = "end")
    seek(connection, -12L, origin = "current")
    ending <- readBin(connection, "raw", n = 12L)
    close(connection)
    stopifnot(abs(pixels[1] - 180 / 25.4 * 600) <= 1, pixels[2] >= floor(120 / 25.4 * 600),
      identical(ending[5:8], charToRaw("IEND")))
  }
  stopifnot(length(list.files(output, recursive = TRUE)) == 84L,
            !any(grepl("\\.pages$", list.dirs(output, recursive = TRUE))))
  # 同一绘图函数检查截取、零值、同名行、名称回退和图层映射。
  original_save <- save_paper_plot
  save_paper_plot <- function(...) invisible(NULL)
  probe <- plot_enrichment(paths[which(populated)[1L]], "GO_BP", "all", if (run == "top3") 3L else 20L, style)
  save_paper_plot <- original_save
  expected <- head(fixture$ID[order(fixture$p.adjust, fixture$pvalue, fixture$ID, method = "radix")],
                   if (run == "top3") 3L else 20L)
  stopifnot(identical(probe$data$ID, expected), nlevels(probe$data$Term) == length(expected),
            identical(probe$data$p.adjust[1:2], c(0, 0)), probe$data$Ratio[1] == 1450 / 2000)
  built_dot <- ggplot2::ggplot_build(probe$dotplot)
  built_bar <- ggplot2::ggplot_build(probe$barplot)
  stopifnot(nrow(built_dot$data[[1L]]) == length(expected),
    nrow(built_bar$data[[1L]]) == length(expected),
    identical(as.numeric(built_bar$data[[2L]]$label), probe$data$Count),
    all(is.finite(built_dot$data[[1L]]$size)), !anyNA(built_dot$data[[1L]]$colour),
    identical(unname(probe$dotplot$scales$get_scales("y")$labels[1:2]), expected[1:2]))
  if (run == "default20") stopifnot(any(grepl("\n", probe$dotplot$scales$get_scales("y")$labels)),
    probe$data$Description[3] == probe$data$Description[4])
  cat("PASS:", run, "- all 12 collections, six populated/six empty; 72 valid plots; TSV hashes unchanged.\n")
}
cat(sprintf("PASS: DejaVu Sans 9 pt, 180 mm / 600 dpi; default20/top3 ranking, ratios, zero adjusted P, duplicate/long/missing names. Runtime %.1f seconds.\n", proc.time()[["elapsed"]] - started))
cat("ARTIFACTS (SIMULATED DATA):", work, "\n")
