#!/usr/bin/env Rscript
# Only report products and plot caches are written by this entry point.
script <- if (sys.nframe()==0L) sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L]) else sys.frame(1L)$ofile
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed=TRUE)
root <- dirname(normalizePath(script))
for (lib in c("lib/common.R", "plot_style.R", "lib/volcano.R", "lib/volcano_draw.R"))
  source(file.path(root, lib))

draw_single <- function(plan, style) {
  item <- volcano_data(plan)
  axes <- volcano_axes(list(item))
  dir.create(plan$out, recursive=TRUE, showWarnings=FALSE)
  path <- function(suffix) file.path(plan$out, paste0("volcano.", suffix))
  write_tsv(item$labels, path("labels.tsv"))
  write_tsv(cbind(item$stat, x_limit=axes$x, y_limit=axes$y), path("summary.tsv"))
  saveRDS(item, path("points.rds"))
  for (ext in c("pdf", "svg", "png"))
    paper_device(path(ext), style, volcano_width, volcano_height, function() {
      grid::grid.newpage()
      volcano_draw(item, axes, style, rails=nrow(item$labels)>0)
    })
}

draw_group <- function(plan, group, style) {
  ids <- unlist(plan$groups[[group]], use.names=FALSE)
  stopifnot(length(ids)>=2, !anyDuplicated(ids))
  items <- lapply(ids, function(id) {
    item <- readRDS(plan$paths[[id]])
    if (!identical(item$stat$contrast_id, id)) stop("拼图与比较 ID 不符。")
    item
  })
  stats <- do.call(rbind, lapply(items, "[[", "stat"))
  for (field in c("method", "annotation_source", "collection", "alpha", "effect_column", "min_abs_log2fc"))
    if (length(unique(stats[[field]])) != 1L) stop("拼图的来源、方法和阈值必须一致。")
  axes <- volcano_axes(items)
  rails <- any(stats$labels > 0)
  cols <- min(plan$columns, length(ids))
  rows <- min(plan$rows, ceiling(length(ids)/cols))
  n <- seq_along(ids)-1L
  index <- data.frame(page=n %/% (rows*cols) + 1L, row=n %/% cols %% rows + 1L, column=n %% cols + 1L,
                      stats, x_limit=axes$x, y_limit=axes$y, row.names=NULL)
  location <- file.path(plan$out, group)
  dir.create(location, recursive=TRUE, showWarnings=FALSE)
  write_tsv(index, file.path(location, "index.tsv"))
  pages <- unique(index$page)
  header <- 12
  draw <- function(page, page_cols, width, height) {
    grid::grid.newpage()
    title <- sprintf("%s     /     %s", unname(volcano_title[stats$method[1]]), group)
    info <- sprintf("Shared axes      %d comparisons      %d / %d",nrow(index), page, length(pages))
    grid::grid.rect(.5, 1-header/2/height, width=1, height=header/height,
                    gp=grid::gpar(fill="#17364A", col=NA))
    g <- grid::gpar(fontfamily=style$font_family, fontsize=style$font_size*1.16, col="white", fontface="bold")
    grid::grid.text(volcano_fit(title, width-98, g), 6/width, 1-header/2/height, just="left", gp=g)
    grid::grid.text(info, 1-6/width, 1-header/2/height, just="right",
                    gp=grid::gpar(fontfamily=style$font_family, fontsize=style$font_size, col="#DEECF5"))
    for (i in which(index$page == page)) {
      x <- (index$column[i]-.5)/page_cols
      y <- 1-(header + volcano_height*(index$row[i]-.5))/height
      grid::pushViewport(grid::viewport(x=x, y=y, width=1/page_cols, height=volcano_height/height))
      volcano_draw(items[[i]], axes, style, rails)
      grid::grid.rect(gp=grid::gpar(fill=NA, col="#CCDAE1", lwd=.85))
      grid::popViewport()
    }
  }
  # Omit empty trailing rows and columns on the last sheet. All physical plot sizes stay equal.
  style$dpi <- min(style$dpi, 300)
  dest <- file.path(location, "panels.pdf")
  pdfs <- if (length(pages)==1L) dest else tempfile(rep("volcano-page-", length(pages)), fileext=".pdf")
  if (length(pages)>1L) on.exit(unlink(pdfs), add=TRUE)
  for (page in pages) {
    page_cols <- max(index$column[index$page == page])
    width <- volcano_width * page_cols
    height <- header + volcano_height * max(index$row[index$page == page])
    for (ext in c("pdf","svg","png")) {
      path <- if (ext=="pdf") pdfs[page] else file.path(location, sprintf("page_%03d.%s", page, ext))
      paper_device(path, style, width, height, function() draw(page, page_cols, width, height))
    }
  }
  # Cairo uses one page size per device. Ghostscript in the locked R environment
  # combines the individual vector pages while retaining their actual media sizes.
  if (length(pages)>1L) {
    status <- system2("gs",c("-q","-dSAFER","-dBATCH","-dNOPAUSE","-sDEVICE=pdfwrite",
                             "-dAutoRotatePages=/None",shQuote(paste0("-sOutputFile=",dest)),shQuote(pdfs)))
    if (status != 0L || !file.exists(dest) || file.size(dest)==0)
      stop("无法合并火山图 PDF，请检查 r 环境中的 Ghostscript。")
  }
}

main <- function() {
  opt <- parse_cli_args(commandArgs(TRUE), allowed=c("config", "plan"))
  style <- read_plot_settings(opt$config)
  plan <- jsonlite::fromJSON(opt$plan, simplifyVector=FALSE)
  if (plan$kind == "single") {
    draw_single(plan, style)
  } else if (plan$kind == "panels") {
    for (group in names(plan$groups)) draw_group(plan, group, style)
  } else stop("未知火山图任务。")
}
if (sys.nframe() == 0L) main()
