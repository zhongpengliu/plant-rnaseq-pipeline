#!/usr/bin/env Rscript
# Draw a single contrast from the tested model. This job never fits or filters a new model.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed=TRUE)
root <- dirname(normalizePath(script))
source(file.path(root,"lib/common.R"))
source(file.path(root,"plot_style.R"))
suppressPackageStartupMessages(library(ggplot2))

main <- function() {
  opt <- parse_cli_args(commandArgs(TRUE))
  style <- read_plot_settings(opt$config)
  data <- readRDS(opt$data)
  stat <- data$stat
  stopifnot(identical(as.character(stat$contrast_id), opt$id))
  meta <- data$meta
  z <- data$z
  dest <- opt$outdir
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  if (nrow(z)) {
    annot <- paper_sample_annotations(meta,style)
    clr <- grDevices::colorRampPalette(c("#235C95","#F8F9FA","#B63033"))(100)
    bound <- max(1,abs(z))
    heat <- paper_heatmap(z, style=style, scale="none", cluster_rows=nrow(z)>1, cluster_cols=FALSE,
        color=clr, breaks=seq(-bound,bound,length.out=101), annotation_col=annot$data,
        annotation_colors=annot$colors, border_color=NA, show_rownames=nrow(z)<=60,
        show_colnames=ncol(z)<=60, fontfamily=style$font_family, fontsize=style$font_size,
        main=paste0(opt$id, "   |   Row z-score"), silent=TRUE)$gtable
  } else heat <- paper_message("No genes met the configured adjusted P and effect size thresholds.",
                                style, opt$id)
  save_paper_plot(file.path(dest,"heatmap.pdf"),heat,style,width_mm=190,
                  height_mm=min(245, max(120, 57+3.1*nrow(z))))
}
if (sys.nframe()==0L) main()
