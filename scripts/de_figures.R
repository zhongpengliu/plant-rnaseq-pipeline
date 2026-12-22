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
  if (length(data$q)) {
    df <- data.frame(effect=data$effect, score=-log10(pmax(data$q, 1e-300)), group=data$group)
    df <- df[order(df$group!="not_DEG"),]
    xlim <- 1.05*max(abs(df$effect), stat$min_abs_log2fc, 1)
    labels <- c(not_DEG="Other", down=paste("Down",stat$down), up=paste("Up",stat$up))
    volcano <- ggplot(df, aes(effect, score)) +
      geom_hline(yintercept=-log10(stat$alpha), colour="#64748b", linewidth=.3, linetype="dashed") +
      geom_vline(xintercept=unique(c(-1,1)*stat$min_abs_log2fc), colour="#64748b",
                 linewidth=.3, linetype="dashed") +
      geom_point(aes(colour=group), size=1, alpha=.7) +
      scale_colour_manual(values=c(not_DEG="#ABB8CA", down="#20669E", up="#C13D35"),
                          breaks=names(labels), limits=names(labels), labels=labels, drop=FALSE, name=NULL) +
      coord_cartesian(xlim=c(-xlim,xlim)) +
      labs(title=opt$id, subtitle=stat$definition, y=expression(-log[10]("adjusted P")),
           x=if (identical(stat$lfc_source, "shrunk")) "Shrunken log2 fold change" else "log2 fold change") +
      paper_theme(style)
  } else volcano <- paper_message("No finite adjusted P values and effect sizes.", style, opt$id)
  save_paper_plot(file.path(dest,"volcano.pdf"), volcano, style, width_mm=165, height_mm=126)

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
