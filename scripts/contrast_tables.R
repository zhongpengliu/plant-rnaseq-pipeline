#!/usr/bin/env Rscript
# 从已检验的比较表提取名单和展示数据，不加载图形库。
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed=TRUE)
root <- dirname(normalizePath(script))
source(file.path(root,"lib/common.R"))

`%||%` <- function(x, y) if (is.null(x)) y else x

main <- function() {
  opt <- parse_cli_args(commandArgs(TRUE))
  cfg <- yaml::read_yaml(opt$config)
  de <- cfg$differential_expression
  top <- cfg$plotting$de_heatmap_top %||% 40
  if (!is.numeric(top) || length(top)!=1 || !is.finite(top) || top < 1 || top != floor(top))
    stop("plotting.de_heatmap_top 须为正整数。")
  meta <- read_tsv(opt$samples)
  tests <- read_tsv(opt$contrasts)
  question <- tests[tests$contrast_id == opt$id,,drop=FALSE]
  stopifnot(nrow(question)==1L)
  d <- read_tsv(opt$table)
  suffix <- if (identical(de$lfc_source, "shrunk")) "_shrunk" else ""
  numeric_column <- function(v) {
    y <- suppressWarnings(as.numeric(v))
    if (any(is.na(y) & !v %in% c("NA", "NaN", ""))) stop("差异表含非数值。")
    y
  }
  lfc <- numeric_column(d[[paste0("log2FoldChange", suffix)]])
  q <- numeric_column(d$padj)
  label <- d[[paste0("regulation", suffix)]]
  if (length(label)!=nrow(d) || length(lfc)!=nrow(d) ||
      !all(label %in% c("up","down","not_DEG","untested"))) stop("差异表缺少正确的方向或倍数列。")
  up <- label=="up"
  down <- label=="down"
  valid <- is.finite(q) & is.finite(lfc)
  selected <- up | down
  dest <- opt$outdir
  dir.create(dest, recursive=TRUE, showWarnings=FALSE)
  for (key in c("all","up","down")) {
    keep <- switch(key, all=selected, up=up, down=down)
    write_tsv(d[keep,,drop=FALSE], file.path(dest, paste0(key,".tsv")))
  }
  desc <- sprintf("%s / %s", question$numerator, question$denominator)
  if (length(question$by) && nzchar(question$by)) {
    desc <- paste0(desc," in ",question$by,"=",question$at)
    if (length(question$baseline) && nzchar(question$baseline))
      desc <- paste0(desc, " vs the same change in ",question$by,"=",question$baseline)
  }
  stat <- data.frame(contrast_id=opt$id, definition=desc, tested=sum(valid),
                     untested=sum(!valid), up=sum(up), down=sum(down),
                     lfc_source=de$lfc_source %||% "raw", alpha=de$alpha %||% .05,
                     min_abs_log2fc=de$min_abs_log2fc %||% 1)
  write_tsv(stat, file.path(dest, "summary.tsv"))
  # Display the numerator and denominator cells actually used in the requested contrast.
  mask <- meta[[question$factor]] %in% c(question$numerator,question$denominator)
  if (length(question$by) && nzchar(question$by))
    mask <- mask & meta[[question$by]] %in% c(question$at,question$baseline)
  meta <- meta[mask,,drop=FALSE]
  rownames(meta) <- meta$sample_id
  if (!nrow(meta)) stop("找不到用于绘图的样本。")
  ranked <- which(selected)
  ranked <- ranked[order(q[ranked], -abs(lfc[ranked]), d$gene_id[ranked])]
  genes <- head(d$gene_id[ranked], top)
  mat <- read_tsv(opt$normalized)
  if (!all(genes %in% mat$gene_id) || !all(meta$sample_id %in% names(mat))) stop("标准化表达矩阵与比较不匹配。")
  x <- as.matrix(mat[match(genes, mat$gene_id),meta$sample_id,drop=FALSE])
  storage.mode(x) <- "numeric"
  rownames(x) <- genes
  if (any(!is.finite(x) | x<0)) stop("表达量必须为非负有限值。")
  z <- log2(1+x)
  if (length(genes)) {
    sd <- apply(z, 1L, stats::sd)
    sd[!is.finite(sd) | sd==0] <- 1
    z <- sweep(sweep(z,1L,rowMeans(z),"-"),1L,sd,"/")
  }
  write_tsv(data.frame(gene_id=genes,z,check.names=FALSE),file.path(dest,"heatmap.zscore.tsv"))
  saveRDS(list(stat=stat, meta=meta, z=z, id=d$gene_id[valid], q=q[valid], effect=lfc[valid], group=label[valid]),
          file.path(dest,"plot_data.rds"))
}
if (sys.nframe()==0L) main()
