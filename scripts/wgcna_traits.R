#!/usr/bin/env Rscript
# WGCNA 性状关联：网络已经建立，这一步只读取网络与实测性状，不重新建网。
# 主线沿用 GenekTV_WGCNA/step2.trait_analysis.R 的 cor()、corPvalueStudent()、MM 和 GS。
# 模板增加样本名检查、完整数值检查、BH 校正和可重复使用的表格/RDS。

# 样式文件只改变显示与导出；相关系数、原始 P 值和 BH 仍由下方原流程计算。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1)$ofile)) sys.frame(1)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "plot_style.R"))
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

# 01 读取参数。支持 --network 文件 和 --network=文件 两种写法。
args <- commandArgs(trailingOnly = TRUE)
opt <- parse_cli_args(args, defaults = list(outdir = "results/wgcna"),
                      allowed = c("network", "traits", "outdir", "plot-config"))
if (is.null(opt$network) || is.null(opt$traits)) stop("需要 --network 和 --traits。")
plot_style <- read_plot_settings(opt[["plot-config"]])
suppressPackageStartupMessages(library(WGCNA))

# 02 读取建网结果。datExpr 的行是样本、列是基因；MEs 的行也必须是相同样本。
network <- readRDS(opt$network)
datExpr <- network$datExpr
if (!is.matrix(datExpr) || !is.numeric(datExpr) || any(!is.finite(datExpr)) ||
    is.null(rownames(datExpr)) || is.null(colnames(datExpr)) ||
    anyDuplicated(rownames(datExpr)) || anyDuplicated(colnames(datExpr)) || nrow(datExpr) < 3L) {
  stop("network.rds 的 datExpr 必须是完整数值矩阵，具有唯一的样本名和基因名，且至少三个样本。")
}
MEs <- as.matrix(network$MEs)
if (is.null(rownames(MEs)) || !setequal(rownames(MEs), rownames(datExpr))) {
  stop("网络中的模块特征向量与表达矩阵样本不一致。")
}
MEs <- MEs[rownames(datExpr), , drop = FALSE]
moduleColors <- network$module_colors[colnames(datExpr)]
if (length(moduleColors) != ncol(datExpr) || anyNA(moduleColors)) stop("网络中的基因与模块颜色不一致。")
if (!all(colnames(datExpr) %in% network$genes$gene_id) || anyDuplicated(network$genes$gene_id)) {
  stop("网络中的 genes 表缺少基因或存在重复 gene_id。")
}
gene_info <- network$genes[match(colnames(datExpr), network$genes$gene_id), , drop = FALSE]

# 03 读取性状表，按 sample_id 对齐实际纳入网络的样本。
# 后续每列均为实测数值，NA/空白/非数字/Inf 都不允许；不自动填补或删除样本。
trait_table <- read.delim(opt$traits, colClasses = "character", check.names = FALSE,
                         quote = "", comment.char = "", na.strings = character(),
                         fill = FALSE, fileEncoding = "UTF-8-BOM")
if (ncol(trait_table) < 2L || names(trait_table)[1L] != "sample_id") {
  stop("性状表第一列必须是 sample_id，后面至少一列数值性状。")
}
if (anyDuplicated(names(trait_table)) || any(!nzchar(names(trait_table)))) stop("性状列名不能为空或重复。")
if (anyDuplicated(trait_table$sample_id) || anyNA(trait_table$sample_id) ||
    any(!nzchar(trimws(trait_table$sample_id)))) stop("性状表的 sample_id 不能为空或重复。")
missing <- setdiff(rownames(datExpr), trait_table$sample_id)
if (length(missing)) stop("性状表缺少网络样本：", paste(missing, collapse = ", "))
extra <- setdiff(trait_table$sample_id, rownames(datExpr))
if (length(extra)) message("忽略未纳入本次网络的性状行：", paste(extra, collapse = ", "))
trait_table <- trait_table[match(rownames(datExpr), trait_table$sample_id), , drop = FALSE]
datTraits <- matrix(NA_real_, nrow(datExpr), ncol(trait_table) - 1L,
                    dimnames = list(rownames(datExpr), names(trait_table)[-1L]))
for (trait in colnames(datTraits)) {
  values <- suppressWarnings(as.numeric(trimws(trait_table[[trait]])))
  if (any(!is.finite(values))) {
    stop("性状 ", trait, " 存在未填写、缺失或非有限数值，样本：",
         paste(trait_table$sample_id[!is.finite(values)], collapse = ", "))
  }
  if (var(values) == 0) stop("性状 ", trait, " 在所有网络样本中恒定，无法计算相关性。")
  datTraits[, trait] <- values
}
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
write_tsv(data.frame(sample_id = rownames(datTraits), datTraits, check.names = FALSE),
          file.path(opt$outdir, "trait_values.tsv"))

# 04 模块×性状的 Pearson 相关及 Student P 值。
# grey 表示未归入模块的基因，不进入模块关联排名；所有非灰模块×所有性状统一 BH 校正。
# 网络 unsigned 不等于性状相关取绝对值，热图仍保留正负方向。
MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]
if (ncol(MEs) && (any(!is.finite(MEs)) || any(apply(MEs, 2L, var) == 0))) {
  stop("网络存在无效或恒定的非灰模块特征向量，无法进行性状关联。")
}
nSamples <- nrow(datExpr)
moduleTraitCor <- stats::cor(MEs, datTraits, method = "pearson")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
moduleTraitPadj <- matrix(p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
                          nrow = ncol(MEs), ncol = ncol(datTraits),
                          dimnames = dimnames(moduleTraitCor))
relationships <- expand.grid(module = sub("^ME", "", colnames(MEs)),
                             trait = colnames(datTraits), stringsAsFactors = FALSE)
relationships$correlation <- as.vector(moduleTraitCor)
relationships$pvalue <- as.vector(moduleTraitPvalue)
relationships$padj <- as.vector(moduleTraitPadj)
relationships$n_samples <- rep(nSamples, nrow(relationships))
relationships <- relationships[order(relationships$padj, relationships$pvalue,
                                       relationships$module, relationships$trait), , drop = FALSE]
write_tsv(relationships, file.path(opt$outdir, "module_trait_correlations.tsv"))

# 05 沿用案例的模块性状热图；格内为相关系数和原始 P 值，BH 值见对应表。
# 标题不再带性状文件名（出版图上不合适）；无非灰模块时生成说明图，说明图里仍写明性状文件名。
if (ncol(MEs)) {
  textMatrix <- matrix(paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")"),
                       nrow = ncol(MEs), dimnames = dimnames(moduleTraitCor))
  # 不进行行列聚类：保留原 ME 顺序和性状表的列顺序。长表分页而不是缩小文字。
  row_pages <- split(seq_len(nrow(moduleTraitCor)), ceiling(seq_len(nrow(moduleTraitCor)) / 16))
  traits_per_page <- if (any(nchar(colnames(moduleTraitCor)) > 30L)) 4L else 6L
  col_pages <- split(seq_len(ncol(moduleTraitCor)), ceiling(seq_len(ncol(moduleTraitCor)) / traits_per_page))
  labels <- vapply(colnames(moduleTraitCor), function(name) {
    words <- strwrap(name, width = 14)
    # 无空格的长名称也分行；字符与次序保留，避免标签越过边界。
    paste(unlist(lapply(words, function(word) {
      width <- if (nchar(word) > 14L) 12L else 14L
      starts <- seq.int(1L, max(1L, nchar(word)), by = width)
      substring(word, starts, pmin(starts + width - 1L, nchar(word)))
    })), collapse = "\n")
  }, character(1L))
  pages <- list()
  for (rows in row_pages) for (columns in col_pages) {
    module_names <- sub("^ME", "", rownames(moduleTraitCor)[rows])
    annotation <- data.frame(Module = factor(module_names, levels = unique(module_names)),
                             row.names = rownames(moduleTraitCor)[rows])
    pages[[length(pages) + 1L]] <- paper_heatmap(style = plot_style, 
      moduleTraitCor[rows, columns, drop = FALSE], cluster_rows = FALSE, cluster_cols = FALSE,
      color = grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
      breaks = seq(-1, 1, length.out = 101), border_color = "white",
      display_numbers = textMatrix[rows, columns, drop = FALSE], number_color = "#222222",
      fontsize = plot_style$font_size, fontsize_number = plot_style$font_size,
      fontfamily = plot_style$font_family, labels_col = labels[columns], angle_col = "0",
      cellheight = 28,
      annotation_row = annotation, annotation_colors = list(Module = setNames(module_names, module_names)),
      annotation_legend = FALSE, annotation_names_row = FALSE,
      legend_breaks = c(-1, -0.5, 0, 0.5, 1),
      main = "Module-trait relationships (r; raw P)",
      silent = TRUE)$gtable |> paper_pad()
  }
  label_lines <- max(lengths(strsplit(labels, "\n", fixed = TRUE)))
  height <- max(85, 40 + min(16, nrow(moduleTraitCor)) * 10 + label_lines * 4.5)
} else {
  pages <- list(paper_message(paste("No non-grey modules.\nTraits:", basename(opt$traits)),
                              plot_style, "Module-trait relationships"))
  height <- 120
}
save_paper_pages(file.path(opt$outdir, "module_trait_relationships.pdf"), pages,
                 plot_style, height_mm = height)

# 06 MM：每个基因与每个非灰模块 ME 的相关性；GS：每个基因与每项性状的相关性。
# 两份表保留全部合格基因（含 grey），但 grey 本身不作为一个候选模块。
# MM 与 GS 的 P 值按案例的 corPvalueStudent() 计算，列名直接标明对应模块/性状。
geneModuleMembership <- stats::cor(datExpr, MEs, method = "pearson")
MMPvalue <- corPvalueStudent(geneModuleMembership, nSamples)
geneTraitSignificance <- stats::cor(datExpr, datTraits, method = "pearson")
GSPvalue <- corPvalueStudent(geneTraitSignificance, nSamples)
colnames(geneModuleMembership) <- if (ncol(MEs)) paste0("MM.", sub("^ME", "", colnames(MEs))) else character()
colnames(MMPvalue) <- if (ncol(MEs)) paste0("p.MM.", sub("^ME", "", colnames(MEs))) else character()
colnames(geneTraitSignificance) <- paste0("GS.", colnames(datTraits))
colnames(GSPvalue) <- paste0("p.GS.", colnames(datTraits))
write_tsv(data.frame(gene_info, geneModuleMembership, MMPvalue, check.names = FALSE),
          file.path(opt$outdir, "gene_module_membership.tsv"))
write_tsv(data.frame(gene_info, geneTraitSignificance, GSPvalue, check.names = FALSE),
          file.path(opt$outdir, "gene_trait_significance.tsv"))
saveRDS(list(datTraits = datTraits, MEs = MEs, moduleTraitCor = moduleTraitCor,
             moduleTraitPvalue = moduleTraitPvalue, moduleTraitPadj = moduleTraitPadj,
             geneModuleMembership = geneModuleMembership, MMPvalue = MMPvalue,
             geneTraitSignificance = geneTraitSignificance, GSPvalue = GSPvalue,
             traits_file = normalizePath(opt$traits)), file.path(opt$outdir, "trait_analysis.rds"))
