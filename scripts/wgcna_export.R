#!/usr/bin/env Rscript
# 可选 Cytoscape 导出：按模块内 |kME| 选择基因，读取建网时已保存的分块 TOM。
# 使用案例的 WGCNA::exportNetworkToCytoscape()，不重新计算全基因 TOM。
# 本脚本只依赖 network.rds/TOM，修改性状表不需要重新导出网络。

# 01 读取命令参数；--top-genes all 表示保留所选模块全部基因。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

opt <- parse_cli_args(commandArgs(trailingOnly = TRUE),
                      defaults = list(outdir = "results/wgcna/cytoscape", `top-genes` = "200", threshold = "0.02"),
                      allowed = c("network", "modules", "top-genes", "threshold", "outdir"))
if (is.null(opt$network) || is.null(opt$modules) || !nzchar(trimws(opt$modules))) {
  stop("需要 --network 和非空的 --modules 模块颜色列表，例如 --modules blue,brown。")
}
modules <- unique(trimws(strsplit(opt$modules, ",", fixed = TRUE)[[1L]]))
if (any(!nzchar(modules)) || "grey" %in% modules) stop("模块名不能为空；grey 为未分配基因，不作为导出模块。")
top_genes <- if (tolower(opt[["top-genes"]]) == "all") Inf else suppressWarnings(as.numeric(opt[["top-genes"]]))
if (is.na(top_genes) || top_genes <= 0 || (is.finite(top_genes) && top_genes != floor(top_genes))) {
  stop("--top-genes 必须是正整数或 all。")
}
threshold <- suppressWarnings(as.numeric(opt$threshold))
if (!is.finite(threshold) || threshold < 0 || threshold > 1) stop("--threshold 必须是 0 到 1 之间的数值。")
suppressPackageStartupMessages(library(WGCNA))
# 02 模块内全局排序后选 top N；不同分块中的候选基因沿用这一次选择。
# kME 是基因与自身模块 ME 的相关性；unsigned 网络使用 |kME| 排序。
network <- readRDS(opt$network)
gene_info <- network$genes
if (!all(c("gene_id", "module", "block_id", "kME") %in% names(gene_info)) ||
    anyDuplicated(gene_info$gene_id) || is.null(colnames(network$datExpr)) ||
    !identical(as.character(gene_info$gene_id), colnames(network$datExpr))) {
  stop("network.rds 的 genes 表必须包含 gene_id/module/block_id/kME，且按 datExpr 基因顺序排列。")
}
missing <- setdiff(modules, unique(gene_info$module))
if (length(missing)) stop("网络不存在所选模块：", paste(missing, collapse = ", "))
selected <- setNames(vector("list", length(modules)), modules)
for (module in modules) {
  values <- gene_info[gene_info$module == module, , drop = FALSE]
  if (any(!is.finite(values$kME))) stop("模块 ", module, " 含有无效 kME，无法排序。")
  values <- values[order(-abs(values$kME), values$gene_id), , drop = FALSE]
  if (is.finite(top_genes)) values <- head(values, top_genes)
  selected[[module]] <- values
}
if (!length(network$net$blockGenes) || length(network$net$TOMFiles) != length(network$net$blockGenes)) {
  stop("网络缺少完整的 blockGenes/TOMFiles，不能读取分块 TOM。")
}
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
index <- list()

# 03 按 blockGenes 顺序读取各分块 TOM；优先使用网络同目录下的 TOM 文件，支持移动项目。
# 保存文件是 WGCNA 的 RData，其中 TOM 通常为 dist 对象；as.matrix() 恢复方阵。
# 不把跨分块的未知 TOM 当成零；一个模块跨块时导出多个 module/block 子目录。
for (block in seq_along(network$net$blockGenes)) {
  block_genes <- network$net$blockGenes[[block]]
  relevant <- modules[vapply(selected, function(values) any(values$block_id == block), logical(1))]
  if (!length(relevant)) next
  expected_names <- colnames(network$datExpr)[block_genes]
  if (anyNA(expected_names) || anyDuplicated(block_genes) ||
      !all(gene_info$block_id[block_genes] == block)) stop("blockGenes 与基因分块记录不一致。")
  stored <- network$net$TOMFiles[block]
  local <- file.path(dirname(opt$network), "TOM", basename(stored))
  tom_file <- if (file.exists(local)) local else stored
  if (!file.exists(tom_file)) stop("缺少保存的 TOM 文件：", local)
  saved <- new.env(parent = emptyenv())
  load(tom_file, envir = saved)
  if (!exists("TOM", envir = saved, inherits = FALSE)) stop("文件中没有 TOM 对象：", tom_file)
  TOM <- as.matrix(saved$TOM)
  if (!identical(dim(TOM), c(length(block_genes), length(block_genes))) ||
      any(!is.finite(TOM)) || any(TOM < 0 | TOM > 1)) stop("TOM 维度或数值与分块记录不一致：", tom_file)
  # 无 Labels 的 dist 被 as.matrix() 自动加上 1/2/...，这些编号不是基因名。
  # 只有保存对象自身携带的真实名称参与检查，随后按 blockGenes 补回名称。
  if (inherits(saved$TOM, "dist") && is.null(attr(saved$TOM, "Labels"))) dimnames(TOM) <- NULL
  if ((!is.null(rownames(TOM)) && !identical(rownames(TOM), expected_names)) ||
      (!is.null(colnames(TOM)) && !identical(colnames(TOM), expected_names))) {
    stop("TOM 已有的基因名顺序与 blockGenes 不一致：", tom_file)
  }
  dimnames(TOM) <- list(expected_names, expected_names)
  for (module in relevant) {
    nodes <- selected[[module]][selected[[module]]$block_id == block, , drop = FALSE]
    destination <- file.path(opt$outdir, module, sprintf("block_%03d", block))
    dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    edge_file <- file.path(destination, "edges.tsv")
    node_file <- file.path(destination, "nodes.tsv")
    modTOM <- TOM[nodes$gene_id, nodes$gene_id, drop = FALSE]
    if (nrow(nodes) >= 2L) {
      cyt <- exportNetworkToCytoscape(modTOM, edgeFile = edge_file, nodeFile = NULL,
                                     weighted = TRUE, threshold = threshold,
                                     nodeNames = nodes$gene_id,
                                     nodeAttr = nodes[c("gene_id", "module", "block_id", "kME")])
      edges <- cyt$edgeData
    } else {
      # 单个候选基因没有基因间边，仍交付标准表头和节点，保持有效的空结果。
      edges <- data.frame(fromNode = character(), toNode = character(), weight = numeric(),
                           direction = character(), fromAltName = character(), toAltName = character())
      write_tsv(edges, edge_file)
    }
    # 官方导出器只返回有边节点；这里保留全部选中节点，包含阈值过滤后孤立的基因。
    write_tsv(data.frame(nodeName = nodes$gene_id, altName = rep("NA", nrow(nodes)),
                         nodes[c("gene_id", "module", "block_id", "kME")], check.names = FALSE), node_file)
    index[[length(index) + 1L]] <- data.frame(module = module, block_id = block,
                                             genes = nrow(nodes), edges = nrow(edges),
                                             node_file = file.path(module, sprintf("block_%03d", block), "nodes.tsv"),
                                             edge_file = file.path(module, sprintf("block_%03d", block), "edges.tsv"))
  }
  rm(TOM, saved)
}
if (!length(index)) stop("所选模块没有可导出的分块，请检查网络。")
write_tsv(do.call(rbind, index), file.path(opt$outdir, "index.tsv"))
writeLines(c("Cytoscape 网络导出（从建网时保存的分块 TOM 读取）",
             "index.tsv 对应模块、分块、基因数、边数和文件路径。",
             "nodes.tsv 保留所有选中基因，包括没有通过阈值的边的孤立节点。",
             "edges.tsv 由 WGCNA exportNetworkToCytoscape 生成；TOM 权重严格大于 threshold 才保留。",
             paste0("本次 threshold=", threshold, "；top_genes=", opt[["top-genes"]], "；modules=", paste(modules, collapse = ",")),
             "基因先在整个模块内按 |kME| 从大到小排序，gene_id 打破并列，再分块导出。",
             "一个模块跨多个分块时分别导出；跨分块 TOM 边没有计算，不表示这些边为零。",
             "blockGenes 指定保存的 TOM 内基因顺序，不重新计算全基因 TOM。"),
           file.path(opt$outdir, "README.txt"), useBytes = TRUE)
