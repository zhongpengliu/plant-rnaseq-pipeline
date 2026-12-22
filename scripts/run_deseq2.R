#!/usr/bin/env Rscript
# 书中的主线：读取 counts → 过滤 → 创建 DESeq2 对象 → DESeq → results。
# 来源：https://book.bioinfo.info/manuscript/05-rna-seq.html#src-0050-RNA-seq-793
# 模板增加：读取配置参数、对齐样本、循环比较和保存表格/模型。
# 统计计算由 DESeq2 完成；全部样本拟合一次，log2FoldChange 不做收缩；
# 可选 --lfc-shrink true 另存 ashr 收缩值 log2FoldChange_shrunk。

# 00 读取 Snakefile 传来的“--参数 值”对，例如 --alpha 0.05。
# opt 保存参数；design、alpha、threads 有默认值，输入文件和 outdir 由调用命令指定。
script_file <- if (sys.nframe() > 0L && !is.null(sys.frame(1L)$ofile)) sys.frame(1L)$ofile else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
# Rscript 在 --file 中把空格编码为 ~+~；只在原路径不存在时还原。
if (!file.exists(script_file)) script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
lib <- file.path(dirname(normalizePath(script_file)), "lib")
source(file.path(lib, "common.R"))
source(file.path(lib, "design.R"))

opt <- parse_cli_args(commandArgs(trailingOnly = TRUE),
                      defaults = list(threads = "1"))
settings <- if (is.null(opt$config)) list() else yaml::read_yaml(opt$config)$differential_expression
if (!is.null(opt$design)) settings$design <- opt$design
if (!is.null(opt$alpha)) settings$alpha <- as.numeric(opt$alpha)
library(DESeq2)
library(BiocParallel)
shrink <- isTRUE(settings$lfc_shrink)
if (!is.null(opt[["lfc-shrink"]])) {
  value <- tolower(opt[["lfc-shrink"]])
  if (!value %in% c("true", "false")) stop("--lfc-shrink 只接受 true 或 false。")
  shrink <- value == "true"
}
if (shrink && !requireNamespace("ashr", quietly = TRUE))
  stop("lfc_shrink 需要 R 包 ashr；请运行 install_envs.sh --only r 补装 r 环境。")

# 01 读取原始 counts，按样本表取列并对齐；不写死样本数量。
# raw 第一列是 gene_id，其余是样本计数；sample_df 每行描述一个样本。
# raw[, sample_df$sample_id] 按样本名取列，确保计数列与样本表行一一对应。
# 27 行样本表会得到 27 列 counts；输入始终是原始 counts，不是 TPM/TMM。
raw <- read_tsv(opt$counts)
model <- validate_design(read_tsv(opt$samples), read_tsv(opt$contrasts), settings)
sample_df <- model$samples
contrasts <- model$contrasts
design <- model$design
opt$alpha <- model$alpha
if (!identical(names(raw)[1L], "gene_id") || anyDuplicated(names(raw)) ||
    !setequal(names(raw)[-1L], sample_df$sample_id))
  stop("counts 的样本列必须与样本表一一对应。")
if (anyDuplicated(raw$gene_id) || any(!nzchar(trimws(raw$gene_id))))
  stop("counts 的 gene_id 不能为空或重复。")
count_df <- as.matrix(raw[, sample_df$sample_id, drop = FALSE])
storage.mode(count_df) <- "numeric"
rownames(count_df) <- raw$gene_id
if (any(!is.finite(count_df) | count_df < 0) || any(colSums(count_df) == 0))
  stop("counts 必须为非负有限数值，各样本总计数必须大于零。")

# 02 预过滤。默认总计数至少 21，与总计数大于 20 等价。
keep <- retain_genes(count_df, model$prefilter)
count_df.filter <- count_df[keep, , drop = FALSE]

# 03 样本分组、协变量和比较方向已经在读取时由 validate_design 统一校验。
if (!nrow(count_df.filter)) stop("DESeq2 预过滤后无基因，请检查计数矩阵和文库深度。")

# 04 创建一个包含全部样本的 DESeq2 对象。
# countData 是过滤后的基因×样本矩阵；colData 是这些样本的分组信息。
# design 指定如何建模，例如 ~ condition，或已配置的 ~ batch + condition。
deseq2.obj <- DESeqDataSetFromMatrix(
  countData = count_df.filter,
  colData = sample_df,
  design = design
)

# 05 一次 DESeq() 完成 size factor、离散度估计和差异检验。
# 这里只拟合一次；后面的循环不会重新拟合，也不会只取两组样本。
# threads=1 用串行后端；大于 1 才启用 BiocParallel 并行后端。
threads <- as.integer(opt$threads)
backend <- if (threads > 1L) SnowParam(workers = threads, type = "SOCK") else SerialParam()
deseq2.obj <- DESeq(deseq2.obj, parallel = threads > 1L, BPPARAM = backend)

# 06 保存标准化 counts，并按比较表从同一个模型提取各比较。
# normalized_counts 是通过预过滤的基因，经 DESeq2 size factor 校正后的计数。
# size_factors.tsv 保存每个样本的校正系数；两者都不是 TPM。
dir.create(file.path(opt$outdir, "contrasts"), recursive = TRUE, showWarnings = FALSE)
if (length(resultsNames(deseq2.obj)) != ncol(model$matrix) ||
    !isTRUE(all.equal(unname(as.matrix(attr(deseq2.obj, "modelMatrix"))),
                      unname(model$matrix), check.attributes = FALSE)))
  stop("DESeq2 拟合的模型矩阵与预检不一致。")
write_tsv(data.frame(gene_id = rownames(count_df), total = rowSums(count_df), retained = keep),
          file.path(opt$outdir, "gene_filter.tsv"))
write_tsv(data.frame(sample_id = rownames(model$matrix), model$matrix, check.names = FALSE),
          file.path(opt$outdir, "design_matrix.tsv"))
write_tsv(data.frame(term = rownames(model$contrasts_matrix), coefficient = resultsNames(deseq2.obj),
                     model$contrasts_matrix, check.names = FALSE), file.path(opt$outdir, "contrast_weights.tsv"))
write_tsv(data.frame(gene_id = rownames(deseq2.obj),
                    DESeq2::counts(deseq2.obj, normalized = TRUE), check.names = FALSE),
          file.path(opt$outdir, "normalized_counts.tsv"))
write_tsv(data.frame(sample_id = colnames(deseq2.obj), size_factor = sizeFactors(deseq2.obj)),
          file.path(opt$outdir, "size_factors.tsv"))
# 非显著、无法检验和两个方向分开标示。保留原 significant（仅 padj）接口。
classify <- function(padj, lfc) {
  tested <- is.finite(padj) & is.finite(lfc)
  hit <- tested & padj < opt$alpha & abs(lfc) >= model$cutoff & lfc != 0
  list(is_DEG = hit, regulation = ifelse(!tested, "untested",
       ifelse(!hit, "not_DEG", ifelse(lfc > 0, "up", "down"))))
}
# 每一行是一个比较；combined 按比较逐份存放结果，最后再合成一张总表。
combined <- vector("list", nrow(contrasts))
for (i in seq_len(nrow(contrasts))) {
  # i 从 1 到比较表行数；drop=FALSE 保证取出的是单行数据框。
  contrast <- contrasts[i, , drop = FALSE]
  # factor 是分组列名；比较方向是 numerator 相对于 denominator。
  # 例如 c("condition", "treated", "control")，正 log2FC 表示 treated 一组表达更高。
  # alpha 也用于 results() 的独立过滤优化，保持当前配置的 0.05。
  # Numeric vectors make the tested reference levels explicit for interactions.
  specification <- if (length(model$crossed)) unname(model$contrasts_matrix[, i]) else
    c(contrast$factor, contrast$numerator, contrast$denominator)
  deseq2.obj.res <- results(
    deseq2.obj,
    contrast = specification,
    alpha = opt$alpha, parallel = threads > 1L, BPPARAM = backend
  )
  # DESeq2 用行名保存基因 ID；转为 gene_id 列后才能直接输出无行名的 TSV。
  table <- data.frame(gene_id = rownames(deseq2.obj.res), as.data.frame(deseq2.obj.res), check.names = FALSE)
  # lfc_shrink：沿用上面的 results（pvalue、padj 不变），只新增收缩后的倍数列；contrast 型比较只能用 ashr。
  if (shrink) {
    shrunk <- lfcShrink(deseq2.obj, contrast = specification,
                        res = deseq2.obj.res, type = "ashr", quiet = TRUE)
    stopifnot(identical(rownames(shrunk), rownames(deseq2.obj.res)))
    table$log2FoldChange_shrunk <- shrunk$log2FoldChange
  }
  # 先按 padj 再按 pvalue 排序；基因 ID 打破并列，NA 放末尾。
  table <- table[order(table$padj, table$pvalue, table$gene_id, na.last = TRUE), , drop = FALSE]
  # significant 只标记 padj < alpha，is_DEG 另加本模块的变化幅度阈值。
  table$significant <- !is.na(table$padj) & table$padj < opt$alpha
  table[c("is_DEG", "regulation")] <- classify(table$padj, table$log2FoldChange)
  if (shrink)
    table[c("is_DEG_shrunk", "regulation_shrunk")] <- classify(table$padj, table$log2FoldChange_shrunk)
  table$primary <- contrast$contrast_id %in% model$primary
  combined[[i]] <- table
}
# 主比较族内所有可检验的基因×比较用原始 pvalue 一次 BH。
# 不把 DESeq2 各比较独立过滤后留下的 padj 再校正，探索性比较该列为 NA。
primary <- which(contrasts$contrast_id %in% model$primary)
if (length(primary)) {
  p <- unlist(lapply(combined[primary], function(x) x$pvalue), use.names = FALSE)
  valid <- is.finite(p)
  adjusted <- rep(NA_real_, length(p))
  adjusted[valid] <- p.adjust(p[valid], method = "BH")
  adjusted <- matrix(adjusted, ncol = length(primary))
}
for (i in seq_len(nrow(contrasts))) {
  contrast <- contrasts[i, , drop = FALSE]
  table <- combined[[i]]
  table$padj_primary <- if (i %in% primary) adjusted[, match(i, primary)] else NA_real_
  table$is_DEG_primary <- if (i %in% primary)
    classify(table$padj_primary, table$log2FoldChange)$is_DEG else NA
  write_tsv(table, file.path(opt$outdir, "contrasts", paste0(contrast$contrast_id, ".tsv")))
  fields <- c("contrast_id", "factor", "numerator", "denominator")
  if (length(model$crossed)) fields <- c(fields, "by", "at", "baseline")
  combined[[i]] <- data.frame(contrast[rep(1, nrow(table)), fields, drop = FALSE],
                               table, check.names = FALSE, row.names = NULL)
}
write_tsv(do.call(rbind, combined), file.path(opt$outdir, "de_results.tsv"))
saveRDS(deseq2.obj, file.path(opt$outdir, "deseq2_dataset.rds"))
