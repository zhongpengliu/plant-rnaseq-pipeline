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
source(file.path(dirname(normalizePath(script_file)), "lib", "common.R"))

opt <- parse_cli_args(commandArgs(trailingOnly = TRUE),
                      defaults = list(design = "~ condition", alpha = "0.05", threads = "1", "lfc-shrink" = "false"))
opt$alpha <- as.numeric(opt$alpha)
library(DESeq2)
library(BiocParallel)
shrink <- tolower(opt[["lfc-shrink"]]) == "true"
if (shrink && !requireNamespace("ashr", quietly = TRUE))
  stop("lfc_shrink 需要 R 包 ashr；请运行 install_envs.sh --only r 补装 r 环境。")

# 01 读取原始 counts，按样本表取列并对齐；不写死样本数量。
# raw 第一列是 gene_id，其余是样本计数；sample_df 每行描述一个样本。
# raw[, sample_df$sample_id] 按样本名取列，确保计数列与样本表行一一对应。
# 27 行样本表会得到 27 列 counts；输入始终是原始 counts，不是 TPM/TMM。
raw <- read_tsv(opt$counts)
sample_df <- read_tsv(opt$samples)
count_df <- as.matrix(raw[, sample_df$sample_id, drop = FALSE])
storage.mode(count_df) <- "numeric"
rownames(count_df) <- raw$gene_id

# 02 预过滤：只保留全部样本总 counts > 20 的基因。
# rowSums 按基因求总和；逗号前筛基因，逗号后留空保留全部样本。
# drop=FALSE 保证即使只剩一个基因，结果仍是二维矩阵。
#
# 2026-11-10 起停用书中的第二个条件“每个输入样本 counts 都 > 0”，原代码保留在下方注释中。
# 停用原因：任一样本为 0 就删除整行，会删掉“某组沉默、另一组表达”的基因，
# 而这类开关型基因正是差异分析最关心的对象；组织特异基因在多组织设计中同样会被删除。
# 在多样本设计中，该条件可能删除相当一部分仅在部分样本中为零的基因。
# 低表达基因由 DESeq2 results() 的独立过滤（alpha 对应的平均表达阈值）处理，无需在此额外删除。
# 注意：edgeR TMM 分支（normalize_counts.R）仍保留原两条件过滤，两者输出的基因范围不再相同。
#
# 原书写法（已停用，勿删，便于对照或回退）：
# count_df.filter <- count_df[
#   rowSums(count_df) > 20 &
#     apply(count_df, 1, function(x) all(x > 0)),
#   , drop = FALSE
# ]
count_df.filter <- count_df[rowSums(count_df) > 20, , drop = FALSE]

# 03 准备分组和设计；每个样本仍属于样本表中的原分组。
# 行名设置为 sample_id，用于对应计数列；as.formula 将 "~ condition" 转为 R 公式。
# 设计涉及的分组列转为 factor，水平按样本表首次出现的顺序排列。
rownames(sample_df) <- sample_df$sample_id
design <- as.formula(opt$design)
for (variable in all.vars(design)) {
  sample_df[[variable]] <- factor(sample_df[[variable]], levels = unique(sample_df[[variable]]))
}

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
write_tsv(data.frame(gene_id = rownames(deseq2.obj),
                    DESeq2::counts(deseq2.obj, normalized = TRUE), check.names = FALSE),
          file.path(opt$outdir, "normalized_counts.tsv"))
write_tsv(data.frame(sample_id = colnames(deseq2.obj), size_factor = sizeFactors(deseq2.obj)),
          file.path(opt$outdir, "size_factors.tsv"))
contrasts <- read_tsv(opt$contrasts)
# 每一行是一个比较；combined 按比较逐份存放结果，最后再合成一张总表。
combined <- vector("list", nrow(contrasts))
for (i in seq_len(nrow(contrasts))) {
  # i 从 1 到比较表行数；drop=FALSE 保证取出的是单行数据框。
  contrast <- contrasts[i, , drop = FALSE]
  # factor 是分组列名；比较方向是 numerator 相对于 denominator。
  # 例如 c("condition", "LL_1", "NL_1")；正 log2FC 表示 LL_1 表达更高。
  # alpha 也用于 results() 的独立过滤优化，保持当前配置的 0.05。
  deseq2.obj.res <- results(
    deseq2.obj,
    contrast = c(contrast$factor, contrast$numerator, contrast$denominator),
    alpha = opt$alpha, parallel = threads > 1L, BPPARAM = backend
  )
  # DESeq2 用行名保存基因 ID；转为 gene_id 列后才能直接输出无行名的 TSV。
  table <- data.frame(gene_id = rownames(deseq2.obj.res), as.data.frame(deseq2.obj.res), check.names = FALSE)
  # lfc_shrink：沿用上面的 results（pvalue、padj 不变），只新增收缩后的倍数列；contrast 型比较只能用 ashr。
  if (shrink) {
    shrunk <- lfcShrink(deseq2.obj, contrast = c(contrast$factor, contrast$numerator, contrast$denominator),
                        res = deseq2.obj.res, type = "ashr", quiet = TRUE)
    stopifnot(identical(rownames(shrunk), rownames(deseq2.obj.res)))
    table$log2FoldChange_shrunk <- shrunk$log2FoldChange
  }
  # 先按 padj 再按 pvalue 排序；基因 ID 打破并列，NA 放末尾。
  table <- table[order(table$padj, table$pvalue, table$gene_id, na.last = TRUE), , drop = FALSE]
  # significant 只标记 padj < alpha；倍数变化阈值由后续交集模块另外筛选。
  table$significant <- !is.na(table$padj) & table$padj < opt$alpha
  # 每比较一份 TSV；再附上四列比较信息，存入 combined。
  write_tsv(table, file.path(opt$outdir, "contrasts", paste0(contrast$contrast_id, ".tsv")))
  combined[[i]] <- cbind(
    contrast[c("contrast_id", "factor", "numerator", "denominator")], table
  )
}
# rbind 纵向叠加各比较；RDS 保存整个拟合对象，可用 readRDS() 重新读取。
write_tsv(do.call(rbind, combined), file.path(opt$outdir, "de_results.tsv"))
saveRDS(deseq2.obj, file.path(opt$outdir, "deseq2_dataset.rds"))
