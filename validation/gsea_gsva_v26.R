#!/usr/bin/env Rscript
# 在仓库根目录使用锁定的 r 环境，无需额外 GSVA 库。
source("scripts/lib/common.R")
source("scripts/lib/design.R")
source("scripts/lib/gsea_gsva.R")
samples <- data.frame(sample_id = sprintf("%03d", 1:6),
                      batch = rep(c("b1", "b2", "b3"), 2),
                      condition = rep(c("control", "treated"), each = 3))
contrasts <- data.frame(contrast_id = c("treated-vs-control", "reverse"),
                        factor = "condition", numerator = c("treated", "control"),
                        denominator = c("control", "treated"))
counts <- data.frame(gene_id = c("0002", "01", "1"),
                     matrix(1:18, nrow = 3, dimnames = list(NULL, samples$sample_id)), check.names = FALSE)
cfg <- list(design = "~ batch + condition")
parse_inputs <- function(s, selected = contrasts$contrast_id) gsva_inputs(counts, s, contrasts, cfg, selected)
x <- parse_inputs(samples[6:1, ])
stopifnot(identical(rownames(x$meta), samples$sample_id), identical(rownames(x$expr), counts$gene_id),
          identical(colnames(x$contrasts), contrasts$contrast_id), ncol(x$design) == 4,
          inherits(try(parse_inputs(samples[-1, ]), silent = TRUE), "try-error"),
          inherits(try(parse_inputs(samples, "unknown"), silent = TRUE), "try-error"))
ranks <- gsea_ranks(data.frame(gene_id = counts$gene_id, stat = c(2, 2, -1),
                              log2FoldChange = c(1, 2, -1)), counts$gene_id)
stopifnot(identical(names(ranks), c("01", "0002", "1")), identical(unname(ranks), c(2, 2, -1)))
set.seed(25)
scores <- matrix(rnorm(6 * 80), ncol = 6,
                 dimnames = list(paste0("path", 1:80), samples$sample_id))
scores[1:15, 4:6] <- scores[1:15, 4:6] + 4
tests <- gsva_limma(scores, x$design, x$contrasts)
stopifnot(identical(names(tests), contrasts$contrast_id))
target <- rowMeans(scores[, 4:6]) - rowMeans(scores[, 1:3])
for (i in 1:2) {
  tt <- tests[[i]]
  stopifnot(max(abs(tt$logFC - c(1, -1)[i] * target[tt$pathway])) < 1e-10)
}
stopifnot(inherits(try(gsva_limma(scores[, 6:1], x$design, x$contrasts), silent = TRUE), "try-error"))
# 独立排序的表：第二张表的第一行属于最后一个通路。
a <- data.frame(pathway = rownames(scores), adj.P.Val = seq_len(80) / 2000)
b <- data.frame(pathway = rev(rownames(scores)), adj.P.Val = c(0.0001, rep(0.6, 79)))
rows <- gsva_heatmap_rows(scores, list(a, b), 0.05)
stopifnot(identical(rows$ids, rownames(scores)[c(80, 1:59)]))
empty <- gsva_limma(scores[FALSE, ], x$design, x$contrasts)
stopifnot(identical(names(empty), names(tests)), all(vapply(empty, nrow, 0L) == 0L))
message("PASS v26 GSEA ranks, GSVA sample alignment, batch-adjusted limma, directions, top 60 and empty outputs")
