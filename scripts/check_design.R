#!/usr/bin/env Rscript
# 与 run_deseq2.R 复用实际建模检查，不加载 Bioconductor，不产生分析文件。
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
if (!file.exists(self)) self <- gsub("~+~", " ", self, fixed = TRUE)
lib <- file.path(dirname(normalizePath(self)), "lib")
source(file.path(lib, "common.R"))
source(file.path(lib, "design.R"))
opt <- parse_cli_args(commandArgs(trailingOnly = TRUE))
settings <- yaml::read_yaml(opt$config)$differential_expression
model <- validate_design(read_tsv(opt$samples), read_tsv(opt$contrasts), settings)
message("设计检查通过，样本 ", nrow(model$samples), "，模型秩 ", ncol(model$matrix),
        "，残差自由度 ", nrow(model$matrix) - ncol(model$matrix), "，比较 ", nrow(model$contrasts),
        "，预设主比较 ", length(model$primary), "。padj 按各比较单独校正。")
