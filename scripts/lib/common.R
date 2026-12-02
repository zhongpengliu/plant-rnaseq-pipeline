# scripts/lib/common.R — 多个分析脚本共用的命令行解析和表格读写
#
# 缺失值约定：
# - 默认 write_tsv() 把 R 的 NA 写成字符串 "NA"，这是多数分析表的写法。
# - emapperx.R 的分类/注释表单独用 na="" 写出空单元格，以保持原科学输出；
#   不要把那一处改成 "NA"。下游 plot_orgdb.R 按空字符串读取这些分类表。
# - 默认 read_tsv() 不把 "" 或 "NA" 转成 R 的 NA，避免基因 ID 或注释代码被改写。
# - 需要同时把空字符串和 "NA" 识别为缺失时，使用 read_tsv_missing()。

# 解析命令行：支持 --key value 与 --key=value。
# 键不以 -- 开头、键名为空、同一键出现两次、某个键缺少值或参数错位时，立即报错，
# 避免把下一个 --flag 悄悄当成上一个参数的值。
parse_cli_args <- function(args, defaults = list(), allowed = NULL) {
  if (is.null(args)) {
    args <- character()
  }
  args <- as.character(args)
  parsed <- defaults
  seen <- character()
  i <- 1L
  n <- length(args)
  while (i <= n) {
    token <- args[[i]]
    if (!startsWith(token, "--")) {
      stop("命令行参数必须以 -- 开头：", token)
    }
    if (nchar(token) <= 2L || token == "--") {
      stop("命令行参数键名不能为空。")
    }
    if (grepl("=", token, fixed = TRUE)) {
      parts <- strsplit(token, "=", fixed = TRUE)[[1L]]
      key <- sub("^--", "", parts[[1L]])
      value <- if (length(parts) >= 2L) paste(parts[-1L], collapse = "=") else ""
      i <- i + 1L
    } else {
      if (i == n) {
        stop("参数缺少值：", token)
      }
      key <- sub("^--", "", token)
      value <- args[[i + 1L]]
      if (startsWith(value, "--")) {
        stop("参数缺少值：", token)
      }
      i <- i + 2L
    }
    if (!nzchar(key)) {
      stop("命令行参数键名不能为空。")
    }
    if (!is.null(allowed) && !(key %in% allowed)) {
      stop("未知参数：", key)
    }
    if (key %in% seen) {
      stop("重复的命令行参数：", key)
    }
    seen <- c(seen, key)
    parsed[[key]] <- value
  }
  parsed
}

# 按字符读取 TSV，避免把 gene_id 中的 001 改成数字 1；不把空单元格当成 NA。
read_tsv <- function(path, skip = 0L) {
  read.delim(path, colClasses = "character", check.names = FALSE,
             quote = "", comment.char = "", na.strings = character(),
             fill = FALSE, skip = skip, fileEncoding = "UTF-8-BOM")
}

# 读取同时可能出现空字符串和 "NA" 两种缺失写法的表格。
read_tsv_missing <- function(path, skip = 0L) {
  read.delim(path, colClasses = "character", check.names = FALSE,
             quote = "", comment.char = "", na.strings = c("", "NA"),
             fill = FALSE, skip = skip, fileEncoding = "UTF-8-BOM")
}

# 写出 TSV：不引号、不写行名，缺失值写成 NA。
# OrgDB 分类表请继续使用 emapperx.R 的本地 write_tsv(..., na="")。
write_tsv <- function(values, path) {
  write.table(values, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# 倍数阈值与上下调方向使用的列名：raw 为 log2FoldChange；shrunk 为 log2FoldChange_shrunk（需 lfc_shrink）。
lfc_column <- function(data, source = "raw") {
  if (is.null(source)) source <- "raw"
  column <- c(raw = "log2FoldChange", shrunk = "log2FoldChange_shrunk")[source]
  if (length(column) != 1L || is.na(column)) stop("lfc_source 必须是 raw 或 shrunk：", paste(source, collapse = ","))
  if (!column %in% names(data)) {
    stop("差异表没有 ", column, " 列；shrunk 需要先在 differential_expression 开启 lfc_shrink 并重跑 DESeq2。")
  }
  unname(column)
}

# KEGG 通路编号统一为 koXXXXX；调用前输入须已满足 ^(ko|map)?[0-9]{5}$（各脚本按自己的容错要求先检查）。
kegg_ko_id <- function(x) sub("^(ko|map)?([0-9]{5})$", "ko\\2", x)
