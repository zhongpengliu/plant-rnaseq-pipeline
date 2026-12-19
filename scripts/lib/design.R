# DESeq2 和 GSVA 用同一套样本顺序、加性模型和比较方向。
# 输入用 common.R 的 read_tsv() 按字符读取，保留 001 一类的标识符。
validate_design <- function(samples, contrasts, settings = list()) {
  if (!is.list(settings)) stop("differential_expression 必须是配置段。")
  samples <- as.data.frame(samples, check.names = FALSE)
  contrasts <- as.data.frame(contrasts, check.names = FALSE)
  required <- function(x, keys, label) {
    if (!nrow(x) || anyDuplicated(names(x)) || any(!nzchar(names(x))) || !all(keys %in% names(x)))
      stop(label, " 不能为空或含重复/空列名，必需列：", paste(keys, collapse = ", "))
    for (key in keys) {
      v <- x[[key]]
      if (anyNA(v) || any(!nzchar(trimws(v)) | v != trimws(v) | toupper(v) %in% c("NA", "N/A", "NULL", "NAN")))
        stop(label, " 的 ", key, " 有缺失值、NA 或多余空白。")
    }
  }
  check_id <- function(x, key) {
    if (any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x)))
      stop(key, " 只能以字母或数字开头，后接字母、数字、下划线、点或短横线。")
  }
  string_list <- function(x, key) {
    if (is.null(x) || !length(x)) return(character())
    if (is.list(x) && is.null(names(x)) &&
        all(vapply(x, function(v) is.character(v) && length(v) == 1L, logical(1)))) x <- unlist(x)
    if (!is.character(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
      stop(key, " 必须是不含空值和重复值的名称列表。")
    x
  }
  numeric_option <- function(x, default, key) {
    if (is.null(x)) return(default)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) stop(key, " 必须是有限数值。")
    x
  }
  alpha <- numeric_option(settings$alpha, 0.05, "alpha")
  cutoff <- numeric_option(settings$min_abs_log2fc, 1, "min_abs_log2fc")
  minimum <- numeric_option(settings$min_replicates, 2L, "min_replicates")
  if (alpha <= 0 || alpha >= 1) stop("alpha 必须在 0 与 1 之间。")
  if (cutoff < 0) stop("min_abs_log2fc 必须非负。")
  if (minimum < 2 || minimum != floor(minimum)) stop("min_replicates 必须是至少 2 的整数。")

  spec <- settings$design
  if (is.null(spec)) spec <- "~ condition"
  # 只接受列名和 +。交互模型的主效应依赖参考水平，不能直接套用三元字符比较。
  if (!is.character(spec) || length(spec) != 1L || is.na(spec) ||
      !grepl("^\\s*~\\s*[A-Za-z][A-Za-z0-9_.]*(\\s*\\+\\s*[A-Za-z][A-Za-z0-9_.]*)*\\s*$", spec))
    stop("design 仅支持加性设计，例如 ~ batch + condition。交互项请先定义明确的联合分组。")
  variables <- trimws(strsplit(sub("^\\s*~", "", spec), "+", fixed = TRUE)[[1L]])
  if (anyDuplicated(variables) || !"condition" %in% variables ||
      any(make.names(variables) != variables) || any(variables %in% c("sample_id", "read1", "read2")))
    stop("design 必须含 condition，各项须为互不重复的合法协变量名。")
  continuous <- string_list(settings$continuous, "continuous")
  if ("condition" %in% continuous || !all(continuous %in% variables))
    stop("continuous 只能指定 design 中除 condition 外的协变量。")
  unit <- settings$biological_unit
  if (is.null(unit)) {
    candidates <- intersect(c("biological_id", "subject"), names(samples))
    if (length(candidates) > 1L) stop("样本表同时含 biological_id 与 subject，请明确指定 biological_unit。")
    unit <- if (length(candidates)) candidates else "sample_id"
  }
  if (!is.character(unit) || length(unit) != 1L || is.na(unit) || !nzchar(unit) ||
      unit %in% c(continuous, "condition", "read1", "read2")) stop("biological_unit 必须是样本表中的生物学个体标识列。")
  required(samples, unique(c("sample_id", variables, unit)), "样本表")
  required(contrasts, c("contrast_id", "factor", "numerator", "denominator"), "比较表")
  check_id(samples$sample_id, "sample_id")
  check_id(samples$condition, "condition")
  check_id(contrasts$contrast_id, "contrast_id")
  if (anyDuplicated(samples$sample_id) || any(samples$sample_id %in% c("genes", "gene_id")))
    stop("sample_id 不能重复或使用保留名称 genes、gene_id。")
  if (anyDuplicated(contrasts$contrast_id)) stop("contrast_id 不能重复。")
  if (anyDuplicated(contrasts[c("factor", "numerator", "denominator")]))
    stop("同一方向的比较不能重复。")
  if (anyDuplicated(samples[c(unit, "condition")]))
    stop("同一 biological_unit 在同一 condition 中重复，请先合并技术重复，避免伪重复。")
  paired <- anyDuplicated(samples[[unit]]) > 0L
  if (paired && !unit %in% variables) stop("重复测量须在 design 中加入 ", unit, " 作为配对因子。")
  if (unit == "sample_id")
    message("未指定独立生物学个体列，按 sample_id 计数。请确认每一行代表独立生物学重复。")

  rownames(samples) <- samples$sample_id
  for (name in variables) {
    v <- samples[[name]]
    if (name %in% continuous) {
      v <- suppressWarnings(as.numeric(v))
      if (any(!is.finite(v))) stop("连续协变量 ", name, " 必须是有限数值。")
      samples[[name]] <- v
    } else {
      if (anyDuplicated(make.names(unique(v)))) stop(name, " 的水平转换为 R 名称后发生冲突。")
      samples[[name]] <- factor(v, levels = unique(v))
    }
    if (length(unique(v)) < 2L) stop("设计列 ", name, " 没有变异。")
  }
  design <- reformulate(variables, env = baseenv())
  matrix <- model.matrix(design, samples)
  if (qr(matrix)$rank != ncol(matrix)) stop("设计矩阵不满秩，请检查批次、配对与处理是否混淆。")
  if (nrow(matrix) <= ncol(matrix)) stop("残差自由度不足，需要更多独立重复。")
  if (any(table(samples$condition) < minimum))
    stop("每个 condition 至少需要 ", minimum, " 个独立生物学重复。")
  primary <- string_list(settings$primary_comparisons, "primary_comparisons")
  if (!all(primary %in% contrasts$contrast_id)) stop("primary_comparisons 含比较表中不存在的 ID。")
  primary_rows <- contrasts[contrasts$contrast_id %in% primary, , drop = FALSE]
  if (anyDuplicated(data.frame(factor = primary_rows$factor,
                              a = pmin(primary_rows$numerator, primary_rows$denominator),
                              b = pmax(primary_rows$numerator, primary_rows$denominator))))
    stop("primary_comparisons 不能同时选择正反两个方向。")

  # 加性模型中，固定其他协变量后两行模型矩阵之差即指定的对比向量。
  coefficients <- vapply(seq_len(nrow(contrasts)), function(i) {
    row <- contrasts[i, ]
    key <- row$factor
    pair <- c(row$numerator, row$denominator)
    if (!key %in% setdiff(variables, c(continuous, unit)) ||
        pair[1] == pair[2] || !all(pair %in% levels(samples[[key]])))
      stop(row$contrast_id, " 必须比较 design 内同一分类变量的两个不同、实际存在的水平。")
    units <- lapply(pair, function(value) unique(samples[[unit]][samples[[key]] == value]))
    if (min(lengths(units)) < minimum || (paired && length(intersect(units[[1]], units[[2]])) < minimum))
      stop(row$contrast_id, " 缺少独立或配对的生物学重复，至少需要 ", minimum, " 个。")
    test <- samples[c(1L, 1L), , drop = FALSE]
    test[[key]] <- factor(pair, levels = levels(samples[[key]]))
    m <- model.matrix(design, test)
    m[1, ] - m[2, ]
  }, numeric(ncol(matrix)))
  dimnames(coefficients) <- list(colnames(matrix), contrasts$contrast_id)
  list(samples = samples, contrasts = contrasts, design = design, matrix = matrix,
       contrasts_matrix = coefficients, primary = primary, alpha = alpha, cutoff = cutoff)
}
