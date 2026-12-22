# DESeq2 和 GSVA 用同一套样本顺序、模型矩阵和比较方向。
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

  filtering <- settings$prefilter
  if (is.null(filtering)) filtering <- list()
  if (!is.list(filtering) || length(setdiff(names(filtering), c("mode","min_total","min_count","min_samples"))))
    stop("不支持的 prefilter 配置。")
  filter_mode <- filtering$mode
  if (is.null(filter_mode)) filter_mode <- "total"
  if (!is.character(filter_mode) || length(filter_mode) != 1L ||
      !filter_mode %in% c("total", "min_samples", "none"))
    stop("prefilter.mode 须为 total、min_samples 或 none。")
  integer_option <- function(key, default) {
    value <- numeric_option(filtering[[key]], default, key)
    if (value < 1 || value != floor(value)) stop("prefilter.", key, " 必须为正整数。")
    value
  }
  prefilter <- list(mode = filter_mode, min_total = integer_option("min_total", 21),
                    min_count = integer_option("min_count", 10),
                    min_samples = integer_option("min_samples", 2))
  if (filter_mode == "min_samples" && prefilter$min_samples > nrow(samples))
    stop("prefilter.min_samples 超过样本数。")

  spec <- settings$design
  if (is.null(spec)) spec <- "~ condition"
  # Parse a narrow formula grammar without evaluating expressions from a YAML file.
  if (!is.character(spec) || length(spec) != 1L || is.na(spec) ||
      !grepl("^\\s*~\\s*[A-Za-z][A-Za-z0-9_.]*(\\s*[+*]\\s*[A-Za-z][A-Za-z0-9_.]*)*\\s*$", spec))
    stop("design 支持加性项和一对分类因子的交互项，例如 ~ batch + genotype * time。")
  pieces <- strsplit(gsub("\\s+", "", sub("^\\s*~", "", spec)), "+", fixed = TRUE)[[1]]
  terms_list <- strsplit(pieces, "*", fixed = TRUE)
  variables <- unlist(terms_list, use.names = FALSE)
  crossed <- unlist(terms_list[lengths(terms_list) > 1L], use.names = FALSE)
  if (!length(crossed)) crossed <- character()
  if (anyDuplicated(variables) || !length(crossed) && !"condition" %in% variables ||
      !length(crossed) %in% c(0L,2L) || any(make.names(variables) != variables) ||
      any(variables %in% c("sample_id", "read1", "read2")))
    stop("design 需要含 condition 的加性设计，或一个双因素交互设计。变量须合法且不能重复。")
  continuous <- string_list(settings$continuous, "continuous")
  if ("condition" %in% continuous || !all(continuous %in% variables) || any(crossed %in% continuous))
    stop("continuous 仅能包含设计中的连续协变量。交互项两端和 condition 必须为分类变量。")
  unit <- settings$biological_unit
  if (is.null(unit)) {
    candidates <- intersect(c("biological_id", "subject"), names(samples))
    if (length(candidates) > 1L) stop("样本表同时含 biological_id 与 subject，请明确指定 biological_unit。")
    unit <- if (length(candidates)) candidates else "sample_id"
  }
  if (!is.character(unit) || length(unit) != 1L || is.na(unit) || !nzchar(unit) ||
      unit %in% c(continuous, "condition", "read1", "read2")) stop("biological_unit 必须是样本表中的生物学个体标识列。")
  if (unit %in% crossed) stop("个体标识只能作为加性配对因子，不能参与交互。")
  required(samples, unique(c("sample_id", "condition", variables, unit)), "样本表")
  required(contrasts, c("contrast_id", "factor", "numerator", "denominator"), "比较表")
  check_id(samples$sample_id, "sample_id")
  check_id(samples$condition, "condition")
  check_id(contrasts$contrast_id, "contrast_id")
  if (anyDuplicated(samples$sample_id) || any(samples$sample_id %in% c("genes", "gene_id")))
    stop("sample_id 不能重复或使用保留名称 genes、gene_id。")
  if (anyDuplicated(contrasts$contrast_id)) stop("contrast_id 不能重复。")
  extra <- c("by", "at", "baseline")
  for (key in extra) {
    if (!key %in% names(contrasts)) contrasts[[key]] <- ""
    if (anyNA(contrasts[[key]])) stop(key, " 缺少值。可选列不用时请留空。")
  }
  if (anyDuplicated(contrasts[c("factor", "numerator", "denominator", extra)]))
    stop("同一方向的比较不能重复。")
  if (anyDuplicated(samples[c(unit, if (length(crossed)) crossed else "condition")]))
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
  # For repeated measurements nested in groups, individual intercepts absorb the
  # between-group main effect. Fit a separate change from time 1 in each group.
  within <- settings$paired_within
  nested <- !is.null(within)
  if (length(crossed)) {
    cells <- table(samples[[crossed[1]]], samples[[crossed[2]]])
    if (any(cells < minimum))
      stop("交互设计中每个因子组合至少需要 ", minimum, " 个独立生物学重复，不能缺格。")
  }
  if (nested) {
    if (!is.character(within) || length(within) != 1L || !within %in% crossed || !paired)
      stop("paired_within 必须指定交互设计内的重复测量因子，并提供个体和加性配对项。")
    between <- setdiff(crossed, within)
    if (any(tapply(as.character(samples[[between]]), samples[[unit]], function(x) length(unique(x))) != 1L))
      stop("同一配对个体不能跨越不同的 ", between, "。")
    shifts <- expand.grid(group = levels(samples[[between]]), level = levels(samples[[within]])[-1L],
                          stringsAsFactors = FALSE)
    shift_names <- paste0("pairedChange", seq_len(nrow(shifts)))
    if (any(shift_names %in% names(samples))) stop("样本表包含保留的 pairedChange 编号列。")
    add_shifts <- function(frame) {
      for (i in seq_len(nrow(shifts))) {
        frame[[shift_names[i]]] <- as.numeric(frame[[between]] == shifts$group[i] &
                                             frame[[within]] == shifts$level[i])
      }
      frame
    }
    samples <- add_shifts(samples)
    pieces <- c(setdiff(variables, crossed), shift_names)
  }
  design <- reformulate(pieces, env = baseenv())
  matrix <- model.matrix(design, samples)
  if (qr(matrix)$rank != ncol(matrix)) stop("设计矩阵不满秩，请检查批次、配对与处理是否混淆。")
  if (nrow(matrix) <= ncol(matrix)) stop("残差自由度不足，需要更多独立重复。")
  if (!length(crossed) && any(table(samples$condition) < minimum))
    stop("每个 condition 至少需要 ", minimum, " 个独立生物学重复。")
  primary <- string_list(settings$primary_comparisons, "primary_comparisons")
  if (!all(primary %in% contrasts$contrast_id)) stop("primary_comparisons 含比较表中不存在的 ID。")

  # At one level compute A−B. With a baseline compute (A−B)at − (A−B)baseline.
  coefficients <- vapply(seq_len(nrow(contrasts)), function(i) {
    row <- contrasts[i, ]
    key <- row$factor
    pair <- c(row$numerator, row$denominator)
    if (!key %in% setdiff(variables, c(continuous, unit)) ||
        pair[1] == pair[2] || !all(pair %in% levels(samples[[key]])))
      stop(row$contrast_id, " 必须比较 design 内同一分类变量的两个不同、实际存在的水平。")
    conditional <- key %in% crossed
    if (conditional) {
      if (nested && key != within)
        stop("配对嵌套设计只允许比较 ", within, " 的变化及变化之差。")
      if (row$by != setdiff(crossed, key) || !nzchar(row$at))
        stop(row$contrast_id, " 须指定 by 为另一个交互因子，at 为其观察水平。")
      strata <- c(row$at, if (nzchar(row$baseline)) row$baseline)
      if (anyDuplicated(strata) || !all(strata %in% levels(samples[[row$by]])))
        stop(row$contrast_id, " 的 at 和 baseline 须为不同的已有水平。")
    } else {
      if (any(nzchar(unlist(row[extra])))) stop("非交互比较须留空 by、at、baseline。")
      strata <- ""
    }
    change <- function(stratum) {
      selected <- if (conditional) samples[[row$by]] == stratum else rep(TRUE, nrow(samples))
      units <- lapply(pair, function(value) unique(samples[[unit]][selected & samples[[key]] == value]))
      if (min(lengths(units)) < minimum || (paired && length(intersect(units[[1]], units[[2]])) < minimum))
        stop(row$contrast_id, " 缺少独立或配对的生物学重复，至少需要 ", minimum, " 个。")
      test <- samples[c(1L, 1L), , drop = FALSE]
      test[[key]] <- factor(pair, levels = levels(samples[[key]]))
      if (conditional) test[[row$by]] <- factor(rep(stratum, 2), levels = levels(samples[[row$by]]))
      if (nested) test <- add_shifts(test)
      m <- model.matrix(design, test)
      m[1, ] - m[2, ]
    }
    result <- change(strata[1])
    if (length(strata) == 2L) result <- result - change(strata[2])
    if (!any(result != 0)) stop(row$contrast_id, " 对比向量为零。")
    result
  }, numeric(ncol(matrix)))
  dimnames(coefficients) <- list(colnames(matrix), contrasts$contrast_id)
  vectors <- t(coefficients[, primary, drop = FALSE])
  if (nrow(vectors) && anyDuplicated(rbind(vectors, -vectors)))
    stop("primary_comparisons 不能同时选择重复或正反两个方向。")
  list(samples = samples, contrasts = contrasts, design = design, matrix = matrix,
       variables = variables, spec = spec, crossed = crossed, prefilter = prefilter,
       contrasts_matrix = coefficients, primary = primary, alpha = alpha, cutoff = cutoff)
}

retain_genes <- function(counts, cfg) {
  switch(cfg$mode,
    total = rowSums(counts) >= cfg$min_total,
    min_samples = rowSums(counts >= cfg$min_count) >= cfg$min_samples,
    none = rep(TRUE, nrow(counts)))
}
