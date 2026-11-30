# =============================================================================
# PA研究：训练集29变量 / 指定7变量
# 下三角关联色块 + 上三角气泡/显著性 + 右侧Logistic模型VIF
# 2026-10-15计算方法修订：按附件VIF_METHOD="glm"，改用二项Logistic + car::vif。
# 脚本文件名沿用上一版；数据划分、变量、关联分析和绘图样式不变。
# 2026-10-15参考图格式修订：紧凑画布、正方形单元格、50度顶端标签；
# VIF标题靠近面板上沿、仅保留点/横线及阈值虚线；无整图标题、长脚注和点旁数值。
# 29变量图保留3组括号；7变量图按参考小图的顺序排列，并保留Androstenedione。
# 色条居中放在矩阵下方。字号、气泡、边距和画布集中在PA_VIF_STYLE中。
#
# 最简运行（不需要重启R，不会调用Python或重跑17模型）：
#   source(file.choose(), encoding = "UTF-8")
#   随后选择280例原始CSV，而不是再次选择R脚本。
#
# 指定路径运行：
#   options(pa.vif.input = "/你的目录/Training_Test_196+84_280(5).csv")
#   source("/你的目录/PA_Training29_Top7_AuxiliaryOLS_VIF_Complete.R",
#          encoding = "UTF-8")
#
# 可选设置（运行前设置；不设置则使用下列默认值）：
#   options(pa.vif.output = "/你的目录/Training29_Top7_VIF")
#   options(pa.vif.install_missing = TRUE, pa.vif.png_dpi = 300)
#   options(pa.vif.split_csv = "/主分析输出目录/Split_seed52_196_84.csv")
#   options(pa.vif.split = PA17_RESULTS$split) # 可选：与已运行17模型划分逐行核对
#   options(pa.vif.p_adjust_scope = "within_panel") # 或 "all29"
#   options(pa.vif.autorun = FALSE) # 只加载函数
#   PA_VIF_RESULTS <- pa_vif_run()  # 之后手动调用
#
# 统计定义：
# 1. 直接复现附件17模型脚本的seed52最大余数分层法，精确196训练/84验证。
#    不是取CSV前196行，也不使用caret::createDataPartition另生成197/83。
# 2. 仅196训练行参与关联/VIF计算。29变量和7变量使用同一批完整观测。
# 3. 默认原始尺度，不取log、不秩变换。每个面板分别拟合含截距的
#    glm(Result ~ 当前全部变量, family=binomial(), control=glm.control(maxit=100))，
#    再调用car::vif；7变量面板用Result和指定7变量独立重新拟合。
#    单自由度项取原始VIF/GVIF，不取GVIF^(1/(2*Df))，也不取平方根。
#    拟合不收敛、系数混叠、边界概率、任何拟合警告或非有限VIF时，
#    对应面板标记UNAVAILABLE/NA；保留原因，不自动改用辅助OLS。
# 4. 连续变量对：Spearman rho；29变量中Gender与数值变量：原始eta²。
#    Gender在关联分析及Logistic模型中均为无序二分类factor（1自由度）。
#    eta²的显著性星号来自补充单因素ANOVA F检验，不把eta²当Spearman。
# 5. 默认每张图分别对唯一变量对作BH校正（29变量406对；7变量21对）。
#    p_adjust_scope="all29"时，7变量沿用全部406对的BH结果。
# 6. VIF>=5的点标红；该脚本只诊断和作图，不自动剔除研究变量。
# 7. Result用于复现既定分层划分，并作为训练集Logistic VIF模型的结局。
#    AVS/KCNJ5不进入关联分析或VIF模型。
# 8. 原始尺度VIF与log后设计矩阵VIF可能不同。本图沿用所附作图代码的原始尺度。
#
# 主要输出：两张PDF、两张300 dpi PNG、两份VIF表、关联/P/Q/度量矩阵、
# 变量对明细、合并VIF表、患者行号划分与完整观测审计、RDS及sessionInfo。
# =============================================================================

PA_VIF_VARS29 <- c(
  "AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB", "A18OH11DOX",
  "Corticosterone", "Deoxycorticosterone", "A17OHP", "Deoxycortisol",
  "Cortisol", "Cortisone", "A18OHF", "A18OXOF", "DHEAS", "Androstenedione",
  "T", "P", "E2", "LH", "FSH", "PRL", "AngII", "Renin", "ACTH", "NMN", "MN"
)
PA_VIF_VARS7 <- c(
  "A18OHB", "A18OH11DOX", "Cortisone", "A18OHF", "A18OXOF",
  "Androstenedione", "T"
)
PA_VIF_CLUSTERS29 <- list(
  "Steroidogenesis cluster" = c(
    "A18OXOF", "A18OHF", "A18OHB", "Corticosterone", "Deoxycortisol",
    "Deoxycorticosterone", "A18OH11DOX", "Cortisol", "Cortisone", "ALDO"
  ),
  "Gonadal/age cluster" = c(
    "Gender", "T", "A17OHP", "P", "DHEAS", "Androstenedione",
    "E2", "LH", "FSH", "AGE", "PRL"
  ),
  "Other predictors" = c("BMI", "SBP", "DBP", "AngII", "Renin", "ACTH", "NMN", "MN")
)
# 原始7变量清单保留；小图按PA_VIF_PLOT_ORDER7排列，不显示分组括号。
PA_VIF_CLUSTERS7 <- list(
  "Steroidogenesis cluster" = PA_VIF_VARS7[1:5],
  "Gonadal cluster" = PA_VIF_VARS7[6:7]
)
PA_VIF_LABELS <- c(
  A18OXOF = "18-OXOF", A18OHF = "18-OHF", A18OHB = "18-OHB",
  A18OH11DOX = "18-OH-DOC", A17OHP = "17-OHP",
  Deoxycortisol = "11-Deoxycortisol", DHEAS = "DHEA-S"
)
stopifnot(length(PA_VIF_VARS29) == 29L, length(PA_VIF_VARS7) == 7L,
          !anyDuplicated(PA_VIF_VARS29), !anyDuplicated(PA_VIF_VARS7),
          setequal(unlist(PA_VIF_CLUSTERS29, use.names = FALSE), PA_VIF_VARS29))

pa_vif_label <- function(v) {
  ans <- as.character(v)
  hit <- ans %in% names(PA_VIF_LABELS)
  ans[hit] <- unname(PA_VIF_LABELS[ans[hit]])
  ans
}

pa_vif_require <- function(install_missing = TRUE) {
  packages <- c("ggplot2", "patchwork", "car")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    if (!isTRUE(install_missing))
      stop("请先安装R包：", paste(missing, collapse = ", "), call. = FALSE)
    utils::install.packages(missing, repos = "https://cloud.r-project.org")
  }
  if (any(!vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
    stop("所需R包安装未完成，请检查网络后重试。", call. = FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0")
    stop("需要ggplot2 >=3.4.0；请先运行install.packages('ggplot2')。", call. = FALSE)
  invisible(TRUE)
}

pa_vif_outcome <- function(x) {
  z <- tolower(trimws(as.character(x)))
  y <- rep(NA_integer_, length(z))
  y[z %in% c("0", "no", "false")] <- 0L
  y[z %in% c("1", "yes", "true")] <- 1L
  if (anyNA(y)) stop("Result须为无缺失的0/1或No/Yes。", call. = FALSE)
  y
}

pa_vif_gender <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | z %in% c("", "NA", "N/A", "NaN")] <- NA_character_
  low <- tolower(z)
  z[!is.na(low) & low %in% c("female", "f", "woman", "women", "女", "0")] <- "0"
  z[!is.na(low) & low %in% c("male", "m", "man", "men", "男", "1")] <- "1"
  # 未知两分类编码仅作为无序标签保留，不推断男女。
  f <- factor(z, ordered = FALSE)
  if (nlevels(f) != 2L) stop("Gender必须有恰好两个非缺失类别，请核对编码。", call. = FALSE)
  f
}

pa_vif_read <- function(input_csv = NULL) {
  if (is.null(input_csv) || !length(input_csv) || !nzchar(input_csv)) {
    if (!interactive())
      stop("请用options(pa.vif.input='280例CSV绝对路径')指定数据。", call. = FALSE)
    message("请选择280例、含29候选变量的原始CSV（不是R脚本）。")
    input_csv <- file.choose()
  }
  if (length(input_csv) != 1L || is.na(input_csv)) stop("CSV路径必须是单个有效字符串。")
  path <- normalizePath(path.expand(input_csv), winslash = "/", mustWork = TRUE)
  if (!grepl("\\.csv$", path, ignore.case = TRUE)) stop("请选择CSV数据文件。", call. = FALSE)
  d <- NULL
  for (enc in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    a <- tryCatch(suppressWarnings(utils::read.csv(
      path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = enc,
      na.strings = c("", "NA", "N/A", "NaN")
    )), error = function(e) NULL)
    if (!is.null(a)) names(a) <- sub("^\ufeff", "", trimws(names(a)))
    if (!is.null(a) && all(c("Result", PA_VIF_VARS29) %in% names(a))) { d <- a; break }
  }
  if (is.null(d)) stop("CSV读取失败，或缺少Result/29候选变量。", call. = FALSE)
  if (anyDuplicated(names(d))) stop("CSV有重复列名。", call. = FALSE)
  if (nrow(d) != 280L) stop("本研究要求280例原始开发数据，当前为", nrow(d), "例。")
  y <- pa_vif_outcome(d$Result)
  x <- d[, PA_VIF_VARS29, drop = FALSE]
  x$Gender <- pa_vif_gender(x$Gender)
  for (v in setdiff(PA_VIF_VARS29, "Gender")) {
    raw <- trimws(as.character(x[[v]]))
    z <- suppressWarnings(as.numeric(raw))
    is_missing <- is.na(x[[v]]) | raw %in% c("", "NA", "N/A", "NaN")
    if (any(!is_missing & is.na(z)) || any(is.infinite(z)))
      stop("变量", v, "含非数值内容或Inf，请核对原始记录。", call. = FALSE)
    x[[v]] <- z
  }
  list(x = x, y = y, full = d, path = path,
       md5 = unname(tools::md5sum(path)))
}

pa_vif_exact_split <- function(y) {
  # 与所附17模型脚本pa17_exact_split(y, .7, 52L)相同。
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  saved_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(saved_kind))
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  if (length(y) != 280L || anyNA(y) || !setequal(unique(y), 0:1))
    stop("seed52划分要求280例且含0/1两种结局。")
  n <- length(y); fraction <- 0.7; target <- as.integer(round(n * fraction))
  counts <- table(factor(y, levels = c(0, 1)))
  quota <- as.numeric(counts) * fraction
  take <- floor(quota); remaining <- target - sum(take)
  if (remaining > 0L) {
    o <- order(-(quota - take), seq_along(take))
    take[o[seq_len(remaining)]] <- take[o[seq_len(remaining)]] + 1L
  }
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(52L)
  tr <- sort(unlist(lapply(0:1, function(z) sample(which(y == z), size = take[z + 1L]))))
  te <- setdiff(seq_len(n), tr)
  stopifnot(length(tr) == 196L, length(te) == 84L,
            !length(intersect(tr, te)), setequal(c(tr, te), seq_len(n)))
  list(train = as.integer(tr), test = as.integer(te))
}

pa_vif_check_split <- function(sp, dat, split_csv = "", known_split = NULL) {
  check <- function(candidate, label) {
    if (!is.list(candidate) || !all(c("train", "test") %in% names(candidate)))
      stop(label, "缺少train/test索引。", call. = FALSE)
    if (!identical(sort(as.integer(candidate$train)), sp$train) ||
        !identical(sort(as.integer(candidate$test)), sp$test))
      stop(label, "与当前CSV的seed52精确196/84不一致。请核对文件及患者行顺序。", call. = FALSE)
    message("患者划分核对通过：", label)
  }
  if (!is.null(known_split)) check(known_split, "显式提供的主分析split")
  if (length(split_csv) == 1L && !is.na(split_csv) && nzchar(split_csv)) {
    z <- utils::read.csv(path.expand(split_csv), stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("SourceRow", "Set") %in% names(z))) stop("划分CSV须有SourceRow和Set。")
    idx <- suppressWarnings(as.numeric(z$SourceRow))
    role <- tolower(gsub("[ _-]", "", trimws(as.character(z$Set))))
    role[role %in% c("train", "training", "developmenttrain")] <- "training"
    role[role %in% c("test", "validation", "valid", "heldout", "heldoutvalidation")] <- "validation"
    if (length(idx) != 280L || anyNA(idx) || any(idx != as.integer(idx)) ||
        anyDuplicated(idx) || !setequal(idx, seq_len(280L)) ||
        anyNA(role) || any(!role %in% c("training", "validation")))
      stop("划分CSV的行号或Set不完整。", call. = FALSE)
    if ("Source_MD5" %in% names(z) && any(is.na(z$Source_MD5) | z$Source_MD5 != dat$md5))
      stop("划分CSV的Source_MD5与当前原始CSV不一致。", call. = FALSE)
    check(list(train = idx[role == "training"], test = idx[role == "validation"]), "保存的划分CSV")
  }
  invisible(TRUE)
}

pa_vif_logistic_glm <- function(x, y, panel, cutoff = 5) {
  stopifnot(is.data.frame(x), ncol(x) >= 2L, !anyNA(x),
            length(y) == nrow(x), !anyNA(y), all(y %in% 0:1))
  vars <- names(x)
  if ("Gender" %in% vars) {
    x$Gender <- droplevels(x$Gender)
    if (!is.factor(x$Gender) || nlevels(x$Gender) != 2L)
      stop("训练分析样本Gender必须为无序二分类factor。", call. = FALSE)
  }
  table <- data.frame(
    Panel = panel, RawVariable = vars, Variable = pa_vif_label(vars),
    N = nrow(x), Method = "Logistic GLM + car::vif (raw one-df VIF/GVIF)",
    VIF = NA_real_, VIF_ge_5 = NA, Status = "OK", Detail = "",
    Scale = "Original scale", stringsAsFactors = FALSE
  )
  model_data <- data.frame(.Outcome = y, x, check.names = FALSE)
  # 内部安全列名仅用于匹配car::vif的项名，不变更原变量/数值或factor编码。
  safe_names <- paste0("x", seq_along(vars))
  names(model_data) <- c(".Outcome", safe_names)
  warnings_seen <- character()
  result <- tryCatch({
    fit <- withCallingHandlers(
      stats::glm(.Outcome ~ ., data = model_data, family = stats::binomial(),
        control = stats::glm.control(maxit = 100), na.action = stats::na.fail),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    # 以下检查与附件calculate_vif(..., method="glm")的有效性规则一致。
    if (!isTRUE(fit$converged)) stop("Logistic model did not converge")
    if (any(!is.finite(stats::coef(fit))))
      stop("Aliased or non-finite Logistic coefficients")
    if (isTRUE(fit$boundary) ||
        any(stats::fitted(fit) <= .Machine$double.eps |
            stats::fitted(fit) >= 1 - .Machine$double.eps))
      stop("Boundary fitted probabilities; possible separation")
    if (length(warnings_seen))
      stop(paste(unique(warnings_seen), collapse = "; "))
    z <- car::vif(fit)
    if (is.null(dim(z))) {
      values <- z[safe_names]
    } else {
      if (any(z[, "Df"] != 1))
        stop("Multi-df GVIF requires separate interpretation")
      # 二分类Gender为1自由度：取原始GVIF列，不能取平方根/调整后GVIF列。
      values <- z[safe_names, "GVIF"]
    }
    if (anyNA(values) || any(!is.finite(values)))
      stop("Non-finite Logistic VIF")
    as.numeric(values)
  }, error = function(e) e)
  if (inherits(result, "error")) {
    table$Status <- "UNAVAILABLE"
    table$Detail <- conditionMessage(result)
    warning(panel, "的Logistic VIF不可用：", conditionMessage(result),
            "；已标记NA，不自动改用辅助OLS。", call. = FALSE)
  } else {
    table$VIF <- result
    table$VIF_ge_5 <- result >= cutoff
  }
  table
}

pa_vif_association <- function(x, adjust_method = "BH") {
  n <- ncol(x); vars <- names(x)
  association <- diag(1, n); dimnames(association) <- list(vars, vars)
  metric <- matrix("Self", n, n, dimnames = list(vars, vars))
  p_raw <- matrix(NA_real_, n, n, dimnames = list(vars, vars))
  pairs <- utils::combn(seq_len(n), 2L)
  rows <- lapply(seq_len(ncol(pairs)), function(k) {
    i <- pairs[1L, k]; j <- pairs[2L, k]; a <- vars[i]; b <- vars[j]
    if ("Gender" %in% c(a, b)) {
      v <- if (a == "Gender") b else a
      group <- droplevels(x$Gender); value <- x[[v]]
      ss_total <- sum((value - mean(value))^2)
      group_n <- table(group); group_mean <- tapply(value, group, mean)
      ss_between <- sum(as.numeric(group_n) * (as.numeric(group_mean) - mean(value))^2)
      effect <- max(0, min(1, ss_between / ss_total))
      p <- stats::anova(stats::lm(value ~ group))[["Pr(>F)"]][1L]
      kind <- "eta_squared"; test <- "Supplementary one-way ANOVA F"
    } else {
      z <- stats::cor.test(x[[a]], x[[b]], method = "spearman", exact = FALSE)
      effect <- unname(z$estimate); p <- z$p.value
      kind <- "Spearman_rho"; test <- "Spearman cor.test (exact=FALSE)"
    }
    association[i, j] <<- association[j, i] <<- effect
    metric[i, j] <<- metric[j, i] <<- kind
    p_raw[i, j] <<- p_raw[j, i] <<- p
    data.frame(Variable1 = a, Variable2 = b, Metric = kind, Association = effect,
      N = nrow(x), P_raw = p, P_method = test, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  tab$P_adjusted <- stats::p.adjust(tab$P_raw, method = adjust_method)
  p_adjusted <- p_raw
  for (k in seq_len(nrow(tab))) {
    i <- pairs[1L, k]; j <- pairs[2L, k]
    p_adjusted[i, j] <- p_adjusted[j, i] <- tab$P_adjusted[k]
  }
  list(association = association, metric = metric, p_raw = p_raw,
       p_adjusted = p_adjusted, pairs = tab)
}

# -----------------------------------------------------------------------------
# 参考图排版参数：fontsize为pt；geom文字/气泡/点大小为mm；画布单位为inch。
# 29变量图保留3组括号；7变量图无括号；色条均居中放在矩阵下方。
# -----------------------------------------------------------------------------
PA_VIF_STYLE <- list(
  All29 = list(width = 9.7, height = 8.1, axis_pt = 6.5, cell_mm = 1.7,
    star_mm = 2.0, bubble_mm = 7, group_mm = 3.0, vif_point_mm = 2.8,
    vif_title_pt = 10, vif_tick_pt = 8, legend_title_pt = 10, legend_tick_pt = 8,
    legend_width_mm = 70, legend_height_mm = 3.5, legend_gap_mm = 6.5,
    vif_max = 12.5, vif_step = 2.5, vif_width_ratio = .255, vif_gap = .85,
    left_margin_pt = 20, bottom_margin_pt = 68, show_groups = TRUE),
  Top7 = list(width = 5.2, height = 5.0, axis_pt = 10, cell_mm = 3.0,
    star_mm = 3.3, bubble_mm = 10.5, group_mm = 3.0, vif_point_mm = 2.8,
    vif_title_pt = 12, vif_tick_pt = 8.5, legend_title_pt = 12, legend_tick_pt = 8.5,
    legend_width_mm = 90, legend_height_mm = 3.5, legend_gap_mm = 6.5,
    vif_max = 5, vif_step = 1, vif_width_ratio = .296, vif_gap = .20,
    left_margin_pt = 4, bottom_margin_pt = 77, show_groups = FALSE)
)
PA_VIF_PLOT_ORDER7 <- c(
  "T", "A18OXOF", "A18OHF", "A18OH11DOX", "Cortisone", "A18OHB", "Androstenedione"
)

pa_vif_plot <- function(a, vif, clusters, title = NULL, n_sample = NULL,
                        p_family = NULL, cutoff = 5) {
  vars <- unlist(clusters, use.names = FALSE)
  n <- length(vars)
  large <- n > 20L
  style <- PA_VIF_STYLE[[if (large) "All29" else "Top7"]]
  if (!large && setequal(vars, PA_VIF_PLOT_ORDER7)) vars <- PA_VIF_PLOT_ORDER7
  mat <- a$association[vars, vars, drop = FALSE]
  pp <- a$p_adjusted[vars, vars, drop = FALSE]
  labels <- pa_vif_label(vars)
  d <- expand.grid(Row = seq_len(n), Column = seq_len(n))
  d$Association <- mat[cbind(d$Row, d$Column)]
  d$P <- pp[cbind(d$Row, d$Column)]
  d$X <- d$Column; d$Y <- n - d$Row + 1
  d$Stars <- ifelse(is.na(d$P), "", ifelse(d$P < .001, "***",
                        ifelse(d$P < .01, "**", ifelse(d$P < .05, "*", ""))))
  # 只修正显示的-0.00，不改动任何计算值或导出的矩阵。
  d$Number <- sprintf("%.2f", ifelse(abs(d$Association) < .005, 0, d$Association))
  lower <- d[d$Row > d$Column, , drop = FALSE]
  upper <- d[d$Row < d$Column, , drop = FALSE]
  diagonal <- d[d$Row == d$Column, , drop = FALSE]

  # 在同一个坐标面板中绘制矩阵和VIF，严格保证每一行上下对齐。
  # coord_fixed使矩阵色块保持正方形，VIF标题不再漂浮到整页顶部。
  vv <- vif[match(vars, vif$RawVariable), , drop = FALSE]
  vv$Y <- n - seq_len(n) + 1
  finite_max <- max(c(0, vv$VIF[is.finite(vv$VIF)]))
  x_upper <- max(style$vif_max, ceiling(finite_max / style$vif_step) * style$vif_step)
  vif_start <- n + .5 + style$vif_gap
  vif_width <- n * style$vif_width_ratio
  plot_end <- vif_start + vif_width + .15
  vif_map <- function(z) vif_start + z / x_upper * vif_width
  vv$PlotVIF <- ifelse(is.infinite(vv$VIF), x_upper * .97, vv$VIF)
  vv$X <- vif_map(vv$PlotVIF)
  tick_values <- seq(0, x_upper, by = style$vif_step)
  ticks <- data.frame(X = vif_map(tick_values), Label = format(tick_values, trim = TRUE))
  # 29项的参考刻度保留1位小数；7项为0、1、2、3、4、5。
  if (large) ticks$Label <- sprintf("%.1f", tick_values)

  legend_title <- if ("Gender" %in% vars)
    expression(paste("Association (", rho, " / ", eta^2, ")")) else expression(Spearman~rho)
  # 对实际保留eta²的29变量图使用混合度量图例，不误写为纯Spearman。
  # 风格参照两张图片，统计口径仍与上一版相同。
  keep_oob <- function(x, range, ...) x
  p <- ggplot2::ggplot() +
    ggplot2::geom_tile(data = lower, ggplot2::aes(X, Y, fill = Association),
      width = .97, height = .97) +
    ggplot2::geom_text(data = lower[abs(lower$Association) < .5, ],
      ggplot2::aes(X, Y, label = Number), color = "grey20", size = style$cell_mm) +
    ggplot2::geom_text(data = lower[abs(lower$Association) >= .5, ],
      ggplot2::aes(X, Y, label = Number), color = "white", size = style$cell_mm) +
    ggplot2::geom_point(data = upper,
      ggplot2::aes(X, Y, size = abs(Association), fill = Association),
      shape = 21, color = "transparent", stroke = 0) +
    ggplot2::geom_text(data = upper[upper$Stars != "", ],
      ggplot2::aes(X, Y, label = Stars), color = "white", size = style$star_mm,
      fontface = "bold") +
    ggplot2::geom_point(data = diagonal,
      ggplot2::aes(X, Y, size = abs(Association), fill = Association),
      shape = 21, color = "transparent", stroke = 0) +
    ggplot2::geom_text(data = diagonal, ggplot2::aes(X, Y, label = "1.00"),
      color = "white", size = style$cell_mm) +
    ggplot2::geom_segment(data = ticks,
      ggplot2::aes(x = X, xend = X, y = .5, yend = n + .5),
      color = "grey92", linewidth = .35) +
    ggplot2::geom_segment(data = vv[!is.na(vv$VIF), , drop = FALSE],
      ggplot2::aes(x = vif_start, xend = X, y = Y, yend = Y),
      color = "grey75", linewidth = .4) +
    ggplot2::annotate("segment", x = vif_map(cutoff), xend = vif_map(cutoff),
      y = .5, yend = n + .5, color = "grey30", linetype = "dashed", linewidth = .6) +
    ggplot2::geom_point(data = vv[!is.na(vv$VIF), , drop = FALSE],
      ggplot2::aes(X, Y, color = VIF >= cutoff),
      size = style$vif_point_mm) +
    ggplot2::geom_text(data = vv[is.infinite(vv$VIF), , drop = FALSE],
      ggplot2::aes(X, Y, label = "Inf"), hjust = 1.2, color = "#D7193F", size = 2.6) +
    ggplot2::geom_text(data = vv[is.na(vv$VIF), , drop = FALSE],
      ggplot2::aes(x = vif_start + .08 * vif_width, y = Y, label = "NA"),
      color = "grey55", size = 2.5) +
    ggplot2::geom_text(data = ticks, ggplot2::aes(X, y = .04, label = Label),
      color = "grey40", size = style$vif_tick_pt / ggplot2::.pt, vjust = .7) +
    ggplot2::annotate("text", x = vif_start + vif_width / 2, y = n + .97,
      label = "VIF value", size = style$vif_title_pt / ggplot2::.pt,
      fontface = "bold", vjust = .2) +
    ggplot2::scale_color_manual(values = c("FALSE" = "grey55", "TRUE" = "#D7193F"), guide = "none") +
    # 采用参考PNG中的柔和红蓝端点；只调整配色，不改变数值。
    ggplot2::scale_fill_gradient2(low = "#3365A8", mid = "#F7F7F2", high = "#A32A31",
      limits = c(-1, 1), midpoint = 0, name = legend_title) +
    ggplot2::scale_size_area(max_size = style$bubble_mm, limits = c(0, 1), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(.5, plot_end), oob = keep_oob,
      breaks = seq_len(n), labels = labels, position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(.5, n + .5), oob = keep_oob,
      breaks = seq_len(n), labels = rev(labels), expand = c(0, 0)) +
    ggplot2::coord_fixed(ratio = 1, clip = "off") +
    ggplot2::guides(fill = ggplot2::guide_colorbar(direction = "horizontal",
      title.position = "top", title.hjust = 0,
      barwidth = grid::unit(style$legend_width_mm, "mm"),
      barheight = grid::unit(style$legend_height_mm, "mm"),
      ticks.colour = "white")) +
    ggplot2::theme_void(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = style$axis_pt, angle = 50,
        hjust = 0, vjust = 0, face = "bold", color = "black"),
      axis.text.y = ggplot2::element_text(size = style$axis_pt, hjust = 1,
        face = "bold", color = "black", margin = ggplot2::margin(r = 5)),
      legend.title = ggplot2::element_text(size = style$legend_title_pt, face = "plain"),
      legend.text = ggplot2::element_text(size = style$legend_tick_pt, color = "black"),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      # 位置坐标相对于主面板。固定在矩阵中心，而不是包含VIF的整页中心。
      legend.position = c((n / 2) / (plot_end - .5),
        -style$legend_gap_mm / (n * if (large) 5.6 else 10.2)),
      legend.justification = c(.5, 1),
      plot.margin = ggplot2::margin(3, 5, style$bottom_margin_pt, style$left_margin_pt)
    )
  if (isTRUE(style$show_groups)) {
    sizes <- lengths(clusters)
    group <- data.frame(Cluster = names(clusters),
      Start = c(1, head(cumsum(sizes), -1L) + 1), End = cumsum(sizes))
    group$Top <- n - group$Start + 1; group$Bottom <- n - group$End + 1
    group$Middle <- (group$Top + group$Bottom) / 2
    boundaries <- head(cumsum(sizes), -1L) + .5
    p <- p +
      ggplot2::geom_segment(data = data.frame(Boundary = boundaries),
        ggplot2::aes(x = Boundary, xend = Boundary, y = .5, yend = n + .5),
        color = "white", linewidth = .7) +
      ggplot2::geom_segment(data = data.frame(Boundary = n - boundaries + 1),
        ggplot2::aes(x = .5, xend = n + .5, y = Boundary, yend = Boundary),
        color = "white", linewidth = .7) +
      ggplot2::geom_segment(data = group,
        ggplot2::aes(x = -4.35, xend = -4.35, y = Bottom - .35, yend = Top + .35),
        color = "black", linewidth = .55) +
      ggplot2::geom_segment(data = group,
        ggplot2::aes(x = -4.35, xend = -4.05, y = Top + .35, yend = Top + .35),
        color = "black", linewidth = .55) +
      ggplot2::geom_segment(data = group,
        ggplot2::aes(x = -4.35, xend = -4.05, y = Bottom - .35, yend = Bottom - .35),
        color = "black", linewidth = .55) +
      ggplot2::geom_text(data = group, ggplot2::aes(x = -4.90, y = Middle, label = Cluster),
        angle = 90, size = style$group_mm, fontface = "bold")
  }
  p
}


pa_vif_run <- function(input_csv = getOption("pa.vif.input", NULL),
                       output_dir = getOption("pa.vif.output", NULL),
                       split_csv = getOption("pa.vif.split_csv", ""),
                       known_split = getOption("pa.vif.split", NULL),
                       p_adjust_scope = getOption("pa.vif.p_adjust_scope", "within_panel"),
                       install_missing = getOption("pa.vif.install_missing", TRUE),
                       png_dpi = getOption("pa.vif.png_dpi", 300)) {
  p_adjust_scope <- match.arg(p_adjust_scope, c("within_panel", "all29"))
  if (length(png_dpi) != 1L || !is.finite(png_dpi) || png_dpi < 72)
    stop("png_dpi须为不小于72的单个数值。")
  pa_vif_require(install_missing)
  dat <- pa_vif_read(input_csv)
  sp <- pa_vif_exact_split(dat$y)
  pa_vif_check_split(sp, dat, split_csv, known_split)
  training <- dat$x[sp$train, , drop = FALSE]
  # 两张图固定用29列共同完整观测，避免7变量图偷偷增加/更换样本。
  complete <- stats::complete.cases(training)
  used <- training[complete, , drop = FALSE]
  # Result与两张图使用的完整训练行严格对齐；验证/前瞻结局不进入VIF。
  y_used <- dat$y[sp$train][complete]
  used$Gender <- droplevels(used$Gender)
  if (nrow(used) <= 29L) stop("29变量完整训练样本不足30例。")
  constant <- names(used)[vapply(used, function(z) length(unique(z)) < 2L, logical(1))]
  if (length(constant)) stop("以下变量在分析样本内无变异，不能计算VIF：",
                             paste(constant, collapse = ", "), call. = FALSE)
  if (any(!complete)) message("训练196例中有", sum(!complete),
    "例至少1个候选变量缺失；两张图固定使用同一", nrow(used), "例完整观测。")
  message("seed52划分：训练", length(sp$train), "；验证", length(sp$test),
          "。当前关联/VIF仅使用训练集，分析n=", nrow(used), "。")
  message("训练结局分布：No=", sum(dat$y[sp$train] == 0L),
          "，Yes=", sum(dat$y[sp$train] == 1L))
  message("VIF方法：各面板分别拟合Result ~ 全部当前变量的二项Logistic，",
          "再调用car::vif；1自由度取原始VIF/GVIF，不取平方根。")
  if (is.null(output_dir) || !length(output_dir) || !nzchar(output_dir)) {
    output_dir <- tempfile(pattern = paste0("Training29_Top7_LogisticGLM_VIF_",
      format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = dirname(dat$path))
  }
  output_dir <- path.expand(output_dir)
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
    stop("输出目录非空；请设置新的pa.vif.output，避免混合不同运行结果。", call. = FALSE)
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) stop("无法创建输出目录。")
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  csv <- function(z, name, row.names = FALSE) utils::write.csv(
    z, file.path(output_dir, name), row.names = row.names, fileEncoding = "UTF-8")
  split_table <- data.frame(SourceRow = seq_len(280L), Set = ifelse(seq_len(280L) %in% sp$train,
    "Training", "Validation"), Result = dat$y, Source_MD5 = dat$md5)
  csv(split_table, "Split_seed52_196_84.csv")
  missing_reason <- vapply(seq_len(nrow(training)), function(i)
    paste(names(training)[vapply(training[i, , drop = FALSE], is.na, logical(1))], collapse = ";"), character(1))
  csv(data.frame(TrainingRow = seq_len(196L), SourceRow = sp$train,
    Included_in_both_panels = complete, MissingVariables = missing_reason), "Training_Analysis_Rows.csv")
  csv(data.frame(RawVariable = names(training), N_Training = nrow(training),
    N_Missing = vapply(training, function(z) sum(is.na(z)), integer(1))), "Training_Missingness.csv")
  ordered29 <- unlist(PA_VIF_CLUSTERS29, use.names = FALSE)
  x29 <- used[, ordered29, drop = FALSE]
  x7 <- used[, PA_VIF_VARS7, drop = FALSE]
  a29 <- pa_vif_association(x29)
  a7 <- pa_vif_association(x7)
  if (p_adjust_scope == "all29") {
    a7$p_adjusted <- a29$p_adjusted[PA_VIF_VARS7, PA_VIF_VARS7, drop = FALSE]
    a7$pairs$P_adjusted <- mapply(function(a, b) a29$p_adjusted[a, b],
                                a7$pairs$Variable1, a7$pairs$Variable2)
  }
  v29 <- pa_vif_logistic_glm(x29, y_used, "29_variables")
  v7 <- pa_vif_logistic_glm(x7, y_used, "7_variables")
  p29 <- pa_vif_plot(a29, v29, PA_VIF_CLUSTERS29,
    "A  Training cohort: 29 candidate predictors", nrow(used), "406 unique pairs")
  p7 <- pa_vif_plot(a7, v7, PA_VIF_CLUSTERS7,
    "B  Training cohort: final 7 predictors", nrow(used),
    if (p_adjust_scope == "all29") "all 406 candidate pairs" else "21 unique pairs")
  panels <- list(
    All29 = list(x = x29, association = a29, vif = v29, plot = p29, width = PA_VIF_STYLE[["All29"]]$width, height = PA_VIF_STYLE[["All29"]]$height),
    Top7 = list(x = x7, association = a7, vif = v7, plot = p7, width = PA_VIF_STYLE[["Top7"]]$width, height = PA_VIF_STYLE[["Top7"]]$height)
  )
  for (nm in names(panels)) {
    z <- panels[[nm]]; prefix <- paste0("Training_", nm)
    csv(z$vif, paste0(prefix, "_LogisticGLM_VIF.csv"))
    csv(z$association$association, paste0(prefix, "_Association_Matrix.csv"), TRUE)
    csv(z$association$metric, paste0(prefix, "_Association_Metric.csv"), TRUE)
    csv(z$association$p_raw, paste0(prefix, "_P_raw.csv"), TRUE)
    csv(z$association$p_adjusted, paste0(prefix, "_P_BH.csv"), TRUE)
    csv(z$association$pairs, paste0(prefix, "_Pairwise_Statistics.csv"))
    # Cairo可嵌入字体，减少不同电脑打开PDF时的替代字体/希腊字母差异。
    pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
    ggplot2::ggsave(file.path(output_dir, paste0(prefix, "_Correlation_VIF.pdf")),
      plot = z$plot, width = z$width, height = z$height, units = "in", device = pdf_device,
      bg = "white", limitsize = FALSE)
    ggplot2::ggsave(file.path(output_dir, paste0(prefix, "_Correlation_VIF.png")),
      plot = z$plot, width = z$width, height = z$height, units = "in", dpi = png_dpi,
      bg = "white", limitsize = FALSE)
  }
  csv(rbind(v29, v7), "Combined_VIF_29_and_7.csv")
  # 不可用面板不能把最大VIF写成-Inf，也不能把超阈值数量写成0。
  max_vif <- function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)
  count_high <- function(z) if (anyNA(z)) NA_integer_ else sum(z >= 5)
  csv(data.frame(Panel = c("29_variables", "7_variables"), N = nrow(used),
    Number_of_predictors = c(29L, 7L), Pair_tests = c(406L, 21L),
    Max_VIF = c(max_vif(v29$VIF), max_vif(v7$VIF)),
    N_VIF_ge_5 = c(count_high(v29$VIF), count_high(v7$VIF)),
    N_VIF_available = c(sum(!is.na(v29$VIF)), sum(!is.na(v7$VIF))),
    Status = c(paste(unique(v29$Status), collapse = ";"),
               paste(unique(v7$Status), collapse = ";"))), "VIF_Summary.csv")
  writeLines(c(
    "PA study: training-only mixed association and Logistic GLM VIF (car::vif).",
    paste0("Input CSV: ", dat$path), paste0("Source MD5: ", dat$md5),
    "Exact split: seed52; largest-remainder allocation; RNG Mersenne-Twister/Inversion/Rejection.",
    paste0("Development N=280; training N=196; validation N=84; analysed complete training N=", nrow(used)),
    "No validation/prospective rows enter association or the Logistic VIF model.",
    "Both panels use the same complete training rows and original-scale predictors.",
    "VIF model: glm(Result ~ all current predictors, family=binomial(), control=glm.control(maxit=100)); then car::vif(fit).",
    "29-predictor and 7-predictor Logistic models are fitted independently with their own current predictor sets.",
    "For one-df terms, use raw VIF/GVIF; never GVIF^(1/(2*Df)) or sqrt(GVIF).",
    "Logistic VIF uses the fitted coefficient correlation matrix; it can differ from unweighted auxiliary OLS VIF and depends on the outcome.",
    "Nonconvergence, aliased/non-finite coefficients, boundary probabilities, fitting warnings or non-finite VIF cause UNAVAILABLE/NA; no OLS fallback.",
    paste0("29-predictor status: ", paste(unique(v29$Status), collapse = "; "),
           "; detail: ", paste(unique(v29$Detail), collapse = "; ")),
    paste0("7-predictor status: ", paste(unique(v7$Status), collapse = "; "),
           "; detail: ", paste(unique(v7$Detail), collapse = "; ")),
    "Numeric pairs: Spearman rho. Gender-numeric pairs: raw eta-squared; supplemental ANOVA F tests.",
    paste0("BH adjustment scope: ", p_adjust_scope, ". Diagonals are not tested."),
    "Gender is an unordered two-level factor in both association and the Logistic VIF model (one df).",
    "VIF>=5 is highlighted, not an automatic removal rule.",
    "Figure style follows the supplied references: square cells, top labels at 50 degrees, no overall title/caption or VIF point values.",
    "29-variable figure retains cluster brackets; 7-variable figure has no brackets.",
    "PDF uses Cairo with embedded fonts when available; otherwise the standard PDF device.",
    paste0("7-variable plot order: ", paste(PA_VIF_PLOT_ORDER7, collapse=", ")),
    "Log transforms can change VIF. These figures diagnose raw scales, matching the supplied figure code.",
    "R glm documentation: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html",
    "car::vif documentation: https://rdrr.io/cran/car/man/vif.html"
  ), file.path(output_dir, "Methods_and_Audit.txt"), useBytes = TRUE)
  utils::capture.output(utils::sessionInfo(), file = file.path(output_dir, "R_sessionInfo.txt"))
  result <- list(input_csv = dat$path, input_md5 = dat$md5, split = sp,
    analysis_source_rows = sp$train[complete], n_training = 196L, n_analyzed = nrow(used),
    vars29 = ordered29, vars7 = PA_VIF_VARS7, plot_order7 = PA_VIF_PLOT_ORDER7,
    figure_style = PA_VIF_STYLE, vif29 = v29, vif7 = v7,
    association29 = a29, association7 = a7, plot29 = p29, plot7 = p7,
    p_adjust_scope = p_adjust_scope, scale = "Original scale",
    vif_method = "Logistic GLM + car::vif (raw one-df VIF/GVIF)", output_dir = output_dir)
  saveRDS(result, file.path(output_dir, "PA_Training29_Top7_LogisticGLM_VIF_Results.rds"))
  print(v29[, c("RawVariable", "VIF", "Status")], row.names = FALSE)
  cat("\n指定7变量（独立重新计算）的VIF：\n")
  print(v7[, c("RawVariable", "VIF", "Status")], row.names = FALSE)
  if (interactive()) { print(p29); print(p7) }
  message("完成。图、表及审计文件已保存至：", output_dir)
  invisible(result)
}

if (isTRUE(getOption("pa.vif.autorun", TRUE))) {
  PA_VIF_RESULTS <- pa_vif_run()
}
