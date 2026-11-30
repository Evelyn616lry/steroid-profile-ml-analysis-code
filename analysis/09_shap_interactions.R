# =============================================================================
# PA研究：冻结TabPFN V2、7变量、Validation Cohort（84例）SHAP交互热图
# 2026-10-22；独立完整R脚本。复用原SHAP结果，不需source旧脚本或启动Python。
#
# 【最简单的运行方式】
# source(file.choose(), encoding = "UTF-8")  # 选择本R脚本
# 若当前R会话没有原SHAP对象，接下来选择以下任一原SHAP数值结果：
#   1. TabPFN_SHAP_Both_Cohorts_Results.rds（自动仅取$Validation）
#   2. 01_Validation84/TabPFN_SHAP_Results.rds
# 不要选择性能指标RDS、模型bundle、PNG/PDF或仅含普通SHAP值的CSV。
#
# 【指定路径】
# options(pa.tabih.input = "/原SHAP输出目录/TabPFN_SHAP_Both_Cohorts_Results.rds",
#         pa.tabih.output_parent = "/希望保存热图的目录")
# source("/本脚本所在目录/PA_TabPFN_Top7_Validation84_SHAP_Interaction_Heatmap_Complete.R",
#        encoding = "UTF-8")
#
# 【已有内存对象】
# options(pa.tabih.autorun = FALSE)
# source(file.choose(), encoding = "UTF-8")
# PA_TABPFN_VALIDATION_INTERACTION <- run_pa_tabpfn_validation_interaction(
#   PA_TABPFN_SHAP_BOTH)               # 或 PA_TABPFN_SHAP_BOTH$Validation
#
# 【可选外观】
# options(pa.tabih.dpi = 600L, pa.tabih.width = 8.2, pa.tabih.height = 7.5,
#         pa.tabih.font = "sans", pa.tabih.digits = 4L,
#         pa.tabih.order = "model",    # "model"保留冻结顺序；"importance"按Mean|SHAP|
#         pa.tabih.export_offdiag = TRUE, pa.tabih.show = TRUE)
#
# 主图：7x7对称矩阵，单元格为84例的mean(abs(I_ij))，概率贡献尺度。
# 对角线为SHAP主效应；非对角线为SHAP交互值，保留原定义中的1/2系数。
# 额外导出隐藏对角线的交互图，便于观察21对变量的交互强度。
# 每对变量总贡献为2*I_ij；表格同时导出I_ij和2*I_ij的汇总，热图不混用二者。
#
# 优先复用原S_inter（84x7x7）。有完整128联盟缓存时，额外由解析公式逐项
# 核对；S_inter缺失但缓存完整时直接恢复交互，不产生新模型预测。
# 普通SHAP矩阵、SHAP列间相关系数、依赖图着色都不能替代SHAP交互值。
# 本脚本不拟合模型、不选择阈值、不更改背景患者、不重新做Bootstrap。
# 原SHAP解释须来自训练背景及冻结模型Pr(Result=1/Yes)，不是二分类标签。
# 交互反映给定模型及背景下的归因，不代表统计显著性或因果作用。
# 方法：https://arxiv.org/html/1802.03888v3（Section 4, Equations 3-6）
# =============================================================================

PAIH_VERSION <- "2026-10-22-validation84-interaction-v1"
PAIH_FEATURES <- c("A18OHB", "A18OH11DOX", "Cortisone", "A18OHF",
                   "A18OXOF", "Androstenedione", "T")
PAIH_LABELS <- c(A18OHB = "18-OHB", A18OH11DOX = "18-OH-DOC",
  Cortisone = "Cortisone", A18OHF = "18-OHF", A18OXOF = "18-OXOF",
  Androstenedione = "Androstenedione", T = "T")

paih_config <- function() {
  op <- function(key, default) getOption(paste0("pa.tabih.", key), default)
  cfg <- list(input = op("input", ""), output_parent = op("output_parent", ""),
    dpi = op("dpi", 600L), width = op("width", 8.2), height = op("height", 7.5),
    font = op("font", "sans"), digits = op("digits", 4L),
    order = op("order", "model"), export_offdiag = op("export_offdiag", TRUE),
    show = op("show", interactive()), install_r = op("install_r", TRUE),
    tolerance = 1e-8, reload_tolerance = 1e-5)
  for (key in c("input", "output_parent", "font", "order")) {
    z <- cfg[[key]]
    if (!is.character(z) || length(z) != 1L || is.na(z))
      stop(key, "须为单个字符串。", call. = FALSE)
  }
  for (key in c("dpi", "digits", "width", "height")) {
    z <- cfg[[key]]
    if (!is.numeric(z) || length(z) != 1L || !is.finite(z) || z <= 0)
      stop(key, "须为正数。", call. = FALSE)
  }
  if (cfg$dpi < 72 || cfg$dpi != as.integer(cfg$dpi) ||
      cfg$digits > 8 || cfg$digits != as.integer(cfg$digits))
    stop("dpi须为>=72的整数；digits须为1-8的整数。", call. = FALSE)
  if (!cfg$order %in% c("model", "importance")) stop("order只能为model或importance。")
  for (key in c("show", "export_offdiag", "install_r"))
    if (!is.logical(cfg[[key]]) || length(cfg[[key]]) != 1L || is.na(cfg[[key]]))
      stop(key, "须为TRUE或FALSE。", call. = FALSE)
  cfg
}

paih_select_validation <- function(a) {
  if (!is.list(a)) stop("输入不是原SHAP结果list。", call. = FALSE)
  if (!is.null(a$Validation)) a <- a$Validation
  if (!is.list(a) || is.null(a$cohort) ||
      !identical(as.character(a$cohort), "Validation"))
    stop("必须使用明确标记为Validation的原SHAP结果，不能用Prospective/Training结果。",
         call. = FALSE)
  a
}

paih_load <- function(input, cfg) {
  origin <- ""; source_name <- "R object"
  if (is.null(input) && nzchar(cfg$input)) input <- cfg$input
  if (is.null(input)) {
    for (nm in c("PA_TABPFN_SHAP_BOTH", "PA_TABPFN_SHAP_VALIDATION", "PA_TABPFN_SHAP")) {
      if (!exists(nm, envir = .GlobalEnv, inherits = FALSE)) next
      z <- get(nm, envir = .GlobalEnv, inherits = FALSE)
      candidate <- tryCatch(paih_select_validation(z), error = function(e) NULL)
      if (!is.null(candidate)) { input <- z; source_name <- nm; break }
    }
  }
  if (is.null(input)) {
    if (!interactive()) stop("请用pa.tabih.input指定原SHAP结果RDS，或显式传入原SHAP对象。")
    message("请选择双队列SHAP结果RDS，或01_Validation84下的TabPFN_SHAP_Results.rds。")
    input <- file.choose()
  }
  if (is.character(input) && length(input) == 1L && !is.na(input)) {
    input <- path.expand(input)
    if (dir.exists(input)) {
      candidates <- file.path(input, c("TabPFN_SHAP_Both_Cohorts_Results.rds",
        "01_Validation84/TabPFN_SHAP_Results.rds", "TabPFN_SHAP_Results.rds"))
      candidates <- candidates[file.exists(candidates)]
      if (!length(candidates)) stop("该目录下未找到原SHAP结果RDS。", call. = FALSE)
      input <- candidates[1L]
    }
    if (!file.exists(input) || !grepl("\\.rds$", input, ignore.case = TRUE))
      stop("请提供有效的原SHAP结果.rds文件。", call. = FALSE)
    origin <- normalizePath(input, winslash = "/", mustWork = TRUE)
    source_name <- origin; input <- readRDS(origin)
  }
  a <- paih_select_validation(input)
  parent <- cfg$output_parent
  if (!nzchar(parent)) {
    parent <- if (nzchar(origin)) dirname(origin) else a$output_dir
    if (is.null(parent) || length(parent) != 1L || !nzchar(parent)) parent <- getwd()
  }
  list(a = a, origin = origin, source_name = source_name, parent = path.expand(parent))
}

paih_align <- function(a) {
  f <- as.character(a$features)
  if (length(f) != 7L || anyNA(f) || anyDuplicated(f) || !setequal(f, PAIH_FEATURES))
    stop("变量不符合本研究冻结的7变量集合。", call. = FALSE)
  S <- as.matrix(a$S)
  if (!is.numeric(S) || !identical(dim(S), c(84L, 7L)) || any(!is.finite(S)))
    stop("Validation的普通SHAP矩阵S必须是无缺失的84x7数值矩阵。", call. = FALSE)
  if (!is.null(colnames(S))) {
    if (anyDuplicated(colnames(S)) || !setequal(colnames(S), f)) stop("S的列名与模型变量不符。")
    S <- S[, f, drop = FALSE]
  } else colnames(S) <- f  # 原格式无列名时按a$features定义的冻结顺序
  a$features <- f; a$S <- S
  I <- a$S_inter
  if (!is.null(I)) {
    if (!is.numeric(I) || !identical(dim(I), c(84L, 7L, 7L)) || any(!is.finite(I)))
      stop("S_inter必须是无缺失的84x7x7数组，不能用84x7的普通SHAP矩阵代替。")
    dn <- dimnames(I)
    for (j in 2:3) {
      nm <- if (is.null(dn)) NULL else dn[[j]]
      if (!is.null(nm) && (anyDuplicated(nm) || !setequal(nm, f)))
        stop("S_inter的变量维度名称与7变量不符。")
    }
    ix <- if (is.null(dn) || is.null(dn[[2L]])) seq_along(f) else match(f, dn[[2L]])
    iy <- if (is.null(dn) || is.null(dn[[3L]])) seq_along(f) else match(f, dn[[3L]])
    I <- I[, ix, iy, drop = FALSE]
    dimnames(I) <- list(rownames(S), f, f); a$S_inter <- I
  }
  a
}

# 根据原保存的128个联盟概率，解析计算精确SHAP及SHAP交互；不调用模型。
paih_exact_from_cache <- function(a) {
  if (is.null(a$coalition_values)) return(NULL)
  f <- a$features; p <- length(f); ids <- 0:(2^p - 1L)
  Z <- vapply(seq_len(p), function(j)
    as.integer(bitwAnd(ids, bitwShiftL(1L, j - 1L)) != 0L), integer(length(ids)))
  colnames(Z) <- f; sizes <- rowSums(Z)
  V <- as.matrix(a$coalition_values)
  if (!is.numeric(V) || !identical(dim(V), c(84L, 128L)) || any(!is.finite(V)))
    stop("coalition_values必须是完整无缺失的84x128联盟概率矩阵。")
  if (any(V < -1e-8 | V > 1 + 1e-8)) stop("联盟值超出[0,1]，与概率尺度不符。")
  saved <- a$coalitions
  if (!is.list(saved) || is.null(saved$Z) || is.null(saved$id))
    stop("联盟缓存存在，但缺少原coalitions$Z和$id，不能猜测128列的含义。")
  oldZ <- as.matrix(saved$Z)
  if (!identical(dim(oldZ), c(128L, 7L)) || anyNA(oldZ) || any(!oldZ %in% c(0, 1)))
    stop("联盟mask定义无效。")
  if (!is.null(colnames(oldZ))) {
    if (anyDuplicated(colnames(oldZ)) || !setequal(colnames(oldZ), f))
      stop("联盟mask的变量名称与冻结模型不符。")
    oldZ <- oldZ[, f, drop = FALSE]
  }
  old_ids <- as.integer(oldZ %*% 2^(seq_len(p) - 1L))
  if (anyDuplicated(old_ids) || !setequal(old_ids, ids) ||
      !identical(as.integer(saved$id), old_ids)) stop("联盟mask与$id顺序不一致。")
  if (!is.null(colnames(V)) && !identical(colnames(V), paste0("mask", old_ids)))
    stop("联盟概率列名与mask顺序不一致。")
  V <- V[, match(ids, old_ids), drop = FALSE]
  S <- matrix(0, 84L, p, dimnames = list(NULL, f))
  I <- array(0, c(84L, p, p), dimnames = list(NULL, f, f))
  for (j in seq_len(p)) {
    ix <- which(Z[, j] == 0L); b <- bitwShiftL(1L, j - 1L)
    w <- factorial(sizes[ix]) * factorial(p - sizes[ix] - 1L) / factorial(p)
    S[, j] <- drop((V[, ids[ix] + b + 1L, drop = FALSE] - V[, ix, drop = FALSE]) %*% w)
  }
  for (i in seq_len(p - 1L)) for (j in seq.int(i + 1L, p)) {
    ix <- which(Z[, i] == 0L & Z[, j] == 0L)
    bi <- bitwShiftL(1L, i - 1L); bj <- bitwShiftL(1L, j - 1L)
    # 文献定义包含1/2。两个对称单元格之和才是一对变量的总贡献。
    w <- factorial(sizes[ix]) * factorial(p - sizes[ix] - 2L) / (2 * factorial(p - 1L))
    delta <- V[, ids[ix] + bi + bj + 1L, drop = FALSE] -
      V[, ids[ix] + bi + 1L, drop = FALSE] -
      V[, ids[ix] + bj + 1L, drop = FALSE] + V[, ix, drop = FALSE]
    I[, i, j] <- I[, j, i] <- drop(delta %*% w)
  }
  for (j in seq_len(p)) I[, j, j] <- S[, j] - rowSums(I[, j, ])
  list(S = S, S_inter = I, baseline = V[, 1L], probability = V[, 128L])
}

paih_validate <- function(a, cfg) {
  a <- paih_align(a); n <- nrow(a$S); f <- a$features
  if (is.null(a$scale) || length(a$scale) != 1L || is.na(a$scale) ||
      !grepl("probability", a$scale, ignore.case = TRUE) ||
      grepl("log.?odds|logit", a$scale, ignore.case = TRUE))
    stop("原结果必须明确为Pr(Result=1/Yes)的probability尺度。")
  if (!is.list(a$model_info) ||
      !identical(as.character(a$model_info$model_version), "V2"))
    stop("model_info未确认本研究冻结的TabPFN V2模型；请选原完整SHAP结果。")
  base <- a$baseline; prob <- a$probability
  if (!is.numeric(base) || length(base) != 1L || !is.finite(base) || base < 0 || base > 1 ||
      !is.numeric(prob) || length(prob) != n || any(!is.finite(prob)) || any(prob < 0 | prob > 1))
    stop("原baseline或84例预测概率无效。")
  if (!is.null(a$cohort_rows) &&
      (length(a$cohort_rows) != n || anyNA(a$cohort_rows) ||
       anyDuplicated(a$cohort_rows) || !setequal(a$cohort_rows, seq_len(n))))
    stop("cohort_rows不是完整且无重复的Validation 1-84行。")
  if (!is.null(a$source_rows) &&
      (length(a$source_rows) != n || anyNA(a$source_rows) || anyDuplicated(a$source_rows)))
    stop("Validation来源行号缺失或重复。")
  cache <- paih_exact_from_cache(a)
  cache_error <- rep(NA_real_, n)
  origin <- "Original S_inter"
  if (!is.null(cache)) {
    if (max(abs(cache$S - a$S)) > cfg$tolerance ||
        max(abs(cache$baseline - base)) > cfg$tolerance ||
        max(abs(cache$probability - prob)) > cfg$tolerance)
      stop("128联盟缓存与原SHAP/基线/概率不一致，停止绘图。")
    if (is.null(a$S_inter)) {
      a$S_inter <- cache$S_inter; origin <- "Reconstructed from original 128-coalition cache"
    }
    cache_error <- apply(abs(a$S_inter - cache$S_inter), 1L, max)
    if (max(cache_error) > cfg$tolerance)
      stop("S_inter与精确联盟公式不一致；请检查是否错误乘2或混用了其他背景。")
  }
  if (is.null(a$S_inter)) stop(paste0(
    "没有真正的SHAP交互值S_inter，也没有完整128联盟缓存。\n",
    "请先运行原7变量SHAP计算脚本，再选择其TabPFN_SHAP_Results.rds；",
    "普通SHAP值不能恢复成对交互。"), call. = FALSE)
  I <- a$S_inter
  symmetry <- apply(abs(I - aperm(I, c(1L, 3L, 2L))), 1L, max)
  row_error <- apply(abs(apply(I, c(1L, 2L), sum) - a$S), 1L, max)
  shap_error <- abs(base + rowSums(a$S) - prob)
  total_error <- abs(base + apply(I, 1L, sum) - prob)
  if (max(c(symmetry, row_error, shap_error, total_error)) > cfg$tolerance)
    stop("SHAP交互矩阵的对称性、行和或概率加和核对失败。")
  frozen_error <- rep(NA_real_, n)
  if (!is.null(a$frozen_original_probability)) {
    q <- a$frozen_original_probability
    if (!is.numeric(q) || length(q) != n || any(!is.finite(q))) stop("原冻结概率记录无效。")
    frozen_error <- abs(q - prob)
    if (max(frozen_error) > cfg$reload_tolerance) stop("预测概率与原冻结记录不一致。")
  }
  audit <- data.frame(Cohort = "Validation", CohortRow = if (is.null(a$cohort_rows))
    seq_len(n) else a$cohort_rows, SourceRow = if (is.null(a$source_rows))
    rep(NA_integer_, n) else a$source_rows,
    Probability = prob, Baseline = base, SumSHAP = rowSums(a$S),
    SumInteractionMatrix = apply(I, 1L, sum), SymmetryError = symmetry,
    InteractionRowSumError = row_error, SHAPAdditivityError = shap_error,
    InteractionAdditivityError = total_error, ExactCacheError = cache_error,
    OriginalFrozenProbabilityError = frozen_error)
  list(a = a, audit = audit, interaction_source = origin,
       exact_cache_checked = !is.null(cache))
}

paih_plot <- function(M, labels, cfg, offdiag_only = FALSE) {
  f <- rownames(M); d <- expand.grid(X = f, Y = f, stringsAsFactors = FALSE)
  d$Value <- as.vector(M); d$Diagonal <- d$X == d$Y
  if (offdiag_only) d$Value[d$Diagonal] <- NA_real_
  top <- max(d$Value, na.rm = TRUE)
  # 全零时仅给色标一个正上限，不更改0数值；正常情况不截断、不归一化。
  color_top <- if (top > 0) top else 1e-6
  d$Text <- ifelse(is.na(d$Value), "-", formatC(d$Value, format = "f", digits = cfg$digits))
  d$TextColor <- ifelse(!is.na(d$Value) & d$Value >= .60 * color_top, "white", "#242424")
  d$X <- factor(d$X, levels = f); d$Y <- factor(d$Y, levels = rev(f))
  ggplot2::ggplot(d, ggplot2::aes(X, Y, fill = Value)) +
    ggplot2::geom_tile(color = "white", linewidth = .55) +
    ggplot2::geom_text(ggplot2::aes(label = Text, color = TextColor), size = 3.4) +
    ggplot2::scale_color_identity(guide = "none") +
    ggplot2::scale_fill_gradientn(colors = c("#FFFFFF", "#F0DEF4", "#D1A0DA", "#AC5DBA", "#79268B"),
      limits = c(0, color_top), na.value = "#EEEEEE", name = "Mean |SHAP interaction|",
      labels = function(z) formatC(z, format = "f", digits = cfg$digits),
      guide = ggplot2::guide_colorbar(title.position = "top", title.hjust = .5,
        direction = "horizontal", barwidth = grid::unit(50, "mm"),
        barheight = grid::unit(3, "mm"))) +
    ggplot2::scale_x_discrete(labels = function(x) unname(labels[x]), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(labels = function(x) unname(labels[x]), expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = "SHAP interaction heatmap", subtitle = "Validation Cohort",
      x = NULL, y = NULL, caption = if (offdiag_only)
        "Mean absolute interaction on the probability scale.\nDiagonal omitted; off-diagonal: half of total pair contribution."
      else "Mean absolute contribution on the probability scale.\nDiagonal: main effects; off-diagonal: half of total pair contribution.") +
    ggplot2::theme_minimal(base_size = 12, base_family = cfg$font) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = 10.5),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
      axis.ticks = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 15, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = 12, margin = ggplot2::margin(b = 10)),
      plot.caption = ggplot2::element_text(size = 9, hjust = 0, lineheight = 1.15),
      legend.position = "bottom", legend.title = ggplot2::element_text(size = 10),
      legend.text = ggplot2::element_text(size = 9),
      plot.margin = ggplot2::margin(12, 14, 12, 12),
      plot.background = ggplot2::element_rect(fill = "white", color = NA))
}

paih_save_plot <- function(plot, stem, cfg) {
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = plot, device = pdf_device,
    width = cfg$width, height = cfg$height, units = "in", bg = "white")
  if (capabilities("cairo")) {
    ggplot2::ggsave(paste0(stem, ".png"), plot = plot, device = "png", type = "cairo",
      width = cfg$width, height = cfg$height, units = "in", dpi = cfg$dpi, bg = "white")
  } else {
    ggplot2::ggsave(paste0(stem, ".png"), plot = plot, device = "png",
      width = cfg$width, height = cfg$height, units = "in", dpi = cfg$dpi, bg = "white")
  }
}

run_pa_tabpfn_validation_interaction <- function(input = NULL, cfg = paih_config()) {
  loaded <- paih_load(input, cfg); checked <- paih_validate(loaded$a, cfg)
  a <- checked$a; f <- a$features; I <- a$S_inter
  if (!requireNamespace("ggplot2", quietly = TRUE) && isTRUE(cfg$install_r))
    utils::install.packages("ggplot2", repos = "https://cloud.r-project.org")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("请先install.packages('ggplot2')。")
  if (utils::packageVersion("ggplot2") < "3.4.0") stop("需要ggplot2>=3.4.0。")
  ord <- if (cfg$order == "importance") f[order(-colMeans(abs(a$S)), f)] else f
  mean_abs <- apply(abs(I), c(2L, 3L), mean)[ord, ord, drop = FALSE]
  mean_signed <- apply(I, c(2L, 3L), mean)[ord, ord, drop = FALSE]
  labs <- PAIH_LABELS[ord]
  pairs <- utils::combn(seq_along(f), 2L)
  summary <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    i <- pairs[1L, k]; j <- pairs[2L, k]; v <- I[, i, j]
    data.frame(Feature1 = f[i], Feature2 = f[j], Label1 = unname(PAIH_LABELS[f[i]]),
      Label2 = unname(PAIH_LABELS[f[j]]), N = length(v),
      MeanAbsInteraction = mean(abs(v)), MeanSignedInteraction = mean(v),
      MeanAbsTotalPairContribution = mean(abs(2 * v)), MeanSignedTotalPairContribution = mean(2 * v))
  }))
  summary <- summary[order(-summary$MeanAbsInteraction, summary$Feature1, summary$Feature2), ]
  rownames(summary) <- NULL
  main <- paih_plot(mean_abs, labs, cfg)
  offdiag <- if (cfg$export_offdiag) paih_plot(mean_abs, labs, cfg, offdiag_only = TRUE) else NULL
  dir.create(loaded$parent, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(loaded$parent)) stop("无法创建输出上级目录。")
  out <- file.path(loaded$parent, paste0("TabPFN_Validation84_SHAP_Interaction_",
    format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(out)) {
    k <- 2L; candidate <- paste0(out, "_", sprintf("%03d", k))
    while (dir.exists(candidate)) { k <- k + 1L; candidate <- paste0(out, "_", sprintf("%03d", k)) }
    out <- candidate
  }
  if (!dir.create(out, recursive = TRUE)) stop("无法创建本次热图输出目录。")
  out <- normalizePath(out, winslash = "/", mustWork = TRUE)
  csv <- function(x, name) utils::write.csv(x, file.path(out, name), row.names = FALSE,
    fileEncoding = "UTF-8", na = "")
  csv(data.frame(Feature = rownames(mean_abs), mean_abs, check.names = FALSE),
      "Validation84_SHAP_Interaction_MeanAbs_Matrix.csv")
  csv(data.frame(Feature = rownames(mean_signed), mean_signed, check.names = FALSE),
      "Validation84_SHAP_Interaction_MeanSigned_Matrix.csv")
  csv(summary, "Validation84_SHAP_Interaction_21Pairs.csv")
  csv(checked$audit, "Validation84_SHAP_Interaction_Audit.csv")
  result <- list(code_version = PAIH_VERSION, cohort = "Validation", N = 84L,
    features = f, plot_order = ord, labels = PAIH_LABELS[f],
    S = a$S, S_inter = I, baseline = a$baseline, probability = a$probability,
    cohort_rows = a$cohort_rows, source_rows = a$source_rows,
    mean_abs = mean_abs, mean_signed = mean_signed, pair_summary = summary,
    audit = checked$audit, interaction_source = checked$interaction_source,
    exact_cache_checked = checked$exact_cache_checked, model_info = a$model_info,
    shared_background_id = a$shared_background_id,
    background_training_rows = a$background_training_rows,
    background_source_rows = a$background_source_rows,
    source_fingerprint = a$fingerprint, source_file = loaded$source_name,
    scale = a$scale, config = cfg, output_dir = out,
    interaction_definition = "Off-diagonal includes factor 1/2; diagonals are main effects",
    plot = main, offdiag_plot = offdiag)
  # 先保存数值；PDF/PNG输出失败时，审计及汇总仍可保留。
  saveRDS(result, file.path(out, "Validation84_TabPFN_SHAP_Interaction_Results.rds"), version = 3)
  writeLines(c("PA研究：Validation 84例，冻结TabPFN V2最终7变量SHAP交互热图。",
    paste0("Source: ", loaded$source_name), paste0("Interaction source: ", checked$interaction_source),
    paste0("All 128 coalition values checked: ", checked$exact_cache_checked),
    paste0("Frozen feature order: ", paste(f, collapse = ", ")),
    paste0("Plot feature order: ", paste(ord, collapse = ", ")),
    "主图所有单元格为mean(abs(I_ij))，先逐例取绝对值，再对84例求均值。",
    "它不是abs(mean(I_ij))，也不是变量相关矩阵或普通SHAP值相关矩阵。",
    "对角线为mean(abs(I_ii))主效应，不是mean(abs(SHAP_i))总归因。",
    "非对角I_ij含标准1/2系数；每对变量总贡献=I_ij+I_ji=2*I_ij。",
    "21Pairs表中的MeanAbsInteraction对应热图；TotalPair列为成对总贡献。",
    "额外OffDiagonal图只隐藏主效应，重设为非对角数据范围的色标；仍用原始概率单位。",
    "MeanSigned表仅为方向汇总，正负可能抵消；主热图只显示强度。",
    "不使用验证集或前瞻性队列作为新的背景，不重选背景，不调用模型。",
    "未重新拟合、重做变量筛选、重选阈值或重估性能指标；不进行Bootstrap。",
    "概率尺度解释Pr(Result=1/Yes)，不是OR、概率百分比、log-odds或相关系数。",
    "默认采用原SHAP训练背景；解释依赖于背景，相关激素的边际替换可能产生少见组合。",
    "交互强度不等于P值、统计显著性、临床重要性或因果作用。",
    "对称矩阵的两个非对角位置表示同一对交互，21对汇总不重复计数。",
    "https://arxiv.org/html/1802.03888v3 (Section 4, Equations 3-6)"),
    file.path(out, "READ_ME_Validation84_SHAP_Interaction.txt"), useBytes = TRUE)
  utils::capture.output(utils::sessionInfo(), file = file.path(out, "R_sessionInfo.txt"))
  paih_save_plot(main, file.path(out, "Validation84_TabPFN_SHAP_Interaction_Heatmap"), cfg)
  if (!is.null(offdiag)) paih_save_plot(offdiag,
    file.path(out, "Validation84_TabPFN_SHAP_Interaction_OffDiagonal"), cfg)
  if (cfg$show) print(main)
  message("Validation 84例 / 7变量 / SHAP交互对称性及加和核对通过。")
  message("输出目录：", out)
  print(summary, row.names = FALSE)
  invisible(result)
}

if (isTRUE(getOption("pa.tabih.autorun", TRUE))) {
  PA_TABPFN_VALIDATION_INTERACTION <- run_pa_tabpfn_validation_interaction()
}
