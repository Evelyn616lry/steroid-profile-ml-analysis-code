# =============================================================================
# TabPFN V2 / Validation84：二维PDP的观测点按真实Result着色
# 完整重绘脚本；不依赖之前脚本中的绘图函数，不加载Python，不重新预测。
# No = 玫红色；Yes = 黄色。热图、网格、遮罩、坐标和色标沿用已保存结果。
# 本版尺寸：单图由7x6英寸改为3.5x3.5英寸，绘图区为正方形。
# 本版：两处图例在上一版基础上整体缩至1/2；轴标注紧凑排列。
# x轴数字沿用上一版字号；y轴数字及短刻度与x轴一致。
# 隐藏18-OHF最大值57453（显示57500）及18-OXOF的13297、7476（显示13300、7480）散点。
# 仅调整散点显示范围；PDP与凸包仍使用原84例结果，不剔除计算样本。
# 轴标题：18-OHF (log axis) / 18-OXOF (log axis)，ASCII半角连字符，8pt粗体。
# PDF设备会强制把ASCII '-'输出为数学减号，因此仅绘制PDF轴标题时使用
# R支持的hyphen字形（U+00AD）；源码标签和PNG仍保留ASCII '-'。
#
# 使用：source(file.choose(), encoding = "UTF-8")
# 优先读取当前会话 PA_TABPFN_PDP_NEXT 或 a；否则选择本次结果RDS：
# TabPFN_Validation84_PDP_ICE_H_Results.rds
# 真实结局优先读取 PA17_RESULTS 或原主分析完整RDS的 predictions$Actual，
# 按 SourceRow 匹配，并核对84例原冻结概率；绝不由预测概率推断结局。
# 找不到主分析RDS时，可选择原始280例CSV（含Result和全部7变量）。
#
# 可选：运行前指定路径；留空则自动查找/弹出选择窗口。
# options(pa.pdp.result.pdp_rds = "/.../TabPFN_Validation84_PDP_ICE_H_Results.rds",
#         pa.pdp.result.truth_file = "/.../PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds",
#         pa.pdp.result.output = "/.../ResultColored_CompactAxes_BoldTitles_No3Extremes",
#         pa.pdp.result.side_in = 3.5)
# truth_file 也可指定原始280例CSV，或带SourceRow及7变量的84例CSV。
# 输出：3.5x3.5英寸单图、7x3.5英寸双面板图（PDF/PNG），及散点对照CSV。
# =============================================================================

PA2R_COLORS <- c(No = "#A52C60", Yes = "#F7D13D")
PA2R_FEATURES <- c("A18OHF", "A18OXOF", "A18OH11DOX", "T", "A18OHB",
                  "Cortisone", "Androstenedione")
PA2R_LEGEND_SCALE <- .5
PA2R_TICK_LENGTH <- -.15
PA2R_AXIS_NUMBER_GAP_IN <- .012
PA2R_AXIS_TITLE_PT <- 8
PA2R_AXIS_TITLE_CEX <- PA2R_AXIS_TITLE_PT / 12
PA2R_AXIS_TITLE_FONT <- 2L
PA2R_AXIS_TITLE_FAMILY <- "sans"
PA2R_AXIS_TITLE_X <- "18-OHF (log axis)"
PA2R_AXIS_TITLE_Y <- "18-OXOF (log axis)"
PA2R_HIDE_OXOF_EXTRA <- 7476

pa2r_axis_title_text <- function(text) {
  # R官方postscript/pdf文档规定：代码45始终为minus，代码173为hyphen。
  # 只替换这两个轴标题的PDF绘制文本；其余字体和负数符号保持原样。
  if (identical(names(grDevices::dev.cur())[1L], "pdf"))
    gsub("-", "\u00ad", text, fixed = TRUE) else text
}

pa2r_result <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[z %in% c("0", "no")] <- "No"
  out[z %in% c("1", "yes")] <- "Yes"
  if (anyNA(out)) stop("真实Result须为无缺失的0/1或No/Yes；不能使用预测类别。", call. = FALSE)
  factor(out, levels = c("No", "Yes"))
}

pa2r_path <- function(path, prompt) {
  if (is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path)) {
    path <- path.expand(path)
    if (!file.exists(path)) stop("找不到文件：", path, call. = FALSE)
  } else {
    if (!interactive()) stop(prompt, " 请在运行前设置相应路径选项。", call. = FALSE)
    message(prompt)
    path <- file.choose()
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

pa2r_is_pdp <- function(a) {
  is.list(a) && identical(a$cohort, "Validation") &&
    is.data.frame(a$reference) && nrow(a$reference) == 84L &&
    setequal(as.character(a$features), PA2R_FEATURES) &&
    is.list(a$two_dimensional) && !is.null(a$two_dimensional$summary)
}

pa2r_check_pdp <- function(a) {
  if (!pa2r_is_pdp(a)) stop("请选择匹配的Validation84 PDP/ICE/H结果RDS。", call. = FALSE)
  ids <- a$source_rows
  if (length(ids) != 84L || anyNA(ids) || any(ids != as.integer(ids)) ||
      any(ids < 1L) || anyDuplicated(ids)) stop("PDP的84例SourceRow记录不完整。")
  if (length(a$frozen_probability) != 84L || any(!is.finite(a$frozen_probability)))
    stop("PDP结果缺少84例冻结概率，无法核对患者对应关系。")
  if (!all(PA2R_FEATURES %in% names(a$reference))) stop("参考患者表缺少7个模型变量。")
  if (!identical(a$model_info$model_version, "V2") ||
      !identical(a$model_info$package_version, "9.1.0"))
    stop("本脚本匹配原TabPFN V2 / tabpfn 9.1.0结果。")
  invisible(a)
}

pa2r_load_pdp <- function(path = "", a = NULL) {
  if (is.null(a) && !nzchar(path)) {
    for (nm in c("PA_TABPFN_PDP_NEXT", "a")) {
      if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) {
        candidate <- get(nm, envir = .GlobalEnv)
        if (pa2r_is_pdp(candidate)) { a <- candidate; break }
      }
    }
    if (is.null(a) && exists("PA_TABPFN_PDP_NEXT_JOB", envir = .GlobalEnv, inherits = FALSE)) {
      job <- get("PA_TABPFN_PDP_NEXT_JOB", envir = .GlobalEnv)
      if (is.list(job) && length(job$result_file) == 1L && file.exists(job$result_file)) path <- job$result_file
    }
  }
  if (is.null(a)) {
    path <- pa2r_path(path, "请选择TabPFN_Validation84_PDP_ICE_H_Results.rds。")
    a <- readRDS(path)
  }
  pa2r_check_pdp(a)
  list(a = a, path = path)
}

pa2r_previous <- function(a) {
  old <- NULL
  path <- a$config$previous_rds
  if (is.character(path) && length(path) == 1L && !is.na(path) && file.exists(path))
    old <- readRDS(path)
  if (is.null(old) && exists("PA_TABPFN_PDP3D", envir = .GlobalEnv, inherits = FALSE))
    old <- get("PA_TABPFN_PDP3D", envir = .GlobalEnv)
  if (is.null(old)) return(NULL)
  if (!is.list(old) || !identical(as.integer(old$source_rows), as.integer(a$source_rows)) ||
      !isTRUE(all.equal(old$raw_validation[, PA2R_FEATURES, drop = FALSE],
                        a$reference[, PA2R_FEATURES, drop = FALSE],
                        tolerance = 1e-10, check.attributes = FALSE)))
    stop("上一轮三变量PDP与当前84例参考患者不一致，不能自动关联结局。")
  old
}

pa2r_truth_main <- function(main, a, old = NULL) {
  if (!is.list(main) || !is.data.frame(main$predictions))
    stop("所选RDS不是含predictions的主分析完整结果；不要选择TabPFN_bundle。")
  if (!is.null(old$parent_fingerprint) && !identical(main$fingerprint, old$parent_fingerprint))
    stop("主分析指纹与原PDP不匹配。")
  if (!setequal(as.character(main$features), as.character(a$features)))
    stop("主分析模型变量与本次7变量PDP不匹配。")
  p <- main$predictions
  needed <- c("Set", "Model", "SourceRow", "Actual", "Probability")
  if (!all(needed %in% names(p))) stop("主分析predictions缺少：", paste(setdiff(needed, names(p)), collapse = ", "))
  p <- p[!is.na(p$Set) & !is.na(p$Model) & p$Set == "Validation" & p$Model == "TabPFN", , drop = FALSE]
  row_id <- suppressWarnings(as.numeric(as.character(p$SourceRow)))
  if (nrow(p) != 84L || anyNA(row_id) || any(row_id != as.integer(row_id)) ||
      anyDuplicated(row_id) || !setequal(row_id, a$source_rows))
    stop("主分析Validation/TabPFN的84例SourceRow与PDP不一致。")
  p <- p[match(a$source_rows, row_id), , drop = FALSE]
  frozen <- suppressWarnings(as.numeric(as.character(p$Probability)))
  if (any(!is.finite(frozen)) || max(abs(frozen - a$frozen_probability)) > 1e-5)
    stop("主分析84例冻结概率与PDP不一致，未绘图。")
  pa2r_result(p$Actual)
}

pa2r_numeric <- function(d, features) {
  out <- d[, features, drop = FALSE]
  for (nm in features) {
    v <- out[[nm]]; text <- trimws(as.character(v))
    z <- suppressWarnings(as.numeric(text))
    if (any(!is.na(v) & nzchar(text) & is.na(z)) || any(is.infinite(z)))
      stop("CSV变量", nm, "含非数值或Inf。")
    out[[nm]] <- z
  }
  as.matrix(out)
}

pa2r_truth_csv <- function(path, a) {
  d <- NULL
  for (encoding in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    candidate <- tryCatch(suppressWarnings(utils::read.csv(path, check.names = FALSE,
      stringsAsFactors = FALSE, fileEncoding = encoding)), error = function(e) NULL)
    if (!is.null(candidate)) names(candidate) <- sub("^\ufeff", "", names(candidate))
    if (!is.null(candidate) && all(c("Result", PA2R_FEATURES) %in% names(candidate))) {
      d <- candidate; break
    }
  }
  if (is.null(d) || anyDuplicated(names(d))) stop("CSV须含真实Result及原始7变量。")
  if ("SourceRow" %in% names(d)) {
    id <- suppressWarnings(as.numeric(as.character(d$SourceRow)))
    if (anyNA(id) || any(id != as.integer(id)) || anyDuplicated(id)) stop("CSV的SourceRow缺失或重复。")
    ix <- match(a$source_rows, id)
    if (anyNA(ix)) stop("CSV缺少PDP中的验证患者SourceRow。")
  } else if (nrow(d) == 280L) {
    ix <- as.integer(a$source_rows)
    if (max(ix) > nrow(d)) stop("PDP的原始行号超过CSV行数。")
  } else stop("不带SourceRow的CSV必须是原始280例数据；84例CSV须保留SourceRow。")
  actual <- d[ix, , drop = FALSE]
  x <- pa2r_numeric(actual, PA2R_FEATURES)
  ref <- as.matrix(a$reference[, PA2R_FEATURES, drop = FALSE])
  same_na <- is.na(x) == is.na(ref)
  comparable <- is.finite(x) & is.finite(ref)
  if (!all(same_na) || any(abs(x[comparable] - ref[comparable]) >
                           1e-8 * (1 + abs(ref[comparable]))))
    stop("CSV的7变量与PDP参考患者不一致；请使用原始浓度和原始患者顺序。")
  pa2r_result(actual$Result)
}

pa2r_load_truth <- function(a, truth_file = "") {
  old <- pa2r_previous(a)
  if (!nzchar(truth_file)) {
    if (exists("PA17_RESULTS", envir = .GlobalEnv, inherits = FALSE))
      return(list(result = pa2r_truth_main(get("PA17_RESULTS", envir = .GlobalEnv), a, old),
                  source = "PA17_RESULTS$predictions$Actual"))
    candidates <- c(old$parent_result, old$config$results_rds)
    candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
    candidates <- candidates[file.exists(candidates)]
    if (length(candidates)) truth_file <- candidates[1L]
  }
  truth_file <- pa2r_path(truth_file,
    "请选择原主分析完整RDS（含predictions$Actual），或原始280例CSV（含Result和7变量）。")
  ext <- tolower(tools::file_ext(truth_file))
  result <- if (ext == "rds") pa2r_truth_main(readRDS(truth_file), a, old) else
    if (ext == "csv") pa2r_truth_csv(truth_file, a) else stop("真实结局来源仅支持RDS或CSV。")
  list(result = result, source = truth_file)
}

# 下列网格边界、颜色、坐标刻度和凸包遮罩复用原图定义。
pa2r_edges <- function(x) {
  if (length(x) == 1L) return(x + c(-.01, .01))
  c(x[1L], (head(x, -1L) + tail(x, -1L)) / 2, x[length(x)])
}
pa2r_axis_spec <- function(values) {
  ix <- unique(round(seq(1, length(values), length.out = min(5L, length(values)))))
  at <- log(values[ix])
  labels <- format(signif(values[ix], 3), trim = TRUE, scientific = FALSE)
  # 保留原刻度位置和全部标签；缩小画布后自适应字号，避免3000等标签被挤掉。
  cex_axis <- .7
  if (length(at) > 1L) {
    w <- graphics::strwidth(labels, units = "user", cex = cex_axis)
    needed <- (head(w, -1L) + tail(w, -1L)) / 2
    shrink <- min(1, min(diff(at) / pmax(1.1 * needed, .Machine$double.eps)))
    cex_axis <- cex_axis * shrink
  }
  list(at = at, labels = labels, cex = cex_axis, values = values[ix])
}
pa2r_xaxis <- function(values, cex_axis) {
  s <- pa2r_axis_spec(values)
  graphics::axis(1, at = s$at, labels = FALSE, tcl = PA2R_TICK_LENGTH)
  tick_inches <- abs(PA2R_TICK_LENGTH) * graphics::par("csi") * graphics::par("mex")
  number_height <- max(graphics::strheight(s$labels, units = "inches", cex = cex_axis))
  bottom <- graphics::grconvertY(graphics::par("usr")[3L], from = "user", to = "inches")
  center <- bottom - tick_inches - PA2R_AXIS_NUMBER_GAP_IN - number_height / 2
  graphics::text(s$at, graphics::grconvertY(center, from = "inches", to = "user"),
    labels = s$labels, adj = c(.5, .5), cex = cex_axis, xpd = NA)
  invisible(list(tick_inches = tick_inches, number_height = number_height, labels = s$labels))
}
pa2r_yaxis <- function(values, cex_axis) {
  labels <- format(signif(values, 3), trim = TRUE)
  graphics::axis(2, at = log(values), labels = FALSE, tcl = PA2R_TICK_LENGTH)
  tick_inches <- abs(PA2R_TICK_LENGTH) * graphics::par("csi") * graphics::par("mex")
  left <- graphics::grconvertX(graphics::par("usr")[1L], from = "user", to = "inches")
  right <- left - tick_inches - PA2R_AXIS_NUMBER_GAP_IN
  graphics::text(graphics::grconvertX(right, from = "inches", to = "user"), log(values),
    labels = labels, adj = c(1, .5), cex = cex_axis, xpd = NA)
  invisible(list(tick_inches = tick_inches,
    number_width = max(graphics::strwidth(labels, units = "inches", cex = cex_axis))))
}
pa2r_display_ticks <- function(original_values, displayed_values) {
  # 保留原来未被移出显示范围的刻度，最大刻度替换为当前可见最大值。
  s <- pa2r_axis_spec(original_values)
  bounds <- range(displayed_values, finite = TRUE)
  ticks <- s$values[s$values >= bounds[1L] & s$values <= bounds[2L]]
  sort(unique(c(ticks, bounds)))
}

pa2r_observed_display <- function(ref) {
  valid <- is.finite(ref$A18OHF) & ref$A18OHF > 0 &
    is.finite(ref$A18OXOF) & ref$A18OXOF > 0
  if (sum(valid) < 3L) stop("可绘制的有效观测点不足。")
  xmax <- max(ref$A18OHF[valid]); ymax <- max(ref$A18OXOF[valid])
  extreme_x <- valid & ref$A18OHF == xmax
  extreme_y <- valid & ref$A18OXOF == ymax
  extra_y <- valid & ref$A18OXOF %in% PA2R_HIDE_OXOF_EXTRA
  keep <- valid & !extreme_x & !extreme_y & !extra_y
  if (sum(keep) < 3L) stop("隐藏极值后可绘制的观测点不足。")
  reason <- rep("", nrow(ref))
  reason[!valid] <- "Nonfinite or nonpositive coordinates"
  reason[extreme_x] <- "Maximum 18-OHF; hidden from scatter only"
  reason[extreme_y] <- ifelse(extreme_x[extreme_y],
    "Maximum 18-OHF and 18-OXOF; hidden from scatter only",
    "Maximum 18-OXOF; hidden from scatter only")
  reason[extra_y] <- "18-OXOF 7476 (displayed as 7480); hidden from scatter only"
  list(keep = keep, reason = reason)
}
pa2r_colorbar <- function(zlim, colors, title = "") {
  # 直接在当前主图内绘制；不改变主图坐标，不再占用右侧独立面板。
  u <- graphics::par("usr"); dx <- diff(u[1:2]); dy <- diff(u[3:4])
  shrink <- PA2R_LEGEND_SCALE
  # 围绕右下方锚点缩放：长度、宽度、字体、刻度和线宽均为上一版的一半。
  x0 <- u[1L] + (.96 + shrink * (.80 - .96)) * dx
  x1 <- u[1L] + (.96 + shrink * (.835 - .96)) * dx
  y0 <- u[3L] + .035 * dy
  y1 <- y0 + .50 * shrink * dy
  yy <- seq(y0, y1, length.out = length(colors) + 1L)
  graphics::rect(x0, head(yy, -1L), x1, tail(yy, -1L),
                 col = colors, border = NA, xpd = FALSE)
  graphics::rect(x0, y0, x1, y1, border = "black", col = NA,
                 lwd = .8 * shrink, xpd = FALSE)
  ticks <- if (isTRUE(all.equal(as.numeric(zlim), c(0, 1)))) seq(0, 1, by = .2) else
    pretty(zlim, n = 5L)
  ticks <- ticks[ticks >= zlim[1L] & ticks <= zlim[2L]]
  at <- y0 + (ticks - zlim[1L]) / diff(zlim) * (y1 - y0)
  labels <- if (isTRUE(all.equal(as.numeric(zlim), c(0, 1))))
    sprintf("%.1f", ticks) else format(signif(ticks, 3), trim = TRUE)
  graphics::segments(x1, at, x1 + .012 * shrink * dx, at,
                     lwd = .8 * shrink, xpd = FALSE)
  graphics::text(x1 + .022 * shrink * dx, at, labels = labels, adj = c(0, .5),
                 cex = .60 * shrink, xpd = FALSE)
  graphics::text((x0 + x1) / 2, y1 + .025 * shrink * dy, labels = title,
                 cex = .65 * shrink, adj = c(.5, 0), xpd = FALSE)
  invisible(list(plot_inches = graphics::par("pin"),
                 bounds_user = c(x0 = x0, x1 = x1, y0 = y0, y1 = y1),
                 height_fraction = (y1 - y0) / dy, zlim = zlim, ticks = ticks))
}

pa2r_draw <- function(a, result, scales = "Probability", show_legend = TRUE) {
  result <- pa2r_result(result)
  if (length(result) != nrow(a$reference)) stop("真实结局数量与参考患者数量不一致。")
  colors <- grDevices::hcl.colors(100, "YlOrRd", rev = FALSE)
  point_colors <- unname(PA2R_COLORS[as.character(result)])
  display <- pa2r_observed_display(a$reference)
  # 单图与双面板均使每一幅主绘图区保持物理长宽相等。
  graphics::par(mfrow = c(1L, length(scales)))
  geometry <- list()
  for (scale in scales) {
    graphics::par(mar = c(4, 4, 3.5, .8), mgp = c(2.5, .7, 0), pty = "s")
    s <- a$two_dimensional$summary
    s <- s[s$Scale == scale, , drop = FALSE]; s <- s[order(s$GridID), , drop = FALSE]
    if (!nrow(s)) stop("PDP结果缺少尺度：", scale)
    axes <- lapply(a$two_dimensional$targets, function(x) sort(unique(x)))
    z <- matrix(s$Estimate, nrow = length(axes[[1L]]))
    z[!matrix(a$two_dimensional$within_hull, nrow = nrow(z))] <- NA_real_
    limits <- if (scale == "Probability") c(0, 1) else range(s$Estimate, finite = TRUE)
    if (diff(limits) < 1e-8) limits <- limits + c(-.01, .01)
    ref <- a$reference[, c("A18OHF", "A18OXOF"), drop = FALSE]
    shown <- ref[display$keep, , drop = FALSE]
    # 先在上一版完整范围下计算原x轴字号，确保本版x轴数字大小完全相同。
    graphics::plot(range(log(c(axes[[1L]], ref[[1L]])), finite = TRUE),
      range(log(c(axes[[2L]], ref[[2L]])), finite = TRUE), type = "n", axes = FALSE,
      xlab = "", ylab = "",
      main = paste("2D PDP:", scale), cex.main = 1)
    original_x <- sort(unique(ref[[1L]][is.finite(ref[[1L]])]))
    original_y <- sort(unique(ref[[2L]][is.finite(ref[[2L]])]))
    axis_cex <- pa2r_axis_spec(original_x)$cex
    # 仅缩放显示窗口；完整PDP网格与原84例凸包保持不变。
    graphics::plot.window(
      xlim = range(log(c(axes[[1L]], shown[[1L]])), finite = TRUE),
      ylim = range(log(c(axes[[2L]], shown[[2L]])), finite = TRUE))
    u <- graphics::par("usr")
    graphics::rect(u[1L], u[3L], u[2L], u[4L], col = "grey94", border = NA)
    graphics::image(pa2r_edges(log(axes[[1L]])), pa2r_edges(log(axes[[2L]])),
      z, col = colors, zlim = limits, add = TRUE, useRaster = FALSE)
    ref_log <- log(as.matrix(ref))
    ref_log <- ref_log[apply(ref_log, 1L, function(v) all(is.finite(v))), , drop = FALSE]
    if (nrow(ref_log) >= 3L) {
      h <- ref_log[grDevices::chull(ref_log[, 1L], ref_log[, 2L]), , drop = FALSE]
      h <- rbind(h, h[1L, ]); u <- graphics::par("usr")
      graphics::polypath(c(u[1L], u[2L], u[2L], u[1L], u[1L], NA, h[, 1L]),
        c(u[3L], u[3L], u[4L], u[4L], u[3L], NA, h[, 2L]),
        col = "grey94", border = NA, rule = "evenodd")
    }
    graphics::points(log(shown[[1L]]), log(shown[[2L]]), pch = 21,
      bg = point_colors[display$keep], col = point_colors[display$keep], cex = .55, lwd = .6)
    x_ticks <- pa2r_display_ticks(original_x, shown[[1L]])
    y_ticks <- pa2r_display_ticks(original_y, shown[[2L]])
    ax <- pa2r_xaxis(x_ticks, cex_axis = axis_cex)
    ay <- pa2r_yaxis(y_ticks, cex_axis = axis_cex)
    # 按实际文字尺寸放置轴标题；数字距短刻度0.012英寸，标题再留0.025英寸。
    title_height <- graphics::strheight("Mg", units = "inches", cex = PA2R_AXIS_TITLE_CEX,
                                        font = PA2R_AXIS_TITLE_FONT)
    u <- graphics::par("usr")
    bottom <- graphics::grconvertY(u[3L], from = "user", to = "inches")
    left <- graphics::grconvertX(u[1L], from = "user", to = "inches")
    x_title_distance <- ax$tick_inches + PA2R_AXIS_NUMBER_GAP_IN +
      ax$number_height + .025 + title_height / 2
    y_title_distance <- ay$tick_inches + PA2R_AXIS_NUMBER_GAP_IN +
      ay$number_width + .025 + title_height / 2
    graphics::text(mean(u[1:2]),
      graphics::grconvertY(bottom - x_title_distance, from = "inches", to = "user"),
      labels = pa2r_axis_title_text(PA2R_AXIS_TITLE_X), cex = PA2R_AXIS_TITLE_CEX,
      font = PA2R_AXIS_TITLE_FONT, family = PA2R_AXIS_TITLE_FAMILY,
      adj = c(.5, .5), xpd = NA)
    graphics::text(graphics::grconvertX(left - y_title_distance, from = "inches", to = "user"),
      mean(u[3:4]), labels = pa2r_axis_title_text(PA2R_AXIS_TITLE_Y), srt = 90,
      cex = PA2R_AXIS_TITLE_CEX, font = PA2R_AXIS_TITLE_FONT,
      family = PA2R_AXIS_TITLE_FAMILY, adj = c(.5, .5), xpd = NA)
    y_title_line <- y_title_distance / (graphics::par("csi") * graphics::par("mex"))
    graphics::box()
    # 原副标题文字和字号保留，在缩小后的单图画布内居中以避免裁切。
    subtitle_x <- graphics::grconvertX(mean(graphics::par("fig")[1:2]),
                                       from = "ndc", to = "user")
    graphics::mtext("Points: observed reference values; gray: outside grid / 2D hull",
                    side = 3, line = .3, cex = .58, at = subtitle_x, xpd = NA)
    result_legend <- NULL
    if (isTRUE(show_legend)) result_legend <- graphics::legend("topleft", inset = .015,
      title = "Result", title.font = 2, legend = c("No", "Yes"),
      pch = 21, col = unname(PA2R_COLORS), pt.bg = unname(PA2R_COLORS),
      pt.cex = 1.15 * PA2R_LEGEND_SCALE, pt.lwd = .6 * PA2R_LEGEND_SCALE,
      cex = .8 * PA2R_LEGEND_SCALE, bg = "white", box.col = "grey70",
      box.lwd = graphics::par("lwd") * PA2R_LEGEND_SCALE)
    geometry[[scale]] <- pa2r_colorbar(limits, colors,
      if (scale == "Probability") "Probability" else "Mean logit")
    geometry[[scale]]$axes <- list(x_cex = axis_cex, y_cex = axis_cex,
      tick_length = PA2R_TICK_LENGTH, number_gap_inches = PA2R_AXIS_NUMBER_GAP_IN,
      x_ticks = x_ticks, y_ticks = y_ticks, y_title_line = y_title_line)
    geometry[[scale]]$displayed_reference_rows <- which(display$keep)
    geometry[[scale]]$hidden_source_rows <- a$source_rows[!display$keep]
    geometry[[scale]]$result_legend <- result_legend
  }
  invisible(geometry)
}

pa2r_save <- function(stem, width, height, draw, dpi = 300L, make_png = TRUE) {
  one <- function(open) {
    open(); device <- grDevices::dev.cur()
    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
    draw(); grDevices::dev.off(device)
    invisible(NULL)
  }
  one(function() grDevices::pdf(paste0(stem, ".pdf"), width = width, height = height,
                                family = "sans", useDingbats = FALSE))
  if (isTRUE(make_png)) one(function() {
    args <- list(filename = paste0(stem, ".png"), width = width, height = height,
                 units = "in", res = dpi)
    if (capabilities("cairo")) args$type <- "cairo"
    do.call(grDevices::png, args)
  })
}

pa2r_run <- function(pdp_rds = getOption("pa.pdp.result.pdp_rds", ""),
                     truth_file = getOption("pa.pdp.result.truth_file", ""),
                     output = getOption("pa.pdp.result.output", ""), a = NULL,
                     make_png = TRUE, dpi = 300L,
                     side_in = getOption("pa.pdp.result.side_in", 7 / 2)) {
  if (length(side_in) != 1L || !is.numeric(side_in) || !is.finite(side_in) || side_in <= 0)
    stop("side_in须为正数，单位为英寸；本版默认3.5。")
  loaded <- pa2r_load_pdp(pdp_rds, a); a <- loaded$a
  truth <- pa2r_load_truth(a, truth_file)
  result <- truth$result
  if (!nzchar(output)) {
    base <- if (nzchar(loaded$path)) dirname(loaded$path) else a$config$output
    if (!is.character(base) || length(base) != 1L || is.na(base) || !dir.exists(base)) base <- getwd()
    output <- file.path(base, "02_2D", "ResultColored_CompactAxes_BoldTitles_No3Extremes")
  }
  output <- path.expand(output)
  if (!dir.create(output, recursive = TRUE, showWarnings = FALSE) && !dir.exists(output))
    stop("无法创建输出目录：", output)
  output <- normalizePath(output, winslash = "/", mustWork = TRUE)
  original_pdp <- serialize(a$two_dimensional, NULL)
  display <- pa2r_observed_display(a$reference)
  observed <- data.frame(PatientID = a$patient_id, SourceRow = a$source_rows,
    Result = as.character(result), PointColor = unname(PA2R_COLORS[as.character(result)]),
    Displayed = display$keep, HiddenReason = display$reason,
    a$reference, check.names = FALSE)
  utils::write.csv(observed, file.path(output, "Validation84_ObservedPoints_TrueResult.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8")
  for (scale in c("Probability", "Logit")) {
    pa2r_save(file.path(output, paste0("OHF_OXOF_2D_PDP_", scale, "_ResultColored")),
      side_in, side_in, function() pa2r_draw(a, result, scale), dpi = dpi, make_png = make_png)
  }
  pa2r_save(file.path(output, "OHF_OXOF_2D_PDP_with_ObservedData_ResultColored"),
    2 * side_in, side_in, function() pa2r_draw(a, result, c("Probability", "Logit")),
    dpi = dpi, make_png = make_png)
  stopifnot(identical(original_pdp, serialize(a$two_dimensional, NULL)))
  message("已完成：No=", sum(result == "No"), "；Yes=", sum(result == "Yes"), "。")
  message("散点显示", sum(display$keep), "例；隐藏极值", sum(!display$keep),
          "例。PDP参考样本仍为原84例。")
  message("输出目录：", output)
  invisible(list(output_dir = output, observed_points = observed, outcome_source = truth$source,
                 probability_pdf = file.path(output, "OHF_OXOF_2D_PDP_Probability_ResultColored.pdf")))
}

if (isTRUE(getOption("pa.pdp.result.autorun", TRUE))) {
  PA_TABPFN_2D_RESULT_COLORED <- pa2r_run()
}
