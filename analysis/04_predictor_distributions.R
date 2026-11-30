# ==============================================================================
# PA study: complete exploratory data analysis (EDA), revised 2026-11-14
# Figure typography updated 2026-11-15: all text bold, all font sizes +10%.
# EDA_1, EDA_3 and Gender/KCNJ5 grouped bar charts: +20% versus the Larger version.
# EDA_1 width reduced to 80%; original height retained; histogram:boxplot widths 2:1.
# EDA_1 boxplot side space and horizontal plot margins reduced.
# Top7 ln histogram/boxplot fonts: +20% versus the attached v8 script.
# Their existing compact spacing and all other settings are retained.
# EDA_2 and Top7 ln by-Result boxplots retain the previous settings.
# EDA_3 and Gender/KCNJ5 grouped bar charts: a further +50% versus the Top7ln version.
# Bar-chart font scale: 1.44 * 1.50 = 2.16; all other figure settings retained.
# Grouped bar charts: extra upper headroom keeps tall-bar labels fully visible.
# AVS display label changed to AVS_LI; continuous axes now show measurement units.
# Units follow Table1_Baseline_338_Development280_Prospective58_1027.docx.
# Boxplots: units on y axes. Histograms: Count on y axes, measurement units on x axes.
# Log axes use ln[x/(1 unit)], a dimensionless ratio; input values are not converted.
# Reference: the EDA section of 全新分析_1015_TabPFN.R and the four supplied PDFs.
#
# 直接运行：
#   source(file.choose(), encoding = "UTF-8")
# 如未自动找到文件，将依次选择：
#   1. 原始开发队列 Training_Test_196+84_280.csv（保留原始缺失值）；
#   2. 最新前瞻队列 Prospective_58_最新1112.csv。
#      Validation_B_58_最新1112.csv 也可作为同一58例队列的输入。
# 不需要模型RDS或bootstrap结果，也不重新训练、插补、筛选变量或划分训练/验证集。
#
# 默认生成合并338例以及开发280例、前瞻58例各自的EDA。
# 附件中分组条图合计338例，不能按原脚本的“280例”文件名解释这些图。
# 合并图用于描述；不用于重新确定预测变量、截点或预处理参数。
#
# 可选配置（在source前运行；不用逐行执行本文件）：
#   options(pa.eda.development_file = "/完整路径/Training_Test_196+84_280.csv",
#           pa.eda.prospective_file = "/完整路径/Prospective_58_最新1112.csv",
#           pa.eda.output_dir = "/完整路径/EDA_PA_1114")
# 仅分析开发队列：options(pa.eda.scope = "development")
# 不生成分队列图：options(pa.eda.export_strata = FALSE)
# 如分析历史标签：options(pa.eda.expected_prospective_events = NA_integer_)
# 仅载入函数不运行：options(pa.eda.autorun = FALSE)
# 如果CSV本身已采用不同测量单位，可覆盖相应标签，例如：
#   options(pa.eda.units = c(NMN = "pg/mL"))
# 此配置仅改单位标签，不换算数值；默认单位严格沿用上述基线表。
#
# 编码：Result 0=No, 1=Yes；Gender 0=Female, 1=Male；
#       KCNJ5 0=WildType, 1=Mutant。未识别编码报错，不自动归入参考组。
# 使用最新CSV的Result，不按姓名或行号强制覆盖个体结局。
# 已核实的最新前瞻队列应有30例Yes；默认检查该人数以避免误用旧标签。
# 原始尺度保留所有有限数值；ln补充图仅使用严格大于0的数值。
# 不进行log1p、伪计数、缩尾、离群值删除或检出限替代。
# ==============================================================================

pa_eda_config <- function() {
  list(
    work_dir = getOption("pa.eda.work_dir",
                         Sys.getenv("PA_WORK_DIR", unset = ".")),
    development_file = getOption("pa.eda.development_file", NULL),
    prospective_file = getOption("pa.eda.prospective_file", NULL),
    output_dir = getOption("pa.eda.output_dir", NULL),
    scope = getOption("pa.eda.scope", "all"),
    export_strata = getOption("pa.eda.export_strata", TRUE),
    expected_n = c(Development = 280L, Prospective = 58L),
    expected_prospective_events = getOption("pa.eda.expected_prospective_events", 30L),
    encodings = getOption("pa.eda.encodings", c("UTF-8", "GB18030", "GBK")),
    histogram_bins = 40L,
    hist_columns = 5L,
    box_columns = 6L,
    export_png = getOption("pa.eda.export_png", TRUE),
    png_dpi = getOption("pa.eda.png_dpi", 180),
    export_individual = getOption("pa.eda.export_individual", FALSE),
    make_log_plots = getOption("pa.eda.make_log_plots", TRUE),
    units = getOption("pa.eda.units", NULL),
    font = getOption("pa.eda.font", NULL)
  )
}

pa_eda_schema <- function() {
  candidate <- c("AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB",
                 "A18OH11DOX", "Corticosterone", "Deoxycorticosterone", "A17OHP",
                 "Deoxycortisol", "Cortisol", "Cortisone", "A18OHF", "A18OXOF",
                 "DHEAS", "Androstenedione", "T", "P", "E2", "LH", "FSH",
                 "PRL", "AngII", "Renin", "ACTH", "NMN", "MN")
  top7 <- c("A18OHF", "A18OXOF", "Cortisone", "A18OHB", "A18OH11DOX",
            "Androstenedione", "T")
  labels <- c(AGE = "AGE", Gender = "Gender", BMI = "BMI", SBP = "SBP", DBP = "DBP",
              ALDO = "ALDO", A18OHB = "18-OHB", A18OH11DOX = "18-OH-DOC",
              Corticosterone = "Corticosterone", Deoxycorticosterone = "Deoxycorticosterone",
              A17OHP = "17-OHP", Deoxycortisol = "11-Deoxycortisol", Cortisol = "Cortisol",
              Cortisone = "Cortisone", A18OHF = "18-OHF", A18OXOF = "18-OXOF",
              DHEAS = "DHEA-S", Androstenedione = "Androstenedione", T = "T", P = "P",
              E2 = "E2", LH = "LH", FSH = "FSH", PRL = "PRL", AngII = "AngII",
              Renin = "Renin", ACTH = "ACTH", NMN = "NMN", MN = "MN", AVS = "AVS_LI")
  # 测量单位来自本研究基线表，不按浓度范围推测；NMN沿用表中的ng/mL。
  units <- c(AGE = "years", BMI = "kg/m\u00b2", SBP = "mmHg", DBP = "mmHg",
             ALDO = "pg/mL", A18OHB = "pg/mL", A18OH11DOX = "pg/mL",
             Corticosterone = "ng/mL", Deoxycorticosterone = "ng/mL",
             A17OHP = "ng/mL", Deoxycortisol = "ng/mL", Cortisol = "\u00b5g/dL",
             Cortisone = "ng/mL", A18OHF = "pg/mL", A18OXOF = "pg/mL",
             DHEAS = "\u00b5g/dL", Androstenedione = "ng/mL", T = "ng/mL",
             P = "ng/mL", E2 = "pg/mL", LH = "mIU/mL", FSH = "mIU/mL",
             PRL = "ng/mL", AngII = "pg/mL", Renin = "pg/mL", ACTH = "pg/mL",
             NMN = "ng/mL", MN = "pg/mL", AVS = "unitless")
  aliases <- list(
    Result = c("Result", "Outcome"), AGE = c("AGE", "Age"),
    Gender = c("Gender", "Sex"), BMI = "BMI", SBP = "SBP", DBP = "DBP",
    ALDO = c("ALDO", "Aldosterone"), A18OHB = c("A18OHB", "18-OHB", "18OHB"),
    A18OH11DOX = c("A18OH11DOX", "18-OH-DOC", "18OHDOC"),
    Corticosterone = "Corticosterone",
    Deoxycorticosterone = c("Deoxycorticosterone", "DOC"),
    A17OHP = c("A17OHP", "17OHP", "17-OHP"),
    Deoxycortisol = c("Deoxycortisol", "11-Deoxycortisol", "11Deoxycortisol"),
    Cortisol = "Cortisol", Cortisone = "Cortisone",
    A18OHF = c("A18OHF", "18-OHF", "18OHF"),
    A18OXOF = c("A18OXOF", "18-OXOF", "18OXOF"),
    DHEAS = c("DHEAS", "DHEA-S"), Androstenedione = "Androstenedione",
    T = c("T", "Testosterone"), P = c("P", "Progesterone"),
    E2 = c("E2", "Estradiol"), LH = "LH", FSH = "FSH", PRL = "PRL",
    AngII = c("AngII", "AngiotensinII"), Renin = "Renin", ACTH = "ACTH",
    NMN = "NMN", MN = "MN", AVS = c("AVS", "LI", "AVS_LI", "AVS LI"), KCNJ5 = "KCNJ5"
  )
  list(candidate = candidate, top7 = top7, labels = labels, units = units, aliases = aliases,
       numeric = c(setdiff(candidate, "Gender"), "AVS"), categorical = c("Gender", "KCNJ5"))
}

pa_eda_unit_map <- function(cfg = pa_eda_config()) {
  units <- pa_eda_schema()$units
  override <- cfg$units
  if (!is.null(override)) {
    if (!is.character(override) || is.null(names(override)) ||
        anyNA(names(override)) || any(!nzchar(names(override))) ||
        anyDuplicated(names(override)) || any(!names(override) %in% names(units)) ||
        anyNA(override) || any(!nzchar(trimws(override))))
      stop("pa.eda.units必须为按原始连续变量名称命名的非空单位字符向量，例如c(NMN='pg/mL')。",
           call. = FALSE)
    units[names(override)] <- override
  }
  units
}

pa_eda_axis_unit <- function(variable, units, log_scale = FALSE) {
  unit <- unname(units[variable])
  if (length(unit) != 1L || is.na(unit) || !nzchar(unit))
    stop("连续变量缺少单位标签：", variable, call. = FALSE)
  # log(x的原始单位数值)等价于ln[x/(1个原始单位)]；未对数据执行任何单位换算。
  if (isTRUE(log_scale)) paste0("ln[x/(1 ", unit, ")]") else unit
}

pa_eda_text <- function(x) {
  z <- trimws(as.character(x))
  z[is.na(x) | tolower(z) %in% c("", "na", "n/a", "null", "nan", "missing", "-", ".")] <- NA_character_
  z
}

pa_eda_read_csv <- function(path, encodings) {
  problems <- character()
  for (enc in encodings) {
    warnings <- character()
    d <- tryCatch(withCallingHandlers(
      utils::read.csv(path, header = TRUE, fileEncoding = enc, check.names = FALSE,
                      stringsAsFactors = FALSE, colClasses = "character",
                      na.strings = c("", "NA", "N/A", "NULL"), strip.white = TRUE),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      }), error = function(e) e)
    if (!inherits(d, "error") && length(warnings) == 0L && nrow(d) > 0L && ncol(d) > 1L) {
      names(d) <- trimws(sub("^\ufeff", "", names(d)))
      if (anyDuplicated(names(d))) stop("输入存在重复列名：", path, call. = FALSE)
      attr(d, "input_encoding") <- enc
      return(d)
    }
    problems <- c(problems, paste(enc, if (inherits(d, "error")) conditionMessage(d)
                                 else paste(warnings, collapse = "; ")))
  }
  stop("无法完整读取CSV。请检查分隔符及文件编码：\n", path, "\n",
       paste(problems, collapse = "\n"), call. = FALSE)
}

pa_eda_resolve <- function(explicit, filenames, work_dir, label) {
  if (!is.null(explicit) && length(explicit) == 1L && nzchar(explicit)) {
    path <- path.expand(explicit)
    if (!file.exists(path)) stop(label, "文件不存在：", path, call. = FALSE)
    return(normalizePath(path, winslash = "/", mustWork = TRUE))
  }
  roots <- unique(c(if (dir.exists(path.expand(work_dir))) path.expand(work_dir), getwd()))
  for (name in filenames) {
    hits <- unique(file.path(roots, name))
    hits <- hits[file.exists(hits)]
    if (length(hits)) return(normalizePath(hits[1], winslash = "/", mustWork = TRUE))
  }
  if (!interactive()) stop("请通过options指定", label, "CSV的完整路径。", call. = FALSE)
  message("请选择", label, "CSV：", paste(filenames, collapse = " 或 "))
  chosen <- tryCatch(file.choose(), error = function(e) NULL)
  if (is.null(chosen)) stop(label, "文件选择已取消。", call. = FALSE)
  if (!grepl("\\.csv$", chosen, ignore.case = TRUE)) stop("请选择CSV，而不是RDS或R脚本。", call. = FALSE)
  normalizePath(chosen, winslash = "/", mustWork = TRUE)
}

pa_eda_rename <- function(d, schema) {
  key <- function(x) tolower(gsub("[[:space:]_-]", "", x))
  old <- names(d)
  for (v in names(schema$aliases)) {
    j <- which(key(old) %in% key(schema$aliases[[v]]))
    if (length(j) > 1L) stop("多个列名对应同一个变量 ", v, "：", paste(old[j], collapse = ", "), call. = FALSE)
    if (length(j) == 1L) names(d)[j] <- v
  }
  if (anyDuplicated(names(d))) stop("变量名称规范化后出现重复列。", call. = FALSE)
  d
}

pa_eda_prepare <- function(raw, cohort, schema) {
  d <- pa_eda_rename(raw, schema)
  if (!"Result" %in% names(d)) stop(cohort, "中未找到Result列。", call. = FALSE)
  missing_core <- setdiff(schema$top7, names(d))
  if (length(missing_core)) stop(cohort, "缺少七激素模型所需的原始测量列：",
                                 paste(missing_core, collapse = ", "),
                                 "。请选择原始临床CSV，而不是预测结果表。", call. = FALSE)
  # 明确的29个候选变量 + AVS/KCNJ5描述变量；ID、姓名、Set、Original_Row等均不入图。
  variables <- c("Result", schema$candidate, "AVS", "KCNJ5")
  absent <- setdiff(variables, names(d))
  ignored <- setdiff(names(d), variables)
  if (length(absent)) message(cohort, "中未提供的变量将标为缺失：", paste(absent, collapse = ", "))
  for (v in absent) d[[v]] <- rep(NA_character_, nrow(d))
  d <- d[, variables, drop = FALSE]
  invalid <- list()
  record <- function(v, rows, values, reason) {
    if (length(rows)) invalid[[length(invalid) + 1L]] <<- data.frame(
      Cohort = cohort, Variable = v, Source_Row = rows, Value = values,
      Reason = reason, stringsAsFactors = FALSE)
  }
  binary <- function(x, v, zero, one, levels) {
    z <- pa_eda_text(x)
    compact <- tolower(gsub("[[:space:]_-]", "", z))
    zero <- tolower(gsub("[[:space:]_-]", "", zero))
    one <- tolower(gsub("[[:space:]_-]", "", one))
    out <- rep(NA_character_, length(z))
    out[!is.na(z) & compact %in% zero] <- levels[1]
    out[!is.na(z) & compact %in% one] <- levels[2]
    bad <- which(!is.na(z) & is.na(out))
    record(v, bad, z[bad], "Unrecognised categorical code")
    factor(out, levels = levels)
  }
  d$Result <- binary(d$Result, "Result", c("0", "No", "N", "False"),
                     c("1", "Yes", "Y", "True"), c("No", "Yes"))
  d$Gender <- binary(d$Gender, "Gender", c("0", "Female", "F", "女"),
                     c("1", "Male", "M", "男"), c("Female", "Male"))
  d$KCNJ5 <- binary(d$KCNJ5, "KCNJ5", c("0", "WildType", "Wild Type", "WT", "Negative"),
                    c("1", "Mutant", "Mutation", "Mut", "Positive"), c("WildType", "Mutant"))
  for (v in schema$numeric) {
    z <- pa_eda_text(d[[v]])
    values <- suppressWarnings(as.numeric(z))
    bad <- which(!is.na(z) & !is.finite(values))
    record(v, bad, z[bad], "Not a finite numeric value; no automatic LOD replacement")
    d[[v]] <- values
  }
  d$EDA_Cohort <- cohort
  d$EDA_Source_Row <- seq_len(nrow(d))
  empty <- data.frame(Cohort = character(), Variable = character(), Source_Row = integer(),
                      Value = character(), Reason = character())
  list(data = d, invalid = if (length(invalid)) do.call(rbind, invalid) else empty,
       ignored = data.frame(Cohort = rep(cohort, length(ignored)), Column = ignored),
       absent = data.frame(Cohort = rep(cohort, length(absent)), Variable = absent))
}

pa_eda_write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "")
  invisible(path)
}

pa_eda_describe <- function(d, variables, labels, group, scale = "Original") {
  rows <- lapply(variables, function(v) {
    raw <- d[[v]]
    x <- raw[is.finite(raw)]
    nonpositive <- sum(x <= 0)
    if (scale == "Natural log") x <- log(x[x > 0])
    n <- length(x)
    q <- if (n) unname(stats::quantile(x, c(0.25, 0.5, 0.75), type = 7)) else rep(NA_real_, 3)
    # 与原脚本e1071::skewness(type=3)相同：m3 / s^3；s为样本标准差。
    # 直接使用基础R计算，无需额外安装e1071。
    skew <- if (n >= 3L && length(unique(x)) >= 2L)
      mean((x - mean(x))^3) / stats::sd(x)^3 else NA_real_
    shapiro <- if (n >= 3L && n <= 5000L && length(unique(x)) >= 2L)
      tryCatch(stats::shapiro.test(x)$p.value, error = function(e) NA_real_) else NA_real_
    data.frame(Group = group, Variable = v, Label = unname(labels[v]), Scale = scale,
               N_total = nrow(d), N_original_available = sum(is.finite(raw)),
               N_missing = sum(is.na(raw)), N_nonpositive = nonpositive,
               N_used = n, Mean = if (n) mean(x) else NA_real_,
               SD = if (n > 1L) stats::sd(x) else NA_real_,
               Q1 = q[1], Median = q[2], Q3 = q[3],
               Min = if (n) min(x) else NA_real_, Max = if (n) max(x) else NA_real_,
               Skewness_type3 = skew, Shapiro_P = shapiro,
               Skewness_description = if (is.na(skew)) "Not estimable" else if (abs(skew) > 1)
                 "Highly skewed" else if (abs(skew) > 0.5) "Moderately skewed" else "Approximately symmetric",
               Shapiro_interpretation = if (is.na(shapiro)) "Not tested or not estimable" else if (shapiro < 0.05)
                 "Evidence against normality" else "No evidence against normality",
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

pa_eda_categorical_counts <- function(d, variables, group, by_result = FALSE) {
  do.call(rbind, lapply(variables, function(v) {
    lev <- c(levels(d[[v]]), "Missing")
    x <- factor(ifelse(is.na(d[[v]]), "Missing", as.character(d[[v]])), levels = lev)
    if (!by_result) {
      counts <- as.data.frame(table(Level = x), stringsAsFactors = FALSE)
      names(counts)[2] <- "N"
      counts$Denominator <- nrow(d)
      counts$Percent <- if (nrow(d)) 100 * counts$N / nrow(d) else NA_real_
    } else {
      outcome <- factor(ifelse(is.na(d$Result), "Missing", as.character(d$Result)),
                        levels = c("No", "Yes", "Missing"))
      counts <- as.data.frame(table(Level = x, Result = outcome), stringsAsFactors = FALSE)
      names(counts)[3] <- "N"
      # 分母是同一分类水平内、结局有记录的人数；Missing结局的百分比不计算。
      den <- tapply(counts$N[counts$Result != "Missing"], counts$Level[counts$Result != "Missing"], sum)
      counts$Denominator <- as.numeric(den[as.character(counts$Level)])
      counts$Percent <- ifelse(counts$Result == "Missing" | counts$Denominator == 0,
                              NA_real_, 100 * counts$N / counts$Denominator)
    }
    counts$Group <- group
    counts$Variable <- v
    counts
  }))
}

pa_eda_font <- function(requested = NULL) {
  if (!is.null(requested)) return(requested)
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    families <- unique(systemfonts::system_fonts()$family)
    for (f in c("Arial", "Liberation Sans", "DejaVu Sans")) if (f %in% families) return(f)
  }
  "sans"
}

# 所有绘图文字统一加粗；原字号增加10%，保留原有字号层级。
pa_eda_text_size <- function(size) size * 1.10

pa_eda_theme <- function(font, size = 9) {
  ggplot2::theme_minimal(base_size = pa_eda_text_size(size), base_family = font) +
    ggplot2::theme(text = ggplot2::element_text(face = "bold"),
                   plot.title = ggplot2::element_text(hjust = 0.5, colour = "black", face = "bold"),
                   plot.subtitle = ggplot2::element_text(face = "bold"),
                   plot.caption = ggplot2::element_text(face = "bold"),
                   axis.title = ggplot2::element_text(face = "bold"),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(colour = "#333333", face = "bold"),
                   legend.title = ggplot2::element_text(face = "bold"),
                   legend.text = ggplot2::element_text(face = "bold"),
                   strip.text = ggplot2::element_text(face = "bold"),
                   plot.margin = ggplot2::margin(6, 6, 6, 6))
}

pa_eda_empty_plot <- function(label, font, text_scale = 1) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No available values",
    family = font, fontface = "bold", size = pa_eda_text_size(3.88 * text_scale)) +
    ggplot2::labs(title = label) +
    ggplot2::theme_void(base_size = pa_eda_text_size(11 * text_scale), base_family = font) +
    ggplot2::theme(text = ggplot2::element_text(face = "bold"),
                   plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
}

# 合并图的总标题和图下注释也统一放大、加粗。
pa_eda_annotation_theme <- function(font, title_size = NULL, text_scale = 1) {
  ggplot2::theme(
    text = ggplot2::element_text(family = font, size = pa_eda_text_size(11 * text_scale), face = "bold"),
    plot.title = ggplot2::element_text(hjust = 0.5, face = "bold",
      size = if (is.null(title_size)) NULL else pa_eda_text_size(title_size * text_scale)),
    plot.subtitle = ggplot2::element_text(face = "bold"),
    plot.caption = ggplot2::element_text(face = "bold"),
    plot.tag = ggplot2::element_text(face = "bold")
  )
}

pa_eda_numeric_plots <- function(d, variables, labels, cfg, font, log_scale = FALSE,
                                 hist_text_scale = 1, hist_compact = FALSE) {
  units <- pa_eda_unit_map(cfg)
  histograms <- boxes <- vector("list", length(variables))
  names(histograms) <- names(boxes) <- variables
  for (v in variables) {
    values <- d[[v]]
    if (log_scale) {
      positive <- is.finite(values) & values > 0
      values[!positive] <- NA_real_
      values[positive] <- log(values[positive])
    }
    label <- unname(labels[v])
    if (log_scale) label <- paste0("ln(", label, ")")
    axis_unit <- pa_eda_axis_unit(v, units, log_scale)
    plot_d <- data.frame(Value = values, Result = d$Result)
    hist_d <- plot_d[is.finite(plot_d$Value), , drop = FALSE]
    group_d <- hist_d[!is.na(hist_d$Result), , drop = FALSE]
    if (nrow(hist_d)) {
      h <- ggplot2::ggplot(hist_d, ggplot2::aes(x = Value)) +
        ggplot2::geom_histogram(bins = cfg$histogram_bins, fill = "skyblue", colour = "black", linewidth = 0.25) +
        ggplot2::labs(title = label, x = axis_unit, y = "Count") + pa_eda_theme(font, 8 * hist_text_scale)
      b <- ggplot2::ggplot(hist_d, ggplot2::aes(x = "", y = Value)) +
        ggplot2::geom_boxplot(fill = "orange", colour = "black", linewidth = 0.35, width = 0.55,
                              outlier.size = 0.9) +
        ggplot2::labs(x = NULL, y = axis_unit) + pa_eda_theme(font, 8 * hist_text_scale) +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
      if (isTRUE(hist_compact)) {
        # EDA_1及Top7 ln直方/箱线图横向收紧；保留上下边距和原图高度。
        h <- h + ggplot2::theme(plot.margin = ggplot2::margin(6, 3, 6, 3))
        b <- b + ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.35)) +
          ggplot2::theme(plot.margin = ggplot2::margin(6, 3, 6, 3))
        histograms[[v]] <- (h | b) + patchwork::plot_layout(widths = c(2, 1))
      } else histograms[[v]] <- h | b
    } else {
      histograms[[v]] <- pa_eda_empty_plot(label, font, text_scale = hist_text_scale)
      if (isTRUE(hist_compact)) histograms[[v]] <- histograms[[v]] +
        ggplot2::theme(plot.margin = ggplot2::margin(6, 3, 6, 3))
    }
    if (nrow(group_d)) {
      boxes[[v]] <- ggplot2::ggplot(group_d, ggplot2::aes(x = Result, y = Value, fill = Result)) +
        ggplot2::geom_boxplot(linewidth = 0.35, outlier.size = 0.9, show.legend = FALSE) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::scale_fill_manual(values = c(No = "#999999", Yes = "#E64B35"), drop = FALSE) +
        ggplot2::labs(title = label, x = NULL, y = axis_unit) + pa_eda_theme(font, 9)
    } else boxes[[v]] <- pa_eda_empty_plot(label, font)
  }
  list(histograms = histograms, boxes = boxes)
}

pa_eda_category_plot <- function(counts, variable, font, by_result = FALSE, text_scale = 2.16) {
  z <- counts[counts$Variable == variable, , drop = FALSE]
  category_order <- if (variable == "Gender") c("Female", "Male") else c("WildType", "Mutant")
  if (!by_result) {
    has_missing <- any(z$Level == "Missing" & z$N > 0)
    if (!has_missing) z <- z[z$Level != "Missing", , drop = FALSE]
    z$Level <- factor(z$Level, levels = c(category_order, if (has_missing) "Missing"))
    p <- ggplot2::ggplot(z, ggplot2::aes(x = Level, y = N)) +
      ggplot2::geom_col(fill = "skyblue", colour = "black", width = 0.72, linewidth = 0.4)
  } else {
    z <- z[z$Result != "Missing" & z$Level != "Missing", , drop = FALSE]
    if (sum(z$N) == 0) return(pa_eda_empty_plot(variable, font, text_scale = text_scale))
    z$Level <- factor(z$Level, levels = category_order)
    z$Result <- factor(z$Result, levels = c("No", "Yes"))
    p <- ggplot2::ggplot(z, ggplot2::aes(x = Level, y = N, fill = Result)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7,
                        colour = "black", linewidth = 0.4) +
      ggplot2::geom_text(ggplot2::aes(label = N), position = ggplot2::position_dodge(width = 0.8),
                         vjust = -0.4, size = pa_eda_text_size(3.5 * text_scale), family = font, fontface = "bold") +
      ggplot2::scale_fill_manual(values = c(No = "#999999", Yes = "#E64B35"), drop = FALSE)
  }
  p + ggplot2::scale_x_discrete(drop = FALSE) +
    # 仅按Result分组条图增加顶部留白，避免103、115等最高柱的数字被裁切。
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(
                                 mult = c(0, if (isTRUE(by_result)) 0.25 else 0.13)),
                               breaks = function(lim) {
                                 if (isTRUE(by_result)) {
                                   # 保留原13%留白下的刻度，新增空间仅用于容纳柱顶数字。
                                   original_upper <- max(z$N) * 1.13
                                   ticks <- unique(round(pretty(c(0, original_upper))))
                                   return(ticks[ticks >= 0 & ticks <= original_upper])
                                 }
                                 unique(round(pretty(lim)))
                               }) +
    ggplot2::labs(title = variable, x = NULL, y = "Count", fill = NULL) + pa_eda_theme(font, 11 * text_scale) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = pa_eda_text_size(13 * text_scale), face = "bold"),
                   panel.grid.major.x = ggplot2::element_blank())
}

pa_eda_save_plot <- function(plot, stem, directory, width, height, cfg, font) {
  path <- file.path(directory, paste0(stem, ".pdf"))
  if (isTRUE(capabilities("cairo"))) {
    ggplot2::ggsave(path, plot = plot, device = grDevices::cairo_pdf, width = width,
                    height = height, units = "in", family = font, bg = "white", limitsize = FALSE)
  } else {
    ggplot2::ggsave(path, plot = plot, device = grDevices::pdf, width = width,
                    height = height, units = "in", family = "Helvetica", useDingbats = FALSE,
                    bg = "white", limitsize = FALSE)
  }
  files <- path
  if (isTRUE(cfg$export_png)) {
    png <- file.path(directory, paste0(stem, ".png"))
    if (requireNamespace("ragg", quietly = TRUE)) {
      ggplot2::ggsave(png, plot = plot, device = ragg::agg_png, width = width,
                      height = height, units = "in", dpi = cfg$png_dpi, bg = "white", limitsize = FALSE)
    } else {
      device <- if (isTRUE(capabilities("cairo"))) function(...) grDevices::png(..., type = "cairo") else grDevices::png
      ggplot2::ggsave(png, plot = plot, device = device, width = width,
                      height = height, units = "in", dpi = cfg$png_dpi, bg = "white", limitsize = FALSE)
    }
    files <- c(files, png)
  }
  data.frame(File = normalizePath(files, winslash = "/", mustWork = TRUE),
             Width_in = width, Height_in = height, stringsAsFactors = FALSE)
}

pa_eda_multipage <- function(plots, path, font, width = 8, height = 5) {
  if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf(path, width = width, height = height, family = font)
  else grDevices::pdf(path, width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (p in plots) print(p)
  invisible(path)
}

pa_eda_run <- function(cfg = pa_eda_config()) {
  required <- c("ggplot2", "patchwork")
  missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing)) stop("请先安装R包：install.packages(c(",
                            paste(sprintf('"%s"', missing), collapse = ", "), "))", call. = FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0") stop("需要ggplot2 >= 3.4.0。", call. = FALSE)
  # patchwork的|、/操作符需注册；不修改用户原有的data、raw或train_raw等对象。
  suppressPackageStartupMessages(library(patchwork))
  cfg$scope <- match.arg(cfg$scope, c("all", "development"))
  schema <- pa_eda_schema()
  dev_path <- pa_eda_resolve(cfg$development_file, "Training_Test_196+84_280.csv",
                             cfg$work_dir, "开发队列（280例）")
  paths <- c(Development = dev_path)
  if (cfg$scope == "all") {
    pro_path <- pa_eda_resolve(cfg$prospective_file,
                              c("Prospective_58_最新1112.csv", "Validation_B_58_最新1112.csv"),
                              dirname(dev_path), "最新前瞻队列（58例）")
    if (identical(dev_path, pro_path) || identical(unname(tools::md5sum(dev_path)), unname(tools::md5sum(pro_path))))
      stop("开发和前瞻队列选中了同一份文件。", call. = FALSE)
    paths <- c(paths, Prospective = pro_path)
  }
  if (is.null(cfg$output_dir)) cfg$output_dir <- file.path(dirname(dev_path),
    paste0("EDA_PA_", if (cfg$scope == "all") "All338" else "Development280", "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  cfg$output_dir <- normalizePath(cfg$output_dir, winslash = "/", mustWork = TRUE)
  tables_dir <- file.path(cfg$output_dir, "tables")
  dir.create(tables_dir, showWarnings = FALSE)
  raw <- lapply(paths, pa_eda_read_csv, encodings = cfg$encodings)
  prepared <- lapply(names(raw), function(cohort) pa_eda_prepare(raw[[cohort]], cohort, schema))
  names(prepared) <- names(raw)
  invalid <- do.call(rbind, lapply(prepared, `[[`, "invalid"))
  pa_eda_write_csv(invalid, file.path(tables_dir, "EDA_Invalid_Values.csv"))
  pa_eda_write_csv(do.call(rbind, lapply(prepared, `[[`, "ignored")), file.path(tables_dir, "EDA_Ignored_Columns.csv"))
  pa_eda_write_csv(do.call(rbind, lapply(prepared, `[[`, "absent")), file.path(tables_dir, "EDA_Absent_Variables.csv"))
  if (nrow(invalid)) stop("发现不能解释的编码或数值。详见tables/EDA_Invalid_Values.csv；",
                           "请核对原始数据后重跑，脚本未将这些值归为No/Female/WildType。", call. = FALSE)
  data_list <- lapply(prepared, `[[`, "data")
  input_audit <- do.call(rbind, lapply(names(data_list), function(cohort) {
    d <- data_list[[cohort]]
    data.frame(Cohort = cohort, File = basename(paths[[cohort]]), MD5 = unname(tools::md5sum(paths[[cohort]])),
               Encoding = attr(raw[[cohort]], "input_encoding"), N = nrow(d),
               No = sum(d$Result == "No", na.rm = TRUE), Yes = sum(d$Result == "Yes", na.rm = TRUE),
               Result_missing = sum(is.na(d$Result)), KCNJ5_missing = sum(is.na(d$KCNJ5)),
               AVS_missing = sum(is.na(d$AVS)), stringsAsFactors = FALSE)
  }))
  pa_eda_write_csv(input_audit, file.path(tables_dir, "EDA_Input_Audit.csv"))
  print(input_audit[, c("Cohort", "N", "No", "Yes", "Result_missing", "KCNJ5_missing", "AVS_missing")], row.names = FALSE)
  for (cohort in names(data_list)) {
    if (nrow(data_list[[cohort]]) != cfg$expected_n[[cohort]])
      stop(cohort, "人数应为", cfg$expected_n[[cohort]], "，实际为", nrow(data_list[[cohort]]), "。请核对输入文件。", call. = FALSE)
  }
  if ("Prospective" %in% names(data_list) && !is.null(cfg$expected_prospective_events) &&
      !is.na(cfg$expected_prospective_events)) {
    n_yes <- sum(data_list$Prospective$Result == "Yes", na.rm = TRUE)
    if (n_yes != cfg$expected_prospective_events)
      stop("前瞻队列Yes人数为", n_yes, "；最新结局预期为", cfg$expected_prospective_events,
           "。请核对最新CSV中39号、42号的结局。若有意分析历史标签，先运行",
           "options(pa.eda.expected_prospective_events = NA_integer_)。", call. = FALSE)
  }
  if (any(input_audit$Result_missing > 0)) message("结局缺失者保留于总体分布；不进入按Result分组图。")
  pooled <- do.call(rbind, data_list)
  rownames(pooled) <- NULL
  groups <- if (cfg$scope == "all") c(list(All338 = pooled),
                 if (isTRUE(cfg$export_strata)) data_list else list()) else list(Development = pooled)
  font <- if (isTRUE(capabilities("cairo"))) pa_eda_font(cfg$font) else "Helvetica"
  if (!isTRUE(capabilities("cairo")))
    warning("本机R不支持Cairo；使用标准Helvetica绘图。PDF与PNG字体可能略有区别。", call. = FALSE)
  distributions <- counts_all <- counts_result <- file_index <- list()
  for (group in names(groups)) {
    d <- groups[[group]]
    group_label <- paste0(if (group == "All338") "All patients" else paste(group, "cohort"), " (n = ", nrow(d), ")")
    directory <- if (length(groups) == 1L || group == "All338") cfg$output_dir else file.path(cfg$output_dir, "By_cohort", group)
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    message("Generating EDA: ", group_label)
    numeric_vars <- schema$numeric
    raw_description <- pa_eda_describe(d, numeric_vars, schema$labels, group)
    distributions[[length(distributions) + 1L]] <- raw_description
    # 同时导出No/Yes分组描述表；每个变量按可用观测值汇总，不做完整病例整体删除。
    for (result in c("No", "Yes")) {
      subgroup <- d[!is.na(d$Result) & d$Result == result, , drop = FALSE]
      distributions[[length(distributions) + 1L]] <- pa_eda_describe(subgroup, numeric_vars,
        schema$labels, paste0(group, ":", result))
    }
    ca <- pa_eda_categorical_counts(d, schema$categorical, group)
    cr <- pa_eda_categorical_counts(d, schema$categorical, group, by_result = TRUE)
    counts_all[[group]] <- ca
    counts_result[[group]] <- cr
    # 指定三类图在Larger版基础上再放大20%（1.20 × 1.20 = 1.44）。
    # EDA_1沿用横向紧凑设置；Top7 ln直方/箱线图在下方使用同一字号与间距。
    plots <- pa_eda_numeric_plots(d, numeric_vars, schema$labels, cfg, font,
                                   hist_text_scale = 1.44, hist_compact = TRUE)
    caption <- paste0("No = no complete success; Yes = complete success. Available observations; no imputation. ",
                      "Outcome: No ", sum(d$Result == "No", na.rm = TRUE), "; Yes ", sum(d$Result == "Yes", na.rm = TRUE),
                      "; missing ", sum(is.na(d$Result)), ".")
    hist <- patchwork::wrap_plots(plots$histograms, ncol = cfg$hist_columns) +
      patchwork::plot_annotation(title = group_label, caption = "Original scales. Available observations; no imputation.",
        theme = pa_eda_annotation_theme(font, title_size = 14, text_scale = 1.44))
    box <- patchwork::wrap_plots(plots$boxes, ncol = cfg$box_columns) +
      patchwork::plot_annotation(title = group_label, caption = caption,
        theme = pa_eda_annotation_theme(font, title_size = 13))
    cat_plots <- lapply(schema$categorical, function(v) pa_eda_category_plot(ca, v, font))
    group_plots <- lapply(schema$categorical, function(v) pa_eda_category_plot(cr, v, font, by_result = TRUE))
    categorical <- patchwork::wrap_plots(cat_plots, ncol = 2) +
      patchwork::plot_annotation(title = group_label,
        caption = "Missing values, if present, are shown as a separate category.",
        theme = pa_eda_annotation_theme(font, text_scale = 2.16))
    complete_pairs <- c(Gender = sum(!is.na(d$Gender) & !is.na(d$Result)),
                        KCNJ5 = sum(!is.na(d$KCNJ5) & !is.na(d$Result)))
    paired <- patchwork::wrap_plots(group_plots, ncol = 2, guides = "collect") +
      patchwork::plot_annotation(title = group_label,
        caption = paste0("Available category/outcome pairs: Gender n = ", complete_pairs["Gender"],
                         "; KCNJ5 n = ", complete_pairs["KCNJ5"], ".\nMissing category or outcome excluded."),
        theme = pa_eda_annotation_theme(font, text_scale = 2.16)) &
      ggplot2::theme(legend.position = "bottom")
    save <- function(p, stem, w, h) {
      f <- pa_eda_save_plot(p, stem, directory, w, h, cfg, font)
      f$Group <- group
      file_index[[length(file_index) + 1L]] <<- f
    }
    save(hist, "EDA_1_直方箱线图", 28, max(5, ceiling(length(numeric_vars) / cfg$hist_columns) * 4))
    save(box, "EDA_2_按Result分组箱线图", 16, max(6, ceiling(length(numeric_vars) / cfg$box_columns) * 3))
    save(categorical, "EDA_3_分类变量条图", 10, 5.5)
    save(paired, "EDA_Gender和KCNJ5按Result分组条形图", 11, 5.8)
    if (isTRUE(cfg$export_individual)) {
      pa_eda_multipage(plots$histograms, file.path(directory, "EDA_1_直方箱线图_逐变量.pdf"), font, 8, 5)
      pa_eda_multipage(plots$boxes, file.path(directory, "EDA_2_按Result分组箱线图_逐变量.pdf"), font, 7, 5)
    }
    if (isTRUE(cfg$make_log_plots)) {
      distributions[[length(distributions) + 1L]] <- pa_eda_describe(d, schema$top7, schema$labels, group, "Natural log")
      logplots <- pa_eda_numeric_plots(d, schema$top7, schema$labels, cfg, font, log_scale = TRUE,
                                       hist_text_scale = 1.44 * 1.20, hist_compact = TRUE)
      log_caption <- "Natural log of strictly positive concentrations. Nonpositive/missing values excluded from these panels only."
      lh <- patchwork::wrap_plots(logplots$histograms, ncol = 4) +
        patchwork::plot_annotation(title = paste(group_label, "- seven model predictors"), caption = log_caption,
          theme = pa_eda_annotation_theme(font, title_size = 14, text_scale = 1.44 * 1.20))
      lb <- patchwork::wrap_plots(logplots$boxes, ncol = 4) +
        patchwork::plot_annotation(title = paste(group_label, "- seven model predictors"), caption = log_caption,
          theme = pa_eda_annotation_theme(font))
      save(lh, "EDA_4_Top7_ln_直方箱线图", 20, 8)
      save(lb, "EDA_4_Top7_ln_按Result分组箱线图", 12, 7)
    }
  }
  distribution <- do.call(rbind, distributions)
  categorical <- do.call(rbind, counts_all)
  categorical_result <- do.call(rbind, counts_result)
  files <- do.call(rbind, file_index)
  pa_eda_write_csv(distribution, file.path(tables_dir, "EDA_Continuous_Descriptives_Skewness_Shapiro.csv"))
  pa_eda_write_csv(categorical, file.path(tables_dir, "EDA_Categorical_Counts.csv"))
  pa_eda_write_csv(categorical_result, file.path(tables_dir, "EDA_Categorical_By_Result_Counts.csv"))
  pa_eda_write_csv(files, file.path(tables_dir, "EDA_Figure_Index.csv"))
  dictionary <- data.frame(Variable = c(schema$candidate, "AVS", "KCNJ5"),
    Label = unname(c(schema$labels[schema$candidate], schema$labels["AVS"], KCNJ5 = "KCNJ5")),
    Role = c(rep("Candidate predictor", length(schema$candidate)), "Descriptive variable", "Descriptive variable"),
    In_final_seven_predictor_model = c(schema$candidate, "AVS", "KCNJ5") %in% schema$top7,
    Unit = unname(pa_eda_unit_map(cfg)[c(schema$candidate, "AVS", "KCNJ5")]))
  pa_eda_write_csv(dictionary, file.path(tables_dir, "EDA_Variable_Dictionary.csv"))
  notes <- c("PA study EDA", paste("Created:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("Scope:", cfg$scope), paste("Font:", font), paste("Output:", cfg$output_dir),
    "Original data only. No imputation, refitting, variable selection, resplitting or outlier deletion.",
    "The combined 338-patient figures describe pooled data; development/prospective figures remain separate.",
    "Result: No = no complete success; Yes = complete success, exactly as coded in the input CSV.",
    "Gender: 0=Female, 1=Male. KCNJ5: 0=WildType, 1=Mutant. Unknown codes stop execution.",
    "AVS_LI is displayed on its original, unitless LI scale; input columns AVS, LI and AVS_LI are accepted.",
    "KCNJ5 and AVS are descriptive variables, not predictors of the frozen seven-steroid model.",
    "Only the predefined 29 candidate predictors, AVS and KCNJ5 are plotted; identifiers/helper columns are ignored.",
    "Not-provided columns are explicit missing values; see EDA_Absent_Variables.csv.",
    "Histograms and boxplots use finite values available for each variable, with all outliers retained.",
    "By-Result boxplots additionally require an observed outcome.",
    "Grouped categorical plots require both category and outcome; CSV counts retain all missing-value cells.",
    "Categorical_By_Result Percent denominator: observed No+Yes within the same category; not the whole cohort.",
    "Log supplementary panels use ln(x) for x>0, without pseudocounts or standardisation. N_nonpositive is reported.",
    "Skewness uses the type-3 formula m3 / s^3 (as in the original e1071 analysis); absolute cut points 0.5 and 1 are descriptive conventions.",
    "Shapiro-Wilk uses available observations (3<=n<=5000, nonconstant). P>=0.05 does not establish normality.",
    "Axis units follow Table1_Baseline_338_Development280_Prospective58_1027.docx (including NMN ng/mL and Renin pg/mL).",
    "Boxplots show measurement units on y axes; histograms retain Count on y axes and show measurement units on x axes.",
    "Log-axis labels ln[x/(1 unit)] denote dimensionless ratios; numeric log values are unchanged.",
    "Concentrations retain input units; no unit conversion is performed. Unit overrides only change axis labels.",
    "PDF uses Cairo when available; PDF and PNG share the selected plot font.",
    "Optional individual-variable multipage PDFs are enabled by options(pa.eda.export_individual=TRUE).")
  writeLines(notes, file.path(cfg$output_dir, "EDA_README.txt"), useBytes = TRUE)
  capture.output(utils::sessionInfo(), file = file.path(cfg$output_dir, "EDA_sessionInfo.txt"))
  cat("\nEDA完成。\n输出目录：", cfg$output_dir, "\n", sep = "")
  cat("四类参考图均已重新生成；分布、缺失值及编码核对表见tables子目录。\n")
  invisible(list(output_dir = cfg$output_dir, input_audit = input_audit,
                 distribution = distribution, categorical = categorical,
                 categorical_by_result = categorical_result, figures = files))
}

if (isTRUE(getOption("pa.eda.autorun", TRUE))) {
  pa_eda_result <- pa_eda_run()
}
