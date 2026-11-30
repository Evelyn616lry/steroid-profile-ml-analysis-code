# =============================================================================
# PA研究 | Prospective58 | Figure C + E-H | 最新1112结局更新版
# 2026-11-12；基于用户提供的“Bootstrap2000_修改4”，保留全部图形设置。
#
# 本版读取Validation_B_58_最新1112.csv，以最新Result更新结局相关图表和统计。
# 39、42号Result均须为1；只接受这两例已确认的0→1修正，不静默改写CSV。
# 核对58例编号、7个模型输入及冻结概率；输入不匹配时停止，不能复用旧预测。
# 复用已完成的2000次Bootstrap预测、锁定阈值及原SHAP，不重新拟合模型。
# 标准运行入口固定为replot；即使旧会话设置了compute，也不会重新拟合Bootstrap。
#
# 【运行：先选择本R文件，再按提示选择原2000次Bootstrap预测RDS】
# options(pa.pros.autorun=TRUE, pa.pros.mode="replot", pa.pros.background=FALSE,
#         pa.pros.boot_rds="", pa.pros.shap_rds="", pa.pros.pro_csv="")
# source(file.choose(), encoding="UTF-8")
#
# Bootstrap文件：原2000次结果目录中的Prospective58_Bootstrap_Predictions.rds。
# 只接受实际B=2000的完整缓存；若误选200次缓存会停止，不补跑、不重新计算。
# SHAP优先按缓存记录自动读取，缺失时选择同模型的前瞻58例SHAP RDS。
# 最新CSV优先从默认工作目录、脚本所在目录或当前目录读取，找不到时提示选择。
# 同名下载副本Validation_B_58_最新1112(1).csv也可自动识别；明确指定路径时以该路径为准。
# 不需要重新选择主分析RDS、训练CSV、Python环境或模型文件。
#
# 【可直接指定路径】
# options(pa.pros.boot_rds="/原2000次结果目录/Prospective58_Bootstrap_Predictions.rds",
#         pa.pros.shap_rds="/原SHAP目录/TabPFN_SHAP_Both_Cohorts_Results.rds",
#         pa.pros.pro_csv="/数据目录/Validation_B_58_最新1112.csv")
#
# Figure C：轴标题10.5 pt；Observed Result图例8.5 pt，置于方框内左上角。
# 仅删除95% uncertainty interval图例说明，保留原灰色区间。
# Figure E-H：x轴标题10 pt、x刻度8.5 pt、y变量10 pt；统一病例标题10.5 pt。
# 病例标题格式为True positive (Patient 11)；删除结局/Bootstrap区间副标题。
# Figure C不显示面板字母C；Figure E-H不显示面板字母E/F/G/H；x轴标题保持一行。
# 稳定性补充图的轴标题10 pt、刻度8.5 pt；A/B/C紧贴方框外左上角。
#
# 【与本研究匹配的规则】
# - 训练196、验证84、前瞻58；使用原split，不重新抽取患者或重新选择变量/模型。
# - 7种激素：18-OHB、18-OH-DOC、Cortisone、18-OHF、18-OXOF、
#   Androstenedione、T。以冻结bundle记录的顺序为准。
# - 标准化是否执行由冻结prep$scale_models决定，不凭注释或新配置改变。
# - 58例术前已保存预测，未影响当时治疗：报告为前瞻性时间/静默验证。
# - C图点和全部性能/分层统计使用保存的冻结预测；完整精度阈值采用原thresholds，
#   并核对与bundle metadata一致。图中的阈值数值仅为显示而取整。
# - Bootstrap重抽196例训练患者，固定7变量、V2权重和超参数，默认重估每次
#   训练样本内的预处理，预测84/58例；不是在前瞻患者上训练或调阈值。
# - 95%UI为训练样本扰动下预测的2.5%/97.5%分位数；不是个体真实风险的已验证CI。
#   未重复变量筛选/模型选择，未量化全部开发过程的不确定性。
# - MAPE=Bootstrap概率与冻结概率的平均绝对差；CII=分类与冻结分类不一致的比例。
# - 三层切点只用训练OOF预测推导；这是新增分析，不自动声称在前瞻结局前预先规定。
# - E-H读取已有SHAP，不重算。默认展示各类距阈值最远者，属于说明性病例。
#
# 【输出：每次固定在下列目录中新建Prospective58_FigureC_EH_时间戳文件夹】
# ${PA_WORK_DIR}
# 旧pa.pros.output_parent不影响本版输出。计算、重绘、续跑均不覆盖旧结果。
# figures/: C图、E-H合图、E/F/G/H单图及预测稳定性补充图（PDF/PNG）
# 00-09 CSV: 审计、逐例预测/区间/MAPE/CII、三层结果、分类表现、病例与SHAP值等
# 00b/00c/00d CSV：58例结局标签核对、变更病例、7个模型输入逐项核对。
# Prospective58_Bootstrap_Predictions.rds: 后续重绘所需的原始Bootstrap预测
# 本次另存的缓存同步最新Actual并保留原标签；概率矩阵、训练OOF、指纹和模型信息不变。
# 原始输入CSV、Bootstrap RDS与SHAP RDS均不改写。
# Prospective58_FigureC_EH_Results.rds: 本次分析完整结果
# Overall_Accuracy_Report.txt: 总体分类准确率及Wilson 95%CI
# Legend_and_Methods_Draft.txt、README_FigureC_EH.txt、Run.log、Run_Status.rds
# analysis_code/及run_files/为自动保存的复现资料，不需要手工维护其他启动脚本。
# =============================================================================

PAPROS_VERSION <- "2026-11-12-prospective58-replot-B2000-latest1112-outcomes"
# Keep the v2 computation fingerprint compatible with verified v2 checkpoints.
PAPROS_BOOTSTRAP_SCHEMA <- "2026-10-30-prospective58-figC-EH-v2"
PAPROS_DEFAULT_PARENT <- Sys.getenv("PA_WORK_DIR", unset = ".")
PAPROS_LATEST_CSV <- "Validation_B_58_最新1112.csv"
# Input files are explicitly resolved from the selected original analysis.
PAPROS_NO <- "#A52C60"; PAPROS_YES <- "#F7D13D"
PAPROS_CASES <- data.frame(Category=c("TP","TN","FP","FN"),Panel=c("E","F","G","H"),
  Title=c("True positive","True negative","False positive","False negative"),stringsAsFactors=FALSE)

papros_options <- function() {
  op <- function(n,d) getOption(paste0("pa.pros.",n),d)
  o <- list(mode=op("mode","replot"),boot_rds=op("boot_rds",""),
    shap_rds=op("shap_rds",""),pro_csv=op("pro_csv",""),
    results_rds=op("results_rds",getOption("pa.tabshap.results_rds","")),
    background=op("background","auto"),
    output_parent=PAPROS_DEFAULT_PARENT,resume_dir=op("resume_dir",""),
    B=op("B",2000L),seed=op("seed",20261030L),refit_prep=op("refit_prep",TRUE),
    refit_warn=op("refit_warn",1e-5),refit_stop=op("refit_stop",1e-5),
    tier_cuts=op("tier_cuts",NULL),tier_npv=op("tier_npv",.85),tier_ppv=op("tier_ppv",.85),
    tier_min_n=op("tier_min_n",20L),tier_step=op("tier_step",.01),cii_cut=op("cii_cut",.2),
    case_rule=op("case_rule","confident"),cases=op("cases",NULL),
    prob_label=op("prob_label","Predicted probability of complete success"),
    outcome_title=op("outcome_title","Observed Result"),
    outcome_labels=op("outcome_labels",c(No="No",Yes="Yes")),
    tier_colors=op("tier_colors",c(Low="#F6E7EE",Intermediate="#F1F1F1",High="#FDF6DA")),
    point_size=op("point_size",2.3),tags=op("tags",TRUE),case_marks=op("case_marks",TRUE),
    waterfall_threshold=op("waterfall_threshold",TRUE),threshold_colour=op("threshold_colour","#3B7EA1"),
    instability_plot=op("instability_plot",TRUE),
    fig_c_size=op("fig_c_size",c(8.4,5)),fig_c_right=op("fig_c_right",92),
    fig_eh_size=op("fig_eh_size",c(11,8.8)),panel_size=op("panel_size",c(6.2,5.6)))
  str1 <- function(nm) if(!is.character(o[[nm]])||length(o[[nm]])!=1L||is.na(o[[nm]]))
    stop("pa.pros.",nm,"须为单个字符串。",call.=FALSE)
  for(nm in c("mode","boot_rds","shap_rds","pro_csv","results_rds","output_parent","resume_dir","case_rule",
    "prob_label","outcome_title","threshold_colour"))str1(nm)
  if(!o$mode%in%c("auto","compute","replot"))stop("pa.pros.mode只能为auto、compute或replot。",call.=FALSE)
  if(!(identical(o$background,"auto")||
       (is.logical(o$background)&&length(o$background)==1L&&!is.na(o$background))))
    stop("pa.pros.background须为TRUE、FALSE或'auto'。",call.=FALSE)
  if(!o$case_rule%in%c("confident","median"))stop("pa.pros.case_rule只能为confident或median。",call.=FALSE)
  int1 <- function(nm,lo,hi) {
    z<-o[[nm]]
    if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<lo||z>hi||z!=round(z))
      stop("pa.pros.",nm,"须为",lo,"至",hi,"的整数。",call.=FALSE)
    as.integer(z)
  }
  o$B<-int1("B",20,5000);o$seed<-int1("seed",1,2147483646);o$tier_min_n<-int1("tier_min_n",5,150)
  num1 <- function(nm,lo,hi) {
    z<-o[[nm]]
    if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<=lo||z>=hi)
      stop("pa.pros.",nm,"须在(",lo,", ",hi,")内。",call.=FALSE)
    as.numeric(z)
  }
  o$tier_npv<-num1("tier_npv",.5,1);o$tier_ppv<-num1("tier_ppv",.5,1);o$tier_step<-num1("tier_step",0,.1)
  o$cii_cut<-num1("cii_cut",0,1);o$refit_warn<-num1("refit_warn",0,1);o$refit_stop<-num1("refit_stop",0,1)
  o$point_size<-num1("point_size",0,10);o$fig_c_right<-num1("fig_c_right",0,400)
  for(nm in c("refit_prep","tags","case_marks","waterfall_threshold","instability_plot"))
    if(!is.logical(o[[nm]])||length(o[[nm]])!=1L||is.na(o[[nm]]))stop("pa.pros.",nm,"须为TRUE或FALSE。",call.=FALSE)
  if(!is.null(o$tier_cuts)) {
    z<-o$tier_cuts
    if(!is.numeric(z)||length(z)!=2L||any(!is.finite(z))||z[1]<=0||z[2]>=1||z[1]>=z[2])
      stop("pa.pros.tier_cuts须为两个递增且在(0,1)内的数，例如c(0.25,0.70)。",call.=FALSE)
    o$tier_cuts<-as.numeric(z)
  }
  if(!is.null(o$cases)) {
    z<-o$cases
    if(!is.numeric(z)||is.null(names(z))||!all(names(z)%in%PAPROS_CASES$Category)||anyDuplicated(names(z))||
       any(!is.na(z)&(z<1|z!=round(z))))
      stop("pa.pros.cases须为命名整数，例如c(TP=12L,TN=3L,FP=40L,FN=7L)。",call.=FALSE)
  }
  if(!is.character(o$outcome_labels)||!all(c("No","Yes")%in%names(o$outcome_labels)))
    stop("pa.pros.outcome_labels须为c(No='...',Yes='...')。",call.=FALSE)
  if(!is.character(o$tier_colors)||!all(c("Low","Intermediate","High")%in%names(o$tier_colors)))
    stop("pa.pros.tier_colors须含Low、Intermediate、High三种颜色。",call.=FALSE)
  for(nm in c("fig_c_size","fig_eh_size","panel_size")) {
    z<-o[[nm]]
    if(!is.numeric(z)||length(z)!=2L||any(!is.finite(z))||any(z<=1)||any(z>40))
      stop("pa.pros.",nm,"须为c(宽,高)，单位英寸。",call.=FALSE)
  }
  if(o$B<100L)message("提示：B=",o$B,"仅适合试跑；正式结果请用B=200或更多。")
  o
}

# ---- 以下函数逐字取自 PA_TabPFN_V2_Top7_SHAP_AK_AlignedSquares_Compact_Complete.R ----
# 冻结模型读取、预处理、Python接口、前瞻58例上下文、绘图主题、保存和自适应瀑布图数据。

PATS_FEATURES <- c("A18OHB","A18OH11DOX","Cortisone","A18OHF","A18OXOF","Androstenedione","T")
PATS_LABELS <- c(A18OHB="18-OHB",A18OH11DOX="18-OH-DOC",Cortisone="Cortisone",
  A18OHF="18-OHF",A18OXOF="18-OXOF",Androstenedione="Androstenedione",T="T")
PATS_CODE_VERSION <- "2026-10-17-dual-v2"
PATS_NEG <- "#a52c60"; PATS_POS <- "#f7d13d"; PATS_ORANGE <- "#fca50a"
PATS_PALETTE <- c("#481567","#7e1e83","#b12a6b","#e4484f","#f77f20","#f7d13d")

pats_config <- function() {
  op <- function(n,d) getOption(paste0("pa.tabshap.",n),d)
  cfg <- list(results_rds=op("results_rds",""),input=op("input",""),model_dir=op("model_dir",""),
    output=op("output",""),python=op("python",""),device=op("device",NULL),threads=op("threads",NULL),
    install_r=op("install_r",TRUE),strict_versions=op("strict_versions",TRUE),resume=op("resume",TRUE),
    cohort=op("cohort","Validation"),background_n=op("background_n",100L),seed=op("seed",123L),
    query_batch=op("query_batch",512L),reload_tolerance=op("reload_tolerance",1e-5),
    batch_tolerance=op("batch_tolerance",1e-5),additivity_tolerance=1e-8,
    dpi=op("dpi",600L),waterfall_row=op("waterfall_row",19L),rows=op("rows",NULL),
    heatmap_order=op("heatmap_order","prediction"),color_clip=op("color_clip",.98),
    font=op("font","sans"),background=op("background","auto"),show=op("show",interactive()))
  for(nm in c("background_n","seed","query_batch","dpi","waterfall_row")) {
    z<-cfg[[nm]]
    if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<1||z>=.Machine$integer.max||z!=as.integer(z))
      stop(nm,"须为正整数。")
    cfg[[nm]]<-as.integer(z)
  }
  if(cfg$background_n>196L||cfg$dpi<72L)stop("background_n<=196，dpi>=72。")
  for(nm in c("reload_tolerance","batch_tolerance"))
    if(length(cfg[[nm]])!=1L||!is.finite(cfg[[nm]])||cfg[[nm]]<=0||cfg[[nm]]>1e-3)
      stop(nm,"须在(0,0.001]内。")
  if(!cfg$cohort%in%c("Validation","Prospective"))stop("cohort只能为Validation或Prospective。")
  if(!cfg$heatmap_order%in%c("prediction","cluster"))stop("heatmap_order只能为prediction或cluster。")
  if(length(cfg$color_clip)!=1L||!is.finite(cfg$color_clip)||cfg$color_clip<=0||cfg$color_clip>1)
    stop("color_clip须在(0,1]内。")
  for(nm in c("results_rds","input","model_dir","output","python","font"))
    if(length(cfg[[nm]])!=1L||!is.character(cfg[[nm]])||is.na(cfg[[nm]]))stop(nm,"须为单个字符串。")
  cfg
}

pats_packages <- function(install=TRUE,python=TRUE) {
  pk<-c("ggplot2","patchwork","jsonlite",if(python)"reticulate")
  missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)&&isTRUE(install))utils::install.packages(missing,repos="https://cloud.r-project.org")
  missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("请安装R包：",paste(missing,collapse=", "))
  if(utils::packageVersion("ggplot2")<"3.4.0")stop("需要ggplot2>=3.4.0。")
  if(python&&utils::packageVersion("reticulate")<"1.41.0")stop("需要reticulate>=1.41.0。")
}

pats_choose <- function(path, prompt, pattern) {
  if (!nzchar(path) || !file.exists(path)) {
    if (!interactive()) stop(prompt, " 请先用相应pa.tabshap.*选项指定有效路径。", call. = FALSE)
    message(prompt); path <- file.choose()
  }
  path <- normalizePath(path.expand(path), winslash = "/", mustWork = TRUE)
  if (!grepl(pattern, path, ignore.case = TRUE)) stop(prompt, call. = FALSE)
  path
}

pats_outcome <- function(x) {
  z <- tolower(trimws(as.character(x))); y <- rep(NA_integer_, length(z))
  y[z %in% c("0", "no", "false")] <- 0L; y[z %in% c("1", "yes", "true")] <- 1L
  if (anyNA(y)) stop("Result须为无缺失0/1或No/Yes。", call. = FALSE)
  y
}

pats_numeric <- function(d, features) {
  if (!all(features %in% names(d))) stop("缺少模型变量：", paste(setdiff(features, names(d)), collapse = ", "))
  out <- d[, features, drop = FALSE]
  for (nm in features) {
    old <- out[[nm]]; z <- suppressWarnings(as.numeric(as.character(old)))
    if (any(!is.na(old) & nzchar(trimws(as.character(old))) & is.na(z)) || any(is.infinite(z)))
      stop("变量", nm, "含非数值或Inf。", call. = FALSE)
    out[[nm]] <- z
  }
  out
}

# 以下两函数逐项对应主脚本pa17_fit_prep / pa17_bake；本研究7列均为数值激素。
pats_fit_prep <- function(x, template) {
  d <- pats_numeric(x, template$features)
  labs <- setdiff(template$features, c("AGE", "Gender", "BMI", "SBP", "DBP"))
  if (isTRUE(template$log_labs)) {
    if (any(as.matrix(d[, labs, drop = FALSE]) <= 0, na.rm = TRUE)) stop("激素存在<=0值，不能直接取自然对数。")
    d[labs] <- lapply(d[labs], log)
  }
  fill <- vapply(d, function(z) median(z, na.rm = TRUE), numeric(1))
  if (any(!is.finite(fill))) stop("训练数据存在整列缺失。")
  for (nm in names(d)) d[[nm]][is.na(d[[nm]])] <- fill[nm]
  mu <- vapply(d, mean, numeric(1)); sdv <- vapply(d, sd, numeric(1))
  sdv[!is.finite(sdv) | sdv < 1e-12] <- 1
  list(features = template$features, log_labs = template$log_labs, log_columns = labs,
    median = fill, mean = mu, sd = sdv, scale_models = template$scale_models)
}

pats_bake <- function(prep, x) {
  d <- pats_numeric(x, prep$features)
  if (isTRUE(prep$log_labs)) {
    if (any(as.matrix(d[, prep$log_columns, drop = FALSE]) <= 0, na.rm = TRUE)) stop("激素存在<=0值。")
    d[prep$log_columns] <- lapply(d[prep$log_columns], log)
  }
  for (nm in names(d)) d[[nm]][is.na(d[[nm]])] <- prep$median[nm]
  if ("TabPFN" %in% prep$scale_models)
    for (nm in names(d)) d[[nm]] <- (d[[nm]] - prep$mean[nm]) / prep$sd[nm]
  out <- as.matrix(d); storage.mode(out) <- "double"
  if (any(!is.finite(out))) stop("预处理后含非有限数值。")
  out
}

pats_hash <- function(x) {
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f)); saveRDS(x, f, version = 3)
  unname(tools::md5sum(f))
}
pats_atomic <- function(x, path) {
  f <- paste0(path, ".tmp"); saveRDS(x, f, version = 3)
  if (file.exists(path)) unlink(path)
  if (!file.rename(f, path)) stop("无法保存：", path)
}
pats_json <- function(x) {
  if (is.character(x) && length(x) == 1L && nzchar(x)) jsonlite::fromJSON(x) else x
}

pats_prepare <- function(result = NULL, cfg = pats_config()) {
  pats_packages(cfg$install_r)
  result_path <- ""
  if (is.null(result) && nzchar(cfg$results_rds)) {
    result_path <- pats_choose(cfg$results_rds, "请选择PA17/PA18主分析完整结果RDS。", "\\.rds$")
    result <- readRDS(result_path)
  }
  if (is.null(result) && exists("PA17_RESULTS", envir = .GlobalEnv, inherits = FALSE))
    result <- get("PA17_RESULTS", envir = .GlobalEnv)
  if (is.null(result)) {
    result_path <- pats_choose("", "请选择PA17/PA18主分析完整结果RDS（不是单个TabPFN_bundle，也不是R脚本）。", "\\.rds$")
    result <- readRDS(result_path)
  }
  needed <- c("config", "features", "split", "predictions", "model_dir", "fingerprint")
  if (!is.list(result) || !all(needed %in% names(result))) stop("不是匹配的PA17/PA18主分析完整结果对象。")
  if (!identical(result$config$tabpfn_version, "V2") || !identical(result$config$tabpfn_package_version, "9.1.0"))
    stop("本脚本要求原主分析为TabPFN V2 / tabpfn9.1.0。")
  features <- as.character(result$features)
  if (length(features) != 7L || anyDuplicated(features) || !setequal(features, PATS_FEATURES))
    stop("原最终模型不是本次指定的7变量；不能把其他模型当作该模型验证。")
  model_dir <- cfg$model_dir
  candidates <- c(result$model_dir, file.path(result$output_dir, "models"),
    if (nzchar(result_path)) c(
      file.path(dirname(result_path), "02_17Models_CV5x20_ABscore", "models"),
      file.path(dirname(result_path), "02_18Models_CV5x20_ABscore", "models")))
  if (!nzchar(model_dir)) {
    ok <- candidates[file.exists(file.path(candidates, "TabPFN_bundle.rds"))]
    if (length(ok)) model_dir <- ok[1L]
  }
  if (!file.exists(file.path(model_dir, "TabPFN_bundle.rds"))) {
    bundle_path <- pats_choose("", "请选择原冻结模型TabPFN_bundle.rds。", "TabPFN_bundle\\.rds$")
    model_dir <- dirname(bundle_path)
  }
  model_dir <- normalizePath(model_dir, winslash = "/", mustWork = TRUE)
  bundle_path <- file.path(model_dir, "TabPFN_bundle.rds"); bundle <- readRDS(bundle_path)
  meta <- bundle$metadata; prep <- bundle$prep
  if (!identical(bundle$fit$model, "TabPFN") || !identical(meta$tabpfn_model_version, "V2") ||
      !identical(meta$tabpfn_package_version, "9.1.0") || !identical(meta$fingerprint, result$fingerprint))
    stop("TabPFN bundle的模型版本或主分析指纹不匹配。")
  if (!identical(as.character(meta$features), features) || !identical(as.character(prep$features), features))
    stop("bundle的7变量顺序与原结果不一致。")
  if (!all(c("features", "log_labs", "log_columns", "median", "mean", "sd", "scale_models") %in% names(prep)))
    stop("原冻结预处理记录不完整。")
  hp <- bundle$fit$hp
  if (!is.list(hp) || !identical(names(hp), "n_estimators") || length(hp$n_estimators) != 1L ||
      !is.finite(hp$n_estimators) || hp$n_estimators < 1 || hp$n_estimators != as.integer(hp$n_estimators))
    stop("无法核对主分析TabPFN的n_estimators；不会自行指定新超参数。")
  native <- file.path(model_dir, bundle$native_file)
  if (length(native) != 1L || !file.exists(native)) stop("缺少TabPFN原生冻结文件：", native)
  path <- cfg$input
  if (!nzchar(path)) path <- result$config$input_csv
  path <- pats_choose(path, "请选择主分析使用的280例原始CSV。", "\\.csv$")
  dat <- NULL
  for (enc in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    d <- tryCatch(suppressWarnings(utils::read.csv(path, check.names = FALSE,
      stringsAsFactors = FALSE, fileEncoding = enc)), error = function(e) NULL)
    if (!is.null(d)) names(d) <- sub("^\ufeff", "", names(d))
    if (!is.null(d) && all(c("Result", features) %in% names(d))) { dat <- d; break }
  }
  if (is.null(dat) || nrow(dat) != 280L || anyDuplicated(names(dat))) stop("CSV须为含Result/指定7变量的原始280例数据。")
  y <- pats_outcome(dat$Result); x <- pats_numeric(dat, features)
  sp <- result$split; indices <- c(sp$train, sp$test)
  if (length(sp$train) != 196L || length(sp$test) != 84L || anyNA(indices) ||
      any(indices != as.integer(indices)) || anyDuplicated(indices) ||
      !identical(sort(as.integer(indices)), seq_len(280L)) ||
      !identical(as.integer(meta$training_rows), as.integer(sp$train))) stop("196/84患者行号或原训练顺序不一致。")
  if (length(unique(y[sp$train])) != 2L || length(unique(y[sp$test])) != 2L) stop("两组均须含两种结局。")
  input_md5 <- unname(tools::md5sum(path)); split_file <- file.path(dirname(model_dir), "Split_seed52_196_84.csv")
  if (file.exists(split_file)) {
    saved <- utils::read.csv(split_file, stringsAsFactors = FALSE)
    if ("Source_MD5" %in% names(saved) && !all(!is.na(saved$Source_MD5) & saved$Source_MD5 == input_md5))
      stop("原始CSV的MD5与主分析不一致，请核对文件，不能用改动后的数据验证旧冻结模型。")
  }
  xtr <- x[sp$train, , drop = FALSE]; xte <- x[sp$test, , drop = FALSE]
  recomputed <- pats_fit_prep(xtr, prep)
  for (nm in c("log_columns", "median", "mean", "sd", "scale_models"))
    if (!isTRUE(all.equal(recomputed[[nm]], prep[[nm]], tolerance = 1e-12)))
      stop("原训练数据重算预处理与冻结记录不一致：", nm, "。请核对CSV和患者顺序。")
  expected <- result$predictions[result$predictions$Set == "Validation" & result$predictions$Model == "TabPFN", , drop = FALSE]
  if (nrow(expected) != 84L || anyDuplicated(expected$SourceRow) || !setequal(expected$SourceRow, sp$test))
    stop("缺少可核对的84例TabPFN冻结预测记录。")
  expected <- expected[match(sp$test, expected$SourceRow), , drop = FALSE]
  if (!identical(as.integer(expected$Actual), y[sp$test])) stop("原验证结局与CSV患者行不一致。")
  if (is.null(cfg$device)) cfg$device <- result$config$tabpfn_device
  if (is.null(cfg$threads)) cfg$threads <- result$config$threads
  if (!is.character(cfg$device) || length(cfg$device) != 1L || is.na(cfg$device)) stop("device须为单个字符串。")
  if (length(cfg$threads) != 1L || !is.numeric(cfg$threads) || !is.finite(cfg$threads) ||
      cfg$threads < 1 || cfg$threads != as.integer(cfg$threads)) stop("threads须为正整数。")
  cfg$threads <- as.integer(cfg$threads)
  if (!nzchar(cfg$output)) cfg$output <- file.path(dirname(model_dir), "SHAP_TabPFN_V2_Top7")
  cfg$output <- path.expand(cfg$output)
  py_record <- pats_json(meta$Python)
  if (!nzchar(cfg$python)) {
    p <- py_record$python_executable
    if (is.character(p) && length(p) == 1L && file.exists(p)) cfg$python <- p
    else cfg$python <- tryCatch(reticulate::virtualenv_python(result$config$python_env), error = function(e) "")
  }
  if (!nzchar(cfg$python) || !file.exists(cfg$python)) stop("找不到原Python环境，请设置options(pa.tabshap.python='/原环境/bin/python')。")
  # 不解析Python可执行文件软链接，否则可能脱离原虚拟环境。
  cfg$python <- path.expand(cfg$python)
  message("固定TabPFN V2 / tabpfn9.1.0；n_estimators=", hp$n_estimators,
    "；训练196例（No=", sum(y[sp$train] == 0L), "，Yes=", sum(y[sp$train] == 1L), "）；验证84例。")
  list(config = cfg, features = features, prep = prep, hp = hp, bundle = bundle,
    model_dir = model_dir, bundle_path = bundle_path, native = native, input_csv = path,
    input_md5 = input_md5, train_rows = as.integer(sp$train), test_rows = as.integer(sp$test),
    x_train = xtr, y_train = y[sp$train], x_test = xte, y_test = y[sp$test],
    expected_test = as.numeric(expected$Probability), python_record = py_record,
    parent_fingerprint = result$fingerprint, result_path = result_path, parent = result)
}

PATS_PYTHON <- r"---(
import os, sys, json, gc, hashlib, uuid
import importlib.metadata as md
import numpy as np
_pa_ts_models = {}
_pa_ts_hashes = {}
_pa_ts_locked_path = None
_pa_ts_locked_hash = None

def pa_ts_check(threads=1):
    import tabpfn
    import torch
    from tabpfn import TabPFNClassifier
    from tabpfn.constants import ModelVersion
    if md.version('tabpfn') != '9.1.0' or getattr(tabpfn, '__version__', '') != '9.1.0':
        raise RuntimeError('This analysis requires both installed and loaded tabpfn==9.1.0; use the original PA17 environment or a fresh background R session.')
    if not hasattr(TabPFNClassifier, 'create_default_for_version') or not hasattr(ModelVersion, 'V2'):
        raise RuntimeError('Explicit TabPFN V2 factory is unavailable.')
    torch.set_num_threads(int(threads))
    return json.dumps(dict(python_executable=sys.executable, python_version=sys.version.split()[0],
        **{k: md.version(k) for k in ['tabpfn', 'torch', 'scikit-learn', 'numpy', 'pandas', 'scipy']}))

def pa_ts_info(clf):
    from tabpfn.model_loading import ModelSource
    path = getattr(clf, 'model_path', None)
    expected = ModelSource.get_classifier_v2().default_filename
    if not isinstance(path, (str, os.PathLike)) or os.path.basename(os.fspath(path)) != expected:
        raise RuntimeError('Expected explicitly selected standard V2 checkpoint: ' + expected)
    configs = getattr(clf, 'configs_', None)
    if not configs or any(type(c).__name__ != 'TabPFNV2Config' for c in configs):
        raise RuntimeError('Fitted foundation architecture is not TabPFN V2.')
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise RuntimeError('Cannot hash the original V2 checkpoint: ' + path)
    st = os.stat(path)
    key = (os.path.abspath(path), st.st_size, st.st_mtime_ns)
    digest = _pa_ts_hashes.get(key)
    if digest is None:
        h = hashlib.sha256()
        with open(path, 'rb') as stream:
            for block in iter(lambda: stream.read(1048576), b''): h.update(block)
        digest = h.hexdigest()
        _pa_ts_hashes[key] = digest
    return dict(model_version='V2', package_version=md.version('tabpfn'), path=path,
        sha256=digest, n_estimators=int(clf.n_estimators),
        architecture=[type(c).__name__ for c in configs])

def pa_ts_load(path, device, expected_hash):
    global _pa_ts_locked_path, _pa_ts_locked_hash
    from tabpfn.model_loading import load_fitted_tabpfn_model
    clf = load_fitted_tabpfn_model(path, device=device)
    info = pa_ts_info(clf)
    if info['sha256'] != expected_hash:
        raise RuntimeError('Frozen V2 checkpoint SHA-256 differs from the original run.')
    _pa_ts_locked_path, _pa_ts_locked_hash = info['path'], info['sha256']
    key = str(uuid.uuid4()); _pa_ts_models[key] = clf
    return json.dumps(dict(key=key, info=info))

def pa_ts_predict(key, x):
    from threadpoolctl import threadpool_limits
    clf = _pa_ts_models[key]
    hit = np.where(np.asarray(clf.classes_) == 1)[0]
    if len(hit) != 1: raise RuntimeError('Positive class 1 is missing or ambiguous.')
    with threadpool_limits(limits=1):
        p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64))[:, hit[0]], dtype=float)
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid TabPFN probability.')
    return np.clip(p, 0, 1)

def pa_ts_drop(key):
    _pa_ts_models.pop(key, None); gc.collect()
    if 'torch' in sys.modules:
        import torch
        if torch.cuda.is_available(): torch.cuda.empty_cache()
)---"

pats_python_api <- function(ctx) {
  cfg <- ctx$config
  Sys.setenv(TABPFN_DISABLE_TELEMETRY = "1", TABPFN_NO_BROWSER = "1")
  if (!reticulate::py_available(initialize = FALSE)) {
    Sys.setenv(RETICULATE_PYTHON = cfg$python)
    reticulate::use_python(cfg$python, required = TRUE)
  }
  reticulate::py_run_string(PATS_PYTHON)
  versions <- jsonlite::fromJSON(reticulate::py$pa_ts_check(cfg$threads))
  core <- intersect(c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy", "python_version"), names(ctx$python_record))
  mismatch <- core[!vapply(core, function(nm) identical(as.character(versions[[nm]]),
                                                     as.character(ctx$python_record[[nm]])), logical(1))]
  if (length(mismatch) && isTRUE(cfg$strict_versions))
    stop("当前Python核心版本与冻结记录不一致：", paste(mismatch, collapse = ", "),
      "。请使用原冻结模型环境；或明确设置pa.tabshap.strict_versions=FALSE并报告该差异。")
  list(versions = versions, version_mismatches = mismatch,
    load = function(path, hash) jsonlite::fromJSON(reticulate::py$pa_ts_load(path, cfg$device, hash)),
    predict = function(key, x) as.numeric(reticulate::py$pa_ts_predict(key, x)),
    drop = function(key) invisible(reticulate::py$pa_ts_drop(key)))
}

# ---- 数据/冻结模型准备：不重新拟合模型 ----------------------------------------
pats_extend_context <- function(ctx) {
  cfg<-ctx$config;r<-ctx$parent;f<-ctx$features
  if(cfg$cohort=="Validation") {
    x<-ctx$x_test;y<-ctx$y_test;ids<-ctx$test_rows;expected<-ctx$expected_test
  } else {
    d<-r$prospective_raw
    if(is.null(d)||nrow(d)!=58L||!"Result"%in%names(d))stop("主分析完整结果缺少58例前瞻性原始数据。")
    x<-pats_numeric(d,f);y<-pats_outcome(d$Result);ids<-seq_len(58L)
    e<-r$predictions[r$predictions$Set=="Prospective"&r$predictions$Model=="TabPFN",,drop=FALSE]
    if(nrow(e)!=58L||anyDuplicated(e$SourceRow)||!setequal(e$SourceRow,ids))stop("缺少58例冻结预测核对记录。")
    e<-e[match(ids,e$SourceRow),,drop=FALSE]
    if(!identical(as.integer(e$Actual),y))stop("前瞻性患者结局顺序与主分析不符。")
    expected<-as.numeric(e$Probability)
  }
  n<-nrow(x);rows<-cfg$rows
  if(is.null(rows))rows<-seq_len(n)
  if(!is.numeric(rows)||!length(rows)||anyNA(rows)||any(rows!=as.integer(rows))||
    anyDuplicated(rows)||any(rows<1L|rows>n))stop("pa.tabshap.rows须为组内不重复合法行号。")
  rows<-as.integer(rows)
  cfg$rows<-rows
  if(identical(basename(cfg$output),"SHAP_TabPFN_V2_Top7"))
    cfg$output<-paste0(cfg$output,"_",cfg$cohort,if(length(rows)!=n)"_Preview"else"")
  ctx$config<-cfg;ctx$x_explain<-x[rows,,drop=FALSE];ctx$y_explain<-y[rows]
  ctx$cohort_rows<-rows;ctx$source_rows<-as.integer(ids[rows]);ctx$expected_explain<-expected[rows]
  ctx$x_cohort<-x;ctx$expected_cohort<-expected
  # 图示回到原始浓度单位；缺失值使用原模型训练期填补值，另导出位置表。
  display<-ctx$x_explain;missing<-is.na(as.matrix(display))
  for(nm in f) {
    fill<-ctx$prep$median[nm]
    if(isTRUE(ctx$prep$log_labs)&&nm%in%ctx$prep$log_columns)fill<-exp(fill)
    display[[nm]][is.na(display[[nm]])]<-fill
  }
  ctx$display<-display;ctx$display_imputed<-missing
  ctx$X<-pats_bake(ctx$prep,ctx$x_explain)
  ctx$X_train<-pats_bake(ctx$prep,ctx$x_train)
  ctx$X_test<-pats_bake(ctx$prep,ctx$x_test)
  ctx$X_cohort<-pats_bake(ctx$prep,ctx$x_cohort)
  ctx$parent<-NULL # 后台传递不保存17模型的其余大对象
  ctx
}

pats_prob <- function(p,n) {
  p<-as.numeric(p)
  if(length(p)!=n||any(!is.finite(p))||any(p < -1e-7|p > 1+1e-7))stop("冻结预测概率长度/数值非法。")
  pmax(0,pmin(1,p))
}

pats_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")

pats_plot_option <- function(name,default,lower=0,upper=100) {
  value <- getOption(paste0("pa.tabshap.",name),default)
  if(!is.numeric(value)||length(value)!=1L||!is.finite(value)||value<=lower||value>upper)
    stop("绘图选项",name,"须为(",lower,", ",upper,"]内的一个数值。")
  value
}

pats_theme <- function(cfg,base=11) ggplot2::theme_bw(base_size=base,base_family=cfg$font)+
  ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),panel.grid.major=ggplot2::element_line(color="grey93",linewidth=.25),
    axis.title=ggplot2::element_text(face="bold",size=pats_plot_option("axis_title_size",14),color="black"),
    axis.text=ggplot2::element_text(size=10,color="black"),legend.title=ggplot2::element_text(face="bold",size=10),
    legend.text=ggplot2::element_text(size=9),plot.title=ggplot2::element_text(face="bold",size=12),
    plot.margin=ggplot2::margin(5,6,5,5),plot.background=ggplot2::element_rect(fill="white",color=NA))

pats_save_plot <- function(p,name,cfg,width=7,height=5) {
  out<-file.path(cfg$output,"figures");dir.create(out,showWarnings=FALSE)
  for(ext in c("pdf","png")) {
    path<-file.path(out,paste0(name,".",ext));temp<-tempfile("plot_",tmpdir=out,fileext=paste0(".",ext))
    tryCatch({
      if(ext=="pdf")ggplot2::ggsave(temp,p,width=width,height=height,units="in",bg="white",
        device=if(capabilities("cairo"))grDevices::cairo_pdf else grDevices::pdf,limitsize=FALSE)
      else ggplot2::ggsave(temp,p,width=width,height=height,units="in",dpi=cfg$dpi,bg="white",device="png",limitsize=FALSE)
      if(!file.exists(temp)||file.info(temp)$size<100L)stop("绘图设备未生成有效文件。")
      if(file.exists(path))unlink(path)
      if(!file.rename(temp,path))stop("图片文件保存失败：",path)
    },finally=if(file.exists(temp))unlink(temp))
  }
  invisible(p)
}

pats_adaptive_waterfall_data <- function(a,row) {
  f <- a$features;s <- a$S[row,f]
  if(any(!is.finite(s))||!is.finite(a$baseline)||!is.finite(a$probability[row]))
    stop("个体瀑布图数据含非有限数值。")
  # 从下向上依次加入小贡献；绝对贡献最大的变量位于顶部，与参考图一致。
  ord <- order(abs(s),seq_along(s));f <- f[ord];s <- s[ord];p <- length(s)
  cumulative <- c(a$baseline,a$baseline+cumsum(s))
  if(abs(tail(cumulative,1)-a$probability[row])>1e-5)
    stop("个体SHAP加和与冻结预测不一致；不会改动数值来匹配图片。")
  d <- data.frame(Feature=f,Value=vapply(f,function(nm)a$display[[nm]][row],numeric(1)),
    SHAP=unname(s),Start=head(cumulative,-1),End=tail(cumulative,-1),Y=seq_len(p))
  d$Direction <- ifelse(d$SHAP>=0,"Increase","Decrease")
  d$Label <- paste0(unname(a$labels[f]),"=",trimws(formatC(d$Value,format="fg",digits=4)))
  d$Text <- vapply(d$SHAP,function(v)if(v==0)"0"else sprintf("%+.3g",v),character(1))
  rr <- range(cumulative,a$probability[row]);span <- diff(rr)
  if(span<1e-6)span <- .04
  # 范围包括基线、所有中间累计值和最终预测；不再固定从0.4开始。
  limits <- c(rr[1]-.16*span,rr[2]+.18*span)
  ticks <- pretty(limits,n=5);ticks <- ticks[ticks>=limits[1]&ticks<=limits[2]]
  if(length(ticks)<2L)ticks <- seq(limits[1],limits[2],length.out=4L)
  # 短箭头的数字移到条外，避免白字超出紫色箭头后看不见负号。
  d$Small <- abs(d$SHAP)<.16*span
  d$TextX <- ifelse(d$Small,d$End+ifelse(d$SHAP>=0,1,-1)*.018*span,(d$Start+d$End)/2)
  d$TextHjust <- ifelse(d$Small,ifelse(d$SHAP>=0,0,1),.5)
  # 生成五边形：尖端严格位于实际累计End，不拉长极小贡献。
  polygons <- do.call(rbind,lapply(seq_len(p),function(i) {
    direction <- if(d$SHAP[i]>=0)1 else -1
    tip <- min(abs(d$SHAP[i])*.35,.018*span)
    data.frame(Step=i,Direction=d$Direction[i],
      X=c(d$Start[i],d$End[i]-direction*tip,d$End[i],d$End[i]-direction*tip,d$Start[i]),
      Y=d$Y[i]+c(-.32,-.32,0,.32,.32))
  }))
  totals <- data.frame(Y=c(0,p+1L),Value=c(a$baseline,a$probability[row]),
    Label=c("Baseline","Prediction"))
  list(steps=d,polygons=polygons,totals=totals,cumulative=cumulative,
    xlim=limits,breaks=ticks,ylim=c(-.65,p+1.65),span=span)
}

pats_both_seed <- function(seed, expr) {
  kind <- RNGkind(); had <- exists(".Random.seed", .GlobalEnv, inherits=FALSE)
  old <- if(had)get(".Random.seed", .GlobalEnv)else NULL
  on.exit({do.call(RNGkind,as.list(kind));if(had)assign(".Random.seed",old,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(as.integer(seed));force(expr)
}

# ---- 以上为AK脚本原函数；以下为本脚本新增 --------------------------------------

# 在已载入的冻结模型旁边，用bootstrap样本重新"拟合"（TabPFN只更新上下文和内部预处理）。
# 同一V2权重文件、同一超参数；冻结对象本身不被改动。
PAPROS_PYTHON <- r"---(
import gc
import numpy as np

def pa_pros_refit_predict(key, xtr, ytr, xev, device=None):
    from threadpoolctl import threadpool_limits
    base = _pa_ts_models[key]
    xtr = np.asarray(xtr, dtype=np.float64)
    ytr = np.asarray(ytr).astype(np.int64).ravel()
    xev = np.asarray(xev, dtype=np.float64)
    if xtr.ndim != 2 or xev.ndim != 2 or xtr.shape[0] != ytr.shape[0] or xtr.shape[1] != xev.shape[1]:
        raise RuntimeError('Bootstrap matrices have inconsistent shapes.')
    if sorted(set(ytr.tolist())) != [0, 1]:
        raise RuntimeError('Each bootstrap context must contain both outcomes.')
    try:
        from sklearn.base import clone
        clf = clone(base)
    except Exception:
        clf = type(base)(**base.get_params(deep=False))
    if _pa_ts_locked_path:
        try:
            clf.set_params(model_path=_pa_ts_locked_path)
        except Exception:
            pass
    if device:
        try:
            clf.set_params(device=device)
        except Exception:
            pass
    with threadpool_limits(limits=1):
        clf.fit(xtr, ytr)
        info = pa_ts_info(clf)
        if info['sha256'] != _pa_ts_locked_hash:
            raise RuntimeError('Bootstrap refit did not use the locked V2 checkpoint.')
        if int(info['n_estimators']) != int(base.n_estimators):
            raise RuntimeError('Bootstrap refit changed n_estimators.')
        hit = np.where(np.asarray(clf.classes_) == 1)[0]
        if len(hit) != 1:
            raise RuntimeError('Positive class 1 is missing or ambiguous.')
        p = np.asarray(clf.predict_proba(xev)[:, hit[0]], dtype=float)
    del clf
    gc.collect()
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid TabPFN probability.')
    return np.clip(p, 0, 1)
)---"

papros_new_dir <- function(parent,stem="Prospective58_FigureC_EH") {
  parent<-path.expand(parent);dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(parent))stop("无法创建输出父文件夹：",parent)
  base<-file.path(normalizePath(parent,winslash="/",mustWork=TRUE),
    paste0(stem,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  out<-base;i<-1L
  while(file.exists(out)){i<-i+1L;out<-sprintf("%s_%02d",base,i)}
  if(!dir.create(out))stop("无法创建输出文件夹：",out)
  normalizePath(out,winslash="/",mustWork=TRUE)
}
# 结果固定写入“全新分析_1009”；每次新建带时间戳的子文件夹，旧pa.pros.output_parent不改变父目录。
papros_parent <- function(o)PAPROS_DEFAULT_PARENT

papros_latest_boot <- function(o) {
  root<-papros_parent(o);if(!dir.exists(root))return("")
  dirs<-list.files(root,pattern="^Prospective58_FigureC_EH_[0-9]{8}_[0-9]{6}",full.names=TRUE)
  f<-file.path(sort(dirs,decreasing=TRUE),"Prospective58_Bootstrap_Predictions.rds");f<-f[file.exists(f)]
  if(length(f))f[1]else""
}

papros_mode <- function(o) {
  if(!identical(o$mode,"auto"))return(o$mode)
  if(nzchar(o$boot_rds))return("replot")
  if(nzchar(o$resume_dir))return("compute")
  if(!interactive())return("compute")
  k<-utils::menu(c("计算Bootstrap并出图（RStudio内优先后台运行）",
    "读取已有Bootstrap结果，仅重绘（不需Python）"),
    title="单文件：前瞻58例C图和E-H图")
  if(k==0L)stop("已取消。",call.=FALSE)
  c("compute","replot")[k]
}

papros_threshold <- function(r) {
  th<-r$thresholds
  if(!is.data.frame(th)||!all(c("Model","Youden_Threshold")%in%names(th)))
    stop("主分析结果缺少训练OOF Youden阈值表（thresholds）。")
  th<-th[as.character(th$Model)=="TabPFN",,drop=FALSE]
  if(nrow(th)!=1L)stop("TabPFN训练OOF Youden阈值须恰好一行。")
  v<-suppressWarnings(as.numeric(as.character(th$Youden_Threshold)))
  if(length(v)!=1L||!is.finite(v)||v<=0||v>=1)stop("训练OOF Youden阈值无效。")
  rownames(th)<-NULL
  list(value=v,row=th)
}

papros_training_oof <- function(r,base) {
  p<-r$predictions
  if(!is.data.frame(p)||!all(c("Set","Model","SourceRow","Actual","Probability")%in%names(p)))
    stop("主分析预测表缺少Set/Model/SourceRow/Actual/Probability。")
  p<-p[as.character(p$Set)=="Training"&as.character(p$Model)=="TabPFN",,drop=FALSE]
  sr<-suppressWarnings(as.integer(as.character(p$SourceRow)))
  if(nrow(p)!=196L||anyNA(sr)||anyDuplicated(sr)||!setequal(sr,base$train_rows))
    stop("缺少196例TabPFN训练OOF预测（Set=='Training'）。")
  p<-p[match(base$train_rows,sr),,drop=FALSE]
  y<-pats_outcome(p$Actual)
  if(!identical(as.integer(y),as.integer(base$y_train)))stop("训练OOF结局与原CSV患者顺序不一致。")
  prob<-pats_prob(suppressWarnings(as.numeric(as.character(p$Probability))),196L)
  data.frame(CohortRow=seq_len(196L),SourceRow=as.integer(base$train_rows),Actual=as.integer(y),Probability=prob)
}

papros_read_shap <- function(path) {
  path<-pats_choose(path,paste0("请选择前瞻性SHAP结果：TabPFN_SHAP_Both_Cohorts_Results.rds",
    "（或02_Prospective58/TabPFN_SHAP_Results.rds）。"),"\\.rds$")
  message("前瞻性SHAP结果：",path)
  z<-readRDS(path)
  a<-if(is.list(z)&&is.list(z$Prospective))z$Prospective else z
  need<-c("S","probability","baseline","display","cohort_rows","source_rows","features","y")
  if(!is.list(a)||!all(need%in%names(a)))stop("所选RDS不是本研究SHAP结果；缺少：",
    paste(setdiff(need,names(a)),collapse=", "))
  cohort<-a[["cohort"]] # 用[[精确取名，避免$部分匹配到cohort_rows
  if(!is.null(cohort)&&!identical(as.character(cohort),"Prospective"))
    stop("所选SHAP结果属于",paste(cohort,collapse=","),"组，不是前瞻性58例。请选双队列结果或02_Prospective58中的结果。")
  f<-as.character(a$features)
  if(length(f)!=7L||anyDuplicated(f)||!setequal(f,PATS_FEATURES))stop("SHAP结果不是本研究7变量模型。")
  S<-as.matrix(a$S);storage.mode(S)<-"double"
  if(is.null(colnames(S)))colnames(S)<-f
  if(!all(f%in%colnames(S)))stop("SHAP矩阵列名与变量不一致。")
  S<-S[,f,drop=FALSE]
  lab<-a$labels
  if(is.list(lab))lab<-unlist(lab)
  if(!is.null(lab)&&is.null(names(lab))&&length(lab)==length(f))names(lab)<-f
  if(is.null(lab)||!all(f%in%names(lab)))lab<-PATS_LABELS[f]
  disp<-as.data.frame(a$display)
  if(!all(f%in%names(disp)))stop("SHAP结果缺少原始浓度显示值。")
  n<-nrow(S)
  out<-list(S=S,probability=as.numeric(a$probability),baseline=as.numeric(a$baseline)[1],
    display=disp,cohort_rows=as.integer(a$cohort_rows),source_rows=as.integer(a$source_rows),
    features=f,labels=lab[f],y=as.integer(a$y),cohort="Prospective",background=a[["background"]],
    file=normalizePath(path,winslash="/",mustWork=TRUE))
  if(length(out$probability)!=n||length(out$cohort_rows)!=n||length(out$source_rows)!=n||
     length(out$y)!=n||nrow(disp)!=n)stop("SHAP结果各部分长度不一致。")
  if(any(!is.finite(S))||!is.finite(out$baseline))stop("SHAP矩阵或baseline含非有限数值。")
  add<-max(abs(out$baseline+rowSums(S)-out$probability))
  if(add>1e-5)stop("SHAP加和与预测概率不一致（最大差=",signif(add,4),"）。")
  if(n!=58L)message("注意：所选SHAP结果只含",n,"例；不在其中的病例会显示说明面板。")
  out
}

papros_check_shap <- function(a,pro) {
  m<-match(a$cohort_rows,pro$CohortRow)
  if(anyNA(m))stop("SHAP结果含前瞻58例以外的行号。")
  if(!identical(as.integer(a$source_rows),as.integer(pro$SourceRow[m])))stop("SHAP结果的SourceRow与前瞻队列不一致。")
  if(!identical(as.integer(a$y),as.integer(pro$Actual[m])))stop("SHAP结果中的结局与前瞻队列不一致。")
  d<-max(abs(a$probability-pro$Probability[m]))
  if(d>1e-5)stop("SHAP结果中的概率与冻结预测不一致（最大差=",signif(d,4),"）；请选本冻结模型的前瞻性SHAP结果。")
  invisible(d)
}

papros_check_boot <- function(b) {
  need<-c("version","B","threshold","training","validation","prospective","boot_prospective",
    "boot_validation","audit","hp","prep_info","model")
  if(!is.list(b)||!all(need%in%names(b)))stop("不是匹配的Prospective58_Bootstrap_Predictions.rds。")
  if(length(b$B)!=1L||!is.numeric(b$B)||!is.finite(b$B)||b$B<20||b$B!=round(b$B))
    stop("Bootstrap次数记录无效。")
  if(!is.list(b$model)||!identical(b$model$model_version,"V2")||
     !identical(b$model$package_version,"9.1.0"))
    stop("缓存不是本研究原TabPFN V2 / tabpfn9.1.0的结果。")
  if(length(b$model$sha256)!=1L||!is.character(b$model$sha256)||
     !grepl("^[[:xdigit:]]{64}$",b$model$sha256))stop("缓存缺少有效的模型权重SHA-256。")
  if(length(b$hp$n_estimators)!=1L||!is.finite(b$hp$n_estimators)||
     !identical(as.integer(b$hp$n_estimators),as.integer(b$model$n_estimators)))
    stop("缓存中的n_estimators不一致。")
  for(nm in c("training","validation","prospective")) {
    n<-c(training=196L,validation=84L,prospective=58L)[nm];d<-b[[nm]]
    if(!is.data.frame(d)||nrow(d)!=n||
       !all(c("CohortRow","SourceRow","Actual","Probability")%in%names(d))||
       anyNA(d$CohortRow)||anyDuplicated(d$CohortRow)||
       !identical(as.integer(d$CohortRow),seq_len(n))||anyNA(d$SourceRow)||
       anyDuplicated(d$SourceRow))stop(nm,"患者记录缺失、重复或顺序不符。")
    invisible(pats_outcome(d$Actual));invisible(pats_prob(d$Probability,n))
  }
  if(length(intersect(b$training$SourceRow,b$validation$SourceRow)))
    stop("训练与验证的开发集SourceRow重叠。")
  for(nm in c("boot_prospective","boot_validation")) {
    n<-if(nm=="boot_prospective")58L else 84L;P<-b[[nm]]
    if(!is.matrix(P)||!identical(dim(P),c(as.integer(b$B),n))||
       any(!is.finite(P))||any(P<0|P>1))stop(nm,"维度/概率无效。")
  }
  if(length(b$threshold)!=1L||!is.finite(b$threshold)||b$threshold<=0||b$threshold>=1)
    stop("缓存阈值无效。")
  f<-as.character(b$prep_info$features)
  if(length(f)!=7L||anyDuplicated(f)||!setequal(f,PATS_FEATURES))
    stop("缓存不是本研究的7种激素模型。")
  invisible(TRUE)
}

# ---- 最新1112 CSV：只更新已核对的结局标签，保留全部冻结预测 -----------------------------
papros_read_latest_csv <- function(path) {
  for(enc in c("UTF-8-BOM","GB18030","")) {
    warned<-FALSE
    d<-tryCatch(withCallingHandlers(utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
      fileEncoding=enc,na.strings=c("","NA")),warning=function(w){warned<<-TRUE;invokeRestart("muffleWarning")}),
      error=function(e)NULL)
    if(is.data.frame(d)&&ncol(d)>1L&&(!warned||!nzchar(enc)))return(d)
  }
  stop("无法读取最新前瞻CSV：",path,call.=FALSE)
}

papros_latest_csv_path <- function(o) {
  path<-o$pro_csv
  if(nzchar(path)) {
    path<-path.expand(path)
    if(!file.exists(path))stop("找不到pa.pros.pro_csv指定的文件：",path,call.=FALSE)
  } else {
    script_dir<-if(nzchar(PAPROS_SOURCE_FILE))dirname(PAPROS_SOURCE_FILE)else character()
    roots<-unique(c(PAPROS_DEFAULT_PARENT,script_dir,getwd()))
    candidates<-unique(c(file.path(roots,PAPROS_LATEST_CSV),
      file.path(roots,sub("\\.csv$","(1).csv",PAPROS_LATEST_CSV))))
    candidates<-candidates[file.exists(candidates)]
    if(length(candidates))path<-candidates[1L]else {
      if(!interactive())stop("找不到",PAPROS_LATEST_CSV,
        "；请设置options(pa.pros.pro_csv='/完整路径/Validation_B_58_最新1112.csv')。",call.=FALSE)
      message("请选择最新前瞻58例CSV：",PAPROS_LATEST_CSV)
      path<-file.choose()
    }
  }
  if(!grepl("\\.csv$",path,ignore.case=TRUE))stop("最新前瞻数据必须为CSV文件。",call.=FALSE)
  normalizePath(path,winslash="/",mustWork=TRUE)
}

papros_confirmed_outcome_change <- function(row,from,to) {
  !is.na(row)&!is.na(from)&!is.na(to)&row%in%c(39L,42L)&from==0L&to==1L
}

papros_apply_latest_outcomes <- function(boot,a,o) {
  path<-papros_latest_csv_path(o);hash<-unname(tools::md5sum(path))
  if(!is.null(o$pro_csv_md5)&&!identical(o$pro_csv_md5,hash))
    stop("最新CSV在运行前核对后发生变化，请重新启动本脚本。",call.=FALSE)
  P<-papros_read_latest_csv(path)
  if(!identical(hash,unname(tools::md5sum(path))))stop("读取期间CSV发生变化，请重新运行。",call.=FALSE)
  if(nrow(P)!=58L||anyDuplicated(names(P))||!all(c("Result",PATS_FEATURES)%in%names(P)))
    stop("最新CSV须有58个数据行、Result及全部7个模型变量，列名不能重复。",call.=FALSE)
  d<-boot$prospective;sr<-as.integer(d$SourceRow)
  if(anyNA(sr)||anyDuplicated(sr)||!setequal(sr,seq_len(58L)))
    stop("前瞻SourceRow须完整对应原始CSV的数据行1–58，不能使用概率排序后的Rank。",call.=FALSE)
  y<-pats_outcome(P$Result)[sr]
  if(any(y[match(c(39L,42L),sr)]!=1L))
    stop("39、42号Result尚未修正为1，请选择Validation_B_58_最新1112.csv。",call.=FALSE)
  if(nrow(a$S)!=58L||length(a$cohort_rows)!=58L||length(a$source_rows)!=58L||length(a$y)!=58L||
     anyNA(a$cohort_rows)||anyDuplicated(a$cohort_rows)||!setequal(a$cohort_rows,d$CohortRow)||
     anyNA(a$source_rows)||anyDuplicated(a$source_rows))
    stop("核对最新CSV需要完整覆盖前瞻58例的SHAP记录，请选择双队列或前瞻58例完整SHAP RDS。",call.=FALSE)
  m<-match(d$CohortRow,a$cohort_rows)
  if(anyNA(m)||any(as.integer(a$source_rows[m])!=sr))
    stop("SHAP的SourceRow与Bootstrap缓存不一致。",call.=FALSE)
  cached<-pats_outcome(d$Actual)
  original<-if("Actual_Original_Cache"%in%names(d))pats_outcome(d$Actual_Original_Cache)else cached
  shap_y<-if(is.null(a$y_cached))pats_outcome(a$y)else pats_outcome(a$y_cached)
  check<-function(old,label) {
    bad<-which(old!=y&!papros_confirmed_outcome_change(sr,old,y))
    if(length(bad))stop(label,"与最新CSV的Result不一致（SourceRow ",paste(sr[bad],collapse=", "),
      "）。仅允许39、42号已确认的0→1修正，请核对患者顺序及缓存。",call.=FALSE)
  }
  check(cached,"Bootstrap缓存");check(original,"原始标签记录");check(shap_y[m],"SHAP缓存")
  # 原始浓度按患者和变量逐项核对。预测变量变化时不能沿用旧模型输出。
  f<-a$features;xx<-as.matrix(pats_numeric(P[sr,,drop=FALSE],f))
  yy<-as.matrix(pats_numeric(a$display[m,,drop=FALSE],f))
  ok<-(is.na(xx)&is.na(yy))|(!is.na(xx)&!is.na(yy)&abs(xx-yy)<=1e-6)
  input_audit<-data.frame(CohortRow=rep(d$CohortRow,each=length(f)),SourceRow=rep(sr,each=length(f)),
    Feature=rep(f,times=58L),Latest_CSV_Value=as.vector(t(xx)),
    SHAP_Cached_Value=as.vector(t(yy)),Match=as.vector(t(ok)),stringsAsFactors=FALSE)
  bad<-which(!input_audit$Match)
  if(length(bad)) {
    detail<-sprintf("SourceRow %d: %s",input_audit$SourceRow[bad],input_audit$Feature[bad])
    stop("最新CSV的7个模型输入与冻结SHAP记录不一致：",paste(head(detail,12L),collapse="；"),
      "。请核对行顺序；若输入确有修改，需重新生成冻结预测、Bootstrap和SHAP。",call.=FALSE)
  }
  category<-function(yy)ifelse(d$Probability>=boot$threshold,ifelse(yy==1L,"TP","FP"),ifelse(yy==1L,"FN","TN"))
  audit<-data.frame(CohortRow=d$CohortRow,SourceRow=sr,Actual_Bootstrap_Cache=cached,
    Actual_Original_Cache=original,Actual_SHAP_Cache=shap_y[m],Actual_Latest_CSV=y,
    Probability_Frozen=d$Probability,Category_Bootstrap_Cache=category(cached),Category_Latest=category(y),
    Outcome_Updated=cached!=y|original!=y|shap_y[m]!=y,Latest_CSV=path,Latest_CSV_MD5=hash,stringsAsFactors=FALSE)
  d$Actual_Original_Cache<-original;d$Actual_Bootstrap_Cache<-cached
  d$Actual_SHAP_Cache<-shap_y[m];d$Actual<-y;d$Outcome_Updated<-audit$Outcome_Updated
  boot$prospective<-d
  # y仅是SHAP文件的结局元数据；S、baseline、display和probability均保持原值。
  a$y_cached<-shap_y;a$y<-y[match(a$cohort_rows,d$CohortRow)]
  papros_check_shap(a,boot$prospective)
  boot$outcome_revision<-list(version=PAPROS_VERSION,csv=path,csv_md5=hash,
    audit=audit,changes=audit[audit$Outcome_Updated,,drop=FALSE],model_input_audit=input_audit)
  message("最新CSV已核对：Result=1 ",sum(y==1L),"例、Result=0 ",sum(y==0L),
    "例；39、42号均为1；全部406个模型输入匹配。")
  list(boot=boot,shap=a,file=path,md5=hash)
}

papros_outcome_revision_lines <- function(res) {
  a<-res$outcome_audit
  if(!is.data.frame(a))return(character())
  ids<-a$SourceRow[a$Outcome_Updated]
  c(paste0("最新结局CSV：",res$outcome_source),paste0("CSV MD5：",res$outcome_source_md5),
    sprintf("Result=1：%d例；Result=0：%d例；39、42号均为1。",sum(a$Actual_Latest_CSV==1L),sum(a$Actual_Latest_CSV==0L)),
    paste0("与原标签或SHAP缓存不同的SourceRow：",if(length(ids))paste(ids,collapse=", ")else"无（标签已同步）"),
    "分类、分层成功率、病例选择及图中结局颜色均以最新Result为准。",
    "冻结概率、阈值、2000次Bootstrap预测矩阵及SHAP值未变；输入CSV/RDS未改写。")
}

papros_boot_index <- function(y,B) {
  n<-length(y);idx<-matrix(NA_integer_,B,n)
  for(b in seq_len(B)) {
    repeat {i<-sample.int(n,n,replace=TRUE);if(length(unique(y[i]))==2L)break}
    idx[b,]<-i
  }
  idx
}

papros_refit_function <- function(ctx,handle,o,x_eval) {
  reticulate::py_run_string(PAPROS_PYTHON)
  function(xr,yr) {
    prep<-if(isTRUE(o$refit_prep))pats_fit_prep(xr,ctx$prep)else ctx$prep
    p<-reticulate::py$pa_pros_refit_predict(handle$key,pats_bake(prep,xr),as.integer(yr),
      pats_bake(prep,x_eval),as.character(ctx$config$device))
    pats_prob(as.numeric(p),nrow(x_eval))
  }
}

papros_compute <- function(o,a,base=NULL,out=NULL) {
  cfg<-pats_config();cfg$rows<-NULL
  if(is.null(base)) {
    cfg$results_rds<-o$results_rds
    base<-pats_prepare(NULL,cfg)
  }
  r<-base$parent;cfg<-base$config
  message("主分析结果：",base$result_path)
  th<-papros_threshold(r);tr<-papros_training_oof(r,base)
  invisible(papros_tier_cuts(tr,th$value,o)) # 先确认三层切点可得，避免bootstrap后才报错
  x<-base;x$config$cohort<-"Prospective";x$config$rows<-NULL;x$config$show<-FALSE
  ctx<-pats_extend_context(x)
  if(nrow(ctx$X_cohort)!=58L)stop("前瞻队列须为58例。")
  val<-data.frame(CohortRow=seq_along(base$test_rows),SourceRow=as.integer(base$test_rows),
    Actual=as.integer(base$y_test),Probability=as.numeric(base$expected_test))
  pro<-data.frame(CohortRow=as.integer(ctx$cohort_rows),SourceRow=as.integer(ctx$source_rows),
    Actual=as.integer(ctx$y_explain),Probability=as.numeric(ctx$expected_cohort))
  papros_check_shap(a,pro) # bootstrap前先核对SHAP文件
  if(is.null(out))out<-papros_new_dir(PAPROS_DEFAULT_PARENT)
  resume_ck<-""
  if(nzchar(o$resume_dir)) {
    resume_root<-normalizePath(path.expand(o$resume_dir),winslash="/",mustWork=TRUE)
    resume_ck<-file.path(resume_root,"checkpoints")
    if(!dir.exists(resume_ck))stop("续跑目录中没有checkpoints文件夹。")
  }
  message("本次结果写入：",out)
  ck<-file.path(out,"checkpoints");dir.create(ck,showWarnings=FALSE)
  hash<-ctx$bundle$metadata$tabpfn_weight_sha256
  if(!is.character(hash)||length(hash)!=1L||!grepl("^[[:xdigit:]]{64}$",hash))stop("冻结bundle没有完整的SHA-256。")
  B<-o$B;idx<-pats_both_seed(o$seed,papros_boot_index(ctx$y_train,B))
  x_eval<-rbind(ctx$x_test,ctx$x_cohort);n_val<-nrow(ctx$x_test);n_pro<-nrow(ctx$x_cohort)
  fp<-pats_hash(list(PAPROS_BOOTSTRAP_SCHEMA,B,o$seed,o$refit_prep,idx,ctx$x_train,ctx$y_train,x_eval,
    hash,ctx$hp,ctx$prep))
  api<-pats_python_api(ctx);handle<-NULL
  on.exit(if(!is.null(handle))try(api$drop(handle$key),silent=TRUE),add=TRUE)
  handle<-api$load(ctx$native,hash);info<-handle$info
  if(!identical(as.integer(info$n_estimators),as.integer(ctx$hp$n_estimators)))stop("冻结对象n_estimators与bundle不一致。")
  rv<-pats_prob(api$predict(handle$key,ctx$X_test),n_val);rp<-pats_prob(api$predict(handle$key,ctx$X_cohort),n_pro)
  d_val<-max(abs(rv-val$Probability));d_pro<-max(abs(rp-pro$Probability))
  if(max(d_val,d_pro)>cfg$reload_tolerance)
    stop("冻结模型重载后的预测与主分析不一致（最大差=",signif(max(d_val,d_pro),4),"）。")
  refit<-papros_refit_function(ctx,handle,o,x_eval)
  message("核对：用原196例重新拟合，检查能否复现冻结预测……")
  p0<-refit(ctx$x_train,ctx$y_train)
  r_val<-max(abs(p0[seq_len(n_val)]-val$Probability));r_pro<-max(abs(p0[n_val+seq_len(n_pro)]-pro$Probability))
  audit<-data.frame(Check=c("Frozen_reload_Validation84","Frozen_reload_Prospective58",
      "Refit_original196_Validation84","Refit_original196_Prospective58"),
    MaxAbsDifference=c(d_val,d_pro,r_val,r_pro),
    Tolerance=c(cfg$reload_tolerance,cfg$reload_tolerance,o$refit_warn,o$refit_warn))
  audit$Pass<-audit$MaxAbsDifference<=audit$Tolerance
  pats_csv(audit,file.path(out,"00_Frozen_Reload_and_Refit_Audit.csv"))
  dmax<-max(r_val,r_pro)
  if(dmax>o$refit_stop)stop("用原196例重新拟合后与冻结预测最大相差",signif(dmax,4),"，超过",o$refit_stop,
    "；停止Bootstrap。请核对原Python环境、设备、checkpoint和预处理，不能靠放宽容差代替一致性核对。")
  if(dmax>o$refit_warn)warning("原196例重新拟合与冻结预测最大差=",signif(dmax,4),"（>",o$refit_warn,
    "）；已写入审计表。",call.=FALSE)
  message("重新拟合核对通过（最大差=",signif(dmax,3),"）。开始",B,"次bootstrap；每次用196例的bootstrap样本",
    "作为TabPFN上下文，预测验证84例和前瞻58例。")
  P<-matrix(NA_real_,B,nrow(x_eval));t0<-Sys.time();new<-0L
  for(b in seq_len(B)) {
    f<-file.path(ck,sprintf("bootstrap_%04d.rds",b))
    old<-if(nzchar(resume_ck))file.path(resume_ck,basename(f))else""
    available<-c(f,old);available<-available[nzchar(available)&file.exists(available)]
    if(length(available)) {
      z<-readRDS(available[1L])
      if(!identical(z$fingerprint,fp)||!identical(as.integer(z$b),b)||length(z$p)!=ncol(P)||
         any(!is.finite(z$p))||any(z$p<0|z$p>1))
        stop("检查点与本次冻结模型/B/seed/预处理不一致：",available[1L],
             "。旧v1检查点应重新计算；完整旧Bootstrap RDS仍可用于重绘。")
      P[b,]<-z$p
      if(!identical(available[1L],f))pats_atomic(z,f)
      next
    }
    i<-idx[b,]
    P[b,]<-refit(ctx$x_train[i,,drop=FALSE],ctx$y_train[i])
    pats_atomic(list(fingerprint=fp,b=b,p=P[b,]),f);new<-new+1L
    if(b%%10L==0L||b==B) {
      el<-as.numeric(difftime(Sys.time(),t0,units="mins"))
      message(sprintf("bootstrap %d/%d；本次已用%.1f分钟；预计剩余%.1f分钟",b,B,el,el/new*(B-b)))
    }
  }
  api$drop(handle$key);handle<-NULL
  boot<-list(version=PAPROS_VERSION,created=format(Sys.time(),"%Y-%m-%d %H:%M:%S"),B=B,seed=o$seed,
    refit_prep=o$refit_prep,threshold=th$value,threshold_row=th$row,training=tr,validation=val,prospective=pro,
    boot_validation=P[,seq_len(n_val),drop=FALSE],boot_prospective=P[,n_val+seq_len(n_pro),drop=FALSE],
    boot_index=idx,refit_original=p0,audit=audit,model=info,versions=api$versions,
    version_mismatches=api$version_mismatches,hp=ctx$hp,
    prep_info=list(log_labs=isTRUE(ctx$prep$log_labs),scaled="TabPFN"%in%ctx$prep$scale_models,
      features=ctx$features),fingerprint=fp,
    sources=list(result=base$result_path,bundle=base$bundle_path,input_csv=base$input_csv,
      input_md5=base$input_md5,native=ctx$native,resume_source=o$resume_dir),
    shap_file=a$file,bootstrap_schema=PAPROS_BOOTSTRAP_SCHEMA,output_dir=out)
  pats_atomic(boot,file.path(out,"Prospective58_Bootstrap_Predictions.rds"))
  message("bootstrap完成，已保存：",file.path(out,"Prospective58_Bootstrap_Predictions.rds"))
  boot
}

# ---- 第2步：个体区间、三层切点、阈值分类、病例选择 ------------------------------------
papros_wilson <- function(x,n,level=.95) {
  if(!n)return(c(NA_real_,NA_real_))
  z<-stats::qnorm(1-(1-level)/2);p<-x/n;den<-1+z^2/n
  ctr<-(p+z^2/(2*n))/den;half<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/den
  c(max(0,ctr-half),min(1,ctr+half))
}

papros_tier_cuts <- function(tr,thr,o) {
  p<-tr$Probability;y<-tr$Actual;step<-o$tier_step
  grid<-unique(round(seq(step,1-step,by=step),10))
  tab<-do.call(rbind,lapply(grid,function(g) {
    lo<-p<g;hi<-p>=g
    data.frame(Cut=g,N_Below=sum(lo),Yes_Below=sum(y[lo]==1L),No_Below=sum(y[lo]==0L),
      NPV_Below=if(any(lo))mean(y[lo]==0L)else NA_real_,
      N_AtOrAbove=sum(hi),Yes_AtOrAbove=sum(y[hi]==1L),
      PPV_AtOrAbove=if(any(hi))mean(y[hi]==1L)else NA_real_)
  }))
  tab$Low_Eligible<-tab$Cut<=thr&tab$N_Below>=o$tier_min_n&!is.na(tab$NPV_Below)&tab$NPV_Below>=o$tier_npv
  tab$High_Eligible<-tab$Cut>=thr&tab$N_AtOrAbove>=o$tier_min_n&!is.na(tab$PPV_AtOrAbove)&tab$PPV_AtOrAbove>=o$tier_ppv
  if(!is.null(o$tier_cuts)) {
    cuts<-o$tier_cuts;src<-"User-specified (options pa.pros.tier_cuts)"
  } else {
    if(!any(tab$Low_Eligible)||!any(tab$High_Eligible))stop("训练OOF中找不到满足条件的三层切点（低层NPV≥",
      o$tier_npv,"且≥",o$tier_min_n,"例；高层PPV≥",o$tier_ppv,"且≥",o$tier_min_n,"例）。",
      "可放宽options(pa.pros.tier_npv=0.80,pa.pros.tier_ppv=0.80)或pa.pros.tier_min_n，",
      "或直接指定options(pa.pros.tier_cuts=c(0.25,0.70))。",call.=FALSE)
    cuts<-c(max(tab$Cut[tab$Low_Eligible]),min(tab$Cut[tab$High_Eligible]))
    src<-"Derived from training out-of-fold predictions"
  }
  if(length(cuts)!=2L||any(!is.finite(cuts))||cuts[1]>=cuts[2])
    stop("低/中与中/高切点没有形成两个递增界限，请核对训练OOF分层规则。")
  if(cuts[1]>thr||cuts[2]<thr)warning("三层切点未包住锁定阈值",signif(thr,4),"。",call.=FALSE)
  tab$Selected<-ifelse(abs(tab$Cut-cuts[1])<1e-9,"Low/Intermediate cut",
    ifelse(abs(tab$Cut-cuts[2])<1e-9,"Intermediate/High cut",""))
  rule<-sprintf(paste0("Low/intermediate cut: largest grid value <= threshold with NPV >= %.2f and >= %d patients below; ",
    "intermediate/high cut: smallest grid value >= threshold with PPV >= %.2f and >= %d patients at or above; grid step %s."),
    o$tier_npv,o$tier_min_n,o$tier_ppv,o$tier_min_n,format(step))
  list(cuts=cuts,table=tab,source=src,rule=rule,derived=is.null(o$tier_cuts))
}

papros_tier_of <- function(p,cuts) factor(ifelse(p<cuts[1],"Low",ifelse(p>=cuts[2],"High","Intermediate")),
  levels=c("Low","Intermediate","High"))
papros_tier_labels <- function(cuts) {
  z<-if(all(abs(cuts*100-round(cuts*100))<1e-8))sprintf("%.2f",cuts)else sprintf("%.3f",cuts)
  c(Low=paste0("<",z[1]),Intermediate=paste0(z[1],"–",z[2]),High=paste0("≥",z[2]))
}

papros_tier_table <- function(df,cohort,cuts) {
  tier<-papros_tier_of(df$Probability,cuts);tl<-papros_tier_labels(cuts)
  do.call(rbind,lapply(levels(tier),function(k) {
    i<-tier==k;n<-sum(i);x<-sum(df$Actual[i]==1L)
    ci<-if(n>0L)as.numeric(stats::binom.test(x,n)$conf.int)else c(NA_real_,NA_real_)
    data.frame(Cohort=cohort,Tier=k,Probability_Range=unname(tl[k]),N=n,Percent_of_Cohort=100*n/nrow(df),
      Yes=x,No=n-x,Observed_Yes_Rate=if(n>0L)x/n else NA_real_,Exact_Lower95=ci[1],Exact_Upper95=ci[2],
      Mean_Predicted=if(n>0L)mean(df$Probability[i])else NA_real_,stringsAsFactors=FALSE)
  }))
}

papros_classification <- function(df,cohort,thr) {
  y<-df$Actual;pr<-df$Probability>=thr
  TP<-sum(y==1L&pr);FN<-sum(y==1L&!pr);FP<-sum(y==0L&pr);TN<-sum(y==0L&!pr)
  one<-function(name,x,n) {
    ci<-papros_wilson(x,n)
    data.frame(Cohort=cohort,Threshold=thr,N=length(y),Events=sum(y==1L),TP=TP,FN=FN,FP=FP,TN=TN,
      Measure=name,Numerator=x,Denominator=n,Estimate=if(n>0)x/n else NA_real_,
      Wilson_Lower95=ci[1],Wilson_Upper95=ci[2],stringsAsFactors=FALSE)
  }
  rbind(one("Sensitivity",TP,TP+FN),one("Specificity",TN,TN+FP),one("PPV",TP,TP+FP),
    one("NPV",TN,TN+FN),one("Accuracy",TP+TN,length(y)))
}

papros_individual <- function(df,P,thr,cii_cut) {
  if(!is.matrix(P)||ncol(P)!=nrow(df))stop("bootstrap矩阵列数与患者数不符。")
  q<-apply(P,2L,stats::quantile,probs=c(.025,.5,.975),names=FALSE,type=7)
  cls<-df$Probability>=thr
  df$Bootstrap_Median<-q[2,];df$UI95_Lower<-q[1,];df$UI95_Upper<-q[3,];df$UI95_Width<-q[3,]-q[1,]
  df$Frozen_Inside_UI<-df$Probability>=q[1,]&df$Probability<=q[3,]
  df$UI_Crosses_Threshold<-q[1,]<thr&q[3,]>=thr
  df$MAPE<-colMeans(abs(sweep(P,2L,df$Probability,"-")))
  df$CII<-colMeans(sweep(P>=thr,2L,cls,"!="))
  df$Classification_Unstable<-df$CII>cii_cut
  df$Predicted<-ifelse(cls,"Yes","No")
  df$Category<-ifelse(df$Actual==1L,ifelse(cls,"TP","FN"),ifelse(cls,"FP","TN"))
  df$Rank<-as.integer(rank(df$Probability,ties.method="first"))
  df
}

papros_instability_summary <- function(ind,cohort,B,cii_cut) data.frame(Cohort=cohort,N=nrow(ind),
  Bootstrap_Models=B,Mean_MAPE=mean(ind$MAPE),Median_MAPE=stats::median(ind$MAPE),Max_MAPE=max(ind$MAPE),
  Median_UI95_Width=stats::median(ind$UI95_Width),Max_UI95_Width=max(ind$UI95_Width),
  N_UI_Crosses_Threshold=sum(ind$UI_Crosses_Threshold),CII_Cut=cii_cut,N_CII_Above_Cut=sum(ind$CII>cii_cut),
  Max_CII=max(ind$CII),N_Frozen_Outside_UI=sum(!ind$Frozen_Inside_UI),stringsAsFactors=FALSE)

papros_select_cases <- function(pro,thr,o) {
  pro$Distance<-abs(pro$Probability-thr)
  out<-PAPROS_CASES;out$CohortRow<-NA_integer_;out$Rule<-NA_character_
  for(k in seq_len(nrow(out))) {
    cg<-out$Category[k];cand<-pro[pro$Category==cg,,drop=FALSE]
    manual<-if(!is.null(o$cases)&&cg%in%names(o$cases))o$cases[[cg]]else NA
    if(!is.na(manual)) {
      r<-as.integer(manual)
      if(!r%in%cand$CohortRow)stop("pa.pros.cases中",cg,"=",r,"不是",tolower(out$Title[k]),
        "（该例类别为",pro$Category[match(r,pro$CohortRow)],"）。",call.=FALSE)
      out$CohortRow[k]<-r;out$Rule[k]<-"User-specified";next
    }
    if(!nrow(cand)){out$Rule[k]<-"No patient in this category";next}
    key<-if(identical(o$case_rule,"median"))abs(cand$Distance-stats::median(cand$Distance))else -cand$Distance
    i<-order(key,cand$CII,cand$CohortRow)[1L]
    out$CohortRow[k]<-cand$CohortRow[i]
    out$Rule[k]<-if(identical(o$case_rule,"median"))"Median distance from threshold within category" else
      "Farthest from threshold within category (ties: lower CII)"
  }
  m<-match(out$CohortRow,pro$CohortRow)
  out$N_In_Category<-vapply(out$Category,function(z)sum(pro$Category==z),integer(1))
  out$Probability<-pro$Probability[m];out$Actual<-pro$Actual[m];out$Distance_From_Threshold<-pro$Distance[m]
  out$UI95_Lower<-pro$UI95_Lower[m];out$UI95_Upper<-pro$UI95_Upper[m];out$CII<-pro$CII[m]
  out$Tier<-as.character(pro$Tier[m]);rownames(out)<-NULL
  out
}

papros_analyse <- function(boot,a,o) {
  thr<-boot$threshold;tiers<-papros_tier_cuts(boot$training,thr,o)
  pro<-papros_individual(boot$prospective,boot$boot_prospective,thr,o$cii_cut)
  val<-papros_individual(boot$validation,boot$boot_validation,thr,o$cii_cut)
  pro$Tier<-papros_tier_of(pro$Probability,tiers$cuts);val$Tier<-papros_tier_of(val$Probability,tiers$cuts)
  sets<-list(Training=boot$training,Validation=boot$validation,Prospective=boot$prospective)
  tier_summary<-do.call(rbind,lapply(names(sets),function(nm)papros_tier_table(sets[[nm]],nm,tiers$cuts)))
  classification<-do.call(rbind,lapply(names(sets),function(nm)papros_classification(sets[[nm]],nm,thr)))
  tr_row<-boot$threshold_row
  if(is.data.frame(tr_row)&&all(c("TrainingCV_Sensitivity","TrainingCV_Specificity")%in%names(tr_row))) {
    ct<-classification[classification$Cohort=="Training",,drop=FALSE]
    se<-ct$Estimate[ct$Measure=="Sensitivity"];spv<-ct$Estimate[ct$Measure=="Specificity"]
    if(abs(se-as.numeric(tr_row$TrainingCV_Sensitivity))>1e-6||abs(spv-as.numeric(tr_row$TrainingCV_Specificity))>1e-6)
      warning("训练OOF在阈值处的敏感度/特异度与保存的阈值表不一致，请核对训练OOF预测。",call.=FALSE)
  }
  instability<-rbind(papros_instability_summary(val,"Validation",nrow(boot$boot_validation),o$cii_cut),
    papros_instability_summary(pro,"Prospective",nrow(boot$boot_prospective),o$cii_cut))
  cases<-papros_select_cases(pro,thr,o)
  pro$SHAP_Case_Panel<-cases$Panel[match(pro$CohortRow,cases$CohortRow)]
  cand<-data.frame(Category=pro$Category,CohortRow=pro$CohortRow,SourceRow=pro$SourceRow,Actual=pro$Actual,
    Probability=pro$Probability,Distance_From_Threshold=abs(pro$Probability-thr),UI95_Lower=pro$UI95_Lower,
    UI95_Upper=pro$UI95_Upper,CII=pro$CII,MAPE=pro$MAPE,Tier=as.character(pro$Tier),
    In_SHAP_File=pro$CohortRow%in%a$cohort_rows,Selected_Panel=pro$SHAP_Case_Panel,stringsAsFactors=FALSE)
  cand<-cand[order(match(cand$Category,PAPROS_CASES$Category),-cand$Distance_From_Threshold,cand$CohortRow),,drop=FALSE]
  rownames(cand)<-NULL
  list(version=PAPROS_VERSION,threshold=thr,B=nrow(boot$boot_prospective),seed=boot$seed,
    refit_prep=boot$refit_prep,hp=boot$hp,prep_info=boot$prep_info,audit=boot$audit,tiers=tiers,
    outcome_source=boot$outcome_revision$csv,outcome_source_md5=boot$outcome_revision$csv_md5,
    outcome_audit=boot$outcome_revision$audit,outcome_changes=boot$outcome_revision$changes,
    model_input_audit=boot$outcome_revision$model_input_audit,
    prospective=pro,validation=val,tier_summary=tier_summary,classification=classification,
    instability=instability,cases=cases,candidates=cand,boot_prospective=boot$boot_prospective)
}

# ---- 第3步：作图 ----------------------------------------------------------------
papros_plot_c <- function(res,cfg,o) {
  d<-res$prospective[order(res$prospective$Rank),,drop=FALSE];n<-nrow(d)
  thr<-res$threshold;cuts<-res$tiers$cuts;tl<-papros_tier_labels(cuts)
  d$Outcome<-factor(ifelse(d$Actual==1L,"Yes","No"),levels=c("No","Yes"))
  tiers<-c("Low","Intermediate","High");lower<-c(0,cuts);upper<-c(cuts,1);mid<-(lower+upper)/2
  ts<-res$tier_summary[res$tier_summary$Cohort=="Prospective",,drop=FALSE];ts<-ts[match(tiers,ts$Tier),,drop=FALSE]
  pct<-ifelse(ts$N>0,formatC(100*ts$Observed_Yes_Rate,format="f",digits=0),"")
  cnt<-ifelse(ts$N>0,sprintf("%s %d/%d (%s%%)",o$outcome_labels[["Yes"]],ts$Yes,ts$N,pct),"No patients")
  # Keep right-side text legible even when an OOF-derived tier is very narrow.
  label_mid<-pmax(.10,pmin(.90,mid));gap<-.19
  for(k in 2:3)label_mid[k]<-max(label_mid[k],label_mid[k-1L]+gap)
  label_mid[3]<-min(label_mid[3],.90)
  for(k in 2:1)label_mid[k]<-min(label_mid[k],label_mid[k+1L]-gap)
  label_mid[1]<-max(label_mid[1],.10)
  for(k in 2:3)label_mid[k]<-max(label_mid[k],label_mid[k-1L]+gap)
  sp<-rep(.042,3L);xr<-n+1.9
  g<-ggplot2::ggplot(d,ggplot2::aes(x=Rank,y=Probability))+
    ggplot2::annotate("rect",xmin=-Inf,xmax=Inf,ymin=c(-Inf,cuts),ymax=c(cuts,Inf),
      fill=unname(o$tier_colors[tiers]),colour=NA)+
    ggplot2::geom_hline(yintercept=thr,linetype="22",colour="grey15",linewidth=.5)+
    ggplot2::annotate("text",x=.4,y=thr,label=sprintf("Threshold %.3f",thr),hjust=0,vjust=-.55,
      size=3.1,family=cfg$font,colour="grey15")+
    ggplot2::geom_linerange(ggplot2::aes(ymin=UI95_Lower,ymax=UI95_Upper),
      colour="grey40",linewidth=.45,linetype="solid",show.legend=FALSE)+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome),shape=21,size=o$point_size,colour="grey15",stroke=.35)+
    ggplot2::annotate("text",x=xr,y=label_mid+sp,label=tiers,hjust=0,fontface="bold",size=3.1,family=cfg$font)+
    ggplot2::annotate("text",x=xr,y=label_mid,label=unname(tl[tiers]),hjust=0,size=3,family=cfg$font)+
    ggplot2::annotate("text",x=xr,y=label_mid-sp,label=cnt,hjust=0,size=3,family=cfg$font)
  moved<-abs(label_mid-mid)>.005
  if(any(moved))g<-g+ggplot2::annotate("segment",x=n+.4,xend=xr-.2,
    y=mid[moved],yend=label_mid[moved],colour="grey60",linewidth=.3)
  if(isTRUE(o$case_marks)) {
    cs<-d[!is.na(d$SHAP_Case_Panel),,drop=FALSE]
    if(nrow(cs)) {
      # 仅更改图中显示字母：E->B、F->C、G->D、H->E；原病例与标注位置不变。
      cs$Case_Mark<-unname(c(E="B",F="C",G="D",H="E")[as.character(cs$SHAP_Case_Panel)])
      up<-cs$UI95_Upper+.075<=1
      cs$LabelY<-ifelse(up,cs$UI95_Upper+.03,cs$UI95_Lower-.03);cs$LabelV<-ifelse(up,0,1)
      g<-g+ggplot2::geom_text(data=cs,ggplot2::aes(x=Rank,y=LabelY,label=Case_Mark,vjust=LabelV),
        inherit.aes=FALSE,fontface="bold",size=3.9,family=cfg$font,colour="black")
    }
  }
  # 仅保留真实结局图例，紧凑放在方框内左上角；原灰色区间数据和线宽不变。
  xb<-unique(c(1L,if(n>=10L)seq(10L,n,by=10L),n))
  g<-g+ggplot2::scale_fill_manual(values=c(No=PAPROS_NO,Yes=PAPROS_YES),
      labels=unname(o$outcome_labels[c("No","Yes")]),name=o$outcome_title,drop=FALSE)+
    ggplot2::scale_x_continuous(breaks=xb,expand=ggplot2::expansion(add=.9))+
    ggplot2::scale_y_continuous(breaks=seq(0,1,.2),labels=function(z)formatC(z,format="f",digits=1),
      expand=ggplot2::expansion(add=.015))+
    ggplot2::coord_cartesian(xlim=c(1,n),ylim=c(0,1),clip="off")+
    ggplot2::guides(fill=ggplot2::guide_legend(nrow=1,override.aes=list(size=2.5)))+
    ggplot2::labs(x="Patients ranked by predicted probability",y=o$prob_label)+
    pats_theme(cfg)+
    ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.justification=c(0,1),
      axis.title.x=ggplot2::element_text(face="bold",size=10.5,margin=ggplot2::margin(t=3)),
      axis.title.y=ggplot2::element_text(face="bold",size=10.5,margin=ggplot2::margin(r=4)),
      legend.direction="horizontal",legend.box="horizontal",legend.box.just="left",
      legend.spacing.x=grid::unit(2,"mm"),legend.key=ggplot2::element_rect(fill=NA,colour=NA),
      legend.key.height=grid::unit(3.4,"mm"),legend.key.width=grid::unit(3.4,"mm"),
      legend.background=ggplot2::element_blank(),legend.margin=ggplot2::margin(0,0,0,0),
      legend.box.margin=ggplot2::margin(0,0,0,0),legend.box.spacing=grid::unit(0,"pt"),
      legend.title=ggplot2::element_text(face="bold",size=8.5),
      legend.text=ggplot2::element_text(size=8.5),plot.margin=ggplot2::margin(8,o$fig_c_right,5,5))
  if("legend.position.inside"%in%names(formals(ggplot2::theme)))
    g<-g+ggplot2::theme(legend.position="inside",legend.position.inside=c(.015,.985)) else
    g<-g+ggplot2::theme(legend.position=c(.015,.985))
  g
}

papros_empty_panel <- function(cfg,title,text,xlab) {
  ggplot2::ggplot()+
    ggplot2::annotate("text",x=.5,y=.5,label=text,family=cfg$font,size=3.6,lineheight=1.25,colour="grey35")+
    ggplot2::scale_x_continuous(limits=c(0,1),breaks=NULL)+
    ggplot2::scale_y_continuous(limits=c(0,1),breaks=NULL)+
    ggplot2::labs(title=title,x=xlab,y=NULL)+pats_theme(cfg)+
    ggplot2::theme(aspect.ratio=1,panel.grid=ggplot2::element_blank())
}

# 与AK脚本pats_combined_waterfall相同的箭头瀑布图；只加锁定阈值竖线（画在箭头下层），
# 阈值落在原自适应横轴之外时才扩展横轴；标题/副标题改为病例信息。
papros_waterfall <- function(a,cfg,cohort_row,threshold=NULL,title=NULL,subtitle=NULL,
                             xlab="Predicted probability of Result=Yes",threshold_colour="#3B7EA1",
                             show_threshold=TRUE) {
  xlab<-gsub("[[:space:]]+"," ",xlab) # x轴标题保持一行
  row<-match(cohort_row,a$cohort_rows)
  if(is.na(row))return(papros_empty_panel(cfg,title,paste0("Patient ",cohort_row,"\nnot in the SHAP file"),xlab))
  w<-pats_adaptive_waterfall_data(a,row);d<-w$steps;tt<-w$totals;p<-nrow(d)
  xl<-w$xlim;br<-w$breaks
  use_thr<-isTRUE(show_threshold)&&length(threshold)==1L&&is.finite(threshold)
  if(use_thr) {
    pad<-.05*w$span
    if(threshold-pad<xl[1]||threshold+pad>xl[2]) {
      xl<-c(min(xl[1],threshold-pad),max(xl[2],threshold+pad))
      br<-pretty(xl,n=5);br<-br[br>=xl[1]&br<=xl[2]]
    }
  }
  # 数字标签按估计文字宽度放置：放不进箭头的移到箭头外；外侧会超出面板时改放箭头另一端，
  # 两端都不够时再扩展横轴。避免白字溢出箭头后看不见、或被面板边框截断。
  cw<-getOption("pa.pros.wf_char_width",.022) # 每个字符约占横轴范围的比例（合图中约80 mm宽的方框）
  if(length(cw)!=1L||!is.numeric(cw)||!is.finite(cw)||cw<=0||cw>.08)
    stop("pa.pros.wf_char_width须在(0,0.08]内。")
  total_text_x<-tt$Value+.014*w$span
  for(pass in 1:12) {
    rng<-diff(xl);pad<-.018*w$span;tw_in<-nchar(d$Text)*cw*rng;tw_out<-tw_in*3.1/3.4
    d$Small<-abs(d$SHAP)<tw_in+.02*rng
    pos<-d$SHAP>=0;nat_x<-d$End+ifelse(pos,pad,-pad);flip_x<-d$Start+ifelse(pos,-pad,pad)
    nat_ok<-ifelse(pos,nat_x+tw_out<=xl[2]-.005*rng,nat_x-tw_out>=xl[1]+.005*rng)
    d$TextX<-ifelse(d$Small,ifelse(nat_ok,nat_x,flip_x),(d$Start+d$End)/2)
    d$TextHjust<-ifelse(d$Small,ifelse(nat_ok,ifelse(pos,0,1),ifelse(pos,1,0)),.5)
    lo<-ifelse(d$Small,ifelse(d$TextHjust==1,d$TextX-tw_out,d$TextX),Inf)
    hi<-ifelse(d$Small,ifelse(d$TextHjust==0,d$TextX+tw_out,d$TextX),-Inf)
    total_hi<-total_text_x+nchar(sprintf("%.3f",tt$Value))*cw*rng*1.05
    if(min(lo)>=xl[1]&&max(c(hi,total_hi))<=xl[2])break
    xl<-c(min(xl[1],min(lo)-.01*rng),max(xl[2],max(c(hi,total_hi))+.01*rng))
    br<-pretty(xl,n=5);br<-br[br>=xl[1]&br<=xl[2]]
  }
  total_text_x<-tt$Value+.014*w$span
  g<-ggplot2::ggplot()+
    ggplot2::geom_rect(data=tt,ggplot2::aes(xmin=xl[1],xmax=Value,ymin=Y-.29,ymax=Y+.29),
      fill="grey70",color="grey55",linewidth=.25)+
    ggplot2::geom_segment(data=d,ggplot2::aes(x=Start,xend=Start,y=Y-.68,yend=Y-.32),
      color="grey35",linetype="dashed",linewidth=.35)+
    ggplot2::annotate("segment",x=a$probability[row],xend=a$probability[row],
      y=p+.32,yend=p+.71,color="grey35",linetype="dashed",linewidth=.35)+
    (if(use_thr)ggplot2::geom_vline(xintercept=threshold,color=threshold_colour,
      linetype="longdash",linewidth=.55)else NULL)+
    ggplot2::geom_polygon(data=w$polygons,ggplot2::aes(X,Y,group=Step,fill=Direction),
      color="grey25",linewidth=.3)+
    ggplot2::geom_text(data=d[!d$Small,,drop=FALSE],
      ggplot2::aes(x=TextX,y=Y,label=Text,color=Direction),
      size=3.4,family=cfg$font,fontface="bold",show.legend=FALSE)+
    ggplot2::geom_text(data=d[d$Small,,drop=FALSE],
      ggplot2::aes(x=TextX,y=Y,label=Text,hjust=TextHjust),
      size=3.1,family=cfg$font,color="black")+
    ggplot2::geom_text(data=tt,ggplot2::aes(x=total_text_x,y=Y,label=sprintf("%.3f",Value)),
      hjust=0,size=3.3,family=cfg$font,color="black",fontface="bold")+
    ggplot2::scale_fill_manual(values=c(Increase=PATS_POS,Decrease=PATS_NEG),guide="none")+
    ggplot2::scale_color_manual(values=c(Increase="black",Decrease="white"),guide="none")+
    ggplot2::scale_y_continuous(breaks=0:(p+1L),labels=c("Baseline",d$Label,"Prediction"),expand=c(0,0))+
    ggplot2::scale_x_continuous(breaks=br,labels=function(z)format(z,trim=TRUE,scientific=FALSE),expand=c(0,0))+
    ggplot2::coord_cartesian(xlim=xl,ylim=w$ylim,expand=FALSE,clip="on")+
    ggplot2::labs(x=xlab,y=NULL,title=title,subtitle=subtitle)+
    pats_theme(cfg)+ggplot2::theme(aspect.ratio=1,
      axis.text.y=ggplot2::element_text(size=pats_plot_option("feature_label_size",12),face="bold",color="black"),
      plot.subtitle=ggplot2::element_text(size=9,lineheight=1.1),
      panel.grid.major.y=ggplot2::element_line(color="grey93",linewidth=.25))
  attr(g,"pats_waterfall_data")<-w
  attr(g,"papros_label_layout")<-list(xlim=xl,step_left=lo,step_right=hi,total_right=total_hi)
  g
}

# 在保留原坐标范围和比例的前提下，将面板字母放在方框外左上角。
# 复制坐标对象后只关闭裁剪，避免修改其他图共享的坐标对象。
papros_tag_outside <- function(g,label,cfg,size=14) {
  original_coord<-g$coordinates
  g$coordinates<-ggplot2::ggproto(NULL,original_coord,clip="off")
  g+ggplot2::annotate("text",x=-Inf,y=Inf,label=label,hjust=1.12,vjust=-.40,
    size=size*25.4/72.27,fontface="bold",family=cfg$font,colour="black")
}

papros_plot_cases <- function(res,a,cfg,o) {
  panels<-list()
  for(k in seq_len(nrow(res$cases))) {
    z<-res$cases[k,,drop=FALSE];row<-z$CohortRow
    if(is.na(row)) {
      g<-papros_empty_panel(cfg,z$Title,paste0("No ",tolower(z$Title),"\nin the prospective cohort"),o$prob_label)
    } else {
      title<-sprintf("%s (Patient %d)",z$Title,row)
      g<-papros_waterfall(a,cfg,row,threshold=res$threshold,title=title,subtitle=NULL,xlab=o$prob_label,
        threshold_colour=o$threshold_colour,show_threshold=o$waterfall_threshold)
    }
    # 标题相对于方框居中，统一大小；缩小坐标字体并收紧标题/坐标/面板边距。
    g<-g+ggplot2::theme(
      axis.title.x=ggplot2::element_text(face="bold",size=10,margin=ggplot2::margin(t=3),lineheight=.95),
      axis.text.x=ggplot2::element_text(size=8.5,colour="black",margin=ggplot2::margin(t=2)),
      axis.text.y=ggplot2::element_text(face="bold",size=10,colour="black",margin=ggplot2::margin(r=3)),
      plot.title=ggplot2::element_text(face="bold",size=10.5,hjust=.5,
        family=cfg$font,margin=ggplot2::margin(b=4)),
      plot.title.position="panel",plot.subtitle=ggplot2::element_blank(),
      plot.margin=ggplot2::margin(3,5,3,3))
    panels[[z$Panel]]<-g
  }
  combined<-patchwork::wrap_plots(panels,ncol=2,widths=c(1,1),heights=c(1,1))
  list(panels=panels,combined=combined)
}

papros_plot_instability <- function(res,cfg,o) {
  pro<-res$prospective;P<-res$boot_prospective;B<-nrow(P);thr<-res$threshold
  pro$Outcome<-factor(ifelse(pro$Actual==1L,"Yes","No"),levels=c("No","Yes"))
  long<-data.frame(Frozen=rep(pro$Probability,each=B),Bootstrap=as.vector(P))
  ux<-ggplot2::scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2),expand=ggplot2::expansion(add=.01))
  fill<-ggplot2::scale_fill_manual(values=c(No=PAPROS_NO,Yes=PAPROS_YES),
    labels=unname(o$outcome_labels[c("No","Yes")]),name=o$outcome_title,drop=FALSE)
  sq<-ggplot2::theme(aspect.ratio=1)
  vth<-function()ggplot2::geom_vline(xintercept=thr,linetype="22",colour="grey35",linewidth=.4)
  A<-ggplot2::ggplot(long,ggplot2::aes(Frozen,Bootstrap))+
    ggplot2::geom_abline(slope=1,intercept=0,colour="grey55",linewidth=.4)+vth()+
    ggplot2::geom_hline(yintercept=thr,linetype="22",colour="grey35",linewidth=.4)+
    ggplot2::geom_point(colour="grey20",alpha=.14,size=.6,stroke=0)+ux+
    ggplot2::scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.2),expand=ggplot2::expansion(add=.01))+
    ggplot2::labs(x="Frozen model prediction",y="Bootstrap model prediction")+pats_theme(cfg)+sq
  Bp<-ggplot2::ggplot(pro,ggplot2::aes(Probability,CII))+vth()+
    ggplot2::geom_hline(yintercept=o$cii_cut,linetype="dotted",colour="grey35",linewidth=.45)+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome),shape=21,size=2.4,colour="grey15",stroke=.3)+fill+ux+
    ggplot2::scale_y_continuous(limits=c(0,max(.5,max(pro$CII))),expand=ggplot2::expansion(mult=c(.02,.05)))+
    ggplot2::labs(x="Frozen model prediction",y="Classification instability index")+pats_theme(cfg)+sq
  Cp<-ggplot2::ggplot(pro,ggplot2::aes(Probability,MAPE))+vth()+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome),shape=21,size=2.4,colour="grey15",stroke=.3)+fill+ux+
    ggplot2::scale_y_continuous(limits=c(0,NA),expand=ggplot2::expansion(mult=c(.02,.08)))+
    ggplot2::labs(x="Frozen model prediction",y="Mean absolute prediction error")+pats_theme(cfg)+sq
  # 只缩小本补充图的坐标字体；颜色、散点、阈值和统计值均沿用原结果。
  compact_axes<-ggplot2::theme(
    axis.title.x=ggplot2::element_text(face="bold",size=10,margin=ggplot2::margin(t=3)),
    axis.title.y=ggplot2::element_text(face="bold",size=10,margin=ggplot2::margin(r=3)),
    axis.text.x=ggplot2::element_text(size=8.5,colour="black",margin=ggplot2::margin(t=2)),
    axis.text.y=ggplot2::element_text(size=8.5,colour="black",margin=ggplot2::margin(r=2)),
    plot.margin=ggplot2::margin(20,6,4,5))
  panels<-list(A=A+compact_axes,B=Bp+compact_axes,C=Cp+compact_axes)
  panels<-lapply(seq_along(panels),function(i)
    papros_tag_outside(panels[[i]],LETTERS[i],cfg,size=16))
  patchwork::wrap_plots(panels,nrow=1,guides="collect")&
    ggplot2::theme(legend.position="bottom")
}

papros_figures <- function(res,a,cfg,o) {
  C<-papros_plot_c(res,cfg,o)
  pats_save_plot(C,"FigureC_Prospective58_Individual_Predictions",cfg,o$fig_c_size[1],o$fig_c_size[2])
  EH<-papros_plot_cases(res,a,cfg,o)
  pats_save_plot(EH$combined,"FigureEH_Prospective58_SHAP_Waterfalls_TP_TN_FP_FN",cfg,o$fig_eh_size[1],o$fig_eh_size[2])
  for(k in seq_len(nrow(res$cases))) {
    z<-res$cases[k,,drop=FALSE]
    nm<-sprintf("Figure%s_%s%s",z$Panel,gsub(" ","",z$Title),if(is.na(z$CohortRow))""else sprintf("_Patient%02d",z$CohortRow))
    pats_save_plot(EH$panels[[z$Panel]],nm,cfg,o$panel_size[1],o$panel_size[2])
  }
  if(isTRUE(o$instability_plot))pats_save_plot(papros_plot_instability(res,cfg,o),
    "Supplementary_Prospective58_Prediction_Instability",cfg,13,4.9)
  if(isTRUE(cfg$show))print(C)
  invisible(list(C=C,EH=EH))
}

# ---- 第4步：表格、说明和草稿 --------------------------------------------------------
papros_case_shap <- function(res,a) {
  cs<-res$cases;f<-a$features;rows<-match(cs$CohortRow,a$cohort_rows);ok<-!is.na(rows)
  S<-matrix(NA_real_,nrow(cs),length(f),dimnames=list(NULL,paste0("SHAP_",f)))
  V<-matrix(NA_real_,nrow(cs),length(f),dimnames=list(NULL,paste0("Value_",f)))
  if(any(ok)) {
    S[ok,]<-a$S[rows[ok],f,drop=FALSE]
    V[ok,]<-as.matrix(a$display[rows[ok],f,drop=FALSE])
  }
  data.frame(Panel=cs$Panel,Category=cs$Category,CohortRow=cs$CohortRow,In_SHAP_File=ok,
    Baseline=a$baseline,Probability=cs$Probability,S,V,check.names=FALSE,stringsAsFactors=FALSE)
}

papros_export_individual <- function(ind) {
  ind<-ind[order(ind$Rank),,drop=FALSE]
  data.frame(Rank=ind$Rank,CohortRow=ind$CohortRow,SourceRow=ind$SourceRow,
    Result=ifelse(ind$Actual==1L,"Yes","No"),Probability_Frozen=ind$Probability,
    Predicted_At_Threshold=ind$Predicted,Category=ind$Category,Tier=as.character(ind$Tier),
    Bootstrap_Median=ind$Bootstrap_Median,UI95_Lower=ind$UI95_Lower,UI95_Upper=ind$UI95_Upper,
    UI95_Width=ind$UI95_Width,UI_Crosses_Threshold=ind$UI_Crosses_Threshold,
    Frozen_Inside_UI=ind$Frozen_Inside_UI,MAPE=ind$MAPE,Classification_Instability_Index=ind$CII,
    Classification_Unstable=ind$Classification_Unstable,
    SHAP_Case_Panel=if(is.null(ind$SHAP_Case_Panel))NA_character_ else ind$SHAP_Case_Panel,
    stringsAsFactors=FALSE)
}

papros_f3 <- function(x) formatC(x,format="f",digits=3)
papros_pc <- function(x) ifelse(is.na(x),"NA",formatC(100*x,format="f",digits=0))

papros_text_drafts <- function(res,a,o) {
  ts<-res$tier_summary[res$tier_summary$Cohort=="Prospective",,drop=FALSE]
  cl<-res$classification[res$classification$Cohort=="Prospective",,drop=FALSE]
  ac<-cl[cl$Measure=="Accuracy",,drop=FALSE]
  s<-res$instability[res$instability$Cohort=="Prospective",,drop=FALSE]
  cuts<-res$tiers$cuts;tl<-papros_tier_labels(cuts)
  rule<-if(!is.null(o$cases)&&any(!is.na(o$cases)))"Cases were specified as listed in the case-selection table."else
    if(o$case_rule=="median")"The patient nearest the median distance from the cutoff in each category is displayed."else
      "The patient farthest from the cutoff in each category is displayed; these are illustrative, high-confidence cases."
  prep<-paste(c(if(isTRUE(res$prep_info$log_labs))"natural-log transformation","training-median imputation",
    if(isTRUE(res$prep_info$scaled))"training-sample standardisation"),collapse=", ")
  tier_method<-if(isTRUE(res$tiers$derived))paste0(
    "Probability-tier cutpoints were derived from the original training OOF predictions only: ",
    res$tiers$rule," The resulting cutpoints were ",paste(sprintf("%.6f",cuts),collapse=" and "),".")else
      paste0("User-specified probability-tier cutpoints were ",paste(sprintf("%.6f",cuts),collapse=" and "),
        ". Their timing relative to outcome review must be reported from the study records.")
  diff<-max(res$audit$MaxAbsDifference[grepl("^Refit",res$audit$Check)])
  c("FIGURE LEGEND (draft)","",
    "Figure X. Individual predictions and SHAP case explanations in the prospective silent-validation cohort.",
    sprintf(paste0("(C) The 58 patients are ranked by the original frozen TabPFN prediction. Yellow and magenta indicate ",
      "observed Yes and No. The dashed line is the training-locked classification cutoff (%.6f; full precision used). ",
      "Vertical lines show the 2.5th-97.5th percentiles of predictions obtained from %d bootstrap training contexts. ",
      "Shaded bands denote low, intermediate and high predicted probabilities; counts describe observed complete success. ",
      "Letters identify the patients displayed in E-H."),res$threshold,res$B),
    paste0("(E-H) SHAP waterfall plots for a true positive, true negative, false positive and false negative, respectively. ",
      rule," SHAP values are reused from the matched frozen-model SHAP analysis. ",
      "Yellow and magenta bars increase and decrease the prediction from the background mean to the individual probability. ",
      "The blue dashed line marks the locked cutoff. Hormone concentrations are displayed in their original units."),
    "UI, uncertainty interval; SHAP, SHapley Additive exPlanations; PPV, positive predictive value; NPV, negative predictive value.",
    "","METHODS (draft)","",
    paste0("The 58 patients formed a prospective temporal silent-validation cohort. As confirmed by the investigator, ",
      "predictions were generated and saved before outcome ascertainment and were not used to guide treatment. ",
      "The positive outcome definition and assessment window were retained from the parent study. ",
      "The original seven predictors, frozen model and full-precision training-OOF cutoff were used for the primary evaluation."),
    sprintf(paste0("Conditional prediction stability was explored using %d bootstrap samples of the 196 training patients ",
      "(seed %d), retaining the seven predictors, the TabPFN V2 checkpoint and hyperparameters. "),res$B,res$seed),
    if(isTRUE(res$refit_prep))paste0("Each resample re-estimated the saved preprocessing rules (",prep,").")else
      "Bootstrap samples were transformed using the original frozen preprocessing parameters.",
    sprintf("The largest difference between predictions after refitting the original 196 patients and the saved predictions was %.3g; audit values are exported.",diff),
    paste0("For each prospective patient, UI endpoints are the 2.5th and 97.5th percentiles of bootstrap predictions. ",
      "MAPE is the mean absolute difference between bootstrap and original frozen probabilities. ",
      "CII is the proportion of bootstrap classifications that differ from the original classification at the unchanged cutoff. ",
      "These are conditional training-sample stability summaries, not validated intervals for a patient's true outcome probability. ",
      "Predictor/model selection was not repeated; full model-development uncertainty is not assessed."),
    tier_method,
    "Tier-specific observed success rates use Clopper-Pearson 95% CIs. Classification proportions use Wilson 95% CIs.",
    "The exploratory CII flag is descriptive; it is not a validated clinical decision or abstention rule.",
    "","RESULTS (computed from saved individual predictions)","",
    sprintf("Overall classification accuracy was %.1f%% (%d/%d; Wilson 95%% CI %.1f%%-%.1f%%).",
      100*ac$Estimate,ac$Numerator,ac$Denominator,100*ac$Wilson_Lower95,100*ac$Wilson_Upper95),
    paste(sprintf("%s tier: %d/%d complete success (%.1f%%).",ts$Tier,ts$Yes,ts$N,100*ts$Observed_Yes_Rate),collapse=" "),
    sprintf("Mean MAPE was %.3f; %d/58 UIs crossed the locked cutoff; %d/58 had CII above %.2f.",
      s$Mean_MAPE,s$N_UI_Crosses_Threshold,s$N_CII_Above_Cut,o$cii_cut),
    "","Reference for bootstrap stability concepts: Riley RD, Collins GS (2023).",
    "Stability of clinical prediction models developed using statistical or machine learning methods.",
    "https://arxiv.org/abs/2211.01061")
}

papros_readme <- function(res,a,o,out,bfile) {
  ac<-res$classification[res$classification$Cohort=="Prospective"&res$classification$Measure=="Accuracy",]
  c("前瞻58例：单文件C图与E-H图分析",paste("脚本版本：",PAPROS_VERSION),
    papros_outcome_revision_lines(res),"",
    paste("输出文件夹：",out),paste("Bootstrap缓存：",bfile),paste("前瞻SHAP来源：",a$file),
    sprintf("本次实际Bootstrap次数：%d；seed=%d。",res$B,res$seed),
    sprintf("锁定阈值：%.17g；p >= cutoff判为Yes。",res$threshold),
    sprintf("前瞻总体分类准确率：%d/%d = %.1f%%，Wilson 95%%CI %.1f%%-%.1f%%。",
      ac$Numerator,ac$Denominator,100*ac$Estimate,100*ac$Wilson_Lower95,100*ac$Wilson_Upper95),
    "准确率不同于观察到的完全成功率，也不同于预测生成的技术成功率。",
    "C图点、分类和分层结果使用原始冻结预测；Bootstrap不替换正式预测。",
    "Bootstrap只重抽196训练患者，固定7变量、模型权重和超参数；不在58例上拟合或调阈值。",
    "预处理是否标准化完全遵循冻结prep$scale_models；重绘不改变任何Bootstrap预测。",
    "UI反映固定变量/模型选择条件下的训练样本扰动，不代表个体真实风险的已验证95%CI。",
    "MAPE=Bootstrap概率相对冻结概率的平均绝对差；CII=分类相对冻结分类发生改变的比例。",
    "CII阈值只是探索性标记；没有在本研究中验证为临床拒判或决策规则。",
    paste("三层切点来源：",res$tiers$source),paste("三层规则：",res$tiers$rule),
    "只使用训练OOF推导分层，不足以证明分层是在前瞻结局前预先规定；按实际研究记录报告。",
    "E-H的病例选择规则完整记录在06与08表；SHAP数值来自原有结果，不重算。",
    "输出：figures/中C图、E-H合图及单图、稳定性补充图（PDF/PNG）。",
    "00 冻结重载/重拟合审计；01 前瞻58逐例预测与稳定性；02 OOF分层切点；",
    "00b_Outcome_Label_Audit.csv：58例的原标签、缓存标签、SHAP标签与最新CSV标签；",
    "00c_Outcome_Label_Changes.csv：结局修正病例；00d_Prospective_Model_Input_Check.csv：406个模型输入逐项核对。",
    "03 三队列分层观察率；04 三队列锁定阈值分类表现；05 稳定性汇总；",
    "06-07 四病例及SHAP数值；08 全部病例候选；09 验证84逐例稳定性。",
    "完整结果：Prospective58_FigureC_EH_Results.rds；后续重绘读取Bootstrap缓存。",
    "总体准确率报告：Overall_Accuracy_Report.txt；英文图注/方法草稿：Legend_and_Methods_Draft.txt。",
    "运行状态：Run_Status.rds；运行日志：Run.log；复现资料：analysis_code/与run_files/。",
    "本文件合并了旧后台启动器和worker；以后只需保存并运行同一AllInOne.R。",
    "实际输出目录固定在全新分析_1009，每次新建子目录；只复用原2000次缓存重绘，不重新Bootstrap或SHAP。",
    "本套输出不包含按入组日期的时间漂移分析；分析患者特征热图需相应原始资料/绘图模块。")
}

papros_write_outputs <- function(res,a,o,out,bfile) {
  if(is.data.frame(res$outcome_audit)) {
    pats_csv(res$outcome_audit,file.path(out,"00b_Outcome_Label_Audit.csv"))
    pats_csv(res$outcome_changes,file.path(out,"00c_Outcome_Label_Changes.csv"))
    pats_csv(res$model_input_audit,file.path(out,"00d_Prospective_Model_Input_Check.csv"))
  }
  pats_csv(papros_export_individual(res$prospective),file.path(out,"01_Prospective58_Individual_Predictions_UI_CII.csv"))
  pats_csv(res$tiers$table,file.path(out,"02_Tier_Cutpoints_Derivation_TrainingOOF.csv"))
  pats_csv(res$tier_summary,file.path(out,"03_Tier_Observed_Rates_Three_Cohorts.csv"))
  pats_csv(res$classification,file.path(out,"04_Classification_Locked_Threshold_Three_Cohorts.csv"))
  pats_csv(res$instability,file.path(out,"05_Bootstrap_Instability_Summary.csv"))
  pats_csv(res$cases,file.path(out,"06_SHAP_Cases_E_to_H.csv"))
  pats_csv(papros_case_shap(res,a),file.path(out,"07_SHAP_Cases_E_to_H_Values.csv"))
  pats_csv(res$candidates,file.path(out,"08_Case_Candidates_By_Category.csv"))
  pats_csv(papros_export_individual(res$validation),file.path(out,"09_Validation84_Individual_Predictions_UI_CII.csv"))
  if(!file.exists(file.path(out,"00_Frozen_Reload_and_Refit_Audit.csv")))
    pats_csv(res$audit,file.path(out,"00_Frozen_Reload_and_Refit_Audit.csv"))
  pats_atomic(c(res,list(bootstrap_file=bfile,shap_file=a$file,options=o)),
    file.path(out,"Prospective58_FigureC_EH_Results.rds"))
  writeLines(papros_readme(res,a,o,out,bfile),file.path(out,"README_FigureC_EH.txt"),useBytes=TRUE)
  writeLines(c("[DATA VERSION / 结局版本核对]",papros_outcome_revision_lines(res),"",papros_text_drafts(res,a,o)),
    file.path(out,"Legend_and_Methods_Draft.txt"),useBytes=TRUE)
  ac<-res$classification[res$classification$Cohort=="Prospective"&res$classification$Measure=="Accuracy",]
  writeLines(sprintf("Overall classification accuracy: %d/%d = %.1f%% (Wilson 95%% CI %.1f%%-%.1f%%); fixed cutoff %.17g.",
    ac$Numerator,ac$Denominator,100*ac$Estimate,100*ac$Wilson_Lower95,100*ac$Wilson_Upper95,res$threshold),
    file.path(out,"Overall_Accuracy_Report.txt"),useBytes=TRUE)
  invisible(out)
}

papros_print <- function(res,out) {
  tl<-papros_tier_labels(res$tiers$cuts)
  cat("\n锁定阈值：",format(res$threshold,digits=10),"；三层切点（",res$tiers$source,"）：",
    tl[["Low"]]," / ",tl[["Intermediate"]]," / ",tl[["High"]],"\n",sep="")
  cat("\n前瞻58例三层分组：\n")
  print(res$tier_summary[res$tier_summary$Cohort=="Prospective",c("Tier","Probability_Range","N","Yes",
    "Observed_Yes_Rate","Exact_Lower95","Exact_Upper95")],row.names=FALSE,digits=3)
  cat("\n个体不稳定性：\n");print(res$instability,row.names=FALSE,digits=3)
  cat("\nE–H病例：\n")
  print(res$cases[,c("Panel","Category","CohortRow","Probability","UI95_Lower","UI95_Upper","CII","Tier")],
    row.names=FALSE,digits=3)
  message("\n全部输出：",out)
}

# =============================================================================
# Unified foreground/background entry. No manually maintained launcher/worker.
# =============================================================================

PAPROS_SOURCE_FILE <- local({
  paths<-lapply(sys.frames(),function(f)if(exists("ofile",envir=f,inherits=FALSE))get("ofile",envir=f)else NULL)
  paths<-Filter(function(z)is.character(z)&&length(z)==1L&&!is.na(z)&&file.exists(z),paths)
  if(length(paths))normalizePath(paths[[length(paths)]],winslash="/",mustWork=TRUE) else {
    z<-grep("^--file=",commandArgs(FALSE),value=TRUE)
    if(length(z))normalizePath(sub("^--file=","",z[1]),winslash="/",mustWork=FALSE)else""
  }
})

papros_job_available <- function() {
  requireNamespace("rstudioapi",quietly=TRUE)&&
    isTRUE(tryCatch(rstudioapi::isAvailable(),error=function(e)FALSE))
}

papros_require <- function(cfg,python=FALSE) {
  pk<-c("ggplot2","patchwork",if(python)c("jsonlite","reticulate"))
  missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)&&isTRUE(cfg$install_r))
    utils::install.packages(missing,repos="https://cloud.r-project.org")
  missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("请先安装R包：",paste(missing,collapse=", "))
  if(utils::packageVersion("ggplot2")<"3.4.0")stop("需要ggplot2>=3.4.0。")
  invisible(TRUE)
}

papros_shap_path <- function(explicit,main=NULL,boot=NULL,boot_path="") {
  if(nzchar(explicit))return(explicit)
  candidates<-character()
  if(is.list(boot)&&is.character(boot$shap_file))candidates<-c(candidates,boot$shap_file)
  if(nzchar(boot_path)) {
    companion<-file.path(dirname(boot_path),"Prospective58_FigureC_EH_Results.rds")
    if(file.exists(companion)) {
      z<-tryCatch(readRDS(companion),error=function(e)NULL)
      if(is.list(z)&&is.character(z$shap_file))candidates<-c(candidates,z$shap_file)
    }
  }
  if(is.list(main)) {
    roots<-unique(c(if(is.character(main$model_dir))dirname(main$model_dir),main$output_dir))
    roots<-roots[!is.na(roots)&nzchar(roots)]
    subdir<-"SHAP_TabPFN_V2_Top7_Validation84_Prospective58_SharedBackground"
    candidates<-c(candidates,
      file.path(roots,subdir,"TabPFN_SHAP_Both_Cohorts_Results.rds"),
      file.path(roots,subdir,"02_Prospective58","TabPFN_SHAP_Results.rds"))
  }
  candidates<-unique(candidates[!is.na(candidates)&nzchar(candidates)])
  candidates<-candidates[file.exists(candidates)]
  if(length(candidates))candidates[1L]else""
}

papros_preflight <- function(o) {
  # 本版专用于复用原2000次结果重绘，覆盖旧会话可能残留的compute/auto设置。
  o$mode<-"replot";mode<-"replot";cfg<-pats_config();cfg$rows<-NULL
  cfg$show<-isTRUE(cfg$show);base<-NULL;bfile<-""
  papros_require(cfg,python=identical(mode,"compute"))
  if(identical(mode,"compute")) {
    cfg$results_rds<-pats_choose(o$results_rds,
      "请选择生成原冻结预测的PA17/PA18主分析完整RDS（含三队列预测、阈值、prospective_raw）。",
      "\\.rds$")
    base<-pats_prepare(NULL,cfg);cfg<-base$config
    o$results_rds<-base$result_path
    sh<-papros_shap_path(o$shap_rds,main=base$parent)
    a<-papros_read_shap(sh);o$shap_rds<-a$file
    th<-papros_threshold(base$parent)
    mt<-as.numeric(base$bundle$metadata$youden_threshold)
    if(length(mt)!=1L||!is.finite(mt)||abs(mt-th$value)>1e-12)
      stop("主分析thresholds与冻结bundle的阈值不一致。")
    tr<-papros_training_oof(base$parent,base)
    invisible(papros_tier_cuts(tr,th$value,o))
    # Keep only the parent fields needed for computation; do not serialize other models.
    base$parent<-base$parent[c("thresholds","predictions","prospective_raw")]
    tmp<-base;tmp$config$cohort<-"Prospective";tmp$config$rows<-NULL
    ctx<-pats_extend_context(tmp)
    pro<-data.frame(CohortRow=ctx$cohort_rows,SourceRow=ctx$source_rows,
                    Actual=ctx$y_explain,Probability=ctx$expected_cohort)
    papros_check_shap(a,pro)
    rm(tmp,ctx)
  } else {
    candidate<-if(nzchar(o$boot_rds))o$boot_rds else ""
    bfile<-pats_choose(candidate,
      "请选择原2000次结果目录中的Prospective58_Bootstrap_Predictions.rds。","\\.rds$")
    boot<-readRDS(bfile);papros_check_boot(boot)
    if(as.integer(boot$B)!=2000L)stop("所选缓存实际只有",boot$B,
      "次Bootstrap；本版只复用已完成的2000次结果。请选择正确的原RDS；不会补跑或重新计算。",call.=FALSE)
    a<-papros_read_shap(papros_shap_path(o$shap_rds,boot=boot,boot_path=bfile))
    latest<-papros_apply_latest_outcomes(boot,a,o)
    boot<-latest$boot;a<-latest$shap;o$pro_csv<-latest$file;o$pro_csv_md5<-latest$md5
    o$boot_rds<-bfile;o$shap_rds<-a$file
    message("只重绘：使用保存的",boot$B,"次Bootstrap预测，不启动Python。")
  }
  o$mode<-mode;o$output_parent<-PAPROS_DEFAULT_PARENT
  op<-options();op<-op[grep("^pa\\.(pros|tabshap)\\.",names(op))]
  list(version=PAPROS_VERSION,mode=mode,o=o,cfg=cfg,base=base,shap=a,
       boot_file=bfile,options=op,library_paths=.libPaths())
}

papros_worker_lines <- function(request_path,script_path) {
  quote_r<-function(x)paste(capture.output(dput(x)),collapse="")
  c("# Automatically generated from the single AllInOne script.",
    paste0("request <- readRDS(",quote_r(request_path),")"),
    ".libPaths(unique(c(request$library_paths,.libPaths())))",
    "options(pa.pros.autorun=FALSE)",
    paste0("source(",quote_r(script_path),",encoding='UTF-8',local=.GlobalEnv)"),
    "PA_PROS_FIGC_EH <- papros_execute(request)")
}

papros_status <- function(request,state,error=NULL) {
  z<-list(state=state,mode=request$mode,script_version=PAPROS_VERSION,
          updated=format(Sys.time(),"%Y-%m-%d %H:%M:%S"),output_dir=request$output_dir,
          bootstrap_B=if(request$mode=="compute")request$o$B else NA_integer_,error=error)
  pats_atomic(z,file.path(request$output_dir,"Run_Status.rds"))
  invisible(z)
}

papros_snapshot_source <- function(request,script=PAPROS_SOURCE_FILE) {
  if(nzchar(script)&&file.exists(script)) {
    to<-file.path(request$output_dir,"analysis_code","PA_TabPFN_Prospective58_FigureC_EH_AllInOne.R")
    dir.create(dirname(to),recursive=TRUE,showWarnings=FALSE)
    if(normalizePath(script,winslash="/",mustWork=TRUE)!=
       normalizePath(to,winslash="/",mustWork=FALSE)) {
      if(!file.copy(script,to,overwrite=FALSE))stop("无法保存本次运行的脚本快照。")
    }
    return(normalizePath(to,winslash="/",mustWork=TRUE))
  }
  ""
}

papros_execute <- function(request) {
  o<-request$o;out<-request$output_dir
  if(!dir.exists(out)||dirname(normalizePath(out,winslash="/",mustWork=TRUE))!=
     normalizePath(PAPROS_DEFAULT_PARENT,winslash="/",mustWork=TRUE))
    stop("结果必须写入指定父目录中新建的结果文件夹。")
  old<-options(request$options);on.exit(options(old),add=TRUE)
  log<-file.path(out,"Run.log")
  append_log<-function(x)cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S")," ",x,"\n",
                            file=log,append=TRUE,sep="")
  papros_status(request,"running");append_log(paste("Started",request$mode))
  tryCatch(withCallingHandlers({
    a<-request$shap
    if(identical(request$mode,"compute")) {
      boot<-papros_compute(o,a,base=request$base,out=out)
      bfile<-file.path(out,"Prospective58_Bootstrap_Predictions.rds")
    } else {
      boot<-readRDS(request$boot_file);papros_check_boot(boot)
      latest<-papros_apply_latest_outcomes(boot,a,o)
      boot<-latest$boot;a<-latest$shap
      bfile<-file.path(out,"Prospective58_Bootstrap_Predictions.rds")
      # New replot folder retains a usable cache; original cache is untouched.
      # 只同步标签及核对记录；冻结概率、两个Bootstrap矩阵和原计算指纹保持不变。
      boot$sources$prospective_csv_latest<-latest$file
      boot$sources$prospective_csv_latest_md5<-latest$md5
      boot$sources$original_bootstrap_rds<-request$boot_file
      boot$output_dir<-out
      pats_atomic(boot,bfile)
    }
    res<-papros_analyse(boot,a,o);cfg<-request$cfg;cfg$output<-out
    papros_figures(res,a,cfg,o)
    papros_write_outputs(res,a,o,out,bfile)
    methods<-c("Reproducibility record",paste("Script version:",PAPROS_VERSION),
      paste("Execution mode:",request$mode),
      paste("Prediction-stability bootstrap B:",res$B),
      paste("SHAP source:",a$file),
      papros_outcome_revision_lines(res),
      if(nzchar(request$boot_file))paste("Original bootstrap source:",request$boot_file),
      paste("Output folder:",out),
      "The original saved probabilities and full-precision classification cutoff are retained.",
      "No prospective outcomes are used to refit the model or determine probability-tier cutpoints.",
      "Background options and library paths are explicitly serialized, not inherited from a prior global workspace.")
    writeLines(methods,file.path(out,"Run_Record.txt"),useBytes=TRUE)
    capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
    papros_print(res,out)
    capture.output(papros_print(res,out),file=log,append=TRUE)
    papros_status(request,"completed");append_log("Completed")
    invisible(c(res,list(output_dir=out,bootstrap_file=bfile,shap_file=a$file)))
  },message=function(m)append_log(conditionMessage(m)),
    warning=function(w)append_log(paste("WARNING:",conditionMessage(w)))),
  error=function(e) {
    msg<-conditionMessage(e);append_log(paste("ERROR:",msg))
    writeLines(msg,file.path(out,"Error.txt"),useBytes=TRUE)
    papros_status(request,"failed",msg)
    stop("本次运行停止：",msg,"\n运行记录：",log,call.=FALSE)
  })
}

papros_start <- function() {
  o<-papros_options()
  request<-papros_preflight(o)
  use_background<-isTRUE(o$background)||
    (identical(o$background,"auto")&&identical(request$mode,"compute"))
  if(use_background&&!papros_job_available()) {
    message("未检测到可用的RStudio后台任务接口，本次在当前R会话执行。")
    use_background<-FALSE
  }
  if(use_background&&(!nzchar(PAPROS_SOURCE_FILE)||!file.exists(PAPROS_SOURCE_FILE))) {
    message("未识别到本R文件路径，本次在当前R会话执行；后台运行请先保存本文件再source。")
    use_background<-FALSE
  }
  # Always a new folder, including a resumed computation.
  request$output_dir<-papros_new_dir(PAPROS_DEFAULT_PARENT)
  source_copy<-papros_snapshot_source(request)
  if(use_background) {
    request$cfg$show<-FALSE
    if(is.list(request$base))request$base$config$show<-FALSE
  }
  dir.create(file.path(request$output_dir,"run_files"),showWarnings=FALSE)
  request_path<-file.path(request$output_dir,"run_files","Run_Request.rds")
  pats_atomic(request,request_path)
  papros_status(request,"prepared")
  message("本次结果文件夹：",request$output_dir)
  if(!use_background)return(papros_execute(request))
  worker<-file.path(request$output_dir,"run_files","Run_Background_Internally.R")
  writeLines(papros_worker_lines(request_path,source_copy),worker,useBytes=TRUE)
  id<-tryCatch(rstudioapi::jobRunScript(worker,
    name=paste0("TabPFN Prospective58: ",request$mode),
    encoding="UTF-8",workingDir=request$output_dir,importEnv=FALSE,exportEnv=""),
    error=function(e) {
      papros_status(request,"launch_failed",conditionMessage(e))
      stop("后台任务未能启动：",conditionMessage(e),
        "。可设置options(pa.pros.background=FALSE)后重新source本文件。",call.=FALSE)
    })
  message("后台任务已启动：",id,"；请在RStudio的Jobs面板查看进度。")
  message("任务结束后读取：",file.path(request$output_dir,"Prospective58_FigureC_EH_Results.rds"))
  invisible(list(job_id=id,mode=request$mode,output_dir=request$output_dir,
                 result_file=file.path(request$output_dir,"Prospective58_FigureC_EH_Results.rds")))
}

papros_run <- function()papros_start()

if(isTRUE(getOption("pa.pros.autorun",TRUE)))
  PA_PROS_FIGC_EH <- papros_run()

