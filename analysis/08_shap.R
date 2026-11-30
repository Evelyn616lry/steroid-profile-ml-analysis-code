# =============================================================================
# PA研究：冻结TabPFN V2最终7变量，验证84例与前瞻性58例双队列SHAP完整R脚本
# 原计算版本2026-10-17；Combined绘图V7：2026-10-21。
# 本次：删除旧C(第18例)；旧D(第77例)顺延为C；七个依赖图为D-J；网络图为K。
# A/C/D-J统一正方形物理边长；C/G方框左右对齐；B在A/C之间缩短。
# D-K继续压缩间距并对齐，编号贴近方框且留出安全间隙；Baseline/Prediction保留。
# 坐标标题14 pt、特征标签12 pt；D-J下方激素名称18 pt并加粗。
# A图散点2.5 mm、依赖图散点4.0 mm；数值/配色/极值显示规则不变。
# Combined的D-J依赖图：保留正方形、边长比例0.8及原字号/坐标范围/数据。
# 每次重绘均在所选RDS旁新建带时间戳的独立文件夹；原RDS及原图表不会覆盖。
# options(pa.tabshap.output="/其他父文件夹")可指定父目录，仍自动生成唯一子目录。
#
# 【已有SHAP结果时，推荐只重绘Combined，无需Python或重新计算SHAP】
# options(pa.tabshap.autorun=FALSE)
# source(file.choose(),encoding="UTF-8")  # 选择本次完整R脚本
# PA_SHAP_REDRAW <- pats_replot_combined(file.choose()) # 选择原SHAP结果RDS
# PA_SHAP_REDRAW$output_dir  # 新输出文件夹
#
# 【可选调整】
# options(pa.tabshap.axis_title_size=14,pa.tabshap.feature_label_size=12,
#         pa.tabshap.bee_point_size=2.5,pa.tabshap.dependence_point_size=4,
#         pa.tabshap.dependence_panel_scale=.8,pa.tabshap.dep_hormone_title_size=18)
# C保留原配置中的第二个病例(默认第77例)；前瞻性58例没有第77例，不会自动替换病例。
# 如需指定前瞻性病例，先运行，例如：
# options(pa.tabshap.combined_waterfall_rows=list(Validation=c(18L,77L),
#                                              Prospective=c(18L,50L)))
# 最后一行仅演示可配置方式；默认不选择替代病例。
# A/B总览、C病例、D-J七激素依赖图、K交互网络；此前极值显示筛选保持不变。
# 完整建模/SHAP计算接口保留；只重绘优先使用上述入口。
# TabPFN V2 / tabpfn==9.1.0；冻结模型、背景、预处理和SHAP数值计算不变。
# 自包含脚本：保留原SHAP全部图形函数，不需source旧SHAP或建模脚本。
# 本文件总是分别解释两个队列；此前pa.tabshap.cohort选项不限制本文件。
#
# 【RStudio运行：独立Background Job，无需Restart R】
# options(pa.tabshap.autorun=TRUE,
#         pa.tabshap.background=TRUE,
#         pa.tabshap.output="",
#         pa.tabshap.background_n=100L,
#         pa.tabshap.seed=123L,
#         pa.tabshap.rows=NULL)
# source(file.choose(),encoding="UTF-8")  # 选择本文件
#
# 若内存无PA17_RESULTS，选择主分析完整结果（不要选择模型bundle或R脚本）：
# PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds
# 仅原路径失效时，提示选择原280例CSV及TabPFN_bundle.rds。
# 前瞻性58例来自原结果$prospective_raw，逐例核对原冻结预测概率和结局顺序。
#
# 【可选路径】
# options(pa.tabshap.results_rds="/绝对路径/主分析完整结果.rds",
#         pa.tabshap.input="/绝对路径/原280例.csv",
#         pa.tabshap.model_dir="/绝对路径/02_17Models_CV5x20_ABscore/models",
#         pa.tabshap.python="/path/to/study-python/bin/python")
# pa.tabshap.output=""自动在models同级新建双队列目录，也可指定新绝对路径。
#
# 【主要选项】
# options(pa.tabshap.query_batch=512L,pa.tabshap.dpi=600L,pa.tabshap.font="sans")
# options(pa.tabshap.comparison_boot=1000L) # 只对已算好的SHAP患者行重抽样；0关闭
# options(pa.tabshap.cohort_plots=TRUE)    # 保留两组各自原有全套图
# options(pa.tabshap.waterfall_row=19L)    # 两组各自的预设病例行号
# options(pa.tabshap.rows=c(1L,2L))        # 可选预览，使用独立_Preview目录
# 正式解释全部患者请恢复rows=NULL。
# 非RStudio可设background=FALSE，在原9.1.0环境的独立R会话运行。
# background选项控制运行进程，不是SHAP背景数据的选项。
#
# 【后台完成后读取】
# PA_TABPFN_SHAP_BOTH <- pats_read_both_background()
# PA_TABPFN_SHAP_BOTH$comparison$table
# PA_TABPFN_SHAP_BOTH$Validation$S  # 84x7
# PA_TABPFN_SHAP_BOTH$Prospective$S # 58x7
#
# 【不启动Python，仅重绘数值结果】
# options(pa.tabshap.autorun=FALSE)
# source(file.choose(),encoding="UTF-8")
# pats_replot_both("/双队列目录/TabPFN_SHAP_Both_Cohorts_Results.rds")
#
# 方法：原196例上下文、预处理、权重、超参数冻结；解释Pr(Result=1/Yes)概率。
# 训练背景只抽取一次，默认100例、seed123；两组背景患者、矩阵及baseline完全相同。
# v_x(S)=mean_b f(x_S,b_{-S})，7变量穷举128联盟；精确性相对于有限背景。
# 缓存联盟后做exact KernelSHAP，并由解析Shapley公式核对；交互复用相同缓存。
# 两组使用各自Mean|SHAP|，不比较贡献总和；主比较共同按验证组顺序展示全部7变量。
# 比较蜂群图使用共同横轴及变量颜色范围；58例不参与背景选择、拟合或调参。
# 条件bootstrap只重抽已有SHAP患者行，不是模型bootstrap内部验证。
# 相关甾体的边际替换可能产生罕见组合；SHAP及交互不代表因果或独立效应。
# 默认142*126*100=1,789,200个混合查询行，可能较久；每位患者保存检查点供续跑。
# 图形保留原有重要性、蜂群、热图、依赖、个例、交互、A-L合图；PDF+600dpi PNG。
# 输出：01_Validation84、02_Prospective58、03_Cohort_Comparison及共同背景审计。
# https://modeloriented.github.io/kernelshap/reference/kernelshap.html
# https://shap.readthedocs.io/en/latest/example_notebooks/api_examples/plots/bar.html
# https://arxiv.org/abs/1802.03888
# =============================================================================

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
  pk<-c("ggplot2","patchwork","jsonlite","kernelshap",if(python)"reticulate")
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
    result_path <- pats_choose(cfg$results_rds, "请选择17模型完整结果RDS。", "\\.rds$")
    result <- readRDS(result_path)
  }
  if (is.null(result) && exists("PA17_RESULTS", envir = .GlobalEnv, inherits = FALSE))
    result <- get("PA17_RESULTS", envir = .GlobalEnv)
  if (is.null(result)) {
    result_path <- pats_choose("", "请选择17模型完整结果RDS（不是单个TabPFN_bundle，也不是R脚本）。", "\\.rds$")
    result <- readRDS(result_path)
  }
  needed <- c("config", "features", "split", "predictions", "model_dir", "fingerprint")
  if (!is.list(result) || !all(needed %in% names(result))) stop("不是匹配的PA17完整结果对象。")
  if (!identical(result$config$tabpfn_version, "V2") || !identical(result$config$tabpfn_package_version, "9.1.0"))
    stop("本脚本要求原主分析为TabPFN V2 / tabpfn9.1.0。")
  features <- as.character(result$features)
  if (length(features) != 7L || anyDuplicated(features) || !setequal(features, PATS_FEATURES))
    stop("原最终模型不是本次指定的7变量；不能把其他模型当作该模型验证。")
  model_dir <- cfg$model_dir
  candidates <- c(result$model_dir, file.path(result$output_dir, "models"),
    if (nzchar(result_path)) file.path(dirname(result_path), "02_17Models_CV5x20_ABscore", "models"))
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
      "。请使用原17模型环境；或明确设置pa.tabshap.strict_versions=FALSE并报告该差异。")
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
pats_chunks <- function(predict_fun,X,batch) {
  X<-as.matrix(X);n<-nrow(X)
  if(!n)return(numeric())
  out<-numeric(n)
  for(start in seq.int(1L,n,by=batch)) {
    ix<-seq.int(start,min(start+batch-1L,n));out[ix]<-pats_prob(predict_fun(X[ix,,drop=FALSE]),length(ix))
  }
  out
}
pats_log <- function(cfg,...) {
  z<-paste0(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"  ",paste0(...,collapse=""))
  message(z);cat(z,"\n",file=file.path(cfg$output,"Run_log.txt"),append=TRUE)
}
pats_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")

# 检查分批预测能否解释同一个逐行函数；不通过时不继续计算百万行。
pats_audit_predictor <- function(ctx,predict_fun,bg) {
  cfg<-ctx$config
  p84<-pats_prob(predict_fun(ctx$X_test),84L)
  diff84<-max(abs(p84-ctx$expected_test))
  if(diff84>cfg$reload_tolerance)stop("84例冻结模型重载概率不一致；最大差=",signif(diff84,6),"。未开始SHAP。")
  pc<-pats_prob(predict_fun(ctx$X_cohort),nrow(ctx$X_cohort))
  if(max(abs(pc-ctx$expected_cohort))>cfg$reload_tolerance)stop("解释队列冻结预测与主分析不一致。")
  q<-unique(round(seq(1,nrow(ctx$X),length.out=min(8L,nrow(ctx$X)))))
  real<-ctx$X[q,,drop=FALSE]
  mixed<-bg
  mixed[,1L]<-real[1L,1L]
  probe<-rbind(real,bg,mixed)
  reference<-pats_chunks(predict_fun,probe,cfg$query_batch)
  altbatch<-max(1L,min(17L,cfg$query_batch))
  alt<-pats_chunks(predict_fun,probe,altbatch)
  reverse_order<-rev(seq_len(nrow(probe)))
  reversed<-pats_chunks(predict_fun,probe[reverse_order,,drop=FALSE],cfg$query_batch)[order(reverse_order)]
  singleton<-pats_chunks(predict_fun,real,1L)
  repeat_p<-pats_chunks(predict_fun,probe,cfg$query_batch)
  bg_alone<-pats_chunks(predict_fun,bg,cfg$query_batch)
  real_expected<-ctx$expected_explain[q]
  d<-data.frame(Check=c("Frozen84_reload","Explanation_cohort_reload","Query_batch_alternative",
    "Query_reversed_order","Single_query_vs_saved","Query_repeat","Background_vs_mixed_batch"),
    MaxAbsDifference=c(diff84,max(abs(pc-ctx$expected_cohort)),max(abs(reference-alt)),
      max(abs(reference-reversed)),max(abs(singleton-real_expected)),max(abs(reference-repeat_p)),
      max(abs(bg_alone-reference[length(q)+seq_len(nrow(bg))]))),
    Tolerance=c(rep(cfg$reload_tolerance,2L),rep(cfg$batch_tolerance,5L)))
  d$Pass<-d$MaxAbsDifference<=d$Tolerance
  pats_csv(d,file.path(cfg$output,"Frozen_and_QueryBatch_Audit.csv"))
  if(!all(d$Pass))stop("查询分批/顺序改变了模型预测，不能按当前协议解释同一冻结函数。请检查审计CSV；未开始SHAP。不要放宽阈值掩盖实质差异。")
  list(audit=d,probability=pc[ctx$cohort_rows],p84=p84,background_probability=bg_alone)
}

# ---- 全联盟精确SHAP和SHAP interaction -----------------------------------------
pats_coalitions <- function(features) {
  p<-length(features);ids<-0:(2^p-1L)
  z<-vapply(seq_len(p),function(j)as.integer(bitwAnd(ids,bitwShiftL(1L,j-1L))!=0L),integer(length(ids)))
  colnames(z)<-features;rownames(z)<-as.character(ids)
  list(id=ids,Z=z,size=rowSums(z),p=p)
}

pats_game_values <- function(x,bg,predict_fun,batch,baseline,prediction,coal) {
  # 此处x/bg均已应用同一冻结预处理。只替换查询行，原196例上下文从未改动。
  B<-nrow(bg);K<-nrow(coal$Z);v<-numeric(K);v[1L]<-baseline;v[K]<-prediction
  middle<-seq.int(2L,K-1L)
  # 逐个小块创建混合查询矩阵，避免一次分配全部84人的约百万行。
  coal_per_block<-max(1L,as.integer(floor(batch/B)))
  for(start in seq.int(1L,length(middle),by=coal_per_block)) {
    at<-middle[seq.int(start,min(start+coal_per_block-1L,length(middle)))]
    newx<-bg[rep(seq_len(B),times=length(at)),,drop=FALSE]
    for(k in seq_along(at)) {
      active<-which(coal$Z[at[k],]==1L)
      if(length(active))newx[(k-1L)*B+seq_len(B),active]<-
        matrix(rep(as.numeric(x[active]),each=B),nrow=B)
    }
    pr<-pats_chunks(predict_fun,newx,batch)
    v[at]<-colMeans(matrix(pr,nrow=B))
  }
  if(any(!is.finite(v)))stop("联盟值含非有限数值。")
  v
}

pats_exact_values <- function(v,coal,tolerance=1e-8) {
  p<-coal$p;z<-coal$Z;k<-coal$size;ids<-coal$id;phi<-numeric(p)
  for(j in seq_len(p)) {
    ix<-which(z[,j]==0L);sj<-bitwShiftL(1L,j-1L)
    w<-factorial(k[ix])*factorial(p-k[ix]-1L)/factorial(p)
    phi[j]<-sum(w*(v[ids[ix]+sj+1L]-v[ix]))
  }
  # 缓存值等价于原有限背景游戏。对二元mask游戏做精确KernelSHAP，无新增模型调用。
  lookup<-function(object,X,...) {
    X<-as.matrix(X)
    if(any(!is.finite(X))||any(X!=0&X!=1))stop("KernelSHAP缓存查询不是0/1 mask。")
    as.numeric(object[as.integer(X%*%2^(seq_len(ncol(X))-1L))+1L])
  }
  one<-matrix(1,nrow=1,ncol=p,dimnames=list(NULL,colnames(z)))
  zero<-one*0
  ks<-kernelshap::kernelshap(object=v,X=one,bg_X=zero,pred_fun=lookup,exact=TRUE,verbose=FALSE)
  s<-as.numeric(ks$S[1L,])
  err<-max(abs(phi-s))
  if(err>tolerance||abs(ks$baseline-v[1L])>tolerance)stop("KernelSHAP与解析Shapley值不一致。")
  I<-matrix(0,p,p,dimnames=list(colnames(z),colnames(z)))
  for(i in seq_len(p-1L))for(j in seq.int(i+1L,p)) {
    ix<-which(z[,i]==0L&z[,j]==0L);si<-bitwShiftL(1L,i-1L);sj<-bitwShiftL(1L,j-1L)
    w<-factorial(k[ix])*factorial(p-k[ix]-2L)/(2*factorial(p-1L))
    delta<-v[ids[ix]+si+sj+1L]-v[ids[ix]+si+1L]-v[ids[ix]+sj+1L]+v[ix]
    I[i,j]<-I[j,i]<-sum(w*delta)
  }
  diag(I)<-s-rowSums(I);names(s)<-colnames(z)
  add_error<-abs(v[1L]+sum(s)-tail(v,1L));int_error<-max(abs(rowSums(I)-s))
  if(add_error>tolerance||int_error>tolerance||max(abs(I-t(I)))>tolerance)
    stop("SHAP加和或交互对称/行和检查失败。")
  list(S=s,interaction=I,kernelshap=ks,kernel_formula_error=err,
    additivity_error=add_error,interaction_error=int_error)
}

pats_compute <- function(ctx,predict_fun,model_info,versions,version_mismatches=character()) {
  cfg<-ctx$config
  dir.create(cfg$output,recursive=TRUE,showWarnings=FALSE)
  checkpoint_dir<-file.path(cfg$output,"checkpoints");dir.create(checkpoint_dir,showWarnings=FALSE)
  bg_rows<-ctx$shared_background_training_rows
  if(is.null(bg_rows))bg_rows<-pats_both_seed(cfg$seed,sample.int(196L,cfg$background_n,replace=FALSE))
  if(length(bg_rows)!=cfg$background_n||anyNA(bg_rows)||anyDuplicated(bg_rows)||
    any(bg_rows<1L|bg_rows>196L)||any(bg_rows!=as.integer(bg_rows)))stop("共同训练背景行号非法。")
  bg_rows<-as.integer(bg_rows);bg<-ctx$X_train[bg_rows,,drop=FALSE]
  # 指纹不含dpi/字体/行19等纯绘图选项，便于同一数值结果重绘；包含代码和分批协议。
  manifest<-list(code=PATS_CODE_VERSION,parent=ctx$parent_fingerprint,input_md5=ctx$input_md5,
    native_md5=unname(tools::md5sum(ctx$native)),weight_sha256=model_info$sha256,
    prep=ctx$prep,features=ctx$features,cohort=cfg$cohort,cohort_rows=ctx$cohort_rows,
    source_rows=ctx$source_rows,X=ctx$X,display=ctx$display,background_rows=ctx$train_rows[bg_rows],
    background=bg,shared_background_id=ctx$shared_background_id,
    kernelshap_version=as.character(utils::packageVersion("kernelshap")),query_batch=cfg$query_batch,versions=versions,
    engine_hash=pats_hash(list(body(pats_game_values),body(pats_exact_values),body(pats_chunks))))
  fingerprint<-pats_hash(manifest);manifest_file<-file.path(cfg$output,"SHAP_manifest.rds")
  if(file.exists(manifest_file)) {
    old<-readRDS(manifest_file)
    if(!identical(old$fingerprint,fingerprint))stop("输出目录已有不同数值配置/数据/模型的SHAP结果。请指定新的pa.tabshap.output，避免混用。")
  } else pats_atomic(list(fingerprint=fingerprint,manifest=manifest),manifest_file)
  pats_csv(data.frame(BackgroundRow=seq_along(bg_rows),TrainingRow=bg_rows,
    SourceRow=ctx$train_rows[bg_rows],ctx$x_train[bg_rows,,drop=FALSE]),
    file.path(cfg$output,"Background_Training_Only.csv"))
  audit<-ctx$shared_predictor_audit
  if(is.null(audit))audit<-pats_audit_predictor(ctx,predict_fun,bg)
  base<-mean(audit$background_probability)
  pats_log(cfg,"冻结84例/解释队列重载及查询批次核对通过；背景n=",nrow(bg),"；基线=",signif(base,7))
  n<-nrow(ctx$X);p<-ncol(ctx$X);coal<-pats_coalitions(ctx$features)
  S<-matrix(NA_real_,n,p,dimnames=list(NULL,ctx$features))
  I<-array(NA_real_,c(n,p,p),dimnames=list(NULL,ctx$features,ctx$features))
  games<-matrix(NA_real_,n,2^p,dimnames=list(NULL,paste0("mask",coal$id)))
  audit_rows<-vector("list",n);ks_objects<-vector("list",n);start_time<-Sys.time();reused<-0L;completed_new<-0L
  pats_log(cfg,"开始精确KernelSHAP：",n,"例×126个中间联盟×",nrow(bg),"背景行；不重新fit模型。")
  for(i in seq_len(n)) {
    file<-file.path(checkpoint_dir,sprintf("patient_%03d.rds",ctx$cohort_rows[i]))
    saved<-if(isTRUE(cfg$resume)&&file.exists(file))readRDS(file)else NULL
    if(!is.null(saved)) {
      if(!identical(saved$fingerprint,fingerprint)||saved$source_row!=ctx$source_rows[i])stop("患者检查点与主指纹不符。")
      v<-saved$v;r<-saved$result;reused<-reused+1L
      if(abs(v[1L]-base)>cfg$batch_tolerance||abs(tail(v,1L)-audit$probability[i])>cfg$reload_tolerance)
        stop("续跑时基线或患者概率发生变化；请检查环境。")
    } else {
      v<-pats_game_values(ctx$X[i,],bg,predict_fun,cfg$query_batch,base,audit$probability[i],coal)
      r<-pats_exact_values(v,coal,cfg$additivity_tolerance)
      pats_atomic(list(fingerprint=fingerprint,source_row=ctx$source_rows[i],v=v,result=r),file)
      completed_new<-completed_new+1L
    }
    S[i,]<-r$S;I[i,,]<-r$interaction;games[i,]<-v;ks_objects[[i]]<-r$kernelshap
    audit_rows[[i]]<-data.frame(CohortRow=ctx$cohort_rows[i],SourceRow=ctx$source_rows[i],
      Probability=audit$probability[i],Baseline=base,SumSHAP=sum(r$S),
      Reconstructed=base+sum(r$S),MaxKernelFormulaError=r$kernel_formula_error,
      AdditivityError=r$additivity_error,InteractionRowSumError=r$interaction_error)
    if(i==1L||i%%5L==0L||i==n) {
      elapsed<-as.numeric(difftime(Sys.time(),start_time,units="mins"))
      eta<-if(completed_new)elapsed/completed_new*(n-i)else NA_real_
      pats_log(cfg,"完成 ",i,"/",n,"；复用=",reused,"；本次分钟=",round(elapsed,2),
        "；剩余估计分钟=",if(is.finite(eta))round(eta,1)else"NA")
    }
  }
  answer<-list(code_version=PATS_CODE_VERSION,config=cfg,features=ctx$features,
    labels=PATS_LABELS[ctx$features],cohort=cfg$cohort,cohort_rows=ctx$cohort_rows,
    source_rows=ctx$source_rows,y=ctx$y_explain,X=ctx$X,display=ctx$display,
    display_imputed=ctx$display_imputed,probability=audit$probability,
    frozen_original_probability=ctx$expected_explain,baseline=base,S=S,S_inter=I,
    coalition_values=games,coalitions=coal,kernelshap=ks_objects,
    background=bg,background_training_rows=bg_rows,background_source_rows=ctx$train_rows[bg_rows],
    shared_background_id=ctx$shared_background_id,
    background_probability=audit$background_probability,model_info=model_info,
    versions=versions,version_mismatches=version_mismatches,prep=ctx$prep,hp=ctx$hp,
    frozen_audit=audit$audit,shap_audit=do.call(rbind,audit_rows),fingerprint=fingerprint,
    output_dir=cfg$output,method="Exact KernelSHAP on the empirical marginal background game",
    scale="Pr(Result=1/Yes); probability",interaction_definition="Off-diagonal SHAP interaction includes factor 1/2; diagonals enforce row sums",
    parent_result=ctx$result_path,parent_fingerprint=ctx$parent_fingerprint)
  # 先保存所有数值，绘图中断时不丢失昂贵的模型查询结果。
  pats_atomic(answer,file.path(cfg$output,"TabPFN_SHAP_Results.rds"))
  pats_export(answer);answer
}

# ---- 数值、方法和审计结果导出 --------------------------------------------------
pats_export <- function(a) {
  out<-a$output_dir;f<-a$features;n<-nrow(a$S)
  info<-data.frame(Cohort=a$cohort,CohortRow=a$cohort_rows,SourceRow=a$source_rows,
    Result=ifelse(a$y==1L,"Yes","No"),Predicted_Probability=a$probability,
    Original_Frozen_Probability=a$frozen_original_probability,Baseline=a$baseline,
    Reconstructed_Probability=a$baseline+rowSums(a$S))
  s<-as.data.frame(a$S);names(s)<-paste0("SHAP_",names(s))
  raw<-a$display;names(raw)<-paste0("Value_",names(raw))
  pats_csv(cbind(info,raw,s),file.path(out,"TabPFN_SHAP_Values_Probability.csv"))
  pats_csv(a$shap_audit,file.path(out,"SHAP_Additivity_Interaction_Audit.csv"))
  imp<-data.frame(Feature=f,Feature_Label=unname(a$labels[f]),MeanAbsSHAP=colMeans(abs(a$S)),
    MeanSHAP=colMeans(a$S),SD_SHAP=apply(a$S,2,stats::sd))
  imp<-imp[order(-imp$MeanAbsSHAP,imp$Feature),,drop=FALSE]
  total<-sum(imp$MeanAbsSHAP);imp$Relative_Importance_Percent<-if(total>0)100*imp$MeanAbsSHAP/total else 0
  pats_csv(imp,file.path(out,"TabPFN_SHAP_Feature_Importance.csv"))
  pairs<-utils::combn(seq_along(f),2L)
  pairsummary<-do.call(rbind,lapply(seq_len(ncol(pairs)),function(k) {
    i<-pairs[1L,k];j<-pairs[2L,k];v<-a$S_inter[,i,j]
    data.frame(Feature1=f[i],Feature2=f[j],Label1=unname(a$labels[f[i]]),Label2=unname(a$labels[f[j]]),
      MeanAbsInteraction=mean(abs(v)),MeanSignedInteraction=mean(v),
      MeanAbsTotalPairContribution=mean(abs(2*v)))
  }))
  pairsummary<-pairsummary[order(-pairsummary$MeanAbsInteraction),,drop=FALSE]
  pats_csv(pairsummary,file.path(out,"TabPFN_SHAP_Interaction_Pair_Summary.csv"))
  pairlong<-do.call(rbind,lapply(seq_len(ncol(pairs)),function(k) {
    i<-pairs[1L,k];j<-pairs[2L,k]
    data.frame(CohortRow=a$cohort_rows,SourceRow=a$source_rows,Feature1=f[i],Feature2=f[j],
      SHAP_Interaction=a$S_inter[,i,j],Total_Pair_Contribution=2*a$S_inter[,i,j])
  }))
  pats_csv(pairlong,file.path(out,"TabPFN_SHAP_Interactions_Per_Patient.csv"))
  pats_csv(cbind(info[,1:3],as.data.frame(a$coalition_values)),file.path(out,"Coalition_Values_128_Per_Patient.csv"))
  pats_csv(data.frame(MaskID=a$coalitions$id,a$coalitions$Z),file.path(out,"Coalition_Mask_Definitions.csv"))
  miss<-which(a$display_imputed,arr.ind=TRUE)
  missing_export<-data.frame(CohortRow=a$cohort_rows[miss[,1L]],SourceRow=a$source_rows[miss[,1L]],
    Feature=f[miss[,2L]],Displayed_Imputed_Value=a$display_imputed[miss]*0)
  if(nrow(miss))missing_export$Displayed_Imputed_Value<-as.matrix(a$display)[miss]
  pats_csv(missing_export,file.path(out,"Missing_Values_Display_Imputation.csv"))
  pk<-c("ggplot2","patchwork","kernelshap","jsonlite","reticulate")
  pats_csv(data.frame(Package=pk,Version=vapply(pk,function(p)if(requireNamespace(p,quietly=TRUE))
    as.character(utils::packageVersion(p))else"not installed",character(1))),file.path(out,"R_Package_Versions.csv"))
  jsonlite::write_json(a$versions,file.path(out,"Python_Package_Versions.json"),pretty=TRUE,auto_unbox=TRUE)
  utils::capture.output(utils::sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
  writeLines(c("PA研究：原冻结TabPFN V2最终7变量模型SHAP分析",paste0("Cohort: ",a$cohort,"; explained n=",n),
    paste0("Features in frozen model order: ",paste(f,collapse=", ")),
    "方法：在固定冻结预测函数上，有限训练背景的经验边际KernelSHAP；7变量穷举128联盟。",
    "仅查询行特征被替换；不重新fit、不重估预处理、不改训练上下文、超参数、权重或阈值。",
    paste0("背景：原196例训练中简单随机抽取",nrow(a$background),"例，seed=",a$config$seed,"；各行等权。"),
    "baseline=背景预测概率的均值，不等同训练集阳性率，也不是自动设0.5。",
    paste0("Baseline probability: ",format(a$baseline,digits=12)),
    "SHAP单位：预测概率的加性贡献；正值提高Pr(Result=1/Yes)，负值降低。",
    "该SHAP解释未阈值化的概率；不对Youden阈值后的0/1标签做SHAP。",
    "f(x)=baseline+sum_j SHAP_j；概率尺度SHAP不是log-odds，不和原生TreeSHAP数值直接混比。",
    "显示变量值为原始浓度单位；缺失值显示为原冻结填补值，位置另存CSV。",
    "依赖图按Result着色仅为描述，结局不参与SHAP计算。按另一变量着色不等于交互估计。",
    "交互网络使用实际穷举计算的SHAP interaction。非对角I_ij含1/2系数，总成对贡献为2I_ij；",
    "I_ii=SHAP_i-sum_{j!=i}I_ij，矩阵对称且行和恢复SHAP_i。网络边宽/色为mean|I_ij|。",
    "网络不表示相关系数、统计显著性或生理因果关系，不据此筛除变量。",
    "背景替换可能产生相关激素中较少见的组合，解释依赖于背景定义。",
    "热图按冻结概率升序（或选定SHAP聚类）；颜色98%分位截断仅影响显示，原值/重要性不截断。",
    "瀑布个例按预设组内行号选择，不根据结局或SHAP结果挑例；全部逐例归因已导出。",
    "SHAP用于解释给定模型，不能代替留出验证或评价模型优劣。84例若参与算法选择应在论文中说明。",
    paste0("TabPFN generation: ",a$model_info$model_version,"; package: ",a$model_info$package_version),
    paste0("Checkpoint: ",a$model_info$path),paste0("Weight SHA-256: ",a$model_info$sha256),
    paste0("Frozen n_estimators: ",a$hp$n_estimators),paste0("Fingerprint: ",a$fingerprint),
    paste0("Core version differences: ",paste(a$version_mismatches,collapse=", ")),
    "主图A-L：A重要性/蜂群组合；B热图；C个例瀑布；D-J七变量依赖；K交互网络；L18-OHF按18-OXOF着色。",
    "另有重要性条形/蜂群、七依赖合图、T着色六依赖、交互矩阵/交互依赖、force和decision图。",
    "参考：https://modeloriented.github.io/kernelshap/reference/kernelshap.html",
    "https://arxiv.org/abs/1802.03888 ; https://docs.priorlabs.ai/capabilities/interpretability"),
    file.path(out,"Analysis_Methods_and_Interpretation.txt"),useBytes=TRUE)
  # shapviz只是可选接口，不为出图强制安装XGBoost等无关依赖。
  if(requireNamespace("shapviz",quietly=TRUE)) {
    sv<-shapviz::shapviz(a$S,X=a$display,baseline=a$baseline,S_inter=a$S_inter)
    pats_atomic(sv,file.path(out,"TabPFN_SHAP_shapviz_Object.rds"))
  }
  invisible(list(importance=imp,pairs=pairsummary,patient_info=info))
}

# ---- 配色、字体、保存 ----------------------------------------------------------
# ---- 2026-10-21 V4：字体/点大小；全部新输出使用独立目录 ------------------------
pats_plot_option <- function(name,default,lower=0,upper=100) {
  value <- getOption(paste0("pa.tabshap.",name),default)
  if(!is.numeric(value)||length(value)!=1L||!is.finite(value)||value<=lower||value>upper)
    stop("绘图选项",name,"须为(",lower,", ",upper,"]内的一个数值。")
  value
}

pats_new_output_root <- function(parent,requested="") {
  # requested仅作为父目录；即使误设为旧结果目录，也只会在其中新建唯一子目录。
  parent <- if(nzchar(requested))path.expand(requested)else path.expand(parent)
  if(file.exists(parent)&&!dir.exists(parent))stop("新输出的父路径不是文件夹：",parent)
  dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(parent))stop("无法创建新输出的父文件夹：",parent)
  parent <- normalizePath(parent,winslash="/",mustWork=TRUE)
  stem <- paste0("SHAP_TabPFN_V2_Top7_Updated_",format(Sys.time(),"%Y%m%d_%H%M%S"))
  for(i in seq_len(10000L)) {
    path <- file.path(parent,paste0(stem,if(i==1L)""else sprintf("_%03d",i)))
    if(!file.exists(path)&&isTRUE(dir.create(path,showWarnings=FALSE)))
      return(normalizePath(path,winslash="/",mustWork=TRUE))
  }
  stop("无法分配唯一的新输出文件夹。")
}

pats_replot_note <- function(root,source_file,mode) {
  d <- data.frame(Item=c("Source_Result_RDS","New_Output_Folder","Plot_Version","Mode",
      "Axis_Title_Size","Feature_Label_Size","Beeswarm_Point_Size","Dependence_Point_Size","Dependence_Panel_Side_Scale",
      "Waterfall_Style","Numerical_Results"),
    Value=c(source_file,root,PATS_PLOT_VERSION,mode,
      pats_plot_option("axis_title_size",14),pats_plot_option("feature_label_size",12),
      pats_plot_option("bee_point_size",2.5),pats_plot_option("dependence_point_size",4),
      pats_plot_option("dependence_panel_scale",.8,upper=1),
      "Adaptive patient-specific arrow waterfall; baseline and prediction retained",
      "Original model, background and SHAP arrays unchanged"))
  pats_csv(d,file.path(root,"Redraw_Output_Provenance.csv"))
}

pats_freshen_prepared_both <- function(z) {
  if(!isTRUE(z$config$output_is_new)) {
    root <- pats_new_output_root(dirname(z$config$output),z$config$output)
    z$config$output <- root;z$config$output_is_new <- TRUE
    for(nm in c("Validation","Prospective")) {
      z$contexts[[nm]]$config$output <- file.path(root,
        if(nm=="Validation")"01_Validation84"else"02_Prospective58")
      z$contexts[[nm]]$config$output_is_new <- TRUE
      dir.create(z$contexts[[nm]]$config$output,recursive=TRUE,showWarnings=FALSE)
    }
  }
  z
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

# 确定性分箱蜂群：仅在y方向展开点，不改变任何SHAP横坐标或变量原始值。
pats_bee_offsets <- function(x,max_width=.29,bins=28L) {
  r<-range(x);span<-diff(r)
  if(span<1e-12)return(rep(0,length(x)))
  g<-pmin(bins,pmax(1L,1L+floor((x-r[1L])/span*(bins-1L))))
  groups<-split(seq_along(x),g);largest<-max(lengths(groups));ans<-numeric(length(x))
  for(ix in groups) {
    ix<-ix[order(x[ix],ix)];m<-length(ix)
    sequence<-c(0,as.vector(rbind(seq_len(ceiling(m/2)), -seq_len(ceiling(m/2)))))[seq_len(m)]
    ans[ix]<-sequence/max(1,ceiling(largest/2))*max_width
  }
  ans
}

pats_global_plots <- function(a,cfg,feature_order=NULL,combined=FALSE) {
  f<-a$features;importance<-colMeans(abs(a$S));ord<-order(importance,decreasing=TRUE);fo<-f[ord]
  if(!is.null(feature_order)) {
    if(!setequal(feature_order,f)||anyDuplicated(feature_order))stop("绘图变量顺序不匹配。")
    fo<-feature_order
  }
  shap_axis<-if(isTRUE(combined))"SHAP value"else"SHAP value (probability)"
  importance_axis<-if(isTRUE(combined))"Mean |SHAP value|"else"Mean |SHAP value| (probability)"
  bar<-data.frame(Feature=f,MeanAbsSHAP=importance,Y=match(f,rev(fo)))
  pbar<-ggplot2::ggplot(bar,ggplot2::aes(x=MeanAbsSHAP,y=Y))+
    ggplot2::geom_col(fill=PATS_ORANGE,width=.68,orientation="y")+
    ggplot2::scale_y_continuous(breaks=seq_along(fo),labels=unname(a$labels[rev(fo)]))+
    ggplot2::labs(x=importance_axis,y=NULL)+pats_theme(cfg)+
    ggplot2::theme(axis.text.y=ggplot2::element_text(face="bold",size=pats_plot_option("feature_label_size",12)))
  long<-do.call(rbind,lapply(f,function(nm) {
    value<-a$display[[nm]];span<-diff(range(value));scaled<-if(span>0)(value-min(value))/span else rep(.5,length(value))
    data.frame(Feature=nm,SHAP=a$S[,nm],Value=scaled,
      Y=match(nm,rev(fo))+pats_bee_offsets(a$S[,nm]))
  }))
  common<-function()list(ggplot2::geom_vline(xintercept=0,linewidth=.35,color="grey50"),
    ggplot2::geom_point(data=long,ggplot2::aes(x=SHAP,y=Y,color=Value),size=pats_plot_option("bee_point_size",2.5,upper=10),alpha=.95),
    ggplot2::scale_color_gradientn(colors=PATS_PALETTE,limits=c(0,1),breaks=c(0,1),labels=c("Low","High"),name="Feature value"),
    ggplot2::scale_y_continuous(breaks=seq_along(fo),labels=unname(a$labels[rev(fo)]),limits=c(.4,length(fo)+.6)),
    ggplot2::labs(x=shap_axis,y=NULL),pats_theme(cfg),
    ggplot2::theme(axis.text.y=ggplot2::element_text(face="bold",size=pats_plot_option("feature_label_size",12)),legend.key.height=grid::unit(9,"mm")),
    if(isTRUE(combined))pats_combined_legend())
  bee<-ggplot2::ggplot()+common()
  limit<-max(abs(a$S));if(limit<1e-10)limit<-.01
  xr<-c(-1.12*limit,1.12*limit);imax<-max(importance);if(imax<1e-12)imax<-1
  scale_bar<-diff(xr)*.82/imax
  bar$xmin<-xr[1L];bar$xmax<-xr[1L]+bar$MeanAbsSHAP*scale_bar
  both<-ggplot2::ggplot()+ggplot2::geom_rect(data=bar,
    ggplot2::aes(xmin=xmin,xmax=xmax,ymin=Y-.30,ymax=Y+.30),fill=PATS_ORANGE,alpha=.28)+common()+
    ggplot2::scale_x_continuous(limits=xr,sec.axis=ggplot2::sec_axis(~(. - xr[1L])/scale_bar,
      name=importance_axis))
  list(bar=pbar,beeswarm=bee,both=both,feature_order=fo)
}

pats_heatmap <- function(a,cfg,feature_order=NULL,combined=FALSE) {
  f<-a$features;fo<-f[order(colMeans(abs(a$S)),decreasing=TRUE)];n<-nrow(a$S)
  if(!is.null(feature_order)) {
    if(!setequal(feature_order,f)||anyDuplicated(feature_order))stop("热图变量顺序不匹配。")
    fo<-feature_order
  }
  ord<-if(cfg$heatmap_order=="cluster"&&n>1L)stats::hclust(stats::dist(a$S),method="complete")$order else order(a$probability,seq_len(n))
  heat<-do.call(rbind,lapply(fo,function(nm)data.frame(Instance=seq_len(n),Feature=nm,SHAP=a$S[ord,nm])))
  limit<-as.numeric(stats::quantile(abs(heat$SHAP),cfg$color_clip,names=FALSE))
  if(!is.finite(limit)||limit<=0)limit<-max(abs(heat$SHAP))
  if(!is.finite(limit)||limit<=0)limit<-.01
  heat$SHAP_plot<-pmax(-limit,pmin(limit,heat$SHAP))
  heat$Feature<-factor(heat$Feature,levels=rev(fo));xl<-c(.5,n+.5)
  ys<-function()ggplot2::scale_y_discrete(limits=rev(fo),labels=function(x)unname(a$labels[x]),
    expand=ggplot2::expansion(add=.5),drop=FALSE)
  grad<-function()ggplot2::scale_fill_gradient2(low=PATS_NEG,mid="white",high=PATS_POS,
    midpoint=0,limits=c(-limit,limit),guide="none")
  top<-ggplot2::ggplot(data.frame(Instance=seq_len(n),fx=a$probability[ord]),ggplot2::aes(Instance,fx))+
    ggplot2::geom_line(color="black",linewidth=.55)+
    ggplot2::scale_x_continuous(limits=xl,expand=c(0,0))+
    ggplot2::scale_y_continuous(limits=c(0,1),breaks=c(0,.5,1))+
    ggplot2::labs(x=NULL,y=expression(f(x)))+ggplot2::theme_minimal(base_size=11,base_family=cfg$font)+
    ggplot2::theme(axis.title=ggplot2::element_text(face="bold",size=pats_plot_option("axis_title_size",14)),
      panel.grid=ggplot2::element_blank(),axis.text.x=ggplot2::element_blank(),
      axis.ticks.x=ggplot2::element_blank(),axis.text.y=ggplot2::element_text(size=8,color="black"),
      plot.margin=ggplot2::margin(3,0,0,5))
  hp<-ggplot2::ggplot(heat,ggplot2::aes(Instance,Feature,fill=SHAP_plot))+
    ggplot2::geom_tile(width=1,height=.96)+ys()+grad()+
    ggplot2::scale_x_continuous(limits=xl,breaks=pretty(c(1,n),n=5),expand=c(0,0))+
    ggplot2::labs(x="Instances",y=NULL)+pats_theme(cfg)+
    ggplot2::theme(panel.grid=ggplot2::element_blank(),panel.border=ggplot2::element_blank(),
      plot.margin=ggplot2::margin(0,0,4,5))
  bar<-data.frame(Feature=f,Importance=colMeans(abs(a$S)))
  bp<-ggplot2::ggplot(bar,ggplot2::aes(Importance,Feature))+ggplot2::geom_col(fill=PATS_ORANGE,width=.70)+ys()+
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(0,.05)))+ggplot2::labs(x=NULL,y=NULL)+
    ggplot2::theme_void()+ggplot2::theme(plot.margin=ggplot2::margin(0,0,4,0))
  edges<-seq(-limit,limit,length.out=301L)
  leg<-data.frame(lo=head(edges,-1L),hi=tail(edges,-1L));leg$val<-(leg$lo+leg$hi)/2
  lp<-ggplot2::ggplot(leg)+ggplot2::geom_rect(ggplot2::aes(xmin=.93,xmax=1.07,ymin=lo,ymax=hi,fill=val))+
    ggplot2::annotate("rect",xmin=.93,xmax=1.07,ymin=-limit,ymax=limit,fill=NA,color="black",linewidth=.25)+grad()+
    ggplot2::scale_y_continuous(position="right",limits=c(-1.45*limit,1.45*limit),
      breaks=c(-limit,0,limit),labels=function(x)format(x,digits=2,trim=TRUE),expand=c(0,0))+
    ggplot2::scale_x_continuous(limits=c(.91,1.24),expand=c(0,0))+
    ggplot2::labs(x=NULL,y="SHAP value (probability)")+ggplot2::theme_void(base_size=10,base_family=cfg$font)+
    ggplot2::theme(axis.text.y.right=ggplot2::element_text(size=8,color="black",margin=ggplot2::margin(l=1)),
      axis.ticks.y.right=ggplot2::element_line(linewidth=.25),axis.ticks.length.y.right=grid::unit(1,"mm"),
      axis.title.y.right=ggplot2::element_text(face="bold",size=pats_plot_option("axis_title_size",14),angle=90,margin=ggplot2::margin(l=1)),
      plot.margin=ggplot2::margin(0,0,4,0))
  if(isTRUE(combined)) {
    # 参考图样式：顶部f(x)曲线显示0、0.25、0.50、0.75、1.00及浅灰横线。
    top_y_scale<-top$scales$get_scales("y");top_y_scale$breaks<-seq(0,1,.25)
    top<-top+ggplot2::theme(panel.grid.major.y=ggplot2::element_line(color="grey92",linewidth=.3))
    hp<-hp+ggplot2::theme(axis.text.y=ggplot2::element_text(size=pats_plot_option("feature_label_size",12),face="bold",color="black"))
    lp<-lp+ggplot2::labs(y="SHAP value")
  }
  pats_csv(data.frame(DisplayInstance=seq_len(n),CohortRow=a$cohort_rows[ord],SourceRow=a$source_rows[ord],
    Probability=a$probability[ord]),file.path(cfg$output,"Heatmap_Patient_Order.csv"))
  patchwork::wrap_plots(A=top,B=hp,C=bp,D=lp,design="A##\nBCD",widths=c(8.8,.45,.70),heights=c(1.05,5.5))
}

pats_dependence <- function(a,feature,cfg,color_feature=NULL,interaction=FALSE) {
  d<-data.frame(Value=a$display[[feature]],SHAP=a$S[,feature],Result=factor(ifelse(a$y==1L,"Yes","No"),levels=c("No","Yes")))
  if(!is.null(color_feature))d$ColorValue<-a$display[[color_feature]]
  if(isTRUE(interaction))d$SHAP<-a$S_inter[,feature,color_feature]
  p<-ggplot2::ggplot(d,ggplot2::aes(Value,SHAP))+
    ggplot2::geom_hline(yintercept=0,linetype="dashed",color="grey50",linewidth=.4)
  if(is.null(color_feature))p<-p+ggplot2::geom_point(ggplot2::aes(color=Result),size=pats_plot_option("dependence_point_size",4,upper=10),alpha=1)+
    ggplot2::scale_color_manual(name="Result",values=c(No=PATS_NEG,Yes=PATS_POS),drop=FALSE)
  else p<-p+ggplot2::geom_point(ggplot2::aes(color=ColorValue),size=pats_plot_option("dependence_point_size",4,upper=10),alpha=1)+
    ggplot2::scale_color_gradientn(colors=PATS_PALETTE,name=unname(a$labels[color_feature]))
  p<-p+ggplot2::labs(x=unname(a$labels[feature]),
    y=if(isTRUE(interaction))"SHAP interaction (probability)"else"SHAP value (probability)")+pats_theme(cfg)
  if(is.null(color_feature)) {
    inside<-ggplot2::theme(legend.background=ggplot2::element_rect(fill=scales::alpha("white",.85),color="grey70",linewidth=.3),
      legend.margin=ggplot2::margin(3,3,3,3),legend.key.size=grid::unit(4,"mm"))
    if(utils::packageVersion("ggplot2")>="3.5.0")inside<-inside+
      ggplot2::theme(legend.position="inside",legend.position.inside=c(.97,.54),legend.justification.inside=c(1,.5))
    else inside<-inside+ggplot2::theme(legend.position=c(.97,.54),legend.justification=c(1,.5))
    p<-p+inside
  }
  p
}

pats_waterfall <- function(a,cfg,row,combined=FALSE) {
  f<-a$features;s<-a$S[row,];ord<-order(abs(s),decreasing=TRUE);f<-f[ord];s<-s[ord];p<-length(s)
  cumulative<-c(a$baseline,a$baseline+cumsum(s))
  d<-data.frame(Feature=f,Value=vapply(f,function(nm)a$display[[nm]][row],numeric(1)),
    SHAP=s,Start=head(cumulative,-1L),End=tail(cumulative,-1L),Y=p+1L-seq_len(p))
  d$Direction<-ifelse(d$SHAP>=0,"Increase","Decrease")
  d$Label<-paste0(unname(a$labels[d$Feature]),if(isTRUE(combined))"="else" = ",
    trimws(formatC(d$Value,format="fg",digits=4)))
  totals<-data.frame(Y=c(p+1L,0L),Value=c(a$baseline,a$probability[row]),Label=c("Baseline", "Prediction"))
  span<-diff(range(c(0,cumulative,a$probability[row])));if(span<1e-6)span<-1
  d$Text<-sprintf("%+.3f",d$SHAP)
  g<-ggplot2::ggplot()+
    ggplot2::geom_col(data=totals,ggplot2::aes(x=Value,y=Y),fill="grey70",width=.65,orientation="y")+
    ggplot2::geom_rect(data=d,ggplot2::aes(xmin=pmin(Start,End),xmax=pmax(Start,End),
      ymin=Y-.32,ymax=Y+.32,fill=Direction),color=NA)+
    ggplot2::geom_segment(data=d,ggplot2::aes(x=End,xend=End,y=Y-.32,yend=Y-.68),
      linewidth=.3,linetype="dotted",color="grey55")+
    ggplot2::geom_text(data=d,ggplot2::aes(x=(Start+End)/2,y=Y,label=Text),size=2.9,color="black")+
    ggplot2::geom_text(data=totals,ggplot2::aes(x=Value,y=Y,label=sprintf("%.3f",Value)),
      hjust=-.15,size=3.1)+
    ggplot2::scale_fill_manual(values=c(Increase=PATS_POS,Decrease=PATS_NEG),guide="none")+
    ggplot2::scale_y_continuous(breaks=0:(p+1L),labels=c("Prediction",rev(d$Label),"Baseline"),expand=ggplot2::expansion(add=.6))+
    (if(isTRUE(combined))ggplot2::scale_x_continuous(breaks=seq(.4,1,.1),
      labels=function(x)sprintf("%.1f",x),expand=c(0,0))else
      ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.03,.13))))+
    ggplot2::labs(x="Predicted probability of Result = Yes",y=NULL,
      subtitle=paste0("Cohort row ",a$cohort_rows[row],"; source row ",a$source_rows[row]))+
    pats_theme(cfg)+ggplot2::theme(axis.text.y=ggplot2::element_text(size=9),panel.grid.major.y=ggplot2::element_blank(),
      plot.subtitle=ggplot2::element_text(size=9))
  g
}

pats_network <- function(a,cfg) {
  f<-a$features;p<-length(f);imp<-colMeans(abs(a$S))
  # 长标签放到圆的顶部，尽量避免与图框和其他标签重叠。
  order_f<-c("Androstenedione",setdiff(c("A18OHF","T","A18OXOF","Cortisone","A18OHB","A18OH11DOX"),"Androstenedione"))
  angle<-pi/2-seq(0,2*pi,length.out=p+1L)[seq_len(p)]
  node<-data.frame(Feature=order_f,X=cos(angle),Y=sin(angle),Importance=imp[order_f])
  node$Label<-unname(a$labels[node$Feature]);node$LX<-node$X*1.26;node$LY<-node$Y*1.23
  pairs<-utils::combn(seq_len(p),2L)
  ed<-do.call(rbind,lapply(seq_len(ncol(pairs)),function(k) {
    i<-pairs[1L,k];j<-pairs[2L,k];ii<-match(f[i],node$Feature);jj<-match(f[j],node$Feature)
    data.frame(X=node$X[ii],Y=node$Y[ii],Xend=node$X[jj],Yend=node$Y[jj],
      Weight=mean(abs(a$S_inter[,i,j])))
  }))
  # 全部21对均保留；不以随意P值或相关性决定是否画边。0交互不画线。
  ed<-ed[ed$Weight>1e-14,,drop=FALSE]
  g<-ggplot2::ggplot()+ggplot2::geom_segment(data=ed,ggplot2::aes(x=X,y=Y,xend=Xend,yend=Yend,
    linewidth=Weight,color=Weight),alpha=.72)+
    ggplot2::scale_color_gradient(low="#ead7f6",high="#8e24aa",name="Mean |interaction|",guide=ggplot2::guide_colorbar(order=2))+
    ggplot2::scale_linewidth_continuous(range=c(.4,3),guide="none")+
    ggplot2::geom_point(data=node,ggplot2::aes(X,Y,size=Importance,fill=Importance),shape=21,color="#d1ad28",stroke=.4)+
    ggplot2::scale_fill_gradient(low="#fff7bc",high=PATS_POS,name="Mean |SHAP|",guide=ggplot2::guide_colorbar(order=1))+
    ggplot2::scale_size_continuous(range=c(8,20),guide="none")+
    ggplot2::geom_text(data=node,ggplot2::aes(LX,LY,label=Label),size=3.4,color="black")+
    ggplot2::coord_fixed(xlim=c(-1.65,1.65),ylim=c(-1.48,1.47),clip="off")+
    ggplot2::theme_void(base_family=cfg$font)+ggplot2::theme(legend.position="bottom",
      legend.title=ggplot2::element_text(size=8),legend.text=ggplot2::element_text(size=7),
      legend.key.width=grid::unit(11,"mm"),legend.key.height=grid::unit(2,"mm"),
      plot.margin=ggplot2::margin(8,7,2,7),plot.background=ggplot2::element_rect(fill="white",color=NA))
  g
}

pats_interaction_matrix <- function(a,cfg) {
  f<-a$features;p<-length(f)
  d<-expand.grid(F1=f,F2=f,stringsAsFactors=FALSE)
  d$Value<-vapply(seq_len(nrow(d)),function(k)mean(abs(a$S_inter[,d$F1[k],d$F2[k]])),numeric(1))
  d$F1<-factor(d$F1,levels=f);d$F2<-factor(d$F2,levels=rev(f))
  ggplot2::ggplot(d,ggplot2::aes(F1,F2,fill=Value))+ggplot2::geom_tile(color="white",linewidth=.45)+
    ggplot2::geom_text(ggplot2::aes(label=sprintf("%.3f",Value)),size=3)+
    ggplot2::scale_fill_gradient(low="white",high="#8e24aa",name="Mean |interaction|")+
    ggplot2::scale_x_discrete(labels=function(x)unname(a$labels[x]))+
    ggplot2::scale_y_discrete(labels=function(x)unname(a$labels[x]))+
    ggplot2::coord_equal()+ggplot2::labs(x=NULL,y=NULL,
      caption="Diagonal: main effect; off diagonal: half of the total pair contribution.")+
    pats_theme(cfg)+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1),panel.grid=ggplot2::element_blank())
}

pats_force <- function(a,cfg,row) {
  ord<-order(abs(a$S[row,]),decreasing=TRUE);f<-a$features[ord];s<-a$S[row,ord]
  cumulative<-c(a$baseline,a$baseline+cumsum(s));d<-data.frame(Feature=f,
    Start=head(cumulative,-1L),End=tail(cumulative,-1L),SHAP=s)
  d$Label<-ifelse(abs(s)>=.025,paste0(unname(a$labels[f]),"\n",sprintf("%+.3f",s)),"")
  d$Direction<-ifelse(s>=0,"Increase","Decrease")
  ggplot2::ggplot(d)+ggplot2::geom_rect(ggplot2::aes(xmin=pmin(Start,End),xmax=pmax(Start,End),
    ymin=0,ymax=1,fill=Direction),color="white",linewidth=.4,alpha=.9)+
    ggplot2::geom_text(ggplot2::aes(x=(Start+End)/2,y=.5,label=Label),size=3)+
    ggplot2::geom_vline(xintercept=c(a$baseline,a$probability[row]),linetype="dashed",color="grey40",linewidth=.4)+
    ggplot2::scale_fill_manual(values=c(Increase=PATS_POS,Decrease=PATS_NEG),name="Contribution")+
    ggplot2::scale_y_continuous(limits=c(-.15,1.15),breaks=NULL)+
    ggplot2::labs(x="Cumulative probability contribution",y=NULL,
      subtitle=sprintf("Cohort row %d: baseline = %.3f; f(x) = %.3f",a$cohort_rows[row],a$baseline,a$probability[row]))+
    pats_theme(cfg)+ggplot2::theme(legend.position="bottom",panel.grid=ggplot2::element_blank())
}

pats_decision <- function(a,cfg,by_result=FALSE) {
  f<-a$features;fo<-f[order(colMeans(abs(a$S)),decreasing=TRUE)];n<-nrow(a$S);p<-length(f)
  d<-do.call(rbind,lapply(seq_len(n),function(i)data.frame(Patient=i,Step=0:p,
    Probability=c(a$baseline,a$baseline+cumsum(a$S[i,fo])),
    Predicted=a$probability[i],Result=ifelse(a$y[i]==1L,"Yes","No"))))
  g<-ggplot2::ggplot(d,ggplot2::aes(x=Probability,y=Step,group=Patient))+
    ggplot2::geom_vline(xintercept=a$baseline,linetype="dashed",color="grey50",linewidth=.4)
  if(by_result)g<-g+ggplot2::geom_path(ggplot2::aes(color=Result),alpha=.5,linewidth=.45)+
    ggplot2::scale_color_manual(values=c(No=PATS_NEG,Yes=PATS_POS),name="Result")
  else g<-g+ggplot2::geom_path(ggplot2::aes(color=Predicted),alpha=.55,linewidth=.45)+
    ggplot2::scale_color_gradientn(colors=PATS_PALETTE,limits=c(0,1),name="Predicted\nprobability")
  g+ggplot2::scale_y_continuous(breaks=0:p,labels=c("Baseline",unname(a$labels[fo])))+
    ggplot2::labs(x="Cumulative predicted probability",y=NULL)+pats_theme(cfg)
}

pats_panel <- function(p,letter) patchwork::wrap_elements(full=p)+ggplot2::labs(tag=letter)+
  ggplot2::theme(plot.tag=ggplot2::element_text(family="serif",face="bold",size=22),
    plot.tag.position=c(0,1),plot.margin=ggplot2::margin(8,5,4,10))

# ---- 2026-10-21 Combined图修改：仅改变显示，不改变模型/背景/SHAP数值 ------------
PATS_PLOT_VERSION <- "2026-10-21-combined-shared-squares-compact-v7"
PATS_COMBINED_FEATURE_ORDER <- c("A18OHF","A18OXOF","T","Androstenedione",
  "A18OHB","Cortisone","A18OH11DOX")
PATS_COMBINED_DISPLAY_MAX <- c(A18OHF=40000,A18OXOF=5000,A18OHB=5000)

pats_combined_legend <- function() {
  inside <- ggplot2::theme(
    legend.direction="vertical",
    legend.background=ggplot2::element_rect(fill=scales::alpha("white",.9),color=NA),
    legend.margin=ggplot2::margin(1,1,1,1),
    legend.title=ggplot2::element_text(angle=90,face="bold",size=8,
      hjust=.5,vjust=.5,margin=ggplot2::margin(r=2)),
    legend.text=ggplot2::element_text(size=7,color="black"),
    legend.box.margin=ggplot2::margin(0,0,0,0))
  if(utils::packageVersion("ggplot2")>="3.5.0") inside <- inside+
    ggplot2::theme(legend.position="inside",legend.position.inside=c(.985,.035),
      legend.justification.inside=c(1,0))
  else inside <- inside+ggplot2::theme(legend.position=c(.985,.035),legend.justification=c(1,0))
  list(ggplot2::guides(color=ggplot2::guide_colorbar(direction="vertical",
    title.position="left",label.position="right",barwidth=grid::unit(1.8,"mm"),
    barheight=grid::unit(23,"mm"),ticks=FALSE)),inside)
}

pats_combined_case_rows <- function(a) {
  rows <- getOption("pa.tabshap.combined_waterfall_rows",c(18L,77L))
  if(is.list(rows)) {
    rows <- rows[[a$cohort]]
    if(is.null(rows)) rows <- c(18L,77L)
  }
  if(!is.numeric(rows)||length(rows)!=2L||anyNA(rows)||any(!is.finite(rows))||
     any(rows<1|rows>=.Machine$integer.max|rows!=as.integer(rows)))
    stop("combined_waterfall_rows须为两个正整数，或以Validation/Prospective命名的列表。")
  as.integer(rows)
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


pats_combined_missing_case <- function(a,cfg,cohort_row) {
  ggplot2::ggplot()+
    ggplot2::annotate("text",x=.5,y=.5,label=paste0("Cohort row ",cohort_row,
      " is unavailable\n",a$cohort," cohort: n=",nrow(a$S)),
      family=cfg$font,size=3.5,lineheight=1.3,color="grey35")+
    ggplot2::scale_x_continuous(limits=c(0,1),breaks=NULL)+
    ggplot2::scale_y_continuous(limits=c(0,1),breaks=NULL)+
    ggplot2::labs(x="Predicted probability of Result=Yes",y=NULL,
      subtitle=paste0("Cohort row ",cohort_row))+pats_theme(cfg)+
    ggplot2::theme(aspect.ratio=1,panel.grid=ggplot2::element_blank(),
      plot.subtitle=ggplot2::element_text(size=9))
}


pats_combined_waterfall <- function(a,cfg,cohort_row) {
  row <- match(cohort_row,a$cohort_rows)
  if(is.na(row)) {
    message(a$cohort,": 未提供组内第",cohort_row,"例，Combined对应位置保留说明面板。")
    return(pats_combined_missing_case(a,cfg,cohort_row))
  }
  w <- pats_adaptive_waterfall_data(a,row);d <- w$steps;t <- w$totals;p <- nrow(d)
  total_text_x <- t$Value+.014*w$span
  g <- ggplot2::ggplot()+
    ggplot2::geom_rect(data=t,ggplot2::aes(xmin=w$xlim[1],xmax=Value,
      ymin=Y-.29,ymax=Y+.29),fill="grey70",color="grey55",linewidth=.25)+
    ggplot2::geom_segment(data=d,ggplot2::aes(x=Start,xend=Start,y=Y-.68,yend=Y-.32),
      color="grey35",linetype="dashed",linewidth=.35)+
    ggplot2::annotate("segment",x=a$probability[row],xend=a$probability[row],
      y=p+.32,yend=p+.71,color="grey35",linetype="dashed",linewidth=.35)+
    ggplot2::geom_polygon(data=w$polygons,ggplot2::aes(X,Y,group=Step,fill=Direction),
      color="grey25",linewidth=.3)+
    ggplot2::geom_text(data=d[!d$Small,,drop=FALSE],
      ggplot2::aes(x=TextX,y=Y,label=Text,color=Direction),
      size=3.4,family=cfg$font,fontface="bold",show.legend=FALSE)+
    ggplot2::geom_text(data=d[d$Small,,drop=FALSE],
      ggplot2::aes(x=TextX,y=Y,label=Text,hjust=TextHjust),
      size=3.1,family=cfg$font,color="black")+
    ggplot2::geom_text(data=t,ggplot2::aes(x=total_text_x,y=Y,label=sprintf("%.3f",Value)),
      hjust=0,size=3.3,family=cfg$font,color="black",fontface="bold")+
    ggplot2::scale_fill_manual(values=c(Increase=PATS_POS,Decrease=PATS_NEG),guide="none")+
    ggplot2::scale_color_manual(values=c(Increase="black",Decrease="white"),guide="none")+
    ggplot2::scale_y_continuous(breaks=0:(p+1L),labels=c("Baseline",d$Label,"Prediction"),
      expand=c(0,0))+
    ggplot2::scale_x_continuous(breaks=w$breaks,
      labels=function(z)format(z,trim=TRUE,scientific=FALSE),expand=c(0,0))+
    ggplot2::coord_cartesian(xlim=w$xlim,ylim=w$ylim,expand=FALSE,clip="on")+
    ggplot2::labs(x="Predicted probability of Result=Yes",y=NULL,
      subtitle=paste0("Cohort row ",a$cohort_rows[row],"; source row ",a$source_rows[row]))+
    pats_theme(cfg)+ggplot2::theme(aspect.ratio=1,
      axis.text.y=ggplot2::element_text(size=pats_plot_option("feature_label_size",12),
        face="bold",color="black"),plot.subtitle=ggplot2::element_text(size=9),
      panel.grid.major.y=ggplot2::element_line(color="grey93",linewidth=.25))
  attr(g,"pats_waterfall_data") <- w
  g
}


pats_combined_dependence <- function(a,feature,cfg) {
  # 仅当前变量自己的图隐藏超过阈值的点；其他变量、SHAP和导出数值完整保留。
  maximum <- unname(PATS_COMBINED_DISPLAY_MAX[feature])
  keep <- rep(TRUE,nrow(a$S))
  if(length(maximum)==1L&&!is.na(maximum)) keep <- a$display[[feature]]<=maximum
  b <- a;b$display <- a$display[keep,,drop=FALSE];b$S <- a$S[keep,,drop=FALSE];b$y <- a$y[keep]
  p <- pats_dependence(b,feature,cfg)+ggplot2::labs(y="SHAP value")+
    ggplot2::theme(aspect.ratio=1,
      axis.title.x=ggplot2::element_text(size=pats_plot_option("dep_hormone_title_size",18),
        face="bold",color="black",margin=ggplot2::margin(t=4)))
  if(any(!keep)) {
    audit <- data.frame(Cohort=a$cohort,Feature=feature,Feature_Label=unname(a$labels[feature]),
      CohortRow=a$cohort_rows[!keep],SourceRow=a$source_rows[!keep],
      Feature_Value=a$display[[feature]][!keep],SHAP=a$S[!keep,feature],
      Display_Upper_Limit=maximum,Scope="Hidden only in this Combined dependence panel")
  } else audit <- data.frame(Cohort=character(),Feature=character(),Feature_Label=character(),
    CohortRow=integer(),SourceRow=integer(),Feature_Value=numeric(),SHAP=numeric(),
    Display_Upper_Limit=numeric(),Scope=character())
  list(plot=p,audit=audit)
}

# 网络单独以grid绘制，节点半径、文字间隙和图例长度均使用物理单位。
# 标签贴近各自圆边，且与节点边界保持0.9 mm间隙；不依赖ggrepel或新R包。
pats_combined_network <- function(a,cfg) {
  f <- c("Androstenedione","A18OHF","T","A18OXOF","Cortisone","A18OHB","A18OH11DOX")
  imp <- colMeans(abs(a$S))[f];pairs <- utils::combn(f,2L)
  ed <- data.frame(From=pairs[1L,],To=pairs[2L,],
    Weight=vapply(seq_len(ncol(pairs)),function(k)
      mean(abs(a$S_inter[,pairs[1L,k],pairs[2L,k]])),numeric(1)))
  grid::gTree(features=f,labels=unname(a$labels[f]),importance=unname(imp),
    edges=ed,font=cfg$font,cl="pats_combined_network")
}

makeContent.pats_combined_network <- function(x) {
  W <- grid::convertWidth(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  H <- grid::convertHeight(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  gptext <- grid::gpar(fontfamily=x$font,fontface="bold",fontsize=10,col="black")
  labelg <- lapply(x$labels,function(z)grid::textGrob(z,gp=gptext))
  tw <- vapply(labelg,function(g)grid::convertWidth(grid::grobWidth(g),"mm",TRUE),numeric(1))
  th <- vapply(labelg,function(g)grid::convertHeight(grid::grobHeight(g),"mm",TRUE),numeric(1))
  scaled <- function(z)if(diff(range(z))>1e-14)(z-min(z))/diff(range(z))else rep(.5,length(z))
  radius <- sqrt(4^2+scaled(x$importance)*(9.3^2-4^2))
  angle <- pi/2-(0:6)*2*pi/7;gap <- .9
  position <- function(R) {
    xx <- R*cos(angle);yy <- R*sin(angle);lx <- xx;ly <- yy
    # 顶、右上、右、右下、左下、左、左上的七个标签，分别紧贴圆外。
    above <- c(1L,2L,7L);below <- c(4L,5L)
    ly[above] <- yy[above]+radius[above]+gap+th[above]/2
    ly[below] <- yy[below]-radius[below]-gap-th[below]/2
    lx[3L] <- xx[3L]+radius[3L]+gap+tw[3L]/2
    lx[6L] <- xx[6L]-radius[6L]-gap-tw[6L]/2
    list(X=xx,Y=yy,LX=lx,LY=ly,
      xmin=min(xx-radius,lx-tw/2),xmax=max(xx+radius,lx+tw/2),
      ymin=min(yy-radius,ly-th/2),ymax=max(yy+radius,ly+th/2))
  }
  R <- min(31,max(8,(W-35)/2),max(8,(H-43)/2))
  pos <- position(R)
  for(i in seq_len(100L)) {
    if(pos$xmax-pos$xmin<=.88*W&&pos$ymax-pos$ymin<=H-28)break
    R <- R*.97;pos <- position(R)
  }
  ox <- W/2-(pos$xmin+pos$xmax)/2
  # 将网络和下方图例作为一个整体居中，避免两者之间留出大片空白。
  groupbottom <- if(isTRUE(x$compact_top))max(1,H-(pos$ymax-pos$ymin)-22)else
    max(1,(H-(pos$ymax-pos$ymin)-22)/2)
  oy <- groupbottom+22-pos$ymin
  X <- pos$X+ox;Y <- pos$Y+oy;LX <- pos$LX+ox;LY <- pos$LY+oy
  nodecols <- grDevices::colorRampPalette(c("#fff7bc",PATS_POS))(256L)
  edgecols <- grDevices::colorRampPalette(c("#ead7f6","#8e24aa"))(256L)
  ed <- x$edges;ew <- scaled(ed$Weight)
  grobs <- list()
  add <- function(g)grobs[[length(grobs)+1L]] <<- g
  for(i in which(ed$Weight>1e-14)) {
    from <- match(ed$From[i],x$features);to <- match(ed$To[i],x$features)
    add(grid::segmentsGrob(x0=grid::unit(X[from],"mm"),y0=grid::unit(Y[from],"mm"),
      x1=grid::unit(X[to],"mm"),y1=grid::unit(Y[to],"mm"),
      gp=grid::gpar(col=scales::alpha(edgecols[1L+round(ew[i]*255)],.72),
        lwd=.6+4.6*ew[i],lineend="round")))
  }
  for(i in seq_along(X))add(grid::circleGrob(x=grid::unit(X[i],"mm"),
    y=grid::unit(Y[i],"mm"),r=grid::unit(radius[i],"mm"),
    gp=grid::gpar(fill=nodecols[1L+round(scaled(x$importance)[i]*255)],col="#d1ad28",lwd=.65)))
  for(i in seq_along(X))add(grid::textGrob(x$labels[i],x=grid::unit(LX[i],"mm"),
    y=grid::unit(LY[i],"mm"),gp=gptext))
  # 图例总宽度为网络(含标签)实际宽度的1.07倍，两个短条标题均置于下方。
  totalw <- min(.96*W,1.07*(pos$xmax-pos$xmin));legendgap <- 9
  barw <- (totalw-legendgap)/2;left <- (W-totalw)/2;bary <- groupbottom+10;barh <- 2.3
  drawbar <- function(start,values,colors,title) {
    limits <- range(values);span <- diff(limits)
    if(span<1e-14)limits <- c(max(0,limits[1L]-.0005),limits[2L]+.0005)
    span <- diff(limits)
    for(j in seq_len(160L))add(grid::rectGrob(
      x=grid::unit(start+(j-.5)*barw/160,"mm"),y=grid::unit(bary,"mm"),
      width=grid::unit(barw/160+.005,"mm"),height=grid::unit(barh,"mm"),
      gp=grid::gpar(fill=colors[1L+round((j-1L)/159*255)],col=NA)))
    add(grid::rectGrob(x=grid::unit(start+barw/2,"mm"),y=grid::unit(bary,"mm"),
      width=grid::unit(barw,"mm"),height=grid::unit(barh,"mm"),
      gp=grid::gpar(fill=NA,col="grey65",lwd=.5)))
    ticks <- pretty(limits,n=3);ticks <- ticks[ticks>=limits[1L]&ticks<=limits[2L]]
    if(!length(ticks))ticks <- mean(limits)
    tx <- start+(ticks-limits[1L])/span*barw
    add(grid::segmentsGrob(x0=grid::unit(tx,"mm"),x1=grid::unit(tx,"mm"),
      y0=grid::unit(bary-barh/2,"mm"),y1=grid::unit(bary+barh/2,"mm"),
      gp=grid::gpar(col="grey55",lwd=.45)))
    add(grid::textGrob(format(ticks,digits=2,trim=TRUE),x=grid::unit(tx,"mm"),
      y=grid::unit(bary-3.1,"mm"),gp=grid::gpar(fontfamily=x$font,fontsize=7,col="grey30")))
    add(grid::textGrob(title,x=grid::unit(start+barw/2,"mm"),
      y=grid::unit(bary-7,"mm"),gp=grid::gpar(fontfamily=x$font,fontsize=8,col="black")))
  }
  drawbar(left,x$importance,nodecols,"Mean |SHAP|")
  drawbar(left+barw+legendgap,ed$Weight,edgecols,"Mean |interaction|")
  grid::setChildren(x,do.call(grid::gList,grobs))
}

# 仅缩短依赖图主图方框：正方形两条边都为上一版的80%。
# 字号、点的mm大小、刻度及坐标范围不随方框缩放。
pats_scaled_dependence <- function(p,side_scale=.8) {
  if(!is.numeric(side_scale)||length(side_scale)!=1L||!is.finite(side_scale)||
      side_scale<=0||side_scale>1)stop("依赖图边长比例须在(0,1]内。")
  grid::gTree(plot_table=ggplot2::ggplotGrob(p),side_scale=side_scale,
    cl="pats_scaled_dependence")
}

pats_dependence_frame_dimensions <- function(gt,width_mm,height_mm,side_scale) {
  panel <- which(gt$layout$name=="panel")
  if(length(panel)!=1L)stop("依赖图边长调整只适用于单个主图方框。")
  columns <- seq.int(gt$layout$l[panel],gt$layout$r[panel])
  rows <- seq.int(gt$layout$t[panel],gt$layout$b[panel])
  if(length(columns)!=1L||length(rows)!=1L)stop("依赖图主图网格结构与预期不符。")
  fixed_width <- grid::convertWidth(sum(gt$widths[-columns]),"mm",valueOnly=TRUE)
  fixed_height <- grid::convertHeight(sum(gt$heights[-rows]),"mm",valueOnly=TRUE)
  original_side <- min(width_mm-fixed_width,height_mm-fixed_height)
  if(!is.finite(original_side)||original_side<=0)stop("依赖图可用画布过小。")
  side <- original_side*side_scale
  list(panel_column=columns,panel_row=rows,original_side_mm=original_side,
    side_mm=side,width_mm=fixed_width+side,height_mm=fixed_height+side)
}

makeContent.pats_scaled_dependence <- function(x) {
  W <- grid::convertWidth(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  H <- grid::convertHeight(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  gt <- x$plot_table
  d <- pats_dependence_frame_dimensions(gt,W,H,x$side_scale)
  gt$widths[d$panel_column] <- grid::unit(d$side_mm,"mm")
  gt$heights[d$panel_row] <- grid::unit(d$side_mm,"mm")
  child <- grid::grobTree(gt,vp=grid::viewport(x=.5,y=.5,
    width=grid::unit(d$width_mm,"mm"),height=grid::unit(d$height_mm,"mm"),
    just=c("center","center")))
  grid::setChildren(x,grid::gList(child))
}

# ---- V6：B热图横跨两列；删除旧C后A-K紧凑布局 -------------------------------
pats_align_combined_dependence <- function(plots) {
  tables <- lapply(plots,ggplot2::ggplotGrob)
  if(length(unique(vapply(tables,function(g)length(g$widths),integer(1))))!=1L||
     length(unique(vapply(tables,function(g)length(g$heights),integer(1))))!=1L)
    stop("七个依赖图的网格结构不一致，无法进行精确对齐。")
  widths <- do.call(grid::unit.pmax,lapply(tables,`[[`,"widths"))
  heights <- do.call(grid::unit.pmax,lapply(tables,`[[`,"heights"))
  lapply(tables,function(g){g$widths<-widths;g$heights<-heights;g})
}

pats_compact_tagged <- function(content,letter,type=c("free","square"),side_scale=1) {
  type <- match.arg(type)
  if(inherits(content,"ggplot"))content <- ggplot2::ggplotGrob(content)
  grid::gTree(content=content,letter=letter,type=type,side_scale=side_scale,
    cl="pats_compact_tagged")
}

makeContent.pats_compact_tagged <- function(x) {
  W <- grid::convertWidth(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  H <- grid::convertHeight(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
  tag <- grid::textGrob(x$letter,just=c("left","bottom"),
    gp=grid::gpar(fontfamily="serif",fontface="bold",fontsize=22,col="black"))
  th <- grid::convertHeight(grid::grobHeight(tag),"mm",valueOnly=TRUE)
  head <- max(9,th+2.5);available_h <- H-head
  if(available_h<=0)stop("合图面板高度不足。")
  gt <- x$content;body_w <- W;body_h <- available_h
  if(x$type=="square") {
    panel <- which(gt$layout$name=="panel")
    if(length(panel)!=1L)stop("正方形面板要求单个绘图区。")
    column <- gt$layout$l[panel];row <- gt$layout$t[panel]
    fixed_w <- grid::convertWidth(sum(gt$widths[-column]),"mm",TRUE)
    fixed_h <- grid::convertHeight(sum(gt$heights[-row]),"mm",TRUE)
    side <- min((W-fixed_w)*x$side_scale,available_h-fixed_h)
    if(!is.finite(side)||side<=0)stop("合图面板空间不足，无法保留字号并对齐。")
    gt$widths[column] <- grid::unit(side,"mm")
    gt$heights[row] <- grid::unit(side,"mm")
    body_w <- fixed_w+side;body_h <- fixed_h+side
  }
  # 面板顶部共同对齐；标签使用统一列内缩进，且与图体只留1 mm。
  body <- grid::grobTree(gt,vp=grid::viewport(x=grid::unit(W/2,"mm"),
    y=grid::unit(available_h-body_h/2,"mm"),width=grid::unit(body_w,"mm"),
    height=grid::unit(body_h,"mm"),just=c("center","center")))
  tag$x <- grid::unit(10,"mm");tag$y <- grid::unit(available_h+1,"mm")
  grid::setChildren(x,grid::gList(body,tag))
}

# ---- V7：用共同物理边长定位方框，精确对齐A/C/D-J与C/G -----------------------
pats_frame_table_metrics <- function(gt) {
  panel <- which(gt$layout$name=="panel")
  if(length(panel)!=1L)stop("方框定位需要单个绘图区。")
  column<-gt$layout$l[panel];row<-gt$layout$t[panel]
  pick<-function(n,from,to)if(from>to)integer()else seq.int(from,to)
  cw<-function(ix)if(length(ix))grid::convertWidth(sum(gt$widths[ix]),"mm",TRUE)else 0
  ch<-function(ix)if(length(ix))grid::convertHeight(sum(gt$heights[ix]),"mm",TRUE)else 0
  list(column=column,row=row,
    left=cw(pick(length(gt$widths),1,column-1L)),
    right=cw(pick(length(gt$widths),column+1L,length(gt$widths))),
    top=ch(pick(length(gt$heights),1,row-1L)),
    bottom=ch(pick(length(gt$heights),row+1L,length(gt$heights))))
}

pats_shared_page_layout <- function(A,C,dep_tables,cfg) {
  ma<-pats_frame_table_metrics(A);mc<-pats_frame_table_metrics(C)
  md<-pats_frame_table_metrics(dep_tables[[1L]])
  # 150 mm约为上一版24英寸/4列的可用单格宽度，保留原依赖图0.8边长比例。
  side<-(150-md$left-md$right)*pats_plot_option("dependence_panel_scale",.8,upper=1)
  if(side<65)stop("当前字体/边长设置使方框过小，请恢复默认字号或边长比例。")
  horizontal_gap<-md$right+md$left+4
  left<-max(ma$left,md$left)+4
  frame_x<-left+(0:3)*(side+horizontal_gap)
  right<-max(ma$right,mc$right,md$right,12)+4
  width<-frame_x[4]+side+right
  heat_left<-frame_x[1]+side+ma$right+4
  heat_right<-frame_x[4]-mc$left-4
  heat_width<-heat_right-heat_left
  if(heat_width<100)stop("A与C之间的空间不足以显示热图。")
  tag_height<-grid::convertHeight(grid::grobHeight(grid::textGrob("A",
    gp=grid::gpar(fontfamily="serif",fontface="bold",fontsize=22))),"mm",TRUE)
  row1_above<-max(ma$top,mc$top,18,6+tag_height)
  row1_bottom<-max(ma$bottom,mc$bottom,14)
  low_above<-max(md$top,2.8+tag_height)
  row2_bottom<-md$bottom;row3_bottom<-max(md$bottom,15)
  row_gap<-3.5;title_height<-10;caption_height<-8;outer<-3
  height<-outer+title_height+row1_above+side+row1_bottom+row_gap+
    low_above+side+row2_bottom+row_gap+low_above+side+row3_bottom+caption_height+outer
  top1<-height-outer-title_height-row1_above
  top2<-top1-side-row1_bottom-row_gap-low_above
  top3<-top2-side-row2_bottom-row_gap-low_above
  frames<-data.frame(Panel=c("A","C",LETTERS[4:10]),
    Column=c(1L,4L,1:4,1:3),Row=c(1L,1L,rep(2L,4),rep(3L,3)))
  frames$Left_mm<-frame_x[frames$Column]
  frames$Bottom_mm<-c(top1,top2,top3)[frames$Row]-side
  frames$Side_mm<-side
  tags<-data.frame(Panel=LETTERS[1:11],
    X_mm=c(frame_x[1]-6.5,heat_left-6.5,frame_x[4]-6.5,
      frame_x-6.5,frame_x-6.5),
    Y_mm=c(rep(top1+6,3),rep(top2+2.8,4),rep(top3+2.8,4)))
  list(width_mm=width,height_mm=height,side_mm=side,frame_x=frame_x,
    frame_tops=c(top1,top2,top3),frames=frames,tags=tags,
    heat=list(left=heat_left,bottom=top1-side-row1_bottom,
      width=heat_width,height=side+row1_bottom+row1_above),
    network=list(left=frame_x[4]-12,bottom=top3-side-row3_bottom,
      width=side+24,height=side+row3_bottom),
    dependency_metrics=md,row_gap_mm=row_gap,horizontal_gutter_mm=4)
}

pats_measure_shared_page <- function(A,B,C,dependencies,cfg) {
  # 所有gtable构建与字体测量均放在显式临时设备内，避免隐式Rplots.pdf。
  tmp<-tempfile("layout_measure_",tmpdir=cfg$output,fileext=".pdf")
  if(capabilities("cairo"))grDevices::cairo_pdf(tmp,width=24,height=17,family=cfg$font)
  else grDevices::pdf(tmp,width=24,height=17)
  on.exit({grDevices::dev.off();if(file.exists(tmp))unlink(tmp)},add=TRUE)
  A<-ggplot2::ggplotGrob(A);B<-patchwork::patchworkGrob(B)
  C<-ggplot2::ggplotGrob(C)
  dep_tables<-pats_align_combined_dependence(dependencies)
  list(A=A,B=B,C=C,dep_tables=dep_tables,
    layout=pats_shared_page_layout(A,C,dep_tables,cfg))
}

pats_shared_page <- function(A,B,C,dep_tables,network,a,cfg,layout) {
  grid::gTree(A=A,B=B,C=C,dep_tables=dep_tables,network=network,
    cohort=a$cohort,n=nrow(a$S),background_n=nrow(a$background),font=cfg$font,
    layout_info=layout,cl="pats_shared_page")
}

makeContent.pats_shared_page <- function(x) {
  layout<-x$layout_info;side<-layout$side_mm;children<-list()
  add<-function(g)children[[length(children)+1L]]<<-g
  square<-function(gt,letter) {
    z<-layout$frames[match(letter,layout$frames$Panel),]
    m<-pats_frame_table_metrics(gt)
    gt$widths[m$column]<-grid::unit(side,"mm")
    gt$heights[m$row]<-grid::unit(side,"mm")
    grid::grobTree(gt,vp=grid::viewport(x=grid::unit(z$Left_mm-m$left,"mm"),
      y=grid::unit(z$Bottom_mm-m$bottom,"mm"),
      width=grid::unit(m$left+side+m$right,"mm"),
      height=grid::unit(m$bottom+side+m$top,"mm"),just=c("left","bottom")))
  }
  add(square(x$A,"A"));add(square(x$C,"C"))
  for(i in seq_along(x$dep_tables))add(square(x$dep_tables[[i]],LETTERS[i+3L]))
  h<-layout$heat
  add(grid::grobTree(x$B,vp=grid::viewport(x=grid::unit(h$left,"mm"),
    y=grid::unit(h$bottom,"mm"),width=grid::unit(h$width,"mm"),
    height=grid::unit(h$height,"mm"),just=c("left","bottom"))))
  n<-layout$network
  add(grid::grobTree(x$network,vp=grid::viewport(x=grid::unit(n$left,"mm"),
    y=grid::unit(n$bottom,"mm"),width=grid::unit(n$width,"mm"),
    height=grid::unit(n$height,"mm"),just=c("left","bottom"))))
  for(i in seq_len(nrow(layout$tags)))add(grid::textGrob(layout$tags$Panel[i],
    x=grid::unit(layout$tags$X_mm[i],"mm"),y=grid::unit(layout$tags$Y_mm[i],"mm"),
    just=c("left","bottom"),gp=grid::gpar(fontfamily="serif",fontface="bold",fontsize=22,col="black")))
  add(grid::textGrob(paste0("SHAP analysis of the frozen TabPFN V2 model | ",x$cohort," (n=",x$n,")"),
    x=grid::unit(layout$width_mm/2,"mm"),y=grid::unit(layout$height_mm-3,"mm"),
    just=c("center","top"),gp=grid::gpar(fontfamily=x$font,fontface="bold",fontsize=17,col="black")))
  add(grid::textGrob(paste0("SHAP explains Pr(Result=Yes). Shared training background: ",x$background_n,
    " patients. D-J: specified extreme values hidden for display only. K: SHAP interactions."),
    x=grid::unit(layout$width_mm/2,"mm"),y=grid::unit(3,"mm"),just=c("center","bottom"),
    gp=grid::gpar(fontfamily=x$font,fontsize=9,col="black")))
  grid::setChildren(x,do.call(grid::gList,children))
}

pats_build_combined <- function(a,cfg=a$config,write_audit=TRUE) {
  fo<-PATS_COMBINED_FEATURE_ORDER
  if(!setequal(fo,a$features))stop("Combined图要求原冻结的全部7种激素。")
  global<-pats_global_plots(a,cfg,feature_order=fo,combined=TRUE)
  heat<-pats_heatmap(a,cfg,feature_order=fo,combined=TRUE)
  rows<-pats_combined_case_rows(a)[2L]
  waterfall<-pats_combined_waterfall(a,cfg,rows)
  deps<-setNames(lapply(fo,function(f)pats_combined_dependence(a,f,cfg)),fo)
  page<-pats_measure_shared_page(global$both,heat,waterfall,lapply(deps,`[[`,"plot"),cfg)
  network<-pats_combined_network(a,cfg);network$compact_top<-TRUE
  layout<-page$layout
  combined<-pats_shared_page(page$A,page$B,page$C,page$dep_tables,network,a,cfg,layout)
  if(isTRUE(write_audit)) {
    pats_csv(do.call(rbind,lapply(deps,`[[`,"audit")),file.path(cfg$output,"Combined_Dependence_Hidden_Points.csv"))
    pats_csv(data.frame(Panel=LETTERS[1:11],Content=c("Importance + beeswarm","Patient SHAP heatmap",
      paste0("Waterfall: cohort row ",rows),unname(a$labels[fo]),"SHAP interaction network")),
      file.path(cfg$output,"Combined_Panel_Map.csv"))
    pats_csv(layout$frames,file.path(cfg$output,"Combined_Square_Frame_Layout_mm.csv"))
    pats_csv(layout$tags,file.path(cfg$output,"Combined_Tag_Layout_mm.csv"))
    pats_atomic(list(plot_version=PATS_PLOT_VERSION,waterfall_cohort_rows=rows,
      waterfall_available=rows%in%a$cohort_rows,dependence_order=fo,
      display_maximum=PATS_COMBINED_DISPLAY_MAX,
      waterfall_axes=lapply(rows,function(r) {
        i<-match(r,a$cohort_rows)
        if(is.na(i))return(list(cohort_row=r,available=FALSE))
        w<-pats_adaptive_waterfall_data(a,i)
        list(cohort_row=r,available=TRUE,xlim=w$xlim,breaks=w$breaks,ylim=w$ylim,
          feature_labels=w$steps$Label,baseline=a$baseline,prediction=a$probability[i])
      }),layout=c(rows=3,columns=4),layout_design="A/B/C; D/E/F/G; H/I/J/K",physical_layout=layout,
      axis_title_size=pats_plot_option("axis_title_size",14),
      feature_label_size=pats_plot_option("feature_label_size",12),
      dependence_hormone_title_size=pats_plot_option("dep_hormone_title_size",18),
      bee_point_size=pats_plot_option("bee_point_size",2.5),
      dependence_point_size=pats_plot_option("dependence_point_size",4),
      dependence_panel_side_scale=pats_plot_option("dependence_panel_scale",.8,upper=1),
      display_filter_scope="Combined dependence panels only; no patient or SHAP values removed",
      font=cfg$font,dpi=cfg$dpi),file.path(cfg$output,"Combined_Plot_Settings.rds"))
  }
  combined
}

pats_save_combined <- function(a,cfg=a$config) {
  cfg$output<-a$output_dir;dir.create(cfg$output,recursive=TRUE,showWarnings=FALSE)
  combined<-pats_build_combined(a,cfg)
  layout<-combined$layout_info
  pats_save_plot(combined,"Figure15_TabPFN_SHAP_AK_Combined",cfg,
    width=layout$width_mm/25.4,height=layout$height_mm/25.4)
  if(isTRUE(cfg$show)){grid::grid.newpage();grid::grid.draw(combined)}
  pats_log(cfg,"Combined图已更新：",file.path(cfg$output,"figures"))
  invisible(combined)
}


# 推荐入口：仅载入现有SHAP数值并重绘Combined；不启动Python、不重算SHAP。
pats_replot_combined <- function(result_file="",cfg=pats_config()) {
  need <- c("ggplot2","patchwork")
  missing <- need[!vapply(need,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("请先安装绘图包：",paste(missing,collapse=", "))
  file <- pats_choose(result_file,"请选择已完成的TabPFN SHAP结果RDS。","\\.rds$")
  a <- readRDS(file)
  dual <- is.list(a)&&all(c("Validation","Prospective")%in%names(a))
  single <- is.list(a)&&all(c("S","S_inter","baseline","display","probability")%in%names(a))
  if(!dual&&!single)stop("请选择TabPFN_SHAP_Both_Cohorts_Results.rds或TabPFN_SHAP_Results.rds。")
  root <- pats_new_output_root(dirname(file),cfg$output)
  if(dual) {
    for(nm in c("Validation","Prospective")) {
      b <- a[[nm]];b$output_dir <- file.path(root,if(nm=="Validation")"01_Validation84"else"02_Prospective58")
      b$config$output <- b$output_dir;b$config$output_is_new <- TRUE
      cc <- cfg;cc$output <- b$output_dir;pats_save_combined(b,cc)
      a[[nm]] <- b
    }
    a$output_dir <- root;a$config$output <- root;a$config$output_is_new <- TRUE
    if(is.list(a$comparison))a$comparison$output_dir <- file.path(root,"03_Cohort_Comparison")
    pats_atomic(a,file.path(root,"TabPFN_SHAP_Both_Cohorts_Results.rds"))
  } else {
    a$output_dir <- root;a$config$output <- root;a$config$output_is_new <- TRUE
    pats_save_combined(a,cfg);pats_atomic(a,file.path(root,"TabPFN_SHAP_Results.rds"))
  }
  pats_replot_note(root,file,"Combined only; original SHAP values reused")
  message("所有新文件已输出到独立文件夹：",root)
  invisible(a)
}


pats_plots <- function(a,cfg=a$config) {
  pats_packages(cfg$install_r,python=FALSE)
  # 重绘可设置新的dpi/字体/个例；不能改变已经计算的SHAP数值和背景。
  cfg$output<-a$output_dir;dir.create(file.path(cfg$output,"figures"),showWarnings=FALSE)
  global<-pats_global_plots(a,cfg);heat<-pats_heatmap(a,cfg)
  row<-match(cfg$waterfall_row,a$cohort_rows)
  if(is.na(row)) {row<-1L;message("所选解释行中没有waterfall_row；个例改为解释集合的第1例，组内行号=",a$cohort_rows[row])}
  waterfall<-pats_waterfall(a,cfg,row);network<-pats_network(a,cfg)
  deporder<-c("A18OHF","T","A18OXOF","Cortisone","A18OHB","A18OH11DOX","Androstenedione")
  dep<-setNames(lapply(deporder,function(f)pats_dependence(a,f,cfg)),deporder)
  colored<-pats_dependence(a,"A18OHF",cfg,color_feature="A18OXOF")
  interactiondep<-pats_dependence(a,"A18OHF",cfg,color_feature="A18OXOF",interaction=TRUE)
  pats_save_plot(global$bar,"Figure01_SHAP_Importance_Bar",cfg,7,5)
  pats_save_plot(global$beeswarm,"Figure02_SHAP_Beeswarm",cfg,7,5)
  pats_save_plot(global$both,"Figure03_SHAP_Importance_Beeswarm",cfg,7.5,5)
  pats_save_plot(heat,"Figure04_SHAP_Heatmap",cfg,9.5,6)
  pats_save_plot(waterfall,"Figure05_SHAP_Waterfall",cfg,8.5,6)
  for(f in deporder)pats_save_plot(dep[[f]],paste0("Dependence_Result_",f),cfg,6,4.5)
  deps<-patchwork::wrap_plots(dep,ncol=3)+patchwork::plot_annotation(
    title="TabPFN V2 SHAP dependence by observed Result",
    theme=ggplot2::theme(plot.title=ggplot2::element_text(face="bold",hjust=.5)))
  pats_save_plot(deps,"Figure06_SHAP_Seven_Dependence_Result",cfg,16,12)
  tfeatures<-setdiff(deporder,"T")
  tdeps<-setNames(lapply(tfeatures,function(f)pats_dependence(a,f,cfg,color_feature="T")),tfeatures)
  pats_save_plot(patchwork::wrap_plots(tdeps,ncol=3),"Figure07_SHAP_Dependence_Colored_by_T",cfg,16,9)
  pats_save_plot(colored,"Figure08_SHAP_18OHF_Colored_by_18OXOF",cfg,7,5)
  pats_save_plot(network,"Figure09_SHAP_Interaction_Network",cfg,8,6.5)
  pats_save_plot(pats_interaction_matrix(a,cfg),"Figure10_SHAP_Interaction_Matrix",cfg,8,7)
  pats_save_plot(interactiondep,"Figure11_True_SHAP_Interaction_18OHF_18OXOF",cfg,7,5)
  pats_save_plot(pats_force(a,cfg,row),"Figure12_SHAP_Individual_Force",cfg,11,3.5)
  pats_save_plot(pats_decision(a,cfg),"Figure13_SHAP_Decision_Probability",cfg,8,6)
  pats_save_plot(pats_decision(a,cfg,TRUE),"Figure14_SHAP_Decision_Result",cfg,8,6)
  # 新Combined：A/B总览，C保留旧D病例，D-J七个依赖图，K交互网络。
  combined<-pats_save_combined(a,cfg)
  pats_atomic(list(waterfall_cohort_row=a$cohort_rows[row],waterfall_source_row=a$source_rows[row],
    heatmap_order=cfg$heatmap_order,color_clip=cfg$color_clip,dpi=cfg$dpi,font=cfg$font),
    file.path(cfg$output,"Plot_Settings.rds"))
  pats_log(cfg,"全部SHAP图完成：",file.path(cfg$output,"figures"))
  invisible(combined)
}

pats_replot <- function(result_file,cfg=pats_config()) {
  file<-pats_choose(result_file,"请选择TabPFN_SHAP_Results.rds。","TabPFN_SHAP_Results\\.rds$")
  a<-readRDS(file)
  if(!all(c("S","S_inter","baseline","display","probability")%in%names(a)))stop("不是本文件的SHAP数值结果。")
  root<-pats_new_output_root(dirname(file),cfg$output)
  a$output_dir<-root;a$config$output<-root;a$config$output_is_new<-TRUE;cfg$output<-root
  pats_plots(a,cfg);pats_atomic(a,file.path(root,"TabPFN_SHAP_Results.rds"))
  pats_replot_note(root,file,"All single-cohort figures; original SHAP values reused")
  message("所有新文件已输出到独立文件夹：",root);invisible(a)
}

# ---- 运行/后台：不会安装或升级Python包 ----------------------------------------
pats_run <- function(result=NULL,prepared=NULL,cfg=pats_config()) {
  ctx<-if(is.null(prepared))pats_extend_context(pats_prepare(result,cfg))else prepared
  if(!isTRUE(ctx$config$output_is_new)) {
    ctx$config$output<-pats_new_output_root(dirname(ctx$config$output),ctx$config$output)
    ctx$config$output_is_new<-TRUE
  }
  cfg<-ctx$config;pats_packages(cfg$install_r)
  dir.create(cfg$output,recursive=TRUE,showWarnings=FALSE)
  api<-pats_python_api(ctx);handle<-NULL
  on.exit(if(!is.null(handle))api$drop(handle$key),add=TRUE)
  expected_hash<-ctx$bundle$metadata$tabpfn_weight_sha256
  if(!is.character(expected_hash)||length(expected_hash)!=1L||!grepl("^[[:xdigit:]]{64}$",expected_hash))
    stop("冻结bundle没有可核对的完整SHA-256。")
  handle<-api$load(ctx$native,expected_hash)
  if(!identical(as.integer(handle$info$n_estimators),as.integer(ctx$hp$n_estimators)))stop("冻结对象n_estimators与bundle不一致。")
  predict_fun<-function(X)api$predict(handle$key,X)
  a<-pats_compute(ctx,predict_fun,handle$info,api$versions,api$version_mismatches)
  api$drop(handle$key);handle<-NULL # 先释放冻结上下文，给600dpi合图留出内存。
  pats_plots(a,cfg)
  pats_log(cfg,"完成：",cfg$output)
  print(data.frame(Feature=a$features,MeanAbsSHAP=colMeans(abs(a$S)))[order(colMeans(abs(a$S)),decreasing=TRUE),],row.names=FALSE)
  invisible(a)
}

PATS_SOURCE_FILE<-local({
  files<-lapply(sys.frames(),function(f)f$ofile)
  files<-Filter(function(x)is.character(x)&&length(x)==1L&&file.exists(x),files)
  x<-if(length(files))tail(files,1L)[[1L]]else NULL
  if(is.null(x))""else normalizePath(x,winslash="/",mustWork=TRUE)
})
pats_start_background <- function(prepared,script=PATS_SOURCE_FILE) {
  if(!requireNamespace("rstudioapi",quietly=TRUE)||!rstudioapi::isAvailable())stop("RStudio Jobs不可用。可在原Python环境的独立R进程运行；或设置background=FALSE。")
  if(!nzchar(script)||!file.exists(script))stop("请保存本代码为R文件，再用source(file.choose())加载。")
  if(!isTRUE(prepared$config$output_is_new)) {
    prepared$config$output<-pats_new_output_root(dirname(prepared$config$output),prepared$config$output)
    prepared$config$output_is_new<-TRUE
  }
  jobdir<-file.path(prepared$config$output,"Background_Job");dir.create(jobdir,showWarnings=FALSE)
  settings<-file.path(jobdir,"prepared.rds");worker<-file.path(jobdir,"worker.R")
  saveRDS(prepared,settings,version=3);q<-function(s)encodeString(s,quote='"')
  writeLines(c("options(pa.tabshap.autorun=FALSE)",paste0("source(",q(script),",encoding='UTF-8')"),
    paste0("ctx<-readRDS(",q(settings),")"),"PA_TABPFN_SHAP<-pats_run(prepared=ctx)"),worker,useBytes=TRUE)
  id<-rstudioapi::jobRunScript(worker,name="Frozen TabPFN V2: seven-feature exact SHAP",importEnv=FALSE,exportEnv="")
  message("已启动RStudio Jobs独立R/Python进程，无需Restart R。运行期间保持RStudio开启；图表保存到：",prepared$config$output)
  invisible(list(id=id,output_dir=prepared$config$output,
    result_file=file.path(prepared$config$output,"TabPFN_SHAP_Results.rds")))
}
pats_read_background <- function(job=PA_TABPFN_SHAP_JOB) {
  if(!file.exists(job$result_file))stop("后台数值计算尚未完成；请查看Jobs日志：",job$output_dir)
  message("读入已完成的SHAP数值；图片是否全部完成请查看Jobs状态及Run_log.txt。")
  readRDS(job$result_file)
}


# ---- 双队列：共用一次抽取的训练背景 -------------------------------------------
pats_both_seed <- function(seed, expr) {
  kind <- RNGkind(); had <- exists(".Random.seed", .GlobalEnv, inherits=FALSE)
  old <- if(had)get(".Random.seed", .GlobalEnv)else NULL
  on.exit({do.call(RNGkind,as.list(kind));if(had)assign(".Random.seed",old,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(as.integer(seed));force(expr)
}

pats_both_config <- function() {
  old <- getOption("pa.tabshap.cohort");on.exit(options(pa.tabshap.cohort=old),add=TRUE)
  options(pa.tabshap.cohort="Validation");cfg<-pats_config()
  cfg$comparison_boot<-getOption("pa.tabshap.comparison_boot",1000L)
  z<-cfg$comparison_boot
  if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<0||z>100000||z!=as.integer(z))
    stop("comparison_boot须为0至100000的整数；0关闭归因均值的重抽样区间。")
  cfg$comparison_boot<-as.integer(z)
  cfg$cohort_plots<-getOption("pa.tabshap.cohort_plots",TRUE)
  if(!is.logical(cfg$cohort_plots)||length(cfg$cohort_plots)!=1L||is.na(cfg$cohort_plots))
    stop("cohort_plots须为TRUE或FALSE。")
  if(!identical(cfg$background,"auto")&&!isTRUE(cfg$background)&&!identical(cfg$background,FALSE))
    stop("background须为'auto'、TRUE或FALSE；此选项控制运行进程。")
  cfg
}

pats_prepare_both <- function(result=NULL,cfg=pats_both_config()) {
  cfg$cohort<-"Validation";base<-pats_prepare(result,cfg)
  root<-pats_new_output_root(dirname(base$model_dir),cfg$output)
  if(!is.null(cfg$rows)) {
    preview_root<-paste0(root,"_Preview")
    if(!file.rename(root,preview_root))stop("无法创建独立预览目录。")
    root<-preview_root
  }
  cfg$output<-normalizePath(root,winslash="/",mustWork=TRUE);cfg$output_is_new<-TRUE
  for(nm in c("python","device","threads"))cfg[[nm]]<-base$config[[nm]]
  make<-function(cohort,dir) {
    x<-base;x$config<-cfg;x$config$cohort<-cohort;x$config$output<-file.path(cfg$output,dir)
    x$config$show<-FALSE;pats_extend_context(x)
  }
  contexts<-list(Validation=make("Validation","01_Validation84"),
    Prospective=make("Prospective","02_Prospective58"))
  if(is.null(cfg$rows)&&!identical(vapply(contexts,function(x)nrow(x$X),integer(1)),
    c(Validation=84L,Prospective=58L)))stop("正式运行须分别解释全部84例和58例。")
  bgrows<-pats_both_seed(cfg$seed,sample.int(196L,cfg$background_n,replace=FALSE))
  bg<-contexts$Validation$X_train[bgrows,,drop=FALSE]
  common<-list(training_rows=bgrows,source_rows=base$train_rows[bgrows],X=bg,
    prep=base$prep,features=base$features,parent=base$parent_fingerprint,
    input_md5=base$input_md5,native_md5=unname(tools::md5sum(base$native)),
    weight_sha256=base$bundle$metadata$tabpfn_weight_sha256,seed=cfg$seed,
    RNGkind=c("Mersenne-Twister","Inversion","Rejection"))
  common$id<-pats_hash(common)
  if(any(common$source_rows%in%base$test_rows))stop("背景错误地包含验证患者。")
  for(nm in names(contexts)) {
    contexts[[nm]]$shared_background_training_rows<-bgrows
    contexts[[nm]]$shared_background_id<-common$id
    dir.create(contexts[[nm]]$config$output,recursive=TRUE,showWarnings=FALSE)
  }
  list(config=cfg,contexts=contexts,common=common,is_preview=!is.null(cfg$rows))
}

pats_both_check <- function(v,p) {
  fields<-c("features","prep","parent_fingerprint","shared_background_id",
    "background_training_rows","background_source_rows","background","baseline")
  for(nm in fields)if(!identical(v[[nm]],p[[nm]]))stop("两队列不满足共同解释条件：",nm)
  if(!identical(v$model_info$sha256,p$model_info$sha256)||
    !identical(v$hp,p$hp))stop("两队列冻结权重或超参数不同。")
  for(a in list(v,p))if(any(!is.finite(a$S))||!identical(colnames(a$S),a$features)||
    max(abs(a$baseline+rowSums(a$S)-a$probability))>a$config$reload_tolerance)
    stop("SHAP矩阵或概率加和检查失败。")
  invisible(TRUE)
}

pats_both_boot <- function(S,B,seed) {
  if(B==0L)return(NULL)
  pats_both_seed(seed,{
    x<-abs(S);n<-nrow(x);z<-matrix(NA_real_,B,ncol(x),dimnames=list(NULL,colnames(x)))
    for(i in seq_len(B))z[i,]<-colMeans(x[sample.int(n,n,replace=TRUE),,drop=FALSE]);z
  })
}

pats_both_compare <- function(v,p,cfg) {
  pats_both_check(v,p);f<-v$features
  mv<-colMeans(abs(v$S));mp<-colMeans(abs(p$S));fo<-f[order(-mv,f)]
  bv<-pats_both_boot(v$S,cfg$comparison_boot,as.integer((as.double(cfg$seed)+11001)%%2147483646+1))
  bp<-pats_both_boot(p$S,cfg$comparison_boot,as.integer((as.double(cfg$seed)+22001)%%2147483646+1))
  q<-function(x,prob)if(is.null(x))rep(NA_real_,length(f))else
    apply(x,2L,stats::quantile,probs=prob,names=FALSE,type=7)
  diff<-if(is.null(bv))NULL else bp-bv
  rel<-function(x)if(sum(x)>0)100*x/sum(x)else rep(0,length(x))
  tab<-data.frame(Feature=f,Feature_Label=unname(v$labels[f]),N_Validation=nrow(v$S),
    N_Prospective=nrow(p$S),Validation_MeanAbsSHAP=unname(mv),
    Validation_Conditional_Lower95=q(bv,.025),Validation_Conditional_Upper95=q(bv,.975),
    Prospective_MeanAbsSHAP=unname(mp),Prospective_Conditional_Lower95=q(bp,.025),
    Prospective_Conditional_Upper95=q(bp,.975),Difference_Prospective_Minus_Validation=unname(mp-mv),
    Difference_Conditional_Lower95=q(diff,.025),Difference_Conditional_Upper95=q(diff,.975),
    Validation_Rank=as.integer(rank(-mv,ties.method="min")),
    Prospective_Rank=as.integer(rank(-mp,ties.method="min")),
    Validation_Relative_Percent=unname(rel(mv)),Prospective_Relative_Percent=unname(rel(mp)),
    Validation_MeanSignedSHAP=unname(colMeans(v$S)),Prospective_MeanSignedSHAP=unname(colMeans(p$S)))
  tab<-tab[match(fo,tab$Feature),,drop=FALSE];rownames(tab)<-NULL
  dir<-file.path(cfg$output,"03_Cohort_Comparison");dir.create(dir,showWarnings=FALSE)
  pats_csv(tab,file.path(dir,"Comparison_MeanAbsSHAP_Validation84_vs_Prospective58.csv"))
  # SourceRow在两份CSV中不是同一编号体系，必须同时保留Cohort。
  patient<-do.call(rbind,lapply(list(v,p),function(a){
    s<-as.data.frame(a$S);names(s)<-paste0("SHAP_",names(s))
    x<-a$display;names(x)<-paste0("Value_",names(x))
    cbind(data.frame(Cohort=a$cohort,Patient_Key=paste(a$cohort,a$source_rows,sep=":"),
      CohortRow=a$cohort_rows,SourceRow=a$source_rows,Result=ifelse(a$y==1L,"Yes","No"),
      Probability=a$probability,Baseline=a$baseline,Reconstructed=a$baseline+rowSums(a$S)),x,s)
  }))
  pats_csv(patient,file.path(dir,"Both_Cohorts_Patient_SHAP_With_Cohort_Labels.csv"))
  cr<-data.frame(Feature=f,Min=vapply(f,function(nm)min(c(v$display[[nm]],p$display[[nm]])),numeric(1)),
    Max=vapply(f,function(nm)max(c(v$display[[nm]],p$display[[nm]])),numeric(1)))
  pats_csv(cr,file.path(dir,"Common_Feature_Value_Color_Ranges.csv"))
  pats_csv(data.frame(Check=c("Same_frozen_model","Same_preprocessing","Same_training_background",
    "Same_baseline","Mean_not_sum"),Pass=TRUE,Detail=c(v$model_info$sha256,
    v$parent_fingerprint,v$shared_background_id,format(v$baseline,digits=15),"colMeans(abs(S))")),
    file.path(dir,"Shared_Model_Background_Comparison_Audit.csv"))
  if(!is.null(bv))pats_atomic(list(Validation=bv,Prospective=bp,
    Scope="Resampling existing SHAP patient rows; model and training background fixed"),
    file.path(dir,"Conditional_Bootstrap_MeanAbsSHAP.rds"))
  list(table=tab,feature_order=fo,color_range=cr,output_dir=dir)
}

pats_both_plot <- function(v,p,comp,cfg) {
  pats_both_check(v,p);cc<-cfg;cc$output<-comp$output_dir;fo<-comp$feature_order;f<-v$features
  labs<-c(Validation=sprintf("Validation (n = %d)",nrow(v$S)),
    Prospective=sprintf("Prospective (n = %d)",nrow(p$S)))
  colors<-c(Validation="#3B7EA1",Prospective="#D97628");d<-comp$table
  dd<-rbind(data.frame(Feature=d$Feature,Cohort="Validation",Mean=d$Validation_MeanAbsSHAP,
      Lower=d$Validation_Conditional_Lower95,Upper=d$Validation_Conditional_Upper95),
    data.frame(Feature=d$Feature,Cohort="Prospective",Mean=d$Prospective_MeanAbsSHAP,
      Lower=d$Prospective_Conditional_Lower95,Upper=d$Prospective_Conditional_Upper95))
  dd$Feature<-factor(dd$Feature,levels=rev(fo));dd$Cohort<-factor(dd$Cohort,levels=names(labs))
  pd<-ggplot2::position_dodge(width=.78)
  bar<-ggplot2::ggplot(dd,ggplot2::aes(Mean,Feature,fill=Cohort))+
    ggplot2::geom_col(position=pd,width=.70,orientation="y")+
    ggplot2::scale_fill_manual(values=colors,labels=labs,drop=FALSE)+
    ggplot2::scale_y_discrete(labels=function(x)unname(v$labels[x]))+
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(0,.08)))+
    ggplot2::labs(x="Mean |SHAP value| (probability)",y=NULL,fill=NULL)+pats_theme(cfg)+
    ggplot2::theme(legend.position="bottom",axis.text.y=ggplot2::element_text(face="bold",size=pats_plot_option("feature_label_size",12)))
  if(cfg$comparison_boot>0L)bar<-bar+ggplot2::geom_errorbar(ggplot2::aes(xmin=Lower,xmax=Upper),
    position=pd,width=.18,orientation="y",linewidth=.4)
  bl<-do.call(rbind,lapply(list(v,p),function(a)do.call(rbind,lapply(f,function(nm){
    r<-comp$color_range[match(nm,comp$color_range$Feature),]
    x<-a$display[[nm]];value<-if(r$Max>r$Min)(x-r$Min)/(r$Max-r$Min)else rep(.5,length(x))
    data.frame(Cohort=unname(labs[a$cohort]),Feature=nm,SHAP=a$S[,nm],Value=value,
      Y=match(nm,rev(fo))+pats_bee_offsets(a$S[,nm]))
  }))))
  bl$Cohort<-factor(bl$Cohort,levels=unname(labs));lim<-max(abs(bl$SHAP));if(lim<1e-10)lim<-.01
  bee<-ggplot2::ggplot(bl,ggplot2::aes(SHAP,Y,color=Value))+
    ggplot2::geom_vline(xintercept=0,linewidth=.35,color="grey55")+
    ggplot2::geom_point(size=1.8,alpha=.9)+ggplot2::facet_wrap(~Cohort,nrow=1)+
    ggplot2::scale_y_continuous(breaks=seq_along(fo),labels=unname(v$labels[rev(fo)]),limits=c(.4,length(fo)+.6))+
    ggplot2::scale_x_continuous(limits=c(-1.08*lim,1.08*lim))+
    ggplot2::scale_color_gradientn(colors=PATS_PALETTE,limits=c(0,1),breaks=c(0,1),
      labels=c("Low","High"),name="Feature value")+
    ggplot2::labs(x="SHAP value (probability)",y=NULL)+pats_theme(cfg)+
    ggplot2::theme(axis.text.y=ggplot2::element_text(face="bold",size=pats_plot_option("feature_label_size",12)),
      strip.text=ggplot2::element_text(face="bold",size=11),legend.key.height=grid::unit(10,"mm"),
      panel.spacing.x=grid::unit(12,"mm"))
  dl<-do.call(rbind,lapply(list(v,p),function(a)do.call(rbind,lapply(f,function(nm)
    data.frame(Feature=nm,Value=a$display[[nm]],SHAP=a$S[,nm],Cohort=a$cohort)))))
  dl$Feature<-factor(dl$Feature,levels=fo);dl$Cohort<-factor(dl$Cohort,levels=names(labs))
  dep<-ggplot2::ggplot(dl,ggplot2::aes(Value,SHAP,color=Cohort,shape=Cohort))+
    ggplot2::geom_hline(yintercept=0,linetype="dashed",color="grey55",linewidth=.35)+
    ggplot2::geom_point(size=2,alpha=.8)+ggplot2::facet_wrap(~Feature,ncol=3,scales="free_x",
      labeller=ggplot2::as_labeller(v$labels))+
    ggplot2::scale_color_manual(values=colors,labels=labs)+
    ggplot2::scale_shape_manual(values=c(Validation=16,Prospective=17),labels=labs)+
    ggplot2::labs(x="Feature value (original units)",y="SHAP value (probability)",color=NULL,shape=NULL)+
    pats_theme(cfg)+ggplot2::theme(legend.position="bottom")
  caption<-paste0("Same frozen model; shared training background n = ",nrow(v$background),
    "; baseline = ",sprintf("%.3f",v$baseline),".\n",
    if(cfg$comparison_boot>0L)"Intervals: conditional patient-bootstrap 95% intervals. "else"",
    "Common feature order: validation mean absolute SHAP.")
  combined<-patchwork::wrap_plots(list(bar,bee),ncol=1,heights=c(1,1.15))+
    patchwork::plot_annotation(title="Frozen TabPFN V2: cohort-specific SHAP attribution",caption=caption,
      tag_levels="A",theme=ggplot2::theme(plot.title=ggplot2::element_text(family=cfg$font,face="bold",size=16,hjust=.5),
        plot.caption=ggplot2::element_text(family=cfg$font,size=9,hjust=0)))
  pats_save_plot(bar,"Comparison01_MeanAbsSHAP",cc,8.5,5.3)
  pats_save_plot(bee,"Comparison02_Beeswarm_Common_Scale",cc,12.5,5.3)
  pats_save_plot(dep,"Comparison03_Seven_Dependence_By_Cohort",cc,14,9.5)
  pats_save_plot(combined,"Comparison04_MeanAbsSHAP_and_Beeswarm",cc,13,11)
  if(isTRUE(cfg$show))print(combined)
  invisible(combined)
}

pats_both_notes <- function(a) {
  writeLines(c("PA研究：冻结TabPFN V2，验证组与前瞻性组分别进行SHAP分析",
    paste0("解释例数：Validation=",nrow(a$Validation$S),"；Prospective=",nrow(a$Prospective$S),
      if(a$is_preview)"（预览，不是全队列）"else"（全队列）"),
    "原196例上下文、预处理、权重、超参数保持冻结；tabpfn==9.1.0，标准V2权重。",
    paste0("共同背景：原196例训练中一次随机抽取",nrow(a$Validation$background),"例，seed=",a$config$seed),
    paste0("Background ID: ",a$Validation$shared_background_id),
    paste0("共同baseline=背景平均预测概率=",format(a$Validation$baseline,digits=15)),
    "解释Pr(Result=1/Yes)的概率，不解释Youden阈值后的标签，不重新fit模型。",
    "7变量128联盟的经验边际精确KernelSHAP；精确性仅相对于选定有限背景。",
    "背景替换可能产生相关甾体中不常见的组合；SHAP及交互不代表因果或独立效应。",
    "两个队列分别汇总colMeans(abs(S))，不比较贡献总和，不直接平均排名。",
    "共同变量顺序取84例验证组的重要性次序，展示全部7变量，不根据前瞻性结果筛变量。",
    "比较蜂群图使用相同SHAP横轴及变量Low/High颜色范围。",
    "两组逐例CSV仅拼接带队列标签的记录；不以合并结果替代58例独立解释。",
    "SourceRow在不同数据文件中可能重复，Patient_Key由Cohort与SourceRow共同构成。",
    paste0("归因均值bootstrap次数=",a$config$comparison_boot,"；只重抽已有患者SHAP行，不重新拟合TabPFN。"),
    "区间只反映固定模型和背景下的队列抽样波动，不是模型bootstrap内部验证，不包含全开发流程的不确定性。",
    "差值为Prospective减Validation；两组独立重抽样；未进行变量显著性筛选。",
    "归因差异可能反映case mix与特征分布差异；SHAP不能代替AUROC、Brier、校准、ABscore和净获益。",
    "若据前瞻性SHAP选变量、调参或调整阈值，应标为模型更新并另行独立验证。",
    "01_Validation84与02_Prospective58保留此前全套独立图形；跨队列比较请优先看03_Cohort_Comparison。",
    "数值先保存，再绘图；中断后可续跑检查点；仅重绘请使用pats_replot_both。",
    "https://modeloriented.github.io/kernelshap/reference/kernelshap.html",
    "https://shap.readthedocs.io/en/latest/example_notebooks/api_examples/plots/bar.html"),
    file.path(a$output_dir,"READ_ME_Two_Cohort_SHAP.txt"),useBytes=TRUE)
}

pats_run_both <- function(result=NULL,prepared=NULL,cfg=pats_both_config()) {
  z<-if(is.null(prepared))pats_prepare_both(result,cfg)else prepared
  z<-pats_freshen_prepared_both(z);cfg<-z$config
  pats_packages(cfg$install_r);complete<-file.path(cfg$output,"SHAP_Both_Complete.rds")
  if(file.exists(complete))unlink(complete)
  api<-pats_python_api(z$contexts$Validation);handle<-NULL
  on.exit(if(!is.null(handle))api$drop(handle$key),add=TRUE)
  hash<-z$common$weight_sha256
  if(!is.character(hash)||length(hash)!=1L||!grepl("^[[:xdigit:]]{64}$",hash))stop("冻结权重SHA-256不完整。")
  handle<-api$load(z$contexts$Validation$native,hash)
  if(!identical(as.integer(handle$info$n_estimators),as.integer(z$contexts$Validation$hp$n_estimators)))
    stop("冻结n_estimators与bundle不一致。")
  predict_fun<-function(X)api$predict(handle$key,X)
  av<-pats_audit_predictor(z$contexts$Validation,predict_fun,z$common$X)
  ap<-pats_audit_predictor(z$contexts$Prospective,predict_fun,z$common$X)
  if(max(abs(av$background_probability-ap$background_probability))>cfg$batch_tolerance)
    stop("相同训练背景预测不一致。")
  # 只使用第一次核对后的共同概率向量，确保两个数值结果的baseline完全相同。
  ap$background_probability<-av$background_probability
  z$contexts$Validation$shared_predictor_audit<-av;z$contexts$Prospective$shared_predictor_audit<-ap
  manifest<-list(code=PATS_CODE_VERSION,common=z$common,model=handle$info,versions=api$versions,
    kernelshap=as.character(utils::packageVersion("kernelshap")),query_batch=cfg$query_batch,
    baseline=mean(av$background_probability),cohorts=lapply(z$contexts,function(x)
      list(rows=x$cohort_rows,source=x$source_rows,X=x$X,expected=x$expected_explain)))
  fp<-pats_hash(manifest);mf<-file.path(cfg$output,"Shared_Background_Model_Manifest.rds")
  if(file.exists(mf)&&!identical(readRDS(mf)$fingerprint,fp))
    stop("输出目录已有不同模型/背景/队列/计算配置，请使用新目录。")
  pats_atomic(list(fingerprint=fp,manifest=manifest),mf)
  vctx<-z$contexts$Validation;rr<-z$common$training_rows
  pats_csv(data.frame(BackgroundRow=seq_along(rr),TrainingRow=rr,
    Development_SourceRow=z$common$source_rows,vctx$x_train[rr,,drop=FALSE]),
    file.path(cfg$output,"Shared_Background_Training_Patients.csv"))
  pats_csv(data.frame(BackgroundRow=seq_along(rr),z$common$X,Probability=av$background_probability),
    file.path(cfg$output,"Shared_Background_Model_Values_and_Probabilities.csv"))
  pats_log(cfg,"共同背景预检通过；仅载入一个冻结模型，按顺序解释84例及58例。")
  results<-lapply(z$contexts,function(ctx)pats_compute(ctx,predict_fun,handle$info,api$versions,api$version_mismatches))
  api$drop(handle$key);handle<-NULL
  pats_both_check(results$Validation,results$Prospective)
  comp<-pats_both_compare(results$Validation,results$Prospective,cfg)
  a<-list(code_version=PATS_CODE_VERSION,config=cfg,Validation=results$Validation,
    Prospective=results$Prospective,comparison=comp,common_background=z$common,
    shared_fingerprint=fp,is_preview=z$is_preview,output_dir=cfg$output)
  pats_atomic(a,file.path(cfg$output,"TabPFN_SHAP_Both_Cohorts_Results.rds"));pats_both_notes(a)
  if(isTRUE(cfg$cohort_plots))for(nm in names(results))pats_plots(results[[nm]],results[[nm]]$config)
  pats_both_plot(a$Validation,a$Prospective,comp,cfg)
  pats_atomic(list(completed=Sys.time(),fingerprint=fp),complete)
  pats_log(cfg,"双队列SHAP及比较全部完成：",cfg$output)
  print(comp$table[,c("Feature","Validation_MeanAbsSHAP","Prospective_MeanAbsSHAP",
    "Difference_Prospective_Minus_Validation","Validation_Rank","Prospective_Rank")],row.names=FALSE)
  invisible(a)
}

pats_replot_both <- function(result_file,cfg=pats_both_config()) {
  file<-pats_choose(result_file,"请选择TabPFN_SHAP_Both_Cohorts_Results.rds。","TabPFN_SHAP_Both_Cohorts_Results\\.rds$")
  a<-readRDS(file)
  if(!is.list(a)||!all(c("Validation","Prospective","comparison","common_background")%in%names(a)))
    stop("不是本脚本的双队列SHAP结果。")
  pats_packages(cfg$install_r,python=FALSE);root<-pats_new_output_root(dirname(file),cfg$output)
  a$output_dir<-root;a$config$output<-root;a$config$output_is_new<-TRUE
  a$comparison$output_dir<-file.path(root,"03_Cohort_Comparison")
  for(nm in c("dpi","font","show","cohort_plots"))a$config[[nm]]<-cfg[[nm]]
  for(nm in c("Validation","Prospective")) {
    a[[nm]]$output_dir<-file.path(root,if(nm=="Validation")"01_Validation84"else"02_Prospective58")
    a[[nm]]$config$output<-a[[nm]]$output_dir
    for(k in c("dpi","font","waterfall_row","heatmap_order","color_clip"))a[[nm]]$config[[k]]<-cfg[[k]]
    a[[nm]]$config$show<-FALSE
  }
  pats_both_check(a$Validation,a$Prospective)
  if(isTRUE(cfg$cohort_plots))for(nm in c("Validation","Prospective"))pats_plots(a[[nm]],a[[nm]]$config)
  pats_both_plot(a$Validation,a$Prospective,a$comparison,a$config)
  pats_atomic(a,file.path(root,"TabPFN_SHAP_Both_Cohorts_Results.rds"))
  pats_replot_note(root,file,"All cohort and comparison figures; original SHAP values reused")
  message("所有新文件已输出到独立文件夹：",root);invisible(a)
}

pats_start_both_background <- function(prepared,script=PATS_SOURCE_FILE) {
  if(!requireNamespace("rstudioapi",quietly=TRUE)||!rstudioapi::isAvailable())
    stop("RStudio Jobs不可用；请在独立R进程运行，或设置pa.tabshap.background=FALSE。")
  if(!nzchar(script)||!file.exists(script))stop("请保存本文件，再通过source()运行。")
  prepared<-pats_freshen_prepared_both(prepared)
  dir<-file.path(prepared$config$output,"Background_Job");dir.create(dir,showWarnings=FALSE)
  settings<-file.path(dir,"prepared.rds");worker<-file.path(dir,"worker.R")
  saveRDS(prepared,settings,version=3);q<-function(s)encodeString(s,quote='"')
  writeLines(c("options(pa.tabshap.autorun=FALSE)",paste0("source(",q(script),",encoding='UTF-8')"),
    paste0("prepared<-readRDS(",q(settings),")"),"PA_TABPFN_SHAP_BOTH<-pats_run_both(prepared=prepared)"),worker,useBytes=TRUE)
  id<-rstudioapi::jobRunScript(worker,name="Frozen TabPFN V2: SHAP 84 + 58, shared training background",
    importEnv=FALSE,exportEnv="")
  message("已启动独立RStudio Background Job，无需Restart R。输出：",prepared$config$output)
  invisible(list(id=id,output_dir=prepared$config$output,
    result_file=file.path(prepared$config$output,"TabPFN_SHAP_Both_Cohorts_Results.rds"),
    completion_file=file.path(prepared$config$output,"SHAP_Both_Complete.rds")))
}
pats_read_both_background <- function(job=PA_TABPFN_SHAP_BOTH_JOB) {
  if(!file.exists(job$result_file))stop("双队列数值尚未全部完成，请查看Jobs日志：",job$output_dir)
  if(!file.exists(job$completion_file))message("数值已完成；图片可能仍在生成，请查看Jobs日志。")
  readRDS(job$result_file)
}

if(isTRUE(getOption("pa.tabshap.autorun",TRUE))) {
  pats_packages(getOption("pa.tabshap.install_r",TRUE));prepared_both<-pats_prepare_both()
  bg<-prepared_both$config$background
  use_job<-isTRUE(bg)||(identical(bg,"auto")&&reticulate::py_available(initialize=FALSE)&&
    requireNamespace("rstudioapi",quietly=TRUE)&&rstudioapi::isAvailable())
  if(use_job)PA_TABPFN_SHAP_BOTH_JOB<-pats_start_both_background(prepared_both)
  else PA_TABPFN_SHAP_BOTH<-pats_run_both(prepared=prepared_both)
}
