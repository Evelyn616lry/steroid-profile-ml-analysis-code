# =============================================================================
# PA研究：冻结TabPFN V2最终7变量，Validation 84例三变量联合PDP完整R脚本
# 组合A：18-OHF / 18-OXOF / T
# 组合B：18-OHF / 18-OXOF / Cortisone
# 对应原始列：A18OHF / A18OXOF / T（或Cortisone）。
#
# 【运行：无需source任何旧代码，也不重新训练模型】
# source(file.choose(), encoding = "UTF-8")  # 选择本R脚本
# 若当前会话没有PA17_RESULTS，选择原17模型主分析完整结果RDS：
#   PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds
# 仅路径失效时提示选择：原TabPFN_bundle.rds、原280例CSV。
# 必须保留bundle对应的原生冻结模型文件及原V2 checkpoint。
# 不选择SHAP结果RDS；普通SHAP值或交互值不能替代冻结模型预测来计算PDP。
#
# 【可选路径：路径正确时无须再选择文件】
# options(pa.tabpdp.results_rds = "/主分析目录/主分析完整结果.rds",
#   pa.tabpdp.input = "/原数据目录/Training_Test_196+84_280.csv",
#   pa.tabpdp.model_dir = "/主分析目录/02_17Models_CV5x20_ABscore/models",
#   pa.tabpdp.python = "/path/to/study-python/bin/python",
#   pa.tabpdp.output = "")
# source(file.choose(), encoding = "UTF-8")
# 空output自动新建带时间戳的目录；指定已有本脚本目录可复用同一配置的检查点。
#
# 【设置】
# options(pa.tabpdp.grid_n = 11L,                # 每轴基本网格数；增大将明显变慢
#   pa.tabpdp.grid_probs = c(.05, .95),          # 各激素验证集第5-95百分位
#   pa.tabpdp.grid_spacing = "quantile",        # "quantile"或"linear"
#   pa.tabpdp.query_batch = 512L, pa.tabpdp.dpi = 600L,
#   pa.tabpdp.background = "auto",              # RStudio自动用独立Jobs；不是PDP背景
#   pa.tabpdp.show = FALSE, pa.tabpdp.html = TRUE)
# 在原tabpfn==9.1.0环境运行；不安装或升级Python包。
#
# 【后台完成后读取】
# PA_TABPFN_PDP3D <- pa3p_read_background()
# PA_TABPFN_PDP3D$groups$OHF_OXOF_T$table
# PA_TABPFN_PDP3D$groups$OHF_OXOF_Cortisone$table
#
# 【仅重绘：不启动Python】
# options(pa.tabpdp.autorun = FALSE)
# source(file.choose(), encoding = "UTF-8")
# pa3p_replot("/本次输出目录/TabPFN_Validation84_ThreeVariable_PDP_Results.rds")
#
# 计算定义：PD(a,b,c) = mean_{i=1,...,84} f(a,b,c,x[i,其余4变量])。
# 三变量都设为网格值，其余4变量保留验证组每位患者的联合观测值并等权平均。
# 概率为Pr(Result=1/Yes)，不使用阈值，不把其余变量固定为均值或中位数。
# PDP平均人群是Validation84；TabPFN拟合上下文始终是原Training196。
# 坐标回到原始浓度尺度，单位沿用原CSV，不擅自假设单位。
#
# 输出：三轴为三种激素、颜色为平均预测概率的两张三维图及A-B合图；
# 第三激素P25/P50/P75下的三维曲面（高度为概率）及2x3合图；
# 可旋转HTML（可切换三变量图/固定第三变量的曲面）；CSV、RDS、审计、检查点。
# 所有概率色标及曲面概率Z轴统一0-1。点是PDP网格点，不是患者散点。
# 默认每组约11*11*13=1573网格点，两组合计约264264个查询行，可能耗时。
# 精确数量取决于重复分位数；每完成一个第三变量切片保存一次检查点。
#
# PDP显示模型响应，包括主效应及交互；它不是纯交互强度或SHAP交互图。
# 相关激素的矩形网格可能包含少见的组合，5-95%范围也不能消除此问题；
# 结果是冻结模型的描述性解释，不能直接作因果、显著性或手术效果推断。
# 方法：https://scikit-learn.org/stable/modules/partial_dependence.html
# =============================================================================

PA3P_VERSION <- "2026-10-22-validation84-three-variable-pdp-v1"
PA3P_FEATURES <- c("A18OHB", "A18OH11DOX", "Cortisone", "A18OHF",
                   "A18OXOF", "Androstenedione", "T")
PA3P_LABELS <- c(A18OHB="18-OHB", A18OH11DOX="18-OH-DOC", Cortisone="Cortisone",
  A18OHF="18-OHF", A18OXOF="18-OXOF", Androstenedione="Androstenedione", T="T")
PA3P_SPECS <- list(OHF_OXOF_T=c("A18OHF","A18OXOF","T"),
                   OHF_OXOF_Cortisone=c("A18OHF","A18OXOF","Cortisone"))

pa3p_config <- function() {
  op <- function(n,d) getOption(paste0("pa.tabpdp.",n),d)
  cfg <- list(results_rds=op("results_rds",""), input=op("input",""),
    model_dir=op("model_dir",""), output=op("output",""), python=op("python",""),
    device=op("device",NULL), threads=op("threads",NULL),
    install_r=op("install_r",TRUE), strict_versions=op("strict_versions",TRUE),
    resume=op("resume",TRUE), query_batch=op("query_batch",512L),
    reload_tolerance=1e-5, batch_tolerance=1e-5,
    grid_n=op("grid_n",11L), grid_probs=op("grid_probs",c(.05,.95)),
    grid_spacing=op("grid_spacing","quantile"), dpi=op("dpi",600L),
    font=op("font","sans"), background=op("background","auto"),
    html=op("html",TRUE), show=op("show",FALSE), plotly_js=op("plotly_js",""),
    export_slice_singles=op("export_slice_singles",FALSE),
    theta=op("theta",40), phi=op("phi",24), point_cex=op("point_cex",.45))
  for(nm in c("results_rds","input","model_dir","output","python","font","grid_spacing","plotly_js"))
    if(!is.character(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))stop(nm,"须为单个字符串。")
  for(nm in c("query_batch","grid_n","dpi")) {
    z<-cfg[[nm]]
    if(!is.numeric(z)||length(z)!=1L||!is.finite(z)||z<1||z!=as.integer(z))stop(nm,"须为正整数。")
    cfg[[nm]]<-as.integer(z)
  }
  if(cfg$grid_n<3L||cfg$grid_n>51L||cfg$dpi<72L)stop("grid_n须为3-51；dpi>=72。")
  z<-cfg$grid_probs
  if(!is.numeric(z)||length(z)!=2L||any(!is.finite(z))||z[1]<0||z[2]>1||z[1]>=z[2]||
     z[1]>.25||z[2]<.75)stop("grid_probs须为包含P25-P75的递增分位范围，例如c(.05,.95)。")
  if(!cfg$grid_spacing%in%c("quantile","linear"))stop("grid_spacing只能为quantile或linear。")
  for(nm in c("theta","phi","point_cex"))
    if(!is.numeric(cfg[[nm]])||length(cfg[[nm]])!=1L||!is.finite(cfg[[nm]]))stop(nm,"须为有限数值。")
  if(cfg$point_cex<=0||cfg$phi<=0||cfg$phi>=90)stop("point_cex须>0；phi须在0-90度之间。")
  for(nm in c("install_r","strict_versions","resume","html","show","export_slice_singles"))
    if(!is.logical(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))stop(nm,"须为TRUE或FALSE。")
  if(!identical(cfg$background,"auto")&&!identical(cfg$background,TRUE)&&!identical(cfg$background,FALSE))
    stop("background须为'auto'、TRUE或FALSE；此选项只控制RStudio运行进程。")
  cfg
}

pa3p_packages <- function(install=TRUE, python=TRUE) {
  pk<-c("jsonlite",if(python)"reticulate")
  miss<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(miss)&&install)utils::install.packages(miss,repos="https://cloud.r-project.org")
  miss<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(miss))stop("请安装R包：",paste(miss,collapse=", "))
  if(python&&utils::packageVersion("reticulate")<"1.41.0")stop("需要reticulate>=1.41.0。")
}

pa3p_choose <- function(path, prompt, pattern) {
  if (!nzchar(path) || !file.exists(path)) {
    if (!interactive()) stop(prompt, " 请先用相应pa.tabpdp.*选项指定有效路径。", call. = FALSE)
    message(prompt); path <- file.choose()
  }
  path <- normalizePath(path.expand(path), winslash = "/", mustWork = TRUE)
  if (!grepl(pattern, path, ignore.case = TRUE)) stop(prompt, call. = FALSE)
  path
}

pa3p_outcome <- function(x) {
  z <- tolower(trimws(as.character(x))); y <- rep(NA_integer_, length(z))
  y[z %in% c("0", "no", "false")] <- 0L; y[z %in% c("1", "yes", "true")] <- 1L
  if (anyNA(y)) stop("Result须为无缺失0/1或No/Yes。", call. = FALSE)
  y
}

pa3p_numeric <- function(d, features) {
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
pa3p_fit_prep <- function(x, template) {
  d <- pa3p_numeric(x, template$features)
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

pa3p_bake <- function(prep, x) {
  d <- pa3p_numeric(x, prep$features)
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

pa3p_hash <- function(x) {
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f)); saveRDS(x, f, version = 3)
  unname(tools::md5sum(f))
}
pa3p_atomic <- function(x, path) {
  f <- paste0(path, ".tmp"); saveRDS(x, f, version = 3)
  if (file.exists(path)) unlink(path)
  if (!file.rename(f, path)) stop("无法保存：", path)
}
pa3p_json <- function(x) {
  if (is.character(x) && length(x) == 1L && nzchar(x)) jsonlite::fromJSON(x) else x
}

pa3p_prepare <- function(result = NULL, cfg = pa3p_config()) {
  pa3p_packages(cfg$install_r)
  result_path <- ""
  if (is.null(result) && nzchar(cfg$results_rds)) {
    result_path <- pa3p_choose(cfg$results_rds, "请选择17模型完整结果RDS。", "\\.rds$")
    result <- readRDS(result_path)
  }
  if (is.null(result) && exists("PA17_RESULTS", envir = .GlobalEnv, inherits = FALSE))
    result <- get("PA17_RESULTS", envir = .GlobalEnv)
  if (is.null(result)) {
    result_path <- pa3p_choose("", "请选择17模型完整结果RDS（不是单个TabPFN_bundle，也不是R脚本）。", "\\.rds$")
    result <- readRDS(result_path)
  }
  needed <- c("config", "features", "split", "predictions", "model_dir", "fingerprint")
  if (!is.list(result) || !all(needed %in% names(result))) stop("不是匹配的PA17完整结果对象。")
  if (!identical(result$config$tabpfn_version, "V2") || !identical(result$config$tabpfn_package_version, "9.1.0"))
    stop("本脚本要求原主分析为TabPFN V2 / tabpfn9.1.0。")
  features <- as.character(result$features)
  if (length(features) != 7L || anyDuplicated(features) || !setequal(features, PA3P_FEATURES))
    stop("原最终模型不是本次指定的7变量；不能把其他模型当作该模型验证。")
  model_dir <- cfg$model_dir
  candidates <- c(result$model_dir, file.path(result$output_dir, "models"),
    if (nzchar(result_path)) file.path(dirname(result_path), "02_17Models_CV5x20_ABscore", "models"))
  if (!nzchar(model_dir)) {
    ok <- candidates[file.exists(file.path(candidates, "TabPFN_bundle.rds"))]
    if (length(ok)) model_dir <- ok[1L]
  }
  if (!file.exists(file.path(model_dir, "TabPFN_bundle.rds"))) {
    bundle_path <- pa3p_choose("", "请选择原冻结模型TabPFN_bundle.rds。", "TabPFN_bundle\\.rds$")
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
  path <- pa3p_choose(path, "请选择主分析使用的280例原始CSV。", "\\.csv$")
  dat <- NULL
  for (enc in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    d <- tryCatch(suppressWarnings(utils::read.csv(path, check.names = FALSE,
      stringsAsFactors = FALSE, fileEncoding = enc)), error = function(e) NULL)
    if (!is.null(d)) names(d) <- sub("^\ufeff", "", names(d))
    if (!is.null(d) && all(c("Result", features) %in% names(d))) { dat <- d; break }
  }
  if (is.null(dat) || nrow(dat) != 280L || anyDuplicated(names(dat))) stop("CSV须为含Result/指定7变量的原始280例数据。")
  y <- pa3p_outcome(dat$Result); x <- pa3p_numeric(dat, features)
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
  recomputed <- pa3p_fit_prep(xtr, prep)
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
  if (!nzchar(cfg$output)) cfg$output <- file.path(dirname(model_dir), "PDP3D_TabPFN_V2_Top7")
  cfg$output <- path.expand(cfg$output)
  py_record <- pa3p_json(meta$Python)
  if (!nzchar(cfg$python)) {
    p <- py_record$python_executable
    if (is.character(p) && length(p) == 1L && file.exists(p)) cfg$python <- p
    else cfg$python <- tryCatch(reticulate::virtualenv_python(result$config$python_env), error = function(e) "")
  }
  if (!nzchar(cfg$python) || !file.exists(cfg$python)) stop("找不到原Python环境，请设置options(pa.tabpdp.python='/原环境/bin/python')。")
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

PA3P_PYTHON <- r"---(
import os, sys, json, gc, hashlib, uuid
import importlib.metadata as md
import numpy as np
_pa_pdp_models = {}
_pa_pdp_hashes = {}
_pa_pdp_locked_path = None
_pa_pdp_locked_hash = None

def pa_pdp_check(threads=1):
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

def pa_pdp_info(clf):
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
    digest = _pa_pdp_hashes.get(key)
    if digest is None:
        h = hashlib.sha256()
        with open(path, 'rb') as stream:
            for block in iter(lambda: stream.read(1048576), b''): h.update(block)
        digest = h.hexdigest()
        _pa_pdp_hashes[key] = digest
    return dict(model_version='V2', package_version=md.version('tabpfn'), path=path,
        sha256=digest, n_estimators=int(clf.n_estimators),
        architecture=[type(c).__name__ for c in configs])

def pa_pdp_load(path, device, expected_hash):
    global _pa_pdp_locked_path, _pa_pdp_locked_hash
    from tabpfn.model_loading import load_fitted_tabpfn_model
    clf = load_fitted_tabpfn_model(path, device=device)
    info = pa_pdp_info(clf)
    if info['sha256'] != expected_hash:
        raise RuntimeError('Frozen V2 checkpoint SHA-256 differs from the original run.')
    _pa_pdp_locked_path, _pa_pdp_locked_hash = info['path'], info['sha256']
    key = str(uuid.uuid4()); _pa_pdp_models[key] = clf
    return json.dumps(dict(key=key, info=info))

def pa_pdp_predict(key, x):
    from threadpoolctl import threadpool_limits
    clf = _pa_pdp_models[key]
    hit = np.where(np.asarray(clf.classes_) == 1)[0]
    if len(hit) != 1: raise RuntimeError('Positive class 1 is missing or ambiguous.')
    with threadpool_limits(limits=1):
        p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64))[:, hit[0]], dtype=float)
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid TabPFN probability.')
    return np.clip(p, 0, 1)

def pa_pdp_drop(key):
    _pa_pdp_models.pop(key, None); gc.collect()
    if 'torch' in sys.modules:
        import torch
        if torch.cuda.is_available(): torch.cuda.empty_cache()
)---"

pa3p_python_api <- function(ctx) {
  cfg <- ctx$config
  Sys.setenv(TABPFN_DISABLE_TELEMETRY = "1", TABPFN_NO_BROWSER = "1")
  if (!reticulate::py_available(initialize = FALSE)) {
    Sys.setenv(RETICULATE_PYTHON = cfg$python)
    reticulate::use_python(cfg$python, required = TRUE)
  }
  reticulate::py_run_string(PA3P_PYTHON)
  versions <- jsonlite::fromJSON(reticulate::py$pa_pdp_check(cfg$threads))
  core <- intersect(c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy", "python_version"), names(ctx$python_record))
  mismatch <- core[!vapply(core, function(nm) identical(as.character(versions[[nm]]),
                                                     as.character(ctx$python_record[[nm]])), logical(1))]
  if (length(mismatch) && isTRUE(cfg$strict_versions))
    stop("当前Python核心版本与冻结记录不一致：", paste(mismatch, collapse = ", "),
      "。请使用原17模型环境；或明确设置pa.tabpdp.strict_versions=FALSE并报告该差异。")
  list(versions = versions, version_mismatches = mismatch,
    load = function(path, hash) jsonlite::fromJSON(reticulate::py$pa_pdp_load(path, cfg$device, hash)),
    predict = function(key, x) as.numeric(reticulate::py$pa_pdp_predict(key, x)),
    drop = function(key) invisible(reticulate::py$pa_pdp_drop(key)))
}


pa3p_prob <- function(p,n) {
  p<-as.numeric(p)
  if(length(p)!=n||any(!is.finite(p))||any(p < -1e-7|p > 1+1e-7))stop("冻结预测概率长度/数值非法。")
  pmax(0,pmin(1,p))
}
pa3p_chunks <- function(predict_fun,X,batch) {
  X<-as.matrix(X);n<-nrow(X)
  if(!n)return(numeric())
  out<-numeric(n)
  for(start in seq.int(1L,n,by=batch)) {
    ix<-seq.int(start,min(start+batch-1L,n));out[ix]<-pa3p_prob(predict_fun(X[ix,,drop=FALSE]),length(ix))
  }
  out
}
pa3p_log <- function(cfg,...) {
  z<-paste0(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"  ",paste0(...,collapse=""))
  message(z);cat(z,"\n",file=file.path(cfg$output,"Run_log.txt"),append=TRUE)
}
pa3p_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")

# 检查分批预测能否解释同一个逐行函数；不通过时不继续计算百万行。
pa3p_audit_predictor <- function(ctx,predict_fun,bg) {
  cfg<-ctx$config
  p84<-pa3p_prob(predict_fun(ctx$X_test),84L)
  diff84<-max(abs(p84-ctx$expected_test))
  if(diff84>cfg$reload_tolerance)stop("84例冻结模型重载概率不一致；最大差=",signif(diff84,6),"。未开始PDP。")
  pc<-pa3p_prob(predict_fun(ctx$X_cohort),nrow(ctx$X_cohort))
  if(max(abs(pc-ctx$expected_cohort))>cfg$reload_tolerance)stop("解释队列冻结预测与主分析不一致。")
  q<-unique(round(seq(1,nrow(ctx$X),length.out=min(8L,nrow(ctx$X)))))
  real<-ctx$X[q,,drop=FALSE]
  mixed<-bg
  mixed[,1L]<-real[1L,1L]
  probe<-rbind(real,bg,mixed)
  reference<-pa3p_chunks(predict_fun,probe,cfg$query_batch)
  altbatch<-max(1L,min(17L,cfg$query_batch))
  alt<-pa3p_chunks(predict_fun,probe,altbatch)
  reverse_order<-rev(seq_len(nrow(probe)))
  reversed<-pa3p_chunks(predict_fun,probe[reverse_order,,drop=FALSE],cfg$query_batch)[order(reverse_order)]
  singleton<-pa3p_chunks(predict_fun,real,1L)
  repeat_p<-pa3p_chunks(predict_fun,probe,cfg$query_batch)
  bg_alone<-pa3p_chunks(predict_fun,bg,cfg$query_batch)
  real_expected<-ctx$expected_explain[q]
  d<-data.frame(Check=c("Frozen84_reload","Explanation_cohort_reload","Query_batch_alternative",
    "Query_reversed_order","Single_query_vs_saved","Query_repeat","Audit_reference_vs_mixed_batch"),
    MaxAbsDifference=c(diff84,max(abs(pc-ctx$expected_cohort)),max(abs(reference-alt)),
      max(abs(reference-reversed)),max(abs(singleton-real_expected)),max(abs(reference-repeat_p)),
      max(abs(bg_alone-reference[length(q)+seq_len(nrow(bg))]))),
    Tolerance=c(rep(cfg$reload_tolerance,2L),rep(cfg$batch_tolerance,5L)))
  d$Pass<-d$MaxAbsDifference<=d$Tolerance
  pa3p_csv(d,file.path(cfg$output,"Frozen_and_QueryBatch_Audit.csv"))
  if(!all(d$Pass))stop("查询分批/顺序改变了模型预测，不能按当前协议计算同一冻结函数的PDP。请检查审计CSV；未开始SHAP。不要放宽阈值掩盖实质差异。")
  list(audit=d,probability=pc[ctx$cohort_rows],p84=p84,background_probability=bg_alone)
}


# ---- 验证队列、原始坐标网格及冻结概率PDP --------------------------------------
pa3p_finish_context <- function(ctx) {
  cfg<-ctx$config
  if(identical(basename(cfg$output),"PDP3D_TabPFN_V2_Top7"))
    cfg$output<-paste0(cfg$output,"_Validation84_",format(Sys.time(),"%Y%m%d_%H%M%S"))
  ctx$config<-cfg;ctx$X_test<-pa3p_bake(ctx$prep,ctx$x_test)
  ctx$X_train<-pa3p_bake(ctx$prep,ctx$x_train)
  ctx$X<-ctx$X_test;ctx$X_cohort<-ctx$X_test
  ctx$cohort_rows<-seq_len(84L);ctx$source_rows<-ctx$test_rows
  ctx$expected_explain<-ctx$expected_test;ctx$expected_cohort<-ctx$expected_test
  ctx$parent<-NULL
  ctx
}

pa3p_axis <- function(z, cfg, extra=numeric()) {
  if(!is.numeric(z))stop("激素网格输入须为数值。")
  z<-z[is.finite(z)]
  if(length(z)<2L||length(unique(z))<2L)stop("激素在Validation队列缺少至少两个不同的观测值。")
  ends<-as.numeric(stats::quantile(z,cfg$grid_probs,type=7,names=FALSE))
  v<-if(cfg$grid_spacing=="quantile") as.numeric(stats::quantile(z,
    seq(cfg$grid_probs[1],cfg$grid_probs[2],length.out=cfg$grid_n),type=7,names=FALSE))
    else seq(ends[1],ends[2],length.out=cfg$grid_n)
  # seq()的0.5可能有浮点尾差；优先保留精确分位切片，避免重复的近邻平面。
  if(length(extra))v<-v[!vapply(v,function(a)
    any(abs(a-extra)<=1e-12*pmax(1,abs(a),abs(extra))),logical(1))]
  v<-sort(unique(c(v,extra)))
  if(length(v)<2L)stop("指定分位范围内激素取值没有变化；请核对数据或调整grid_probs。")
  v
}

pa3p_make_grid <- function(ctx, features) {
  cfg<-ctx$config;raw<-ctx$x_test
  slices<-as.numeric(stats::quantile(raw[[features[3]]],c(.25,.5,.75),na.rm=TRUE,
                                    names=FALSE,type=7))
  axes<-lapply(seq_along(features),function(j)pa3p_axis(raw[[features[j]]],cfg,
    extra=if(j==3L)slices else numeric()))
  names(axes)<-features
  grid<-do.call(expand.grid,c(unname(axes),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE))
  names(grid)<-features
  # 仅为得到3个网格变量的冻结变换值；其余列不会用于覆盖PDP参考患者。
  prototype<-raw[rep(1L,nrow(grid)),,drop=FALSE]
  prototype[,features]<-grid
  G<-pa3p_bake(ctx$prep,prototype)[,features,drop=FALSE]
  list(features=features,axes=axes,grid=grid,G=G,
    slices=data.frame(Percentile=c("P25","P50","P75"),Value=slices,
                      AxisIndex=match(slices,axes[[3L]])),
    observed_nonmissing=vapply(raw[features],function(z)sum(is.finite(z)),integer(1)))
}

pa3p_compute_group <- function(ctx, spec, predict_fun, fingerprint, group_dir) {
  cfg<-ctx$config;n<-nrow(ctx$X_test);g<-spec$grid;K<-nrow(g);values<-rep(NA_real_,K)
  if(n!=84L||ncol(ctx$X_test)!=7L)stop("PDP参考矩阵必须是Validation 84x7。")
  if(!dir.exists(group_dir)&&!dir.create(group_dir,recursive=TRUE))stop("无法创建PDP检查点目录。")
  zindex<-match(g[[3L]],spec$axes[[3L]])
  per_block<-max(1L,as.integer(floor(cfg$query_batch/n)))
  new_points<-0L;reused<-0L;t0<-Sys.time()
  for(k in seq_along(spec$axes[[3L]])) {
    ix<-which(zindex==k);file<-file.path(group_dir,sprintf("slice_%03d.rds",k))
    cp<-if(cfg$resume&&file.exists(file))readRDS(file)else NULL
    if(!is.null(cp)) {
      if(!identical(cp$fingerprint,fingerprint)||!identical(cp$rows,ix)||
         length(cp$PDP)!=length(ix)||any(!is.finite(cp$PDP))||any(cp$PDP<0|cp$PDP>1))
        stop("PDP切片检查点与本次模型/数据/网格不一致：",file)
      values[ix]<-cp$PDP;reused<-reused+length(ix)
    } else {
      for(start in seq.int(1L,length(ix),by=per_block)) {
        at<-ix[seq.int(start,min(start+per_block-1L,length(ix)))]
        Q<-ctx$X_test[rep(seq_len(n),times=length(at)),,drop=FALSE]
        Q[,spec$features]<-spec$G[rep(at,each=n),,drop=FALSE]
        pr<-pa3p_chunks(predict_fun,Q,cfg$query_batch)
        values[at]<-colMeans(matrix(pr,nrow=n,ncol=length(at)))
        new_points<-new_points+length(at)
      }
      pa3p_atomic(list(fingerprint=fingerprint,rows=ix,PDP=values[ix]),file)
    }
    elapsed<-as.numeric(difftime(Sys.time(),t0,units="mins"))
    eta<-if(new_points)elapsed/new_points*sum(!is.finite(values))else NA_real_
    pa3p_log(cfg,paste(spec$features,collapse="/"),"；切片 ",k,"/",length(spec$axes[[3L]]),
      "；网格完成 ",sum(is.finite(values)),"/",K,"；复用=",reused,
      "；本次分钟=",round(elapsed,2),"；剩余估计分钟=",if(is.finite(eta))round(eta,1)else"NA")
  }
  if(any(!is.finite(values)))stop("PDP网格计算不完整。")
  spec$table<-data.frame(g,PDP_Probability=values,Reference_N=84L,check.names=FALSE)
  spec$cube<-array(values,dim=vapply(spec$axes,length,integer(1)))
  spec$G<-NULL
  spec
}

pa3p_compute <- function(ctx, predict_fun, model_info, versions, audit) {
  cfg<-ctx$config
  specs<-lapply(PA3P_SPECS,function(f)pa3p_make_grid(ctx,f))
  manifest<-list(code=PA3P_VERSION,parent_fingerprint=ctx$parent_fingerprint,
    input_md5=ctx$input_md5,native_md5=unname(tools::md5sum(ctx$native)),
    model_info=model_info,versions=versions,features=ctx$features,prep=ctx$prep,
    reference="Validation84",source_rows=ctx$test_rows,X_reference=ctx$X_test,
    raw_reference=ctx$x_test,grids=lapply(specs,function(z)z[c("features","axes","grid","slices")]),
    query_batch=cfg$query_batch,engine_hash=pa3p_hash(list(body(pa3p_compute_group),body(pa3p_chunks))))
  fp<-pa3p_hash(manifest);mf<-file.path(cfg$output,"PDP3D_Manifest.rds")
  if(file.exists(mf)) {
    if(!identical(readRDS(mf)$fingerprint,fp))stop("该输出目录已有不同模型/数据/网格；请指定新的pa.tabpdp.output。")
  } else pa3p_atomic(list(fingerprint=fp,manifest=manifest),mf)
  count<-sum(vapply(specs,function(z)nrow(z$grid),integer(1)))
  pa3p_log(cfg,"Validation84作为等权平均人群；原Training196上下文冻结。两组网格共",count,
    "点，约",count*84L,"个查询行。不拟合、不选择阈值。")
  groups<-lapply(names(specs),function(nm)pa3p_compute_group(ctx,specs[[nm]],predict_fun,fp,
    file.path(cfg$output,"checkpoints",nm)))
  names(groups)<-names(specs)
  result<-list(code_version=PA3P_VERSION,cohort="Validation",N=84L,features=ctx$features,
    model_info=model_info,versions=versions,prep=ctx$prep,hp=ctx$hp,
    source_rows=ctx$test_rows,raw_validation=ctx$x_test,validation_probability=audit$p84,
    original_validation_probability=ctx$expected_test,groups=groups,
    frozen_audit=audit$audit,config=cfg,output_dir=cfg$output,fingerprint=fp,
    parent_fingerprint=ctx$parent_fingerprint,parent_result=ctx$result_path,
    method="Three-feature brute-force PDP averaged equally over all 84 Validation patients",
    scale="Pr(Result=1/Yes); probability",context="Original frozen Training196 context")
  pa3p_atomic(result,file.path(cfg$output,"TabPFN_Validation84_ThreeVariable_PDP_Results.rds"))
  for(nm in names(groups)) {
    z<-groups[[nm]]
    pa3p_csv(z$table,file.path(cfg$output,paste0(nm,"_PDP_Grid.csv")))
    pa3p_csv(z$slices,file.path(cfg$output,paste0(nm,"_ThirdFeature_Quartiles.csv")))
  }
  pa3p_csv(data.frame(CohortRow=seq_len(84L),SourceRow=ctx$test_rows,
    Original_Probability=ctx$expected_test,Reloaded_Probability=audit$p84,
    Abs_Difference=abs(ctx$expected_test-audit$p84)),
    file.path(cfg$output,"Validation84_Frozen_Probability_Audit.csv"))
  pa3p_csv(data.frame(CohortRow=seq_len(84L),SourceRow=ctx$test_rows,ctx$x_test),
    file.path(cfg$output,"Validation84_PDP_Reference_Patients.csv"))
  utils::capture.output(utils::sessionInfo(),file=file.path(cfg$output,"R_sessionInfo.txt"))
  writeLines(c("PA研究：冻结TabPFN V2最终7变量，Validation84三变量联合偏依赖图。",
    "PD(a,b,c) = (1/84) * sum_i f(a,b,c,x_i,remaining_4_features).",
    "PDP平均人群：Validation全部84例，等权；其余4变量保留每位患者的联合取值。",
    "训练196例上下文、变量顺序、预处理、权重及n_estimators冻结；没有重新fit。",
    "解释Pr(Result=1/Yes)的平均预测概率，不阈值化、不选择阈值、不做Bootstrap。",
    "原CSV坐标按冻结预处理变换后进入模型；图轴仍显示原始浓度数值和原CSV单位。",
    paste0("Grid spacing: ",cfg$grid_spacing,"; base grid_n=",cfg$grid_n,
      "; percentiles=",paste(cfg$grid_probs,collapse=",")),
    "分位数网格仅用相应变量的非缺失Validation观测值；NA参考值按冻结规则填补。",
    "第三变量额外精确加入P25/P50/P75作为切片；重复取值自动去重。",
    "三轴图：X=18-OHF、Y=18-OXOF、Z=T或Cortisone；颜色=平均预测概率。",
    "曲面图：X=18-OHF、Y=18-OXOF、Z=平均预测概率；第三变量固定为注明的分位值。",
    "两种展示使用同一三变量PDP结果；曲面仍对其余4变量平均。",
    "所有概率颜色及曲面概率轴均为0-1；无额外平滑或插值模型。",
    "网格点不是患者散点；PDP包含主效应与交互，不能当作纯三阶交互强度。",
    "矩形网格可能产生相关激素中少见的组合；5-95%截取也不能排除这种情况。",
    "它是指定平均人群和冻结模型的描述，不是因果效应、统计显著性或治疗效果。",
    "HTML可旋转、缩放、悬停读取；可切换为固定第三变量的概率曲面。",
    "HTML优先内嵌Plotly.js；下载受限时改为CDN链接，需要联网打开。",
    "重绘调用pa3p_replot；续算需指定原输出目录且数值配置完全一致。",
    paste0("Model weights SHA-256: ",model_info$sha256),
    "https://scikit-learn.org/stable/modules/partial_dependence.html"),
    file.path(cfg$output,"READ_ME_ThreeVariable_PDP.txt"),useBytes=TRUE)
  result
}

# ---- 静态科学图；不依赖浏览器截图、Kaleido或额外三维绘图R包 ------------------
pa3p_colors <- function(p,alpha=1) {
  pal<-grDevices::hcl.colors(256L,"Viridis")
  ix<-pmax(1L,pmin(256L,as.integer(floor(p*255))+1L))
  grDevices::adjustcolor(pal[ix],alpha.f=alpha)
}

pa3p_cloud <- function(z,cfg,title="") {
  f<-z$features;axes<-z$axes;d<-z$table
  graphics::par(mar=c(4,3,4,1),mgp=c(2,.5,0),family=cfg$font)
  xr<-range(axes[[1L]]);yr<-range(axes[[2L]]);zr<-range(axes[[3L]])
  pm<-graphics::persp(x=xr,y=yr,z=matrix(zr[1L],2L,2L),zlim=zr,
    xlab=unname(PA3P_LABELS[f[1L]]),ylab=unname(PA3P_LABELS[f[2L]]),
    zlab=unname(PA3P_LABELS[f[3L]]),theta=cfg$theta,phi=cfg$phi,
    expand=.8,col=NA,border=NA,shade=0,box=TRUE,axes=TRUE,
    ticktype="detailed",nticks=4,cex.axis=.72,cex.lab=.9,lwd=.6)
  coords<-as.matrix(d[,f,drop=FALSE]);h<-cbind(coords,1)%*%pm
  # 按投影深度从远到近绘制，便于观察内部网格；透明度只影响显示。
  ord<-order(h[,3L]/h[,4L],decreasing=TRUE)
  xy<-grDevices::trans3d(coords[ord,1L],coords[ord,2L],coords[ord,3L],pmat=pm)
  graphics::points(xy$x,xy$y,pch=16,cex=cfg$point_cex,
    col=pa3p_colors(d$PDP_Probability[ord],.72))
  graphics::title(main=title,cex.main=1.02,line=1.6)
  graphics::mtext("Validation Cohort",side=3,line=.3,cex=.9)
  invisible(pm)
}

pa3p_surface <- function(z,k,cfg,title="") {
  x<-z$axes[[1L]];y<-z$axes[[2L]];v<-z$cube[,,k]
  nx<-length(x);ny<-length(y)
  cell<-(v[-nx,-ny,drop=FALSE]+v[-1L,-ny,drop=FALSE]+
           v[-nx,-1L,drop=FALSE]+v[-1L,-1L,drop=FALSE])/4
  graphics::par(mar=c(3.2,2.2,3,1.3),mgp=c(2,.5,0),family=cfg$font)
  graphics::persp(x,y,v,zlim=c(0,1),theta=cfg$theta,phi=cfg$phi,expand=.7,
    xlab="18-OHF",ylab="18-OXOF",zlab="PDP probability",
    col=pa3p_colors(cell),border=grDevices::adjustcolor("white",.35),shade=0,
    ticktype="detailed",nticks=4,cex.axis=.65,cex.lab=.8,lwd=.4,
    main=title,cex.main=.9)
}

pa3p_colorbar <- function(cfg) {
  graphics::par(mar=c(4,0,4,3.7),family=cfg$font)
  v<-seq(0,1,length.out=256L)
  graphics::image(c(0,1),v,matrix(rep(v,each=2L),nrow=2L),
    col=grDevices::hcl.colors(256L,"Viridis"),axes=FALSE,xlab="",ylab="",useRaster=TRUE)
  graphics::axis(4,at=seq(0,1,.2),labels=sprintf("%.1f",seq(0,1,.2)),las=1,
    cex.axis=.8,tck=-.2,lwd=.5)
  graphics::mtext("PDP probability",side=4,line=2.7,cex=.85)
  graphics::box(lwd=.5)
}

pa3p_save_static <- function(stem,width,height,draw,cfg) {
  pdf_file<-paste0(stem,".pdf");png_file<-paste0(stem,".png")
  if(capabilities("cairo"))grDevices::cairo_pdf(pdf_file,width=width,height=height,family=cfg$font)
  else grDevices::pdf(pdf_file,width=width,height=height,family=cfg$font,useDingbats=FALSE)
  tryCatch(draw(),finally=grDevices::dev.off())
  if(capabilities("cairo"))grDevices::png(png_file,width=width,height=height,units="in",res=cfg$dpi,type="cairo")
  else grDevices::png(png_file,width=width,height=height,units="in",res=cfg$dpi)
  tryCatch(draw(),finally=grDevices::dev.off())
  invisible(c(pdf_file,png_file))
}

# 交互图使用Plotly.js；R只需jsonlite。优先内嵌JS，生成可离线打开的单文件HTML。
pa3p_js_tag <- function(out,cfg) {
  url<-"https://cdn.plot.ly/plotly-2.35.2.min.js"
  path<-cfg$plotly_js
  if(nzchar(path)&&!file.exists(path))stop("指定的pa.tabpdp.plotly_js文件不存在。")
  if(!nzchar(path)) {
    asset<-file.path(out,"_assets");dir.create(asset,showWarnings=FALSE)
    path<-file.path(asset,"plotly-2.35.2.min.js")
    if(!file.exists(path)||file.info(path)$size<100000L) {
      ok<-tryCatch({status<-utils::download.file(url,path,mode="wb",quiet=TRUE);status==0L},
                   error=function(e)FALSE)
      if(!ok&&file.exists(path))unlink(path)
    }
  }
  if(file.exists(path)&&file.info(path)$size>100000L) {
    js<-paste(readLines(path,warn=FALSE,encoding="UTF-8"),collapse="\n")
    # 防止库文本中的HTML结束标签提前关闭script元素。
    js<-gsub("</script","<\\/script",js,fixed=TRUE)
    list(tag=paste0("<script>\n",js,"\n</script>"),embedded=TRUE)
  } else list(tag=paste0('<script src="',url,'"></script>'),embedded=FALSE)
}

pa3p_save_html <- function(a,cfg) {
  payload<-lapply(names(a$groups),function(nm) {
    z<-a$groups[[nm]]
    list(id=nm,labels=unname(PA3P_LABELS[z$features]),axes=unname(z$axes),
      values=lapply(seq_along(z$axes[[3L]]),function(k)
        lapply(seq_along(z$axes[[2L]]),function(j)as.numeric(z$cube[,j,k]))),
      slices=z$slices,reference_n=84L)
  })
  json<-jsonlite::toJSON(payload,auto_unbox=TRUE,digits=16,na="null")
  js<-pa3p_js_tag(a$output_dir,cfg)
  head<-c('<!doctype html><html lang="en"><head><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width,initial-scale=1">',
    '<title>TabPFN | Validation Cohort | Three-variable PDP</title>',
    '<style>body{font:15px system-ui,sans-serif;color:#17202a;background:#f7f8fa;margin:0;padding:24px}',
    'h1{font-size:23px;margin:0 0 6px}p{line-height:1.5;margin:8px 0}.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px;margin-top:18px}',
    '.card{background:white;border:1px solid #e4e7eb;border-radius:10px;overflow:hidden;padding:16px}.controls{display:flex;flex-wrap:wrap;gap:12px;align-items:center}',
    'select{font:inherit;padding:5px 7px;max-width:240px}.plot{height:600px;width:100%}.small{color:#5c6470;font-size:13px}.error{color:#b52d2d}',
    '@media(max-width:1050px){.grid{grid-template-columns:1fr}.plot{height:560px}}</style>',
    js$tag,'</head><body><h1>Three-variable partial dependence</h1>',
    '<p>Frozen TabPFN V2 &middot; Validation Cohort</p>',
    '<p>Each point averages predicted Pr(Result = Yes) over all 84 Validation patients, retaining their other four features. Colors use the same 0&ndash;1 scale.</p>',
    '<div id="error" class="error"></div><div class="grid" id="cards"></div>',
    '<p class="small">Coordinates use the original data scale. The three-axis view maps probability to color. The surface view fixes the third hormone and maps probability to height. Grid combinations may be rare when hormones are correlated; these are model descriptions, not causal effects.</p>',
    '<script>')
  script<-r"---(
const PDP_DATA = __PAYLOAD__;
function fmt(v) {return Number.parseFloat(Number(v).toPrecision(5)).toString();}
function axis(title) {return {title:{text:title},showbackground:true,backgroundcolor:'#fafafa',gridcolor:'#dddddd',zeroline:false,nticks:5};}
function renderCard(d, index) {
  const card=document.createElement('section');card.className='card';
  const heading=document.createElement('h2');heading.style.fontSize='18px';heading.textContent=d.labels.join(' / ');card.appendChild(heading);
  const controls=document.createElement('div');controls.className='controls';
  const mode=document.createElement('select');
  [['three_axes','Three hormones as X/Y/Z'],['surface','Probability surface']].forEach(([v,t])=>{const o=document.createElement('option');o.value=v;o.textContent=t;mode.appendChild(o);});
  const fixed=document.createElement('select');
  d.axes[2].forEach((v,k)=>{const o=document.createElement('option');o.value=k;
    const qs=d.slices.filter(q=>q.AxisIndex===k+1).map(q=>q.Percentile).join('/');
    o.textContent=d.labels[2]+' = '+fmt(v)+(qs?' ('+qs+')':'');fixed.appendChild(o);});
  const median=d.slices.find(q=>q.Percentile==='P50');fixed.value=median.AxisIndex-1;
  controls.append(mode,fixed);card.appendChild(controls);
  const el=document.createElement('div');el.className='plot';el.id='plot'+index;card.appendChild(el);
  document.getElementById('cards').appendChild(card);
  const bar={title:{text:'PDP probability'},tickvals:[0,.2,.4,.6,.8,1],tickformat:'.1f',len:.7};
  function draw() {
    fixed.disabled=mode.value==='three_axes';let trace,scene;
    if(mode.value==='three_axes') {
      const x=[],y=[],z=[],c=[];
      d.axes[2].forEach((zv,k)=>d.axes[1].forEach((yv,j)=>d.axes[0].forEach((xv,i)=>{
        x.push(xv);y.push(yv);z.push(zv);c.push(d.values[k][j][i]);
      })));
      trace={type:'scatter3d',mode:'markers',x,y,z,customdata:c,
        marker:{size:3.1,opacity:.75,color:c,colorscale:'Viridis',cmin:0,cmax:1,colorbar:bar},
        hovertemplate:d.labels[0]+': %{x:.5g}<br>'+d.labels[1]+': %{y:.5g}<br>'+d.labels[2]+': %{z:.5g}<br>PDP probability: %{customdata:.4f}<extra></extra>'};
      scene={xaxis:axis(d.labels[0]),yaxis:axis(d.labels[1]),zaxis:axis(d.labels[2])};
    } else {
      const k=Number(fixed.value);
      trace={type:'surface',x:d.axes[0],y:d.axes[1],z:d.values[k],surfacecolor:d.values[k],
        colorscale:'Viridis',cmin:0,cmax:1,colorbar:bar,
        hovertemplate:d.labels[0]+': %{x:.5g}<br>'+d.labels[1]+': %{y:.5g}<br>'+d.labels[2]+' = '+fmt(d.axes[2][k])+'<br>PDP probability: %{z:.4f}<extra></extra>'};
      scene={xaxis:axis(d.labels[0]),yaxis:axis(d.labels[1]),zaxis:{...axis('PDP probability'),range:[0,1],tickvals:[0,.2,.4,.6,.8,1]}};
    }
    scene.aspectmode='cube';scene.camera={eye:{x:1.65,y:1.55,z:1.05}};
    Plotly.react(el,[trace],{scene,margin:{l:0,r:0,t:10,b:0},paper_bgcolor:'white',font:{family:'Arial, sans-serif',size:12},showlegend:false},
      {responsive:true,displaylogo:false,toImageButtonOptions:{format:'png',filename:d.id+'_PDP',width:1800,height:1500,scale:2}});
  }
  mode.addEventListener('change',draw);fixed.addEventListener('change',draw);draw();
}
if(typeof Plotly==='undefined') document.getElementById('error').textContent='Plotly.js could not load. Open with an internet connection or set pa.tabpdp.plotly_js to a local Plotly.js file and rerun pa3p_replot().';
else PDP_DATA.forEach(renderCard);
)---"
  script<-sub("__PAYLOAD__",as.character(json),script,fixed=TRUE)
  file<-file.path(a$output_dir,"Validation84_TabPFN_Two_ThreeVariable_PDP_Interactive.html")
  writeLines(c(head,script,'</script></body></html>'),file,useBytes=TRUE)
  message("交互HTML已生成；Plotly.js",if(js$embedded)"已内嵌，可离线打开。"else"使用在线链接，打开时需要联网。")
  invisible(file)
}

pa3p_render <- function(a,cfg=a$config) {
  out<-a$output_dir;gs<-a$groups
  if(!is.list(gs)||length(gs)!=2L||a$N!=84L)stop("不是匹配的Validation84两组三变量PDP结果。")
  pa3p_packages(cfg$install_r,python=FALSE)
  for(nm in names(gs)) {
    z<-gs[[nm]]
    draw<-local({zz<-z;function(){graphics::layout(matrix(1:2,nrow=1),widths=c(1,.18));
      pa3p_cloud(zz,cfg,paste(unname(PA3P_LABELS[zz$features]),collapse=" / "));pa3p_colorbar(cfg)}})
    pa3p_save_static(file.path(out,paste0(nm,"_ThreeVariable_PDP")),8,6.5,draw,cfg)
  }
  combined<-function() {
    graphics::layout(matrix(1:3,nrow=1),widths=c(1,1,.20))
    for(j in seq_along(gs))pa3p_cloud(gs[[j]],cfg,paste0(LETTERS[j],"  ",
      paste(unname(PA3P_LABELS[gs[[j]]$features]),collapse=" / ")))
    pa3p_colorbar(cfg)
  }
  pa3p_save_static(file.path(out,"Validation84_TabPFN_ThreeVariable_PDP_AB_Combined"),
                   14,6.2,combined,cfg)
  slices<-function() {
    graphics::layout(matrix(c(1,2,3,7,4,5,6,7),nrow=2,byrow=TRUE),widths=c(1,1,1,.25))
    for(j in seq_along(gs)) {
      z<-gs[[j]]
      for(k in seq_len(3L))pa3p_surface(z,z$slices$AxisIndex[k],cfg,paste0(
        unname(PA3P_LABELS[z$features[3]])," = ",format(signif(z$slices$Value[k],4),trim=TRUE),
        " (",z$slices$Percentile[k],")"))
    }
    pa3p_colorbar(cfg)
  }
  pa3p_save_static(file.path(out,"Validation84_TabPFN_PDP_Probability_Surfaces_2x3"),
                   15,10,slices,cfg)
  if(cfg$export_slice_singles)for(nm in names(gs))for(k in seq_len(3L)) {
    z<-gs[[nm]];kk<-k
    draw<-local({zz<-z;ii<-kk;function(){graphics::layout(matrix(1:2,nrow=1),widths=c(1,.18));
      pa3p_surface(zz,zz$slices$AxisIndex[ii],cfg,paste0(unname(PA3P_LABELS[zz$features[3]]),
        " = ",signif(zz$slices$Value[ii],4)," (",zz$slices$Percentile[ii],")"));pa3p_colorbar(cfg)}})
    pa3p_save_static(file.path(out,paste0(nm,"_Surface_",z$slices$Percentile[k])),8,6.5,draw,cfg)
  }
  if(cfg$html)pa3p_save_html(a,cfg)
  if(cfg$show&&interactive()){grDevices::dev.new(width=14,height=6.2);combined()}
  invisible(a)
}

# ---- 运行及RStudio后台进程 ----------------------------------------------------
run_pa_tabpfn_pdp3d <- function(result=NULL,prepared=NULL,cfg=pa3p_config()) {
  ctx<-if(is.null(prepared))pa3p_finish_context(pa3p_prepare(result,cfg))else prepared
  cfg<-ctx$config;pa3p_packages(cfg$install_r)
  dir.create(cfg$output,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(cfg$output))stop("无法创建输出目录：",cfg$output)
  cfg$output<-normalizePath(cfg$output,winslash="/",mustWork=TRUE);ctx$config<-cfg
  api<-pa3p_python_api(ctx);handle<-NULL
  on.exit(if(!is.null(handle))api$drop(handle$key),add=TRUE)
  hash<-ctx$bundle$metadata$tabpfn_weight_sha256
  if(!is.character(hash)||length(hash)!=1L||!grepl("^[[:xdigit:]]{64}$",hash))
    stop("原bundle缺少完整的冻结权重SHA-256。")
  handle<-api$load(ctx$native,hash)
  if(!identical(as.integer(handle$info$n_estimators),as.integer(ctx$hp$n_estimators)))
    stop("冻结n_estimators与原bundle不一致。")
  predict_fun<-function(X)api$predict(handle$key,X)
  # 此处的probe只用于比较分批及顺序，不是PDP的平均人群。
  audit<-pa3p_audit_predictor(ctx,predict_fun,ctx$X_train[seq_len(12L),,drop=FALSE])
  pa3p_log(cfg,"原Validation84冻结概率、分批、顺序、重复预测核对通过。")
  a<-pa3p_compute(ctx,predict_fun,handle$info,api$versions,audit)
  api$drop(handle$key);handle<-NULL
  pa3p_render(a,cfg)
  pa3p_atomic(list(completed=Sys.time(),fingerprint=a$fingerprint),
              file.path(cfg$output,"PDP3D_Complete.rds"))
  pa3p_log(cfg,"两组三变量PDP全部完成：",cfg$output)
  invisible(a)
}

pa3p_replot <- function(file,cfg=pa3p_config()) {
  if(dir.exists(file))file<-file.path(file,"TabPFN_Validation84_ThreeVariable_PDP_Results.rds")
  if(!file.exists(file))stop("找不到本脚本生成的PDP结果RDS。")
  a<-readRDS(file)
  if(!is.list(a)||!identical(a$cohort,"Validation")||a$N!=84L||is.null(a$groups))
    stop("不是匹配的Validation84三变量PDP结果。")
  a$output_dir<-normalizePath(dirname(file),winslash="/",mustWork=TRUE)
  pa3p_render(a,cfg)
  invisible(a)
}

PA3P_SOURCE_FILE<-local({
  files<-lapply(sys.frames(),function(f)f$ofile)
  files<-Filter(function(x)is.character(x)&&length(x)==1L&&file.exists(x),files)
  if(length(files))normalizePath(tail(files,1L)[[1L]],winslash="/",mustWork=TRUE)else""
})

pa3p_start_background <- function(prepared,script=PA3P_SOURCE_FILE) {
  if(!requireNamespace("rstudioapi",quietly=TRUE)||!rstudioapi::isAvailable())
    stop("RStudio Jobs不可用；请设pa.tabpdp.background=FALSE在原Python环境的独立R会话运行。")
  if(!nzchar(script)||!file.exists(script))stop("请保存完整脚本后通过source()运行。")
  jobdir<-tempfile("pa_tabpfn_pdp3d_job_");dir.create(jobdir)
  settings<-file.path(jobdir,"prepared.rds");worker<-file.path(jobdir,"worker.R")
  saveRDS(prepared,settings,version=3);q<-function(s)encodeString(s,quote='"')
  writeLines(c("options(pa.tabpdp.autorun=FALSE)",paste0("source(",q(script),",encoding='UTF-8')"),
    paste0("prepared<-readRDS(",q(settings),")"),
    "PA_TABPFN_PDP3D<-run_pa_tabpfn_pdp3d(prepared=prepared)"),worker,useBytes=TRUE)
  id<-rstudioapi::jobRunScript(worker,name="Frozen TabPFN V2: Validation84 three-variable PDP",
                              importEnv=FALSE,exportEnv="")
  message("已启动独立RStudio Background Job，无需Restart R。请保持RStudio开启。输出：",prepared$config$output)
  invisible(list(id=id,output_dir=prepared$config$output,
    result_file=file.path(prepared$config$output,"TabPFN_Validation84_ThreeVariable_PDP_Results.rds"),
    completion_file=file.path(prepared$config$output,"PDP3D_Complete.rds")))
}

pa3p_read_background <- function(job=PA_TABPFN_PDP3D_JOB) {
  if(!file.exists(job$result_file))stop("PDP数值尚未完成，请查看Jobs日志：",job$output_dir)
  if(!file.exists(job$completion_file))message("数值已完成，图片或HTML可能仍在生成。")
  readRDS(job$result_file)
}

if(isTRUE(getOption("pa.tabpdp.autorun",TRUE))) {
  PA3P_PREPARED<-pa3p_finish_context(pa3p_prepare())
  bg<-PA3P_PREPARED$config$background
  available<-requireNamespace("rstudioapi",quietly=TRUE)&&rstudioapi::isAvailable()
  use_job<-isTRUE(bg)||(identical(bg,"auto")&&available)
  if(use_job)PA_TABPFN_PDP3D_JOB<-pa3p_start_background(PA3P_PREPARED)
  else PA_TABPFN_PDP3D<-run_pa_tabpfn_pdp3d(prepared=PA3P_PREPARED)
}
