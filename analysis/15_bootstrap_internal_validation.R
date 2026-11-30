# =============================================================================
# PA研究：最终TabPFN V2 + 指定7变量，Bootstrap内部验证（完整独立脚本）
# 适配：PA29_LASSOmin_Top7_17Models_5Fold20_ABscore_3Cohorts_TabPFN_V2_Complete.R
# 日期：2026-10-16；TabPFN代数=V2；Python tabpfn软件包=9.1.0。
#
# 默认运行：先完成17模型主分析，然后运行本文件。
#   options(pa.tabboot.B = 1000L, pa.tabboot.autorun = TRUE)
#   source(file.choose(), encoding = "UTF-8")
# 自动读取当前PA17_RESULTS；若不存在，选择17模型完整结果RDS（不是R脚本，
# 不是TabPFN_bundle.rds）。如果原始CSV路径失效，按提示重新选择280例原始CSV。
#
# 可选：
#   options(pa.tabboot.results_rds = "/目录/PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
#   options(pa.tabboot.input = "/目录/Training_Test_196+84_280(5).csv")
#   options(pa.tabboot.model_dir = "/目录/02_17Models_CV5x20_ABscore/models")
#   options(pa.tabboot.output = "/目录/Bootstrap_TabPFN_V2_Top7")
#   options(pa.tabboot.python = "/原分析环境/bin/python") # 默认读取原运行记录
#   options(pa.tabboot.device = "cpu", pa.tabboot.threads = 1L)
#   options(pa.tabboot.background = "auto") # 已初始化Python时，RStudio独立Jobs运行
#   options(pa.tabboot.background = FALSE)  # 确认当前Python正确时，在当前会话运行
#   options(pa.tabboot.autorun = FALSE)     # 只加载函数
#   PA_TABPFN_BOOT_RESULTS <- pa_tabboot_run()
#
# 后台完成后：
#   PA_TABPFN_BOOT_RESULTS <- pa_tabboot_read_background()
# 断点续跑：用相同配置/相同输出目录再次运行；已完成重复不会重新拟合。
# 可先B=20检查运行，再改回B=1000；B不参与检查点身份，允许向后增加。
#
# 统计口径（请保留在论文方法/图注中）：
# 1. 固定196训练/84验证划分，以原模型bundle中的training_rows核对患者及顺序。
# 2. 固定以下7变量和主分析所选n_estimators；每次按结局分层有放回抽196行。
# 3. 每次在Bootstrap样本内重新估计主脚本预处理：可选自然对数+中位数填补，
#    保留其scale_models规则；不是照搬旧XGBoost参考脚本的bagImpute。
# 4. 每次重新调用TabPFN.fit（重建训练上下文/预处理；不微调基础模型权重）。
#    同时预测Bootstrap样本自身及原196训练行，再计算指标差和LOWESS曲线差。
# 5. 表观值来自原冻结模型对196训练行的直接预测；绝不以CV OOF充当Apparent。
# 6. corrected = apparent - mean(metric_boot - metric_original)。
#    Brier以正向乐观量mean(Brier_original-Brier_boot)列示，故Brier为相加校正。
#    Calibration intercept是带offset(logit(p))的CITL；slope来自含截距的y~logit(p)。
# 7. 固定变量/超参数的条件性验证：未重做29变量筛选、CV选参或17算法选择，
#    不能声称已校正这些选择步骤的乐观偏倚。84验证集只作独立对照，不进入重拟合。
# 8. 参考图A-D：apparent - 每次指标差的经验分布；其2.5%-97.5%分位范围
#    不是校正后性能的正式95%CI。正式CI需要额外的恰当区间构造/嵌套Bootstrap。
# 9. 参考图E：LOWESS(f=.75,iter=0)，共同网格0.01-0.99；与参考代码一样，
#    approx(rule=2)在预测范围外常数延伸，原始支持范围单独导出，不能解释为范围外证据。
#    曲线显示截在[0,1]；标量指标及逐次校正值保留原值，不作强制范围截断。
# 10. 训练表观值/校准可能过度理想；校准回归发生完全/准完全分离或不收敛时
#     标记NA并报告有效次数，不把无限/未识别的校准斜率当成可靠结果。
# 11. 58例前瞻性组不参与本内部验证；本脚本不会改写原冻结模型或重跑17模型。
#
# 主要输出：A-D/E及A-E合图PDF+600dpi PNG；5指标汇总（含ABscore）；
# 逐次结果/失败记录；校准原值/截断值与支持范围；预测审计；抽样索引和检查点。
# =============================================================================

PA_TABBOOT_VARS7 <- c("A18OHB", "A18OH11DOX", "Cortisone", "A18OHF",
                     "A18OXOF", "Androstenedione", "T")
PA_TABBOOT_METRICS <- c("AUC", "Brier", "CalIntercept", "CalSlope", "ABscore")
PA_TABBOOT_LABELS <- c(AUC = "AUC", Brier = "Brier score",
  CalIntercept = "Calibration intercept", CalSlope = "Calibration slope", ABscore = "ABscore")

pa_tabboot_config <- function() {
  cfg <- list(B = getOption("pa.tabboot.B", 1000L), seed = getOption("pa.tabboot.seed", 20260716L),
    results_rds = getOption("pa.tabboot.results_rds", ""), input = getOption("pa.tabboot.input", ""),
    model_dir = getOption("pa.tabboot.model_dir", ""), output = getOption("pa.tabboot.output", ""),
    python = getOption("pa.tabboot.python", ""), device = getOption("pa.tabboot.device", NULL),
    threads = getOption("pa.tabboot.threads", NULL), resume = getOption("pa.tabboot.resume", TRUE),
    strict_versions = getOption("pa.tabboot.strict_versions", TRUE),
    install_r = getOption("pa.tabboot.install_r", TRUE), dpi = getOption("pa.tabboot.dpi", 600L),
    span = .75, grid = seq(.01, .99, length.out = 200L), progress_every = 10L)
  for (nm in c("B", "seed", "dpi")) {
    z <- cfg[[nm]]
    if (length(z) != 1L || !is.numeric(z) || !is.finite(z) || z != as.integer(z))
      stop(nm, "须为单个有限整数。", call. = FALSE)
    cfg[[nm]] <- as.integer(z)
  }
  if (cfg$B < 20L || cfg$seed < 1L || cfg$seed + as.double(cfg$B) >= .Machine$integer.max)
    stop("B须>=20；seed及seed+B须在正整数范围内。", call. = FALSE)
  if (cfg$dpi < 72L) stop("dpi须>=72。")
  for (nm in c("results_rds", "input", "model_dir", "output", "python"))
    if (!is.character(cfg[[nm]]) || length(cfg[[nm]]) != 1L || is.na(cfg[[nm]])) stop(nm, "须为单个字符串。")
  cfg
}

pa_tabboot_packages <- function(install = TRUE, python = TRUE) {
  pk <- c("ggplot2", "patchwork", "jsonlite", if (python) "reticulate")
  missing <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) && isTRUE(install)) utils::install.packages(missing, repos = "https://cloud.r-project.org")
  missing <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("请安装R包：", paste(missing, collapse = ", "), call. = FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0") stop("需要ggplot2 >=3.4.0。")
  if (python && utils::packageVersion("reticulate") < "1.41.0") stop("需要reticulate >=1.41.0。")
}

pa_tabboot_choose <- function(path, prompt, pattern) {
  if (!nzchar(path) || !file.exists(path)) {
    if (!interactive()) stop(prompt, " 请先用相应pa.tabboot.*选项指定有效路径。", call. = FALSE)
    message(prompt); path <- file.choose()
  }
  path <- normalizePath(path.expand(path), winslash = "/", mustWork = TRUE)
  if (!grepl(pattern, path, ignore.case = TRUE)) stop(prompt, call. = FALSE)
  path
}

pa_tabboot_outcome <- function(x) {
  z <- tolower(trimws(as.character(x))); y <- rep(NA_integer_, length(z))
  y[z %in% c("0", "no", "false")] <- 0L; y[z %in% c("1", "yes", "true")] <- 1L
  if (anyNA(y)) stop("Result须为无缺失0/1或No/Yes。", call. = FALSE)
  y
}

pa_tabboot_numeric <- function(d, features) {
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
pa_tabboot_fit_prep <- function(x, template) {
  d <- pa_tabboot_numeric(x, template$features)
  labs <- setdiff(template$features, c("AGE", "Gender", "BMI", "SBP", "DBP"))
  if (isTRUE(template$log_labs)) {
    if (any(as.matrix(d[, labs, drop = FALSE]) <= 0, na.rm = TRUE)) stop("激素存在<=0值，不能直接取自然对数。")
    d[labs] <- lapply(d[labs], log)
  }
  fill <- vapply(d, function(z) median(z, na.rm = TRUE), numeric(1))
  if (any(!is.finite(fill))) stop("本次Bootstrap样本存在整列缺失。")
  for (nm in names(d)) d[[nm]][is.na(d[[nm]])] <- fill[nm]
  mu <- vapply(d, mean, numeric(1)); sdv <- vapply(d, sd, numeric(1))
  sdv[!is.finite(sdv) | sdv < 1e-12] <- 1
  list(features = template$features, log_labs = template$log_labs, log_columns = labs,
    median = fill, mean = mu, sd = sdv, scale_models = template$scale_models)
}

pa_tabboot_bake <- function(prep, x) {
  d <- pa_tabboot_numeric(x, prep$features)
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

pa_tabboot_hash <- function(x) {
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f)); saveRDS(x, f, version = 3)
  unname(tools::md5sum(f))
}
pa_tabboot_atomic <- function(x, path) {
  f <- paste0(path, ".tmp"); saveRDS(x, f, version = 3)
  if (file.exists(path)) unlink(path)
  if (!file.rename(f, path)) stop("无法保存：", path)
}
pa_tabboot_json <- function(x) {
  if (is.character(x) && length(x) == 1L && nzchar(x)) jsonlite::fromJSON(x) else x
}

pa_tabboot_prepare <- function(result = NULL, cfg = pa_tabboot_config()) {
  pa_tabboot_packages(cfg$install_r)
  result_path <- ""
  if (is.null(result) && nzchar(cfg$results_rds)) {
    result_path <- pa_tabboot_choose(cfg$results_rds, "请选择17模型完整结果RDS。", "\\.rds$")
    result <- readRDS(result_path)
  }
  if (is.null(result) && exists("PA17_RESULTS", envir = .GlobalEnv, inherits = FALSE))
    result <- get("PA17_RESULTS", envir = .GlobalEnv)
  if (is.null(result)) {
    result_path <- pa_tabboot_choose("", "请选择17模型完整结果RDS（不是单个TabPFN_bundle，也不是R脚本）。", "\\.rds$")
    result <- readRDS(result_path)
  }
  needed <- c("config", "features", "split", "predictions", "model_dir", "fingerprint")
  if (!is.list(result) || !all(needed %in% names(result))) stop("不是匹配的PA17完整结果对象。")
  if (!identical(result$config$tabpfn_version, "V2") || !identical(result$config$tabpfn_package_version, "9.1.0"))
    stop("本脚本要求原主分析为TabPFN V2 / tabpfn9.1.0。")
  features <- as.character(result$features)
  if (length(features) != 7L || anyDuplicated(features) || !setequal(features, PA_TABBOOT_VARS7))
    stop("原最终模型不是本次指定的7变量；不能把其他模型当作该模型验证。")
  model_dir <- cfg$model_dir
  candidates <- c(result$model_dir, file.path(result$output_dir, "models"),
    if (nzchar(result_path)) file.path(dirname(result_path), "02_17Models_CV5x20_ABscore", "models"))
  if (!nzchar(model_dir)) {
    ok <- candidates[file.exists(file.path(candidates, "TabPFN_bundle.rds"))]
    if (length(ok)) model_dir <- ok[1L]
  }
  if (!file.exists(file.path(model_dir, "TabPFN_bundle.rds"))) {
    bundle_path <- pa_tabboot_choose("", "请选择原冻结模型TabPFN_bundle.rds。", "TabPFN_bundle\\.rds$")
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
  path <- pa_tabboot_choose(path, "请选择主分析使用的280例原始CSV。", "\\.csv$")
  dat <- NULL
  for (enc in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    d <- tryCatch(suppressWarnings(utils::read.csv(path, check.names = FALSE,
      stringsAsFactors = FALSE, fileEncoding = enc)), error = function(e) NULL)
    if (!is.null(d)) names(d) <- sub("^\ufeff", "", names(d))
    if (!is.null(d) && all(c("Result", features) %in% names(d))) { dat <- d; break }
  }
  if (is.null(dat) || nrow(dat) != 280L || anyDuplicated(names(dat))) stop("CSV须为含Result/指定7变量的原始280例数据。")
  y <- pa_tabboot_outcome(dat$Result); x <- pa_tabboot_numeric(dat, features)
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
  recomputed <- pa_tabboot_fit_prep(xtr, prep)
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
  if (!nzchar(cfg$output)) cfg$output <- file.path(dirname(model_dir), "Bootstrap_InternalValidation_TabPFN_V2_Top7")
  cfg$output <- path.expand(cfg$output)
  py_record <- pa_tabboot_json(meta$Python)
  if (!nzchar(cfg$python)) {
    p <- py_record$python_executable
    if (is.character(p) && length(p) == 1L && file.exists(p)) cfg$python <- p
    else cfg$python <- tryCatch(reticulate::virtualenv_python(result$config$python_env), error = function(e) "")
  }
  if (!nzchar(cfg$python) || !file.exists(cfg$python)) stop("找不到原Python环境，请设置options(pa.tabboot.python='/原环境/bin/python')。")
  # 不解析Python可执行文件软链接，否则可能脱离原虚拟环境。
  cfg$python <- path.expand(cfg$python)
  message("固定TabPFN V2 / tabpfn9.1.0；n_estimators=", hp$n_estimators,
    "；训练196例（No=", sum(y[sp$train] == 0L), "，Yes=", sum(y[sp$train] == 1L), "）；验证84例。")
  list(config = cfg, features = features, prep = prep, hp = hp, bundle = bundle,
    model_dir = model_dir, bundle_path = bundle_path, native = native, input_csv = path,
    input_md5 = input_md5, train_rows = as.integer(sp$train), test_rows = as.integer(sp$test),
    x_train = xtr, y_train = y[sp$train], x_test = xte, y_test = y[sp$test],
    expected_test = as.numeric(expected$Probability), python_record = py_record,
    parent_fingerprint = result$fingerprint, result_path = result_path)
}

PA_TABBOOT_PYTHON <- r"---(
import os, sys, json, gc, hashlib, uuid
import importlib.metadata as md
import numpy as np
_pa_tb_models = {}
_pa_tb_hashes = {}
_pa_tb_locked_path = None
_pa_tb_locked_hash = None

def pa_tb_check(threads=1):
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

def pa_tb_info(clf):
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
    digest = _pa_tb_hashes.get(key)
    if digest is None:
        h = hashlib.sha256()
        with open(path, 'rb') as stream:
            for block in iter(lambda: stream.read(1048576), b''): h.update(block)
        digest = h.hexdigest()
        _pa_tb_hashes[key] = digest
    return dict(model_version='V2', package_version=md.version('tabpfn'), path=path,
        sha256=digest, n_estimators=int(clf.n_estimators),
        architecture=[type(c).__name__ for c in configs])

def pa_tb_load(path, device, expected_hash):
    global _pa_tb_locked_path, _pa_tb_locked_hash
    from tabpfn.model_loading import load_fitted_tabpfn_model
    clf = load_fitted_tabpfn_model(path, device=device)
    info = pa_tb_info(clf)
    if info['sha256'] != expected_hash:
        raise RuntimeError('Frozen V2 checkpoint SHA-256 differs from the original run.')
    _pa_tb_locked_path, _pa_tb_locked_hash = info['path'], info['sha256']
    key = str(uuid.uuid4()); _pa_tb_models[key] = clf
    return json.dumps(dict(key=key, info=info))

def pa_tb_fit(x, y, n_estimators, seed, device='cpu', threads=1):
    from tabpfn import TabPFNClassifier
    from tabpfn.constants import ModelVersion
    from threadpoolctl import threadpool_limits
    if _pa_tb_locked_path is None: raise RuntimeError('Load and verify frozen V2 first.')
    clf = TabPFNClassifier.create_default_for_version(ModelVersion.V2,
        n_estimators=int(n_estimators), device=device, random_state=int(seed),
        n_preprocessing_jobs=int(threads), fit_mode='fit_preprocessors', show_progress_bar=False)
    # Lock the same verified checkpoint rather than resolving a different cached weight.
    clf.model_path = _pa_tb_locked_path
    with threadpool_limits(limits=int(threads)):
        clf.fit(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.int64).reshape(-1))
    info = pa_tb_info(clf)
    if info['sha256'] != _pa_tb_locked_hash: raise RuntimeError('V2 weight fingerprint changed.')
    key = str(uuid.uuid4()); _pa_tb_models[key] = clf
    return key

def pa_tb_predict(key, x):
    from threadpoolctl import threadpool_limits
    clf = _pa_tb_models[key]
    hit = np.where(np.asarray(clf.classes_) == 1)[0]
    if len(hit) != 1: raise RuntimeError('Positive class 1 is missing or ambiguous.')
    with threadpool_limits(limits=1):
        p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64))[:, hit[0]], dtype=float)
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid TabPFN probability.')
    return np.clip(p, 0, 1)

def pa_tb_drop(key):
    _pa_tb_models.pop(key, None); gc.collect()
    if 'torch' in sys.modules:
        import torch
        if torch.cuda.is_available(): torch.cuda.empty_cache()
)---"

pa_tabboot_python_api <- function(ctx) {
  cfg <- ctx$config
  Sys.setenv(TABPFN_DISABLE_TELEMETRY = "1", TABPFN_NO_BROWSER = "1")
  if (!reticulate::py_available(initialize = FALSE)) {
    Sys.setenv(RETICULATE_PYTHON = cfg$python)
    reticulate::use_python(cfg$python, required = TRUE)
  }
  reticulate::py_run_string(PA_TABBOOT_PYTHON)
  versions <- jsonlite::fromJSON(reticulate::py$pa_tb_check(cfg$threads))
  core <- intersect(c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy", "python_version"), names(ctx$python_record))
  mismatch <- core[!vapply(core, function(nm) identical(as.character(versions[[nm]]),
                                                     as.character(ctx$python_record[[nm]])), logical(1))]
  if (length(mismatch) && isTRUE(cfg$strict_versions))
    stop("当前Python核心版本与冻结记录不一致：", paste(mismatch, collapse = ", "),
      "。请使用原17模型环境；或明确设置pa.tabboot.strict_versions=FALSE并报告该差异。")
  list(versions = versions, version_mismatches = mismatch,
    load = function(path, hash) jsonlite::fromJSON(reticulate::py$pa_tb_load(path, cfg$device, hash)),
    fit = function(x, y, seed) reticulate::py$pa_tb_fit(x, as.integer(y),
      as.integer(ctx$hp$n_estimators), as.integer(seed), cfg$device, cfg$threads),
    predict = function(key, x) as.numeric(reticulate::py$pa_tb_predict(key, x)),
    drop = function(key) invisible(reticulate::py$pa_tb_drop(key)))
}

pa_tabboot_prob <- function(p, n) {
  p <- as.numeric(p)
  if (length(p) != n || any(!is.finite(p)) || any(p < -1e-7 | p > 1 + 1e-7)) stop("概率长度/数值非法。")
  pmax(0, pmin(1, p))
}

pa_tabboot_glm <- function(formula, d) {
  warns <- character()
  fit <- tryCatch(withCallingHandlers(stats::glm(formula, data = d, family = stats::binomial(),
    control = stats::glm.control(maxit = 100)), warning = function(w) {
      warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
  if (inherits(fit, "error")) return(list(fit = NULL, detail = conditionMessage(fit)))
  if (!isTRUE(fit$converged) || any(!is.finite(stats::coef(fit))) || length(warns))
    return(list(fit = NULL, detail = paste(c("Calibration GLM unavailable", warns), collapse = "; ")))
  list(fit = fit, detail = "")
}

pa_tabboot_metrics <- function(y, p) {
  p <- pa_tabboot_prob(p, length(y)); y <- as.integer(y)
  if (anyNA(y) || !setequal(unique(y), 0:1)) stop("指标计算须含0/1两类。")
  # Wilcoxon/Mann-Whitney形式，ties取平均，与direction='<'的AUROC完全等价。
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  auc <- (sum(rank(p, ties.method = "average")[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  brier <- mean((y - p)^2)
  lp <- stats::qlogis(pmax(1e-6, pmin(1 - 1e-6, p))); d <- data.frame(y = y, lp = lp)
  a <- pa_tabboot_glm(y ~ offset(lp), d)
  citl <- if (is.null(a$fit)) NA_real_ else unname(stats::coef(a$fit)[1L])
  separated <- max(lp[y == 0L]) <= min(lp[y == 1L]) || max(lp[y == 1L]) <= min(lp[y == 0L])
  detail <- c(if (nzchar(a$detail)) paste0("CITL: ", a$detail))
  slope <- NA_real_
  if (stats::sd(lp) < 1e-10) detail <- c(detail, "Slope: constant logit prediction")
  else if (separated) detail <- c(detail, "Slope: complete/quasi-complete separation; finite MLE unavailable")
  else {
    b <- pa_tabboot_glm(y ~ lp, d)
    if (!is.null(b$fit)) slope <- unname(stats::coef(b$fit)["lp"])
    else detail <- c(detail, paste0("Slope: ", b$detail))
  }
  list(value = c(AUC = auc, Brier = brier, CalIntercept = citl, CalSlope = slope,
                 ABscore = .5 * auc + .5 * (1 - brier)), detail = paste(detail, collapse = "; "))
}

pa_tabboot_smooth <- function(p, y, grid, span = .75) {
  p <- pmax(1e-6, pmin(1 - 1e-6, as.numeric(p)))
  ok <- is.finite(p) & is.finite(y); d <- data.frame(p = p[ok], y = as.numeric(y[ok]))
  if (nrow(d) < 20L || length(unique(d$p)) < 5L) return(rep(NA_real_, length(grid)))
  d <- d[order(d$p), , drop = FALSE]
  fit <- tryCatch(stats::lowess(d$p, d$y, f = span, iter = 0L), error = function(e) NULL)
  if (is.null(fit)) return(rep(NA_real_, length(grid)))
  out <- stats::approx(fit$x, fit$y, xout = grid, rule = 2, ties = mean)$y
  pmax(0, pmin(1, out))
}

pa_tabboot_indices <- function(y, seed) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(seed)
  unlist(lapply(split(seq_along(y), y), function(ii) sample(ii, length(ii), replace = TRUE)), use.names = FALSE)
}

pa_tabboot_one <- function(b, ctx, api, fingerprint) {
  started <- proc.time()[["elapsed"]]; seed <- as.integer(ctx$config$seed + b)
  ii <- pa_tabboot_indices(ctx$y_train, seed); key <- NULL
  on.exit(if (!is.null(key)) api$drop(key), add = TRUE)
  xb <- ctx$x_train[ii, , drop = FALSE]; yb <- ctx$y_train[ii]
  prep <- pa_tabboot_fit_prep(xb, ctx$prep)
  key <- api$fit(pa_tabboot_bake(prep, xb), yb, seed)
  pb <- pa_tabboot_prob(api$predict(key, pa_tabboot_bake(prep, xb)), length(ii))
  po <- pa_tabboot_prob(api$predict(key, pa_tabboot_bake(prep, ctx$x_train)), nrow(ctx$x_train))
  mb <- pa_tabboot_metrics(yb, pb); mo <- pa_tabboot_metrics(ctx$y_train, po)
  cb <- pa_tabboot_smooth(pb, yb, ctx$config$grid, ctx$config$span)
  co <- pa_tabboot_smooth(po, ctx$y_train, ctx$config$grid, ctx$config$span)
  list(fingerprint = fingerprint, iteration = b, seed = seed, status = "OK", index = ii,
    metric_boot = mb$value, metric_original = mo$value, metric_detail = paste(mb$detail, mo$detail, sep = " | "),
    calibration_boot = cb, calibration_original = co, p_boot = pb, p_original = po,
    elapsed_seconds = proc.time()[["elapsed"]] - started)
}

pa_tabboot_summarize <- function(iterations, apparent, heldout) {
  boot <- original <- matrix(NA_real_, nrow = length(iterations), ncol = length(PA_TABBOOT_METRICS),
                             dimnames = list(NULL, PA_TABBOOT_METRICS))
  rows <- lapply(seq_along(iterations), function(i) {
    z <- iterations[[i]]
    if (identical(z$status, "OK")) { boot[i, ] <<- z$metric_boot; original[i, ] <<- z$metric_original }
    base <- data.frame(Bootstrap = i, Seed = z$seed, Status = z$status,
      Elapsed_seconds = if (is.null(z$elapsed_seconds)) NA_real_ else z$elapsed_seconds,
      Detail = if (identical(z$status, "OK")) z$metric_detail else z$error, stringsAsFactors = FALSE)
    for (nm in PA_TABBOOT_METRICS) {
      base[[paste0("Boot_", nm)]] <- boot[i, nm]
      base[[paste0("Original_", nm)]] <- original[i, nm]
    }
    base
  })
  difference <- boot - original
  corrected <- matrix(rep(apparent, each = nrow(boot)), nrow = nrow(boot), dimnames = dimnames(boot)) - difference
  summary <- do.call(rbind, lapply(PA_TABBOOT_METRICS, function(nm) {
    d <- difference[, nm]; valid <- is.finite(d); values <- corrected[, nm]
    mean_difference <- if (any(valid)) mean(d[valid]) else NA_real_
    qs <- if (sum(is.finite(values)) >= 2L) stats::quantile(values[is.finite(values)], c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
    data.frame(Metric = unname(PA_TABBOOT_LABELS[nm]), Metric_Code = nm,
      Apparent_Training = unname(apparent[nm]),
      Mean_Optimism = if (nm == "Brier") -mean_difference else mean_difference,
      Optimism_Corrected = unname(apparent[nm]) - mean_difference,
      Heldout_Test = unname(heldout[nm]), N_Valid_Resamples = sum(valid),
      Correction = if (nm == "Brier") "Apparent + Mean_Optimism" else "Apparent - Mean_Optimism",
      Empirical_Range_Lower = qs[1L], Empirical_Range_Upper = qs[2L],
      Range_Type = "2.5%-97.5% range of resample-specific corrections; NOT a 95% confidence interval",
      stringsAsFactors = FALSE)
  }))
  list(raw = do.call(rbind, rows), summary = summary, corrected_distribution = corrected,
       difference = difference, boot = boot, original = original)
}

pa_tabboot_calibration <- function(iterations, p_train, y_train, p_test, y_test, cfg) {
  app <- pa_tabboot_smooth(p_train, y_train, cfg$grid, cfg$span)
  test <- pa_tabboot_smooth(p_test, y_test, cfg$grid, cfg$span)
  optimism <- matrix(NA_real_, nrow = length(iterations), ncol = length(cfg$grid))
  for (b in seq_along(iterations)) if (identical(iterations[[b]]$status, "OK"))
    optimism[b, ] <- iterations[[b]]$calibration_boot - iterations[[b]]$calibration_original
  count <- colSums(is.finite(optimism))
  mean_optimism <- vapply(seq_along(cfg$grid), function(j)
    if (count[j] > 0L) mean(optimism[is.finite(optimism[, j]), j]) else NA_real_, numeric(1))
  corrected_raw <- app - mean_optimism
  audit <- data.frame(Predicted = cfg$grid, Apparent = app, Mean_Optimism = mean_optimism,
    BiasCorrected_Raw = corrected_raw, BiasCorrected_Displayed = pmax(0, pmin(1, corrected_raw)),
    Heldout_Test = test, N_Valid_Resamples = count,
    Inside_Training_Probability_Range = cfg$grid >= min(p_train) & cfg$grid <= max(p_train),
    Inside_Test_Probability_Range = cfg$grid >= min(p_test) & cfg$grid <= max(p_test))
  curves <- rbind(
    data.frame(Predicted = cfg$grid, Observed = app, Curve = "Apparent"),
    data.frame(Predicted = cfg$grid, Observed = audit$BiasCorrected_Displayed, Curve = "Bootstrap bias-corrected"),
    data.frame(Predicted = cfg$grid, Observed = test, Curve = "Held-out test"),
    data.frame(Predicted = cfg$grid, Observed = cfg$grid, Curve = "Ideal"))
  curves$Curve <- factor(curves$Curve, levels = c("Apparent", "Bootstrap bias-corrected", "Held-out test", "Ideal"))
  list(curves = curves, audit = audit, optimism = optimism)
}

pa_tabboot_legend <- function(p) {
  g <- ggplot2::ggplotGrob(p)
  ii <- which(grepl("^guide-box", g$layout$name))
  for (i in ii) if (!inherits(g$grobs[[i]], "zeroGrob")) return(g$grobs[[i]])
  grid::nullGrob()
}

pa_tabboot_plots <- function(summary, distribution, cal, p_train, p_test) {
  cols <- c("Optimism-corrected" = "#D55E00", "Held-out test" = "#0072B2", "Ideal value" = "black")
  types <- c("Optimism-corrected" = "solid", "Held-out test" = "dashed", "Ideal value" = "dotted")
  panels <- list(); legend <- NULL
  for (j in seq_len(4L)) {
    nm <- PA_TABBOOT_METRICS[j]; vals <- distribution[, nm]; vals <- vals[is.finite(vals)]
    d <- data.frame(Value = vals, Metric = factor(rep(PA_TABBOOT_LABELS[nm], length(vals)), levels = PA_TABBOOT_LABELS[nm]))
    one <- summary[summary$Metric_Code == nm, , drop = FALSE]
    refs <- data.frame(Type = c("Optimism-corrected", "Held-out test", "Ideal value"),
      Reference = c(one$Optimism_Corrected, one$Heldout_Test, if (nm == "CalIntercept") 0 else if (nm == "CalSlope") 1 else NA_real_))
    refs <- refs[is.finite(refs$Reference), , drop = FALSE]
    if (!length(vals)) refs <- refs[0, , drop = FALSE]
    p <- ggplot2::ggplot(d, ggplot2::aes(x = Value))
    if (length(vals) > 1L && length(unique(vals)) > 1L) {
      p <- p + ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
        bins = 30L, fill = "grey80", color = "white", linewidth = .25) +
        ggplot2::geom_density(color = "grey30", linewidth = .7)
    } else if (length(vals)) {
      p <- p + ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
        binwidth = .01, fill = "grey80", color = "white")
    } else {
      unavailable_xlim <- if (nm == "CalIntercept") c(-1, 1) else if (nm == "CalSlope") c(0, 2) else c(0, 1)
      p <- ggplot2::ggplot(data.frame(Value = NA_real_, Metric = factor(PA_TABBOOT_LABELS[nm], levels = PA_TABBOOT_LABELS[nm])),
        ggplot2::aes(x = Value)) + ggplot2::annotate("text", x = mean(unavailable_xlim), y = .5,
          label = "Not estimable\nSee calibration diagnostics", size = 3, color = "grey35") +
        ggplot2::scale_x_continuous(limits = unavailable_xlim) +
        ggplot2::scale_y_continuous(limits = c(0, 1), breaks = NULL)
    }
    p <- p + ggplot2::geom_vline(data = refs,
      ggplot2::aes(xintercept = Reference, color = Type, linetype = Type), linewidth = .75) +
      ggplot2::facet_wrap(~Metric, drop = FALSE) +
      ggplot2::scale_color_manual(values = cols, limits = names(cols), drop = FALSE) +
      ggplot2::scale_linetype_manual(values = types, limits = names(types), drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL, color = NULL, linetype = NULL, tag = LETTERS[j]) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_line(color = "grey91", linewidth = .3),
        strip.background = ggplot2::element_rect(fill = "grey85", color = "grey40", linewidth = .4),
        strip.text = ggplot2::element_text(size = 8, margin = ggplot2::margin(3, 0, 3, 0)),
        axis.text = ggplot2::element_text(color = "grey25", size = 8),
        plot.tag = ggplot2::element_text(family = "serif", face = "bold", size = 22),
        plot.tag.position = c(.035, .985), legend.position = "bottom", legend.text = ggplot2::element_text(size = 8),
        legend.key.width = grid::unit(.55, "cm"), legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.margin = ggplot2::margin(3, 3, 2, 3)) +
      ggplot2::guides(color = ggplot2::guide_legend(nrow = 1), linetype = ggplot2::guide_legend(nrow = 1))
    if (is.null(legend)) legend <- pa_tabboot_legend(p)
    panels[[j]] <- p + ggplot2::theme(legend.position = "none")
  }
  four <- patchwork::wrap_plots(panels, ncol = 2)
  ylabel <- patchwork::wrap_elements(full = grid::textGrob("Density", rot = 90, gp = grid::gpar(fontsize = 10)))
  xlabel <- patchwork::wrap_elements(full = grid::textGrob("Optimism-corrected estimate", gp = grid::gpar(fontsize = 10)))
  left_body <- patchwork::wrap_plots(list(ylabel, four), ncol = 2, widths = c(.035, 1))
  left <- patchwork::wrap_plots(list(left_body, xlabel, patchwork::wrap_elements(full = legend)),
                               ncol = 1, heights = c(1, .055, .10))
  curve_cols <- c("Apparent" = "#33CC33", "Bootstrap bias-corrected" = "#D55E00", "Held-out test" = "#0072B2", "Ideal" = "black")
  curve_types <- c("Apparent" = "solid", "Bootstrap bias-corrected" = "solid", "Held-out test" = "solid", "Ideal" = "dashed")
  rugs <- rbind(data.frame(Predicted = p_test, Y0 = 1.045, Y1 = 1.085, Dataset = "Test"),
               data.frame(Predicted = p_train, Y0 = 1.005, Y1 = 1.035, Dataset = "Training"))
  e <- ggplot2::ggplot(cal$curves, ggplot2::aes(Predicted, Observed, color = Curve, linetype = Curve)) +
    ggplot2::geom_line(linewidth = .9, na.rm = TRUE) +
    ggplot2::geom_segment(data = rugs[rugs$Dataset == "Test", ],
      ggplot2::aes(x = Predicted, xend = Predicted, y = Y0, yend = Y1),
      inherit.aes = FALSE, color = "grey35", alpha = .45, linewidth = .22) +
    ggplot2::geom_segment(data = rugs[rugs$Dataset == "Training", ],
      ggplot2::aes(x = Predicted, xend = Predicted, y = Y0, yend = Y1),
      inherit.aes = FALSE, color = "grey70", alpha = .45, linewidth = .22) +
    ggplot2::annotate("text", x = .02, y = 1.085, label = "Test", hjust = 0, size = 3, color = "grey35") +
    ggplot2::annotate("text", x = .02, y = 1.025, label = "Training", hjust = 0, size = 3, color = "grey45") +
    ggplot2::scale_color_manual(values = curve_cols, breaks = names(curve_cols)) +
    ggplot2::scale_linetype_manual(values = curve_types, breaks = names(curve_types)) +
    ggplot2::scale_x_continuous(breaks = c(0, .25, .5, .75, 1)) +
    ggplot2::scale_y_continuous(breaks = c(0, .3, .6, .9)) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.10), clip = "off") +
    ggplot2::labs(x = "Predicted probability", y = "Observed probability", color = NULL, linetype = NULL, tag = "E") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = c(.69, .24), legend.background = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8.5), legend.key.width = grid::unit(.9, "cm"),
      axis.text = ggplot2::element_text(color = "black", size = 9),
      plot.tag = ggplot2::element_text(family = "serif", face = "bold", size = 22),
      plot.tag.position = c(.02, .985), plot.margin = ggplot2::margin(4, 8, 5, 6))
  combined <- patchwork::wrap_plots(list(left, e), ncol = 2, widths = c(1.38, 1))
  list(distributions = left, calibration = e, combined = combined)
}

pa_tabboot_table_html <- function(summary, path) {
  escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  tab <- summary[, c("Metric", "Apparent_Training", "Mean_Optimism", "Optimism_Corrected", "Heldout_Test", "N_Valid_Resamples")]
  for (nm in names(tab)[2:5]) tab[[nm]] <- ifelse(is.finite(tab[[nm]]), sprintf("%.4f", tab[[nm]]), "NA")
  rows <- apply(tab, 1L, function(z) paste0("<tr><td>", paste(escape(z), collapse = "</td><td>"), "</td></tr>"))
  writeLines(c("<!doctype html><html><head><meta charset='utf-8'><title>TabPFN bootstrap</title>",
    "<style>body{font-family:Arial,sans-serif;margin:30px;color:#111}table{border-collapse:collapse;border-top:2px solid #000;border-bottom:2px solid #000}thead{border-bottom:1px solid #000}th,td{padding:8px 12px;text-align:right}th:first-child,td:first-child{text-align:left}p{max-width:1000px;font-size:12px}</style></head><body>",
    "<h3>Bootstrap internal validation: TabPFN V2, final seven predictors</h3><table><thead><tr><th>",
    paste(escape(names(tab)), collapse = "</th><th>"), "</th></tr></thead><tbody>", rows, "</tbody></table>",
    "<p>Training n=196; held-out validation n=84. Stratified bootstrap with refitting; seven predictors and selected hyperparameters fixed. Intercept denotes calibration-in-the-large (offset logistic regression). Brier is corrected by addition of the positive optimism measure; other rows use subtraction. ABscore=0.5*AUC+0.5*(1-Brier). Valid counts can differ for calibration metrics.</p>",
    "<p>The resample-specific correction distribution and its 2.5%-97.5% range are descriptive, not a formal 95% confidence interval. Selection and tuning uncertainty are not included.</p></body></html>"), path, useBytes = TRUE)
}

pa_tabboot_run <- function(result = NULL, prepared = NULL) {
  ctx <- if (is.null(prepared)) pa_tabboot_prepare(result) else prepared
  cfg <- ctx$config; pa_tabboot_packages(cfg$install_r)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({ do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  api <- pa_tabboot_python_api(ctx)
  hash <- ctx$bundle$metadata$tabpfn_weight_sha256
  if (!is.character(hash) || length(hash) != 1L || !grepl("^[a-fA-F0-9]{64}$", hash)) stop("原模型没有有效的权重SHA-256记录。")
  loaded <- api$load(ctx$native, hash); frozen <- loaded$key
  on.exit(api$drop(frozen), add = TRUE)
  if (loaded$info$n_estimators != ctx$hp$n_estimators) stop("重载对象的n_estimators与冻结超参数不一致。")
  p_train <- pa_tabboot_prob(api$predict(frozen, pa_tabboot_bake(ctx$prep, ctx$x_train)), 196L)
  p_test <- pa_tabboot_prob(api$predict(frozen, pa_tabboot_bake(ctx$prep, ctx$x_test)), 84L)
  reload_delta <- max(abs(p_test - ctx$expected_test))
  if (reload_delta > 1e-5) stop("84例重载预测与主分析不一致，最大差=", format(reload_delta, digits = 8))
  apparent <- pa_tabboot_metrics(ctx$y_train, p_train)
  heldout <- pa_tabboot_metrics(ctx$y_test, p_test)
  # B及文件位置不进入身份，允许在相同数据/代码/环境下增加Bootstrap次数。
  fingerprint <- pa_tabboot_hash(list(schema = "pa_tabpfn_v2_fixed7_conditional_bootstrap_v1",
    x = ctx$x_train, y = ctx$y_train, rows = ctx$train_rows, prep = ctx$prep, hp = ctx$hp,
    parent = ctx$parent_fingerprint, native_md5 = unname(tools::md5sum(ctx$native)),
    frozen_weight = loaded$info$sha256, versions = api$versions, seed = cfg$seed,
    device = cfg$device, threads = cfg$threads, span = cfg$span, grid = cfg$grid,
    R = R.version.string, code = c(PA_TABBOOT_PYTHON,
      vapply(list(pa_tabboot_indices, pa_tabboot_fit_prep, pa_tabboot_bake, pa_tabboot_glm,
                  pa_tabboot_metrics, pa_tabboot_smooth, pa_tabboot_one), function(f) paste(deparse(f), collapse = "\n"), ""))))
  dir.create(cfg$output, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(cfg$output, winslash = "/", mustWork = TRUE)
  manifest <- file.path(out, "Bootstrap_Manifest.rds")
  if (file.exists(manifest) && !identical(readRDS(manifest)$fingerprint, fingerprint))
    stop("输出目录中的检查点属于其他数据/模型/环境/种子/方法；请设置新的pa.tabboot.output。")
  if (!file.exists(manifest) && length(list.files(out, all.files = TRUE, no.. = TRUE)))
    stop("输出目录非空且不是本Bootstrap任务；请设置新的pa.tabboot.output。")
  dir.create(file.path(out, "checkpoints"), showWarnings = FALSE)
  pa_tabboot_atomic(list(fingerprint = fingerprint, config = cfg, features = ctx$features,
    parent_fingerprint = ctx$parent_fingerprint, weight = loaded$info, versions = api$versions), manifest)
  log <- function(...) {
    line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "  ", paste0(..., collapse = ""))
    message(line); cat(line, "\n", file = file.path(out, "Run_log.txt"), append = TRUE)
  }
  log("开始：B=", cfg$B, "；每次分层重抽196例、重估预处理并重建TabPFN上下文；固定变量/超参数。")
  log("冻结模型84例重载核对通过；最大概率差=", format(reload_delta, digits = 5), "。")
  if (nzchar(apparent$detail)) log("原训练校准诊断：", apparent$detail)
  if (nzchar(heldout$detail)) log("84例校准诊断：", heldout$detail)
  iterations <- vector("list", cfg$B); resumed <- 0L; started <- proc.time()[["elapsed"]]
  for (b in seq_len(cfg$B)) {
    cp <- file.path(out, "checkpoints", sprintf("Bootstrap_%05d.rds", b))
    cached <- if (isTRUE(cfg$resume) && file.exists(cp)) readRDS(cp) else NULL
    if (!is.null(cached)) {
      if (!identical(cached$fingerprint, fingerprint) || cached$iteration != b || !identical(cached$status, "OK"))
        stop("检查点损坏/身份不一致：", cp)
      iterations[[b]] <- cached; resumed <- resumed + 1L
    } else {
      iterations[[b]] <- tryCatch(pa_tabboot_one(b, ctx, api, fingerprint), error = function(e) {
        log("Bootstrap ", b, "失败：", conditionMessage(e))
        list(iteration = b, seed = as.integer(cfg$seed + b), status = "FAILED", error = conditionMessage(e))
      })
      if (identical(iterations[[b]]$status, "OK")) pa_tabboot_atomic(iterations[[b]], cp)
    }
    if (b %% cfg$progress_every == 0L || b == cfg$B) {
      ok <- sum(vapply(iterations[seq_len(b)], function(z) identical(z$status, "OK"), logical(1)))
      log("完成 ", b, "/", cfg$B, "；成功=", ok, "；复用=", resumed,
          "；本次耗时分钟=", round((proc.time()[["elapsed"]] - started) / 60, 2))
      invisible(gc())
    }
  }
  stats <- pa_tabboot_summarize(iterations, apparent$value, heldout$value)
  cal <- pa_tabboot_calibration(iterations, p_train, ctx$y_train, p_test, ctx$y_test, cfg)
  success <- sum(stats$raw$Status == "OK")
  csv <- function(d, name) utils::write.csv(d, file.path(out, name), row.names = FALSE, fileEncoding = "UTF-8")
  csv(stats$raw, "TabPFN_Top7_Bootstrap_Raw_Metrics.csv")
  csv(stats$raw[stats$raw$Status != "OK", , drop = FALSE], "Bootstrap_Failures.csv")
  csv(stats$summary, "TabPFN_Top7_Bootstrap_Optimism_Corrected_Summary.csv")
  csv(data.frame(Bootstrap = seq_len(cfg$B), stats$corrected_distribution, check.names = FALSE), "Resample_Specific_Corrected_Distribution.csv")
  csv(cal$curves, "Calibration_Apparent_BiasCorrected_Heldout_Ideal.csv")
  csv(cal$audit, "Calibration_Raw_Corrected_Support_Audit.csv")
  csv(rbind(data.frame(Set = "Training_apparent", SourceRow = ctx$train_rows, Actual = ctx$y_train, Probability = p_train),
            data.frame(Set = "Heldout_test", SourceRow = ctx$test_rows, Actual = ctx$y_test, Probability = p_test)),
      "Frozen_Model_Apparent_And_Heldout_Probabilities.csv")
  csv(data.frame(Comparison = "84 held-out frozen probabilities", MaxAbsDifference = reload_delta, Passed = reload_delta <= 1e-5),
      "Frozen_Model_Reload_Verification.csv")
  plots <- pa_tabboot_plots(stats$summary, stats$corrected_distribution, cal, p_train, p_test)
  dims <- list(distributions = c(8.0, 5.5), calibration = c(5.8, 5.5), combined = c(12, 4.8))
  stems <- c(distributions = "Figure01_TabPFN_Bootstrap_AD_Distributions",
             calibration = "Figure02_TabPFN_Bootstrap_E_Calibration",
             combined = "Figure03_TabPFN_Bootstrap_AE_Combined")
  pdf_device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
  for (nm in names(plots)) {
    ggplot2::ggsave(file.path(out, paste0(stems[nm], ".pdf")), plot = plots[[nm]],
      width = dims[[nm]][1], height = dims[[nm]][2], device = pdf_device, bg = "white", limitsize = FALSE)
    ggplot2::ggsave(file.path(out, paste0(stems[nm], ".png")), plot = plots[[nm]],
      width = dims[[nm]][1], height = dims[[nm]][2], dpi = cfg$dpi, bg = "white", limitsize = FALSE)
  }
  pa_tabboot_table_html(stats$summary, file.path(out, "Table_TabPFN_Bootstrap_ThreeLine.html"))
  coverage <- data.frame(Metric = stats$summary$Metric, Requested_B = cfg$B, Model_Fits_Succeeded = success,
    Valid_Paired_Metric_Replicates = stats$summary$N_Valid_Resamples,
    Valid_Fraction = stats$summary$N_Valid_Resamples / cfg$B)
  csv(coverage, "Bootstrap_Valid_Replicate_Counts.csv")
  notes <- c("TabPFN V2 + fixed final seven predictors; tabpfn==9.1.0.",
    paste0("Predictor order: ", paste(ctx$features, collapse = ", ")),
    paste0("n_estimators: ", ctx$hp$n_estimators, "; bootstrap B requested: ", cfg$B, "; successful fits: ", success),
    paste0("Input: ", ctx$input_csv, "; MD5: ", ctx$input_md5),
    paste0("Original parent fingerprint: ", ctx$parent_fingerprint), paste0("Bootstrap fingerprint: ", fingerprint),
    paste0("Frozen V2 checkpoint SHA-256: ", loaded$info$sha256),
    "196 training rows and 84 held-out rows come from the original saved split and bundle; no re-splitting.",
    "Only training rows are stratified-resampled with replacement, preserving observed class counts. The 84 held-out patients are an independent reference only; prospective 58 patients are not used.",
    "Seven predictors, hyperparameters, and the pretrained V2 checkpoint are fixed. Feature selection, CV hyperparameter selection and choosing among algorithms are NOT repeated or validated.",
    "Each resample refits the original median/log preprocessing and calls TabPFN.fit to rebuild its training context; no foundation-weight fine-tuning.",
    "Apparent performance is the original frozen model's direct prediction on its 196 training rows, not its repeated-CV OOF probabilities.",
    "Each bootstrap model is evaluated on the bootstrap sample and the entire original 196 training sample. The latter is NOT an out-of-bag sample.",
    "Corrected = Apparent - mean(Metric_boot - Metric_original). Brier optimism is displayed with the reversed sign and added to Apparent.",
    "Calibration intercept is CITL from y ~ offset(logit(p)); slope from y ~ logit(p) with a freely estimated intercept. Only logits use 1e-6 clipping; AUC/Brier use raw [0,1] probabilities.",
    "Separation/nonconvergence/nonfinite calibration coefficients are NA; valid paired replicate counts are reported separately for every metric.",
    "ABscore = 0.5*AUC + 0.5*(1-Brier); its bootstrap correction uses paired metrics from the same replicates.",
    "The A-D distributions are apparent minus each replicate's metric difference, not bootstrap confidence distributions. Their 2.5%-97.5% ranges are descriptive and are NOT formal 95% confidence intervals.",
    "LOWESS f=0.75, iter=0 on a common 200-point grid 0.01 to 0.99. approx(rule=2) extends endpoints as constants, matching the reference; original prediction supports are explicitly flagged.",
    "Calibration curve correction is Apparent_curve - mean(Curve_boot - Curve_original). The displayed curve is bounded to [0,1], and unbounded raw corrections are exported.",
    "Low effective replicate counts or unsupported probability ranges limit interpretation; plots do not constitute a recalibrated prediction model.",
    paste0("Original apparent calibration diagnostic: ", apparent$detail),
    paste0("Held-out calibration diagnostic: ", heldout$detail),
    paste0("Core Python version mismatches (if allowed): ", paste(api$version_mismatches, collapse = ", ")),
    "Method reference: https://hbiostat.org/rmsc/validate#sec-val-bootval",
    "Implementation reference: https://docs.priorlabs.ai/capabilities/classification")
  writeLines(notes, file.path(out, "Methods_and_Audit.txt"), useBytes = TRUE)
  writeLines(jsonlite::toJSON(api$versions, auto_unbox = TRUE, pretty = TRUE), file.path(out, "Python_package_versions.json"))
  utils::capture.output(utils::sessionInfo(), file = file.path(out, "R_sessionInfo.txt"))
  answer <- list(config = cfg, features = ctx$features, hyperparameters = ctx$hp,
    n_training = 196L, n_test = 84L, train_rows = ctx$train_rows, test_rows = ctx$test_rows,
    fingerprint = fingerprint, parent_fingerprint = ctx$parent_fingerprint, weights = loaded$info,
    apparent = apparent, heldout = heldout, summary = stats$summary, raw = stats$raw,
    corrected_distribution = stats$corrected_distribution, calibration = cal,
    bootstrap_indices = lapply(iterations, function(z) if (identical(z$status, "OK")) ctx$train_rows[z$index] else integer()),
    success = success, requested_B = cfg$B, resumed = resumed, plots = plots, output_dir = out)
  pa_tabboot_atomic(answer, file.path(out, "PA_TabPFN_V2_Top7_Bootstrap_InternalValidation_Results.rds"))
  print(stats$summary[, c("Metric", "Apparent_Training", "Mean_Optimism", "Optimism_Corrected", "Heldout_Test", "N_Valid_Resamples")], row.names = FALSE)
  if (success < .9 * cfg$B) warning("成功拟合不足90%；结果已保存，但应先检查Bootstrap_Failures.csv。", call. = FALSE)
  if (any(coverage$Valid_Fraction < .9)) warning("部分指标有效重复不足90%；请查有效次数和校准分离诊断，勿报告为稳定估计。", call. = FALSE)
  if (interactive()) print(plots$combined)
  log("完成：", out)
  invisible(answer)
}

PA_TABBOOT_SOURCE_FILE <- local({
  paths <- lapply(sys.frames(), function(f) if (exists("ofile", envir = f, inherits = FALSE)) get("ofile", envir = f) else NULL)
  paths <- Filter(function(x) is.character(x) && length(x) == 1L && file.exists(x), paths)
  if (length(paths)) normalizePath(paths[[length(paths)]], winslash = "/", mustWork = TRUE) else ""
})

pa_tabboot_start_background <- function(prepared, script = PA_TABBOOT_SOURCE_FILE) {
  if (!requireNamespace("rstudioapi", quietly = TRUE)) utils::install.packages("rstudioapi", repos = "https://cloud.r-project.org")
  if (!rstudioapi::isAvailable()) stop("独立后台任务需要RStudio；可在原Python环境对应的新R会话中运行。")
  if (!nzchar(script) || !file.exists(script)) stop("请先把完整脚本保存为R文件，再source运行。")
  settings <- tempfile("pa_tabboot_settings_", fileext = ".rds"); saveRDS(prepared, settings, version = 3)
  q <- function(x) paste(capture.output(dput(enc2utf8(x))), collapse = "\n")
  worker <- tempfile("pa_tabboot_worker_", fileext = ".R")
  writeLines(enc2utf8(c("options(pa.tabboot.autorun=FALSE)",
    paste0("source(", q(script), ",encoding='UTF-8')"),
    paste0("settings<-readRDS(", q(settings), ")"),
    "PA_TABPFN_BOOT_RESULTS<-pa_tabboot_run(prepared=settings)")), worker, useBytes = TRUE)
  started <- Sys.time()
  id <- rstudioapi::jobRunScript(worker, name = "TabPFN V2 Top7 - bootstrap internal validation",
    encoding = "UTF-8", workingDir = dirname(prepared$input_csv), importEnv = FALSE, exportEnv = "")
  message("已在RStudio Jobs启动独立Bootstrap任务，无需重启当前R；运行期间请保持RStudio开启。")
  message("完成后读取：PA_TABPFN_BOOT_RESULTS <- pa_tabboot_read_background()")
  invisible(list(job_id = id, started = started, worker = worker,
    result_file = file.path(prepared$config$output, "PA_TabPFN_V2_Top7_Bootstrap_InternalValidation_Results.rds")))
}

pa_tabboot_read_background <- function(job = PA_TABPFN_BOOT_JOB) {
  if (!file.exists(job$result_file) || file.info(job$result_file)$mtime < job$started - 1)
    stop("本次后台任务尚未生成最终结果，请先查看Jobs日志。")
  readRDS(job$result_file)
}

if (isTRUE(getOption("pa.tabboot.autorun", TRUE))) {
  ctx <- pa_tabboot_prepare()
  mode <- getOption("pa.tabboot.background", "auto")
  has_python <- reticulate::py_available(initialize = FALSE)
  use_background <- isTRUE(mode) || (identical(mode, "auto") && has_python &&
    requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  if (use_background) PA_TABPFN_BOOT_JOB <- pa_tabboot_start_background(ctx)
  else PA_TABPFN_BOOT_RESULTS <- pa_tabboot_run(prepared = ctx)
  rm(ctx)
}
