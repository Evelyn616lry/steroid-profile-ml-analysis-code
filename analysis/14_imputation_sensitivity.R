# =============================================================================
# PA研究：插补敏感性分析 v6（2026-11-20，13项分析）
# 开发队列280例存在原始缺失，主分析采用袋装树插补。
# 前瞻队列58例为完整实测数据：不挖空、不插补、不排除任何前瞻患者。
#
# 运行：在RStudio中 source(file.choose(), encoding="UTF-8")，选择本脚本。
# 默认工作目录沿用原研究路径，可先 options(si.work_dir="你的研究目录")。
# 开发队列原始缺失文件：Training_Test_196+84_280_NoImputation.csv。
# 前瞻完整CSV自动查找 Prospective_58_最新1112(1).csv、
# Prospective_58_最新1112.csv 或 Validation_B_58.csv，亦可设置
# options(si.pro_csv="前瞻完整CSV的绝对路径")。
# 不再读取 Prospective_58_最新1112_NoImputation.csv。
#
# 需要原研究冻结RDS、TabPFN_bundle/native文件、V2权重及原bootstrap接口R脚本。
# 沿用冻结196/84行号、七个预测变量、TabPFN配置及分类阈值。
# 继续先进行冻结模型重载与原196例重拟合的四项预测一致性核对。
# 前瞻结局采用完整CSV，并核对30例完全成功及预先允许的39/42号结局修订。
# A0为冻结主分析；A1前瞻结果应与A0完全相同；A2前瞻仍评估全部58例。
# A3–A12仅替换开发队列原始缺失位置，前瞻实测输入逐格保持不变。
# 袋装树/中位数/kNN插补器仅拟合训练集，mice使用训练行估计插补关系。
# A2–A12改变训练上下文，前瞻预测仍可能随开发队列处理方式变化。
# 所有方案的前瞻样本量均为58，缺失人数和排除人数均为0。
# 结果写入新的 Sensitivity_Imputation 文件夹，不覆盖冻结模型及原CSV。
#
# 可选：options(si.python="匹配冻结记录的9.1.0环境/bin/python")。
# options(si.auto_create_python=FALSE) 可禁止创建新Python环境。
# options(si.background=FALSE) 可在全新R会话前台运行。
# =============================================================================
SI_VERSION <- "2026-11-20-sensitivity-prospective-complete-v6-additional4"

# 新增A9贝叶斯回归、A10线性回归、A11训练均值、A12链式随机森林（missRanger）。
# 贝叶斯回归使用mice(method="norm",m=20)，线性回归使用norm.predict,m=1。
# 单次随机森林使用missRanger(pmm.k=0)，不是原版missForest或MICE-RF。
# 仍对原始浓度插补。非正激素不能进入冻结模型的ln预处理：记录失败，不截断、不改成正数。
# 多重插补逐套预测后平均概率；与NRMSE实验中先平均插补值的评分流程不同。
# 100次遮蔽NRMSE实验不在本脚本中重跑。这里替换真实缺失位置并评价结局预测。
# 运行后07_Method_Status.csv记录每种方法状态，08_Failed_Methods.csv记录具体原因。
# ---- 运行设置 ---------------------------------------------------------------------------
SI_CONFIG <- list(
  work_dir = getOption("si.work_dir", Sys.getenv("PA_WORK_DIR", unset = ".")),
  boot_script = getOption("si.boot_script", ""),
  main_rds = getOption("si.main_rds", ""),
  pro_csv = getOption("si.pro_csv", ""), # 前瞻58例完整实测CSV
  noimp_dir = getOption("si.noimp_dir", ""), # 默认优先当前脚本所在文件夹
  noimp_dev = "Training_Test_196+84_280_NoImputation.csv",
  python = getOption("si.python", getOption("pa.tabshap.python", "")),
  python_env_dir = getOption("si.python_env_dir", ""),
  auto_create_python = getOption("si.auto_create_python", TRUE),
  allow_python_patch_difference = getOption("si.allow_python_patch_difference", TRUE),
  background = getOption("si.background", TRUE),
  expected_prospective_events = 30L,
  allowed_outcome_changes = data.frame(SourceRow=c(39L,42L), From=0L, To=1L),
  exclude_from_imputation = c("Result", "KCNJ5", "AVS"),
  methods = getOption("si.methods", c("native", "bag", "median", "knn", "mice", "rf", "bayes", "linear", "mean", "rf_single")),
  knn_k = 5L, mice_m = 20L, mice_maxit = 10L,
  rf_trees = 100L, rf_maxiter = 10L,
  n_boot = getOption("si.n_boot", 2000L), seed = 20261114L,
  dpi = getOption("si.dpi", 600L), install = getOption("si.install", TRUE),
  run_dir = ""
)
SI_CANDIDATES <- c("AGE","Gender","BMI","SBP","DBP","ALDO","A18OHB","A18OH11DOX",
  "Corticosterone","Deoxycorticosterone","A17OHP","Deoxycortisol","Cortisol","Cortisone",
  "A18OHF","A18OXOF","DHEAS","Androstenedione","T","P","E2","LH","FSH","PRL",
  "AngII","Renin","ACTH","NMN","MN")

SI_ANALYSES <- data.frame(
  ID = paste0("A", 0:12),
  Key = c("primary", "exclude", "cc", "native", "bag", "median", "knn", "mice", "rf",
          "bayes", "linear", "mean", "rf_single"),
  Label = c("Primary: bagged-tree imputation", "Excluding patients with imputed model inputs",
    "Complete cases in context and evaluation", "No imputation (missing values passed to TabPFN)",
    "Bagged trees (re-fitted, new seed)", "Training-set median", "k-nearest neighbours (k = 5)",
    "Multiple imputation by PMM", "Multiple imputation by random forest",
    "Bayesian regression", "Linear regression", "Mean", "RF single (missRanger)"),
  Label_CN = c("主分析", "排除含插补值的患者（冻结模型）", "完整病例（上下文和评估都排除）",
    "不插补（TabPFN直接处理缺失）", "训练集重新拟合袋装树插补", "训练集中位数", "k近邻",
    "多重插补（PMM）", "多重插补（随机森林）", "贝叶斯回归多重插补", "线性回归插补",
    "训练集均值插补", "链式随机森林单次插补（missRanger）"),
  Refit = c(FALSE, FALSE, rep(TRUE, 11L)), stringsAsFactors = FALSE)

# ---- Python隔离、版本诊断和后台启动 ------------------------------------------
si_python_candidates <- function(ctx = NULL, cfg = SI_CONFIG) {
  env_name <- if (!is.null(ctx)) ctx$parent_python_env else NULL
  recorded <- if (!is.null(ctx)) ctx$python_record$python_executable else NULL
  in_context <- if (!is.null(ctx)) ctx$config$python else NULL
  roots <- c(path.expand("~/.virtualenvs"), path.expand("~/miniconda3/envs"),
             path.expand("~/anaconda3/envs"), path.expand("~/miniforge3/envs"),
             path.expand("~/Library/r-miniconda/envs"), path.expand("~/Library/r-reticulate"))
  found <- unlist(lapply(roots[dir.exists(roots)], function(d)
    file.path(list.dirs(d, recursive = FALSE, full.names = TRUE), "bin", "python")), use.names = FALSE)
  named_env <- if (si_nonempty(env_name)) c(file.path(path.expand("~/.virtualenvs"), env_name, "bin/python"),
                                            file.path(path.expand("~/miniconda3/envs"), env_name, "bin/python")) else NULL
  p <- c(cfg$python, recorded, in_context, getOption("pa.tabshap.python", ""),
         Sys.getenv("RETICULATE_PYTHON", ""), named_env, found,
         "/opt/homebrew/bin/python3.11", "/usr/local/bin/python3.11",
         "/Library/Frameworks/Python.framework/Versions/3.11/bin/python3.11",
         unname(Sys.which(c("python3.11", "python3", "python"))))
  p <- unique(path.expand(p[!is.na(p) & nzchar(p)]))
  # 不用normalizePath解析可执行文件软链接，避免离开原虚拟环境。
  p[file.exists(p) & !dir.exists(p)]
}

SI_PYTHON_PROBE <- r"---(
import sys, os, json, traceback
import importlib.metadata as md
out = dict(python_executable=sys.executable, python_version=sys.version.split()[0],
           prefix=sys.prefix, base_prefix=getattr(sys, 'base_prefix', ''), import_error='')
for name in ['tabpfn', 'torch', 'scikit-learn', 'numpy', 'pandas', 'scipy']:
    try: out[name] = md.version(name)
    except Exception: out[name] = ''
try:
    import tabpfn
    from tabpfn import TabPFNClassifier
    from tabpfn.constants import ModelVersion
    out['loaded_tabpfn_version'] = str(getattr(tabpfn, '__version__', ''))
    out['tabpfn_file'] = str(getattr(tabpfn, '__file__', ''))
    out['v2_factory'] = bool(hasattr(TabPFNClassifier, 'create_default_for_version') and hasattr(ModelVersion, 'V2'))
except Exception:
    out['loaded_tabpfn_version'] = out.get('loaded_tabpfn_version', '')
    out['tabpfn_file'] = out.get('tabpfn_file', '')
    out['v2_factory'] = False
    out['import_error'] = traceback.format_exc()
with open(sys.argv[1], 'w', encoding='utf-8') as stream:
    json.dump(out, stream, ensure_ascii=False)
)---"

si_python_probe <- function(py, directory, i = 1L) {
  script <- file.path(directory, "python_probe.py")
  writeLines(SI_PYTHON_PROBE, script, useBytes = TRUE)
  result <- file.path(directory, sprintf("probe_%03d.json", i))
  log <- file.path(directory, sprintf("probe_%03d.log", i))
  status <- tryCatch(suppressWarnings(system2(py,
    c("-E", "-s", shQuote(script), shQuote(result)), stdout = log, stderr = log, timeout = 90)),
    error = function(e) 127L)
  info <- if (file.exists(result)) tryCatch(jsonlite::fromJSON(result), error = function(e) NULL) else NULL
  if (is.null(info)) info <- list(python_executable = py, python_version = "", tabpfn = "",
    loaded_tabpfn_version = "", v2_factory = FALSE,
    import_error = if (file.exists(log)) paste(utils::tail(readLines(log, warn = FALSE), 12), collapse = "\n") else "Python probe could not start")
  info$candidate <- py; info$exit_status <- as.integer(status)
  info
}

si_python_differences <- function(info, record) {
  fields <- c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy", "python_version")
  fields <- fields[fields %in% names(record)]
  if (!length(fields)) return(character())
  fields[!vapply(fields, function(k) identical(as.character(info[[k]]), as.character(record[[k]])), logical(1))]
}

si_python_compatible <- function(info, record, cfg) {
  if (!identical(info$tabpfn, "9.1.0") || !identical(info$loaded_tabpfn_version, "9.1.0") ||
      !isTRUE(info$v2_factory) || !identical(info$exit_status, 0L)) return(FALSE)
  mismatch <- si_python_differences(info, record)
  if (isTRUE(cfg$allow_python_patch_difference) && "python_version" %in% mismatch) {
    mm <- function(z) sub("^([0-9]+\\.[0-9]+).*", "\\1", as.character(z))
    if (identical(mm(info$python_version), mm(record$python_version))) mismatch <- setdiff(mismatch, "python_version")
  }
  !length(mismatch)
}

si_python_report <- function(probes, record, cfg, directory) {
  get <- function(z, k) if (is.null(z[[k]])) "" else as.character(z[[k]])[1]
  rows <- lapply(probes, function(z) data.frame(
    Candidate = get(z, "candidate"), Python = get(z, "python_version"),
    Installed_TabPFN = get(z, "tabpfn"), Loaded_TabPFN = get(z, "loaded_tabpfn_version"),
    Module_File = get(z, "tabpfn_file"), Compatible = si_python_compatible(z, record, cfg),
    Differences = paste(si_python_differences(z, record), collapse = ","),
    Error = get(z, "import_error"), stringsAsFactors = FALSE))
  if (length(rows)) si_csv(do.call(rbind, rows), file.path(directory, "Python_Environment_Candidates.csv"))
}

si_select_python <- function(ctx, cfg) {
  directory <- file.path(cfg$run_dir, "environment")
  dir.create(directory, showWarnings = FALSE, recursive = TRUE)
  record <- ctx$python_record
  if (!identical(as.character(record$tabpfn), "9.1.0"))
    stop("冻结记录中的tabpfn不是9.1.0，不能按本脚本恢复环境。", call. = FALSE)
  candidates <- si_python_candidates(ctx, cfg)
  probes <- list()
  for (py in candidates) {
    message("独立进程检查Python：", py)
    z <- si_python_probe(py, directory, length(probes) + 1L)
    probes[[length(probes) + 1L]] <- z
    si_python_report(probes, record, cfg, directory)
    if (si_python_compatible(z, record, cfg)) {
      message("找到兼容环境：tabpfn安装/加载版本均为9.1.0。")
      return(list(path = py, probe = z, differences = si_python_differences(z, record), record = record))
    }
  }
  if (!isTRUE(cfg$auto_create_python)) stop("没有找到兼容Python；详见environment/Python_Environment_Candidates.csv。",
    "可填写SI_CONFIG$python，或启用auto_create_python创建专用环境。", call. = FALSE)
  mm <- function(z) sub("^([0-9]+\\.[0-9]+).*", "\\1", as.character(z))
  desired <- mm(record$python_version)
  bases <- which(vapply(probes, function(z) identical(mm(z$python_version), desired), logical(1)))
  if (!length(bases)) stop("没有找到Python ", desired,
    "。请先安装该Python小版本，再重跑；诊断表已保存。", call. = FALSE)
  core <- c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy")
  if (!all(core %in% names(record))) stop("冻结环境缺少核心包版本，无法自动恢复。", call. = FALSE)
  versions <- vapply(core, function(k) as.character(record[[k]])[1], character(1))
  if (anyNA(versions) || any(!grepl("^[0-9][0-9A-Za-z.+_-]*$", versions))) stop("冻结包版本记录无效。", call. = FALSE)
  requirements <- file.path(directory, "requirements_frozen.txt")
  writeLines(paste0(core, "==", versions), requirements)
  tag <- substr(unname(tools::md5sum(requirements)), 1L, 8L)
  env_dir <- if (si_nonempty(cfg$python_env_dir)) path.expand(cfg$python_env_dir) else
    file.path(path.expand("~/.virtualenvs"), paste0("pa_si_tabpfn910_", tag))
  marker <- file.path(env_dir, ".pa_si_managed")
  if (dir.exists(env_dir) && !file.exists(marker)) {
    env_dir <- paste0(env_dir, "_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    marker <- file.path(env_dir, ".pa_si_managed")
  }
  dir.create(dirname(env_dir), recursive = TRUE, showWarnings = FALSE)
  pip_log <- file.path(directory, "Python_Environment_Install.log")
  run <- function(py, args) {
    status <- system2(py, args, stdout = pip_log, stderr = pip_log)
    if (!identical(as.integer(status), 0L)) stop("专用Python环境安装未完成。详见：", pip_log,
      "。未修改其他Python环境。", call. = FALSE)
  }
  if (!dir.exists(env_dir)) {
    message("未找到兼容环境。创建独立环境：", env_dir)
    run(probes[[bases[1L]]]$candidate, c("-E", "-s", "-m", "venv", shQuote(env_dir)))
    writeLines(paste("Managed by PA sensitivity analysis", tag), marker)
  }
  py <- file.path(env_dir, "bin", "python")
  message("安装冻结记录指定的包版本；首次需要下载，可能耗时较长。日志：", pip_log)
  run(py, c("-E", "-s", "-m", "pip", "install", "--upgrade", "pip", "--disable-pip-version-check"))
  run(py, c("-E", "-s", "-m", "pip", "install", "--no-input", "--disable-pip-version-check", "-r", shQuote(requirements)))
  z <- si_python_probe(py, directory, length(probes) + 1L)
  probes[[length(probes) + 1L]] <- z
  si_python_report(probes, record, cfg, directory)
  if (!si_python_compatible(z, record, cfg)) stop("新环境尚未通过版本核对。详见Python_Environment_Candidates.csv。", call. = FALSE)
  list(path = py, probe = z, differences = si_python_differences(z, record), record = record)
}

si_model_api <- function(ctx, cfg) {
  chosen <- si_select_python(ctx, cfg)
  if (reticulate::py_available(initialize = FALSE))
    stop("当前工作R进程已加载Python。请用本脚本默认后台入口，或Rscript --vanilla重新运行。", call. = FALSE)
  Sys.unsetenv(c("PYTHONPATH", "PYTHONHOME"))
  Sys.setenv(RETICULATE_PYTHON = chosen$path, PYTHONNOUSERSITE = "1",
             TABPFN_DISABLE_TELEMETRY = "1", TABPFN_NO_BROWSER = "1")
  reticulate::use_python(chosen$path, required = TRUE)
  ctx$config$python <- chosen$path
  # 核心包已独立逐项核对；这里只允许同一Python小版本的补丁差异，并记录差异。
  # 原pats_python_api内tabpfn安装/加载双9.1.0检查保持原样，不删除或改写版本字符串。
  ctx$config$strict_versions <- FALSE
  api <- pats_python_api(ctx)
  loaded <- api$versions
  loaded$loaded_tabpfn_version <- as.character(reticulate::py_eval("getattr(__import__('tabpfn'), '__version__', '')"))
  loaded$v2_factory <- TRUE; loaded$exit_status <- 0L
  if (!si_python_compatible(loaded, ctx$python_record, cfg))
    stop("R进程实际加载的Python包与冻结记录不兼容；不继续预测。", call. = FALSE)
  reticulate::py_run_string(PAPROS_PYTHON)
  api$refit <- function(key, xtr, ytr, xev, device)
    as.numeric(reticulate::py$pa_pros_refit_predict(key, xtr, as.integer(ytr), xev, as.character(device)))
  api$selection <- chosen
  writeLines(jsonlite::toJSON(list(selected = chosen, loaded = loaded), auto_unbox = TRUE, pretty = TRUE),
             file.path(cfg$run_dir, "environment", "Selected_Python_Environment.json"))
  api
}

si_script_location <- function() {
  for (fr in rev(sys.frames())) if (is.character(fr$ofile) && length(fr$ofile) == 1L && file.exists(fr$ofile))
    return(normalizePath(fr$ofile, winslash = "/", mustWork = TRUE))
  arg <- commandArgs(FALSE); hit <- grep("^--file=", arg, value = TRUE)
  if (length(hit)) return(normalizePath(sub("^--file=", "", hit[1]), winslash = "/", mustWork = TRUE))
  ""
}

si_start <- function(cfg = SI_CONFIG) {
  cfg$work_dir <- normalizePath(path.expand(cfg$work_dir), winslash = "/", mustWork = TRUE)
  cfg$run_dir <- si_new_dir(cfg$work_dir, "Sensitivity_Imputation")
  if (!interactive() || !isTRUE(cfg$background) || isTRUE(getOption("si.worker", FALSE))) return(si_run(cfg))
  if (!si_nonempty(SI_SCRIPT_PATH) || !file.exists(SI_SCRIPT_PATH))
    stop("无法确定脚本文件路径。请用source(file.choose(), encoding='UTF-8')载入完整文件。", call. = FALSE)
  cfg_file <- file.path(cfg$run_dir, "Run_Config.rds")
  saveRDS(cfg, cfg_file)
  quote_r <- function(x) paste(deparse(x), collapse = "")
  worker <- file.path(cfg$run_dir, "Run_Worker.R")
  writeLines(c("options(si.autorun = FALSE, si.worker = TRUE)",
    paste0("source(", quote_r(SI_SCRIPT_PATH), ", encoding = 'UTF-8')"),
    paste0("cfg <- readRDS(", quote_r(cfg_file), ")"),
    "PA_SI <- si_run(cfg)"), worker, useBytes = TRUE)
  # --vanilla隔离.Rprofile/.RData；RStudio中的后台任务只负责展示子进程输出。
  rscript <- file.path(R.home("bin"), "Rscript")
  driver <- file.path(cfg$run_dir, "Start_Background.R")
  writeLines(c(paste0("status <- system2(", quote_r(rscript), ", c('--vanilla', shQuote(", quote_r(worker), ")))") ,
    "if (status != 0L) stop('后台分析停止；请查看上面的具体报错。', call. = FALSE)"), driver)
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    job <- rstudioapi::jobRunScript(path = driver, name = "PA imputation sensitivity v6",
      workingDir = cfg$work_dir, importEnv = FALSE, exportEnv = "", encoding = "UTF-8")
    message("已启动全新后台进程。请看Background Jobs面板。输出：", cfg$run_dir)
    return(invisible(list(job = job, output_dir = cfg$run_dir)))
  }
  log <- file.path(cfg$run_dir, "Background_Run.log")
  system2(rscript, c("--vanilla", shQuote(worker)), wait = FALSE, stdout = log, stderr = log)
  message("已启动全新后台R进程。日志：", log)
  invisible(list(log = log, output_dir = cfg$run_dir))
}

SI_SCRIPT_PATH <- si_script_location()

# ---- 通用工具 -----------------------------------------------------------------------------
si_nonempty <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)

si_choose <- function(path, label) {
  if (si_nonempty(path) && file.exists(path)) return(normalizePath(path, winslash = "/", mustWork = TRUE))
  if (!interactive()) stop("找不到", label, "；请在SI_CONFIG中填写完整路径。", call. = FALSE)
  message("请选择：", label)
  normalizePath(file.choose(), winslash = "/", mustWork = TRUE)
}

si_newest <- function(files) {
  files <- files[file.exists(files)]
  if (!length(files)) return(character(0))
  files[order(file.info(files)$mtime, decreasing = TRUE)]
}

si_new_dir <- function(parent, stem) {
  base <- file.path(normalizePath(parent, winslash = "/", mustWork = TRUE), paste0(stem, "_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  out <- base; i <- 1L
  while (file.exists(out)) { i <- i + 1L; out <- sprintf("%s_%02d", base, i) }
  if (!dir.create(out)) stop("无法创建输出文件夹：", out, call. = FALSE)
  normalizePath(out, winslash = "/", mustWork = TRUE)
}

# UTF-8（带BOM）CSV，Excel直接打开中文不乱码
si_csv <- function(x, path) {
  con <- file(path, open = "wb"); writeBin(as.raw(c(0xef, 0xbb, 0xbf)), con); close(con)
  con <- file(path, open = "a", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  utils::write.table(x, con, sep = ",", row.names = FALSE, na = "", qmethod = "double")
  invisible(path)
}

si_read_csv <- function(path, need) {
  for (enc in c("UTF-8-BOM", "GB18030", "UTF-8")) {
    d <- tryCatch(suppressWarnings(utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = enc)),
      error = function(e) NULL)
    if (!is.null(d) && all(need %in% names(d))) return(d)
  }
  stop("无法读取CSV或缺少所需列：", path, call. = FALSE)
}

si_packages <- function(cfg, need_xlsx) {
  pk <- c("ggplot2", "jsonlite", "reticulate",
    if (any(c("bag", "knn") %in% cfg$methods)) "caret", if ("bag" %in% cfg$methods) "ipred",
    if ("knn" %in% cfg$methods) "RANN", if (any(c("mice", "rf", "bayes", "linear") %in% cfg$methods)) "mice",
    if (any(c("rf", "rf_single") %in% cfg$methods)) "ranger",
    if ("rf_single" %in% cfg$methods) "missRanger", if (need_xlsx) "readxl")
  miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) && isTRUE(cfg$install)) utils::install.packages(miss, repos = "https://cloud.r-project.org")
  miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("请先安装R包：", paste(miss, collapse = ", "), call. = FALSE)
  if (any(c("mice", "rf", "bayes", "linear") %in% cfg$methods) && utils::packageVersion("mice") < "3.12.0") stop("需要mice ≥ 3.12.0（ignore参数）。", call. = FALSE)
  invisible(TRUE)
}

si_decimals <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  s <- sub("\\.$", "", sub("0+$", "", sprintf("%.8f", x)))
  out <- ifelse(grepl(".", s, fixed = TRUE), nchar(sub("^[^.]*\\.", "", s)), 0L)
  out[is.na(x)] <- NA_integer_
  as.integer(out)
}

si_f <- function(x, d = 3) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "n/a")
si_ci <- function(est, lo, hi, d = 3) ifelse(is.finite(est), sprintf("%s (%s to %s)", si_f(est, d), si_f(lo, d), si_f(hi, d)), "n/a")
si_pct <- function(x, n, lo, hi) ifelse(!is.na(n) & n > 0, sprintf("%.1f%% (%d/%d; %.1f to %.1f)", 100 * x / n, x, n, 100 * lo, 100 * hi), "n/a")

# ---- 统计量 ----------------------------------------------------------------------------------
si_auc <- function(y, p) {
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (!n1 || !n0) return(NA_real_)
  (sum(rank(p, ties.method = "average")[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
si_delong <- function(y, p) {
  psi <- outer(p[y == 1L], p[y == 0L], function(a, b) (a > b) + .5 * (a == b)); auc <- mean(psi)
  se <- sqrt(stats::var(rowMeans(psi)) / sum(y == 1L) + stats::var(colMeans(psi)) / sum(y == 0L)); z <- stats::qnorm(.975)
  c(auc, max(0, auc - z * se), min(1, auc + z * se))
}
si_wilson <- function(x, n) {
  if (!n) return(c(NA_real_, NA_real_, NA_real_))
  z <- stats::qnorm(.975); p <- x / n; den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den; half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(p, max(0, ctr - half), min(1, ctr + half))
}
si_lp <- function(p) stats::qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))

si_metrics <- function(y, p, thr) {
  n <- length(y); n1 <- sum(y == 1L); n0 <- n - n1; pred <- p >= thr
  tp <- sum(pred & y == 1L); fp <- sum(pred & y == 0L); tn <- sum(!pred & y == 0L); fn <- sum(!pred & y == 1L)
  auc <- if (n1 >= 2L && n0 >= 2L) si_delong(y, p) else c(si_auc(y, p), NA_real_, NA_real_)
  lp <- si_lp(p); ci <- NA_real_; cs <- NA_real_
  if (n1 && n0) {
    ci <- tryCatch(unname(stats::coef(suppressWarnings(stats::glm(y ~ offset(lp), family = stats::binomial())))[1]), error = function(e) NA_real_)
    cs <- tryCatch(unname(stats::coef(suppressWarnings(stats::glm(y ~ lp, family = stats::binomial())))[2]), error = function(e) NA_real_)
  }
  se <- si_wilson(tp, n1); sp <- si_wilson(tn, n0); pv <- si_wilson(tp, tp + fp); nv <- si_wilson(tn, tn + fn)
  data.frame(N = n, Events = n1, AUC = auc[1], AUC_Lower = auc[2], AUC_Upper = auc[3],
    TP = tp, FP = fp, TN = tn, FN = fn, Misclassified = fp + fn,
    Sensitivity = se[1], Sensitivity_Lower = se[2], Sensitivity_Upper = se[3],
    Specificity = sp[1], Specificity_Lower = sp[2], Specificity_Upper = sp[3],
    PPV = pv[1], PPV_Lower = pv[2], PPV_Upper = pv[3], NPV = nv[1], NPV_Lower = nv[2], NPV_Upper = nv[3],
    Brier = mean((p - y)^2), Calibration_Intercept = ci, Calibration_Slope = cs, stringsAsFactors = FALSE)
}

# AUC差值（该分析 − 主分析）：在全队列中对患者重抽样，每次同时计算两者
si_boot_delta <- function(y, p0, p1, keep, B, seed) {
  n <- length(y); set.seed(seed); d <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    i <- sample.int(n, n, replace = TRUE); k <- keep[i]
    d[b] <- si_auc(y[i][k], p1[i][k]) - si_auc(y[i], p0[i])
  }
  d <- d[is.finite(d)]
  if (length(d) < .9 * B) return(c(NA_real_, NA_real_))
  as.numeric(stats::quantile(d, c(.025, .975), names = FALSE, type = 7))
}

# ---- 冻结模型与数据 ----------------------------------------------------------------------------
si_load_boot_script <- function(cfg, work) {
  path <- cfg$boot_script
  if (!si_nonempty(path)) {
    cand <- si_newest(list.files(work, pattern = "^PA_TabPFN_Prospective58_FigureC_EH_AllInOne_Bootstrap2000.*\\.R$", full.names = TRUE))
    path <- if (length(cand)) cand[1] else ""
  }
  path <- si_choose(path, "PA_TabPFN_Prospective58_FigureC_EH_AllInOne_Bootstrap2000_*.R")
  old <- options(pa.pros.autorun = FALSE)
  on.exit(options(old), add = TRUE)
  source(path, encoding = "UTF-8")
  need <- c("pats_config", "pats_prepare", "pats_extend_context", "pats_python_api", "pats_fit_prep", "pats_bake",
    "pats_numeric", "pats_outcome", "pats_prob")
  miss <- need[!vapply(need, exists, logical(1), mode = "function")]
  if (length(miss) || !exists("PAPROS_PYTHON")) stop("所选文件不是bootstrap脚本，缺少：", paste(c(miss, if (!exists("PAPROS_PYTHON")) "PAPROS_PYTHON"), collapse = ", "), call. = FALSE)
  path
}

si_context <- function(cfg, work) {
  model_dir <- file.path(work, "PA29_Top7_17Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1015")
  main <- si_choose(if (si_nonempty(cfg$main_rds)) cfg$main_rds else
    file.path(model_dir, "PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds"), "主分析完整结果RDS")
  pc <- pats_config(); pc$rows <- NULL; pc$results_rds <- main; pc$show <- FALSE
  # pats_prepare此处仅读取R对象；用现有解释器路径通过路径核对，尚不在R中加载Python。
  initial <- si_python_candidates(NULL, cfg)
  if (length(initial)) pc$python <- initial[1L]
  base <- pats_prepare(NULL, pc)
  th <- base$parent[["thresholds"]]; th <- th[as.character(th$Model) == "TabPFN", , drop = FALSE]
  thr <- suppressWarnings(as.numeric(as.character(th$Youden_Threshold)))[1]
  if (!is.finite(thr)) stop("主分析结果缺少TabPFN锁定阈值。", call. = FALSE)
  x <- base; x$config$cohort <- "Prospective"; x$config$rows <- NULL; x$config$show <- FALSE
  ctx <- pats_extend_context(x)
  ctx$parent_python_env <- base$parent$config$python_env
  if (nrow(ctx$x_cohort) != 58L || nrow(ctx$x_train) != 196L || nrow(ctx$x_test) != 84L) stop("队列例数不对。", call. = FALSE)
  f <- ctx$features
  D <- si_read_csv(base$input_csv, c("Result", f))
  if (si_nonempty(cfg$pro_csv)) {
    pro_path <- si_choose(cfg$pro_csv, "前瞻58例完整实测CSV")
  } else {
    roots <- unique(c(work, cfg$noimp_dir,
      if (si_nonempty(SI_SCRIPT_PATH)) dirname(SI_SCRIPT_PATH)))
    preferred <- c("Prospective_58_最新1112(1).csv", "Prospective_58_最新1112.csv", "Validation_B_58.csv")
    candidates <- unique(unlist(lapply(preferred, function(nm) file.path(roots, nm)), use.names=FALSE))
    candidates <- candidates[file.exists(candidates)]
    pro_path <- if (length(candidates)) candidates[1L] else si_choose("", "前瞻58例完整实测CSV")
  }
  P <- si_read_csv(pro_path, c("Result", SI_CANDIDATES))
  missing_pro <- vapply(P[, c("Result", SI_CANDIDATES), drop=FALSE], function(z) {
    any(is.na(z) | tolower(trimws(as.character(z))) %in% c("", "na", "n/a", "nan", "null"))
  }, logical(1))
  if (nrow(P) != 58L || any(missing_pro)) stop(
    "前瞻CSV须为58例完整实测数据；含缺失列：", paste(names(missing_pro)[missing_pro], collapse=", "), call.=FALSE)
  if(nrow(D)!=280L || nrow(P)!=58L) stop("开发/前瞻CSV人数须为280/58。",call.=FALSE)
  full <- list(Training = D[ctx$train_rows,,drop=FALSE], Validation = D[ctx$test_rows,,drop=FALSE],
               Prospective = P[ctx$source_rows,,drop=FALSE])
  x7 <- list(Training=ctx$x_train,Validation=ctx$x_test,Prospective=ctx$x_cohort)
  y <- list(Training=as.integer(ctx$y_train),Validation=as.integer(ctx$y_test),Prospective=as.integer(ctx$y_explain))
  for(ch in names(full)) {
    a<-as.matrix(pats_numeric(full[[ch]],f)); b<-as.matrix(x7[[ch]])
    if(!isTRUE(all.equal(unname(a),unname(b),tolerance=1e-12))) stop(ch,"输入值或患者行顺序与冻结模型不一致。",call.=FALSE)
    if(ch!="Prospective" && !identical(pats_outcome(full[[ch]]$Result),y[[ch]])) stop(ch,"结局与冻结记录不一致。",call.=FALSE)
    rownames(full[[ch]])<-NULL
  }
  latest <- P  # 完整前瞻CSV同时提供本次经核实的结局。
  newest <- pats_outcome(latest$Result)[ctx$source_rows]
  original_csv_y <- pats_outcome(P$Result)[ctx$source_rows]
  check_changes <- function(old,label) {
    changed<-which(old!=newest)
    allowed<-cfg$allowed_outcome_changes
    for(i in changed) {
      row<-ctx$source_rows[i]
      ok<-any(allowed$SourceRow==row & allowed$From==old[i] & allowed$To==newest[i])
      if(!ok) stop(label,"与最新CSV存在未预先确认的结局差异，SourceRow=",row,"。请先核实。",call.=FALSE)
    }
  }
  check_changes(y$Prospective,"冻结RDS"); check_changes(original_csv_y,"前瞻完整CSV")
  if(sum(newest)!=cfg$expected_prospective_events) stop("最新完整前瞻CSV的Yes人数应为30，实际为",sum(newest),"。",call.=FALSE)
  label_audit<-data.frame(SourceRow=ctx$source_rows,Frozen_Actual=y$Prospective,
    Original_CSV_Actual=original_csv_y,Latest_Actual=newest,Changed_From_Frozen=y$Prospective!=newest)
  si_csv(label_audit,file.path(cfg$run_dir,"00_Prospective_Outcome_Label_Audit.csv"))
  y$Prospective<-newest; full$Prospective$Result<-newest
  ctx$y_explain<-newest
  message("前瞻评估使用最新结局：Yes=",sum(newest),"，No=",58L-sum(newest),"；冻结概率保留。")
  list(ctx=ctx,thr=thr,main=main,pro_csv=pro_path,dev_csv=base$input_csv,full=full,x7=x7,y=y,
    raw_dev=D,raw_pro=P,label_audit=label_audit,
    p0=list(Validation=as.numeric(ctx$expected_test),Prospective=as.numeric(ctx$expected_cohort)),
    source_rows=list(Training=as.integer(ctx$train_rows),Validation=as.integer(ctx$test_rows),Prospective=as.integer(ctx$source_rows)))
}

# 哪些患者、哪些单元格是插补值
# 方式1：不含插补值的文件（空白即插补单元格）；与原文件逐格核对后按冻结分组取行
si_masks_files <- function(S, dev_path, pro_path=NULL) {
  f<-S$ctx$features
  rd<-function(path,n) {
    d<-si_read_csv(path,c("Result",SI_CANDIDATES))
    if(nrow(d)!=n || anyDuplicated(names(d))) stop("未插补CSV人数或列名异常：",path,call.=FALSE)
    d
  }
  numeric_strict<-function(x,v) {
    text<-trimws(as.character(x)); blank<-is.na(x)|tolower(text)%in%c("","na","n/a","nan","null")
    z<-suppressWarnings(as.numeric(text)); z[blank]<-NA_real_
    if(any(!blank & !is.finite(z))) stop(v,"含不能解释的非数值或Inf；不会当作缺失。",call.=FALSE)
    z
  }
  check<-function(noimp,orig,label,check_outcome=FALSE) {
    if(check_outcome && !identical(pats_outcome(noimp$Result),pats_outcome(orig$Result))) stop(label,"结局与原开发队列不一致。",call.=FALSE)
    cols<-intersect(c(SI_CANDIDATES,"KCNJ5","AVS"),names(orig))
    if(!all(cols%in%names(noimp))) stop(label,"缺少用于逐格对齐的临床列。",call.=FALSE)
    M<-matrix(FALSE,nrow(noimp),length(SI_CANDIDATES),dimnames=list(NULL,SI_CANDIDATES))
    for(v in cols) {
      a<-numeric_strict(noimp[[v]],v); b<-numeric_strict(orig[[v]],v)
      ok<-is.na(a)|(!is.na(b)&abs(a-b)<=1e-9*pmax(1,abs(b)))
      if(!all(ok)) stop(label,"的",v,"有",sum(!ok),"个实测单元格与原值不一致；请核对患者顺序。",call.=FALSE)
      if(v%in%SI_CANDIDATES) M[,v]<-is.na(a)
    }
    M
  }
  Mdev<-check(rd(dev_path,280L),S$raw_dev,"280例文件",TRUE)
  # 前瞻患者均为实测完整数据，全部缺失标记固定为FALSE。
  if(nrow(S$raw_pro)!=58L || anyNA(S$raw_pro[,SI_CANDIDATES,drop=FALSE]))
    stop("前瞻数据必须完整且为58例。",call.=FALSE)
  Mpro<-matrix(FALSE,58L,length(SI_CANDIDATES),dimnames=list(NULL,SI_CANDIDATES))
  cols<-colnames(Mdev)[colSums(Mdev)>0]
  if(!length(cols)) stop("开发队列原始文件没有候选预测变量的空白单元格。",call.=FALSE)
  pick<-function(M,rows) M[rows,cols,drop=FALSE]
  cell<-list(Training=pick(Mdev,S$source_rows$Training),Validation=pick(Mdev,S$source_rows$Validation),Prospective=pick(Mpro,S$source_rows$Prospective))
  out<-lapply(cell,function(z) list(patient=rowSums(z[,intersect(f,cols),drop=FALSE])>0,cell=z,source=rep(NA_character_,nrow(z))))
  attr(out,"rule")<-"original development-cohort missing cells; all 58 prospective measurements observed";attr(out,"cols")<-cols
  out
}

# ---- 插补方法：只在训练集拟合，套用到验证和前瞻 --------------------------------------------------
# 输入为数值矩阵形式的data.frame（插补单元格已设为NA）；返回一个或多个完成后的数据集
si_impute <- function(method, tr, va, pr, cfg, seed) {
  one <- function(a, b, c) list(list(Training = a, Validation = b, Prospective = c))
  if (method == "mean") {
    mu <- vapply(tr, function(z) mean(z, na.rm = TRUE), numeric(1))
    if (any(!is.finite(mu))) stop("训练均值插补遇到整列缺失。", call. = FALSE)
    fill <- function(d) { for (nm in names(d)) d[[nm]][is.na(d[[nm]])] <- mu[[nm]]; d }
    return(one(fill(tr), fill(va), fill(pr)))
  }
  if (method == "rf_single") {
    if (is.null(getS3method("predict", "missRanger", optional = TRUE, envir = asNamespace("missRanger"))))
      stop("请更新missRanger，需要支持predict.missRanger的新版本。", call. = FALSE)
    fit <- missRanger::missRanger(tr, pmm.k = 0L, num.trees = as.integer(cfg$rf_trees),
      maxiter = as.integer(cfg$rf_maxiter), keep_forests = TRUE, data_only = FALSE,
      num.threads = 1L, seed = seed, verbose = 0)
    fill <- function(d) {
      if (!anyNA(d)) return(d)
      z <- as.data.frame(stats::predict(fit, newdata = d, pmm.k = 0L,
        iter = as.integer(cfg$rf_maxiter), num.threads = 1L, seed = seed + 17L, verbose = 0))
      z <- z[, names(d), drop = FALSE]
      for (nm in names(d)) z[[nm]][!is.na(d[[nm]])] <- d[[nm]][!is.na(d[[nm]])]
      z
    }
    return(one(as.data.frame(fit$data), fill(va), fill(pr)))
  }
  if (method == "median") {
    med <- vapply(tr, function(z) stats::median(z, na.rm = TRUE), numeric(1))
    fill <- function(d) { for (nm in names(d)) d[[nm]][is.na(d[[nm]])] <- med[[nm]]; d }
    return(one(fill(tr), fill(va), fill(pr)))
  }
  if (method == "bag") {
    set.seed(seed)
    pp <- caret::preProcess(tr, method = "bagImpute")
    g <- function(d) as.data.frame(stats::predict(pp, d))
    return(one(g(tr), g(va), g(pr)))
  }
  if (method == "knn") {
    pp <- caret::preProcess(tr, method = "knnImpute", k = as.integer(cfg$knn_k))
    g <- function(d) {
      z <- as.data.frame(stats::predict(pp, d))            # caret返回标准化后的数值，这里还原
      for (nm in names(pp$mean)) z[[nm]] <- z[[nm]] * pp$std[[nm]] + pp$mean[[nm]]
      z
    }
    return(one(g(tr), g(va), g(pr)))
  }
  if (method %in% c("mice", "rf", "bayes", "linear")) {
    all <- rbind(tr, va, pr); ntr <- nrow(tr); nva <- nrow(va)
    med <- vapply(tr,function(z) stats::median(z,na.rm=TRUE),numeric(1))
    if(any(!is.finite(med))) stop("mice训练数据存在整列缺失。",call.=FALSE)
    init <- all
    for(v in names(init)) init[[v]][is.na(init[[v]])] <- med[[v]]
    pm <- matrix(1L,ncol(all),ncol(all),dimnames=list(names(all),names(all)));diag(pm)<-0L
    methods <- rep("",ncol(all));names(methods)<-names(all)
    methods[colSums(is.na(all))>0] <- switch(method, rf = "rf", mice = "pmm", bayes = "norm", linear = "norm.predict")
    args <- list(data=all,m=if(method=="linear") 1L else as.integer(cfg$mice_m),method=methods,maxit=as.integer(cfg$mice_maxit),
      predictorMatrix=pm,data.init=init,ignore=c(rep(FALSE,ntr),rep(TRUE,nrow(all)-ntr)),
      remove.constant=FALSE,remove.collinear=FALSE,seed=seed,printFlag=FALSE)
    if(method=="rf") args$rfPackage <- "ranger"
    imp <- do.call(mice::mice,args)
    return(lapply(seq_len(imp$m), function(i) {
      z <- mice::complete(imp, i)
      list(Training = z[seq_len(ntr), , drop = FALSE], Validation = z[ntr + seq_len(nva), , drop = FALSE],
        Prospective = z[(ntr + nva + 1L):nrow(z), , drop = FALSE])
    }))
  }
  stop("未知插补方法：", method, call. = FALSE)
}

# 把重新插补的数值写回7个模型变量（只改插补单元格）
si_apply <- function(S, masks, completed) {
  f <- S$ctx$features; cols <- attr(masks, "cols"); out <- list()
  for (ch in names(S$x7)) {
    x <- S$x7[[ch]]
    for (v in intersect(f, cols)) {
      i <- which(masks[[ch]]$cell[, v])
      if (length(i)) x[[v]][i] <- completed[[ch]][[v]][i]
    }
    bad <- !is.finite(as.matrix(x)) | as.matrix(x) <= 0
    if (any(bad)) {
      by_variable <- colSums(bad)
      stop("重新插补后", ch, "含", sum(bad), "格缺失、非有限或非正模型输入（",
        paste(names(by_variable)[by_variable > 0], by_variable[by_variable > 0], sep = "=", collapse = ", "),
        "）。冻结模型需要ln浓度；本方法不予评价，不截断或替换这些值。", call. = FALSE)
    }
    if(ch=="Prospective" && !identical(x, S$x7$Prospective))
      stop("前瞻实测输入发生改变，已停止。",call.=FALSE)
    out[[ch]] <- x
  }
  out
}

# ---- 主流程 ----------------------------------------------------------------------------------
si_run <- function(cfg = SI_CONFIG) {
  t0 <- Sys.time()
  ok_m <- c("native", "bag", "median", "knn", "mice", "rf", "bayes", "linear", "mean", "rf_single")
  if (!length(cfg$methods) || !all(cfg$methods %in% ok_m)) stop("methods只能取：", paste(ok_m, collapse = "、"), call. = FALSE)
  B <- as.integer(cfg$n_boot); seed <- as.integer(cfg$seed)
  if (is.na(B) || B < 200L || is.na(seed)) stop("n_boot须≥200，seed须为整数。", call. = FALSE)
  work <- normalizePath(path.expand(cfg$work_dir), winslash = "/", mustWork = FALSE)
  if (!dir.exists(work)) stop("找不到工作目录：", work, call. = FALSE)
  if(!si_nonempty(cfg$run_dir)) cfg$run_dir<-si_new_dir(work,"Sensitivity_Imputation")
  if(!si_nonempty(cfg$noimp_dir)) {
    roots<-unique(c(if(si_nonempty(SI_SCRIPT_PATH)) dirname(SI_SCRIPT_PATH),file.path(work,"no_imputation_1114")))
    ok<-roots[vapply(roots,function(d) file.exists(file.path(d,cfg$noimp_dev)),logical(1))]
    if(!length(ok)) stop("找不到开发队列原始缺失CSV。请放在脚本所在文件夹或填写SI_CONFIG$noimp_dir。",call.=FALSE)
    cfg$noimp_dir<-ok[1]
  }
  cfg$noimp_dir<-normalizePath(path.expand(cfg$noimp_dir),winslash="/",mustWork=TRUE)
  noimp<-file.path(cfg$noimp_dir,cfg$noimp_dev);use_files<-TRUE
  if(!all(file.exists(noimp))) stop("未找到开发队列原始缺失CSV，不使用小数位数推测缺失位置。",call.=FALSE)
  si_packages(cfg,FALSE)
  boot_script <- si_load_boot_script(cfg, work)
  message("已加载冻结模型接口：", boot_script)

  S <- si_context(cfg, work); ctx <- S$ctx; f <- ctx$features; thr <- S$thr
  masks <- si_masks_files(S, noimp[1])
  stopifnot(!any(masks$Prospective$patient), !any(masks$Prospective$cell))
  if (!sum(vapply(masks, function(z) sum(z$patient), numeric(1)))) stop("没有找到模型输入含插补值的患者。", call. = FALSE)
  cols <- attr(masks, "cols")
  message(sprintf("含插补值的患者：训练 %d / 验证 %d / 前瞻 %d（判定依据：%s）。", sum(masks$Training$patient),
    sum(masks$Validation$patient), sum(masks$Prospective$patient), attr(masks, "rule")))

  # 插补用的数值表：除exclude_from_imputation以外的全部数值列；插补单元格设为NA
  cand <- intersect(SI_CANDIDATES, setdiff(Reduce(intersect, lapply(S$full, names)), cfg$exclude_from_imputation))
  num <- lapply(S$full, function(d) { z <- d[, cand, drop = FALSE]; z[] <- lapply(z, function(v) suppressWarnings(as.numeric(as.character(v)))); z })
  okc <- vapply(cand, function(v) !anyNA(unlist(lapply(num, function(z) z[[v]]))) && stats::sd(num$Training[[v]]) > 0, logical(1))
  if (any(!okc)) message("以下列非数值、含缺失或无变异，不进入插补模型：", paste(cand[!okc], collapse = ", "))
  cand <- cand[okc]
  if (!all(f %in% cand)) stop("模型变量不在可用的数值列中。", call. = FALSE)
  if (!all(cols %in% cand)) { message("以下含插补值的列不进入插补模型，保持原值：", paste(setdiff(cols, cand), collapse = ", ")); cols <- intersect(cols, cand) }
  attr(masks, "cols") <- cols
  holed <- lapply(names(num), function(ch) { z <- num[[ch]][, cand, drop = FALSE]; for (v in cols) z[[v]][masks[[ch]]$cell[, v]] <- NA_real_; z })
  names(holed) <- names(num)
  stopifnot(!anyNA(holed$Prospective),
    isTRUE(all.equal(holed$Prospective, num$Prospective[,cand,drop=FALSE], tolerance=0)))

  # 冻结模型：重载并核对
  hash <- ctx$bundle$metadata$tabpfn_weight_sha256
  if (!is.character(hash) || length(hash) != 1L || !grepl("^[[:xdigit:]]{64}$", hash)) stop("冻结bundle没有完整的SHA-256。", call. = FALSE)
  api <- si_model_api(ctx,cfg); handle <- NULL
  on.exit(if (!is.null(handle)) try(api$drop(handle$key), silent = TRUE), add = TRUE)
  handle <- api$load(ctx$native, hash)
  n_val <- 84L; n_pro <- 58L
  refit <- function(xtr, ytr, xva, xpr) {
    prep <- pats_fit_prep(xtr, ctx$prep)
    p <- api$refit(handle$key, pats_bake(prep, xtr), as.integer(ytr),
      pats_bake(prep, rbind(xva, xpr)), as.character(ctx$config$device))
    p <- pats_prob(as.numeric(p), nrow(xva) + nrow(xpr))
    list(Validation = p[seq_len(nrow(xva))], Prospective = p[nrow(xva) + seq_len(nrow(xpr))])
  }
  # 不插补：对数和标准化与原预处理相同（均值、SD只用实测值），缺失保留为NaN交给TabPFN
  refit_native <- function(xtr, ytr, xva, xpr) {
    bake <- function(d) { z <- as.matrix(d[, f, drop = FALSE]); storage.mode(z) <- "double"
      if (isTRUE(ctx$prep$log_labs)) {
        if(any(z[,ctx$prep$log_columns,drop=FALSE]<=0,na.rm=TRUE)) stop("实测激素存在非正值，不能取ln。",call.=FALSE)
        z[, ctx$prep$log_columns] <- log(z[, ctx$prep$log_columns])
      }; z }
    Ltr <- bake(xtr); Lev <- bake(rbind(xva, xpr))
    if ("TabPFN" %in% ctx$prep$scale_models) {
      mu <- colMeans(Ltr, na.rm = TRUE); sdv <- apply(Ltr, 2, stats::sd, na.rm = TRUE); sdv[!is.finite(sdv) | sdv < 1e-12] <- 1
      Ltr <- sweep(sweep(Ltr, 2, mu, "-"), 2, sdv, "/"); Lev <- sweep(sweep(Lev, 2, mu, "-"), 2, sdv, "/")
    }
    if(any(colSums(is.finite(Ltr))==0L) || any(is.infinite(Ltr)) || any(is.infinite(Lev)))
      stop("原生缺失分支存在整列缺失或Inf。",call.=FALSE)
    Ltr[is.na(Ltr)] <- NaN; Lev[is.na(Lev)] <- NaN
    p <- api$refit(handle$key, Ltr, as.integer(ytr), Lev, as.character(ctx$config$device))
    p <- pats_prob(as.numeric(p), nrow(Lev))
    list(Validation = p[seq_len(nrow(xva))], Prospective = p[nrow(xva) + seq_len(nrow(xpr))])
  }
  rv <- pats_prob(api$predict(handle$key, ctx$X_test), n_val); rp <- pats_prob(api$predict(handle$key, ctx$X_cohort), n_pro)
  message("核对：用原196例重新拟合，检查能否复现冻结预测……")
  r0 <- refit(S$x7$Training, S$y$Training, S$x7$Validation, S$x7$Prospective)
  audit <- data.frame(Check = c("Frozen_reload_Validation84", "Frozen_reload_Prospective58",
    "Refit_original196_Validation84", "Refit_original196_Prospective58"),
    MaxAbsDifference = c(max(abs(rv - S$p0$Validation)), max(abs(rp - S$p0$Prospective)),
      max(abs(r0$Validation - S$p0$Validation)), max(abs(r0$Prospective - S$p0$Prospective))), Tolerance = 1e-5)
  audit$Pass <- audit$MaxAbsDifference <= audit$Tolerance
  if (!all(audit$Pass)) stop("冻结模型重载或原196例重新拟合未能复现冻结预测（最大差=", signif(max(audit$MaxAbsDifference), 4),
    "）。请核对Python环境、设备和checkpoint；不继续做敏感性分析。", call. = FALSE)
  message("核对通过（最大差=", signif(max(audit$MaxAbsDifference), 3), "）。")

  # 各分析的预测概率
  pred <- list(primary = S$p0, exclude = S$p0)
  keep <- list(primary = list(Validation = rep(TRUE, n_val), Prospective = rep(TRUE, n_pro)))
  keep$exclude <- list(Validation = !masks$Validation$patient, Prospective = !masks$Prospective$patient)
  message("完整病例分析……")
  ktr <- !masks$Training$patient
  pred$cc <- refit(S$x7$Training[ktr, , drop = FALSE], S$y$Training[ktr], S$x7$Validation, S$x7$Prospective)
  keep$cc <- keep$exclude
  stopifnot(all(keep$exclude$Prospective), all(keep$cc$Prospective),
    identical(pred$exclude$Prospective, pred$primary$Prospective))
  values <- list(); n_sets <- c(cc = 1L); failed <- character(0); failed_details <- list()
  for (j in seq_along(cfg$methods)) {
    mth <- cfg$methods[j]
    message("重新插补并预测：", SI_ANALYSES$Label_CN[SI_ANALYSES$Key == mth], "……")
    res <- tryCatch({
      if (mth == "native") {
        x <- lapply(names(S$x7), function(ch) { d <- S$x7[[ch]]; for (v in intersect(f, cols)) d[[v]][masks[[ch]]$cell[, v]] <- NA_real_; d })
        names(x) <- names(S$x7)
        list(pred = refit_native(x$Training, S$y$Training, x$Validation, x$Prospective), sets = NULL, n = 1L)
      } else {
        sets <- si_impute(mth, holed$Training, holed$Validation, holed$Prospective, cfg, seed + j)
        ps <- lapply(sets, function(cmp) { x <- si_apply(S, masks, cmp); refit(x$Training, S$y$Training, x$Validation, x$Prospective) })
        list(pred = list(Validation = rowMeans(do.call(cbind, lapply(ps, `[[`, "Validation"))),
          Prospective = rowMeans(do.call(cbind, lapply(ps, `[[`, "Prospective")))), sets = sets, n = length(sets))
      }
    }, error = function(e) {
      failed_details[[length(failed_details) + 1L]] <<- data.frame(
        Analysis = SI_ANALYSES$ID[SI_ANALYSES$Key == mth], Method = mth,
        Reason = conditionMessage(e), stringsAsFactors = FALSE)
      warning("方法 ", mth, " 无法评价，已记录原因：", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (is.null(res)) { failed <- c(failed, mth); next }
    pred[[mth]] <- res$pred; keep[[mth]] <- keep$primary; n_sets[mth] <- res$n
    if (is.null(res$sets)) next
    # 记录重新插补的数值（多重插补取各套均值）
    for (ch in names(S$full)) for (v in cols) {
      i <- which(masks[[ch]]$cell[, v]); if (!length(i)) next
      val <- rowMeans(do.call(cbind, lapply(res$sets, function(cmp) cmp[[ch]][[v]][i])))
      values[[length(values) + 1L]] <- data.frame(Cohort = ch, SourceRow = S$source_rows[[ch]][i], Variable = v,
        Model_Input = v %in% f, Method = mth, Dataset_Value = num[[ch]][[v]][i], Reimputed_Value = val, stringsAsFactors = FALSE)
    }
  }
  values <- if (length(values)) do.call(rbind, values) else data.frame(Cohort = character(0), SourceRow = integer(0),
    Variable = character(0), Model_Input = logical(0), Method = character(0), Dataset_Value = numeric(0), Reimputed_Value = numeric(0))

  # 性能表
  rows <- list(); k <- 0L
  for (ch in c("Validation", "Prospective")) {
    y <- S$y[[ch]]; p0 <- S$p0[[ch]]; imp <- masks[[ch]]$patient; base <- si_metrics(y, p0, thr)
    for (a in seq_len(nrow(SI_ANALYSES))) {
      key <- SI_ANALYSES$Key[a]; if (is.null(pred[[key]])) next
      k <- k + 1L; p1 <- pred[[key]][[ch]]; kp <- keep[[key]][[ch]]
      m <- si_metrics(y[kp], p1[kp], thr)
      dl <- if (key == "primary") c(0, 0) else si_boot_delta(y, p0, p1, kp, B, seed + 100L * k)
      matched0 <- si_auc(y[kp],p0[kp])
      matched_ci <- if(key=="primary" || identical(p1[kp],p0[kp])) c(0,0) else
        si_boot_delta(y[kp],p0[kp],p1[kp],rep(TRUE,sum(kp)),B,seed+100L*k+1L)
      rows[[k]] <- cbind(data.frame(Cohort = ch, Analysis = SI_ANALYSES$ID[a], Label = SI_ANALYSES$Label[a],
        Label_CN = SI_ANALYSES$Label_CN[a], Context_Refitted = SI_ANALYSES$Refit[a],
        Imputed_Datasets = if (key %in% names(n_sets)) n_sets[[key]] else NA_integer_,
        N_Imputed_In_Cohort = sum(imp), N_Excluded = sum(!kp), stringsAsFactors = FALSE), m,
        data.frame(Delta_AUC = m$AUC - base$AUC, Delta_Lower = dl[1], Delta_Upper = dl[2],
          Comparison_Population = if(all(kp)) "Same full cohort" else "Selected subset versus full primary cohort",
          Delta_AUC_Same_Patients=m$AUC-matched0, Delta_Same_Lower=matched_ci[1], Delta_Same_Upper=matched_ci[2],
          Reclassified = sum((p1[kp] >= thr) != (p0[kp] >= thr)),
          MaxAbsDiff_Imputed_Patients = if (any(kp & imp)) max(abs(p1 - p0)[kp & imp]) else NA_real_,
          MaxAbsDiff_Measured_Patients = if (any(kp & !imp)) max(abs(p1 - p0)[kp & !imp]) else NA_real_,
          Misclassified_Among_Imputed = if (any(kp & imp)) sum(((p1 >= thr) != (y == 1L))[kp & imp]) else NA_integer_))
    }
  }
  long <- do.call(rbind, rows); rownames(long) <- NULL
  pp <- long[long$Cohort=="Prospective",,drop=FALSE]
  if(any(pp$N!=58L) || any(pp$N_Excluded!=0L) || any(pp$N_Imputed_In_Cohort!=0L))
    stop("前瞻分析例数/缺失标记异常。所有分析必须为58例、0排除、0插补。",call.=FALSE)
  a0 <- pp[pp$Analysis=="A0",,drop=FALSE]; a1 <- pp[pp$Analysis=="A1",,drop=FALSE]
  checked <- c("N","Events","AUC","AUC_Lower","AUC_Upper","Brier","TP","FP","TN","FN")
  if(!isTRUE(all.equal(unname(as.numeric(unlist(a0[1,checked],use.names=FALSE))), unname(as.numeric(unlist(a1[1,checked],use.names=FALSE))), tolerance=1e-12)))
    stop("前瞻A1须与冻结主分析A0完全一致。",call.=FALSE)
  fmt <- data.frame(Cohort = long$Cohort, Analysis = long$Analysis, Method = long$Label,
    `N (complete success)` = sprintf("%d (%d)", long$N, long$Events), Excluded = long$N_Excluded,
    `AUC (95% CI)` = si_ci(long$AUC, long$AUC_Lower, long$AUC_Upper),
    `Difference in AUC vs primary (95% CI)` = ifelse(long$Analysis == "A0", "Reference",
      ifelse(is.finite(long$Delta_Lower), sprintf("%+.3f (%+.3f to %+.3f)", long$Delta_AUC, long$Delta_Lower, long$Delta_Upper),
        sprintf("%+.3f", long$Delta_AUC))),
    `Difference in AUC on same patients (95% CI)` = sprintf("%+.3f (%+.3f to %+.3f)",long$Delta_AUC_Same_Patients,long$Delta_Same_Lower,long$Delta_Same_Upper),
    `Sensitivity (95% CI)` = si_pct(long$TP, long$TP + long$FN, long$Sensitivity_Lower, long$Sensitivity_Upper),
    `Specificity (95% CI)` = si_pct(long$TN, long$TN + long$FP, long$Specificity_Lower, long$Specificity_Upper),
    `PPV (95% CI)` = si_pct(long$TP, long$TP + long$FP, long$PPV_Lower, long$PPV_Upper),
    `NPV (95% CI)` = si_pct(long$TN, long$TN + long$FN, long$NPV_Lower, long$NPV_Upper),
    `Brier score` = si_f(long$Brier), `Calibration slope` = si_f(long$Calibration_Slope, 2),
    Misclassified = long$Misclassified, `Reclassified vs primary` = long$Reclassified,
    `Largest change in probability, imputed patients` = si_f(long$MaxAbsDiff_Imputed_Patients),
    check.names = FALSE, stringsAsFactors = FALSE)

  # 逐例预测
  ind <- do.call(rbind, lapply(c("Validation", "Prospective"), function(ch) {
    d <- data.frame(Cohort = ch, CohortRow = seq_along(S$y[[ch]]), SourceRow = S$source_rows[[ch]], Actual = S$y[[ch]],
      Has_Imputed_Values = masks[[ch]]$patient, N_Imputed_Model_Inputs = rowSums(masks[[ch]]$cell[, intersect(f, cols), drop = FALSE]),
      stringsAsFactors = FALSE)
    for (key in names(pred)) if (key != "exclude") d[[paste0("P_", key)]] <- pred[[key]][[ch]]
    d
  }))
  # 重新插补值与数据集现有值的一致性（现用方法能否复现数据集中的数值）
  agree <- if (!nrow(values)) data.frame(Method = character(0)) else do.call(rbind, lapply(split(values, values$Method), function(z) {
    r <- z$Reimputed_Value / z$Dataset_Value
    data.frame(Method = z$Method[1], N_Cells = nrow(z),
      Spearman_vs_Dataset = suppressWarnings(stats::cor(z$Reimputed_Value, z$Dataset_Value, method = "spearman")),
      Median_Ratio_to_Dataset = stats::median(r), Ratio_P10 = stats::quantile(r, .1, names = FALSE),
      Ratio_P90 = stats::quantile(r, .9, names = FALSE), Share_Within_1pct = mean(abs(r - 1) <= .01), stringsAsFactors = FALSE)
  }))
  cells <- do.call(rbind, lapply(names(masks), function(ch) data.frame(Cohort = ch, Patients_With_Imputed_Model_Inputs = sum(masks[[ch]]$patient),
    Patients_With_Any_Imputed_Cell = sum(rowSums(masks[[ch]]$cell) > 0), t(colSums(masks[[ch]]$cell)), check.names = FALSE)))

  # 森林图保留全部13项分析；无可用结果的行明确注明，不填入NRMSE或虚构AUROC。
  d <- long[, c("Cohort", "Analysis", "Label", "AUC", "AUC_Lower", "AUC_Upper")]
  for (ch in c("Validation", "Prospective")) {
    absent <- SI_ANALYSES[!SI_ANALYSES$ID %in% d$Analysis[d$Cohort == ch], , drop = FALSE]
    if (nrow(absent)) d <- rbind(d, data.frame(Cohort = ch, Analysis = absent$ID, Label = absent$Label,
      AUC = NA_real_, AUC_Lower = NA_real_, AUC_Upper = NA_real_, stringsAsFactors = FALSE))
  }
   lv <- rev(unique(sprintf("%s  %s", SI_ANALYSES$ID, SI_ANALYSES$Label)))
  d$Row <- factor(sprintf("%s  %s", d$Analysis, d$Label), levels = lv)
  d$CohortF <- factor(d$Cohort, levels = c("Validation", "Prospective"), labels = c("Validation cohort", "Prospective cohort"))
  d$Kind <- ifelse(d$Analysis == "A0", "Primary", "Sensitivity")
  d$Txt <- ifelse(is.finite(d$AUC), si_ci(d$AUC, d$AUC_Lower, d$AUC_Upper),
    ifelse(d$Analysis %in% SI_ANALYSES$ID[SI_ANALYSES$Key %in% failed], "Not estimable", "Not evaluated"))
  ref <- d[d$Analysis == "A0", c("CohortF", "AUC")]
  fig <- ggplot2::ggplot(d, ggplot2::aes(y = Row)) +
    ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = AUC), linetype = "22", colour = "grey35", linewidth = .4) +
    ggplot2::geom_segment(ggplot2::aes(x = AUC_Lower, xend = AUC_Upper, yend = Row), linewidth = .6, colour = "grey25", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = AUC, shape = Kind, fill = Kind), size = 2.8, colour = "black", stroke = .4, na.rm = TRUE) +
    ggplot2::geom_text(ggplot2::aes(x = 1.02, label = Txt), hjust = 0, size = 2.9) +
    ggplot2::scale_shape_manual(values = c(Primary = 23, Sensitivity = 21), name = NULL) +
    ggplot2::scale_fill_manual(values = c(Primary = "#B2182B", Sensitivity = "grey35"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq(.5, 1, .1)) +
    ggplot2::coord_cartesian(xlim = c(floor(min(c(d$AUC_Lower, .6), na.rm = TRUE) * 10) / 10, 1), clip = "off") +
    ggplot2::facet_wrap(~CohortF, nrow = 1) +
    ggplot2::labs(x = "AUC (95% confidence interval)", y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
      legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold"),
      axis.text.y = ggplot2::element_text(colour = "black", hjust = 0), axis.text.x = ggplot2::element_text(colour = "black"),
      panel.spacing = grid::unit(78, "pt"), plot.margin = ggplot2::margin(6, 82, 6, 6))

  out <- cfg$run_dir
  message("本次结果写入：", out)
  dir.create(file.path(out, "figures"), showWarnings = FALSE)
  dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(file.path(out, "figures", "Fig_Sensitivity_Imputation_AUC.pdf"), fig, width = 14, height = 7.2, units = "in", device = dev, bg = "white")
  ggplot2::ggsave(file.path(out, "figures", "Fig_Sensitivity_Imputation_AUC.png"), fig, width = 14, height = 7.2, units = "in", dpi = as.integer(cfg$dpi), bg = "white")
  si_csv(audit, file.path(out, "00_Frozen_Reload_and_Refit_Audit.csv"))
  si_csv(fmt, file.path(out, "01_Sensitivity_Table_Formatted.csv"))
  si_csv(long, file.path(out, "02_Sensitivity_Table_Numeric.csv"))
  si_csv(ind, file.path(out, "03_Individual_Predictions_By_Method.csv"))
  si_csv(values, file.path(out, "04_Reimputed_Values.csv"))
  si_csv(agree, file.path(out, "05_Agreement_With_Dataset_Values.csv"))
  si_csv(cells, file.path(out, "06_Imputed_Cells_By_Cohort.csv"))
  status <- SI_ANALYSES[, c("ID", "Key", "Label")]
  status$Status <- ifelse(status$Key %in% names(pred), "Completed",
    ifelse(status$Key %in% failed, "Not estimable", "Not evaluated"))
  status$Imputed_Datasets <- unname(n_sets[match(status$Key, names(n_sets))])
  si_csv(status, file.path(out, "07_Method_Status.csv"))
  failed_table <- if (length(failed_details)) do.call(rbind, failed_details) else
    data.frame(Analysis = character(0), Method = character(0), Reason = character(0))
  si_csv(failed_table, file.path(out, "08_Failed_Methods.csv"))

  bagline <- if ("bag" %in% agree$Method) sprintf("  bagged trees重新插补值与数据集现有值：Spearman %.3f，比值中位数 %.3f（P10–P90 %.3f–%.3f），相差≤1%%的单元格占 %.0f%%。",
    agree$Spearman_vs_Dataset[agree$Method == "bag"], agree$Median_Ratio_to_Dataset[agree$Method == "bag"],
    agree$Ratio_P10[agree$Method == "bag"], agree$Ratio_P90[agree$Method == "bag"], 100 * agree$Share_Within_1pct[agree$Method == "bag"]) else NULL
  readme <- c("PA研究：插补相关的敏感性分析",
    paste0("脚本版本：", SI_VERSION), paste0("生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "；输出文件夹：", out),
    paste0("冻结模型接口：", boot_script), paste0("主分析RDS：", S$main),
    paste0("原始数据：", S$dev_csv, "；", S$pro_csv),
    paste0("开发队列原始缺失信息文件：", if (use_files) paste(noimp, collapse = "；") else "未使用"),
    "分组：冻结RDS中196/84患者行号。开发结局不变；前瞻使用完整CSV的30例Yes标签，全部58例保留。",
    paste0("Python：",api$selection$path,"；安装/加载tabpfn=9.1.0；冻结环境差异：",paste(api$selection$differences,collapse=",")),
    if (length(failed)) paste0("运行失败而跳过的方法：", paste(failed, collapse = "、")) else NULL,
    paste0("插补患者判定依据：", attr(masks, "rule")),
    sprintf("锁定阈值 %.10f；bootstrap %d 次；种子 %d；kNN k=%d；mice m=%d、maxit=%d", thr, B, seed, as.integer(cfg$knn_k),
      as.integer(cfg$mice_m), as.integer(cfg$mice_maxit)),
    paste0("插补模型使用的列（", length(cand), "列）：", paste(cand, collapse = ", ")),
    paste0("还原为缺失的列：", paste(cols, collapse = ", "), "；其中模型输入：", paste(intersect(f, cols), collapse = ", ")), "",
    "【模型输入含插补值的患者】",
    sprintf("  %s：%d 例", c("训练", "验证", "前瞻"), vapply(masks, function(z) sum(z$patient), numeric(1))), "",
    "【结果】",
    sprintf("  %s %s %s：n=%d，AUC %s，差值 %s，误判 %d，与主分析分类不同 %d 例", long$Cohort, long$Analysis, long$Label_CN, long$N,
      si_ci(long$AUC, long$AUC_Lower, long$AUC_Upper), ifelse(long$Analysis == "A0", "参照",
        ifelse(is.finite(long$Delta_Lower), sprintf("%+.3f（%+.3f 至 %+.3f）", long$Delta_AUC, long$Delta_Lower, long$Delta_Upper), sprintf("%+.3f", long$Delta_AUC))),
      long$Misclassified, long$Reclassified), "",
    "【现用方法能否复现数据集中的插补值】", bagline,
    "  开发队列主分析CSV已完成袋装树插补，前瞻58例为完整实测数据。若开发队列重新插补值与现有值差别明显，",
    "  仅说明本次重新插补没有完全复现现有数值。请结合原始插补记录、种子、预测变量、参数及包版本核实原因；",
    "  不能仅凭重新插补值不同，判定原插补流程使用了验证/前瞻信息。", "",
    "【怎么读】",
    "  A1仅在验证集中排除原始模型输入缺失者，前瞻A1与A0完全一致；A2-A12沿用同一V2权重、超参数及锁定阈值。",
    "  所有前瞻方案均为58例完整实测输入；A2-A12可因开发队列训练数据及其预处理改变而产生不同预测。",
    "  Delta_AUC比较该分析与全队列A0；验证集A1/A2含评估人群组成变化，前瞻始终比较同一58例。",
    "  Delta_AUC_Same_Patients在相同评估患者中比较该方法与冻结预测；对应区间为患者配对bootstrap。",
    "  区间包含0不等于证明等效，应结合区间宽度、点估计及其他性能指标判断。",
    "  多重插补平均各套预测概率，不是对性能指标作Rubin合并；bootstrap反映评估患者抽样，不涵盖完整训练流程的不确定性。",
    "  mice仅使用训练行估计插补关系；初始化缺失值取训练中位数，不用结局，不由验证/前瞻数据选择常量/共线变量。",
    "  A9贝叶斯回归采用mice norm，m=20；A10线性回归采用norm.predict，m=1；A11仅用训练集均值。",
    "  A12采用missRanger(pmm.k=0)，仅训练集拟合，保留森林用于验证集；前瞻完整实测数据不改动。",
    "  A9-A12与NRMSE实验中的方法同名，但这里评价真实缺失输入处理后模型的AUROC，不遮蔽实测值。",
    "  原始尺度回归可能产生非正激素值；这种情况记录为Not estimable，不强行取log、不截断、不选择性丢弃插补套数。",
    "  RF single采用100棵树；MICE-RF沿用既有mice默认树数量，两者不仅插补套数不同。",
    "  07_Method_Status.csv记录13项分析状态；08_Failed_Methods.csv记录无结果方法及具体原因。",
    "  A3不做任何插补：对数和标准化只用实测值计算，缺失值以NaN交给TabPFN。", "",
    "【输出文件】",
    "  01_Sensitivity_Table_Formatted.csv：稿件用表；02：全部数值；03：逐例在各方法下的预测概率",
    "  04_Reimputed_Values.csv：各方法重新插补的数值与数据集现有值；05：两者一致性；06：各队列插补单元格数",
    "  00_Frozen_Reload_and_Refit_Audit.csv：冻结预测复现核对；figures/Fig_Sensitivity_Imputation_AUC")
  writeLines(readme, file.path(out, "README_Sensitivity_Imputation.txt"), useBytes = TRUE)
  R <- list(failed_methods = failed, method_status = status, failed_details = failed_table, long = long, formatted = fmt, individual = ind, values = values, agreement = agree, cells = cells, audit = audit,
    threshold = thr, config = cfg, versions = api$versions, python_selection = api$selection, outcome_label_audit = S$label_audit)
  saveRDS(R, file.path(out, "Sensitivity_Imputation_Results.rds"), version = 3)
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(out, "Run_SessionInfo.txt"), useBytes = TRUE)

  cat("\n插补敏感性分析汇总：\n")
  print(fmt[, c("Cohort", "Analysis", "Method", "N (complete success)", "AUC (95% CI)",
    "Difference in AUC vs primary (95% CI)", "Misclassified", "Reclassified vs primary")], row.names = FALSE)
  if (!is.null(bagline)) cat("\n", bagline, "\n", sep = "")
  if (interactive()) print(fig)
  message(sprintf("完成，用时%.1f分钟。全部输出：%s", as.numeric(difftime(Sys.time(), t0, units = "mins")), out))
  attr(R, "output_dir") <- out
  invisible(R)
}

# 设置options(si.autorun = FALSE)后再source则只加载函数、不运行
if (isTRUE(getOption("si.autorun", TRUE))) PA_SI <- si_start()
