# =============================================================================
# Frozen TabPFN V2, Top7, Validation84: PDP / ICE / H / paired bootstrap
# 完整独立脚本；直接 source(file.choose(), encoding="UTF-8")。
# 首先选择上一轮 TabPFN_Validation84_ThreeVariable_PDP_Results.rds。
# 本文件已包含原三变量PDP脚本的冻结加载/预处理函数，无须source旧脚本。
# 原生冻结模型及其 TabPFN_bundle.rds 仍须存在；不训练、不调参、不改阈值。
#
# 可选路径及运行设置（在source之前设置）：
# options(pa.pdpnext.previous_rds="/原PDP目录/TabPFN_Validation84_ThreeVariable_PDP_Results.rds",
#   pa.pdpnext.bundle_rds="/原models目录/TabPFN_bundle.rds",
#   pa.pdpnext.python="/path/to/study-python/bin/python",
#   pa.pdpnext.output="",                 # 空值新建目录；重用该目录可断点续跑
#   pa.pdpnext.background="auto",          # RStudio使用独立Jobs，避免已加载Python冲突
#   pa.pdpnext.bootstrap_B=2000L,
#   pa.pdpnext.bootstrap_seed=20261023L,
#   pa.pdpnext.query_batch=512L,
#   pa.pdpnext.compute_threeway=TRUE,
#   pa.pdpnext.export_long_csv=TRUE)
# source(file.choose(), encoding="UTF-8")
#
# RStudio后台完成后：
# a <- pan_read_background(PA_TABPFN_PDP_NEXT_JOB)
# a$H$total_summary
# a$H$pair_summary
# a$threeway$anchor_contrasts
# a$surrogates$summary
#
# 已完成后重算bootstrap/重绘，不查询TabPFN：
# options(pa.pdpnext.autorun=FALSE)
# source(file.choose(), encoding="UTF-8")
# a <- pan_reanalyse("/本次输出目录", B=2000L, seed=20261023L)
#
# 方法要点：
# * 1D：仅替换1列，其余6列保留患者值；11个P5-P95分位点，P50为cICE基准。
# * 2D：仅替换18-OHF和18-OXOF，其余5列保留患者值。
# * logit PDP = mean_i(qlogis(p_i))，不使用 qlogis(mean_i(p_i)) 替代。
# * 旧三变量网格完全复用原坐标，核对平均概率，并保存逐例概率矩阵。
# * 同一个bootstrap患者权重用于所有曲面及所有配对差值。
# * H在84个实际观测位置上评估；单变量和互补集复用查询矩阵的列/行均值。
# * H的bootstrap同步重抽参考和评价两轴，并重算中心化与分母。
# * H可超过1，不截断；近零分母标记NA；区间不作为交互P值。
# * 区间为固定模型、固定网格下的点态百分位区间，不含训练过程不确定性。
# * 7维支持度：训练参数标准化后的对数特征空间kNN距离诊断，非密度证明。
# * 图中的二维凸包仅表示二维覆盖，不能保证三维或七维人工组合有支撑。
# * 全流程只使用概率，不使用分类阈值；不把解释结果当作因果或生物学协同证据。
#
# 方法原文：Friedman & Popescu (2008), Annals of Applied Statistics 2:916-954,
# DOI:10.1214/07-AOAS148，第8.1节，式40、44、45；第8.2节讨论相关变量。
# Goldstein et al. (2015), JCGS 24:44-65，Individual Conditional Expectation。
# =============================================================================

PAN_VERSION <- "2026-10-23-validation84-pdp-ice-h-v1"
PAN_FEATURE_SET <- c("A18OHF","A18OXOF","A18OH11DOX","T","A18OHB",
                     "Cortisone","Androstenedione")
PAN_LABELS <- c(A18OHF="18-OHF", A18OXOF="18-OXOF", A18OH11DOX="18-OH-DOC",
                T="T", A18OHB="18-OHB", Cortisone="Cortisone",
                Androstenedione="Androstenedione")

# Frozen adapter reused from the original ThreeVariable_PDP_Complete.R.
pan_numeric <- function(d, features) {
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

pan_bake <- function(prep, x) {
  d <- pan_numeric(x, prep$features)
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

pan_hash <- function(x) {
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f)); saveRDS(x, f, version = 3)
  unname(tools::md5sum(f))
}
pan_atomic <- function(x, path) {
  f <- paste0(path, ".tmp"); saveRDS(x, f, version = 3)
  if (file.exists(path)) unlink(path)
  if (!file.rename(f, path)) stop("无法保存：", path)
}
pan_json <- function(x) {
  if (is.character(x) && length(x) == 1L && nzchar(x)) jsonlite::fromJSON(x) else x
}

PAN_PYTHON <- r"---(
import os, sys, json, gc, hashlib, uuid
import importlib.metadata as md
import numpy as np
_pa_next_models = {}
_pa_next_hashes = {}
_pa_next_locked_path = None
_pa_next_locked_hash = None

def pa_next_check(threads=1):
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

def pa_next_info(clf):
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
    digest = _pa_next_hashes.get(key)
    if digest is None:
        h = hashlib.sha256()
        with open(path, 'rb') as stream:
            for block in iter(lambda: stream.read(1048576), b''): h.update(block)
        digest = h.hexdigest()
        _pa_next_hashes[key] = digest
    return dict(model_version='V2', package_version=md.version('tabpfn'), path=path,
        sha256=digest, n_estimators=int(clf.n_estimators),
        architecture=[type(c).__name__ for c in configs])

def pa_next_load(path, device, expected_hash):
    global _pa_next_locked_path, _pa_next_locked_hash
    from tabpfn.model_loading import load_fitted_tabpfn_model
    clf = load_fitted_tabpfn_model(path, device=device)
    info = pa_next_info(clf)
    if info['sha256'] != expected_hash:
        raise RuntimeError('Frozen V2 checkpoint SHA-256 differs from the original run.')
    _pa_next_locked_path, _pa_next_locked_hash = info['path'], info['sha256']
    key = str(uuid.uuid4()); _pa_next_models[key] = clf
    return json.dumps(dict(key=key, info=info))

def pa_next_predict(key, x):
    from threadpoolctl import threadpool_limits
    clf = _pa_next_models[key]
    hit = np.where(np.asarray(clf.classes_) == 1)[0]
    if len(hit) != 1: raise RuntimeError('Positive class 1 is missing or ambiguous.')
    with threadpool_limits(limits=1):
        p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64))[:, hit[0]], dtype=float)
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid TabPFN probability.')
    return np.clip(p, 0, 1)

def pa_next_drop(key):
    _pa_next_models.pop(key, None); gc.collect()
    if 'torch' in sys.modules:
        import torch
        if torch.cuda.is_available(): torch.cuda.empty_cache()
)---"

pan_python_api <- function(ctx) {
  cfg <- ctx$config
  Sys.setenv(TABPFN_DISABLE_TELEMETRY = "1", TABPFN_NO_BROWSER = "1")
  if (!reticulate::py_available(initialize = FALSE)) {
    Sys.setenv(RETICULATE_PYTHON = cfg$python)
    reticulate::use_python(cfg$python, required = TRUE)
  }
  reticulate::py_run_string(PAN_PYTHON)
  versions <- jsonlite::fromJSON(reticulate::py$pa_next_check(cfg$threads))
  core <- intersect(c("tabpfn", "torch", "scikit-learn", "numpy", "pandas", "scipy", "python_version"), names(ctx$python_record))
  mismatch <- core[!vapply(core, function(nm) identical(as.character(versions[[nm]]),
                                                     as.character(ctx$python_record[[nm]])), logical(1))]
  if (length(mismatch) && isTRUE(cfg$strict_versions))
    stop("当前Python核心版本与冻结记录不一致：", paste(mismatch, collapse = ", "),
      "。请使用原17模型环境；或明确设置pa.pdpnext.strict_versions=FALSE并报告该差异。")
  list(versions = versions, version_mismatches = mismatch,
    load = function(path, hash) jsonlite::fromJSON(reticulate::py$pa_next_load(path, cfg$device, hash)),
    predict = function(key, x) as.numeric(reticulate::py$pa_next_predict(key, x)),
    drop = function(key) invisible(reticulate::py$pa_next_drop(key)))
}

pan_prob <- function(p,n) {
  p<-as.numeric(p)
  if(length(p)!=n||any(!is.finite(p))||any(p < -1e-7|p > 1+1e-7))stop("冻结预测概率长度/数值非法。")
  pmax(0,pmin(1,p))
}
pan_chunks <- function(predict_fun,X,batch) {
  X<-as.matrix(X);n<-nrow(X)
  if(!n)return(numeric())
  out<-numeric(n)
  for(start in seq.int(1L,n,by=batch)) {
    ix<-seq.int(start,min(start+batch-1L,n));out[ix]<-pan_prob(predict_fun(X[ix,,drop=FALSE]),length(ix))
  }
  out
}

pan_config <- function() {
  op <- function(n,d) getOption(paste0("pa.pdpnext.",n),d)
  cfg <- list(previous_rds=op("previous_rds",""), bundle_rds=op("bundle_rds",""),
    python=op("python",""), output=op("output",""), device=op("device",NULL),
    threads=op("threads",1L), strict_versions=op("strict_versions",TRUE),
    install_r=op("install_r",TRUE), background=op("background","auto"),
    query_batch=op("query_batch",512L), target_block=op("target_block",12L),
    checkpoint_every=op("checkpoint_every",5L), grid_n=op("grid_n",11L),
    grid_probs=op("grid_probs",c(.05,.95)), bootstrap_B=op("bootstrap_B",2000L),
    bootstrap_seed=op("bootstrap_seed",20261023L), logit_eps=op("logit_eps",1e-6),
    support_k=op("support_k",1L), support_quantile=op("support_quantile",.95),
    compute_threeway=op("compute_threeway",TRUE), export_long_csv=op("export_long_csv",TRUE),
    self_test=op("self_test",TRUE), make_png=op("make_png",TRUE), dpi=op("dpi",400L),
    reload_tolerance=1e-5, batch_tolerance=1e-5, denominator_tol=1e-12)
  for (nm in c("previous_rds","bundle_rds","python","output"))
    if (!is.character(cfg[[nm]]) || length(cfg[[nm]])!=1L || is.na(cfg[[nm]])) stop(nm,"必须为字符串。")
  for (nm in c("query_batch","target_block","checkpoint_every","grid_n","bootstrap_B",
               "bootstrap_seed","support_k","threads","dpi")) {
    x<-cfg[[nm]]
    if (!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<1||x!=as.integer(x)) stop(nm,"必须为正整数。")
    cfg[[nm]]<-as.integer(x)
  }
  if(cfg$grid_n<3L||cfg$grid_n>51L||cfg$bootstrap_B<100L||cfg$dpi<72L)
    stop("grid_n须为3-51，bootstrap_B至少100（正式分析建议2000），dpi至少72。")
  if(!is.numeric(cfg$grid_probs)||length(cfg$grid_probs)!=2L||
     any(!is.finite(cfg$grid_probs))||cfg$grid_probs[1]<0||cfg$grid_probs[2]>1||
     cfg$grid_probs[1]>=cfg$grid_probs[2]) stop("grid_probs须为有效递增的分位范围。")
  if(!is.numeric(cfg$logit_eps)||length(cfg$logit_eps)!=1L||!is.finite(cfg$logit_eps)||
     cfg$logit_eps<=0||cfg$logit_eps>=.01) stop("logit_eps须在0与0.01之间。")
  if(!is.numeric(cfg$support_quantile)||length(cfg$support_quantile)!=1L||
     !is.finite(cfg$support_quantile)||cfg$support_quantile<=0||cfg$support_quantile>1)
    stop("support_quantile须在0与1之间。")
  for(nm in c("strict_versions","install_r","compute_threeway","export_long_csv","self_test","make_png"))
    if(!is.logical(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]])) stop(nm,"须为TRUE/FALSE。")
  if(!identical(cfg$background,"auto")&&!identical(cfg$background,TRUE)&&!identical(cfg$background,FALSE))
    stop("background须为auto、TRUE或FALSE。")
  cfg
}

pan_packages <- function(install=TRUE) {
  pk<-c("jsonlite","reticulate");missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)&&install) utils::install.packages(missing,repos="https://cloud.r-project.org")
  missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("请安装R包：",paste(missing,collapse=", "))
  if(utils::packageVersion("reticulate")<"1.41.0") stop("需要reticulate>=1.41.0；不自动升级Python包。")
}

pan_choose <- function(path,prompt,pattern="\\.rds$") {
  if(!nzchar(path)||!file.exists(path)) {
    if(!interactive()) stop(prompt," 请在source前设置相应pa.pdpnext路径选项。",call.=FALSE)
    message(prompt);path<-file.choose()
  }
  path<-normalizePath(path.expand(path),winslash="/",mustWork=TRUE)
  if(!grepl(pattern,path,ignore.case=TRUE)) stop(prompt,call.=FALSE)
  path
}

pan_log <- function(cfg,...) {
  txt<-paste0(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"  ",paste0(...,collapse=""))
  message(txt)
  if(dir.exists(cfg$output))cat(txt,"\n",file=file.path(cfg$output,"Run_log.txt"),append=TRUE)
}
pan_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")
pan_logit <- function(p,eps) {
  out<-p;out[]<-pmin(1-eps,pmax(eps,p)) # 保留矩阵维度与患者/网格名称
  stats::qlogis(out)
}
pan_ci <- function(x) {
  x<-x[is.finite(x)]
  if(!length(x)) return(c(Lower=NA_real_,Upper=NA_real_))
  setNames(as.numeric(stats::quantile(x,c(.025,.975),names=FALSE,type=7)),c("Lower","Upper"))
}

pan_prepare <- function(cfg=pan_config(),previous=NULL) {
  pan_packages(cfg$install_r)
  if(is.null(previous)&&!nzchar(cfg$previous_rds)&&
     exists("PA_TABPFN_PDP3D",envir=.GlobalEnv,inherits=FALSE))
    previous<-get("PA_TABPFN_PDP3D",envir=.GlobalEnv)
  if(is.null(previous)) {
    if(dir.exists(cfg$previous_rds))cfg$previous_rds<-file.path(cfg$previous_rds,
      "TabPFN_Validation84_ThreeVariable_PDP_Results.rds")
    cfg$previous_rds<-pan_choose(cfg$previous_rds,
      "请选择上一轮TabPFN_Validation84_ThreeVariable_PDP_Results.rds（不是主分析总RDS）。")
    previous<-readRDS(cfg$previous_rds)
  }
  old<-previous
  if(!is.list(old)||!identical(old$cohort,"Validation")||length(old$N)!=1L||old$N!=84L||
     is.null(old$raw_validation)||is.null(old$prep)||is.null(old$model_info)||is.null(old$groups))
    stop("不是匹配的Validation84三变量PDP结果。")
  features<-as.character(old$features)
  if(length(features)!=7L||anyDuplicated(features)||!setequal(features,PAN_FEATURE_SET))
    stop("上一轮结果的7个变量不匹配。")
  if(!identical(old$model_info$model_version,"V2")||!identical(old$model_info$package_version,"9.1.0"))
    stop("必须使用原TabPFN V2 / tabpfn9.1.0结果。")
  ref<-pan_numeric(old$raw_validation,features)
  ids<-as.integer(old$source_rows);expected<-as.numeric(old$original_validation_probability)
  if(nrow(ref)!=84L||length(ids)!=84L||anyNA(ids)||anyDuplicated(ids)||
     length(expected)!=84L||any(!is.finite(expected)))stop("84例参考患者或冻结预测不完整。")
  if(length(old$validation_probability)!=84L||
     max(abs(as.numeric(old$validation_probability)-expected))>cfg$reload_tolerance)
    stop("上一轮保存的重载概率与原预测不一致。")
  bundle_path<-cfg$bundle_rds
  if(!nzchar(bundle_path)||!file.exists(bundle_path)) {
    candidates<-c(if(length(old$config$model_dir)==1L&&nzchar(old$config$model_dir))
        file.path(old$config$model_dir,"TabPFN_bundle.rds"),
      if(length(old$parent_result)==1L)file.path(dirname(old$parent_result),
        "02_17Models_CV5x20_ABscore","models","TabPFN_bundle.rds"),
      if(length(old$output_dir)==1L)file.path(dirname(old$output_dir),"models","TabPFN_bundle.rds"),
      if(nzchar(cfg$previous_rds))file.path(dirname(dirname(cfg$previous_rds)),"models","TabPFN_bundle.rds"))
    candidates<-candidates[file.exists(candidates)]
    if(length(candidates))bundle_path<-candidates[1L]
  }
  bundle_path<-pan_choose(bundle_path,"请选择对应的原冻结TabPFN_bundle.rds。","TabPFN_bundle\\.rds$")
  bundle<-readRDS(bundle_path);meta<-bundle$metadata;prep<-bundle$prep
  if(!is.list(meta)||!identical(bundle$fit$model,"TabPFN")||
     !identical(meta$tabpfn_model_version,"V2")||!identical(meta$tabpfn_package_version,"9.1.0")||
     !identical(as.character(meta$features),features)||!identical(as.character(prep$features),features)||
     !identical(meta$fingerprint,old$parent_fingerprint)) stop("冻结bundle版本、变量顺序或主分析指纹不匹配。")
  for(nm in c("features","log_labs","log_columns","median","mean","sd","scale_models"))
    if(is.null(prep[[nm]])||!isTRUE(all.equal(prep[[nm]],old$prep[[nm]],tolerance=1e-12)))
      stop("冻结预处理与上一轮PDP不一致：",nm)
  if(length(meta$training_rows)!=196L||anyDuplicated(meta$training_rows)||
     length(intersect(as.integer(meta$training_rows),ids)))stop("Training196上下文患者记录与Validation84不匹配。")
  hp<-bundle$fit$hp
  if(!is.list(hp)||length(hp$n_estimators)!=1L||hp$n_estimators!=old$model_info$n_estimators)
    stop("冻结n_estimators与原结果不一致。")
  hash<-as.character(meta$tabpfn_weight_sha256)
  if(length(hash)!=1L||!grepl("^[[:xdigit:]]{64}$",hash)||!identical(hash,old$model_info$sha256))
    stop("冻结checkpoint SHA-256与原结果不一致。")
  native_name<-bundle$native_file
  if(!is.character(native_name)||length(native_name)!=1L||!nzchar(native_name))stop("bundle缺少native_file。")
  native<-if(grepl("^(/|[A-Za-z]:[/\\\\])",native_name))native_name else file.path(dirname(bundle_path),native_name)
  if(!file.exists(native))stop("缺少原生冻结TabPFN文件：",native)
  if(!nzchar(cfg$python)) {
    py<-old$versions$python_executable
    if(is.character(py)&&length(py)==1L&&file.exists(py))cfg$python<-py
  }
  if(!nzchar(cfg$python)||!file.exists(path.expand(cfg$python)))
    stop("找不到原Python环境。请设置options(pa.pdpnext.python='/原环境/bin/python')。")
  cfg$python<-path.expand(cfg$python) # 不解析虚拟环境可执行文件的软链接
  if(is.null(cfg$device))cfg$device<-if(length(old$config$device)==1L)old$config$device else "cpu"
  if(!is.character(cfg$device)||length(cfg$device)!=1L||is.na(cfg$device))stop("device须为字符串。")
  if(!nzchar(cfg$output)) {
    base<-if(nzchar(cfg$previous_rds))dirname(cfg$previous_rds)else old$output_dir
    if(length(base)!=1L||!dir.exists(base))base<-getwd()
    cfg$output<-file.path(base,paste0("PDP_ICE_H_Validation84_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  }
  cfg$output<-path.expand(cfg$output)
  if(cfg$support_k>=84L)stop("support_k必须小于84。")
  list(config=cfg,features=features,prep=prep,hp=hp,previous=old,reference=ref,
    source_rows=ids,patient_id=paste0("Validation_SourceRow_",ids),expected=expected,
    X=pan_bake(prep,ref),bundle=bundle,bundle_path=bundle_path,native=native,
    checkpoint_sha256=hash,native_md5=unname(tools::md5sum(native)),python_record=old$versions,
    model_dir=dirname(bundle_path))
}

pan_audit <- function(ctx,predict_fun) {
  cfg<-ctx$config;X<-ctx$X;n<-nrow(X)
  first<-pan_chunks(predict_fun,X,cfg$query_batch)
  q<-unique(round(seq(1,n,length.out=8L)));real<-X[q,,drop=FALSE]
  mixed<-X[rev(q),,drop=FALSE];mixed[,1L]<-real[1L,1L]
  probe<-rbind(real,mixed);p0<-pan_chunks(predict_fun,probe,cfg$query_batch)
  alt<-pan_chunks(predict_fun,probe,7L)
  reverse<-pan_chunks(predict_fun,probe[nrow(probe):1L,,drop=FALSE],cfg$query_batch)[nrow(probe):1L]
  single<-pan_chunks(predict_fun,real,1L)
  again<-pan_chunks(predict_fun,probe,cfg$query_batch)
  d<-data.frame(Check=c("Frozen84_reload","Query_batch_alternative","Query_reversed_order",
    "Single_query_vs_saved","Query_repeat","Real_rows_in_mixed_batch"),
    MaxAbsDifference=c(max(abs(first-ctx$expected)),max(abs(p0-alt)),max(abs(p0-reverse)),
      max(abs(single-ctx$expected[q])),max(abs(p0-again)),max(abs(p0[seq_along(q)]-ctx$expected[q]))),
    Tolerance=c(cfg$reload_tolerance,rep(cfg$batch_tolerance,5L)))
  d$Pass<-d$MaxAbsDifference<=d$Tolerance
  pan_csv(d,file.path(cfg$output,"00_Audit","Frozen_and_QueryBatch_Audit.csv"))
  if(!all(d$Pass))stop("冻结重载或查询批次审计未通过；未开始PDP/ICE/H。请核对原环境和模型。")
  list(table=d,probability=first)
}

pan_support_z <- function(raw,prep) {
  d<-pan_numeric(raw,prep$features)
  if(isTRUE(prep$log_labs)) {
    if(any(as.matrix(d[,prep$log_columns,drop=FALSE])<=0,na.rm=TRUE))stop("支持度诊断遇到非正激素值。")
    d[prep$log_columns]<-lapply(d[prep$log_columns],log)
  }
  for(nm in names(d))d[[nm]][is.na(d[[nm]])]<-prep$median[nm]
  z<-sweep(sweep(as.matrix(d),2,prep$mean[prep$features],"-"),2,prep$sd[prep$features],"/")
  if(any(!is.finite(z)))stop("支持度诊断标准化后出现非有限值。")
  z
}
pan_dist2 <- function(x,y) {
  d<-outer(rowSums(x*x),rowSums(y*y),"+")-2*tcrossprod(x,y)
  d[d<0]<-0;d
}
pan_kdist <- function(d,k) {
  if(k==1L)sqrt(apply(d,1L,min)) else sqrt(apply(d,1L,function(x)sort(x,partial=k)[k]))
}
pan_support <- function(ctx) {
  z<-pan_support_z(ctx$reference,ctx$prep);d<-pan_dist2(z,z);diag(d)<-Inf
  loo<-pan_kdist(d,ctx$config$support_k)
  list(z=z,reference_loo_distance=loo,k=ctx$config$support_k,
    cutoff=as.numeric(stats::quantile(loo,ctx$config$support_quantile,names=FALSE,type=7)),
    cutoff_quantile=ctx$config$support_quantile,
    definition="kNN distance in 7D training-standardized log-feature space; cutoff from reference leave-one-out distances")
}

pan_query <- function(ctx,predict_raw,targets,selected,id,support) {
  cfg<-ctx$config;n<-nrow(ctx$reference);g<-nrow(targets)
  if(!all(selected%in%ctx$features)||!all(selected%in%names(targets))||g<1L)stop("查询集合非法。")
  signature<-pan_hash(list(version=PAN_VERSION,model=ctx$query_fingerprint,selected=selected,
    targets=targets[,selected,drop=FALSE],k=support$k,cutoff=support$cutoff))
  path<-file.path(cfg$output,"99_Cache",paste0(id,".rds"));cache<-NULL
  if(file.exists(path))cache<-readRDS(path)
  if(!is.null(cache)&&!identical(cache$signature,signature))stop("缓存配置不匹配：",path,"。请使用新的output目录。")
  if(is.null(cache))cache<-list(signature=signature,id=id,selected=selected,
    targets=targets[,selected,drop=FALSE],source_rows=ctx$source_rows,
    probability=matrix(NA_real_,n,g),distance7d=matrix(NA_real_,n,g),done=rep(FALSE,g))
  if(!identical(dim(cache$probability),c(n,g))||length(cache$done)!=g)stop("缓存维度异常：",path)
  todo<-which(!cache$done)
  if(length(todo)) {
    blocks<-split(todo,ceiling(seq_along(todo)/cfg$target_block))
    for(b in seq_along(blocks)) {
      ix<-blocks[[b]];Q<-ctx$reference[rep(seq_len(n),times=length(ix)),,drop=FALSE]
      for(f in selected)Q[[f]]<-rep(targets[[f]][ix],each=n)
      p<-predict_raw(Q)
      z<-pan_support_z(Q,ctx$prep);dist<-pan_kdist(pan_dist2(z,support$z),support$k)
      cache$probability[,ix]<-matrix(p,nrow=n);cache$distance7d[,ix]<-matrix(dist,nrow=n)
      cache$done[ix]<-TRUE
      if(b%%cfg$checkpoint_every==0L||b==length(blocks)) {
        pan_atomic(cache,path)
        pan_log(cfg,id,": ",sum(cache$done),"/",g," target settings complete")
      }
    }
  } else pan_log(cfg,id,": reuse complete cached queries")
  dimnames(cache$probability)<-list(ctx$patient_id,paste0("Target_",seq_len(g)))
  dimnames(cache$distance7d)<-dimnames(cache$probability)
  cache$cache_file<-path;cache
}

pan_bootstrap_weights <- function(n,B,seed) {
  had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had)old<-get(".Random.seed",envir=.GlobalEnv)
  on.exit(if(had)assign(".Random.seed",old,envir=.GlobalEnv)else
    if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed);W<-matrix(0,n,B)
  for(b in seq_len(B))W[,b]<-tabulate(sample.int(n,n,replace=TRUE),nbins=n)/n
  W
}
pan_summarise_grid <- function(cache,W,eps,cutoff) {
  P<-cache$probability;L<-pan_logit(P,eps)
  summary_scale<-function(M,label) {
    boot<-crossprod(W,M);ci<-vapply(seq_len(ncol(M)),function(k)pan_ci(boot[,k]),numeric(2))
    data.frame(GridID=seq_len(ncol(M)),Scale=label,Estimate=colMeans(M),
      Lower=ci[1,],Upper=ci[2,],N=nrow(M),ValidBootstrap=nrow(boot))
  }
  s<-rbind(summary_scale(P,"Probability"),summary_scale(L,"Logit"))
  coverage<-data.frame(GridID=seq_len(ncol(P)),
    FractionQueriesWithin7DThreshold=colMeans(cache$distance7d<=cutoff),
    Mean7DNNDistance=colMeans(cache$distance7d),Max7DNNDistance=apply(cache$distance7d,2L,max),
    LogitClippedCount=colSums(P<eps|P>1-eps))
  s<-merge(s,coverage,by="GridID",sort=FALSE)
  s<-s[order(match(s$Scale,c("Probability","Logit")),s$GridID),,drop=FALSE]
  rownames(s)<-NULL;s
}
pan_export_long <- function(cache,ctx,stem,extra=list()) {
  if(!ctx$config$export_long_csv)return(invisible(NULL))
  P<-cache$probability;n<-nrow(P);g<-ncol(P)
  d<-data.frame(PatientID=rep(ctx$patient_id,g),SourceRow=rep(ctx$source_rows,g),
    GridID=rep(seq_len(g),each=n),stringsAsFactors=FALSE)
  d<-cbind(d,cache$targets[rep(seq_len(g),each=n),,drop=FALSE])
  d$Probability<-as.vector(P);d$Logit<-as.vector(pan_logit(P,ctx$config$logit_eps))
  d$NNDistance7D<-as.vector(cache$distance7d)
  d$Within7DThreshold<-d$NNDistance7D<=ctx$support$cutoff
  if(length(extra))for(nm in names(extra))d[[nm]]<-as.vector(extra[[nm]])
  con<-gzfile(paste0(stem,".csv.gz"),open="wt",encoding="UTF-8");on.exit(close(con))
  utils::write.csv(d,con,row.names=FALSE,na="")
  invisible(NULL)
}

# M[background patient b, evaluation patient a] = F(x[a,S],x[b,-S]).
# 单变量PD是列加权均值；互补集PD是行加权均值；W同时用于两个患者轴。
pan_center <- function(A,W) sweep(A,2,colSums(W*A),"-")
pan_h_components <- function(single,pairs,F,W,tol=1e-12) {
  n<-length(F);features<-names(single);B<-ncol(W)
  if(nrow(W)!=n||any(abs(colSums(W)-1)>1e-10))stop("H权重非法。")
  Fc<-pan_center(matrix(F,n,B),W);den_model<-colSums(W*Fc*Fc)
  one<-comp<-setNames(vector("list",length(features)),features)
  for(f in features) {
    one[[f]]<-pan_center(crossprod(single[[f]],W),W)
    comp[[f]]<-pan_center(single[[f]]%*%W,W)
  }
  total<-matrix(NA_real_,B,length(features),dimnames=list(NULL,features))
  total_num<-total
  for(j in seq_along(features)) {
    r<-Fc-one[[j]]-comp[[j]];num<-colSums(W*r*r)
    total_num[,j]<-num;total[,j]<-ifelse(den_model>tol,num/den_model,NA_real_)
  }
  pair_names<-names(pairs);pair<-pair_num<-pair_den<-matrix(NA_real_,B,length(pairs),
    dimnames=list(NULL,pair_names))
  for(k in seq_along(pairs)) {
    obj<-pairs[[k]];f<-obj$features
    pd<-pan_center(crossprod(obj$matrix,W),W);den<-colSums(W*pd*pd)
    r<-pd-one[[f[1L]]]-one[[f[2L]]];num<-colSums(W*r*r)
    pair_num[,k]<-num;pair_den[,k]<-den
    pair[,k]<-ifelse(den>tol,num/den,NA_real_)
  }
  list(total_H2=total,total_numerator=total_num,pair_H2=pair,pair_numerator=pair_num,
       pair_denominator=pair_den,model_variance=den_model)
}

pan_h_summarise <- function(raw,scale,pair_features,B) {
  rows<-function(H2,den,num,type) {
    do.call(rbind,lapply(seq_len(ncol(H2)),function(k) {
      b2<-H2[-1L,k];bh<-sqrt(pmax(0,b2));cih<-pan_ci(bh);ci2<-pan_ci(b2)
      base_den<-if(type=="Total")den[1L]else den[1L,k]
      d<-data.frame(Scale=scale,Type=type,Key=colnames(H2)[k],
        H=sqrt(pmax(0,H2[1L,k])),H_Lower=cih[1L],H_Upper=cih[2L],
        H2=H2[1L,k],H2_Lower=ci2[1L],H2_Upper=ci2[2L],
        NumeratorVariance=num[1L,k],DenominatorVariance=base_den,
        NumeratorOverModelVariance=if(raw$model_variance[1L]>0)num[1L,k]/raw$model_variance[1L]else NA_real_,
        ValidBootstrap=sum(is.finite(bh)),BootstrapB=B,stringsAsFactors=FALSE)
      d$UnstableDenominator<-d$ValidBootstrap<.95*B||!is.finite(d$H)
      d$ExceedsOne<-is.finite(d$H)&&d$H>1
      if(type=="Pair") {
        f<-pair_features[[colnames(H2)[k]]];d$Feature1<-f[1L];d$Feature2<-f[2L]
      } else d$Feature<-colnames(H2)[k]
      d
    }))
  }
  list(total=rows(raw$total_H2,raw$model_variance,raw$total_numerator,"Total"),
       pair=rows(raw$pair_H2,raw$pair_denominator,raw$pair_numerator,"Pair"))
}

pan_self_test <- function() {
  x<-expand.grid(a=c(-1,1),b=c(-1,1),c=c(-1,1));n<-nrow(x)
  make<-function(fun) {
    one<-setNames(lapply(names(x),function(f) {
      M<-matrix(0,n,n)
      for(a in seq_len(n)){q<-x;q[[f]]<-x[[f]][a];M[,a]<-fun(q)};M
    }),names(x))
    pairs<-list()
    for(ff in combn(names(x),2L,simplify=FALSE)) {
      M<-matrix(0,n,n)
      for(a in seq_len(n)){q<-x;q[ff]<-x[rep(a,n),ff,drop=FALSE];M[,a]<-fun(q)}
      pairs[[paste(ff,collapse="__")]]<-list(features=ff,matrix=M)
    }
    list(single=one,pairs=pairs,F=fun(x))
  }
  additive<-function(q)q$a+2*q$b+.5*q$c
  interaction<-function(q)additive(q)+3*q$a*q$b
  wa<-matrix(rep(1/n,n),ncol=1)
  A<-make(additive);ha<-pan_h_components(A$single,A$pairs,A$F,wa)
  stopifnot(max(abs(ha$total_H2))<1e-12,max(abs(ha$pair_H2))<1e-12)
  I<-make(interaction);hi<-pan_h_components(I$single,I$pairs,I$F,wa)
  stopifnot(abs(hi$pair_H2[1L,"a__b"]-9/14)<1e-12,
    abs(hi$total_H2[1L,"a"]-9/14.25)<1e-12,
    abs(hi$total_H2[1L,"c"])<1e-12)
  index<-c(1L,1L,2L,4L,4L,4L,7L,8L);w<-matrix(tabulate(index,n)/length(index),ncol=1)
  weighted<-pan_h_components(I$single,I$pairs,I$F,w)
  expanded<-pan_h_components(lapply(I$single,function(M)M[index,index,drop=FALSE]),
    lapply(I$pairs,function(o)list(features=o$features,matrix=o$matrix[index,index,drop=FALSE])),
    I$F[index],wa)
  stopifnot(max(abs(weighted$total_H2-expanded$total_H2),na.rm=TRUE)<1e-12,
    max(abs(weighted$pair_H2-expanded$pair_H2),na.rm=TRUE)<1e-12)
  for(f in names(x)) {
    direct<-vapply(seq_len(n),function(i){q<-x
      ff<-setdiff(names(x),f);q[ff]<-x[rep(i,n),ff,drop=FALSE];mean(interaction(q))},numeric(1))
    stopifnot(max(abs(direct-rowMeans(I$single[[f]])))<1e-12)
  }
  P<-stats::plogis(matrix(c(-3,-1,2,4),2,2))
  stopifnot(max(abs(colMeans(pan_logit(P,1e-8))-stats::qlogis(colMeans(P))))>.01)
  data.frame(Check=c("Additive_logit_H_zero","Known_pair_interaction_H2_9_over_14",
    "Known_total_H2_9_over_14.25","Paired_two_axis_bootstrap_matches_expanded_data",
    "Complement_PD_reuses_row_means","Transform_then_average_is_distinct"),Pass=TRUE)
}

pan_axis <- function(x,cfg) {
  x<-x[is.finite(x)];if(!length(x)||any(x<=0))stop("激素坐标须存在正的观测值。")
  probs<-seq(cfg$grid_probs[1L],cfg$grid_probs[2L],length.out=cfg$grid_n)
  if(any(abs(probs-.5)<1e-12))probs[which.min(abs(probs-.5))]<-.5 else probs<-sort(c(probs,.5))
  sort(unique(as.numeric(stats::quantile(x,probs,names=FALSE,type=7))))
}

pan_query_all <- function(ctx,predict_raw) {
  cfg<-ctx$config;support<-ctx$support;features<-ctx$features
  axes<-setNames(lapply(features,function(f)pan_axis(ctx$reference[[f]],cfg)),features)
  one<-setNames(vector("list",length(features)),features)
  for(f in features) {
    targets<-setNames(data.frame(axes[[f]]),f)
    one[[f]]<-pan_query(ctx,predict_raw,targets,f,paste0("OneD_",f),support)
  }
  fs<-c("A18OHF","A18OXOF")
  two_grid<-expand.grid(setNames(axes[fs],fs),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  two<-pan_query(ctx,predict_raw,two_grid,fs,"TwoD_OHF_OXOF",support)
  three<-list()
  if(cfg$compute_threeway)for(nm in names(ctx$previous$groups)) {
    g<-ctx$previous$groups[[nm]];ff<-as.character(g$features)
    three[[nm]]<-pan_query(ctx,predict_raw,g$grid,ff,paste0("ThreeD_",nm),support)
    old<-as.numeric(g$table$PDP_Probability)
    delta<-max(abs(colMeans(three[[nm]]$probability)-old))
    pan_log(cfg,nm,": old/new mean probability max difference = ",signif(delta,6))
    if(length(old)!=ncol(three[[nm]]$probability)||delta>cfg$reload_tolerance)
      stop("逐例重算后的三变量平均曲面与旧结果不一致。请核对患者、环境和查询审计。")
  }
  h_one<-setNames(vector("list",length(features)),features)
  for(f in features)h_one[[f]]<-pan_query(ctx,predict_raw,ctx$reference[,f,drop=FALSE],f,
    paste0("H_One_",f),support)
  h_pairs<-list()
  for(ff in combn(features,2L,simplify=FALSE)) {
    nm<-paste(ff,collapse="__")
    h_pairs[[nm]]<-pan_query(ctx,predict_raw,ctx$reference[,ff,drop=FALSE],ff,
      paste0("H_Pair_",nm),support)
  }
  diagonal<-do.call(rbind,lapply(c(h_one,h_pairs),function(o)
    data.frame(Set=paste(o$selected,collapse=" + "),
      MaxAbsDifference=max(abs(diag(o$probability)-ctx$expected)),Tolerance=cfg$reload_tolerance)))
  diagonal$Pass<-diagonal$MaxAbsDifference<=diagonal$Tolerance
  pan_csv(diagonal,file.path(cfg$output,"00_Audit","H_Diagonal_FrozenPrediction_Audit.csv"))
  if(!all(diagonal$Pass))stop("H查询矩阵的对角线与原冻结预测不一致；未计算H。")
  counts<-data.frame(Stage=c("1D_PDP_ICE","2D_PDP","Original_3D_PDP_CI","H_singletons_and_complements","H_pairs"),
    QueryRows=c(sum(vapply(one,function(o)length(o$probability),integer(1))),length(two$probability),
      sum(vapply(three,function(o)length(o$probability),integer(1))),
      sum(vapply(h_one,function(o)length(o$probability),integer(1))),
      sum(vapply(h_pairs,function(o)length(o$probability),integer(1)))))
  pan_csv(counts,file.path(cfg$output,"00_Audit","Query_Counts_Excluding_Audits.csv"))
  list(one=one,two=two,three=three,H_single=h_one,H_pairs=h_pairs,axes=axes)
}

pan_inside_hull <- function(points,reference) {
  keep<-apply(reference,1L,function(x)all(is.finite(x)));reference<-unique(reference[keep,,drop=FALSE])
  if(nrow(reference)<3L)return(rep(FALSE,nrow(points)))
  hull<-reference[grDevices::chull(reference[,1L],reference[,2L]),,drop=FALSE]
  inside<-vapply(seq_len(nrow(points)),function(i) {
    p<-points[i,];cross<-numeric(nrow(hull))
    for(k in seq_len(nrow(hull))) {
      j<-if(k==nrow(hull))1L else k+1L;u<-hull[j,]-hull[k,];v<-p-hull[k,]
      cross[k]<-u[1L]*v[2L]-u[2L]*v[1L]
    }
    all(cross>=-1e-10)||all(cross<=1e-10)
  },logical(1))
  inside
}

pan_threeway_contrasts <- function(cache,g,ctx,W) {
  grid<-cache$targets;fs<-as.character(g$features);third<-fs[3L];n<-nrow(cache$probability)
  low<-as.numeric(g$slices$Value[g$slices$Percentile=="P25"])
  high<-as.numeric(g$slices$Value[g$slices$Percentile=="P75"])
  if(length(low)!=1L||length(high)!=1L)stop("原三变量结果缺少P25/P75切片记录。")
  xy<-unique(grid[,fs[1:2],drop=FALSE]);rows<-vector("list",nrow(xy)*2L)
  med<-vapply(ctx$reference[,fs[1:2],drop=FALSE],stats::median,numeric(1),na.rm=TRUE)
  nearest<-vapply(fs[1:2],function(f){v<-sort(unique(grid[[f]]));v[which.min(abs(v-med[f]))]},numeric(1))
  matrices<-list(Probability=cache$probability,Logit=pan_logit(cache$probability,ctx$config$logit_eps))
  for(i in seq_len(nrow(xy))) {
    here<-grid[[fs[1L]]]==xy[[1L]][i]&grid[[fs[2L]]]==xy[[2L]][i]
    il<-which(here&grid[[third]]==low);ih<-which(here&grid[[third]]==high)
    if(length(il)!=1L||length(ih)!=1L)stop("P25/P75网格配对失败。")
    for(k in seq_along(matrices)) {
      d<-matrices[[k]][,ih]-matrices[[k]][,il];ci<-pan_ci(as.vector(crossprod(W,d)))
      r<-data.frame(Group=paste(fs,collapse=" / "),ThirdFeature=third,
        Scale=names(matrices)[k],LowValue=low,HighValue=high,Estimate=mean(d),
        Lower=ci[1L],Upper=ci[2L],N=n,Anchor=all(unlist(xy[i,,drop=FALSE],use.names=FALSE)==nearest),stringsAsFactors=FALSE)
      r[fs[1:2]]<-xy[i,,drop=FALSE]
      if(k==1L) {
        r$EstimatePercentagePoints<-100*r$Estimate;r$LowerPercentagePoints<-100*r$Lower
        r$UpperPercentagePoints<-100*r$Upper
      } else {r$EstimatePercentagePoints<-NA_real_;r$LowerPercentagePoints<-NA_real_;r$UpperPercentagePoints<-NA_real_}
      rows[[(i-1L)*2L+k]]<-r
    }
  }
  out<-do.call(rbind,rows);rownames(out)<-NULL;out
}

pan_h_analyse <- function(raw,ctx,W) {
  cfg<-ctx$config;n<-nrow(ctx$reference);weights<-cbind(Estimate=rep(1/n,n),W)
  pair_features<-lapply(raw$H_pairs,function(o)o$selected)
  result<-list();all_pair<-all_total<-list()
  for(scale in c("Probability","Logit")) {
    transform<-if(scale=="Probability")identity else function(x)pan_logit(x,cfg$logit_eps)
    single<-lapply(raw$H_single,function(o)transform(o$probability))
    pairs<-lapply(raw$H_pairs,function(o)list(features=o$selected,matrix=transform(o$probability)))
    comp<-pan_h_components(single,pairs,transform(ctx$expected),weights,cfg$denominator_tol)
    s<-pan_h_summarise(comp,scale,pair_features,cfg$bootstrap_B)
    all_pair[[scale]]<-s$pair;all_total[[scale]]<-s$total
    result[[scale]]<-list(components=comp,summary=s)
    pan_log(cfg,"H and paired bootstrap finished on ",scale," scale")
  }
  pair_summary<-do.call(rbind,all_pair);total_summary<-do.call(rbind,all_total)
  rownames(pair_summary)<-rownames(total_summary)<-NULL
  support_rows<-lapply(c(raw$H_single,raw$H_pairs),function(o) {
    P<-o$probability
    data.frame(Set=paste(o$selected,collapse=" + "),NumberFeatures=length(o$selected),
      QueryRows=length(P),FractionQueriesWithin7DThreshold=mean(o$distance7d<=ctx$support$cutoff),
      Median7DNNDistance=stats::median(o$distance7d),Max7DNNDistance=max(o$distance7d),
      LogitClippedCount=sum(P<cfg$logit_eps|P>1-cfg$logit_eps),CacheFile=o$cache_file,
      stringsAsFactors=FALSE)
  })
  list(pair_summary=pair_summary,total_summary=total_summary,
    bootstrap=result,support_summary=do.call(rbind,support_rows),query_matrices=list(
      single=lapply(raw$H_single,function(o)o$probability),
      pairs=lapply(raw$H_pairs,function(o)list(features=o$selected,probability=o$probability))))
}

pan_surrogates <- function(ctx) {
  z<-pan_support_z(ctx$reference,ctx$prep);n<-nrow(z)
  target<-pan_logit(ctx$expected,ctx$config$logit_eps)
  z<-scale(z);if(any(!is.finite(z)))stop("替代回归存在常数特征。")
  base<-cbind(Intercept=1,z);square<-z*z;colnames(square)<-paste0(colnames(z),"_squared")
  designs<-list(Linear_main=base,Quadratic_additive=cbind(base,square))
  Traw<-ctx$reference$T
  if(anyNA(Traw))Traw[is.na(Traw)]<-if(isTRUE(ctx$prep$log_labs))exp(ctx$prep$median["T"])else ctx$prep$median["T"]
  designs$Linear_plus_T_low_cluster<-cbind(base,T_below_0_5=as.integer(Traw<.5))
  for(third in c("T","Cortisone")) {
    fs<-c("A18OHF","A18OXOF",third)
    pair<-sapply(combn(fs,2L,simplify=FALSE),function(f)z[,f[1L]]*z[,f[2L]])
    colnames(pair)<-vapply(combn(fs,2L,simplify=FALSE),paste,character(1),collapse="_x_")
    triple<-matrix(apply(z[,fs,drop=FALSE],1L,prod),ncol=1L,dimnames=list(NULL,paste(fs,collapse="_x_")))
    designs[[paste0(third,"_linear_plus_pairs")]]<-cbind(base,pair)
    designs[[paste0(third,"_linear_plus_pairs_triple")]]<-cbind(base,pair,triple)
    designs[[paste0(third,"_quadratic_plus_pairs")]]<-cbind(base,square,pair)
    designs[[paste0(third,"_quadratic_plus_pairs_triple")]]<-cbind(base,square,pair,triple)
  }
  rows<-predictions<-coefficients<-list()
  for(nm in names(designs)) {
    X<-designs[[nm]];fit<-stats::lm.fit(X,target);res<-as.numeric(fit$residuals)
    Q<-qr.Q(fit$qr)[,seq_len(fit$rank),drop=FALSE];hat<-rowSums(Q*Q)
    loo<-if(any(hat>=1-1e-10))rep(NA_real_,n)else target-res/(1-hat)
    den<-sum((target-mean(target))^2)
    rows[[nm]]<-data.frame(Model=nm,Parameters=ncol(X),Rank=fit$rank,
      InSample_R2=1-sum(res^2)/den,LOOCV_R2=if(all(is.finite(loo)))1-sum((target-loo)^2)/den else NA_real_,
      LOOCV_Logit_RMSE=sqrt(mean((target-loo)^2)),
      LOOCV_Probability_RMSE=sqrt(mean((ctx$expected-stats::plogis(loo))^2)),
      MaxLeverage=max(hat),N=n,Target="Frozen TabPFN logit predictions; not clinical outcomes",stringsAsFactors=FALSE)
    predictions[[nm]]<-data.frame(Model=nm,PatientID=ctx$patient_id,SourceRow=ctx$source_rows,
      TargetLogit=target,FittedLogit=target-res,LeaveOneOutLogit=loo,TargetProbability=ctx$expected,
      LeaveOneOutProbability=stats::plogis(loo),stringsAsFactors=FALSE)
    coefficients[[nm]]<-data.frame(Model=nm,Term=colnames(X),Coefficient=as.numeric(fit$coefficients),stringsAsFactors=FALSE)
  }
  list(summary=do.call(rbind,rows),predictions=do.call(rbind,predictions),
       coefficients=do.call(rbind,coefficients),
       interpretation="Exploratory surrogate fidelity only; nonlinear additive approximation is the baseline for interaction comparisons. No inferential P values.")
}

pan_analyse <- function(raw,ctx,W) {
  cfg<-ctx$config;eps<-cfg$logit_eps;out<-cfg$output
  one<-list()
  for(f in ctx$features) {
    o<-raw$one[[f]];s<-pan_summarise_grid(o,W,eps,ctx$support$cutoff)
    s$Feature<-f;s$Value<-o$targets[[f]][s$GridID]
    middle<-which.min(abs(o$targets[[f]]-stats::median(ctx$reference[[f]],na.rm=TRUE)))
    cp<-sweep(o$probability,1L,o$probability[,middle],"-")
    L<-pan_logit(o$probability,eps);cl<-sweep(L,1L,L[,middle],"-")
    one[[f]]<-list(summary=s,probability=o$probability,logit=L,centered_probability=cp,
      centered_logit=cl,values=o$targets[[f]],center_index=middle,center_value=o$targets[[f]][middle])
    pan_csv(s,file.path(out,"01_1D",paste0(f,"_PDP_PointwiseCI.csv")))
    pan_export_long(o,ctx,file.path(out,"01_1D",paste0(f,"_ICE_Individuals")),
      list(CenteredProbability=cp,CenteredLogit=cl))
  }
  two<-raw$two;s<-pan_summarise_grid(two,W,eps,ctx$support$cutoff)
  s<-cbind(s,two$targets[s$GridID,,drop=FALSE]);fs<-c("A18OHF","A18OXOF")
  hull<-pan_inside_hull(log(as.matrix(two$targets[,fs,drop=FALSE])),
    log(as.matrix(ctx$reference[,fs,drop=FALSE])))
  s$Within2DLogConvexHull<-hull[s$GridID]
  two_result<-list(summary=s,targets=two$targets,probability=two$probability,
    logit=pan_logit(two$probability,eps),within_hull=hull)
  pan_csv(s,file.path(out,"02_2D","OHF_OXOF_PDP_PointwiseCI_and_Support.csv"))
  pan_export_long(two,ctx,file.path(out,"02_2D","OHF_OXOF_Individuals"))
  three<-list();contrast<-list()
  for(nm in names(raw$three)) {
    o<-raw$three[[nm]];g<-ctx$previous$groups[[nm]]
    ss<-pan_summarise_grid(o,W,eps,ctx$support$cutoff)
    ss<-cbind(ss,o$targets[ss$GridID,,drop=FALSE])
    ss$OldMeanProbability<-as.numeric(g$table$PDP_Probability)[ss$GridID]
    ss$LogitOfOldMeanProbability<-pan_logit(ss$OldMeanProbability,eps)
    contrast[[nm]]<-pan_threeway_contrasts(o,g,ctx,W)
    three[[nm]]<-list(features=o$selected,targets=o$targets,summary=ss,
      probability=o$probability,mean_logit=colMeans(pan_logit(o$probability,eps)),
      slices=g$slices,contrasts=contrast[[nm]])
    pan_csv(ss,file.path(out,"03_3D_CI",paste0(nm,"_PDP_PointwiseCI.csv")))
    pan_csv(contrast[[nm]],file.path(out,"03_3D_CI",paste0(nm,"_P75minusP25_PairedCI.csv")))
    pan_export_long(o,ctx,file.path(out,"03_3D_CI",paste0(nm,"_Grid_Individuals")))
  }
  contrasts<-if(length(contrast))do.call(rbind,contrast)else data.frame()
  anchors<-if(nrow(contrasts))contrasts[contrasts$Anchor,,drop=FALSE]else data.frame()
  pan_csv(anchors,file.path(out,"03_3D_CI","Anchor_P75minusP25_PairedCI.csv"))
  H<-pan_h_analyse(raw,ctx,W)
  pan_csv(H$pair_summary,file.path(out,"04_H","Pairwise_H_with_BootstrapCI.csv"))
  pan_csv(H$total_summary,file.path(out,"04_H","Total_H_with_BootstrapCI.csv"))
  pan_csv(H$support_summary,file.path(out,"04_H","H_Query_7D_Support_Diagnostics.csv"))
  surrogates<-pan_surrogates(ctx)
  pan_csv(surrogates$summary,file.path(out,"05_Surrogates","Surrogate_Fidelity_Exploratory.csv"))
  pan_csv(surrogates$predictions,file.path(out,"05_Surrogates","Surrogate_LOOCV_Predictions.csv"))
  pan_csv(surrogates$coefficients,file.path(out,"05_Surrogates","Surrogate_Coefficients.csv"))
  list(code_version=PAN_VERSION,cohort="Validation",N=nrow(ctx$reference),features=ctx$features,
    reference=ctx$reference,source_rows=ctx$source_rows,patient_id=ctx$patient_id,
    frozen_probability=ctx$expected,model_info=ctx$model_info,versions=ctx$versions,
    prep=ctx$prep,config=cfg,support=ctx$support,
    one_dimensional=one,two_dimensional=two_result,
    threeway=list(groups=three,all_contrasts=contrasts,anchor_contrasts=anchors),
    H=H,surrogates=surrogates,bootstrap_weights=W,query_fingerprint=ctx$query_fingerprint)
}

pan_save_plot <- function(stem,width,height,draw,cfg) {
  save_one<-function(open) {
    open();device<-grDevices::dev.cur()
    on.exit(if(device%in%grDevices::dev.list())grDevices::dev.off(device),add=TRUE)
    draw();grDevices::dev.off(device)
  }
  save_one(function()grDevices::pdf(paste0(stem,".pdf"),width=width,height=height,
                                    family="sans",useDingbats=FALSE))
  if(isTRUE(cfg$make_png))save_one(function() {
    args<-list(filename=paste0(stem,".png"),width=width,height=height,units="in",res=cfg$dpi)
    if(capabilities("cairo"))args$type<-"cairo"
    do.call(grDevices::png,args)
  })
}
pan_xaxis <- function(values) {
  ix<-unique(round(seq(1,length(values),length.out=min(5L,length(values)))))
  graphics::axis(1,at=log(values[ix]),labels=format(signif(values[ix],3),trim=TRUE,scientific=FALSE),cex.axis=.7)
}
pan_draw_ice <- function(a,scale="Probability",centered=FALSE) {
  graphics::par(mfrow=c(2,4),mar=c(3.6,3.5,2.7,.8),oma=c(1,0,2,0),mgp=c(2,.6,0))
  for(f in a$features) {
    o<-a$one_dimensional[[f]]
    M<-if(scale=="Probability")o$probability else o$logit
    if(centered)M<-if(scale=="Probability")o$centered_probability else o$centered_logit
    s<-o$summary[o$summary$Scale==scale,,drop=FALSE];s<-s[order(s$GridID),,drop=FALSE]
    if(centered) {
      b<-crossprod(a$bootstrap_weights,M)
      ci<-vapply(seq_len(ncol(M)),function(k)pan_ci(b[,k]),numeric(2))
      lo<-ci[1,];hi<-ci[2,]
    } else {lo<-s$Lower;hi<-s$Upper}
    ylim<-if(scale=="Probability"&&!centered)c(0,1)else range(c(M,lo,hi),finite=TRUE)
    if(diff(ylim)<1e-8)ylim<-ylim+c(-.01,.01)
    xx<-log(o$values);mean_line<-colMeans(M)
    graphics::plot(xx,mean_line,type="n",axes=FALSE,xlab="Concentration (log axis)",
      ylab=if(centered)paste0("Centered ",tolower(scale))else if(scale=="Probability")"Predicted probability"else"Mean individual logit",
      ylim=ylim,main=unname(PAN_LABELS[f]),cex.main=.95)
    graphics::polygon(c(xx,rev(xx)),c(lo,rev(hi)),border=NA,col=grDevices::adjustcolor("#3B82B8",alpha.f=.2))
    graphics::matlines(xx,t(M),lty=1,lwd=.55,col=grDevices::adjustcolor("grey40",alpha.f=.23))
    if(centered)graphics::abline(h=0,col="grey60",lty=3)
    graphics::lines(xx,mean_line,col="#1764A0",lwd=1.7)
    graphics::points(xx,mean_line,pch=16,col="#1764A0",cex=.55)
    pan_xaxis(o$values);graphics::axis(2,las=1,cex.axis=.75);graphics::box()
    v<-a$reference[[f]];v<-v[is.finite(v)&v>0]
    rv<-log(v);rv<-rv[rv>=min(xx)&rv<=max(xx)]
    graphics::rug(rv,col=grDevices::adjustcolor("black",alpha.f=.4),ticksize=.025)
    if(centered)graphics::mtext(paste0("Reference = ",signif(o$center_value,4)),side=3,line=.2,cex=.65)
  }
  graphics::plot.new()
  graphics::legend("center",legend=c("Individual curves","PDP mean","Pointwise 95% bootstrap CI"),
    col=c("grey60","#1764A0",grDevices::adjustcolor("#3B82B8",alpha.f=.5)),
    lwd=c(.8,1.7,6),bty="n",cex=.82)
  graphics::mtext("Rug: observed values within grid range",side=1,line=0,cex=.6)
  graphics::mtext(paste("TabPFN V2 | Validation Cohort |",scale,
    if(centered)"centered ICE"else"PDP and ICE"),outer=TRUE,line=.6,cex=1.05,font=2)
}
pan_edges <- function(x) {
  if(length(x)==1L)return(x+c(-.01,.01))
  c(x[1L],(head(x,-1L)+tail(x,-1L))/2,x[length(x)])
}
pan_colorbar <- function(zlim,colors,title="") {
  graphics::par(mar=c(4,.3,3.5,3),mgp=c(2,.6,0))
  z<-seq(zlim[1L],zlim[2L],length.out=length(colors))
  graphics::image(c(0,1),z,matrix(rep(z,each=2L),nrow=2L),col=colors,zlim=zlim,
    axes=FALSE,xlab="",ylab="")
  graphics::axis(4,las=1,cex.axis=.7);graphics::box();graphics::mtext(title,side=3,cex=.65,line=.6)
}
pan_draw_2d <- function(a) {
  colors<-grDevices::hcl.colors(100,"YlOrRd",rev=FALSE)
  graphics::layout(matrix(1:4,1L),widths=c(1,.13,1,.13))
  for(scale in c("Probability","Logit")) {
    graphics::par(mar=c(4,4,3.5,.8),mgp=c(2.5,.7,0))
    s<-a$two_dimensional$summary;s<-s[s$Scale==scale,,drop=FALSE];s<-s[order(s$GridID),,drop=FALSE]
    axes<-lapply(a$two_dimensional$targets,function(x)sort(unique(x)))
    z<-matrix(s$Estimate,nrow=length(axes[[1L]]));z[!matrix(a$two_dimensional$within_hull,nrow=nrow(z))]<-NA_real_
    limits<-if(scale=="Probability")c(0,1)else range(s$Estimate,finite=TRUE)
    if(diff(limits)<1e-8)limits<-limits+c(-.01,.01)
    ref<-a$reference[,c("A18OHF","A18OXOF"),drop=FALSE]
    graphics::plot(range(log(c(axes[[1L]],ref[[1L]])),finite=TRUE),
      range(log(c(axes[[2L]],ref[[2L]])),finite=TRUE),type="n",axes=FALSE,
      xlab="18-OHF (log axis)",ylab="18-OXOF (log axis)",main=paste("2D PDP:",scale),cex.main=1)
    graphics::rect(graphics::par("usr")[1L],graphics::par("usr")[3L],
      graphics::par("usr")[2L],graphics::par("usr")[4L],col="grey94",border=NA)
    graphics::image(pan_edges(log(axes[[1L]])),pan_edges(log(axes[[2L]])),z,
      col=colors,zlim=limits,add=TRUE,useRaster=FALSE)
    ref_log<-log(as.matrix(ref));ref_log<-ref_log[apply(ref_log,1L,function(v)all(is.finite(v))),,drop=FALSE]
    if(nrow(ref_log)>=3L) {
      h<-ref_log[grDevices::chull(ref_log[,1L],ref_log[,2L]),,drop=FALSE]
      h<-rbind(h,h[1L,]);u<-graphics::par("usr")
      graphics::polypath(c(u[1L],u[2L],u[2L],u[1L],u[1L],NA,h[,1L]),
        c(u[3L],u[3L],u[4L],u[4L],u[3L],NA,h[,2L]),
        col="grey94",border=NA,rule="evenodd")
    }
    graphics::points(log(ref[[1L]]),log(ref[[2L]]),pch=21,bg="white",col="grey25",cex=.55,lwd=.6)
    pan_xaxis(sort(unique(ref[[1L]][is.finite(ref[[1L]])])))
    yt<-sort(unique(ref[[2L]][is.finite(ref[[2L]])]));ii<-unique(round(seq(1,length(yt),length.out=5L)))
    graphics::axis(2,at=log(yt[ii]),labels=format(signif(yt[ii],3),trim=TRUE),las=1,cex.axis=.7)
    graphics::box();graphics::mtext("Points: observed reference values; gray: outside grid / 2D hull",side=3,line=.3,cex=.58)
    pan_colorbar(limits,colors,if(scale=="Probability")"Probability"else"Mean logit")
  }
}
pan_draw_h_pairs <- function(a) {
  features<-a$features;labels<-unname(PAN_LABELS[features])
  colors<-grDevices::colorRampPalette(c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"))(100)
  upper<-max(c(1,a$H$pair_summary$H),na.rm=TRUE)
  graphics::layout(matrix(1:4,1L),widths=c(1,.13,1,.13))
  for(scale in c("Probability","Logit")) {
    graphics::par(mar=c(7.7,7.7,3.5,.8),mgp=c(2,.5,0))
    d<-a$H$pair_summary[a$H$pair_summary$Scale==scale,,drop=FALSE]
    M<-matrix(NA_real_,length(features),length(features))
    for(k in seq_len(nrow(d))) {i<-match(d$Feature1[k],features);j<-match(d$Feature2[k],features);M[i,j]<-M[j,i]<-d$H[k]}
    p<-length(features)
    graphics::image(seq_along(features),seq_along(features),M[,rev(seq_len(p)),drop=FALSE],col=colors,zlim=c(0,upper),
      axes=FALSE,xlab="",ylab="",main=paste("Pairwise H:",scale),cex.main=1)
    graphics::axis(1,at=seq_along(features),labels=labels,las=2,cex.axis=.75)
    graphics::axis(2,at=seq_along(features),labels=rev(labels),las=2,cex.axis=.75)
    for(i in seq_along(features))for(j in seq_along(features)) {
      if(is.finite(M[i,j]))graphics::text(i,p+1L-j,formatC(M[i,j],format="f",digits=2),
        cex=.78,col=if(M[i,j]>.6*upper)"white"else"black")
      else if(i!=j)graphics::text(i,p+1L-j,"NA",cex=.7,col="grey40")
    }
    graphics::box();pan_colorbar(c(0,upper),colors,"H")
  }
}
pan_draw_h_total <- function(a) {
  graphics::par(mfrow=c(1,2),mar=c(4,7.5,3,.9),mgp=c(2.3,.7,0))
  for(scale in c("Probability","Logit")) {
    d<-a$H$total_summary[a$H$total_summary$Scale==scale,,drop=FALSE]
    d<-d[match(a$features,d$Feature),,drop=FALSE];yy<-rev(seq_len(nrow(d)))
    xmax<-max(c(1,d$H_Upper),na.rm=TRUE)
    graphics::plot(d$H,yy,xlim=c(0,xmax*1.03),ylim=c(.5,nrow(d)+.5),axes=FALSE,
      pch=16,col="#1764A0",xlab="Total H with pointwise 95% bootstrap CI",ylab="",
      main=paste("Total H:",scale),cex.main=1)
    graphics::segments(d$H_Lower,yy,d$H_Upper,yy,col="#1764A0",lwd=1.1)
    graphics::axis(1,cex.axis=.8);graphics::axis(2,at=yy,labels=unname(PAN_LABELS[d$Feature]),las=1,cex.axis=.8)
    graphics::abline(v=0,col="grey70",lty=3);graphics::box()
  }
}
pan_render <- function(a) {
  out<-a$config$output;cfg<-a$config
  for(scale in c("Probability","Logit"))for(center in c(FALSE,TRUE)) {
    ss<-scale;cc<-center
    pan_save_plot(file.path(out,"01_1D",paste0("All7_",ss,if(cc)"_CenteredICE"else"_PDP_ICE")),
      14,7.7,local({s<-ss;c<-cc;function()pan_draw_ice(a,s,c)}),cfg)
  }
  pan_save_plot(file.path(out,"02_2D","OHF_OXOF_2D_PDP_with_ObservedData"),14,6,
    function()pan_draw_2d(a),cfg)
  pan_save_plot(file.path(out,"04_H","Pairwise_H_Probability_and_Logit"),14,7,
    function()pan_draw_h_pairs(a),cfg)
  pan_save_plot(file.path(out,"04_H","Total_H_BootstrapCI_Probability_and_Logit"),12,5.2,
    function()pan_draw_h_total(a),cfg)
  invisible(a)
}

pan_methods <- function(ctx,raw) {
  cfg<-ctx$config
  lines<-c("Frozen TabPFN V2 / tabpfn 9.1.0; Validation Cohort",
    paste0("Code: ",PAN_VERSION),paste0("Checkpoint SHA256: ",ctx$checkpoint_sha256),
    paste0("Frozen native model MD5: ",ctx$native_md5),
    paste0("Features in frozen order: ",paste(ctx$features,collapse=", ")),
    paste0("External standardization applied to TabPFN: ","TabPFN"%in%ctx$prep$scale_models),
    "The frozen preprocessing is reused without re-estimation. No model training, tuning or threshold selection.",
    "Predictions are Pr(Result=1/Yes). Training196 remains the frozen inference context.",
    "1D PDP changes one feature; the remaining six retain their observed joint reference values.",
    "2D PDP changes 18-OHF and 18-OXOF; the other five retain their observed joint values.",
    "Probability PDP = mean(p_i). Logit PDP = mean(logit(p_i)); logit(mean(p_i)) is a different estimand.",
    paste0("Logit clipping epsilon: ",cfg$logit_eps,". Clipped counts are exported."),
    "Centered ICE subtracts each patient's prediction at the grid point nearest the reference median.",
    "Existing three-variable coordinates are reused exactly and mean probabilities are audited against the previous run.",
    "P75-minus-P25 intervals use paired within-patient differences at identical 18-OHF/18-OXOF coordinates.",
    "H follows Friedman & Popescu (2008), Section 8.1, Equations 40, 44, 45. Every component is centered over the evaluation distribution.",
    "H is evaluated at all observed 84 feature subsets, not at the 11-point plotting grid.",
    "For each singleton, complement PD reuses the opposite axis of the same 84-by-84 query matrix.",
    "H and H2 are reported separately, without truncation at one. Weak denominators/invalid bootstrap replicates are flagged.",
    "No interaction P value or claim of biological synergy is calculated.",
    paste0("Bootstrap: B=",cfg$bootstrap_B,"; seed=",cfg$bootstrap_seed,"; patient resampling with replacement; percentile pointwise 95% intervals."),
    "One shared patient-weight matrix is used throughout. H resamples both reference and evaluation axes together and recomputes centering and denominators.",
    "Bootstrap conditions on the frozen model, fixed variable set, fixed grids and fixed support diagnostic. It does not capture model training uncertainty.",
    "Intervals are pointwise, not simultaneous bands; H intervals are not a calibrated null-hypothesis test.",
    paste0("Support: 7D kNN k=",ctx$support$k,"; training-log-standardized distance cutoff=",
      signif(ctx$support$cutoff,8),"; reference leave-one-out quantile=",ctx$support$cutoff_quantile,"."),
    "The support threshold is descriptive and data-dependent. It is not a validated probability-density or reliability boundary.",
    "2D display masks points outside the log-concentration convex hull. This does not establish support in 3D or 7D.",
    "H uses its full specified reference population; low-support queries are diagnosed, not silently dropped.",
    "Surrogate regressions target frozen model logits, not outcomes. Their R2 measures fidelity, not clinical prediction performance.",
    "Interaction candidates are compared with nonlinear additive baselines; all surrogate comparisons are exploratory.",
    "References: Friedman JH, Popescu BE. Predictive learning via rule ensembles. Ann Appl Stat. 2008;2:916-954. doi:10.1214/07-AOAS148.",
    "Goldstein A, Kapelner A, Bleich J, Pitkin E. Peeking Inside the Black Box: Visualizing Statistical Learning With Plots of Individual Conditional Expectation. JCGS. 2015;24:44-65.",
    "Outputs: 01_1D PDP/ICE; 02_2D joint PDP; 03_3D_CI original surfaces and paired contrasts; 04_H; 05_Surrogates; 99_Cache.",
    "Long individual grid predictions are CSV.GZ files, readable using read.csv(gzfile(path)). Patient IDs map to source rows in the reference table.")
  writeLines(lines,file.path(cfg$output,"METHODS_and_README.txt"),useBytes=TRUE)
}

run_pa_tabpfn_pdp_next <- function(prepared=NULL,cfg=pan_config()) {
  ctx<-if(is.null(prepared))pan_prepare(cfg)else prepared;cfg<-ctx$config
  pan_packages(cfg$install_r)
  dirs<-c("00_Audit","01_1D","02_2D","03_3D_CI","04_H","05_Surrogates","99_Cache")
  for(d in c("",dirs))dir.create(file.path(cfg$output,d),recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(cfg$output))stop("无法创建输出目录。")
  cfg$output<-normalizePath(cfg$output,winslash="/",mustWork=TRUE);ctx$config<-cfg
  if(cfg$self_test) {
    test<-pan_self_test();pan_csv(test,file.path(cfg$output,"00_Audit","Mathematical_SelfTests.csv"))
    pan_log(cfg,"Known additive / interaction models and paired bootstrap self-tests passed.")
  }
  api<-pan_python_api(ctx);handle<-NULL
  on.exit(if(!is.null(handle))api$drop(handle$key),add=TRUE)
  handle<-api$load(ctx$native,ctx$checkpoint_sha256)
  if(as.integer(handle$info$n_estimators)!=as.integer(ctx$hp$n_estimators))stop("冻结n_estimators不匹配。")
  predict_baked<-function(X)api$predict(handle$key,X)
  audit<-pan_audit(ctx,predict_baked);ctx$model_info<-handle$info;ctx$versions<-api$versions
  ctx$support<-pan_support(ctx)
  ctx$query_fingerprint<-pan_hash(list(code_version=PAN_VERSION,source_rows=ctx$source_rows,
    reference=ctx$reference,prep=ctx$prep,checkpoint=ctx$checkpoint_sha256,native=ctx$native_md5,
    hp=ctx$hp,expected=ctx$expected,versions=ctx$versions,query_batch=cfg$query_batch))
  reference<-data.frame(PatientID=ctx$patient_id,SourceRow=ctx$source_rows,
    FrozenProbability=ctx$expected,ctx$reference,ReferenceLOO7DNNDistance=ctx$support$reference_loo_distance,
    check.names=FALSE)
  pan_csv(reference,file.path(cfg$output,"00_Audit","Validation84_PDP_Reference_Patients.csv"))
  pan_csv(data.frame(Feature=ctx$features,Label=unname(PAN_LABELS[ctx$features])),
    file.path(cfg$output,"00_Audit","Feature_Order.csv"))
  writeLines(capture.output(utils::sessionInfo()),file.path(cfg$output,"00_Audit","R_SessionInfo.txt"))
  predict_raw<-function(d)pan_chunks(predict_baked,pan_bake(ctx$prep,d),cfg$query_batch)
  pan_log(cfg,"Frozen84 and query audits passed. Output: ",cfg$output)
  raw<-pan_query_all(ctx,predict_raw)
  final_probability<-pan_chunks(predict_baked,pan_bake(ctx$prep,ctx$reference),cfg$query_batch)
  final_audit<-data.frame(Check="Final_Frozen84_Recheck",MaxAbsDifference=max(abs(final_probability-ctx$expected)),
    Tolerance=cfg$reload_tolerance)
  final_audit$Pass<-final_audit$MaxAbsDifference<=final_audit$Tolerance
  pan_csv(final_audit,file.path(cfg$output,"00_Audit","Final_Frozen84_Recheck.csv"))
  if(!all(final_audit$Pass))stop("全部查询完成后，原84例概率发生变化；未计算统计结果。")
  api$drop(handle$key);handle<-NULL
  # 数值查询完成后，以下步骤不再调用Python或TabPFN。
  ctx$previous$groups<-lapply(ctx$previous$groups,function(g)g[c("features","axes","grid","slices","table")])
  ctx$bundle<-NULL;ctx$X<-NULL
  pan_atomic(list(code_version=PAN_VERSION,context=ctx,raw=raw,audit=audit),
    file.path(cfg$output,"Prediction_Queries_For_Reanalysis.rds"))
  W<-pan_bootstrap_weights(nrow(ctx$reference),cfg$bootstrap_B,cfg$bootstrap_seed)
  rownames(W)<-ctx$patient_id
  a<-pan_analyse(raw,ctx,W);a$audit<-audit
  pan_atomic(a,file.path(cfg$output,"TabPFN_Validation84_PDP_ICE_H_Results.rds"))
  pan_methods(ctx,raw);pan_render(a)
  pan_atomic(list(completed=Sys.time(),code_version=PAN_VERSION,query_fingerprint=ctx$query_fingerprint),
    file.path(cfg$output,"Analysis_Complete.rds"))
  pan_log(cfg,"Completed PDP / ICE / H / bootstrap. Results: ",cfg$output)
  invisible(a)
}

pan_reanalyse <- function(directory,B=2000L,seed=20261023L,make_png=NULL,dpi=NULL) {
  f<-if(dir.exists(directory))file.path(directory,"Prediction_Queries_For_Reanalysis.rds")else directory
  if(!file.exists(f))stop("找不到Prediction_Queries_For_Reanalysis.rds；请先完成预测阶段。")
  saved<-readRDS(f)
  if(!identical(saved$code_version,PAN_VERSION))stop("查询文件与当前脚本版本不一致。")
  if(length(B)!=1L||!is.finite(B)||B<100||B!=as.integer(B)||length(seed)!=1L||
     !is.finite(seed)||seed<1||seed!=as.integer(seed))stop("B和seed须为有效整数；B至少100。")
  ctx<-saved$context;ctx$config$output<-normalizePath(dirname(f),winslash="/",mustWork=TRUE)
  ctx$config$bootstrap_B<-as.integer(B);ctx$config$bootstrap_seed<-as.integer(seed)
  if(!is.null(make_png))ctx$config$make_png<-isTRUE(make_png)
  if(!is.null(dpi))ctx$config$dpi<-as.integer(dpi)
  W<-pan_bootstrap_weights(nrow(ctx$reference),as.integer(B),as.integer(seed));rownames(W)<-ctx$patient_id
  a<-pan_analyse(saved$raw,ctx,W);a$audit<-saved$audit
  pan_atomic(a,file.path(ctx$config$output,"TabPFN_Validation84_PDP_ICE_H_Results.rds"))
  pan_methods(ctx,saved$raw);pan_render(a)
  pan_log(ctx$config,"Reanalysis completed without Python queries; B=",B,"; seed=",seed)
  invisible(a)
}

PAN_SOURCE_FILE<-local({
  files<-lapply(sys.frames(),function(f)f$ofile)
  files<-Filter(function(x)is.character(x)&&length(x)==1L&&file.exists(x),files)
  if(length(files))normalizePath(tail(files,1L)[[1L]],winslash="/",mustWork=TRUE)else""
})
pan_start_background <- function(prepared,script=PAN_SOURCE_FILE) {
  if(!requireNamespace("rstudioapi",quietly=TRUE)||!rstudioapi::isAvailable())
    stop("RStudio Jobs不可用；请设置pa.pdpnext.background=FALSE并在独立R会话运行。")
  if(!nzchar(script)||!file.exists(script))stop("请先保存完整R脚本，再通过source()运行。")
  dir.create(prepared$config$output,recursive=TRUE,showWarnings=FALSE)
  jobdir<-tempfile("pa_pdp_next_job_");dir.create(jobdir)
  state<-file.path(jobdir,"prepared.rds");worker<-file.path(jobdir,"worker.R")
  saveRDS(prepared,state,version=3);quote<-function(x)encodeString(x,quote='"')
  writeLines(c("options(pa.pdpnext.autorun=FALSE)",paste0("source(",quote(script),",encoding='UTF-8')"),
    paste0("prepared<-readRDS(",quote(state),")"),
    "PA_TABPFN_PDP_NEXT<-run_pa_tabpfn_pdp_next(prepared=prepared)"),worker,useBytes=TRUE)
  id<-rstudioapi::jobRunScript(worker,name="Frozen TabPFN: Validation84 PDP ICE H",importEnv=FALSE,exportEnv="")
  message("已启动独立RStudio Job。请保持RStudio开启。输出目录：",prepared$config$output)
  invisible(list(id=id,output_dir=prepared$config$output,
    result_file=file.path(prepared$config$output,"TabPFN_Validation84_PDP_ICE_H_Results.rds"),
    completion_file=file.path(prepared$config$output,"Analysis_Complete.rds")))
}
pan_read_background <- function(job=PA_TABPFN_PDP_NEXT_JOB) {
  if(!file.exists(job$result_file))stop("统计结果尚未完成；请查看Jobs日志：",job$output_dir)
  if(!file.exists(job$completion_file))message("统计结果已保存，绘图可能仍在运行。")
  readRDS(job$result_file)
}

if(isTRUE(getOption("pa.pdpnext.autorun",TRUE))) {
  PAN_PREPARED<-pan_prepare()
  bg<-PAN_PREPARED$config$background
  available<-requireNamespace("rstudioapi",quietly=TRUE)&&rstudioapi::isAvailable()
  if(isTRUE(bg)||(identical(bg,"auto")&&available))
    PA_TABPFN_PDP_NEXT_JOB<-pan_start_background(PAN_PREPARED)
  else PA_TABPFN_PDP_NEXT<-run_pa_tabpfn_pdp_next(prepared=PAN_PREPARED)
}
