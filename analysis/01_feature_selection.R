# =============================================================================
# PA29 FeatureSelection独立完整R代码：只提取附件原17模型脚本中的变量筛选部分
# 2026-10-18；本文件包含全部依赖函数，不需要再source原17模型完整脚本。
# 不载入Python/TabPFN，不拟合17模型，不读取58例前瞻性组。
#
# 【最简运行】
# options(pa.fs.autorun=TRUE)
# source(file.choose(),encoding="UTF-8")  # 选择本文件
# 若内存有PA17_RESULTS$selection，直接复用其原筛选数值，仅更新图表并保存到新目录。
# 否则选择以下之一：
# 1. 原17模型完整结果RDS（含$selection），或原FeatureSelection完整结果RDS：仅重绘。
# 2. 原280例含29候选变量的CSV：按原seed52精确196/84重新执行FeatureSelection。
# 请选择RDS或CSV，不要再次选择R脚本。
#
# 【可选：显式指定既有结果，确保不重新筛选】
# options(pa.fs.source="/目录/PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
# 也可选：PA_29vars_Boruta_GA_UnivLogistic_RFECV_Then_LASSO_ENet_Complete.rds
# options(pa.fs.output="/目录/新的FeatureSelection文件夹")
# source(file.choose(),encoding="UTF-8")
#
# 【可选：直接从CSV重做筛选，不使用内存旧结果】
# options(pa.fs.source="/目录/原280例.csv")
# source(file.choose(),encoding="UTF-8")
# 原pa17.selection_config设置继续沿用；也可pa.fs.selection_config=list(...)显式覆盖。
# 不设置则使用原筛选默认参数。仅从CSV运行时这些筛选参数才参与拟合。
#
# 默认在原FeatureSelection目录的同级（或CSV所在目录）新建：
# FeatureSelection_29vars_Style_20261018_HHMMSS；不覆盖任何旧目录。
# 原结果对象保存在PA_FEATURESELECTION_RESULTS，输出目录为其$output_dir。
# options(pa.fs.autorun=FALSE)可仅加载函数，再run_pa_featureselection(file.choose())。
#
# 【图形修改；2026-10-18第五版：森林图变量名去掉括号内尺度/性别参照说明】
# Boruta: Confirmed黄色#FCD785；Tentative橙色#EB8D79；Rejected紫色#B697B9；Shadow#999999。
# 图1/图2/图3分别对应Confirmed/Rejected/Tentative；密度估计、排序、字体及叠加效果不变。
# Venn: 保留上一版四个倾斜椭圆；Boruta上左、GA上右、Univariable外左、RFECV外右。
# Boruta桃黄#F8CE9D，GA鼠尾草绿#BBD0C3，Univariable鲑橙#F5AD97，RFECV浅蓝#C8DDE2。
# 图4/图5/图6/图7分别对应Univariable/Boruta/GA/RFECV；7张色块均按ICC转换到标准sRGB。
# Venn填充alpha=0.80（80%不透明、20%透底）；边框lwd2.0，边框和方法名称统一黑色。
# 方法名称上移后独立定位：Boruta/GA等高，Univariable/RFECV等高，避免接触椭圆。
# Venn普通数字cex1.45；共同交集数字cex1.65且加粗；计数均由真实名单动态计算。
# 单因素森林图字体、线条、OR/95%CI/P值及排序不变；压缩图高使行距更紧凑。
# 两张森林图各自最上两行的OR/95%CI文字移到CI线左端左侧，右对齐并保留空隙。
# 复用RDS时从原单因素结果表重绘森林图，保证旧ggplot对象也应用本次格式。
# 两张森林图的变量名去掉(per 1 SD)及Gender的(Male vs Female)；只调整坐标轴显示。
#
# 原规则：全部29变量分别进入Boruta、GA、单因素Logistic Wald P<0.05、RFECV。
# Boruta Confirmed+Tentative计入交集；交集进入LASSO/Elastic Net各min/1se四版本。
# 筛选共享分层10折x1；原精确196/84划分和所有默认随机种子不变。
# 最后仅导出LASSO lambda.min绝对标准化系数Top7，不训练任何下游预测算法。
# https://cran.r-project.org/web/packages/VennDiagram/VennDiagram.pdf
# =============================================================================

PAU_BASE29 <- c(
  "AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB", "A18OH11DOX",
  "Corticosterone", "Deoxycorticosterone", "A17OHP", "Deoxycortisol",
  "Cortisol", "Cortisone", "A18OHF", "A18OXOF", "DHEAS", "Androstenedione",
  "T", "P", "E2", "LH", "FSH", "PRL", "AngII", "Renin", "ACTH", "NMN", "MN"
)
PAU_LABELS <- c(
  AGE="AGE", Gender="Gender", BMI="BMI", SBP="SBP", DBP="DBP", ALDO="ALDO",
  A18OHB="18-OHB", A18OH11DOX="18-OH-DOC", Corticosterone="Corticosterone",
  Deoxycorticosterone="DOC", A17OHP="17-OHP", Deoxycortisol="Deoxycortisol",
  Cortisol="Cortisol", Cortisone="Cortisone", A18OHF="18-OHF",
  A18OXOF="18-OXOF", DHEAS="DHEAS", Androstenedione="Androstenedione",
  T="T", P="P", E2="E2", LH="LH", FSH="FSH", PRL="PRL", AngII="AngII",
  Renin="Renin", ACTH="ACTH", NMN="NMN", MN="MN",
  shadowMax="shadowMax", shadowMean="shadowMean", shadowMin="shadowMin"
)

PAU_EXCLUDED <- character(0) # 本次不预排除任何原始候选变量
PAU_CANDIDATES <- PAU_BASE29
stopifnot(length(PAU_BASE29)==29L, length(PAU_CANDIDATES)==29L,
          !anyDuplicated(PAU_CANDIDATES),
          !any(PAU_EXCLUDED %in% PAU_CANDIDATES))

pau_default_config <- function() list(
  data_path=NULL, # 可填CSV绝对路径；NULL时支持选择文件
  work_dir=NULL, data_file=NULL, # 也可显式给出真实目录和文件名
  prompt_for_csv=TRUE,
  output_dir="FeatureSelection_29vars_Boruta_GA_UnivLogistic_RFECV_Then_LASSO_ENet_1012",
  install_missing=TRUE,
  inherit_previous_config=TRUE, reuse_previous_cv=TRUE,
  previous_result_file=NULL, # 可填原PA_Selection_29vars_Complete.rds的路径
  split_mode="reuse_or_original", # 或original_seed52 / exact_196_84
  split_seed=52L, log_labs=FALSE,
  cv_folds=10L, cv_repeats=1L, cv_seed=52002L, threads=2L, # 本研究固定10×1
  boruta_seed=52011L, boruta_max_runs=500L, boruta_trees=500L,
  univ_p_cutoff=0.05, # 本研究固定原始Wald P<0.05
  boruta_pvalue=0.01, boruta_include_tentative=TRUE, # 本研究固定Confirmed+Tentative
  lambda_grid=exp(seq(log(1),log(1e-4),length.out=80L)),
  enet_alpha_grid=c(0.1,0.5,0.9), enet_alpha=NULL, # NULL=调参；可指定0<alpha<1
  primary_regression_version="LASSO_lambda_min", # 仅控制主Intersection别名
  # 可选LASSO_lambda_1se / ENet_lambda_min / ENet_lambda_1se；四版均计算
  lasso_coef_tol=1e-8,
  rfe_seed=52012L, rfe_trees=500L, rfe_min_node=5L, # RFECV内部RF的参数
  rfecv_choice="best_auc", # 或one_se；不指定固定保留数量
  rfecv_error_band="SD", # 或SE；两者均不是95%CI
  ga_seed=52013L, ga_mode="cv_auc_penalty", # 或literature_ig
  ga_pop_size=40L, ga_generations=30L, ga_stall=30L,
  ga_crossover=0.8, ga_mutation=0.15, ga_trees=150L,
  ga_penalty=0.02, ig_penalty=0.02, ig_bins=3L,
  save_png=TRUE, png_dpi=300L,
  table_pdf=TRUE, table_html=TRUE, table_docx=TRUE,
  table_font_size=10, table_font_family="serif", table_width=9
)


# 精确区分：enet_alpha=NULL -> 调参；单值 -> 固定；旧版多值 -> 候选网格。
# 使用[[精确读取；保留具名NULL，避免$把缺失的enet_alpha匹配到enet_alpha_grid。
pau_normalize_enet_config <- function(cfg) {
  if(!is.list(cfg)) stop("cfg必须为命名list。")
  fixed <- cfg[["enet_alpha"]]
  grid <- cfg[["enet_alpha_grid"]]
  numeric_alpha <- function(v,field) {
    z <- suppressWarnings(as.numeric(as.character(v)))
    if(!length(z) || anyNA(z) || any(!is.finite(z)) || any(z<=0 | z>=1))
      stop(field,"必须是0与1之间的有限数值；0是Ridge，1由LASSO单独处理。")
    z
  }
  if(!is.null(fixed) && length(fixed)>1L) {
    grid <- numeric_alpha(fixed,"旧版enet_alpha候选向量")
    fixed <- NULL
    message("兼容旧配置：将多值enet_alpha作为alpha候选网格进行CV比较。")
  }
  if(is.null(grid)) grid <- c(0.1,0.5,0.9)
  grid <- sort(unique(numeric_alpha(grid,"enet_alpha_grid")))
  if(!is.null(fixed)) {
    fixed <- numeric_alpha(fixed,"enet_alpha")
    if(length(fixed)!=1L) stop("固定enet_alpha须为单个数值。")
  }
  cfg["enet_alpha"] <- list(fixed) # [[<-NULL或$<-NULL都会删字段，故用[<-list(NULL)
  cfg["enet_alpha_grid"] <- list(grid)
  cfg
}

# =============================================================================
# 固定的10-fold CV：一次分层划分，共10个验证折，每位患者恰好验证一次。
# 同一folds对象供LASSO、所有Elastic Net alpha、GA与RFECV使用。
# =============================================================================
pau_enforce_10fold <- function(cfg) {
  if(!isTRUE(all.equal(cfg[["cv_folds"]],10L)) ||
     !isTRUE(all.equal(cfg[["cv_repeats"]],1L)))
    message("本次研究固定10-fold CV、1次划分；覆盖旧配置中的折数/重复次数。")
  cfg$cv_folds <- 10L
  cfg$cv_repeats <- 1L
  cfg$boruta_include_tentative <- TRUE
  cfg$univ_p_cutoff <- 0.05
  cfg
}

pau_validate_10fold_design <- function(design,n,y=NULL) {
  if(length(n)!=1L || !is.finite(n) || n<20L || n!=as.integer(n))
    stop("10-fold CV患者总数无效。")
  n <- as.integer(n)
  if(!is.list(design) || length(design)!=10L)
    stop("本次要求恰好10个CV折；重复CV或5折设计不能作为10折使用。")
  index <- function(v,label) {
    if(!is.numeric(v) || !length(v) || anyNA(v) || any(!is.finite(v)) ||
       any(v!=as.integer(v)) || any(v<1L | v>n) || anyDuplicated(v))
      stop(label,"必须是合法、不重复的患者行号。")
    as.integer(v)
  }
  ids <- character(10L); all_validation <- vector("list",10L)
  if(!is.null(y) && (length(y)!=n || anyNA(y) ||
                     any(!as.character(y) %in% c("No","Yes"))))
    stop("10折核对需要完整的No/Yes结局。")
  for(i in seq_len(10L)) {
    z <- design[[i]]
    if(!is.list(z) || length(z$id)!=1L || is.na(z$id) || !nzchar(as.character(z$id)))
      stop("每个CV折需要一个非空ID。")
    ids[i] <- as.character(z$id)
    tr <- index(z$train,paste0("Fold ",i," training"))
    va <- index(z$validation,paste0("Fold ",i," validation"))
    if(anyDuplicated(c(tr,va)) || !identical(sort(c(tr,va)),seq_len(n)))
      stop("每折训练/验证患者必须完整、互斥。")
    all_validation[[i]] <- va
    if(!is.null(y)) {
      if(any(table(factor(y[tr],levels=c("No","Yes")))==0L) ||
         any(table(factor(y[va],levels=c("No","Yes")))==0L))
        stop("每个10折训练子集及验证子集都必须含两种结局，才能计算AUC。")
    }
  }
  if(anyDuplicated(ids)) stop("10个CV折ID必须互不重复。")
  combined <- unlist(all_validation,use.names=FALSE)
  if(length(combined)!=n || anyDuplicated(combined) ||
     !identical(sort(combined),seq_len(n)))
    stop("标准10-fold CV要求每位训练患者恰好进入一次验证折。")
  invisible(TRUE)
}

pau_validate_shared_10fold <- function(folds,n=NULL,y=NULL,candidates=PAU_CANDIDATES) {
  if(!is.list(folds) || length(folds)!=10L) stop("筛选方法必须共享恰好10个CV折。")
  if(is.null(n)) n <- nrow(folds[[1L]]$xtr)+nrow(folds[[1L]]$xva)
  design <- lapply(folds,function(f) list(id=f$id,
    train=f$train_index,validation=f$validation_index))
  pau_validate_10fold_design(design,n,y)
  for(f in folds) {
    pau_check_candidates(f$xtr,candidates); pau_check_candidates(f$xva,candidates)
    if(nrow(f$xtr)!=length(f$train_index) || nrow(f$xva)!=length(f$validation_index) ||
       length(f$ytr)!=nrow(f$xtr) || length(f$yva)!=nrow(f$xva))
      stop("10折数据行数与训练/验证患者索引不一致。")
    if(any(table(factor(f$ytr,levels=c("No","Yes")))==0L) ||
       any(table(factor(f$yva,levels=c("No","Yes")))==0L))
      stop("每折训练/验证数据都必须包含No和Yes。")
    if(!is.null(y) && (!identical(as.character(f$ytr),as.character(y[f$train_index])) ||
        !identical(as.character(f$yva),as.character(y[f$validation_index]))))
      stop("10折数据的结局顺序与患者索引不一致。")
  }
  invisible(TRUE)
}

pau_cv <- function(d,cfg,k=cfg$cv_folds,repeats=cfg$cv_repeats,
                  seed=cfg$cv_seed) {
  if(!isTRUE(all.equal(k,10L)) || !isTRUE(all.equal(repeats,1L)))
    stop("本脚本固定10-fold CV、1次划分。")
  if(min(table(d$Result))<10L) stop("每类结局至少需要10位患者才能按既定方案分层10折。")
  idx <- pau_seed(seed,caret::createMultiFolds(d$Result,k=10L,times=1L))
  design <- lapply(seq_along(idx),function(j) list(id=names(idx)[j],
    train=as.integer(idx[[j]]),validation=setdiff(seq_len(nrow(d)),idx[[j]])))
  pau_folds_from_design(d,cfg,design)
}

pau_export_10fold_audit <- function(folds,d,out_dir) {
  pau_validate_shared_10fold(folds,nrow(d),d$Result)
  foldid <- integer(nrow(d)); fold_name <- character(nrow(d))
  for(i in seq_along(folds)) {
    va <- folds[[i]]$validation_index
    foldid[va] <- i; fold_name[va] <- folds[[i]]$id
  }
  validation_count <- tabulate(unlist(lapply(folds,function(f) f$validation_index),
    use.names=FALSE),nbins=nrow(d))
  assignment <- data.frame(TrainingRow=seq_len(nrow(d)),
    Result=as.character(d$Result),Fold=foldid,FoldID=fold_name,
    N_Validation_Appearances=validation_count)
  audit <- do.call(rbind,lapply(folds,function(f) data.frame(
    FoldID=f$id,N_Training=length(f$train_index),N_Validation=length(f$validation_index),
    Training_No=sum(f$ytr=="No"),Training_Yes=sum(f$ytr=="Yes"),
    Validation_No=sum(f$yva=="No"),Validation_Yes=sum(f$yva=="Yes"))))
  pau_csv(assignment,"Shared_10Fold_Assignments.csv",out_dir)
  pau_csv(audit,"Shared_10Fold_Audit.csv",out_dir)
  list(foldid=foldid,assignment=assignment,audit=audit)
}

pau_find_previous <- function(cfg,envir=.GlobalEnv) {
  if(!is.null(cfg$previous_result_file) && nzchar(cfg$previous_result_file)) {
    path <- path.expand(cfg$previous_result_file)
    if(!file.exists(path)) stop("previous_result_file不存在: ",path)
    z <- readRDS(path)
    if(!is.list(z) || is.null(z$train_raw) || is.null(z$test_raw))
      stop("previous_result_file须指向含train_raw/test_raw的完整筛选RDS。")
    return(list(result=z,label=paste("Saved result:",normalizePath(path))))
  }
  for(nm in c("pa_selection29_uni","pa_selection29_enet","pa_selection26_enet",
               "pa_selection26","pa_selection29","pa_selection")) {
    if(exists(nm,envir=envir,inherits=FALSE)) {
      z <- get(nm,envir=envir)
      if(is.list(z) && !is.null(z$train_raw) && !is.null(z$test_raw))
        return(list(result=z,label=nm))
    }
  }
  list(result=NULL,label="None")
}

pau_resolve_config <- function(envir=.GlobalEnv) {
  defaults <- pau_default_config()
  overrides <- getOption("pa29.uni.feature_selection.config",list())
  initial <- utils::modifyList(defaults,overrides,keep.null=TRUE)
  prior <- pau_find_previous(initial,envir)
  if(isTRUE(initial$inherit_previous_config) && !is.null(prior$result$config)) {
    inherited <- prior$result$config
    shared <- intersect(names(defaults),names(inherited))
    shared <- setdiff(shared,c("output_dir","previous_result_file",
                              "inherit_previous_config","reuse_previous_cv",
                              "boruta_include_tentative","primary_regression_version",
                              "data_path","work_dir","data_file","prompt_for_csv",
                              "cv_folds","cv_repeats","enet_alpha","enet_alpha_grid","univ_p_cutoff"))
    if(length(shared)) defaults <- utils::modifyList(defaults,inherited[shared],keep.null=TRUE)
    message("沿用已有配置: ",prior$label,"；四方法29输入、单因素P<0.05及下游交集输入由本脚本固定。")
  }
  ans <- pau_normalize_enet_config(utils::modifyList(defaults,overrides,keep.null=TRUE))
  ans <- pau_enforce_10fold(ans)
  ans
}
pau_cfg <- pau_default_config()

pau_require <- function(cfg,packages=NULL) {
  core <- c("caret", "ipred", "rpart", "ranger", "Boruta", "glmnet",
            "ggplot2", "ggridges", "patchwork", "GA", "VennDiagram")
  if(isTRUE(cfg$table_docx)) core <- c(core,"flextable","officer")
  if(!is.null(packages)) core <- unique(packages)
  missing <- core[!vapply(core, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing) && isTRUE(cfg$install_missing)) {
    install.packages(missing, repos="https://cloud.r-project.org")
  }
  missing <- core[!vapply(core, requireNamespace, logical(1), quietly=TRUE)]
  if(length(missing)) stop("缺少R包: ", paste(missing, collapse=", "))
}
pau_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
  if(had) old <- get(".Random.seed", envir=.GlobalEnv)
  on.exit({
    if(had) {
      assign(".Random.seed", old, envir=.GlobalEnv)
    } else if(exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)) {
      rm(".Random.seed", envir=.GlobalEnv)
    }
  })
  set.seed(seed)
  force(expr)
}
pau_binary <- function(z, kind) {
  s <- trimws(as.character(z))
  if(kind=="outcome") {
    pos <- c("1","Yes","YES","yes","Y","y")
    neg <- c("0","No","NO","no","N","n")
  } else {
    pos <- c("1","Male","MALE","male","M","m")
    neg <- c("0","Female","FEMALE","female","F","f")
  }
  bad <- !is.na(s) & !(s %in% c(pos,neg,""))
  if(any(bad)) stop(kind, "存在未知编码，请核实0/1定义。")
  v <- rep(NA_integer_, length(s))
  v[s %in% pos] <- 1L
  v[s %in% neg] <- 0L
  v
}
pau_normalize <- function(d) {
  names(d) <- sub("^\ufeff", "", names(d))
  req <- c("Result", PAU_CANDIDATES)
  absent <- setdiff(req, names(d))
  if(length(absent)) stop("缺少列: ", paste(absent,collapse=", "))
  if(anyDuplicated(names(d))) stop("数据含重复列名。")
  y <- pau_binary(d$Result, "outcome")
  if(anyNA(y)) stop("Result缺失，不能自动按No处理。")
  d$Result <- factor(ifelse(y==1L,"Yes","No"),levels=c("No","Yes"))
  g <- pau_binary(d$Gender,"gender")
  d$Gender <- factor(ifelse(is.na(g),NA,ifelse(g==1L,"Male","Female")),
                     levels=c("Female","Male"))
  for(v in setdiff(PAU_CANDIDATES,"Gender")) {
    z <- suppressWarnings(as.numeric(as.character(d[[v]])))
    bad <- !is.na(d[[v]]) & trimws(as.character(d[[v]]))!="" & is.na(z)
    if(any(bad)) stop("列",v,"含不能转换为数值的内容。")
    if(any(is.infinite(z))) stop("列",v,"含Inf。")
    d[[v]] <- z
  }
  if(length(unique(d$Result))!=2L) stop("训练数据必须包含两种结局。")
  d[,c("Result",PAU_CANDIDATES),drop=FALSE]
}
pau_numeric <- function(d) {
  x <- d[,PAU_CANDIDATES,drop=FALSE]
  x$Gender <- pau_binary(x$Gender,"gender")
  x[] <- lapply(x, function(z) as.numeric(as.character(z)))
  x
}

# 患者核对仅使用两边共有的原始列。此函数不负责变量筛选或模型输入。
pau_shared_key_columns <- function(...) {
  objects <- list(...)
  if(!length(objects) || any(!vapply(objects,function(d)
      is.data.frame(d) && "Result" %in% names(d),logical(1))))
    stop("复用划分需要含Result的原始训练/测试data.frame。")
  common <- Reduce(intersect,lapply(objects,names))
  columns <- PAU_CANDIDATES[PAU_CANDIDATES %in% common]
  if(!length(columns)) stop("旧结果与当前数据没有可核对的共同候选变量。")
  columns
}
pau_keys <- function(d,columns=PAU_CANDIDATES) {
  if(anyDuplicated(names(d)) || !all(c("Result",columns) %in% names(d)))
    stop("患者核对输入缺列或有重复列名。")
  outcome <- pau_binary(d$Result,"outcome")
  if(anyNA(outcome)) stop("患者核对时Result缺失。")
  x <- d[,columns,drop=FALSE]
  for(v in columns) {
    if(v=="Gender") x[[v]] <- pau_binary(x[[v]],"gender") else {
      z <- suppressWarnings(as.numeric(as.character(x[[v]])))
      bad <- !is.na(x[[v]]) & trimws(as.character(x[[v]]))!="" & is.na(z)
      if(any(bad) || any(is.infinite(z))) stop("旧患者核对列",v,"不是原始有限数值。")
      x[[v]] <- z
    }
  }
  z <- cbind(Result=outcome,x)
  apply(z,1L,function(a) paste(format(a,digits=16,trim=TRUE),collapse="|"))
}

pau_read <- function(cfg) {
  scalar_path <- function(v) is.character(v) && length(v)==1L &&
    !is.na(v) && nzchar(trimws(v))
  path <- if(scalar_path(cfg$data_path)) path.expand(cfg$data_path) else NULL
  if(is.null(path) && scalar_path(cfg$work_dir) && scalar_path(cfg$data_file))
    path <- file.path(path.expand(cfg$work_dir),cfg$data_file)
  if(is.null(path) || !file.exists(path) || dir.exists(path)) {
    if(!is.null(path)) message("未找到配置中的CSV: ",path)
    if(!isTRUE(cfg$prompt_for_csv) || !interactive())
      stop("请通过data_path指定真实CSV路径，或在交互式R中运行以选择CSV。")
    message("请选择本次研究的原始CSV数据文件（不是R脚本）。")
    path <- tryCatch(file.choose(),error=function(e)
      stop("未选择CSV文件；请选择数据文件后重试。",call.=FALSE))
  }
  path <- normalizePath(path,mustWork=TRUE)
  if(!grepl("\\.csv$",path,ignore.case=TRUE)) stop("请选择CSV数据文件，而不是R脚本。")
  message("读取数据: ",path)
  result <- NULL
  for(enc in c("UTF-8-BOM","GB18030","UTF-8")) {
    result <- tryCatch(suppressWarnings(read.csv(path,check.names=FALSE,
      stringsAsFactors=FALSE,fileEncoding=enc)),error=function(e) NULL)
    if(!is.null(result) && all(PAU_CANDIDATES %in% names(result))) break
  }
  if(is.null(result)) stop("CSV读取失败。")
  list(raw=pau_normalize(result),path=path)
}

pau_split <- function(raw,cfg,envir=.GlobalEnv,previous=NULL) {
  mode <- match.arg(cfg$split_mode,c("reuse_or_original","original_seed52","exact_196_84"))
  tr <- te <- NULL
  origin <- NULL
  if(mode=="reuse_or_original" && !is.null(previous$result)) {
    tr <- previous$result$train_raw
    te <- previous$result$test_raw
    origin <- paste("Reused patient split from",previous$label)
  } else if(mode=="reuse_or_original" &&
            exists("train_raw",envir=envir,inherits=FALSE) &&
            exists("test_raw",envir=envir,inherits=FALSE)) {
    tr <- get("train_raw",envir=envir)
    te <- get("test_raw",envir=envir)
    origin <- "Reused existing train_raw/test_raw"
  }
  if(!is.null(tr)) {
    common <- pau_shared_key_columns(raw,tr,te)
    key <- pau_keys(raw,common)
    if(anyDuplicated(key)) stop("共有原始变量+Result无法唯一识别患者；请用患者ID核实划分。")
    it <- match(pau_keys(tr,common),key); ie <- match(pau_keys(te,common),key)
    message("使用",length(common),"个共有原始变量核对患者；从CSV恢复完整29列。")
    if(anyNA(c(it,ie)) || anyDuplicated(c(it,ie)) ||
       !identical(sort(c(it,ie)),seq_len(nrow(raw))))
      stop("已有患者划分与当前CSV不匹配，请核实data_file或显式指定split_mode。")
  } else if(mode=="exact_196_84") {
    if(nrow(raw)!=280L) stop("exact_196_84模式要求总人数280。")
    counts <- table(raw$Result)
    target <- 196*as.numeric(counts)/nrow(raw); allocation <- floor(target)
    rem <- 196L-sum(allocation)
    if(rem>0L) {
      j <- order(target-allocation,decreasing=TRUE)[seq_len(rem)]
      allocation[j] <- allocation[j]+1L
    }
    it <- pau_seed(cfg$split_seed,sort(unlist(lapply(seq_along(counts),function(j)
      sample(which(raw$Result==names(counts)[j]),allocation[j])))))
    ie <- setdiff(seq_len(nrow(raw)),it)
    origin <- "New exact stratified 196/84 split"
  } else {
    it <- as.integer(pau_seed(cfg$split_seed,
      caret::createDataPartition(raw$Result,p=0.70,list=FALSE)))
    ie <- setdiff(seq_len(nrow(raw)),it)
    origin <- "Original caret 70% stratified split, seed 52"
  }
  message(origin,": training=",length(it),"; test=",length(ie))
  if(length(it)!=196L || length(ie)!=84L)
    message("实际划分不是196/84；保留现有/原代码划分，不根据文件名改人数。")
  list(train=raw[it,,drop=FALSE],test=raw[ie,,drop=FALSE],origin=origin,
    indices=data.frame(SourceRow=c(it,ie),
      Set=c(rep("Training",length(it)),rep("Test",length(ie)))))
}

# 同一组训练折内拟合插补；验证折仅套用。不会先用完整训练集插补再做CV。
pau_fit_preprocess <- function(d,cfg,seed) {
  x <- pau_numeric(d)
  if(any(vapply(x,function(v) all(is.na(v)),logical(1))))
    stop("训练折存在整列缺失，无法按既定29变量流程插补。")
  gm <- as.numeric(names(which.max(table(x$Gender))))
  x$Gender[is.na(x$Gender)] <- gm
  pp <- NULL
  if(anyNA(x)) pp <- pau_seed(seed,caret::preProcess(x,method="bagImpute"))
  ans <- list(imputer=pp,gender_mode=gm,log_labs=cfg$log_labs,
              candidates=PAU_CANDIDATES)
  ans
}
pau_apply_preprocess <- function(d,pp) {
  x <- pau_numeric(d)
  x$Gender[is.na(x$Gender)] <- pp$gender_mode
  if(!is.null(pp$imputer)) x <- as.data.frame(predict(pp$imputer,x))
  x <- x[,PAU_CANDIDATES,drop=FALSE]
  if(anyNA(x) || any(!is.finite(as.matrix(x)))) stop("插补后仍有非有限数值。")
  if(isTRUE(pp$log_labs)) {
    labs <- setdiff(PAU_CANDIDATES,c("AGE","Gender","BMI","SBP","DBP"))
    if(any(as.matrix(x[,labs,drop=FALSE])<=0))
      stop("log_labs=TRUE需要实验室变量均>0；请预先明确低于检出限值的处理。")
    x[labs] <- lapply(x[labs],log)
  }
  x
}
pau_auc <- function(y,prob) {
  y <- as.integer(y=="Yes")
  if(anyNA(prob) || any(!is.finite(prob))) stop("预测概率不是有限数值。")
  n1 <- sum(y==1L); n0 <- sum(y==0L)
  if(!n1 || !n0) stop("验证折缺少一类结局。")
  # Mann-Whitney形式AUC，固定Yes为阳性；不会自动反转ROC方向。
  (sum(rank(prob,ties.method="average")[y==1L])-n1*(n1+1)/2)/(n1*n0)
}
pau_rf <- function(x,y,cfg,seed,trees=cfg$rfe_trees,importance="none") {
  pau_seed(seed,ranger::ranger(x=x,y=factor(y,levels=c("No","Yes")),
    probability=TRUE,num.trees=trees,mtry=max(1L,floor(sqrt(ncol(x)))),
    min.node.size=cfg$rfe_min_node,importance=importance,
    num.threads=cfg$threads,seed=seed,write.forest=TRUE))
}
pau_rf_prob <- function(model,x)
  as.numeric(predict(model,data=x)$predictions[,"Yes"])
pau_rank <- function(score) names(score)[order(-score,
  match(names(score),PAU_CANDIDATES),na.last=TRUE)]
pau_theme <- function() ggplot2::theme_bw(base_size=12,base_family="sans") +
  ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),
    plot.title=ggplot2::element_text(face="bold",size=13),
    legend.title=ggplot2::element_text(face="bold"))
pau_save_plot <- function(p,name,out_dir,cfg,width=8,height=6) {
  if(is.null(out_dir)) return(invisible(NULL))
  ggplot2::ggsave(file.path(out_dir,paste0(name,".pdf")),p,
    width=width,height=height,device="pdf",useDingbats=FALSE)
  if(isTRUE(cfg$save_png)) ggplot2::ggsave(
    file.path(out_dir,paste0(name,".png")),p,
    width=width,height=height,dpi=cfg$png_dpi,bg="white")
}
pau_csv <- function(x,name,out_dir) {
  if(!is.null(out_dir)) write.csv(x,file.path(out_dir,name),
    row.names=FALSE,fileEncoding="UTF-8")
}


pau_boruta <- function(x,y,cfg,out_dir) {
  pau_check_candidates(x)
  message("[1/4] Boruta: 全部29候选变量。")
  fit <- pau_seed(cfg$boruta_seed,Boruta::Boruta(x=x,y=y,
    pValue=cfg$boruta_pvalue,mcAdj=TRUE,maxRuns=cfg$boruta_max_runs,
    holdHistory=TRUE,doTrace=1,getImp=Boruta::getImpRfZ,
    ntree=cfg$boruta_trees,num.threads=cfg$threads))
  decision <- as.character(fit$finalDecision[PAU_CANDIDATES])
  if(anyNA(decision)) stop("Boruta未返回全部29变量的决策。")
  selected_confirmed <- PAU_CANDIDATES[decision=="Confirmed"]
  if(any(!decision %in% c("Confirmed","Tentative","Rejected")))
    stop("Boruta决策标签异常。")
  selected_nonrejected <- PAU_CANDIDATES[decision %in% c("Confirmed","Tentative")]
  stopifnot(setequal(selected_nonrejected,
    Boruta::getSelectedAttributes(fit,withTentative=TRUE)))
  hist <- as.data.frame(fit$ImpHistory)
  needed <- c(PAU_CANDIDATES,"shadowMax","shadowMean","shadowMin")
  if(!all(needed %in% names(hist))) stop("Boruta历史记录列与预期不一致。")
  long <- do.call(rbind,lapply(needed,function(v) data.frame(
    Run=seq_len(nrow(hist)),Feature=v,Importance=hist[[v]],
    Decision=if(v %in% PAU_CANDIDATES) decision[match(v,PAU_CANDIDATES)] else "Shadow")))
  finite <- long[is.finite(long$Importance),,drop=FALSE]
  counts <- table(factor(finite$Feature,levels=needed))
  if(any(counts==0L)) stop("部分变量没有可绘制的有限Boruta重要性。")
  med <- vapply(needed,function(v) median(finite$Importance[finite$Feature==v]),
                numeric(1))
  lev <- names(sort(med))
  dense <- list(); spikes <- list()
  for(v in needed) {
    z <- finite$Importance[finite$Feature==v]
    dec <- finite$Decision[match(v,finite$Feature)]
    if(length(z)>1L && stats::sd(z)>1e-10) {
      den <- stats::density(z,n=512L)
      dense[[v]] <- data.frame(Feature=v,x=den$x,
        height=den$y/max(den$y),Decision=dec)
    } else spikes[[v]] <- data.frame(Feature=v,x=median(z),Decision=dec)
  }
  colors <- c(Confirmed="#FCD785",Tentative="#EB8D79",
              Rejected="#B697B9",Shadow="#999999")
  p <- ggplot2::ggplot() + pau_theme() +
    ggplot2::labs(title="Boruta Feature Importance",
      subtitle="29 candidate variables; finite importance history",
      x="Importance (Z-score)",y="Features",fill="Decision") +
    ggplot2::scale_fill_manual(values=colors,
      breaks=c("Tentative","Confirmed","Rejected","Shadow"),drop=FALSE) +
    ggplot2::scale_y_discrete(limits=lev,labels=PAU_LABELS[lev],
      expand=ggplot2::expansion(add=c(0.6,1.2)))
  if(length(dense)) {
    dd <- do.call(rbind,dense); dd$Feature <- factor(dd$Feature,levels=lev)
    p <- p + ggridges::geom_ridgeline(data=dd,
      ggplot2::aes(x=x,y=Feature,height=height,fill=Decision,group=Feature),
      scale=1.10,alpha=0.95,min_height=0.001,color="#424242",linewidth=0.25)
  }
  if(length(spikes)) {
    ss <- do.call(rbind,spikes); ss$Feature <- factor(ss$Feature,levels=lev)
    p <- p + ggplot2::geom_point(data=ss,
      ggplot2::aes(x=x,y=Feature,fill=Decision),shape=21,size=2)
  }
  tab <- data.frame(Feature=PAU_CANDIDATES,Label=PAU_LABELS[PAU_CANDIDATES],
    Decision=decision,MedianImportance=med[PAU_CANDIDATES],
    N_Finite_History=as.integer(counts[PAU_CANDIDATES]))
  tab <- tab[order(-tab$MedianImportance),]
  pau_csv(tab,"Boruta_Decisions_29vars.csv",out_dir)
  pau_csv(long,"Boruta_Importance_History.csv",out_dir)
  pau_save_plot(p,"Figure01_Boruta_Ridge_29vars",out_dir,cfg,9,9.5)
  if(length(selected_nonrejected)>length(selected_confirmed))
    message("Boruta的Confirmed和Tentative均计入交集；Tentative标签原样保留。")
  list(fit=fit,confirmed=selected_confirmed,nonrejected=selected_nonrejected,
       tentative=PAU_CANDIDATES[decision=="Tentative"],table=tab,plot=p)
}


# 阶段2惩罚回归引擎：只处理四方法交集，保留既有图表样式。
pau_glmnet_labels <- function(v) {
  label_map <- c(A18OHF="18-OHF",A18OHB="18-OHB",A18OXOF="18-OXOF",
    A18OH11DOX="18-OH-DOC",A17OHP="17-OHP",`17OHP`="17-OHP",
    Deoxycortisol="11-Deoxycortisol",DHEAS="DHEA-S")
  out <- unname(label_map[v])
  ifelse(is.na(out),v,out)
}

# =============================================================================
# 下游预处理只使用交集变量；每折重新拟合，不借用被交集剔除的变量插补。
# 单变量缺失值用该训练子集的中位数；Gender始终用训练子集众数。
# =============================================================================
pau_valid_reg_vars <- function(vars,allow_empty=FALSE) {
  if(!is.character(vars) || anyNA(vars) || anyDuplicated(vars) ||
     any(!vars %in% PAU_CANDIDATES) || (!allow_empty && !length(vars)))
    stop("下游变量必须是29候选变量内的非重复原始列名。")
  invisible(TRUE)
}
pau_numeric_subset <- function(d,vars) {
  pau_valid_reg_vars(vars)
  if(!all(vars %in% names(d))) stop("缺少交集预测列: ",paste(setdiff(vars,names(d)),collapse=", "))
  x <- d[,vars,drop=FALSE]
  if("Gender" %in% vars) x$Gender <- pau_binary(x$Gender,"gender")
  for(v in vars) {
    z <- suppressWarnings(as.numeric(as.character(x[[v]])))
    bad <- !is.na(x[[v]]) & trimws(as.character(x[[v]]))!="" & is.na(z)
    if(any(bad) || any(is.infinite(z))) stop("交集列",v,"含无效数值。")
    x[[v]] <- z
  }
  x
}
pau_fit_subset_preprocess <- function(d,vars,cfg,seed) {
  x <- pau_numeric_subset(d,vars)
  if(any(vapply(x,function(v) all(is.na(v)),logical(1))))
    stop("交集变量在训练子集整列缺失，无法拟合插补。")
  gender_mode <- NULL
  if("Gender" %in% vars) {
    gender_mode <- as.numeric(names(which.max(table(x$Gender))))
    x$Gender[is.na(x$Gender)] <- gender_mode
  }
  imputer <- NULL; medians <- numeric(0)
  if(anyNA(x)) {
    if(length(vars)==1L) {
      medians <- stats::setNames(stats::median(x[[1L]],na.rm=TRUE),vars)
    } else imputer <- pau_seed(seed,caret::preProcess(x,method="bagImpute"))
  }
  list(candidates=vars,gender_mode=gender_mode,imputer=imputer,medians=medians,
    log_labs=cfg$log_labs,scope="Intersection predictors only")
}
pau_apply_subset_preprocess <- function(d,pp) {
  x <- pau_numeric_subset(d,pp$candidates)
  if("Gender" %in% pp$candidates) x$Gender[is.na(x$Gender)] <- pp$gender_mode
  for(v in names(pp$medians)) x[[v]][is.na(x[[v]])] <- pp$medians[[v]]
  if(!is.null(pp$imputer)) x <- as.data.frame(predict(pp$imputer,x))
  x <- x[,pp$candidates,drop=FALSE]
  if(any(!is.finite(as.matrix(x)))) stop("交集插补后存在非有限数值。")
  if(isTRUE(pp$log_labs)) {
    labs <- setdiff(pp$candidates,c("AGE","Gender","BMI","SBP","DBP"))
    if(length(labs)) {
      if(any(as.matrix(x[,labs,drop=FALSE])<=0)) stop("交集实验室变量对数变换要求数值>0。")
      x[labs] <- lapply(x[labs],log)
    }
  }
  x
}
pau_regression_data <- function(d,vars,cfg,design) {
  pau_valid_reg_vars(vars)
  pau_validate_10fold_design(design,nrow(d),d$Result)
  pp <- pau_fit_subset_preprocess(d,vars,cfg,cfg$cv_seed+30000L)
  x <- pau_apply_subset_preprocess(d,pp)
  fold_pp <- vector("list",10L)
  folds <- lapply(seq_along(design),function(i) {
    f <- design[[i]]; tr <- as.integer(f$train); va <- as.integer(f$validation)
    fp <- pau_fit_subset_preprocess(d[tr,,drop=FALSE],vars,cfg,cfg$cv_seed+30000L+i)
    fold_pp[[i]] <<- fp
    list(id=f$id,train_index=tr,validation_index=va,
      xtr=pau_apply_subset_preprocess(d[tr,,drop=FALSE],fp),
      xva=pau_apply_subset_preprocess(d[va,,drop=FALSE],fp),
      ytr=d$Result[tr],yva=d$Result[va])
  })
  pau_validate_shared_10fold(folds,nrow(d),d$Result,candidates=vars)
  list(x=x,folds=folds,preprocessing=pp,fold_preprocessing=fold_pp,candidates=vars)
}

pau_glmnet_scale_fit <- function(x) {
  m <- as.matrix(x);vars <- colnames(m)
  pau_check_candidates(x,candidates=vars)
  center <- colMeans(m); original_sd <- apply(m,2,stats::sd)
  scale_sd <- original_sd;constant <- is.na(scale_sd) | scale_sd==0
  scale_sd[constant] <- 1
  list(center=center,scale=scale_sd,original_sd=original_sd,
    constant=constant,candidates=vars)
}

# glmnet要求至少两列：只有一个交集变量时加全0内部列，绝不计入临床名单或图表。
pau_glmnet_matrix <- function(z) {
  z <- as.matrix(z)
  if(ncol(z)==1L) z <- cbind(z,.INTERNAL_ZERO_PAD=rep(0,nrow(z)))
  z
}
pau_glmnet_predict <- function(regression,x,s="lambda.min",type="response") {
  if(is.null(regression$fit) || is.null(regression$standardization))
    stop("该惩罚回归未拟合，不能产生预测。")
  if(is.character(s)) s <- switch(s,"lambda.min"=regression$lambda_min,
    "lambda.1se"=regression$lambda_1se,stop("s应为lambda.min、lambda.1se或数值。"))
  if(length(s)!=1L || !is.finite(s) || s<=0) stop("s必须为正有限lambda。")
  z <- pau_glmnet_scale_apply(x,regression$standardization)
  predict(regression$fit,newx=pau_glmnet_matrix(z),s=s,type=type)
}

pau_glmnet_cv <- function(folds,lambda,alpha) {
  vars <- colnames(folds[[1L]]$xtr)
  pau_validate_shared_10fold(folds,candidates=vars)
  auc <- matrix(NA_real_,nrow=10L,ncol=length(lambda),
    dimnames=list(vapply(folds,function(f)f$id,character(1)),
      paste0("lambda_",formatC(lambda,format="e",digits=12))))
  scalers <- vector("list",10L); constant_folds <- logical(10L)
  for(i in seq_along(folds)) {
    f <- folds[[i]];sc <- pau_glmnet_scale_fit(f$xtr);scalers[[i]]<-sc
    ztr <- pau_glmnet_scale_apply(f$xtr,sc);zva <- pau_glmnet_scale_apply(f$xva,sc)
    constant_folds[i] <- all(sc$constant)
    if(constant_folds[i]) {
      prob <- matrix(mean(f$ytr=="Yes"),nrow=nrow(zva),ncol=length(lambda))
    } else {
      mod <- glmnet::glmnet(pau_glmnet_matrix(ztr),as.integer(f$ytr=="Yes"),
        family="binomial",alpha=alpha,lambda=lambda,standardize=FALSE)
      if(!is.null(mod$jerr) && mod$jerr!=0) stop("交集glmnet折内拟合异常，jerr=",mod$jerr)
      prob <- as.matrix(predict(mod,newx=pau_glmnet_matrix(zva),s=lambda,type="response"))
    }
    auc[i,] <- vapply(seq_along(lambda),function(j) pau_auc(f$yva,prob[,j]),numeric(1))
  }
  names(scalers)<-rownames(auc)
  list(auc=auc,scalers=scalers,alpha=alpha,lambda=lambda,constant_folds=constant_folds)
}

pau_empty_regression <- function(model_label,file_prefix,figure_prefix,cfg,out_dir,
    reason="Empty four-method intersection") {
  empty <- data.frame(Model=character(0),Lambda=character(0),LambdaValue=numeric(0),
    RawVariable=character(0),Variable=character(0),Coefficient=numeric(0),
    AbsCoefficient=numeric(0),Direction=character(0),stringsAsFactors=FALSE)
  summary <- data.frame(Model=model_label,Alpha=NA_real_,
    Rule=c("lambda.min","lambda.1se"),Lambda=NA_real_,Mean_CV_AUC=NA_real_,CV_SE=NA_real_,
    N_Features=0L,Variables="",Status=reason,stringsAsFactors=FALSE)
  p <- ggplot2::ggplot()+ggplot2::annotate("text",x=0,y=0,
    label=paste(reason,"Penalized regression not fitted",sep="\n"))+
    ggplot2::labs(title=model_label)+ggplot2::theme_void()
  suffixes <- c(A="Coefficient_Path",B="CV",C="LambdaMin_Variable_Importance",
    D="Lambda1SE_Variable_Importance",E="LambdaMin_vs_Lambda1SE")
  for(letter in names(suffixes))
    pau_save_plot(p,paste0(figure_prefix,letter,"_",file_prefix,"_",suffixes[[letter]]),out_dir,cfg,7,6)
  if(file_prefix=="ElasticNet") {
    pau_save_plot(p,paste0(figure_prefix,"F_ElasticNet_Alpha_Tuning"),out_dir,cfg,8,6)
    pau_csv(data.frame(Alpha=numeric(0),Best_Lambda=numeric(0),
      Best_Mean_CV_AUC=numeric(0),CV_SE_At_Best=numeric(0),Selected=logical(0)),
      "ElasticNet_Alpha_CV_Summary.csv",out_dir)
  }
  pau_csv(summary,paste0(file_prefix,"_Lambda_Summary.csv"),out_dir)
  pau_csv(empty,paste0(file_prefix,"_LambdaMin_Nonzero_Coefficients.csv"),out_dir)
  pau_csv(empty,paste0(file_prefix,"_Lambda1SE_Nonzero_Coefficients.csv"),out_dir)
  pau_csv(data.frame(Model=model_label,Alpha=NA_real_,Lambda=NA_real_,
    LogLambda=NA_real_,Mean_AUC=NA_real_,SD=NA_real_,SE=NA_real_,N_Nonzero=0L,
    IsLambdaMin=FALSE,IsLambda1SE=FALSE,Status=reason),paste0(file_prefix,"_CV_Path.csv"),out_dir)
  list(fit=NULL,status=reason,model_label=model_label,alpha=NA_real_,
    lambda_min=NA_real_,lambda_1se=NA_real_,selected_min=character(0),
    selected_1se=character(0),candidates=character(0),nonzero_min=empty,nonzero_1se=empty,
    lambda_summary=summary,cv=data.frame(),fold_auc=matrix(numeric(0),nrow=0,ncol=0),
    standardization=NULL,plots=list(path=p,cv=p,importance_min=p,importance_1se=p,lambda_compare=p))
}

pau_glmnet_scale_apply <- function(x,scaler) {
  m <- as.matrix(x)
  if(anyDuplicated(colnames(m)) || !setequal(colnames(m),scaler$candidates))
    stop("惩罚回归预测/标准化数据须包含保存的交集列，使用原始列名。")
  m <- m[,scaler$candidates,drop=FALSE]
  z <- as.matrix(scale(m,center=scaler$center,scale=scaler$scale))
  if(any(!is.finite(z))) stop("惩罚回归标准化后存在非有限数值。")
  z
}

pau_glmnet_nonzero_coef <- function(fit,s,lambda_label,tol,model_label) {
  co <- as.matrix(stats::coef(fit,s=s))
  d <- data.frame(Model=model_label,Lambda=lambda_label,LambdaValue=s,
    RawVariable=rownames(co),Variable=pau_glmnet_labels(rownames(co)),
    Coefficient=as.numeric(co[,1]),stringsAsFactors=FALSE)
  d <- d[d$RawVariable!=".INTERNAL_ZERO_PAD" & abs(d$Coefficient)>tol,,drop=FALSE]
  d$AbsCoefficient <- abs(d$Coefficient)
  d$Direction <- ifelse(d$Coefficient>0,"Positive","Negative")
  d <- d[order(-d$AbsCoefficient),,drop=FALSE]
  rownames(d) <- NULL
  d
}

pau_glmnet_importance_plot <- function(selected_df,plot_title) {
  d <- selected_df[selected_df$RawVariable!="(Intercept)",,drop=FALSE]
  if(!nrow(d)) return(ggplot2::ggplot() +
    ggplot2::annotate("text",x=0,y=0,label="No variables selected") +
    ggplot2::labs(title=plot_title) + ggplot2::theme_void() +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5,face="bold")))
  d <- d[order(d$AbsCoefficient),,drop=FALSE]
  d$Variable <- factor(d$Variable,levels=d$Variable)
  ggplot2::ggplot(d,ggplot2::aes(Variable,AbsCoefficient,fill=Direction)) +
    ggplot2::geom_col(width=0.7) +
    ggplot2::geom_text(ggplot2::aes(label=sprintf("%.4f",Coefficient)),
      hjust=-0.05,size=3) +
    ggplot2::coord_flip(clip="off") +
    ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=c(0,0.18))) +
    ggplot2::scale_fill_manual(values=c(Positive="#B2182B",Negative="#2166AC")) +
    ggplot2::labs(title=plot_title,x=NULL,y="|Standardized coefficient|",fill=NULL) +
    ggplot2::theme_minimal(base_size=11) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5,face="bold"),
      panel.grid.minor=ggplot2::element_blank())
}

pau_glmnet_lambda_compare_plot <- function(df_min,df_1se,model_label) {
  rules <- c("lambda.min","lambda.1se")
  d <- rbind(df_min,df_1se)
  d <- d[d$RawVariable!="(Intercept)",,drop=FALSE]
  d$Lambda <- factor(d$Lambda,levels=rules)
  d <- d[order(d$Lambda,d$AbsCoefficient),,drop=FALSE]
  d$Key <- if(nrow(d)) paste(d$RawVariable,d$Lambda,sep="___") else character(0)
  empty_rules <- setdiff(rules,as.character(unique(d$Lambda)))
  empty <- data.frame(Lambda=factor(empty_rules,levels=rules),
    Key=if(length(empty_rules)) paste0("empty___",empty_rules) else character(0),
    Variable=rep("No variables selected",length(empty_rules)),
    AbsCoefficient=rep(0,length(empty_rules)))
  keys <- c(d$Key,empty$Key)
  labels <- stats::setNames(c(d$Variable,empty$Variable),keys)
  d$Key <- factor(d$Key,levels=keys)
  empty$Key <- factor(empty$Key,levels=keys)
  p <- ggplot2::ggplot(d,ggplot2::aes(AbsCoefficient,Key,fill=Direction)) +
    ggplot2::geom_col(width=0.7,orientation="y") +
    ggplot2::facet_wrap(~Lambda,nrow=1,scales="free_y",drop=FALSE) +
    ggplot2::scale_y_discrete(labels=labels) +
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(0,0.18))) +
    ggplot2::scale_fill_manual(values=c(Positive="#B2182B",Negative="#2166AC")) +
    ggplot2::labs(title=paste0(model_label,": lambda.min vs lambda.1se"),
      x="|Standardized coefficient|",y=NULL,fill=NULL) +
    ggplot2::theme_minimal(base_size=11) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5,face="bold"),
      panel.grid.minor=ggplot2::element_blank())
  if(nrow(empty)) p <- p + ggplot2::geom_text(data=empty,
    ggplot2::aes(x=0,y=Key,label=Variable),inherit.aes=FALSE,hjust=0,size=3)
  p
}

# 保存参考代码的base R图样式；ggplot版本另存于结果对象供组合面板使用。
pau_glmnet_save_base <- function(draw,file_stem,out_dir,cfg,width=7,height=6) {
  if(is.null(out_dir)) return(invisible(NULL))
  grDevices::pdf(file.path(out_dir,paste0(file_stem,".pdf")),
    width=width,height=height,useDingbats=FALSE)
  tryCatch(draw(),finally=grDevices::dev.off())
  if(isTRUE(cfg$save_png)) {
    grDevices::png(file.path(out_dir,paste0(file_stem,".png")),
      width=width,height=height,units="in",res=cfg$png_dpi)
    tryCatch(draw(),finally=grDevices::dev.off())
  }
  invisible(NULL)
}


pau_penalized <- function(x,y,folds,cfg,out_dir,alpha=1,
    model_label="Lasso",file_prefix="LASSO",figure_prefix="Figure02",
    precomputed_cv=NULL) {
  cfg <- pau_enforce_10fold(cfg)
  vars <- colnames(x)
  pau_check_candidates(x,candidates=vars)
  pau_validate_shared_10fold(folds,nrow(x),y,candidates=vars)
  message("[Stage 2] ",model_label,": 交集",length(vars),"变量；alpha=",alpha,
          "；折内手工标准化，按CV AUC选择lambda。")
  if(length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>1)
    stop("用于变量筛选的alpha必须为(0,1]内的一个有限数值。")
  lambda <- sort(unique(cfg$lambda_grid),decreasing=TRUE)
  if(length(lambda)<2L || any(!is.finite(lambda)) || any(lambda<=0))
    stop("lambda_grid须至少含两个不同的正有限数值。")
  tol <- cfg$lasso_coef_tol
  if(length(tol)!=1L || !is.finite(tol) || tol<0)
    stop("lasso_coef_tol必须为非负有限数值。")
  cv_result <- if(is.null(precomputed_cv))
    pau_glmnet_cv(folds,lambda,alpha) else precomputed_cv
  if(!isTRUE(all.equal(cv_result$alpha,alpha)) ||
     !identical(cv_result$lambda,lambda) ||
     !identical(rownames(cv_result$auc),vapply(folds,function(f)f$id,character(1))))
    stop("已有CV记录与本次alpha/lambda/折索引不一致。")
  auc <- cv_result$auc; fold_scalers <- cv_result$scalers
  cvmean <- colMeans(auc)
  cvsd <- apply(auc,2,stats::sd)
  cvse <- cvsd/sqrt(nrow(auc))
  # AUC越大越好：lambda.min沿用glmnet命名，但按最大AUC选取。
  # AUC并列时取最大的lambda；lambda.1se用最佳AUC减其SE作下限。
  best <- which(cvmean>=max(cvmean)-1e-12)
  imin <- best[which.max(lambda[best])]
  eligible <- which(cvmean>=cvmean[imin]-cvse[imin]-1e-12)
  i1se <- eligible[which.max(lambda[eligible])]
  full_scaler <- pau_glmnet_scale_fit(x)
  x_scale <- pau_glmnet_scale_apply(x,full_scaler)
  final <- glmnet::glmnet(pau_glmnet_matrix(x_scale),as.integer(y=="Yes"),family="binomial",
    alpha=alpha,lambda=lambda,standardize=FALSE)
  if(!is.null(final$jerr) && final$jerr!=0)
    stop("glmnet完整训练拟合未正常完成，jerr=",final$jerr)
  betas <- as.matrix(stats::coef(final,s=lambda))[-1,,drop=FALSE]
  betas <- betas[vars,,drop=FALSE]
  pick <- function(i) vars[abs(betas[vars,i])>tol]
  selected_min <- pick(imin); selected_1se <- pick(i1se)
  df_min <- pau_glmnet_nonzero_coef(final,lambda[imin],"lambda.min",tol,model_label)
  df_1se <- pau_glmnet_nonzero_coef(final,lambda[i1se],"lambda.1se",tol,model_label)
  # 两种lambda的后续建模名单都使用RawVariable；展示标签仅用于图表。
  stopifnot(setequal(selected_min,setdiff(df_min$RawVariable,"(Intercept)")),
    setequal(selected_1se,setdiff(df_1se$RawVariable,"(Intercept)")))
  cvtab <- data.frame(Model=model_label,Alpha=alpha,Lambda=lambda,LogLambda=log(lambda),
    Mean_AUC=cvmean,SD=cvsd,SE=cvse,N_Nonzero=colSums(abs(betas)>tol),
    IsLambdaMin=seq_along(lambda)==imin,IsLambda1SE=seq_along(lambda)==i1se)
  coeflong <- data.frame(
    Feature=rep(rownames(betas),times=ncol(betas)),
    Lambda=rep(lambda,each=nrow(betas)),
    Coefficient=as.vector(betas),stringsAsFactors=FALSE)
  coeflong$LogLambda <- log(coeflong$Lambda)
  coeflong$Variable <- pau_glmnet_labels(coeflong$Feature)
  marks <- data.frame(LogLambda=log(lambda[c(imin,i1se)]),
    Rule=c("lambda.min","lambda.1se"))
  rule_colors <- c("lambda.min"="red","lambda.1se"="blue")
  breaks <- pretty(range(log(lambda)),n=8L)
  breaks <- breaks[breaks>=min(log(lambda)) & breaks<=max(log(lambda))]
  top_labels <- vapply(breaks,function(v)
    cvtab$N_Nonzero[which.min(abs(cvtab$LogLambda-v))],numeric(1))
  xscale <- ggplot2::scale_x_continuous(breaks=breaks,
    sec.axis=ggplot2::dup_axis(breaks=breaks,labels=top_labels,
                              name="Number of nonzero coefficients"))
  ppath <- ggplot2::ggplot(coeflong,
    ggplot2::aes(LogLambda,Coefficient,color=Feature,group=Feature)) +
    ggplot2::geom_line(linewidth=0.45,alpha=0.85) +
    ggplot2::geom_vline(xintercept=marks$LogLambda[1],
      linetype="dashed",color="red",linewidth=0.5) +
    ggplot2::geom_vline(xintercept=marks$LogLambda[2],
      linetype="dashed",color="blue",linewidth=0.5) +
    xscale + pau_theme() + ggplot2::theme(legend.position="none") +
    ggplot2::labs(title=paste0(model_label," Coefficient Paths (alpha=",alpha,")"),x="Log Lambda",
      y="Standardized coefficients")
  pcv <- ggplot2::ggplot(cvtab,ggplot2::aes(LogLambda,Mean_AUC)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin=Mean_AUC-SE,
      ymax=Mean_AUC+SE),width=0.035,color="grey65",linewidth=0.3) +
    ggplot2::geom_line(color="#E54B4B",linewidth=0.4) +
    ggplot2::geom_point(color="#E54B4B",size=1.1) +
    ggplot2::geom_vline(data=marks,ggplot2::aes(xintercept=LogLambda,color=Rule),
      linetype="dashed",linewidth=0.5,inherit.aes=FALSE) +
    ggplot2::scale_color_manual(values=rule_colors,
      breaks=c("lambda.min","lambda.1se")) +
    xscale + pau_theme() + ggplot2::theme(legend.position="bottom") +
    ggplot2::labs(title=paste0(model_label," Cross-Validation (alpha=",alpha,")"),x="Log Lambda",
      y="CV AUC",color=NULL,
      subtitle=sprintf("%d folds x %d repeats; bars show CV SE",
                       cfg$cv_folds,cfg$cv_repeats))
  coef_selected <- data.frame(Feature=vars,
    Label=pau_glmnet_labels(vars),
    Beta_LambdaMin=betas[vars,imin],
    Beta_Lambda1SE=betas[vars,i1se],
    Selected_LambdaMin=vars %in% selected_min,
    Selected_Lambda1SE=vars %in% selected_1se)
  summary_tab <- data.frame(Model=model_label,Alpha=alpha,Rule=c("lambda.min","lambda.1se"),
    Lambda=lambda[c(imin,i1se)],Mean_CV_AUC=cvmean[c(imin,i1se)],
    CV_SE=cvse[c(imin,i1se)],
    N_Features=c(length(selected_min),length(selected_1se)),Status="Fitted",
    Variables=c(paste(selected_min,collapse=";"),paste(selected_1se,collapse=";")))
  scale_table <- function(sc,id) data.frame(Dataset=id,
    RawVariable=vars,Center=unname(sc$center),
    OriginalSD=unname(sc$original_sd),ScaleUsed=unname(sc$scale),
    ConstantInTrainingSubset=unname(sc$constant))
  scaler_tab <- rbind(scale_table(full_scaler,"FullTraining"),
    do.call(rbind,lapply(seq_along(fold_scalers),function(i)
      scale_table(fold_scalers[[i]],names(fold_scalers)[i]))))
  pau_csv(cvtab,paste0(file_prefix,"_CV_Path.csv"),out_dir)
  pau_csv(coeflong,paste0(file_prefix,"_Coefficient_Paths.csv"),out_dir)
  pau_csv(coef_selected,paste0(file_prefix,"_Selected_Coefficients.csv"),out_dir)
  pau_csv(df_min,paste0(file_prefix,"_LambdaMin_Nonzero_Coefficients.csv"),out_dir)
  pau_csv(df_1se,paste0(file_prefix,"_Lambda1SE_Nonzero_Coefficients.csv"),out_dir)
  pau_csv(summary_tab,paste0(file_prefix,"_Lambda_Summary.csv"),out_dir)
  pau_csv(scaler_tab,paste0(file_prefix,"_Standardization_Parameters.csv"),out_dir)
  pau_csv(data.frame(VariableIndex=seq_along(vars),
    RawVariable=vars,Variable=pau_glmnet_labels(vars)),
    paste0(file_prefix,"_Path_Variable_Index.csv"),out_dir)
  pau_csv(data.frame(Fold=rownames(auc),auc,check.names=FALSE),
    paste0(file_prefix,"_Fold_AUC.csv"),out_dir)
  draw_path <- function() {
    if(any(betas!=0)) {
      graphics::plot(final,xvar="lambda",sign.lambda=1,label=TRUE)
    } else {
      graphics::plot(range(log(lambda)),c(-0.1,0.1),type="n",
        xlab=expression(log(lambda)),ylab="Coefficients")
      graphics::text(mean(log(range(lambda))),0,
        "No nonzero coefficients along the supplied lambda path",cex=0.8)
    }
    graphics::grid()
    graphics::abline(v=log(lambda[imin]),col="red",lty=2,lwd=1)
    graphics::abline(v=log(lambda[i1se]),col="blue",lty=2,lwd=1)
    graphics::legend("topright",inset=0.10,
      legend=c(paste("lambda.min =",round(lambda[imin],5)),
               paste("lambda.1se =",round(lambda[i1se],5))),
      col=c("red","blue"),lty=2,lwd=2,cex=0.8)
  }
  draw_cv <- function() {
    graphics::par(mar=c(5,4,4,2)+0.1)
    yr <- range(cvmean-cvse,cvmean+cvse)
    if(diff(yr)==0) yr <- yr+c(-0.02,0.02)
    graphics::plot(log(lambda),cvmean,type="n",ylim=yr,
      xlab=expression(log(lambda)),ylab="CV AUC")
    graphics::segments(log(lambda),cvmean-cvse,log(lambda),cvmean+cvse,
      col="grey65",lwd=1)
    cap <- diff(range(log(lambda)))*0.003
    graphics::segments(log(lambda)-cap,cvmean-cvse,
      log(lambda)+cap,cvmean-cvse,col="grey65")
    graphics::segments(log(lambda)-cap,cvmean+cvse,
      log(lambda)+cap,cvmean+cvse,col="grey65")
    graphics::points(log(lambda),cvmean,pch=20,col="red",cex=0.8)
    graphics::axis(3,at=breaks,labels=top_labels,tick=FALSE,cex.axis=0.8)
    graphics::abline(v=log(lambda[imin]),col="red",lty=2,lwd=1)
    graphics::abline(v=log(lambda[i1se]),col="blue",lty=2,lwd=1)
    graphics::legend("bottomright",inset=0.05,
      legend=c(paste("lambda.min =",round(lambda[imin],5)),
               paste("lambda.1se =",round(lambda[i1se],5))),
      col=c("red","blue"),lty=2,lwd=2,cex=0.8)
  }
  pmin <- pau_glmnet_importance_plot(df_min,paste(model_label,"Variable Importance (lambda.min)"))
  p1se <- pau_glmnet_importance_plot(df_1se,paste(model_label,"Variable Importance (lambda.1se)"))
  pcompare <- pau_glmnet_lambda_compare_plot(df_min,df_1se,model_label)
  pau_glmnet_save_base(draw_path,paste0(figure_prefix,"A_",file_prefix,"_Coefficient_Path"),out_dir,cfg)
  pau_glmnet_save_base(draw_cv,paste0(figure_prefix,"B_",file_prefix,"_CV"),out_dir,cfg)
  pau_save_plot(pmin,paste0(figure_prefix,"C_",file_prefix,"_LambdaMin_Variable_Importance"),out_dir,cfg,
    width=8,height=max(4,2+0.32*length(selected_min)))
  pau_save_plot(p1se,paste0(figure_prefix,"D_",file_prefix,"_Lambda1SE_Variable_Importance"),out_dir,cfg,
    width=8,height=max(4,2+0.32*length(selected_1se)))
  pau_save_plot(pcompare,paste0(figure_prefix,"E_",file_prefix,"_LambdaMin_vs_Lambda1SE"),out_dir,cfg,12,6)
  message("\n========== ",model_label," lambda与入选变量（不计截距） ==========\n")
  print(summary_tab[,c("Rule","Lambda","Mean_CV_AUC","CV_SE","N_Features")],
    row.names=FALSE)
  message("lambda.min变量（原始列名）:"); print(selected_min)
  message("lambda.1se变量（原始列名）:"); print(selected_1se)
  message("系数图的条长为|标准化系数|，标签为带符号系数；不是RF置换重要性。")
  list(fit=final,status="Fitted",candidates=vars,model_label=model_label,alpha=alpha,lambda_min=lambda[imin],lambda_1se=lambda[i1se],
    selected_min=selected_min,selected_1se=selected_1se,cv=cvtab,
    coef=coef_selected,nonzero_min=df_min,nonzero_1se=df_1se,
    lambda_summary=summary_tab,fold_auc=auc,criterion="auc",
    standardization=full_scaler,fold_standardization=fold_scalers,cv_constant_folds=cv_result$constant_folds,
    coefficient_scale="manual z-score; per-1-SD predictor change; intercept separate",
    cv_summary=list(lambda=lambda,cvm=cvmean,cvsd=cvse,nzero=cvtab$N_Nonzero,
      lambda.min=lambda[imin],lambda.1se=lambda[i1se],type.measure="auc",
      method="manual fold-local preprocessing and standardization"),
    plots=list(path=ppath,cv=pcv,importance_min=pmin,
      importance_1se=p1se,lambda_compare=pcompare))
}



# Elastic Net：alpha在预设网格中调参；两个lambda版本使用同一个选定alpha。
# 与LASSO使用完全相同的患者CV折、lambda网格和折内标准化算法。
pau_enet <- function(x,y,folds,cfg,out_dir) {
  cfg <- pau_normalize_enet_config(cfg)
  cfg <- pau_enforce_10fold(cfg)
  pau_validate_shared_10fold(folds,nrow(x),y,candidates=colnames(x))
  fixed <- cfg[["enet_alpha"]]
  alphas <- if(is.null(fixed)) cfg[["enet_alpha_grid"]] else fixed
  if(!length(alphas) || any(!is.finite(alphas)) || any(alphas<=0 | alphas>=1))
    stop("Elastic Net的alpha必须严格在0与1之间；alpha=1由LASSO单独处理。")
  if(!is.null(fixed) && length(fixed)!=1L) stop("enet_alpha必须为单值或NULL。")
  lambda <- sort(unique(cfg$lambda_grid),decreasing=TRUE)
  if(length(lambda)<2L || any(!is.finite(lambda)) || any(lambda<=0))
    stop("lambda_grid须至少含两个不同的正有限数值。")
  cv_results <- lapply(alphas,function(a) {
    message("  Elastic Net alpha=",a,"：共享患者CV折评价全部lambda。")
    pau_glmnet_cv(folds,lambda,a)
  })
  paths <- lapply(seq_along(alphas),function(i) {
    av <- colMeans(cv_results[[i]]$auc)
    sdv <- apply(cv_results[[i]]$auc,2,stats::sd)
    data.frame(Alpha=alphas[i],Lambda=lambda,LogLambda=log(lambda),
      Mean_AUC=av,SD=sdv,SE=sdv/sqrt(length(folds)))
  })
  best_by_alpha <- do.call(rbind,lapply(seq_along(alphas),function(i) {
    z <- paths[[i]]; ids <- which(z$Mean_AUC>=max(z$Mean_AUC)-1e-12)
    j <- ids[which.max(z$Lambda[ids])]
    data.frame(Alpha=alphas[i],Best_Lambda=z$Lambda[j],
      Best_Mean_CV_AUC=z$Mean_AUC[j],CV_SE_At_Best=z$SE[j])
  }))
  tied <- which(best_by_alpha$Best_Mean_CV_AUC>=
                max(best_by_alpha$Best_Mean_CV_AUC)-1e-12)
  # 预先规定并列规则：选较大的alpha；不按测试集结果决定。
  chosen <- tied[which.max(best_by_alpha$Alpha[tied])]
  alpha <- alphas[chosen]; best_by_alpha$Selected <- seq_along(alphas)==chosen
  all_paths <- do.call(rbind,paths)
  p <- ggplot2::ggplot(all_paths,
    ggplot2::aes(LogLambda,Mean_AUC,color=factor(Alpha),group=Alpha)) +
    ggplot2::geom_line(linewidth=0.65) + pau_theme() +
    ggplot2::theme(legend.position="bottom") +
    ggplot2::labs(title="Elastic Net Alpha Tuning",
      subtitle=paste("Selected alpha:",alpha,"; shared CV folds; maximum mean AUC"),
      x="Log Lambda",y="Mean CV AUC",color="Alpha")
  pau_csv(best_by_alpha,"ElasticNet_Alpha_CV_Summary.csv",out_dir)
  pau_csv(all_paths,"ElasticNet_All_Alpha_Lambda_CV_Paths.csv",out_dir)
  pau_csv(do.call(rbind,lapply(seq_along(alphas),function(i)
    data.frame(Alpha=alphas[i],Fold=rownames(cv_results[[i]]$auc),
      cv_results[[i]]$auc,check.names=FALSE))),"ElasticNet_All_Alpha_Fold_AUC.csv",out_dir)
  pau_save_plot(p,"Figure08F_ElasticNet_Alpha_Tuning",out_dir,cfg,8,6)
  fit <- pau_penalized(x,y,folds,cfg,out_dir,alpha=alpha,
    model_label="Elastic Net",file_prefix="ElasticNet",figure_prefix="Figure08",
    precomputed_cv=cv_results[[chosen]])
  fit$alpha_grid <- alphas; fit$alpha_tuning <- best_by_alpha
  fit$alpha_cv_paths <- all_paths; fit$plots$alpha_tuning <- p
  fit$alpha_choice <- if(is.null(fixed)) "maximum_mean_cv_auc" else "prespecified_fixed"
  fit
}

pau_model_compare_plot <- function(df_lasso,df_enet,lambda_label) {
  rules <- c("Lasso","Elastic Net")
  d <- rbind(df_lasso,df_enet)
  d <- d[d$RawVariable!="(Intercept)",,drop=FALSE]
  d$Model <- factor(d$Model,levels=rules)
  d <- d[order(d$Model,d$AbsCoefficient),,drop=FALSE]
  d$Key <- if(nrow(d)) paste(d$RawVariable,d$Model,sep="___") else character(0)
  empty_rules <- setdiff(rules,as.character(unique(d$Model)))
  empty <- data.frame(Model=factor(empty_rules,levels=rules),
    Key=if(length(empty_rules)) paste0("empty___",empty_rules) else character(0),
    Variable=rep("No variables selected",length(empty_rules)))
  keys <- c(d$Key,empty$Key)
  labels <- stats::setNames(c(d$Variable,empty$Variable),keys)
  d$Key <- factor(d$Key,levels=keys); empty$Key <- factor(empty$Key,levels=keys)
  p <- ggplot2::ggplot(d,ggplot2::aes(AbsCoefficient,Key,fill=Direction)) +
    ggplot2::geom_col(width=0.7,orientation="y") +
    ggplot2::facet_wrap(~Model,nrow=1,scales="free_y",drop=FALSE) +
    ggplot2::scale_y_discrete(labels=labels) +
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(0,0.18))) +
    ggplot2::scale_fill_manual(values=c(Positive="#B2182B",Negative="#2166AC")) +
    ggplot2::labs(title=paste0("Lasso vs Elastic Net (",lambda_label,")"),
      x="|Standardized coefficient|",y=NULL,fill=NULL) +
    ggplot2::theme_minimal(base_size=11) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5,face="bold"),
      panel.grid.minor=ggplot2::element_blank())
  if(nrow(empty)) p <- p + ggplot2::geom_text(data=empty,
    ggplot2::aes(x=0,y=Key,label=Variable),inherit.aes=FALSE,hjust=0,size=3)
  p
}

# =============================================================================
# 单因素Logistic：训练集内插补后的原始尺度；连续变量每1 SD，Gender原始因子。
# 与参考代码一致：MLE glm、双侧Wald P、exp(beta +/- 1.96*SE)，严格原始P<0.05。
# 模型失败/不收敛保留一行并记录状态；不自动改用Firth或调整P值。
# =============================================================================
pau_fmt_p <- function(p) ifelse(is.na(p),"-",
  ifelse(p<0.001,"<0.001",sprintf("%.3f",p)))
pau_fmt_or <- function(or,lo,hi) ifelse(is.na(or) | is.na(lo) | is.na(hi),"-",
  sprintf("%.2f (%.2f-%.2f)",or,lo,hi))

# 仅控制森林图输出高度（英寸）；字体不缩小，每一变量行约0.23英寸。
pau_univ_forest_height <- function(n) max(4,1.8+0.23*as.integer(n))

pau_univ_forest <- function(tab,title) {
  if(!nrow(tab)) return(ggplot2::ggplot()+
    ggplot2::annotate("text",x=0,y=0,label="No P < 0.05 variables selected")+
    ggplot2::labs(title=title)+ggplot2::theme_void())
  d <- tab
  levels_y <- rev(d$Variable)
  d$Variable <- factor(d$Variable,levels=levels_y)
  good <- with(d,is.finite(OR) & is.finite(CI_low) & is.finite(CI_high) &
                 OR>0 & CI_low>0 & CI_high>0)
  drawable <- d[good,,drop=FALSE]; missing <- d[!good,,drop=FALSE]
  if(nrow(drawable)) {
    x_lower <- min(drawable$CI_low)*0.8
    x_upper <- max(drawable$CI_high)*3
    if(!is.finite(x_upper)) x_upper <- max(drawable$CI_high)
    if(!is.finite(x_lower) || x_lower<=0) x_lower <- min(drawable$CI_low)
  } else {x_lower <- 0.2; x_upper <- 5}
  # 图上最上两行：文字放在CI左端左侧，间隔0.055个log10单位。
  # 其他各行保留上一版的数值标注位置，不移动点和置信区间线。
  top_two <- head(as.character(tab$Variable),2L)
  left <- drawable[as.character(drawable$Variable)%in%top_two,,drop=FALSE]
  regular <- drawable[!as.character(drawable$Variable)%in%top_two,,drop=FALSE]
  left$LabelX <- left$CI_low/(10^0.055)
  p <- ggplot2::ggplot(drawable,ggplot2::aes(OR,Variable,color=Significance))+
    ggplot2::geom_vline(xintercept=1,linetype="dashed",color="grey50")+
    ggplot2::geom_errorbar(ggplot2::aes(xmin=CI_low,xmax=CI_high),
      width=0.3,linewidth=0.6,orientation="y")+
    ggplot2::geom_point(size=2.5)+
    ggplot2::geom_text(data=regular,
      ggplot2::aes(label=paste0("              ",OR_95CI)),
      hjust=-0.15,size=2.6,color="black")+
    ggplot2::geom_text(data=left,ggplot2::aes(x=LabelX,label=OR_95CI),
      hjust=1,size=2.6,color="black")+
    ggplot2::scale_x_log10(limits=c(x_lower,x_upper))+
    ggplot2::scale_y_discrete(limits=levels_y,
      labels=function(x)sub(" \\((per 1 SD|Male vs Female)\\)$","",x),drop=FALSE)+
    ggplot2::scale_color_manual(values=c(`P < 0.05`="#D55E00",`P >= 0.05`="grey60",
      `Not estimable`="grey60"),breaks=c("P < 0.05","P >= 0.05"),
      labels=c(expression(italic(P)<0.05),expression(italic(P)>=0.05)))+
    ggplot2::coord_cartesian(clip="off")+
    ggplot2::labs(title=title,x="Odds Ratio (log scale)",y=NULL,color=NULL,
      subtitle="Continuous variables: per 1 SD; Gender: Male vs Female")+
    ggplot2::theme_minimal(base_size=11)+
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5,face="bold",size=12),
      legend.position="bottom",panel.grid.minor=ggplot2::element_blank())
  if(nrow(missing)) p <- p+ggplot2::geom_text(data=missing,
    ggplot2::aes(x=1,y=Variable,label="Not estimable / CI not finite"),
    inherit.aes=FALSE,hjust=0,size=2.6,color="grey50")
  p
}

pau_univ <- function(x_imputed,y,cfg,out_dir) {
  pau_check_candidates(x_imputed)
  message("[2/4] Univariable Logistic: 29变量分别拟合；连续变量每1 SD；Gender Male vs Female。")
  y <- factor(y,levels=c("No","Yes"))
  if(anyNA(y) || length(y)!=nrow(x_imputed)) stop("单因素结局不完整。")
  fits <- stats::setNames(vector("list",29L),PAU_CANDIDATES)
  rows <- lapply(PAU_CANDIDATES,function(v) {
    cat_var <- v=="Gender"; raw <- x_imputed[[v]]
    label <- if(cat_var) "Gender (Male vs Female)" else
      paste0(pau_glmnet_labels(v)," (per 1 SD)")
    row <- data.frame(RawVariable=v,Variable=label,N=length(y),
      Scale=if(cat_var) "Male vs Female" else "Per 1 SD, imputed original scale",
      Center=if(cat_var) NA_real_ else mean(raw),
      SD=if(cat_var) NA_real_ else stats::sd(raw),
      Beta=NA_real_,SE=NA_real_,OR=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
      P=NA_real_,ModelConverged=FALSE,Status="Not fitted",Warning="",
      stringsAsFactors=FALSE)
    if(length(unique(raw))<2L) {
      row$Status <- "Constant predictor; not estimable"
      return(row)
    }
    x <- if(cat_var) factor(ifelse(raw==1,"Male","Female"),
      levels=c("Female","Male")) else as.numeric(scale(raw))
    if(cat_var) contrasts(x) <- stats::contr.treatment(levels(x),base=1)
    warnings <- character(0); error <- NULL
    m <- tryCatch(withCallingHandlers(stats::glm(y~x,
      data=data.frame(y=y,x=x),family=stats::binomial()),warning=function(w) {
        warnings <<- c(warnings,conditionMessage(w))
        invokeRestart("muffleWarning")
      }),error=function(e) {error <<- conditionMessage(e);NULL})
    row$Warning <- paste(unique(warnings),collapse="; ")
    if(is.null(m)) {row$Status <- paste("Fit failed:",error);return(row)}
    fits[[v]] <<- m
    row$ModelConverged <- isTRUE(m$converged)
    co <- summary(m)$coefficients
    term <- grep("^x",rownames(co),value=TRUE)
    if(length(term)!=1L) {row$Status <- "Coefficient not estimable";return(row)}
    beta <- co[term,"Estimate"]; se <- co[term,"Std. Error"]
    if(!isTRUE(m$converged) || !is.finite(beta) || !is.finite(se) || se<=0) {
      row$Status <- "Not converged / coefficient not estimable"
      return(row)
    }
    row$Beta <- beta; row$SE <- se
    row$OR <- exp(beta);row$CI_low <- exp(beta-1.96*se);row$CI_high <- exp(beta+1.96*se)
    row$P <- co[term,"Pr(>|z|)"]
    row$Status <- if(length(warnings)) "Estimated; inspect warnings" else "Estimated"
    if(!all(is.finite(c(row$OR,row$CI_low,row$CI_high))) || row$CI_low<=0)
      row$Status <- paste(row$Status,"OR/CI overflow or underflow",sep="; ")
    row
  })
  tab <- do.call(rbind,rows)
  tab$Selected <- is.finite(tab$P) & tab$P<0.05
  tab$P_fmt <- pau_fmt_p(tab$P)
  tab$OR_95CI <- pau_fmt_or(tab$OR,tab$CI_low,tab$CI_high)
  tab$Significance <- ifelse(is.na(tab$P),"Not estimable",
    ifelse(tab$Selected,"P < 0.05","P >= 0.05"))
  tab <- tab[order(-tab$OR,na.last=TRUE),,drop=FALSE];rownames(tab)<-NULL
  selected <- PAU_CANDIDATES[PAU_CANDIDATES %in% tab$RawVariable[tab$Selected]]
  plot_all <- pau_univ_forest(tab,"Univariable Logistic Regression - OR per 1 SD (95% CI)")
  plot_selected <- pau_univ_forest(tab[tab$Selected,,drop=FALSE],
    "Univariable Logistic Regression - P < 0.05 Variables")
  pau_csv(tab,"Univariable_Logistic_All29_OR_Wald_P.csv",out_dir)
  pau_csv(tab[tab$Selected,,drop=FALSE],"Univariable_Logistic_P_lt_005_Selected.csv",out_dir)
  pau_save_plot(plot_all,"Figure02A_Univariable_Logistic_Forest_All29",out_dir,cfg,
    9,pau_univ_forest_height(nrow(tab)))
  pau_save_plot(plot_selected,"Figure02B_Univariable_Logistic_Forest_Selected",out_dir,cfg,
    9,pau_univ_forest_height(length(selected)))
  message("单因素P<0.05入选数: ",length(selected));print(selected)
  if(any(tab$Warning!="") || any(is.na(tab$P)) || any(grepl("overflow",tab$Status)))
    message("单因素拟合诊断已保存在结果表的Status/Warning列，请核对对应变量。")
  list(selected=selected,table=tab,fits=fits,plot=plot_all,
    plots=list(all=plot_all,selected=plot_selected),criterion="Unadjusted two-sided Wald P < 0.05",
    continuous_scale="per 1 SD of train-only imputed original values",
    categorical_scale="Gender: Male vs Female")
}

pau_rfe_path <- function(x,y,cfg,keep_sizes) {
  p <- length(PAU_CANDIDATES)
  if(!identical(names(x),PAU_CANDIDATES)) stop("递归剔除必须从全部29变量开始。")
  if(any(!is.finite(keep_sizes)) || any(keep_sizes!=as.integer(keep_sizes)) ||
     any(keep_sizes<1L | keep_sizes>p)) stop("RFE保留数量必须是1至29的整数。")
  keep_sizes <- unique(as.integer(keep_sizes)); minimum <- min(keep_sizes)
  current <- PAU_CANDIDATES
  sets <- vector("list",p); fits <- vector("list",p); history <- list()
  for(k in seq.int(p,minimum,by=-1L)) {
    fit <- pau_rf(x[,current,drop=FALSE],y,cfg,
      cfg$rfe_seed+10000L+k,importance="permutation")
    imp <- fit$variable.importance
    if(!setequal(names(imp),current) || any(!is.finite(imp)))
      stop("递归剔除未返回所有当前变量的有限置换重要性。")
    ranked <- pau_rank(imp)
    drop_next <- if(k>minimum) tail(ranked,1L) else character(0)
    history[[length(history)+1L]] <- data.frame(
      N_Features=k,Feature=names(imp),Importance=as.numeric(imp),
      ImportanceRank=match(names(imp),ranked),Drop_Next=names(imp) %in% drop_next)
    sets[[k]] <- current
    if(k %in% keep_sizes) fits[[k]] <- fit
    if(k>minimum) current <- ranked[seq_len(k-1L)]
  }
  list(sets=sets,fits=fits,history=do.call(rbind,history),keep_sizes=keep_sizes)
}

pau_recursive_figures <- function(path,k,label,stem,out_dir,cfg) {
  selected <- path$sets[[k]]
  if(length(selected)!=k) stop("递归剔除路径中缺少所需数量的变量集。")
  ph <- path$history[path$history$N_Features>=k,,drop=FALSE]
  # 共享路径可能继续至较小数量；本方法在自己的终止数量处不再删除。
  ph$Drop_Next[ph$N_Features==k] <- FALSE
  initial <- ph[ph$N_Features==length(PAU_CANDIDATES),,drop=FALSE]
  last <- ph[ph$N_Features==k,,drop=FALSE]
  removed_at <- vapply(PAU_CANDIDATES,function(v) {
    z <- ph$N_Features[ph$Feature==v & ph$Drop_Next]
    if(length(z)) max(z) else NA_real_
  },numeric(1))
  tab <- data.frame(Feature=PAU_CANDIDATES,Label=PAU_LABELS[PAU_CANDIDATES],
    Retained=PAU_CANDIDATES %in% selected,
    RFE_Rank=ifelse(PAU_CANDIDATES %in% selected,1,removed_at-k+1),
    Removed_When_N_Features=removed_at,
    Initial_29var_Importance=initial$Importance[match(PAU_CANDIDATES,initial$Feature)],
    FinalSubset_Importance=last$Importance[match(PAU_CANDIDATES,last$Feature)])
  retained_order <- last$Feature[order(last$ImportanceRank)]
  removed_order <- tab$Feature[!tab$Retained][order(removed_at[!tab$Retained])]
  display_order <- c(retained_order,removed_order)
  stages <- seq.int(length(PAU_CANDIDATES),k,by=-1L)
  griddata <- expand.grid(N_Features=stages,Feature=PAU_CANDIDATES,
    KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  present <- vapply(seq_len(nrow(griddata)),function(i)
    griddata$Feature[i] %in% path$sets[[griddata$N_Features[i]]],logical(1))
  griddata$Status <- factor(ifelse(present,"Present","Eliminated"),
                             levels=c("Present","Eliminated"))
  griddata$Feature <- factor(griddata$Feature,levels=rev(display_order))
  ppath <- ggplot2::ggplot(griddata,ggplot2::aes(N_Features,Feature,fill=Status)) +
    ggplot2::geom_tile(color="white",linewidth=0.15) +
    ggplot2::scale_fill_manual(values=c(Present="#2457A7",Eliminated="#ECECEC"),
                               drop=FALSE) +
    ggplot2::scale_x_reverse(breaks=stages[stages==29L | stages==k | stages%%5L==0L]) +
    ggplot2::scale_y_discrete(labels=PAU_LABELS) + pau_theme() +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="bottom") +
    ggplot2::labs(title=paste(label,"Elimination Process"),
      subtitle=sprintf("Full-training refit: 29 to %d variables; re-rank at every step",k),
      x="Number of remaining features (29 to selected size)",y="Features",fill=NULL)
  last$Feature <- factor(last$Feature,levels=rev(retained_order))
  pimportance <- ggplot2::ggplot(last,ggplot2::aes(Importance,Feature)) +
    ggplot2::geom_col(fill="#2457A7",width=0.7) +
    ggplot2::geom_vline(xintercept=0,linetype="dashed",color="grey50") +
    ggplot2::scale_y_discrete(labels=PAU_LABELS) + pau_theme() +
    ggplot2::labs(title=paste(label,"Selected Feature Importance"),
      subtitle=sprintf("Permutation importance after refitting the %d-feature subset",k),
      x="RF permutation importance",y="Selected features")
  pau_csv(tab,paste0(stem,"_Selection_and_Ranking_All29.csv"),out_dir)
  pau_csv(ph,paste0(stem,"_FullTraining_Elimination_Path.csv"),out_dir)
  pau_save_plot(ppath,paste0(stem,"_Elimination_Process"),out_dir,cfg,10,11)
  pau_save_plot(pimportance,paste0(stem,"_Selected_Importance"),out_dir,cfg,
               8,max(4,min(11,2+0.28*k)))
  list(table=tab,path=ph,plots=list(process=ppath,importance=pimportance))
}

pau_rfecv <- function(x,y,folds,cfg,out_dir=NULL) {
  cfg <- pau_enforce_10fold(cfg)
  pau_validate_shared_10fold(folds,nrow(x),y)
  message("[3/4] RFECV: 每折内29到1，验证折AUC选择数量。")
  if(length(folds)<2L) stop("RFECV至少需要2个验证折。")
  rule <- cfg$rfecv_choice
  if(is.null(rule)) rule <- cfg$rfe_choice
  if(is.null(rule)) rule <- "best_auc"
  rule <- match.arg(rule,c("best_auc","one_se"))
  band <- if(is.null(cfg$rfecv_error_band)) "SD" else cfg$rfecv_error_band
  band <- match.arg(band,c("SD","SE"))
  p <- length(PAU_CANDIDATES)
  aucs <- matrix(NA_real_,nrow=length(folds),ncol=p,
    dimnames=list(vapply(folds,function(f) f$id,character(1)),as.character(seq_len(p))))
  foldsets <- list(); foldhistory <- list(); support <- vector("list",length(folds))
  for(i in seq_along(folds)) {
    f <- folds[[i]]; current <- PAU_CANDIDATES
    if(!identical(names(f$xtr),PAU_CANDIDATES) ||
       !identical(names(f$xva),PAU_CANDIDATES))
      stop("RFECV每折必须从全部29候选变量开始。")
    support[[i]] <- vector("list",p)
    for(k in p:1L) {
      mod <- pau_rf(f$xtr[,current,drop=FALSE],f$ytr,cfg,
                  cfg$rfe_seed+100L*i+k,importance="permutation")
      imp <- mod$variable.importance
      if(!setequal(names(imp),current) || any(!is.finite(imp)))
        stop("RFECV折内重要性异常；未静默跳过此折。")
      aucs[i,k] <- pau_auc(f$yva,pau_rf_prob(mod,f$xva[,current,drop=FALSE]))
      support[[i]][[k]] <- current
      ranked <- pau_rank(imp)
      foldsets[[length(foldsets)+1L]] <- data.frame(
        Fold=f$id,N_Features=k,AUC=aucs[i,k],Variables=paste(current,collapse=";"))
      foldhistory[[length(foldhistory)+1L]] <- data.frame(
        Fold=f$id,N_Features=k,Feature=names(imp),Importance=as.numeric(imp),
        ImportanceRank=match(names(imp),ranked),
        Drop_Next=if(k>1L) names(imp)==tail(ranked,1L) else FALSE)
      if(k>1L) current <- ranked[seq_len(k-1L)]
    }
    message("  RFECV fold ",i,"/",length(folds)," completed")
  }
  av <- colMeans(aucs); sdv <- apply(aucs,2,stats::sd)
  se <- sdv/sqrt(nrow(aucs))
  max_size <- which(av>=max(av)-1e-10)[1L] # 平均AUC相同优先较小数量
  one_se_size <- which(av>=av[max_size]-se[max_size])[1L]
  best <- if(rule=="best_auc") max_size else one_se_size
  tab <- data.frame(N_Features=seq_len(p),Mean_AUC=av,SD=sdv,SE=se,
    MaximumMeanAUC=seq_len(p)==max_size,WithinOneSE=av>=av[max_size]-se[max_size],
    Selected=seq_len(p)==best)
  tab$BandLower <- pmax(0,tab$Mean_AUC-tab[[band]])
  tab$BandUpper <- pmin(1,tab$Mean_AUC+tab[[band]])
  full_path <- pau_rfe_path(x,y,cfg,keep_sizes=best)
  current <- full_path$sets[[best]]; final <- full_path$fits[[best]]
  plot <- ggplot2::ggplot(tab,ggplot2::aes(N_Features,Mean_AUC)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin=BandLower,ymax=BandUpper),
      fill="#2457A7",alpha=0.18) +
    ggplot2::geom_line(color="#2457A7",linewidth=0.65) +
    ggplot2::geom_point(color="#2457A7",size=1.8) +
    ggplot2::geom_vline(xintercept=best,linetype="dashed",color="#D93A3A") +
    ggplot2::geom_point(data=tab[best,,drop=FALSE],color="#D93A3A",size=2.8) +
    ggplot2::geom_label(data=tab[best,,drop=FALSE],
      ggplot2::aes(label=sprintf("Selected: %d variables",N_Features)),
      vjust=-0.8,size=3.3,color="#D93A3A",show.legend=FALSE) +
    ggplot2::scale_x_continuous(breaks=unique(c(1,seq(5,p,5),p))) +
    ggplot2::scale_y_continuous(expand=ggplot2::expansion(mult=c(0.05,0.20))) +
    pau_theme() + ggplot2::labs(title="RFECV Feature Selection",
      subtitle=sprintf("%d folds x %d repeats; mean AUC +/- %s; rule: %s",
        cfg$cv_folds,cfg$cv_repeats,band,rule),
      x="Number of Features",y="Mean CV AUC")
  views <- pau_recursive_figures(full_path,best,"RFECV","RFECV",out_dir,cfg)
  counts <- vapply(PAU_CANDIDATES,function(v)
    sum(vapply(support,function(s) v %in% s[[best]],logical(1))),numeric(1))
  freq <- data.frame(Feature=PAU_CANDIDATES,Label=PAU_LABELS[PAU_CANDIDATES],
    N_Selected_Folds=counts,N_Folds=length(folds),
    Fold_Selection_Frequency=counts/length(folds),
    FullTraining_Selected=PAU_CANDIDATES %in% current)
  freq_plotdata <- freq
  freq_order <- freq$Feature[order(freq$Fold_Selection_Frequency,
                                 freq$FullTraining_Selected)]
  freq_plotdata$Feature <- factor(freq_plotdata$Feature,levels=freq_order)
  freq_plotdata$FullFit <- factor(ifelse(freq_plotdata$FullTraining_Selected,
    "Retained in full-training refit","Not retained in full-training refit"))
  freq_plot <- ggplot2::ggplot(freq_plotdata,
    ggplot2::aes(Fold_Selection_Frequency,Feature,fill=FullFit)) +
    ggplot2::geom_col(width=0.75) +
    ggplot2::scale_fill_manual(values=c(
      `Retained in full-training refit`="#2457A7",
      `Not retained in full-training refit`="#B9C4D5")) +
    ggplot2::scale_x_continuous(limits=c(0,1),breaks=seq(0,1,0.25)) +
    ggplot2::scale_y_discrete(labels=PAU_LABELS) + pau_theme() +
    ggplot2::theme(legend.position="bottom") +
    ggplot2::labs(title="RFECV Fold Selection Frequency",
      subtitle=sprintf("Selection at the CV-chosen size k=%d; folds are not independent studies",best),
      x="Proportion of CV folds retaining each feature",y="Features",fill=NULL)
  pau_csv(tab,"RFECV_CV_AUC_By_Size.csv",out_dir)
  pau_csv(do.call(rbind,foldsets),"RFECV_Fold_Selected_Sets.csv",out_dir)
  pau_csv(do.call(rbind,foldhistory),"RFECV_Fold_Elimination_History.csv",out_dir)
  pau_csv(freq,"RFECV_Feature_Selection_Frequency.csv",out_dir)
  pau_save_plot(plot,"Figure03A_RFECV_CV_AUC",out_dir,cfg)
  pau_save_plot(freq_plot,"Figure03B_RFECV_Fold_Selection_Frequency",out_dir,cfg,9,11)
  views$plots$frequency <- freq_plot
  list(selected=current,n_selected=best,max_auc_size=max_size,
    one_se_size=one_se_size,cv=tab,fold_auc=aucs,fold_sets=foldsets,
    frequency=freq,fit=final,plot=plot,plots=views$plots,
    table=views$table,path=views$path,full_path=full_path,choice=rule)
}


pau_information_gain <- function(x,y,bins=3L) {
  entropy <- function(z) { q <- prop.table(table(z)); -sum(q*log2(q)) }
  hy <- entropy(y)
  vapply(PAU_CANDIDATES,function(v) {
    z <- x[[v]]
    if(length(unique(z))>bins && v!="Gender") {
      br <- unique(as.numeric(stats::quantile(z,
        probs=seq(0,1,length.out=bins+1L),na.rm=TRUE,type=7)))
      z <- if(length(br)>1L) cut(z,br,include.lowest=TRUE) else rep(1L,length(z))
    }
    groups <- split(y,z,drop=TRUE)
    max(0,hy-sum(vapply(groups,function(g)length(g)/length(y)*entropy(g),
                       numeric(1))))
  },numeric(1))
}
pau_ga <- function(x,y,folds,cfg,out_dir) {
  cfg <- pau_enforce_10fold(cfg)
  pau_validate_shared_10fold(folds,nrow(x),y)
  pau_check_candidates(x)
  mode <- match.arg(cfg$ga_mode,c("cv_auc_penalty","literature_ig"))
  message("[4/4] GA: fitness mode=",mode)
  cache <- new.env(parent=emptyenv())
  hist <- new.env(parent=emptyenv()); hist$rows <- list()
  ig <- pau_information_gain(x,y,cfg$ig_bins)
  fitness <- function(bits) {
    bits <- as.integer(bits>=0.5); key <- paste(bits,collapse="")
    if(exists(key,envir=cache,inherits=FALSE))
      return(get(key,envir=cache)$Fitness)
    vars <- PAU_CANDIDATES[bits==1L]
    k <- length(vars); av <- NA_real_
    if(k==0L) {
      av <- if(mode=="cv_auc_penalty") 0.5 else NA_real_
      value <- if(mode=="cv_auc_penalty") 0.5 else 0
    } else if(mode=="literature_ig") {
      value <- sum(ig[vars])-cfg$ig_penalty*k
    } else {
      val <- vapply(seq_along(folds),function(i) {
        f <- folds[[i]]
        mod <- pau_rf(f$xtr[,vars,drop=FALSE],f$ytr,cfg,
          cfg$ga_seed+1000L+i,trees=cfg$ga_trees,importance="none")
        pau_auc(f$yva,pau_rf_prob(mod,f$xva[,vars,drop=FALSE]))
      },numeric(1))
      av <- mean(val); value <- av-cfg$ga_penalty*k/length(PAU_CANDIDATES)
    }
    assign(key,list(Fitness=value,Mean_CV_AUC=av,N_Features=k,
      Variables=paste(vars,collapse=";")),envir=cache)
    value
  }
  monitor <- function(obj) {
    z <- obj@fitness[is.finite(obj@fitness)]
    hist$rows[[length(hist$rows)+1L]] <- data.frame(Generation=obj@iter,
      Average=mean(z),Maximum=max(z),Minimum=min(z))
    message(sprintf("  GA generation %d: max fitness=%.4f; unique subsets=%d",
      obj@iter,max(z),length(ls(cache))))
  }
  fit <- GA::ga(type="binary",fitness=fitness,nBits=length(PAU_CANDIDATES),
    names=PAU_CANDIDATES,popSize=cfg$ga_pop_size,maxiter=cfg$ga_generations,
    run=cfg$ga_stall,pcrossover=cfg$ga_crossover,pmutation=cfg$ga_mutation,
    elitism=max(1L,round(cfg$ga_pop_size*0.05)),keepBest=TRUE,
    suggestions=matrix(rep(1L,length(PAU_CANDIDATES)),nrow=1),
    parallel=FALSE,monitor=monitor,seed=cfg$ga_seed)
  sol <- fit@solution
  if(is.null(dim(sol))) sol <- matrix(sol,nrow=1L)
  sol <- sol[order(rowSums(sol)),,drop=FALSE]
  selected <- PAU_CANDIDATES[sol[1,]>=0.5]
  trace <- do.call(rbind,hist$rows)
  cache_keys <- ls(cache)
  evaluations <- do.call(rbind,lapply(cache_keys,function(k)
    data.frame(BitMask=k,as.data.frame(get(k,envir=cache)),
      stringsAsFactors=FALSE)))
  evaluations <- evaluations[order(-evaluations$Fitness,evaluations$N_Features),]
  plotdata <- data.frame(Generation=rep(trace$Generation,3),
    Fitness=c(trace$Average,trace$Maximum,trace$Minimum),
    Curve=factor(rep(c("Average Fitness","Max Fitness","Min Fitness"),
      each=nrow(trace)),levels=c("Average Fitness","Max Fitness","Min Fitness")))
  plot <- ggplot2::ggplot(plotdata,ggplot2::aes(Generation,Fitness,color=Curve)) +
    ggplot2::geom_line(linewidth=0.7) +
    ggplot2::scale_color_manual(values=c("Average Fitness"="#F19C70",
      "Max Fitness"="#6A91C4","Min Fitness"="#82B46F")) +
    pau_theme() + ggplot2::theme(legend.position="bottom") +
    ggplot2::labs(title="Genetic Algorithm Feature Selection",
      subtitle=if(mode=="cv_auc_penalty")
        sprintf("Fitness = mean CV AUC - %.3f x selected / 29",cfg$ga_penalty)
        else sprintf("Fitness = sum(information gain) - %.3f x selected",cfg$ig_penalty),
      x="Generations",y="Fitness",color=NULL)
  pau_csv(trace,"GA_Fitness_Convergence.csv",out_dir)
  pau_csv(evaluations,"GA_Evaluated_Subsets.csv",out_dir)
  pau_csv(data.frame(Feature=PAU_CANDIDATES,InformationGain_bits=ig,
    AdditiveObjectiveOptimal=ig>cfg$ig_penalty),
    "GA_InformationGain_Reference.csv",out_dir)
  pau_save_plot(plot,"Figure04_GA_Convergence",out_dir,cfg)
  list(fit=fit,selected=selected,trace=trace,evaluations=evaluations,
    mode=mode,information_gain=ig,plot=plot)
}


# =============================================================================
# 第一阶段29变量输入检查与共享CV；下游使用显式的交集候选集。
# =============================================================================
pau_check_candidates <- function(x,candidates=PAU_CANDIDATES) {
  pau_valid_reg_vars(candidates)
  if(!identical(colnames(x),candidates) || any(!is.finite(as.matrix(x))))
    stop("输入列名/顺序必须与指定临床候选集完全一致，且为有限数值。")
  invisible(TRUE)
}

pau_folds_from_design <- function(d,cfg,design) {
  pau_validate_10fold_design(design,nrow(d),d$Result)
  lapply(seq_along(design),function(j) {
    z <- design[[j]]; tr <- as.integer(z$train); va <- as.integer(z$validation)
    if(length(z$id)!=1L || is.na(z$id) || anyNA(c(tr,va)) ||
       !length(tr) || !length(va) || anyDuplicated(c(tr,va)) ||
       !identical(sort(c(tr,va)),seq_len(nrow(d))))
      stop("CV患者索引不是完整且互斥的训练/验证划分。")
    fold_pp <- pau_fit_preprocess(d[tr,,drop=FALSE],cfg,cfg$cv_seed+j)
    xtr <- pau_apply_preprocess(d[tr,,drop=FALSE],fold_pp)
    xva <- pau_apply_preprocess(d[va,,drop=FALSE],fold_pp)
    pau_check_candidates(xtr); pau_check_candidates(xva)
    list(id=as.character(z$id),train_index=tr,validation_index=va,
      xtr=xtr,xva=xva,ytr=d$Result[tr],yva=d$Result[va])
  })
}

pau_compatible_cv_design <- function(train,cfg,previous) {
  old <- previous$result
  if(!isTRUE(cfg$reuse_previous_cv) || is.null(old$fold_design) ||
     is.null(old$config) || is.null(old$train_raw)) return(NULL)
  common <- pau_shared_key_columns(train,old$train_raw)
  same_patients <- identical(pau_keys(train,common),pau_keys(old$train_raw,common))
  if(!same_patients) return(NULL)
  fields <- c("cv_folds","cv_repeats","cv_seed")
  same_settings <- all(vapply(fields,function(nm)
    isTRUE(all.equal(cfg[[nm]],old$config[[nm]])),logical(1)))
  valid <- tryCatch({pau_validate_10fold_design(old$fold_design,
    nrow(train),train$Result);TRUE},error=function(e) FALSE)
  if(!same_settings || !valid) {
    message("旧CV设计不是本次兼容的10折×1次方案，将按本次设置重新生成共享10折。")
    return(NULL)
  }
  message("复用已核实的10折患者索引；每折的29变量预处理均重新拟合。")
  old$fold_design
}

pau_membership_plot <- function(sets,lambda_rule,out_dir,cfg,file_stem) {
  ids <- names(sets)
  if(length(ids)!=4L) stop("成员图需要四个变量集。")
  long <- do.call(rbind,lapply(ids,function(id) data.frame(
    Feature=PAU_CANDIDATES,Method=id,Selected=PAU_CANDIDATES %in% sets[[id]])))
  long$Method <- factor(long$Method,levels=ids)
  long$Feature <- factor(long$Feature,levels=rev(PAU_CANDIDATES))
  long$Status <- factor(ifelse(long$Selected,"Selected","Not selected"),
                       levels=c("Selected","Not selected"))
  labels <- stats::setNames(sprintf("%s\n(n=%d)",ids,
    vapply(sets[ids],length,integer(1))),ids)
  p <- ggplot2::ggplot(long,ggplot2::aes(Method,Feature,fill=Status)) +
    ggplot2::geom_tile(color="white",linewidth=0.3) +
    ggplot2::scale_fill_manual(values=c(Selected="#86C2C5",`Not selected`="#ECECEC"),
                               drop=FALSE) +
    ggplot2::scale_x_discrete(labels=labels) +
    ggplot2::scale_y_discrete(labels=PAU_LABELS) + pau_theme() +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="bottom") +
    ggplot2::labs(title="Feature Selection Membership: All 29 Candidates",
      subtitle=paste("Four independent selectors;",lambda_rule),x=NULL,y="Features",fill=NULL)
  pau_save_plot(p,file_stem,out_dir,cfg,8,11)
  p
}

pau_export_set <- function(vars,file_name,out_dir) {
  pau_csv(data.frame(RawVariable=vars,Variable=unname(PAU_LABELS[vars]),
    stringsAsFactors=FALSE),file_name,out_dir)
}

# =============================================================================
# 三线表：顶线、表头下线、底线；无竖线、无逐行横线。
# 每个方法/回归版本逐变量列名单；空名单保持N=0，不人为增加入选变量。
# PDF/PNG用base grid直接绘制；HTML可预览；Word可编辑，使用flextable/officer。
# =============================================================================
pau_table_display <- function(d) {
  d <- as.data.frame(d,stringsAsFactors=FALSE,check.names=FALSE)
  if(!nrow(d)) {
    z <- as.data.frame(as.list(stats::setNames(rep("-",ncol(d)),names(d))),
      stringsAsFactors=FALSE,check.names=FALSE)
    j <- if("Display variable" %in% names(z)) "Display variable" else names(z)[1L]
    z[[j]] <- "None selected"
    d <- z
  }
  d[] <- lapply(d,function(v) {
    s <- as.character(v); s[is.na(s)] <- "-"; s
  })
  d
}

pau_table_draw <- function(spec,cfg) {
  d <- pau_table_display(spec$data)
  font <- cfg$table_font_size; page_width <- cfg$table_width
  weights <- spec$widths
  if(length(weights)!=ncol(d) || any(!is.finite(weights)) || any(weights<=0))
    stop("三线表列宽配置异常。")
  col_width <- (page_width-0.6)*weights/sum(weights)
  wrap <- function(s,w) {
    n <- max(8L,floor((w-0.12)*72/(font*0.52)))
    vapply(s,function(a) paste(strwrap(a,width=n),collapse="\n"),character(1))
  }
  headers <- vapply(seq_along(d),function(j) wrap(names(d)[j],col_width[j]),character(1))
  cell <- lapply(seq_along(d),function(j) wrap(d[[j]],col_width[j]))
  nlines <- function(s) lengths(strsplit(s,"\n",fixed=TRUE))
  maxlines <- vapply(seq_len(nrow(d)),function(i)
    max(vapply(cell,function(z) nlines(z[i]),integer(1))),integer(1))
  row_height <- pmax(0.28,0.14+maxlines*font/72*1.18)
  header_height <- max(0.40,0.16+max(nlines(headers))*font/72*1.20)
  caption <- paste(strwrap(spec$title,width=85L),collapse="\n")
  caption_height <- max(0.55,0.18+nlines(caption)*12/72*1.2)
  note <- paste(strwrap(spec$note,width=110L),collapse="\n")
  note_height <- max(0.4,0.18+nlines(note)*9/72*1.2)
  page_height <- max(3,0.5+caption_height+header_height+sum(row_height)+note_height)
  draw <- function() {
    grid::grid.newpage()
    left <- 0.30; right <- page_width-0.30
    top <- page_height-0.30-caption_height
    xpos <- left+c(0,head(cumsum(col_width),-1L))+0.06
    grid::grid.text(caption,x=grid::unit(left,"in"),
      y=grid::unit(page_height-0.22,"in"),just=c("left","top"),
      gp=grid::gpar(fontsize=12,fontface="bold",fontfamily=cfg$table_font_family))
    rule <- function(y,lwd) grid::grid.lines(
      x=grid::unit(c(left,right),"in"),y=grid::unit(c(y,y),"in"),
      gp=grid::gpar(col="black",lwd=lwd))
    rule(top,1.4)
    for(j in seq_along(d)) grid::grid.text(headers[j],
      x=grid::unit(xpos[j],"in"),y=grid::unit(top-header_height/2,"in"),
      just="left",gp=grid::gpar(fontsize=font,fontface="bold",
        fontfamily=cfg$table_font_family))
    rule(top-header_height,0.8)
    centers <- top-header_height-cumsum(row_height)+row_height/2
    for(i in seq_len(nrow(d))) for(j in seq_along(d)) grid::grid.text(cell[[j]][i],
      x=grid::unit(xpos[j],"in"),y=grid::unit(centers[i],"in"),just="left",
      gp=grid::gpar(fontsize=font,fontfamily=cfg$table_font_family))
    bottom <- top-header_height-sum(row_height)
    rule(bottom,1.4)
    grid::grid.text(note,x=grid::unit(left,"in"),y=grid::unit(bottom-0.18,"in"),
      just=c("left","top"),gp=grid::gpar(fontsize=9,fontfamily=cfg$table_font_family))
  }
  list(draw=draw,width=page_width,height=page_height)
}

pau_three_line_flextable <- function(spec,cfg) {
  d <- pau_table_display(spec$data)
  ft <- flextable::flextable(d)
  ft <- flextable::border_remove(ft)
  thick <- officer::fp_border(color="black",width=1.2)
  thin <- officer::fp_border(color="black",width=0.6)
  ft <- flextable::hline_top(ft,border=thick,part="header")
  ft <- flextable::hline_bottom(ft,border=thin,part="header")
  ft <- flextable::hline_bottom(ft,border=thick,part="body")
  ft <- flextable::font(ft,fontname="Times New Roman",part="all")
  ft <- flextable::fontsize(ft,size=cfg$table_font_size,part="all")
  ft <- flextable::bold(ft,part="header")
  ft <- flextable::align(ft,align="left",part="all")
  ft <- flextable::padding(ft,padding=4,part="all")
  ft <- flextable::width(ft,j=seq_len(ncol(d)),
    width=6.5*spec$widths/sum(spec$widths))
  flextable::set_table_properties(ft,layout="fixed")
}

pau_tables_html <- function(specs,path) {
  esc <- function(s) {
    s <- gsub("&","&amp;",as.character(s),fixed=TRUE)
    s <- gsub("<","&lt;",s,fixed=TRUE); s <- gsub(">","&gt;",s,fixed=TRUE)
    s <- gsub('"',"&quot;",s,fixed=TRUE)
    gsub("\n","<br>",s,fixed=TRUE)
  }
  fragments <- vapply(specs,function(sp) {
    d <- pau_table_display(sp$data)
    rows <- vapply(seq_len(nrow(d)),function(i)
      paste0("<tr>",paste0("<td>",esc(unlist(d[i,,drop=FALSE],use.names=FALSE)),
        "</td>",collapse=""),"</tr>"),character(1))
    paste0("<section><h2>",esc(sp$title),"</h2><table><thead><tr>",
      paste0("<th>",esc(names(d)),"</th>",collapse=""),
      "</tr></thead><tbody>",paste(rows,collapse="\n"),
      "</tbody></table><p class='note'>",esc(sp$note),"</p></section>")
  },character(1))
  html <- c("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
    "<title>PA 29-variable feature selection: three-line tables</title><style>",
    "body{font-family:'Times New Roman',serif;margin:32px auto;max-width:1060px;padding:0 18px;color:#111;}",
    "h1{font-size:22px;}h2{font-size:17px;}section{margin:32px 0;page-break-inside:avoid;}",
    "table{border-collapse:collapse;width:100%;border-top:2px solid #111;border-bottom:2px solid #111;font-size:14px;}",
    "thead{border-bottom:1px solid #111;}th,td{text-align:left;vertical-align:top;padding:7px 10px;border:0;overflow-wrap:anywhere;}",
    ".note{font-size:13px;line-height:1.5;}@media print{body{margin:0;}section{page-break-after:always;}}",
    "</style></head><body><h1>PA: 29-candidate feature selection</h1>",
    "<p>Stage 1: Boruta, GA, univariable Logistic (P &lt; 0.05), RFECV. Stage 2: intersection-only LASSO and Elastic Net. Boruta includes Confirmed + Tentative.</p>",
    fragments,"</body></html>")
  writeLines(html,path,useBytes=TRUE)
}

pau_table_bundle <- function(result,out_dir,cfg) {
  label <- pau_glmnet_labels
  list_df <- function(vars) data.frame(`No.`=seq_along(vars),`Raw variable`=vars,
    `Display variable`=label(vars),stringsAsFactors=FALSE,check.names=FALSE)
  spec <- function(data,title,note,widths) list(data=data,title=title,note=note,widths=widths)
  specs <- list()
  specs$Table00_Candidates_29 <- spec(list_df(PAU_CANDIDATES),
    "Table 00. All 29 candidate variables entering stage 1",
    "All 29 enter Boruta, GA, univariable Logistic and RFECV independently. Only their intersection enters downstream LASSO/Elastic Net.",c(0.45,3,3))
  b <- result$Boruta$table
  b <- b[b$Feature %in% result$selected$Boruta,,drop=FALSE]
  bd <- list_df(b$Feature);bd$Decision <- b$Decision
  bd$`Median Z` <- sprintf("%.4f",b$MedianImportance)
  specs$Table01_Boruta <- spec(bd,"Table 01. Boruta selected variables",
    sprintf("N = %d. Confirmed and Tentative both enter the four-method intersection; original decisions remain unchanged.",nrow(bd)),c(0.4,2.1,2.1,1.2,0.8))
  gd <- list_df(result$selected$GA)
  specs$Table02_GA <- spec(gd,"Table 02. GA selected variables",
    sprintf("N = %d. Mode = %s. Default fitness = mean CV AUC - %.3f x selected/29.",nrow(gd),result$GA$mode,cfg$ga_penalty),c(0.45,3,3))
  uni_df <- function(d,include_status=FALSE) {
    z <- list_df(d$RawVariable);z$`Display variable` <- d$Variable
    z$`OR (95% CI)` <- d$OR_95CI;z$`Wald P` <- d$P_fmt
    if(include_status) z$Status <- d$Status
    z
  }
  u <- result$Univariable$table
  specs$Table03_Univariable_All29 <- spec(uni_df(u,TRUE),
    "Table 03. Univariable Logistic regression: all 29 variables",
    "Continuous predictors: OR per 1 SD of train-only imputed original values. Gender: Male vs Female. Wald 95% CI and unadjusted two-sided P; diagnostics remain in the CSV.",
    c(0.35,1.55,2.2,1.45,0.6,1.2))
  us <- u[u$Selected,,drop=FALSE]
  specs$Table04_Univariable_Selected <- spec(uni_df(us),
    "Table 04. Univariable Logistic selected variables (P < 0.05)",
    sprintf("N = %d. Eligibility uses unrounded original Wald P < 0.05; rounded display P is not used to select variables.",nrow(us)),c(0.4,1.8,2.4,1.5,0.6))
  r <- result$RFECV;rt <- r$table[r$table$Retained,,drop=FALSE]
  rt <- rt[order(-rt$FinalSubset_Importance),,drop=FALSE]
  rd <- list_df(rt$Feature)
  rd$`Permutation importance` <- sprintf("%.5f",rt$FinalSubset_Importance)
  rd$`Fold frequency` <- sprintf("%.3f",r$frequency$Fold_Selection_Frequency[
    match(rt$Feature,r$frequency$Feature)])
  specs$Table05_RFECV <- spec(rd,"Table 05. RFECV selected variables",
    sprintf("N = %d; size rule = %s; shared 10-fold CV. Importance is from the full-training refit at the selected size.",nrow(rd),r$choice),c(0.4,2,2,1.25,1))
  id <- list_df(result$intersection)
  specs$Table06_Intersection <- spec(id,"Table 06. Four-method intersection",
    sprintf("N = %d. Boruta (Confirmed + Tentative) intersect GA intersect univariable Logistic (P < 0.05) intersect RFECV. These are the only downstream clinical predictors.",nrow(id)),c(0.45,3,3))
  for(family in c("LASSO","ENet")) for(rule in c("lambda.min","lambda.1se")) {
    fit <- if(family=="LASSO") result$LASSO else result$ElasticNet
    nz <- if(rule=="lambda.min") fit$nonzero_min else fit$nonzero_1se
    nz <- nz[nz$RawVariable!="(Intercept)",,drop=FALSE]
    d <- list_df(nz$RawVariable)
    d$Coefficient <- sprintf("%.4f",nz$Coefficient)
    d$`|Coefficient|` <- sprintf("%.4f",nz$AbsCoefficient)
    d$Direction <- nz$Direction
    idx <- if(family=="LASSO") if(rule=="lambda.min") 7L else 8L else
      if(rule=="lambda.min") 9L else 10L
    key <- paste0("Table",sprintf("%02d",idx),"_",family,"_",gsub("\\.","_",rule))
    lam <- if(rule=="lambda.min") fit$lambda_min else fit$lambda_1se
    note <- if(is.null(fit$fit)) paste("No penalized model fitted:",fit$status) else
      sprintf("Input = %d intersection predictors; selected = %d; alpha = %.3f; lambda = %.6g. Manual z-score coefficients; intercept/internal padding excluded. Two Elastic Net lambda rules use the same selected alpha.",
        length(result$intersection),nrow(d),fit$alpha,lam)
    specs[[key]] <- spec(d,sprintf("Table %02d. %s selected variables (%s)",idx,fit$model_label,rule),
      note,c(0.4,2,2,0.9,0.95,0.85))
  }
  specs$Table11_Selection_Summary <- spec(result$selection_counts[,c("Stage","Method","N_Input","N_Selected","Rule")],
    "Table 11. Two-stage variable-selection summary",
    "Stage 1: four independent 29-variable selectors and their intersection. Stage 2: four alternative LASSO/Elastic Net results, using the intersection only. Stage-2 CV AUC is conditional on stage-1 selection.",
    c(0.6,1.55,0.7,0.7,2.9))
  if(!is.null(out_dir)) {
    table_dir <- file.path(out_dir,"ThreeLineTables")
    dir.create(table_dir,recursive=TRUE,showWarnings=FALSE)
    for(nm in names(specs)) {
      sp <- specs[[nm]]
      pau_csv(sp$data,paste0(nm,".csv"),table_dir)
      draw <- pau_table_draw(sp,cfg)
      if(isTRUE(cfg$table_pdf)) {
        grDevices::pdf(file.path(table_dir,paste0(nm,".pdf")),
          width=draw$width,height=draw$height,useDingbats=FALSE)
        tryCatch(draw$draw(),finally=grDevices::dev.off())
      }
      if(isTRUE(cfg$save_png)) {
        grDevices::png(file.path(table_dir,paste0(nm,".png")),width=draw$width,
          height=draw$height,units="in",res=cfg$png_dpi)
        tryCatch(draw$draw(),finally=grDevices::dev.off())
      }
    }
    if(isTRUE(cfg$table_html)) pau_tables_html(specs,
      file.path(table_dir,"All_Methods_ThreeLineTables.html"))
    if(isTRUE(cfg$table_docx)) {
      values <- lapply(specs,pau_three_line_flextable,cfg=cfg)
      # 单独的页下注说明保存为TXT，Word中也以footnote段落形式置于表格后。
      doc <- officer::read_docx()
      for(i in seq_along(specs)) {
        if(i>1L) doc <- officer::body_add_break(doc)
        doc <- officer::body_add_par(doc,specs[[i]]$title,style="heading 2")
        doc <- flextable::body_add_flextable(doc,value=values[[i]],align="center")
        doc <- officer::body_add_par(doc,specs[[i]]$note,style="Normal")
      }
      print(doc,target=file.path(table_dir,"All_Methods_ThreeLineTables.docx"))
    }
    writeLines(unlist(lapply(specs,function(sp)c(sp$title,sp$note,""))),
      file.path(table_dir,"ThreeLineTable_Notes.txt"),useBytes=TRUE)
  }
  specs
}

pau_fit_pipeline <- function(train_raw,cfg=pau_cfg,out_dir=NULL,fold_design=NULL,run_context=NULL) {
  cfg <- pau_enforce_10fold(pau_normalize_enet_config(utils::modifyList(
    pau_default_config(),cfg,keep.null=TRUE)))
  cfg$primary_regression_version <- match.arg(cfg$primary_regression_version,
    c("LASSO_lambda_min","LASSO_lambda_1se","ENet_lambda_min","ENet_lambda_1se"))
  pau_require(cfg)
  d <- pau_normalize(train_raw)
  if(!is.null(out_dir)) dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  pp <- pau_fit_preprocess(d,cfg,cfg$cv_seed)
  # 同一训练集插补：单因素在原始尺度；树方法可按既有配置变换实验室变量。
  pp_original <- pp;pp_original$log_labs <- FALSE
  x_original <- pau_apply_preprocess(d,pp_original)
  x <- pau_apply_preprocess(d,pp);y <- d$Result
  pau_check_candidates(x_original);pau_check_candidates(x)
  reused <- !is.null(fold_design)
  folds <- if(reused) pau_folds_from_design(d,cfg,fold_design) else pau_cv(d,cfg)
  pau_validate_shared_10fold(folds,nrow(d),y)
  b <- pau_boruta(x,y,cfg,out_dir)
  u <- pau_univ(x_original,y,cfg,out_dir)
  q <- pau_rfecv(x,y,folds,cfg,out_dir)
  g <- pau_ga(x,y,folds,cfg,out_dir)
  stage1_sets <- list(Boruta=b$nonrejected,GA=g$selected,
    Univariable=u$selected,RFECV=q$selected)
  for(s in stage1_sets) if(anyNA(s) || anyDuplicated(s) || any(!s %in% PAU_CANDIDATES))
    stop("第一阶段名单包含未知/重复变量。")
  common <- Reduce(intersect,stage1_sets)
  intersection <- PAU_CANDIDATES[PAU_CANDIDATES %in% common]
  design <- lapply(folds,function(f) list(id=f$id,
    train=f$train_index,validation=f$validation_index))
  venn <- pau_venn(stage1_sets,out_dir,cfg,"Figure05_FourMethod_Venn",
    "Boruta + GA + Univariable Logistic + RFECV")
  member <- pau_membership_plot(stage1_sets,"Stage-1 intersection",out_dir,cfg,
    "Figure06_FourMethod_Membership_All29")
  pau_export_set(intersection,"Four_Method_Intersection_Variables.csv",out_dir)
  base_tab <- data.frame(RawVariable=PAU_CANDIDATES,
    Variable=pau_glmnet_labels(PAU_CANDIDATES),
    BorutaDecision=b$table$Decision[match(PAU_CANDIDATES,b$table$Feature)],
    Boruta=PAU_CANDIDATES %in% stage1_sets$Boruta,
    GA=PAU_CANDIDATES %in% stage1_sets$GA,
    Univariable=PAU_CANDIDATES %in% stage1_sets$Univariable,
    Univariable_P=u$table$P[match(PAU_CANDIDATES,u$table$RawVariable)],
    RFECV=PAU_CANDIDATES %in% stage1_sets$RFECV,
    Intersection=PAU_CANDIDATES %in% intersection)
  pau_csv(base_tab,"Stage1_Membership_All29.csv",out_dir)
  audit <- pau_export_10fold_audit(folds,d,out_dir)
  stage <- list(schema="pau_stage1_v1",candidates=PAU_CANDIDATES,train_raw=d,
    preprocessing=pp,Boruta=b,GA=g,Univariable=u,RFECV=q,
    stage1_sets=stage1_sets,intersection=intersection,stage1_table=base_tab,
    fold_design=design,cv_indices_reused=reused,cv_audit=audit,
    config=cfg,output_dir=out_dir,run_context=run_context,
    plots=list(venn=venn,membership=member))
  if(!is.null(out_dir)) saveRDS(stage,file.path(out_dir,"PA_29vars_Stage1_Complete.rds"))
  message("\n第一阶段四方法交集：",length(intersection),"个变量");print(intersection)
  pau_continue_stage2(stage)
}

pau_continue_stage2 <- function(stage=NULL,checkpoint_file=NULL) {
  if(!is.null(checkpoint_file)) stage <- readRDS(checkpoint_file)
  if(!is.list(stage) || !identical(stage$schema,"pau_stage1_v1"))
    stop("需要本流程的第一阶段检查点PA_29vars_Stage1_Complete.rds。")
  cfg <- pau_enforce_10fold(pau_normalize_enet_config(stage$config))
  out <- stage$output_dir;d <- stage$train_raw;vars <- stage$intersection
  pau_require(cfg);pau_valid_reg_vars(vars,allow_empty=TRUE)
  pau_export_set(vars,"Stage2_Regression_Input_Intersection_Only.csv",out)
  reg_data <- NULL
  if(!length(vars)) {
    message("四方法交集为空；保留完整第一阶段报告，下游回归不拟合。")
    l <- pau_empty_regression("Lasso","LASSO","Figure07",cfg,out)
    e <- pau_empty_regression("Elastic Net","ElasticNet","Figure08",cfg,out)
  } else {
    reg_data <- pau_regression_data(d,vars,cfg,stage$fold_design)
    for(f in reg_data$folds) stopifnot(identical(colnames(f$xtr),vars),
      identical(colnames(f$xva),vars))
    if(all(vapply(reg_data$x,function(v)length(unique(v))<2L,logical(1)))) {
      l <- pau_empty_regression("Lasso","LASSO","Figure07",cfg,out,
        "Intersection predictors are constant after subset-only preprocessing")
      e <- pau_empty_regression("Elastic Net","ElasticNet","Figure08",cfg,out,
        "Intersection predictors are constant after subset-only preprocessing")
    } else {
      l <- pau_penalized(reg_data$x,d$Result,reg_data$folds,cfg,out,
        alpha=1,model_label="Lasso",file_prefix="LASSO",figure_prefix="Figure07")
      e <- pau_enet(reg_data$x,d$Result,reg_data$folds,cfg,out)
    }
  }
  reg_sets <- list(LASSO_lambda_min=l$selected_min,LASSO_lambda_1se=l$selected_1se,
    ENet_lambda_min=e$selected_min,ENet_lambda_1se=e$selected_1se)
  for(s in reg_sets) if(any(!s %in% vars) || anyDuplicated(s))
    stop("下游名单不是第一阶段交集的子集。")
  selected <- c(stage$stage1_sets,list(Intersection=vars),reg_sets)
  selected$FinalVariables <- reg_sets[[cfg$primary_regression_version]]
  rules <- c("Confirmed + Tentative",paste0("GA: ",cfg$ga_mode),
    "Unadjusted Wald P < 0.05",paste0("RFECV: ",cfg$rfecv_choice),
    "Four-method intersection","LASSO lambda.min","LASSO lambda.1se",
    "Elastic Net lambda.min","Elastic Net lambda.1se")
  canonical <- selected[c("Boruta","GA","Univariable","RFECV","Intersection",names(reg_sets))]
  counts <- data.frame(Stage=c(rep("Stage 1",5),rep("Stage 2",4)),
    Method=names(canonical),N_Input=c(rep(29L,5),rep(length(vars),4)),
    N_Selected=vapply(canonical,length,integer(1)),Rule=rules,
    Variables=vapply(canonical,paste,character(1),collapse=";"),stringsAsFactors=FALSE)
  tab <- stage$stage1_table
  for(nm in names(reg_sets)) tab[[nm]] <- tab$RawVariable %in% reg_sets[[nm]]
  result <- c(stage,list(selected=selected,selection_counts=counts,selection_table=tab,
    LASSO=l,ElasticNet=e,regression_data=reg_data,
    regression_preprocessing=if(is.null(reg_data)) NULL else reg_data$preprocessing,
    regression_input=vars,primary_regression_version=cfg$primary_regression_version))
  result$config <- cfg
  compare_min <- pau_model_compare_plot(l$nonzero_min,e$nonzero_min,"lambda.min")
  compare_1se <- pau_model_compare_plot(l$nonzero_1se,e$nonzero_1se,"lambda.1se")
  panels <- patchwork::wrap_plots(l$plots$path,l$plots$cv,e$plots$path,e$plots$cv,ncol=2)+
    patchwork::plot_annotation(tag_levels="A")
  pau_save_plot(compare_min,"Figure09A_LASSO_vs_ElasticNet_lambda_min",out,cfg,12,6)
  pau_save_plot(compare_1se,"Figure09B_LASSO_vs_ElasticNet_lambda_1se",out,cfg,12,6)
  pau_save_plot(panels,"Figure10_Downstream_Regression_Panels",out,cfg,13,11)
  for(nm in names(canonical)) pau_export_set(canonical[[nm]],paste0(nm,"_Selected_Variables.csv"),out)
  pau_csv(counts,"Two_Stage_Selection_Summary.csv",out)
  pau_csv(tab,"Selection_Membership_All29_And_Stage2.csv",out)
  pau_csv(rbind(l$lambda_summary,e$lambda_summary),"Stage2_Four_Regression_Versions.csv",out)
  result$three_line_tables <- pau_table_bundle(result,out,cfg)
  result$plots$regression_panels <- panels
  result$plots$compare_min <- compare_min;result$plots$compare_1se <- compare_1se
  if(!is.null(out)) saveRDS(result,file.path(out,"PA_TwoStage_Selection_Core.rds"))
  if(!is.null(stage$run_context)) result <- pau_complete_run(result,stage$run_context)
  message("\n两阶段筛选完成：")
  print(counts[,c("Stage","Method","N_Input","N_Selected")],row.names=FALSE)
  result
}

pau_run <- function(cfg=pau_cfg,envir=.GlobalEnv) {
  cfg <- pau_enforce_10fold(pau_normalize_enet_config(utils::modifyList(
    pau_default_config(),cfg,keep.null=TRUE)))
  previous <- pau_find_previous(cfg,envir)
  dat <- pau_read(cfg);cfg$data_path<-dat$path;cfg$work_dir<-dirname(dat$path)
  cfg$data_file<-basename(dat$path);pau_require(cfg)
  spl <- pau_split(dat$raw,cfg,envir,previous)
  design <- pau_compatible_cv_design(spl$train,cfg,previous)
  out <- file.path(cfg$work_dir,cfg$output_dir);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  context <- list(data_file=dat$path,source_md5=unname(tools::md5sum(dat$path)),
    split=spl$indices,split_origin=spl$origin,test_raw=spl$test,output_dir=out)
  pau_export_set(PAU_CANDIDATES,"Candidate_Variables_29.csv",out)
  pau_csv(spl$indices,"Training_Test_Split_SourceRows.csv",out)
  pau_csv(data.frame(Feature=PAU_CANDIDATES,
    TrainingMissing=colSums(is.na(spl$train[,PAU_CANDIDATES,drop=FALSE])),
    TestMissing=colSums(is.na(spl$test[,PAU_CANDIDATES,drop=FALSE]))),
    "Missingness_Training_Test_29vars.csv",out)
  pau_fit_pipeline(spl$train,cfg,out,fold_design=design,run_context=context)
}

pau_complete_run <- function(result,context) {
  cfg <- result$config;out <- context$output_dir
  result$test_raw <- context$test_raw;result$split <- context$split
  result$split_origin <- context$split_origin;result$data_file <- context$data_file
  result$output_dir <- normalizePath(out,mustWork=TRUE)
  saveRDS(result,file.path(out,"PA_29vars_Boruta_GA_UnivLogistic_RFECV_Then_LASSO_ENet_Complete.rds"))
  saveRDS(list(config=cfg,candidates=PAU_CANDIDATES,split=context$split,
    fold_design=result$fold_design,source_md5=context$source_md5),
    file.path(out,"Run_Config_Split_And_CV_Folds.rds"))
  notes <- c("PA: 29-variable stage-1 screening, intersection-only penalized regression",
    paste("Training n:",nrow(result$train_raw),"Test n:",nrow(result$test_raw)),
    paste("Patient split:",result$split_origin),
    "Stage 1 independently enters all 29 predictors into Boruta, GA, univariable Logistic and RFECV.",
    "Boruta list: Confirmed + Tentative; shadow features never enter clinical lists.",
    "Univariable Logistic: train-only imputed original values, continuous per 1 sample SD; Gender Male vs Female.",
    "MLE glm; unadjusted two-sided Wald P < 0.05; exp(beta +/- 1.96*SE) Wald CI.",
    "Eligibility uses unrounded P; fit failures remain in the 29-row table with NA and diagnostics.",
    "Warnings are reported; no automatic Firth replacement or multiple-testing correction.",
    paste("Tree-model log_labs:",cfg$log_labs),
    "Stage-1 univariable Logistic always uses original imputed scale, even when tree-model log_labs=TRUE.",
    "GA/RFECV and both downstream regressions share the same stratified 10 folds, one split.",
    "Stage 2 uses only the four-method intersection, including in imputation and scaling.",
    "Subset-only imputation is re-fitted in each training fold; one-predictor missing values use training median/mode.",
    "Single predictor: a constant zero internal column satisfies glmnet's minimum input width; it is never selected/countable.",
    "All-constant training fold: intercept-only probabilities for CV; no fabricated predictor coefficient.",
    "Empty intersection: no penalized model fitted; tables show N=0, curves are explicit placeholders.",
    "LASSO alpha=1; Elastic Net default alpha grid=0.1/0.5/0.9 with shared folds.",
    "lambda.min maximizes mean fold AUC; ties choose largest lambda.",
    "lambda.1se: largest lambda with mean AUC >= best AUC - SE at the best lambda.",
    "Both Elastic Net lambda versions use the same CV-selected alpha.",
    paste("Stage-1 intersection n:",length(result$intersection)),
    "One four-set Venn: Boruta + GA + Univariable Logistic + RFECV; LASSO/ENet are downstream.",
    "12 three-line tables: candidates, 4 stage-1 lists, all-variable OR table, intersection, 4 regression lists, summary.",
    "The held-out test set never determines P selection, feature intersection, alpha/lambda or RFECV size.",
    "IMPORTANT: Stage-1 intersection is selected using the whole training set. Stage-2 CV AUC is conditional tuning information, not unbiased performance.",
    "For generalization evaluation, use an independent test set or outer CV that re-runs BOTH stages on each outer training fold.",
    "Result/KCNJ5/AVS never enter predictor imputation.",
    "Reference: https://glmnet.stanford.edu/reference/glmnet.html",
    "Reference: https://stat.ethz.ch/R-manual/R-devel/library/stats/html/summary.glm.html")
  writeLines(notes,file.path(out,"Method_And_Run_Notes.txt"),useBytes=TRUE)
  writeLines(capture.output(utils::sessionInfo()),file.path(out,"SessionInfo.txt"))
  message("Outputs saved: ",result$output_dir)
  result
}

pau_predict_regression <- function(selection,new_data,family=c("LASSO","ElasticNet"),s="lambda.min") {
  family <- match.arg(family)
  if(is.null(selection$regression_preprocessing)) stop("交集为空或下游未拟合，不能预测。")
  x <- pau_apply_subset_preprocess(new_data,selection$regression_preprocessing)
  as.numeric(pau_glmnet_predict(selection[[family]],x,s=s,type="response"))
}



pa29_top7_valid_selection <- function(z) {
  is.list(z) && identical(z$candidates, PAU_CANDIDATES) &&
    is.data.frame(z$train_raw) && is.data.frame(z$test_raw) &&
    all(c("Boruta", "GA", "Univariable", "RFECV") %in% names(z$stage1_sets)) &&
    is.data.frame(z$LASSO$nonzero_min) &&
    all(c("RawVariable", "Coefficient", "AbsCoefficient") %in% names(z$LASSO$nonzero_min)) &&
    isTRUE(z$config$boruta_include_tentative) &&
    isTRUE(all.equal(z$config$univ_p_cutoff, 0.05)) &&
    isTRUE(all.equal(z$config$cv_folds, 10L)) &&
    isTRUE(all.equal(z$config$cv_repeats, 1L)) &&
    setequal(z$intersection, Reduce(intersect, z$stage1_sets)) &&
    setequal(z$stage1_sets$Boruta, z$Boruta$nonrejected)
}


pa29_top7_selection_reports <- function(selection, dir) {
  dir.create(dir, recursive=TRUE, showWarnings=FALSE)
  cfg <- utils::modifyList(pau_default_config(), selection$config, keep.null=TRUE)
  cfg$table_docx <- TRUE; cfg$table_pdf <- TRUE; cfg$table_html <- TRUE; cfg$save_png <- TRUE
  pau_require(cfg)
  pau_csv(selection$selection_counts, "Two_Stage_Selection_Summary.csv", dir)
  pau_csv(selection$selection_table, "Selection_Membership_All29_And_Stage2.csv", dir)
  pau_csv(selection$Boruta$table, "Boruta_Decisions_29vars.csv", dir)
  pau_csv(selection$Univariable$table, "Univariable_Logistic_All29_OR_Wald_P.csv", dir)
  pau_export_set(selection$intersection, "Four_Method_Intersection_Variables.csv", dir)
  pau_csv(selection$LASSO$nonzero_min, "LASSO_lambda_min_Nonzero_Coefficients.csv", dir)
  pau_csv(rbind(selection$LASSO$lambda_summary, selection$ElasticNet$lambda_summary),
    "Stage2_Four_Regression_Versions.csv", dir)
  for(nm in names(selection$selected))
    pau_export_set(selection$selected[[nm]], paste0(nm, "_Selected_Variables.csv"), dir)
  pau_table_bundle(selection, dir, cfg)
  pau_venn(selection$stage1_sets, dir, cfg, "Figure05_FourMethod_Venn",
    "Boruta + GA + Univariable Logistic + RFECV")
  pau_membership_plot(selection$stage1_sets, "Stage-1 intersection", dir, cfg,
    "Figure06_FourMethod_Membership_All29")
  pp <- list(Figure01_Boruta_Ridge_29vars=selection$Boruta$plot,
    Figure02A_Univariable_Logistic_Forest_All29=selection$Univariable$plots$all,
    Figure02B_Univariable_Logistic_Forest_Selected=selection$Univariable$plots$selected,
    Figure03A_RFECV_CV_AUC=selection$RFECV$plot,
    Figure03B_RFECV_Fold_Selection_Frequency=selection$RFECV$plots$frequency,
    RFECV_Elimination_Process=selection$RFECV$plots$process,
    RFECV_Selected_Importance=selection$RFECV$plots$importance,
    Figure04_GA_Convergence=selection$GA$plot,
    Figure09A_LASSO_vs_ElasticNet_lambda_min=selection$plots$compare_min,
    Figure09B_LASSO_vs_ElasticNet_lambda_1se=selection$plots$compare_1se,
    Figure10_Downstream_Regression_Panels=selection$plots$regression_panels)
  for(family in c("LASSO", "ElasticNet")) {
    fit <- selection[[family]]
    for(nm in names(fit$plots)) pp[[paste0(family, "_", nm)]] <- fit$plots[[nm]]
  }
  for(nm in names(pp)) if(!is.null(pp[[nm]])) {
    forest <- grepl("Forest|Ridge|Process|Frequency", nm)
    height <- if(identical(nm,"Figure02A_Univariable_Logistic_Forest_All29")) {
      pau_univ_forest_height(nrow(selection$Univariable$table))
    } else if(identical(nm,"Figure02B_Univariable_Logistic_Forest_Selected")) {
      pau_univ_forest_height(sum(selection$Univariable$table$Selected))
    } else if(identical(nm,"Figure01_Boruta_Ridge_29vars"))9.5 else if(forest)11 else 7
    pau_save_plot(pp[[nm]], nm, dir, cfg, if(forest)9 else 10,height)
  }
  saveRDS(selection, file.path(dir, "Verified_29vars_Selection_Snapshot.rds"))
  invisible(dir)
}



pa17_exact_split <- function(y,fraction=0.7,seed=52L) {
  # 最大余数法：避免逐类ceiling导致197/83，精确得到196/84。
  n <- length(y); target <- as.integer(round(n*fraction))
  counts <- table(factor(y,levels=c(0,1))); quota <- as.numeric(counts)*fraction
  take <- floor(quota); remaining <- target-sum(take)
  if (remaining>0) {
    o <- order(-(quota-take),seq_along(take)); take[o[seq_len(remaining)]] <- take[o[seq_len(remaining)]]+1L
  }
  RNGkind("Mersenne-Twister","Inversion","Rejection"); set.seed(seed)
  tr <- sort(unlist(lapply(0:1,function(z) sample(which(y==z),size=take[z+1L]))))
  te <- setdiff(seq_len(n),tr)
  stopifnot(length(tr)==target,length(intersect(tr,te))==0L,
            setequal(c(tr,te),seq_len(n)))
  list(train=tr,test=te)
}

pa17_read_full <- function(cfg) {
  path <- cfg$input_csv
  if(!is.character(path) || length(path)!=1L || is.na(path) || !nzchar(path)) {
    if(!interactive())stop("请用options(pa17.input='CSV绝对路径')指定原始数据。")
    message("请选择280例、含29候选变量的原始CSV（不是R脚本）。")
    path <- file.choose()
  }
  path <- normalizePath(path,mustWork=TRUE)
  if(!grepl("\\.csv$",path,ignore.case=TRUE))stop("请选择CSV数据文件。")
  full <- NULL
  for(enc in c("UTF-8-BOM","GB18030","UTF-8")) {
    z <- tryCatch(suppressWarnings(read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
      fileEncoding=enc)),error=function(e)NULL)
    if(!is.null(z) && all(c("Result",PAU_CANDIDATES)%in%names(z))) {full <- z;break}
  }
  if(is.null(full))stop("CSV读取失败或缺少29候选变量。")
  raw <- pau_normalize(full)
  if(nrow(raw)!=280L)stop("本次要求280例；实际为",nrow(raw),"例。")
  list(raw=raw,full=full,path=path)
}

pa17_assert_split <- function(sp,n=280L) {
  ids <- c(sp$train,sp$test)
  if(length(sp$train)!=196L || length(sp$test)!=84L || anyNA(ids) ||
     anyDuplicated(ids) || any(ids!=as.integer(ids)) ||
     !identical(sort(as.integer(ids)),seq_len(n)))stop("划分必须完整、互斥，且为196训练/84验证。")
  invisible(TRUE)
}

pa17_match_existing <- function(raw,tr,te,label) {
  if(!is.data.frame(tr) || !is.data.frame(te) || nrow(tr)!=196L || nrow(te)!=84L)return(NULL)
  common <- pau_shared_key_columns(raw,tr,te)
  keys <- pau_keys(raw,common)
  if(anyDuplicated(keys))stop("共有原始列无法唯一识别患者；需用患者ID核对划分。")
  sp <- list(train=as.integer(match(pau_keys(tr,common),keys)),
    test=as.integer(match(pau_keys(te,common),keys)),origin=label)
  pa17_assert_split(sp);sp
}


pa17_resolve_split <- function(dat,cfg,envir=.GlobalEnv) {
  sp <- pa17_exact_split(as.integer(dat$raw$Result=="Yes"),.7,52L)
  sp$origin <- "Exact196/84 stratified split; seed52; largest-remainder allocation"
  pa17_assert_split(sp)
  role_value <- function(x) {
    v<-tolower(gsub("[ _-]","",trimws(as.character(x))))
    ifelse(v%in%c("training","train","developmenttrain"),"Training",
      ifelse(v%in%c("test","validation","valid","heldout","heldoutvalidation"),"Validation",NA_character_))
  }
  candidate <- NULL
  if(nzchar(cfg$split_csv)) {
    z<-read.csv(normalizePath(cfg$split_csv,mustWork=TRUE),check.names=FALSE,stringsAsFactors=FALSE)
    if(!all(c("SourceRow","Set")%in%names(z)))stop("划分CSV须包含SourceRow和Set。")
    idx<-suppressWarnings(as.numeric(z$SourceRow));role<-role_value(z$Set)
    if(length(idx)!=280L||anyNA(idx)||any(idx!=as.integer(idx))||anyDuplicated(idx)||
       !identical(sort(as.integer(idx)),seq_len(280L))||anyNA(role))stop("划分CSV患者行号或标签不完整。")
    if("Source_MD5"%in%names(z)&&any(z$Source_MD5!=unname(tools::md5sum(dat$path))))
      stop("划分CSV的源文件MD5与当前开发CSV不一致。")
    candidate<-list(train=sort(as.integer(idx[role=="Training"])),test=sort(as.integer(idx[role=="Validation"])))
  } else if(!is.null(cfg$split_column)) {
    if(!cfg$split_column%in%names(dat$full))stop("指定划分列不存在。")
    role<-role_value(dat$full[[cfg$split_column]])
    if(anyNA(role))stop("指定划分列含未知标签。")
    candidate<-list(train=which(role=="Training"),test=which(role=="Validation"))
  }
  if(!is.null(candidate)) {
    pa17_assert_split(candidate)
    if(!identical(sort(candidate$train),sort(sp$train))||!identical(sort(candidate$test),sort(sp$test)))
      stop("显式提供的划分与本脚本seed52精确196/84划分不一致；请核对患者行顺序和划分来源。")
  }
  # 未显式指定时，CSV里的旧Set/Group列不覆盖本次seed52划分。
  sp
}

pa17_top7 <- function(selection,dir) {
  d <- selection$LASSO$nonzero_min
  d <- d[!d$RawVariable%in%c("(Intercept)",".INTERNAL_ZERO_PAD"),,drop=FALSE]
  tol <- selection$config$lasso_coef_tol;if(is.null(tol))tol <- 1e-8
  d <- d[is.finite(d$Coefficient) & abs(d$Coefficient)>tol,,drop=FALSE]
  d <- d[order(-abs(d$Coefficient),match(d$RawVariable,PAU_CANDIDATES)),,drop=FALSE]
  d$Rank <- seq_len(nrow(d));pau_csv(d,"LASSO_lambda_min_Full_Ranking.csv",dir)
  if(nrow(d)<7L)stop("本次Lasso lambda.min只选择了",nrow(d),"个非零变量，不能自行补足7个。完整筛选结果已保存。")
  top <- head(d,7L);features <- as.character(top$RawVariable)
  stopifnot(length(unique(features))==7L,all(features%in%selection$intersection))
  pau_csv(top,"Final_LASSO_lambda_min_Top7.csv",dir)
  list(features=features,table=top)
}


pafs_boruta_plot <- function(b) {
  if(is.null(b$fit$ImpHistory)||!is.data.frame(b$table)||
     !all(c("Feature","Decision")%in%names(b$table)))
    stop("原结果缺少Boruta重要性历史或决策表，无法按原分布重绘。")
  fit<-b$fit
  decision<-as.character(b$table$Decision[match(PAU_CANDIDATES,b$table$Feature)])
  if(anyNA(decision))stop("Boruta原决策表不完整。")
  hist <- as.data.frame(fit$ImpHistory)
  needed <- c(PAU_CANDIDATES,"shadowMax","shadowMean","shadowMin")
  if(!all(needed %in% names(hist))) stop("Boruta历史记录列与预期不一致。")
  long <- do.call(rbind,lapply(needed,function(v) data.frame(
    Run=seq_len(nrow(hist)),Feature=v,Importance=hist[[v]],
    Decision=if(v %in% PAU_CANDIDATES) decision[match(v,PAU_CANDIDATES)] else "Shadow")))
  finite <- long[is.finite(long$Importance),,drop=FALSE]
  counts <- table(factor(finite$Feature,levels=needed))
  if(any(counts==0L)) stop("部分变量没有可绘制的有限Boruta重要性。")
  med <- vapply(needed,function(v) median(finite$Importance[finite$Feature==v]),
                numeric(1))
  lev <- names(sort(med))
  dense <- list(); spikes <- list()
  for(v in needed) {
    z <- finite$Importance[finite$Feature==v]
    dec <- finite$Decision[match(v,finite$Feature)]
    if(length(z)>1L && stats::sd(z)>1e-10) {
      den <- stats::density(z,n=512L)
      dense[[v]] <- data.frame(Feature=v,x=den$x,
        height=den$y/max(den$y),Decision=dec)
    } else spikes[[v]] <- data.frame(Feature=v,x=median(z),Decision=dec)
  }
  colors <- c(Confirmed="#FCD785",Tentative="#EB8D79",
              Rejected="#B697B9",Shadow="#999999")
  p <- ggplot2::ggplot() + pau_theme() +
    ggplot2::labs(title="Boruta Feature Importance",
      subtitle="29 candidate variables; finite importance history",
      x="Importance (Z-score)",y="Features",fill="Decision") +
    ggplot2::scale_fill_manual(values=colors,
      breaks=c("Tentative","Confirmed","Rejected","Shadow"),drop=FALSE) +
    ggplot2::scale_y_discrete(limits=lev,labels=PAU_LABELS[lev],
      expand=ggplot2::expansion(add=c(0.6,1.2)))
  if(length(dense)) {
    dd <- do.call(rbind,dense); dd$Feature <- factor(dd$Feature,levels=lev)
    p <- p + ggridges::geom_ridgeline(data=dd,
      ggplot2::aes(x=x,y=Feature,height=height,fill=Decision,group=Feature),
      scale=1.10,alpha=0.95,min_height=0.001,color="#424242",linewidth=0.25)
  }
  if(length(spikes)) {
    ss <- do.call(rbind,spikes); ss$Feature <- factor(ss$Feature,levels=lev)
    p <- p + ggplot2::geom_point(data=ss,
      ggplot2::aes(x=x,y=Feature,fill=Decision),shape=21,size=2)
  }
  p
}

# ---- 四方法韦恩图：固定参考图形状，不按样本大小改成其他Euler布局 ---------------
pau_venn <- function(sets,out_dir,cfg,file_stem="Figure05_FourMethod_Venn",
                    title="Four-Method Feature Selection") {
  required<-c("Boruta","GA","Univariable","RFECV")
  if(length(sets)!=4L||!setequal(names(sets),required))
    stop("四集合必须命名为Boruta、GA、Univariable、RFECV。")
  for(nm in required) {
    if(anyNA(sets[[nm]])||anyDuplicated(sets[[nm]])||any(!sets[[nm]]%in%PAU_CANDIDATES))
      stop(nm,"变量名单含未知、缺失或重复变量。")
  }
  # 参考图位置：Boruta上左、GA上右、Univariable外左、RFECV外右。
  # draw.quad.venn的1/2是外侧椭圆，3/4是内侧椭圆。
  order<-c("Univariable","RFECV","Boruta","GA");s<-sets[order]
  fill<-c(Boruta="#F8CE9D",GA="#BBD0C3",Univariable="#F5AD97",RFECV="#C8DDE2")
  count<-function(ids)length(Reduce(intersect,s[ids]))
  sizes<-vapply(s,length,integer(1))
  category_labels<-paste0(names(s)," (n = ",sizes,")")
  face<-rep("plain",15L);face[6L]<-"bold" # a6始终是四法交集，不硬编码数字7。
  number_cex<-rep(1.45,15L);number_cex[6L]<-1.65
  body<-VennDiagram::draw.quad.venn(
    area1=sizes[1],area2=sizes[2],area3=sizes[3],area4=sizes[4],
    n12=count(c(1,2)),n13=count(c(1,3)),n14=count(c(1,4)),
    n23=count(c(2,3)),n24=count(c(2,4)),n34=count(c(3,4)),
    n123=count(c(1,2,3)),n124=count(c(1,2,4)),n134=count(c(1,3,4)),
    n234=count(c(2,3,4)),n1234=count(1:4),
    category=category_labels,
    fill=unname(fill[order]),alpha=rep(0.80,4),
    col=rep("black",4),lwd=rep(2.0,4),lty="solid",
    label.col="black",cex=number_cex,fontface=face,fontfamily="serif",
    cat.cex=rep(1.1,4),cat.col=rep("black",4),cat.fontfamily="serif",
    cat.pos=c(-35,35,0,0),cat.dist=c(.16,.16,.08,.08),
    margin=.13,rotation.degree=0,ind=FALSE,print.mode="raw")
  # 先按上一版生成并缩放相同椭圆，再移除旧方法标签；不改变椭圆和区域数字坐标。
  is_category<-vapply(body,function(g)inherits(g,"text")&&length(g$label)==1L&&
    as.character(g$label)%in%category_labels,logical(1))
  if(sum(is_category)!=4L)stop("无法定位四方法名称，已停止绘图以免生成错误标注。")
  body<-do.call(grid::gList,body[!is_category])
  # 方法名称在整页上独立定位：各行严格等高，向上避开椭圆轮廓。
  label_x<-c(Univariable=.22,RFECV=.78,Boruta=.40,GA=.60)
  label_y<-c(Univariable=.73,RFECV=.73,Boruta=.84,GA=.84)
  method_names<-do.call(grid::gList,lapply(seq_along(order),function(i)
    grid::textGrob(category_labels[i],x=label_x[order[i]],y=label_y[order[i]],
      name=paste0("MethodLabel_",order[i]),
      gp=grid::gpar(fontfamily="serif",fontsize=13.2,col="black"))))
  # 保留原图标题和下方方法计数说明；给椭圆图留足固定空间。
  grob<-grid::grobTree(
    grid::gTree(children=body,vp=grid::viewport(x=.5,y=.48,width=.75,height=1.0)),
    grid::gTree(children=method_names,name="FourMethod_Labels"),
    grid::textGrob(title,x=.5,y=.965,gp=grid::gpar(fontfamily="serif",fontsize=14.4)),
    grid::textGrob(paste(names(sets),vapply(sets,length,integer(1)),collapse="; "),
      x=.5,y=.035,gp=grid::gpar(fontfamily="serif",fontsize=10.2)))
  if(!is.null(out_dir)) {
    dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
    grDevices::pdf(file.path(out_dir,paste0(file_stem,".pdf")),width=8,height=7,useDingbats=FALSE)
    tryCatch({grid::grid.newpage();grid::grid.draw(grob)},finally=grDevices::dev.off())
    if(isTRUE(cfg$save_png)) {
      grDevices::png(file.path(out_dir,paste0(file_stem,".png")),width=8,height=7,units="in",res=cfg$png_dpi)
      tryCatch({grid::grid.newpage();grid::grid.draw(grob)},finally=grDevices::dev.off())
    }
  }
  grob
}

# ---- 独立FeatureSelection运行层；不载入或训练17种模型 --------------------------
pafs_selection <- function(x) {
  if(is.list(x)&&is.list(x$selection))x<-x$selection
  if(!pa29_top7_valid_selection(x))
    stop("需要原完整FeatureSelection结果，或含$selection的17模型完整结果；不接受单个模型/SHAP文件。")
  if(nrow(x$train_raw)!=196L||nrow(x$test_raw)!=84L)
    stop("原结果必须是196训练/84验证；不会自动更换患者划分。")
  pau_validate_10fold_design(x$fold_design,196L,x$train_raw$Result)
  x
}

pafs_input <- function(source=NULL) {
  if(is.list(source))return(list(kind="selection",object=pafs_selection(source),path="Memory object"))
  if(is.null(source))source<-getOption("pa.fs.source",getOption("pa.fs.selection_rds",""))
  if(is.null(source)||identical(source,"")) {
    if(exists("PA17_RESULTS",.GlobalEnv,inherits=FALSE)) {
      x<-tryCatch(pafs_selection(get("PA17_RESULTS",.GlobalEnv)),error=function(e)NULL)
      if(!is.null(x))return(list(kind="selection",object=x,path="PA17_RESULTS$selection"))
    }
    if(exists("pa_selection29_uni",.GlobalEnv,inherits=FALSE)) {
      x<-tryCatch(pafs_selection(get("pa_selection29_uni",.GlobalEnv)),error=function(e)NULL)
      if(!is.null(x))return(list(kind="selection",object=x,path="pa_selection29_uni"))
    }
    source<-getOption("pa.fs.input",getOption("pa17.input",""))
  }
  if(!is.character(source)||length(source)!=1L||is.na(source))stop("source须为结果对象或单个文件路径。")
  if(!nzchar(source)) {
    if(!interactive())stop("请设置pa.fs.source为原筛选/完整结果RDS，或pa.fs.input为280例CSV。")
    message("请选择原FeatureSelection或17模型完整结果RDS（保持筛选结果，仅重绘），或280例原始CSV（重新筛选）。")
    source<-file.choose()
  }
  source<-normalizePath(path.expand(source),winslash="/",mustWork=TRUE)
  if(grepl("\\.rds$",source,ignore.case=TRUE))
    return(list(kind="selection",object=pafs_selection(readRDS(source)),path=source))
  if(grepl("\\.csv$",source,ignore.case=TRUE))return(list(kind="csv",path=source))
  stop("请选择原结果RDS或原始CSV，不要选择R脚本。")
}

pafs_new_dir <- function(base,output_dir=NULL) {
  if(is.null(output_dir))output_dir<-getOption("pa.fs.output","")
  if(!is.character(output_dir)||length(output_dir)!=1L||is.na(output_dir))stop("pa.fs.output须为单个字符串。")
  if(!nzchar(output_dir))output_dir<-file.path(base,
    paste0("FeatureSelection_29vars_Style_20261018_",format(Sys.time(),"%H%M%S")))
  output_dir<-path.expand(output_dir)
  if(dir.exists(output_dir)&&length(list.files(output_dir,all.files=TRUE,no..=TRUE)))
    stop("输出目录不是空目录。请设置pa.fs.output为新的文件夹，避免覆盖原结果。")
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  normalizePath(output_dir,winslash="/",mustWork=TRUE)
}

pafs_export_reused <- function(selection,out,source) {
  # 只重建绘图对象及报告路径；原变量名单/拟合对象/CV折保持原样。
  before<-serialize(list(sets=selection$stage1_sets,intersection=selection$intersection,
    LASSO=selection$LASSO$nonzero_min,ENet=selection$ElasticNet$nonzero_min,
    folds=selection$fold_design),NULL)
  cfg<-utils::modifyList(pau_default_config(),selection$config,keep.null=TRUE)
  pau_require(cfg)
  # 保留原目录中未改动的过程数值/报告；只复制报告文件，不复制带旧路径的RDS检查点。
  old_output<-selection$output_dir
  if(is.character(old_output)&&length(old_output)==1L&&dir.exists(old_output)) {
    reports<-list.files(old_output,pattern="\\.(csv|txt|pdf|png|docx|html)$",
      full.names=TRUE,ignore.case=TRUE)
    reports<-reports[!file.info(reports)$isdir]
    if(length(reports)&&!all(file.copy(reports,out,overwrite=FALSE,copy.mode=FALSE,copy.date=TRUE)))
      stop("部分原FeatureSelection报告无法复制到新文件夹，请检查路径和权限。")
  }
  selection$Boruta$plot<-pafs_boruta_plot(selection$Boruta)
  # 旧RDS中的ggplot已保存旧图层，必须用原结果表重建两张森林图；不重新拟合glm。
  uni<-selection$Univariable$table
  selection$Univariable$plots$all<-pau_univ_forest(uni,
    "Univariable Logistic Regression - OR per 1 SD (95% CI)")
  selection$Univariable$plots$selected<-pau_univ_forest(uni[uni$Selected,,drop=FALSE],
    "Univariable Logistic Regression - P < 0.05 Variables")
  selection$Univariable$plot<-selection$Univariable$plots$all
  selection$output_dir<-out
  if(is.list(selection$run_context))selection$run_context$output_dir<-out
  selection$plots$venn<-pau_venn(selection$stage1_sets,out,cfg,
    "Figure05_FourMethod_Venn","Boruta + GA + Univariable Logistic + RFECV")
  # 原报告函数只涉及筛选图和表，不调用任何模型训练。
  pa29_top7_selection_reports(selection,out)
  # 原始Boruta历史与其他过程数值补充导出，均来自原拟合对象。
  h<-as.data.frame(selection$Boruta$fit$ImpHistory)
  dec<-setNames(as.character(selection$Boruta$table$Decision),selection$Boruta$table$Feature)
  needed<-c(PAU_CANDIDATES,"shadowMax","shadowMean","shadowMin")
  long<-do.call(rbind,lapply(needed,function(v)data.frame(Run=seq_len(nrow(h)),Feature=v,
    Importance=h[[v]],Decision=if(v%in%PAU_CANDIDATES)dec[v]else"Shadow")))
  pau_csv(long,"Boruta_Importance_History.csv",out)
  if(!is.null(selection$stage1_table))pau_csv(selection$stage1_table,"Stage1_Membership_All29.csv",out)
  pau_export_set(PAU_CANDIDATES,"Candidate_Variables_29.csv",out)
  for(nm in c("LASSO","ElasticNet")) {
    fit<-selection[[nm]]
    if(!is.null(fit$cv))pau_csv(fit$cv,paste0(nm,"_CV_Path.csv"),out)
    if(!is.null(fit$coef))pau_csv(fit$coef,paste0(nm,"_Selected_Coefficients.csv"),out)
    if(!is.null(fit$nonzero_min))pau_csv(fit$nonzero_min,paste0(nm,"_LambdaMin_Nonzero_Coefficients.csv"),out)
    if(!is.null(fit$nonzero_1se))pau_csv(fit$nonzero_1se,paste0(nm,"_Lambda1SE_Nonzero_Coefficients.csv"),out)
  }
  if(!is.null(selection$GA$trace))pau_csv(selection$GA$trace,"GA_Fitness_Convergence.csv",out)
  if(!is.null(selection$GA$evaluations))pau_csv(selection$GA$evaluations,"GA_Evaluated_Subsets.csv",out)
  after<-serialize(list(sets=selection$stage1_sets,intersection=selection$intersection,
    LASSO=selection$LASSO$nonzero_min,ENet=selection$ElasticNet$nonzero_min,
    folds=selection$fold_design),NULL)
  if(!identical(before,after))stop("重绘过程意外改变筛选数值，停止保存。")
  selection$style_source<-source
  saveRDS(selection,file.path(out,"PA_29vars_Boruta_GA_UnivLogistic_RFECV_Then_LASSO_ENet_Complete.rds"))
  selection
}

run_pa_featureselection <- function(source=NULL,output_dir=NULL) {
  input<-pafs_input(source)
  if(input$kind=="selection") {
    s<-input$object
    base<-if(is.character(s$output_dir)&&length(s$output_dir)==1L&&nzchar(s$output_dir)&&dir.exists(s$output_dir))
      dirname(s$output_dir)else if(file.exists(input$path))dirname(input$path)else getwd()
    out<-pafs_new_dir(base,output_dir)
    message("复用原196/84筛选结果；仅重绘并导出到新文件夹，不重新筛选。")
    s<-pafs_export_reused(s,out,input$path)
  } else {
    # 使用原主脚本的精确seed52划分，而非caret逐类ceiling产生197/83。
    split_cfg<-list(input_csv=input$path,split_csv=getOption("pa17.split_csv",""),
      split_column=getOption("pa17.split_column",NULL))
    dat<-pa17_read_full(split_cfg);sp<-pa17_resolve_split(dat,split_cfg)
    out<-pafs_new_dir(dirname(dat$path),output_dir)
    cfg<-utils::modifyList(pau_default_config(),getOption("pa17.selection_config",list()),keep.null=TRUE)
    cfg<-utils::modifyList(cfg,getOption("pa.fs.selection_config",list()),keep.null=TRUE)
    cfg<-pau_enforce_10fold(pau_normalize_enet_config(cfg))
    cfg$split_seed<-52L;cfg$data_path<-dat$path;cfg$work_dir<-dirname(dat$path);cfg$data_file<-basename(dat$path)
    context<-list(data_file=dat$path,source_md5=unname(tools::md5sum(dat$path)),
      split=data.frame(SourceRow=c(sp$train,sp$test),Set=c(rep("Training",196L),rep("Test",84L))),
      split_origin=sp$origin,test_raw=dat$raw[sp$test,,drop=FALSE],output_dir=out)
    pau_require(cfg)
    pau_csv(context$split,"Training_Test_Split_SourceRows.csv",out)
    pau_export_set(PAU_CANDIDATES,"Candidate_Variables_29.csv",out)
    message("仅在196例训练集运行原29变量筛选；84例不参与筛选；不运行17模型。")
    s<-pau_fit_pipeline(dat$raw[sp$train,,drop=FALSE],cfg,out,run_context=context)
    pa29_top7_selection_reports(s,out)
  }
  # 与原主脚本保持一致：输出LASSO lambda.min标准化系数绝对值前7，不补造变量。
  top<-pa17_top7(s,out)
  s$style_source<-input$path;s$output_dir<-out
  saveRDS(s,file.path(out,"PA_FeatureSelection_Styled_Complete.rds"))
  pau_csv(data.frame(Item=c("Boruta Confirmed","Boruta Tentative","Boruta Rejected","Boruta Shadow",
    "Venn Boruta","Venn GA","Venn Univariable","Venn RFECV"),
    Color=c("#FCD785","#EB8D79","#B697B9","#999999","#F8CE9D","#BBD0C3","#F5AD97","#C8DDE2")),
    "Plot_Palette_sRGB.csv",out)
  writeLines(c("Standalone FeatureSelection only; no Python/TabPFN/17-model fitting.",
    paste("Source:",input$path),paste("Training n:",nrow(s$train_raw),"Validation n:",nrow(s$test_raw)),
    "All original statistical procedures, seeds and variable definitions are retained.",
    "Boruta includes Confirmed + Tentative; GA, univariable Wald P<0.05 and RFECV unchanged.",
    "Intersection-only LASSO/Elastic Net; lambda.min and lambda.1se retained; shared stratified10-fold x1.",
    "Boruta Confirmed #FCD785; Tentative #EB8D79; Rejected #B697B9; Shadow #999999.",
    "Venn Boruta #F8CE9D; GA #BBD0C3; Univariable #F5AD97; RFECV #C8DDE2; alpha0.80 (80% opacity; 20% transparency).",
    "All seven swatches retain their sRGB palette values; this revision only sets the four Venn fill alpha values to0.80.",
    "Boruta ridge scale1.10 and height9.5in retained from the previous styled version.",
    "Four tilted ellipses; black borders lwd2.0; numbers cex1.45; intersection cex1.65 and bold.",
    "Method labels are black and moved upward; Boruta/GA share a baseline; Univariable/RFECV share a baseline.",
    "Forest height max(4,1.8+0.23*n)in; fonts and all OR/CI/P values retained.",
    "Forest variable labels omit (per 1 SD) and (Male vs Female); table labels and statistical definitions retained.",
    "Each forest's first two rows: OR/CI text right-aligned to the left of the CI line, with a log-scale gap.",
    "Reused results rebuild forests from the original univariate table without refitting any models.",
    "Intersection label is calculated from sets, never hardcoded as7. Every method label includes n.",
    paste("Final LASSO lambda.min Top7:",paste(top$features,collapse=", "))),
    file.path(out,"FeatureSelection_Style_Changes.txt"),useBytes=TRUE)
  message("FeatureSelection完成。新输出文件夹：",out)
  print(s$selection_counts[,c("Stage","Method","N_Input","N_Selected")],row.names=FALSE)
  invisible(s)
}

if(isTRUE(getOption("pa.fs.autorun",TRUE))) {
  PA_FEATURESELECTION_RESULTS<-run_pa_featureselection()
}
