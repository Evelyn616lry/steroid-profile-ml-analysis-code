# =============================================================================
# PA：29变量四方法筛选 -> 四法交集 -> LASSO/Elastic Net -> LASSO lambda.min前7 -> 18模型
# 2026-10-18 配色合并 + CatBoost扩展版：开发集280，seed52精确196/84；模型5-fold x20 repeated CV。
# FeatureSelection按PA29_FeatureSelection_配色调整_Complete_1018.R合并；筛选数值方法不变。
# 兼容原调用接口：pa17.*选项、run_pa17_abscore()、PA17_RESULTS名称保留，实际运行18模型。
# Boruta黄/橙/紫/灰；四方法Venn alpha=0.80、黑边和黑字、动态计数、交集加粗。
# 森林图使用配色版的紧凑高度、前两行标注位置及精简变量标签。复用RDS时也重建绘图对象。
# 196训练CV、84验证、58前瞻性三组分别评分；ABscore = 0.5*AUROC + 0.5*(1-Brier)。
#
# 最简运行：把两份CSV放在同一目录，先选择本R脚本，再选择280例开发集CSV。
# options(pa17.autorun=TRUE)
# source(file.choose(),encoding="UTF-8")
# 自动查找开发集同目录的Validation_B_58.csv；未找到时交互选择58例CSV。
# 可直接指定：
# options(pa17.input="/你的目录/Training_Test_196+84_280(2).csv",
#         pa17.prospective="/你的目录/Validation_B_58.csv")
# source("/你的目录/PA29_LASSOmin_Top7_18Models_5Fold20_ABscore_3Cohorts_TabPFN_V2_Complete.R",encoding="UTF-8")
# 只加载函数：options(pa17.autorun=FALSE)；之后 PA17_RESULTS <- run_pa17_abscore()。
# 不需要再选择其他R代码；本文件包含全部筛选、18算法、验证、图片和表格代码。
# 建议R>=4.3、Python>=3.11、reticulate>=1.41。正式拟合耗时较长，支持CV检查点续跑。
# EBM/TabPFN/AdaBoost/NaiveBayes/TabM/GaussianProcess/CatBoost通过本地Python；固定TabPFN V2和tabpfn9.1.0。
# 新增TabM=官方tabm0.0.3+LinearReLU数值嵌入；GaussianProcess为Laplace分类器；NaiveBayes为GaussianNB。
# 默认独立环境pa17-v2-tabm-python311，避免覆盖此前已升级9.2.0的pa14环境。
# 若当前R已初始化Python，默认自动转入RStudio独立后台进程，无需重启当前主会话。
# 后台日志在Jobs面板；结果不覆盖主会话的旧PA16_RESULTS。运行期间保持主会话开启。
# 首次安装会下载依赖；V2权重优先复用缓存。模型/权重及新增模型会在变量筛选前预检。
# CatBoost固定Python包1.2.10、CPU Ordered boosting，CV选择深度/学习率/迭代次数；不使用验证组早停。
# 默认紧凑搜索：CatBoost8组、TabM4组固定epoch方案；可options(pa17.config=list(search='expanded'))扩展。
# 训练设备默认CPU，线程1；TabM不会使用84或58例早停。
#
# 原29列全部纳入初筛：包括18-OH-DOC(A18OH11DOX)、Gender、LH、T和FSH。
# Boruta=Confirmed+Tentative；GA、单因素Logistic原始Wald P<0.05、RFECV均输入29列。
# 筛选阶段保留此前共享分层10折x1；交集进入LASSO/ENet，各输出lambda.min和lambda.1se。
# 单因素连续OR按1 SD；Gender=Male vs Female；KCNJ5/AVS不作为模型候选预测变量。
# 当前LASSO lambda.min非零标准化系数按绝对值排序取前7；少于7个时保存结果后停止。
#
# 患者划分：固定seed52最大余数分层法精确196/84；显式旧划分须与此结果完全一致。
# 不从未核实seed的旧GlobalEnv对象推断划分；Split_seed52_196_84.csv供原CSV行号核对。
# 可用pa17.split_column或pa17.split_csv核对已保存的划分；未指定时旧Set列不会覆盖seed52。
# 58例不参与筛选、超参数、预处理、早停或阈值选择；开发和验证标签不互相混用。
# 无患者ID时，完全相同29变量记录核对不能替代病历中的患者身份及入组时间核实。
#
# 18算法：LR/DT/RF/KNN/SVM/NNet/XGBoost/LightGBM/ElasticNet/GAM/EBM/LASSO/TabPFN/AdaBoost/NaiveBayes/TabM/GaussianProcess/CatBoost。
# 同一7变量、同一组分层5折x20次模型CV；以平均折AUROC调参，并列用Brier和候选次序。
# 折内中位数插补、Gender众数、需要的算法z标准化；默认仅实验室列取自然log。
# options(pa17.log_labs=FALSE)可改原尺度；AGE/Gender/BMI/SBP/DBP从不取log。
# 最终18模型均在196训练患者重拟合后冻结，84和58使用同一模型和训练预处理。
#
# Youden仅用每位训练患者20次所选参数CV概率的均值；最大化Sensitivity+Specificity-1。
# 并列取最接近0.5再取较大阈值；无有限内部最优阈值时标记0.5回退。
# 原始未四舍五入阈值固定用于84和58；Probability >= cutoff为Yes。
# 各组同时输出Youden和0.5的Accuracy/Sensitivity/Specificity/PPV/NPV/F1及混淆矩阵。
#
# ABscore = [同一队列AUROC + (1-同一队列Brier)]/2；w1=w2=0.5。
# 196训练CV、84验证、58前瞻性分别输出18模型ABscore和排名，不平均三组成绩。
# 训练评分只用每名患者20次折外预测的均值，样本量为196；不使用最终重拟合的训练内概率。
# ABscore与分类阈值无关；F1单列报告，不加入ABscore；旧ABF两种评分不再计算。
# 每组保留同格式气泡排名图：颜色/大小反映ABscore，最高分红色虚框；PDF+300dpi PNG。
# 同时展示AUROC、Brier、1-Brier、Youden F1及ABscore；三线表含95%CI。
# AUC CI为固定预测条件DeLong，其余CI为患者Bootstrap2000次，模型和阈值不重估。
#
# NB(pt)=TP/n-FP/n*pt/(1-pt)；各组比较各模型Youden和0.5，并补充相同FP权重=1比较。
# 不同阈值NB使用不同收益/损害权重，原始差值为描述性比较。
# 本手术后结局数据的DCA/NB仅为假设行动下探索性分析，不能证明免AVS或手术优于药物。
#
# 训练CV既调参又评估，且上游在完整196训练集筛选变量，属于可能偏乐观的开发成绩。
# 84例排名可用于算法选择；58例的18模型比较仅作描述性报告。
# 如果根据58例排名再选择算法，58例已参与模型选择，不能声称所选算法有独立前瞻性验证。
# 要独立验证最终算法，可在查看58例结局前指定options(pa17.primary_model="XGBoost")等。
#
# 结果：PA17_RESULTS$features / $thresholds / $AB_scores / $net_benefit / $output_dir。
# $ABscore_training、$ABscore_validation、$ABscore_prospective分别为三组完整比较表。
# 三组各输出ABscore气泡排名图、单项指标对照图、Youden/0.5净收益图和三线表。
# 若本18模型版已完成：options(pa17.autorun=FALSE); source(file.choose(),encoding="UTF-8")
# PA17_RESULTS <- pa17_refresh_abscore_reports(PA17_RESULTS)
# 也可 pa17_refresh_abscore_reports(file.choose()) 读取本18模型完整结果RDS；仅更新报告，不重跑CV。
# 原17模型结果不含CatBoost预测，不能只刷新报告变为18模型；需运行本完整脚本。
# 新患者预测：pa17_predict_saved(PA17_RESULTS$model_dir,newdata,classify=TRUE)。
# 输出根目录：PA29_Top7_18Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1018。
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


PA17_PYTHON <- r"---(
import os, gc, uuid, json, hashlib, importlib.metadata as md
os.environ['TABPFN_DISABLE_TELEMETRY'] = '1'
os.environ['TABPFN_NO_BROWSER'] = '1'
import numpy as np
_pa17_handles = {}
_pa17_weight_hash_cache = {}
PA17_TABPFN_PACKAGE_VERSION = '9.1.0'
PA17_TABM_PACKAGE_VERSION = '0.0.3'
PA17_CATBOOST_PACKAGE_VERSION = '1.2.10'


class PA17TabMClassifier:
    """Official TabM with train-fold-only numerical embeddings and fixed epochs."""
    def __init__(self, params, seed, device='cpu', threads=1):
        self.params = dict(params)
        self.seed = int(seed)
        self.device = str(device)
        self.threads = int(threads)
        self.classes_ = np.array([0, 1], dtype=np.int64)

    def _make_model(self, n_features):
        import torch
        from tabm import TabM
        from rtdl_num_embeddings import LinearReLUEmbeddings
        torch.set_num_threads(self.threads)
        torch.manual_seed(self.seed)
        if self.device.startswith('cuda'):
            torch.cuda.manual_seed_all(self.seed)
        p = self.params
        return TabM.make(
            n_num_features=int(n_features), d_out=1,
            num_embeddings=LinearReLUEmbeddings(
                int(n_features), int(p.get('d_embedding', 8))),
            arch_type='tabm', n_blocks=int(p['n_blocks']),
            d_block=int(p['d_block']), k=int(p['k']),
            dropout=float(p['dropout']), activation='ReLU').to(self.device)

    def fit(self, x, y):
        import torch
        from torch.nn import functional as F
        x = np.asarray(x, dtype=np.float32)
        y = np.asarray(y, dtype=np.float32).reshape(-1)
        if x.ndim != 2 or len(x) != len(y) or not np.all(np.isfinite(x)):
            raise ValueError('TabM requires finite, fold-preprocessed numeric inputs.')
        if set(np.unique(y)) != {0.0, 1.0}:
            raise ValueError('TabM requires both binary classes in its training fold.')
        self.n_features_in_ = int(x.shape[1])
        self.model_ = self._make_model(self.n_features_in_)
        p = self.params
        optimizer = torch.optim.AdamW(self.model_.parameters(),
            lr=float(p['learning_rate']), weight_decay=float(p['weight_decay']))
        xt = torch.as_tensor(x, device=self.device)
        yt = torch.as_tensor(y, device=self.device)
        rng = np.random.default_rng(self.seed)
        history = []
        batch_size = min(int(p.get('batch_size', 64)), len(y))
        for _ in range(int(p['epochs'])):
            self.model_.train()
            order = rng.permutation(len(y))
            losses = []
            for start in range(0, len(y), batch_size):
                ids = torch.as_tensor(order[start:start + batch_size],
                                      dtype=torch.long, device=self.device)
                logits = self.model_(xt[ids], None).squeeze(-1)
                # Official protocol: mean of k individual losses, NOT loss of mean.
                target = yt[ids, None].expand_as(logits)
                loss = F.binary_cross_entropy_with_logits(logits, target)
                if not torch.isfinite(loss):
                    raise RuntimeError('TabM training loss became non-finite.')
                optimizer.zero_grad(set_to_none=True)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(self.model_.parameters(), max_norm=5.0)
                optimizer.step()
                losses.append(float(loss.detach().cpu()))
            history.append(float(np.mean(losses)))
        self.model_.eval()
        self.training_summary_ = dict(epochs=int(p['epochs']), batch_size=batch_size,
            first_epoch_loss=history[0], final_epoch_loss=history[-1],
            early_stopping=False, embedding='LinearReLUEmbeddings',
            training_loss='mean individual binary cross-entropy',
            prediction='mean of member probabilities')
        return self

    def predict_proba(self, x):
        import torch
        x = np.asarray(x, dtype=np.float32)
        if x.ndim != 2 or x.shape[1] != self.n_features_in_:
            raise ValueError('TabM feature order/count differs from its fitted inputs.')
        self.model_.eval()
        out = []
        with torch.inference_mode():
            for start in range(0, len(x), 512):
                z = torch.as_tensor(x[start:start + 512], device=self.device)
                # Official protocol: average probabilities, NOT logits.
                p = self.model_(z, None).squeeze(-1).sigmoid().mean(dim=1)
                out.append(p.cpu().numpy())
        p = np.concatenate(out).astype(float) if out else np.empty(0, dtype=float)
        return np.column_stack([1.0 - p, p])

    def save(self, path):
        import torch
        payload = dict(schema='pa17_tabm_v1', tabm_version=md.version('tabm'),
            torch_version=str(torch.__version__), params=self.params, seed=self.seed,
            threads=self.threads, n_features=self.n_features_in_,
            training_summary=self.training_summary_,
            state_dict={k: v.detach().cpu() for k, v in self.model_.state_dict().items()})
        torch.save(payload, path)

    @classmethod
    def load(cls, path, device='cpu'):
        import torch
        payload = torch.load(path, map_location='cpu', weights_only=True)
        if payload['schema'] != 'pa17_tabm_v1':
            raise RuntimeError('Unrecognized TabM frozen-state schema.')
        if payload['tabm_version'] != md.version('tabm'):
            raise RuntimeError('Load frozen TabM using the same tabm package version.')
        obj = cls(payload['params'], payload['seed'], device, payload['threads'])
        obj.n_features_in_ = int(payload['n_features'])
        obj.model_ = obj._make_model(obj.n_features_in_)
        obj.model_.load_state_dict(payload['state_dict'], strict=True)
        obj.model_.eval()
        obj.training_summary_ = payload['training_summary']
        return obj


def pa17_py_assert_v2(clf, fitted=False):
    from tabpfn.model_loading import ModelSource
    path = getattr(clf, 'model_path', None)
    expected = ModelSource.get_classifier_v2().default_filename
    if not isinstance(path, (str, os.PathLike)):
        raise RuntimeError('V2 requires one explicitly selected checkpoint path.')
    path = os.fspath(path)
    if os.path.basename(path) != expected:
        raise RuntimeError('Expected V2 checkpoint ' + expected + '; got ' + os.path.basename(path))
    if fitted:
        configs = getattr(clf, 'configs_', None)
        if not configs or any(type(c).__name__ != 'TabPFNV2Config' for c in configs):
            raise RuntimeError('Loaded foundation architecture is not TabPFN V2.')
    return path


def pa17_py_check(kinds, threads=1):
    import sys
    versions = dict(numpy=md.version('numpy'), pandas=md.version('pandas'),
        scipy=md.version('scipy'), python_executable=sys.executable,
        python_version=sys.version.split()[0])
    versions['scikit-learn'] = md.version('scikit-learn')
    if versions['scikit-learn'] != '1.9.1':
        raise RuntimeError('Use scikit-learn==1.9.1 in the dedicated PA17 environment.')
    if any(k in kinds for k in ('TabPFN', 'TabM')):
        import torch
        torch.set_num_threads(int(threads))
        versions['torch'] = md.version('torch')
    if 'EBM' in kinds:
        from interpret.glassbox import ExplainableBoostingClassifier
        versions['interpret-core'] = md.version('interpret-core')
        if versions['interpret-core'] != '0.7.8':
            raise RuntimeError('Use interpret-core==0.7.8 in the PA17 environment.')
    if 'TabPFN' in kinds:
        import tabpfn
        from tabpfn import TabPFNClassifier
        from tabpfn.constants import ModelVersion
        from tabpfn.model_loading import ModelSource
        versions['tabpfn'] = md.version('tabpfn')
        if versions['tabpfn'] != PA17_TABPFN_PACKAGE_VERSION:
            raise RuntimeError('PA17 requires tabpfn==9.1.0 and V2; use its dedicated environment.')
        if getattr(tabpfn, '__version__', 'unknown') != versions['tabpfn']:
            raise RuntimeError('Loaded TabPFN code differs from installed package; use a fresh/background R session.')
        if not hasattr(TabPFNClassifier, 'create_default_for_version') or not hasattr(ModelVersion, 'V2'):
            raise RuntimeError('The explicit TabPFN V2 selector is unavailable.')
        versions['tabpfn_model_version'] = 'V2'
        versions['tabpfn_checkpoint'] = ModelSource.get_classifier_v2().default_filename
    if 'TabM' in kinds:
        from tabm import TabM
        from rtdl_num_embeddings import LinearReLUEmbeddings
        versions['tabm'] = md.version('tabm')
        versions['rtdl_num_embeddings'] = md.version('rtdl_num_embeddings')
        if versions['tabm'] != PA17_TABM_PACKAGE_VERSION or not hasattr(TabM, 'make'):
            raise RuntimeError('Use the official tabm==0.0.3 package with TabM.make.')
    if 'AdaBoost' in kinds:
        from sklearn.ensemble import AdaBoostClassifier
        import inspect
        if 'estimator' not in inspect.signature(AdaBoostClassifier).parameters:
            raise RuntimeError('AdaBoost requires the estimator= API.')
    if 'NaiveBayes' in kinds:
        from sklearn.naive_bayes import GaussianNB
    if 'GaussianProcess' in kinds:
        from sklearn.gaussian_process import GaussianProcessClassifier
    if 'CatBoost' in kinds:
        import catboost
        from catboost import CatBoostClassifier
        versions['catboost'] = md.version('catboost')
        if versions['catboost'] != PA17_CATBOOST_PACKAGE_VERSION:
            raise RuntimeError('Use catboost==1.2.10 in the dedicated PA17 environment.')
        if getattr(catboost, '__version__', 'unknown') != versions['catboost']:
            raise RuntimeError('Loaded CatBoost differs from its installed package; use a fresh/background session.')
    return json.dumps(versions)


def pa17_py_fit(kind, x, y, params_json, seed, device='cpu', threads=1):
    from threadpoolctl import threadpool_limits
    p = json.loads(params_json)
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.int64).reshape(-1)
    if kind == 'EBM':
        from interpret.glassbox import ExplainableBoostingClassifier
        for k in ('interactions', 'max_bins', 'min_samples_leaf', 'max_leaves',
                  'outer_bags', 'max_rounds', 'early_stopping_rounds'):
            if k in p: p[k] = int(p[k])
        clf = ExplainableBoostingClassifier(**p, random_state=int(seed), n_jobs=int(threads))
    elif kind == 'TabPFN':
        from tabpfn import TabPFNClassifier
        from tabpfn.constants import ModelVersion
        clf = TabPFNClassifier.create_default_for_version(ModelVersion.V2,
            n_estimators=int(p['n_estimators']), device=device, random_state=int(seed),
            n_preprocessing_jobs=int(threads), fit_mode='fit_preprocessors', show_progress_bar=False)
        if isinstance(clf.model_path, os.PathLike): clf.model_path = os.fspath(clf.model_path)
        pa17_py_assert_v2(clf)
    elif kind == 'AdaBoost':
        from sklearn.ensemble import AdaBoostClassifier
        from sklearn.tree import DecisionTreeClassifier
        base = DecisionTreeClassifier(max_depth=int(p.pop('max_depth')),
            min_samples_leaf=int(p.pop('min_samples_leaf', 5)), random_state=int(seed))
        clf = AdaBoostClassifier(estimator=base, n_estimators=int(p['n_estimators']),
            learning_rate=float(p['learning_rate']), random_state=int(seed))
    elif kind == 'NaiveBayes':
        from sklearn.naive_bayes import GaussianNB
        clf = GaussianNB(var_smoothing=float(p['var_smoothing']))
    elif kind == 'GaussianProcess':
        from sklearn.gaussian_process import GaussianProcessClassifier
        from sklearn.gaussian_process.kernels import ConstantKernel, RBF, Matern
        name = str(p['kernel'])
        if name == 'RBF': base = RBF(1.0, length_scale_bounds=(1e-2, 1e2))
        elif name == 'Matern15': base = Matern(1.0, length_scale_bounds=(1e-2, 1e2), nu=1.5)
        elif name == 'Matern25': base = Matern(1.0, length_scale_bounds=(1e-2, 1e2), nu=2.5)
        else: raise ValueError('Unknown GPC kernel: ' + name)
        clf = GaussianProcessClassifier(kernel=ConstantKernel(1.0, (1e-2, 1e2))*base,
            optimizer='fmin_l_bfgs_b', n_restarts_optimizer=int(p.get('n_restarts_optimizer', 0)),
            max_iter_predict=int(p.get('max_iter_predict', 100)), warm_start=False,
            copy_X_train=True, random_state=int(seed), n_jobs=int(threads))
    elif kind == 'TabM':
        clf = PA17TabMClassifier(p, seed, device=device, threads=threads)
    elif kind == 'CatBoost':
        from catboost import CatBoostClassifier
        # Fixed iteration count comes from training CV, never from either validation cohort.
        clf = CatBoostClassifier(iterations=int(p['iterations']), depth=int(p['depth']),
            learning_rate=float(p['learning_rate']), l2_leaf_reg=float(p['l2_leaf_reg']),
            boosting_type=str(p['boosting_type']), loss_function='Logloss', eval_metric='AUC',
            task_type='CPU', random_seed=int(seed), thread_count=int(threads),
            use_best_model=False, allow_writing_files=False, verbose=False)
    else:
        raise ValueError(kind)
    with threadpool_limits(limits=int(threads)):
        clf.fit(x, y)
    if kind == 'TabPFN': pa17_py_assert_v2(clf, fitted=True)
    key = str(uuid.uuid4())
    _pa17_handles[key] = clf
    return key


def pa17_py_predict(key, x):
    from threadpoolctl import threadpool_limits
    clf = _pa17_handles[key]
    classes = np.asarray(clf.classes_)
    hit = np.where(classes == 1)[0]
    if len(hit) != 1: raise RuntimeError('Positive class1 is missing or ambiguous.')
    with threadpool_limits(limits=1):
        if type(clf).__name__ == 'CatBoostClassifier':
            p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64),
                thread_count=1)[:, hit[0]], dtype=float)
        else:
            p = np.asarray(clf.predict_proba(np.asarray(x, dtype=np.float64))[:, hit[0]], dtype=float)
    if not np.all(np.isfinite(p)) or np.any((p < -1e-7) | (p > 1 + 1e-7)):
        raise RuntimeError('Invalid model probabilities.')
    return np.clip(p, 0.0, 1.0)


def pa17_py_drop(key):
    _pa17_handles.pop(key, None)
    gc.collect()
    if 'torch' in __import__('sys').modules:
        import torch
        if torch.cuda.is_available(): torch.cuda.empty_cache()


def pa17_py_save(kind, key, path):
    clf = _pa17_handles[key]
    if kind == 'TabPFN':
        from tabpfn.model_loading import save_fitted_tabpfn_model
        pa17_py_assert_v2(clf, fitted=True)
        save_fitted_tabpfn_model(clf, path)
    elif kind == 'TabM':
        clf.save(path)
    elif kind == 'CatBoost':
        clf.save_model(path, format='cbm')
    else:
        import joblib
        joblib.dump(clf, path)
    return path


def pa17_py_load(kind, path, device='cpu'):
    if kind == 'TabPFN':
        from tabpfn.model_loading import load_fitted_tabpfn_model
        clf = load_fitted_tabpfn_model(path, device=device)
        pa17_py_assert_v2(clf, fitted=True)
    elif kind == 'TabM':
        clf = PA17TabMClassifier.load(path, device=device)
    elif kind == 'CatBoost':
        from catboost import CatBoostClassifier
        clf = CatBoostClassifier()
        clf.load_model(path, format='cbm')
    else:
        import joblib
        clf = joblib.load(path)
    key = str(uuid.uuid4())
    _pa17_handles[key] = clf
    return key


def pa17_py_weight_info(key):
    clf = _pa17_handles[key]
    path = pa17_py_assert_v2(clf, fitted=True)
    digest = None
    if os.path.isfile(path):
        st = os.stat(path)
        cache_key = (os.path.abspath(path), st.st_size, st.st_mtime_ns)
        digest = _pa17_weight_hash_cache.get(cache_key)
        if digest is None:
            h = hashlib.sha256()
            with open(path, 'rb') as f:
                for block in iter(lambda: f.read(1048576), b''): h.update(block)
            digest = h.hexdigest()
            _pa17_weight_hash_cache[cache_key] = digest
    return json.dumps(dict(model_version='V2', package_version=md.version('tabpfn'),
        path=path, sha256=digest, architecture=[type(c).__name__ for c in clf.configs_]))


def pa17_py_model_info(kind, key):
    clf = _pa17_handles[key]
    if kind == 'TabM':
        return json.dumps(dict(package='tabm', version=md.version('tabm'),
            n_features=clf.n_features_in_, params=clf.params, training=clf.training_summary_))
    if kind == 'GaussianProcess':
        return json.dumps(dict(kernel_optimized=str(clf.kernel_),
            log_marginal_likelihood=float(clf.log_marginal_likelihood_value_),
            implementation='sklearn.gaussian_process.GaussianProcessClassifier'))
    if kind == 'CatBoost':
        return json.dumps(dict(package='catboost', version=md.version('catboost'),
            implementation='catboost.CatBoostClassifier', tree_count=int(clf.tree_count_),
            classes=np.asarray(clf.classes_).tolist(), params=clf.get_all_params()))
    return json.dumps({})


def pa17_py_preflight(device='cpu', threads=1):
    # Independent synthetic inputs; no development or validation patient is used.
    import tempfile
    rng = np.random.default_rng(52017)
    x = rng.normal(size=(20, 7))
    y = np.array([0, 1] * 10, dtype=np.int64)
    checks = dict(
        NaiveBayes=dict(var_smoothing=1e-9),
        GaussianProcess=dict(kernel='RBF', n_restarts_optimizer=0, max_iter_predict=100),
        TabM=dict(n_blocks=2,d_block=16,k=4,dropout=.1,d_embedding=4,
                  epochs=2,batch_size=16,learning_rate=.002,weight_decay=.0003),
        TabPFN=dict(n_estimators=1),
        CatBoost=dict(iterations=12,depth=2,learning_rate=.1,l2_leaf_reg=3,boosting_type='Ordered'))
    result = {}
    for kind, params in checks.items():
        key = restored = None
        try:
            key = pa17_py_fit(kind,x,y,json.dumps(params),52017,device=device,threads=threads)
            p = pa17_py_predict(key,x[:4])
            if kind == 'TabPFN':
                info = json.loads(pa17_py_weight_info(key))
                if not info['sha256']: raise RuntimeError('V2 weights not found for SHA256 recording.')
            else:
                info = json.loads(pa17_py_model_info(kind,key))
            if kind in ('NaiveBayes','GaussianProcess','TabM','CatBoost'):
                with tempfile.TemporaryDirectory(prefix='pa17_preflight_') as tmp:
                    suffix = '.pt' if kind=='TabM' else '.cbm' if kind=='CatBoost' else '.joblib'
                    path = os.path.join(tmp,'model'+suffix)
                    pa17_py_save(kind,key,path)
                    restored = pa17_py_load(kind,path,device)
                    delta = float(np.max(np.abs(p-pa17_py_predict(restored,x[:4]))))
                    if delta > 1e-6: raise RuntimeError('Synthetic frozen reload changed predictions.')
                    info['reload_max_abs_difference'] = delta
            info['preflight'] = 'synthetic fit/predict passed'
            result[kind] = info
        except Exception as exc:
            detail = str(exc)
            for name in ('TABPFN_TOKEN','HF_TOKEN'):
                token = os.environ.get(name,'')
                if token: detail = detail.replace(token,'[REDACTED]')
            raise RuntimeError(kind+' preflight failed before feature selection/CV: '+
                type(exc).__name__+': '+detail) from None
        finally:
            if restored is not None: pa17_py_drop(restored)
            if key is not None: pa17_py_drop(key)
    return json.dumps(result)
)---"

PA17_MODELS <- c("LR","DT","RF","KNN","SVM","NNet","XGBoost","LightGBM",
  "ElasticNet","GAM","EBM","LASSO","TabPFN","AdaBoost","NaiveBayes","TabM","GaussianProcess","CatBoost")
PA17_PYTHON_MODELS <- c("EBM","TabPFN","AdaBoost","NaiveBayes","TabM","GaussianProcess","CatBoost")
PA17_SET_ORDER <- c("Training","Validation","Prospective")
PA17_COLORS <- c(LR="red",DT="blue",RF="green",KNN="purple",SVM="orange",NNet="brown",
  XGBoost="pink",LightGBM="cyan",ElasticNet="#009E73",GAM="#CC79A7",EBM="#D55E00",
  LASSO="#666666",TabPFN="#332288",AdaBoost="#8F3985",NaiveBayes="#4477AA",
  TabM="#D4A017",GaussianProcess="#AA4499",CatBoost="#000000")
PA17_FULL_NAMES <- c(LR="Logistic regression",DT="Decision tree",RF="Random forest",
  KNN="k-nearest neighbors",SVM="Support vector machine",NNet="Neural network",
  XGBoost="Extreme gradient boosting",LightGBM="Light gradient boosting machine",
  ElasticNet="Elastic net logistic regression",GAM="Generalized additive model",
  EBM="Explainable boosting machine",LASSO="LASSO logistic regression",TabPFN="TabPFN V2",
  AdaBoost="AdaBoost with shallow decision trees",NaiveBayes="Gaussian naive Bayes",
  TabM="TabM with numerical embeddings",GaussianProcess="Gaussian process classifier",
  CatBoost="CatBoost classifier")
stopifnot(length(PA17_MODELS)==18L,!anyDuplicated(PA17_MODELS),
  setequal(names(PA17_COLORS),PA17_MODELS),setequal(names(PA17_FULL_NAMES),PA17_MODELS))

pa17_packages <- function(models,docx=TRUE) {
  map <- c(DT="rpart",RF="ranger",KNN="kknn",SVM="e1071",NNet="nnet",
    XGBoost="xgboost",LightGBM="lightgbm",ElasticNet="glmnet",LASSO="glmnet",GAM="mgcv",
    setNames(rep("reticulate",length(PA17_PYTHON_MODELS)),PA17_PYTHON_MODELS))
  unique(c("stats","pROC","ggplot2","jsonlite",unname(map[intersect(models,names(map))]),
    if(docx)c("flextable","officer")))
}
pa17_install_r <- function(cfg) {
  pk <- pa17_packages(cfg$models, cfg$export_docx)
  missing <- pk[!vapply(pk, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing) && cfg$install_r)
    install.packages(missing, repos="https://cloud.r-project.org")
  missing <- pk[!vapply(pk, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("缺少R包：", paste(missing,collapse=", "),
    "。请 install.packages() 安装。XGBoost/LightGBM源码编译需要系统编译工具。")
  if ("reticulate" %in% pk && utils::packageVersion("reticulate") < "1.41.0")
    stop("请先 install.packages('reticulate') 更新到>=1.41，重启R会话后再运行。")
}

pa17_pip_install <- function(envdir,packages,cfg,extra=character(0)) {
  python <- if(identical(.Platform$OS.type,"windows"))file.path(envdir,"Scripts","python.exe") else file.path(envdir,"bin","python")
  args <- c("-m","pip","install","--upgrade-strategy","only-if-needed",
    "--timeout","45","--retries","1",extra,vapply(packages,shQuote,character(1)))
  run <- function()suppressWarnings(system2(python,args,stdout=TRUE,stderr=TRUE))
  log <- run();status <- attr(log,"status");if(is.null(status))status <- 0L
  stale_proxy <- any(grepl("127.0.0.1|localhost",log))&&
    any(grepl("Connection refused|Failed to establish a new connection",log,ignore.case=TRUE))
  if(status!=0L&&stale_proxy&&isTRUE(cfg$retry_stale_proxy_direct)) {
    message("pip连接已失效的本机代理；仅对本次安装临时绕过后重试。")
    keys <- c("http_proxy","https_proxy","all_proxy","HTTP_PROXY","HTTPS_PROXY","ALL_PROXY",
      "PIP_PROXY","PIP_CONFIG_FILE","NO_PROXY","no_proxy")
    old <- Sys.getenv(keys,unset=NA_character_)
    on.exit({Sys.unsetenv(keys);keep <- !is.na(old)
      if(any(keep))do.call(Sys.setenv,as.list(old[keep]))},add=TRUE)
    Sys.unsetenv(keys);Sys.setenv(PIP_CONFIG_FILE="/dev/null",NO_PROXY="*",no_proxy="*")
    log <- run();status <- attr(log,"status");if(is.null(status))status <- 0L
  }
  log <- gsub("(https?://)[^/@[:space:]]+:[^/@[:space:]]+@","\\1[REDACTED]@",log)
  if(status!=0L)stop("PA17环境安装失败：\n",paste(tail(log,18L),collapse="\n"))
  message(paste(tail(log,3L),collapse="\n"))
  invisible(TRUE)
}

pa17_init_python <- function(cfg) {
  kinds <- intersect(cfg$models,PA17_PYTHON_MODELS)
  if(!length(kinds))return(invisible(NULL))
  if(!requireNamespace("reticulate",quietly=TRUE))stop("请安装reticulate。")
  Sys.setenv(TABPFN_DISABLE_TELEMETRY="1",TABPFN_NO_BROWSER="1")
  envdir <- dirname(dirname(reticulate::virtualenv_python(cfg$python_env)))
  already <- reticulate::py_available(initialize=FALSE)
  if(already) {
    active <- reticulate::py_eval("__import__('sys').prefix",convert=TRUE)
    if(!dir.exists(envdir)||!identical(normalizePath(active),normalizePath(envdir)))
      stop("当前会话已绑定其他Python。请使用本脚本的自动后台启动，或在新R会话运行；不在已加载环境中降级软件包。")
  } else {
    if(!reticulate::virtualenv_exists(envdir)) {
      if(!cfg$install_python)stop("PA17独立环境不存在：",envdir)
      base_python <- cfg$python_executable
      if(!nzchar(base_python)) {
        previous <- path.expand("~/.virtualenvs/pa14-python311/bin/python")
        if(file.exists(previous))base_python <- previous
      }
      if(nzchar(base_python))reticulate::virtualenv_create(envdir,python=base_python,
        packages=FALSE,system_site_packages=FALSE)
      else reticulate::virtualenv_create(envdir,version=">=3.11",
        packages=FALSE,system_site_packages=FALSE)
    }
    if(cfg$install_python) {
      if(!identical(Sys.info()[["sysname"]],"Darwin")&&identical(cfg$tabpfn_device,"cpu"))
        pa17_pip_install(envdir,"torch==2.14.1",cfg,
          extra=c("--index-url","https://download.pytorch.org/whl/cpu"))
      needed <- c("numpy","pandas","scipy","joblib","threadpoolctl","torch==2.14.1",
        unname(cfg$python_versions))
      pa17_pip_install(envdir,needed,cfg)
    }
    python <- if(identical(.Platform$OS.type,"windows"))file.path(envdir,"Scripts","python.exe") else file.path(envdir,"bin","python")
    # Preserve the virtualenv executable path rather than resolving its symlink.
    Sys.setenv(RETICULATE_PYTHON=python)
    reticulate::use_virtualenv(envdir,required=TRUE)
  }
  reticulate::py_run_string(PA17_PYTHON)
  v <- reticulate::py$pa17_py_check(as.list(kinds),as.integer(cfg$threads))
  message("Python版本：",v)
  invisible(v)
}


pa17_prob <- function(p, n=NULL) {
  p <- as.numeric(p)
  if ((!is.null(n) && length(p)!=n) || any(!is.finite(p)) || any(p < -1e-7 | p > 1+1e-7))
    stop("概率长度错误、存在非有限值或超出[0,1]。")
  pmax(0,pmin(1,p))
}
pa17_auc <- function(y,p) {
  if (length(unique(y))!=2L) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(y,pa17_prob(p,length(y)),levels=c(0,1),direction="<",quiet=TRUE)))
}
pa17_hash <- function(x) {
  f <- tempfile(); on.exit(unlink(f)); saveRDS(x,f,version=3)
  unname(tools::md5sum(f))
}
pa17_save_rds <- function(x,path) {
  f <- paste0(path,".tmp"); saveRDS(x,f,version=3)
  # 同目录移动；Windows已有目标时先删旧目标（checkpoint不影响源数据）。
  if (file.exists(path)) unlink(path)
  if (!file.rename(f,path)) stop("保存失败：",path)
}
pa17_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,fileEncoding="UTF-8")
pa17_log <- function(cfg,...) {
  line <- paste0(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),"  ",paste0(...,collapse=""))
  message(line); cat(line,"\n",file=file.path(cfg$output_dir,"Run_log.txt"),append=TRUE)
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

pa17_folds <- function(y,k,repeats,seed) {
  if (min(table(y))<k) stop("少数类例数不足以分",k,"折。")
  set.seed(seed); out <- list(); j <- 0L
  for (r in seq_len(repeats)) {
    f <- integer(length(y))
    for (cl in sort(unique(y))) {
      ii <- sample(which(y==cl)); f[ii] <- rep(seq_len(k),length.out=length(ii))
    }
    for (fold in seq_len(k)) {
      j <- j+1L; va <- which(f==fold)
      out[[j]] <- list(train=setdiff(seq_along(y),va),valid=va,repeat_id=r,fold=fold,id=j)
    }
  }
  out
}

pa17_grid <- function(model,cfg) {
  ex <- identical(cfg$search,"expanded")
  grid <- switch(model,
    LR=list(list()),
    DT=expand.grid(cp=if(ex)c(.001,.003,.005,.01,.02,.05,.1)else c(.001,.01,.05),
      minsplit=if(ex)c(20L,30L,40L)else 20L,maxdepth=c(2L,3L,4L)),
    RF=expand.grid(mtry=c(1L,2L,7L),splitrule=c("extratrees","gini"),min.node.size=c(10L,20L,30L)),
    KNN=expand.grid(k=if(ex)c(25L,35L,45L,55L,65L,75L,95L,115L)else c(25L,55L,95L,115L),
      distance=c(1,2),kernel=c("rectangular","gaussian")),
    SVM=expand.grid(cost=if(ex)2^(-5:2)else c(.5,1,2,4),
      gamma=if(ex)2^(-9:-2)else c(.0078125,.015625,.03125,.0625)),
    NNet=expand.grid(size=c(1L,2L,3L),decay=c(.01,.05,.1,.3,1)),
    LASSO=expand.grid(alpha=1,lambda=10^seq(-4,1,length.out=21)),
    ElasticNet=expand.grid(alpha=if(ex)c(.1,.25,.5,.75,.9)else c(.25,.5,.75),
      lambda=10^seq(-4,1,length.out=21)),
    GAM=expand.grid(k=c(3L,4L,5L),gamma=c(1,1.4)),
    EBM=expand.grid(interactions=c(0L,2L),max_bins=c(32L,64L),min_samples_leaf=10L,
      max_leaves=2L,learning_rate=.01,outer_bags=8L,validation_size=.15,
      max_rounds=cfg$ebm_rounds,early_stopping_rounds=50L),
    TabPFN=expand.grid(n_estimators=c(4L,8L)),
    CatBoost=expand.grid(depth=if(ex)c(2L,3L,4L,5L)else c(2L,3L),
      learning_rate=if(ex)c(.01,.03,.1)else c(.03,.1),iterations=c(200L,500L),
      l2_leaf_reg=if(ex)c(3,10)else 3,boosting_type="Ordered",stringsAsFactors=FALSE),
    NaiveBayes=expand.grid(var_smoothing=if(ex)10^seq(-11,-3,by=1)else c(1e-9,1e-7,1e-5,1e-3)),
    GaussianProcess=expand.grid(kernel=c("RBF","Matern15","Matern25"),
      n_restarts_optimizer=if(ex)c(0L,1L)else 0L,max_iter_predict=100L,stringsAsFactors=FALSE),
    TabM={
      z <- data.frame(n_blocks=c(2L,2L,2L,3L),d_block=c(64L,64L,128L,64L),k=16L,
        dropout=c(.1,.2,.1,.1),d_embedding=8L,epochs=c(100L,200L,100L,100L),batch_size=64L,
        learning_rate=c(.002,.001,.002,.001),weight_decay=c(.0003,.001,.0003,.001))
      if(ex)z <- do.call(rbind,lapply(c(16L,32L),function(k)do.call(rbind,lapply(c(8L,16L),function(e){a<-z;a$k<-k;a$d_embedding<-e;a}))))
      z
    },
    AdaBoost=expand.grid(max_depth=c(1L,2L),n_estimators=c(50L,100L,200L),
      learning_rate=if(ex)c(.03,.1,.3,1)else c(.1,.5),min_samples_leaf=5L),
    XGBoost=if(ex)expand.grid(max_depth=c(2L,3L),min_child_weight=c(3,5),gamma=c(.1,.3),
      eta=c(.03,.05),subsample=.7,colsample_bytree=.7,lambda=2,alpha=1,nrounds=c(50L,100L,150L))
      else data.frame(max_depth=c(2L,2L,3L,3L,2L,2L,3L,3L),min_child_weight=3,
        gamma=rep(c(.1,.3),4),eta=rep(c(.03,.05),each=4),subsample=.7,
        colsample_bytree=.7,lambda=2,alpha=1,nrounds=rep(c(100L,150L),4)),
    LightGBM=if(ex)expand.grid(max_depth=c(2L,3L),num_leaves=c(3L,4L,7L),
      learning_rate=c(.03,.05),min_data_in_leaf=c(20L,30L),lambda_l1=c(0,1),
      lambda_l2=1,nrounds=c(50L,100L,150L))
      else data.frame(max_depth=rep(c(2L,3L),each=4),num_leaves=rep(c(4L,7L),each=4),
        learning_rate=.05,min_data_in_leaf=20L,lambda_l1=rep(c(0,1),4),lambda_l2=1,
        nrounds=rep(c(100L,100L,150L,150L),2)),stop("未知模型：",model))
  if (is.data.frame(grid)) {
    if (model=="LightGBM") grid <- grid[grid$num_leaves <= 2^grid$max_depth,,drop=FALSE]
    grid <- lapply(seq_len(nrow(grid)),function(i) as.list(grid[i,,drop=FALSE]))
  }
  grid
}
pa17_params_text <- function(p) {
  if (!length(p)) return("Parameter=none")
  paste(vapply(names(p),function(nm) paste0(nm,"=",as.character(p[[nm]])),""),collapse="; ")
}


pa17_fit <- function(model,x,y,hp,seed,cfg) {
  set.seed(seed); hp <- lapply(hp,function(z) if(is.factor(z))as.character(z)else z)
  dd <- data.frame(Result=factor(y,levels=c(0,1),labels=c("No","Yes")),x,check.names=FALSE)
  obj <- switch(model,
    LR=stats::glm(Result~.,data=transform(dd,Result=y),family=binomial(),control=glm.control(maxit=100)),
    DT=rpart::rpart(Result~.,data=dd,method="class",control=rpart::rpart.control(
      cp=hp$cp,minsplit=hp$minsplit,minbucket=max(7L,floor(hp$minsplit/3)),maxdepth=hp$maxdepth,xval=0)),
    RF=ranger::ranger(Result~.,data=dd,probability=TRUE,num.trees=cfg$rf_trees,
      mtry=hp$mtry,splitrule=hp$splitrule,min.node.size=hp$min.node.size,
      max.depth=10L,regularization.factor=.8,regularization.usedepth=TRUE,
      seed=seed,num.threads=cfg$threads,verbose=FALSE),
    KNN=list(train=dd,hp=hp),
    SVM=e1071::svm(x=x,y=dd$Result,kernel="radial",type="C-classification",
      cost=hp$cost,gamma=hp$gamma,probability=TRUE,scale=FALSE),
    NNet=nnet::nnet(x=x,y=y,size=hp$size,decay=hp$decay,entropy=TRUE,
      linout=FALSE,trace=FALSE,maxit=cfg$nnet_maxit,MaxNWts=10000),
    LASSO=, ElasticNet=glmnet::glmnet(x=x,y=y,family="binomial",
      alpha=hp$alpha,lambda=sort(unique(c(hp$lambda,10^seq(1,-4,length.out=80))),decreasing=TRUE),
      standardize=FALSE,intercept=TRUE,maxit=100000),
    GAM={
      terms <- vapply(colnames(x),function(nm) {
        ku <- min(as.integer(hp$k),length(unique(x[,nm])))
        if (ku<3L) paste0("`",nm,"`") else paste0("s(`",nm,"`,k=",ku,",bs='tp')")
      },"")
      # 使用mgcv命名空间，避免公式保存整个当前拟合环境。
      ff <- as.formula(paste("Result~",paste(terms,collapse="+")),env=asNamespace("mgcv"))
      mgcv::gam(ff,data=transform(dd,Result=y),family=binomial(),method="REML",select=TRUE,gamma=hp$gamma)
    },
    XGBoost={
      pp <- hp; pp$nrounds <- NULL
      pp$reg_lambda <- pp$lambda; pp$lambda <- NULL
      pp$reg_alpha <- pp$alpha; pp$alpha <- NULL
      pp <- c(pp,list(objective="binary:logistic",eval_metric="auc",seed=seed,
                       nthread=cfg$threads,tree_method="hist"))
      xgboost::xgb.train(params=pp,data=xgboost::xgb.DMatrix(x,label=y),
                         nrounds=as.integer(hp$nrounds),verbose=0)
    },
    LightGBM={
      pp <- hp; pp$nrounds <- NULL
      pp <- c(pp,list(objective="binary",metric="auc",feature_pre_filter=FALSE,
        verbosity=-1,seed=seed,bagging_seed=seed,feature_fraction_seed=seed,
        data_random_seed=seed,num_threads=cfg$threads,deterministic=TRUE,force_col_wise=TRUE))
      lightgbm::lgb.train(params=pp,data=lightgbm::lgb.Dataset(x,label=y,
        params=list(feature_pre_filter=FALSE)),nrounds=as.integer(hp$nrounds),verbose=-1)
    },
    EBM=, TabPFN=, AdaBoost=, NaiveBayes=, TabM=, GaussianProcess=, CatBoost=reticulate::py$pa17_py_fit(model,x,as.integer(y),
      jsonlite::toJSON(hp,auto_unbox=TRUE),as.integer(seed),cfg$tabpfn_device,as.integer(cfg$threads)),
    stop("未知模型：",model))
  if (model=="LR" && !isTRUE(obj$converged)) stop("LR未收敛。")
  if (model=="NNet" && obj$convergence!=0L) stop("NNet未收敛；增加nnet_maxit或decay。")
  list(model=model,object=obj,hp=hp)
}
pa17_predict <- function(fit,x) {
  obj <- fit$object; model <- fit$model; hp <- fit$hp
  dd <- as.data.frame(x,check.names=FALSE)
  p <- switch(model,
    LR=as.numeric(predict(obj,newdata=dd,type="response")),
    DT=predict(obj,newdata=dd,type="prob")[,"Yes"],
    RF=predict(obj,data=dd)$predictions[,"Yes"],
    KNN={
      ku <- min(as.integer(hp$k),nrow(obj$train)-1L)
      kknn::kknn(Result~.,train=obj$train,test=dd,k=ku,distance=hp$distance,
                kernel=hp$kernel,scale=FALSE)$prob[,"Yes"]
    },
    SVM=attr(predict(obj,newdata=x,probability=TRUE),"probabilities")[,"Yes"],
    NNet=as.numeric(predict(obj,x,type="raw")),
    LASSO=, ElasticNet=as.numeric(predict(obj,newx=x,s=hp$lambda,type="response")),
    GAM=as.numeric(predict(obj,newdata=dd,type="response")),
    XGBoost=as.numeric(predict(obj,xgboost::xgb.DMatrix(x))),
    LightGBM=as.numeric(predict(obj,x)),
    EBM=, TabPFN=, AdaBoost=, NaiveBayes=, TabM=, GaussianProcess=, CatBoost=reticulate::py$pa17_py_predict(obj,x))
  pa17_prob(p,nrow(x))
}
pa17_release <- function(fit) {
  if (!is.null(fit) && fit$model %in% PA17_PYTHON_MODELS) reticulate::py$pa17_py_drop(fit$object)
  invisible(NULL)
}

pa17_calibration_point <- function(y,p) {
  p <- pa17_prob(p,length(y)); z <- qlogis(pmax(1e-6,pmin(1-1e-6,p)))
  safe_glm <- function(formula,d) {
    f <- tryCatch(suppressWarnings(glm(formula,data=d,family=binomial(),
                                      control=glm.control(maxit=100))),error=function(e)NULL)
    if (is.null(f) || !isTRUE(f$converged)) return(NULL)
    f
  }
  d <- data.frame(y=y,z=z)
  intercept <- slope <- NA_real_
  if (length(unique(y))==2) {
    a <- safe_glm(y~offset(z),d); if (!is.null(a)) intercept <- unname(coef(a)[1])
    if (sd(z)>1e-10) {
      b <- safe_glm(y~z,d); if (!is.null(b)) slope <- unname(coef(b)["z"])
    }
  }
  c(Brier=mean((y-p)^2),CITL=intercept,CalSlope=slope)
}

pa17_bins <- function(d,groups=5L) {
  p <- d$Probability; n <- length(p)
  g <- pmax(1L,pmin(groups,as.integer(ceiling(groups*rank(p,ties.method="average")/n))))
  if (any(g!=g[match(p,p)])) stop("同值概率被拆进不同校准组。")
  do.call(rbind,lapply(sort(unique(g)),function(gg) {
    ii <- which(g==gg); nn <- length(ii); e <- sum(d$Actual[ii]); v <- e/nn
    z <- qnorm(.975); den <- 1+z^2/nn; mid <- (v+z^2/(2*nn))/den
    half <- z*sqrt(v*(1-v)/nn+z^2/(4*nn^2))/den
    data.frame(Set=d$Set[1],Model=d$Model[1],Group=gg,N=nn,Events=e,
      MeanPredicted=mean(p[ii]),Observed=v,Observed_Lower=max(0,mid-half),Observed_Upper=min(1,mid+half))
  }))
}

pa17_save_model <- function(fit,prep,cfg,model_dir,meta) {
  m<-fit$model;native<-NULL;info<-NULL;details<-NULL
  if(m=="XGBoost") {
    native<-paste0(m,".json");xgboost::xgb.save(fit$object,file.path(model_dir,native));fit$object<-NULL
  } else if(m=="LightGBM") {
    native<-paste0(m,".txt");lightgbm::lgb.save(fit$object,file.path(model_dir,native));fit$object<-NULL
  } else if(m%in%PA17_PYTHON_MODELS) {
    if(m=="TabPFN") {
      info<-reticulate::py$pa17_py_weight_info(fit$object);actual<-jsonlite::fromJSON(info)
      if(!identical(actual$model_version,"V2")||!identical(actual$package_version,"9.1.0")||
         !identical(actual$sha256,meta$tabpfn_weight_sha256))stop("TabPFN V2软件包版本或权重与预检不一致。")
    }
    if(m%in%c("TabM","GaussianProcess","CatBoost"))details<-reticulate::py$pa17_py_model_info(m,fit$object)
    native<-paste0(m,if(m=="TabPFN")".tabpfn_fit"else if(m=="TabM")".pt"else if(m=="CatBoost")".cbm"else".joblib")
    reticulate::py$pa17_py_save(m,fit$object,file.path(model_dir,native));fit$object<-NULL
  }
  bundle<-list(fit=fit,prep=prep,native_file=native,metadata=meta,weight_info=info,runtime_details=details)
  pa17_save_rds(bundle,file.path(model_dir,paste0(m,"_bundle.rds")))
  invisible(bundle)
}

pa17_save_plot <- function(p,path,width=14,height=6.5) {
  ggplot2::ggsave(paste0(path,".pdf"),plot=p,width=width,height=height,device="pdf")
  ggplot2::ggsave(paste0(path,".png"),plot=p,width=width,height=height,dpi=300,bg="white")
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

pa17_style_featureselection <- function(selection, dir) {
  # Rebuild cached ggplots from original numeric results; never rerun a selector.
  before <- serialize(list(sets=selection$stage1_sets,intersection=selection$intersection,
    LASSO=selection$LASSO$nonzero_min,ENet=selection$ElasticNet$nonzero_min,
    folds=selection$fold_design),NULL)
  cfg <- utils::modifyList(pau_default_config(),selection$config,keep.null=TRUE)
  pau_require(cfg)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  dir <- normalizePath(dir,mustWork=TRUE)
  old <- selection$output_dir
  if(is.character(old)&&length(old)==1L&&!is.na(old)&&dir.exists(old)&&
     !identical(normalizePath(old,mustWork=TRUE),dir)) {
    reports <- list.files(old,pattern="\\.(csv|txt|pdf|png|docx|html)$",
      full.names=TRUE,ignore.case=TRUE)
    reports <- reports[!file.info(reports)$isdir]
    reports <- reports[!file.exists(file.path(dir,basename(reports)))]
    if(length(reports)&&!all(file.copy(reports,dir,overwrite=FALSE,copy.mode=FALSE,copy.date=TRUE)))
      stop("部分原FeatureSelection报告无法复制到新目录，请检查路径和权限。")
  }
  selection$Boruta$plot <- pafs_boruta_plot(selection$Boruta)
  uni <- selection$Univariable$table
  selection$Univariable$plots$all <- pau_univ_forest(uni,
    "Univariable Logistic Regression - OR per 1 SD (95% CI)")
  selection$Univariable$plots$selected <- pau_univ_forest(uni[uni$Selected,,drop=FALSE],
    "Univariable Logistic Regression - P < 0.05 Variables")
  selection$Univariable$plot <- selection$Univariable$plots$all
  selection$plots$venn <- pau_venn(selection$stage1_sets,NULL,cfg,
    "Figure05_FourMethod_Venn","Boruta + GA + Univariable Logistic + RFECV")
  selection$output_dir <- dir
  if(is.list(selection$run_context))selection$run_context$output_dir <- dir
  h <- as.data.frame(selection$Boruta$fit$ImpHistory)
  dec <- setNames(as.character(selection$Boruta$table$Decision),selection$Boruta$table$Feature)
  needed <- c(PAU_CANDIDATES,"shadowMax","shadowMean","shadowMin")
  history <- do.call(rbind,lapply(needed,function(v)data.frame(Run=seq_len(nrow(h)),
    Feature=v,Importance=h[[v]],Decision=if(v%in%PAU_CANDIDATES)unname(dec[v])else"Shadow")))
  pau_csv(history,"Boruta_Importance_History.csv",dir)
  if(!is.null(selection$stage1_table))pau_csv(selection$stage1_table,"Stage1_Membership_All29.csv",dir)
  pau_export_set(PAU_CANDIDATES,"Candidate_Variables_29.csv",dir)
  for(nm in c("LASSO","ElasticNet")) {
    fit <- selection[[nm]]
    if(!is.null(fit$cv))pau_csv(fit$cv,paste0(nm,"_CV_Path.csv"),dir)
    if(!is.null(fit$coef))pau_csv(fit$coef,paste0(nm,"_Selected_Coefficients.csv"),dir)
    if(!is.null(fit$nonzero_min))pau_csv(fit$nonzero_min,paste0(nm,"_LambdaMin_Nonzero_Coefficients.csv"),dir)
    if(!is.null(fit$nonzero_1se))pau_csv(fit$nonzero_1se,paste0(nm,"_Lambda1SE_Nonzero_Coefficients.csv"),dir)
  }
  if(!is.null(selection$GA$trace))pau_csv(selection$GA$trace,"GA_Fitness_Convergence.csv",dir)
  if(!is.null(selection$GA$evaluations))pau_csv(selection$GA$evaluations,"GA_Evaluated_Subsets.csv",dir)
  after <- serialize(list(sets=selection$stage1_sets,intersection=selection$intersection,
    LASSO=selection$LASSO$nonzero_min,ENet=selection$ElasticNet$nonzero_min,
    folds=selection$fold_design),NULL)
  if(!identical(before,after))stop("重绘意外改变筛选数值，停止保存。")
  selection$style_source <- "PA29_FeatureSelection_配色调整_Complete_1018.R"
  selection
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


pa17_youden <- function(y,p,model) {
  p <- pa17_prob(p,length(y));roc <- pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)
  d <- as.data.frame(pROC::coords(roc,x="all",ret=c("threshold","sensitivity","specificity"),transpose=FALSE))
  d$J <- d$sensitivity+d$specificity-1
  global_max <- max(d$J,na.rm=TRUE)
  best <- d[is.finite(d$threshold)&d$threshold>0&d$threshold<1&
    is.finite(d$J)&d$J>=global_max-1e-10,,drop=FALSE]
  fallback <- !nrow(best)
  if(fallback)t <- .5 else {
    best <- best[order(abs(best$threshold-.5),-best$threshold),,drop=FALSE]
    t <- best$threshold[1]
  }
  cls <- pa17_classification(y,p,t)
  data.frame(Model=model,Youden_Threshold=t,ROC_Max_Youden_J=global_max,
    Selected_Threshold_J=unname(cls["Sensitivity"]+cls["Specificity"]-1),
    TrainingCV_Sensitivity=unname(cls["Sensitivity"]),TrainingCV_Specificity=unname(cls["Specificity"]),
    N_Training=length(y),PositiveClass="Result=1 (Yes)",Threshold_Source="Training selected-parameter repeated-CV mean probabilities",
    Tie_Rule="Closest to 0.5; then larger threshold",Fallback_0p5=fallback,
    Status=if(fallback)"No finite interior ROC-optimal cutoff; use 0.5 fallback"else"Training-CV Youden cutoff locked",
    Classification_Rule="Probability >= threshold",stringsAsFactors=FALSE)
}

pa17_classification <- function(y,p,threshold=.5) {
  h <- as.integer(p>=threshold)
  tp <- sum(y==1L&h==1L);tn <- sum(y==0L&h==0L);fp <- sum(y==0L&h==1L);fn <- sum(y==1L&h==0L)
  ratio <- function(a,b)if(b>0)a/b else NA_real_
  c(Accuracy=(tp+tn)/length(y),Sensitivity=ratio(tp,tp+fn),Specificity=ratio(tn,tn+fp),
    PPV=ratio(tp,tp+fp),NPV=ratio(tn,tn+fn),F1_Score=ratio(2*tp,2*tp+fp+fn),TP=tp,TN=tn,FP=fp,FN=fn)
}

pa17_auc_fast <- function(y,p) {
  n1 <- sum(y==1L);n0 <- sum(y==0L)
  if(!n1||!n0)return(NA_real_)
  (sum(rank(p,ties.method="average")[y==1L])-n1*(n1+1)/2)/(n1*n0)
}

pa17_net_benefit <- function(y,p,decision_threshold,utility_threshold=decision_threshold) {
  if(length(utility_threshold)!=1L||!is.finite(utility_threshold)||utility_threshold<=0||utility_threshold>=1)
    return(NA_real_)
  h <- p>=decision_threshold
  (sum(y==1L&h)-sum(y==0L&h)*utility_threshold/(1-utility_threshold))/length(y)
}


pa17_score_point <- function(y,p,t) {
  auc <- pa17_auc_fast(y,p);cls <- pa17_classification(y,p,t)
  bs <- mean((y-p)^2)
  c(AUC=auc,cls,Brier=bs,One_Minus_Brier=1-bs,
    NetBenefit=pa17_net_benefit(y,p,t),ABscore=.5*auc+.5*(1-bs))
}

pa17_active_sets <- function(pred) {
  sets <- PA17_SET_ORDER[PA17_SET_ORDER%in%as.character(pred$Set)]
  if(!length(sets))stop("未找到任何有效评价队列。")
  sets
}

pa17_set_title <- function(ss,n=NULL) {
  title <- switch(as.character(ss),Training="Training repeated-CV (development)",
    Validation="Held-out validation",Prospective="Prospective validation",as.character(ss))
  if(!is.null(n))title <- paste0(title," (n=",n,")")
  title
}

pa17_evaluate <- function(pred,thresholds,cfg,null_p=NULL) {
  out <- list();j <- 0L;sets <- pa17_active_sets(pred)
  fields <- c("AUC","Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score",
    "Brier","One_Minus_Brier","NetBenefit","ABscore")
  for(ss in sets) {
    one <- pred[pred$Set==ss,,drop=FALSE];ids <- sort(unique(one$SourceRow))
    aligned <- lapply(cfg$models,function(m) {
      d <- one[one$Model==m,,drop=FALSE]
      if(nrow(d)!=length(ids)||anyDuplicated(d$SourceRow))stop(ss,"/",m,"患者缺失或重复。")
      d <- d[match(ids,d$SourceRow),,drop=FALSE]
      if(anyNA(d$SourceRow))stop("评价数据患者顺序无法对齐。")
      d
    });names(aligned) <- cfg$models;y <- aligned[[1]]$Actual
    if(anyNA(y)||any(!y%in%c(0L,1L))||length(unique(y))!=2L)stop("评价结局须为完整0/1且两类均存在。")
    stopifnot(all(vapply(aligned,function(d)identical(d$Actual,y),logical(1))))
    # 同一队列18模型及两个阈值共享患者Bootstrap索引，不重拟合/不重选阈值。
    bi <- pau_seed(cfg$bootstrap_seed+match(ss,PA17_SET_ORDER),
      replicate(cfg$bootstrap_B,sample.int(length(y),replace=TRUE)))
    for(m in cfg$models) {
      p <- pa17_prob(aligned[[m]]$Probability,length(y))
      t <- thresholds$Youden_Threshold[match(m,thresholds$Model)]
      if(length(t)!=1L||!is.finite(t)||t<=0||t>=1)stop(m,"缺少有效的训练Youden阈值。")
      rc <- pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)
      aci <- as.numeric(pROC::ci.auc(rc,method="delong"));cal <- pa17_calibration_point(y,p)
      for(rule in c("Youden","0.5")) {
        th <- if(rule=="Youden")t else .5
        point <- pa17_score_point(y,p,th)
        boot <- vapply(seq_len(cfg$bootstrap_B),function(b) {
          ii <- bi[,b];pa17_score_point(y[ii],p[ii],th)[fields]
        },numeric(length(fields)))
        ci <- list()
        for(k in seq_along(fields)) {
          v <- boot[k,is.finite(boot[k,])]
          interval <- if(length(v))unname(quantile(v,c(.025,.975)))else c(NA_real_,NA_real_)
          ci[[paste0(fields[k],"_Lower")]] <- interval[1]
          ci[[paste0(fields[k],"_Upper")]] <- interval[2]
          ci[[paste0(fields[k],"_BootValid")]] <- length(v)
        }
        j <- j+1L
        row <- cbind(data.frame(Set=ss,Model=m,N=length(y),Events=sum(y),ThresholdRule=rule,
          Threshold=th),as.data.frame(as.list(point)),as.data.frame(ci),
          data.frame(AUC_low=aci[1],AUC_high=aci[3],CITL=unname(cal["CITL"]),CalSlope=unname(cal["CalSlope"])))
        out[[j]] <- row
      }
    }
  }
  z <- do.call(rbind,out);rownames(z) <- NULL
  for(ss in sets)for(m in cfg$models) {
    d <- z[z$Set==ss&z$Model==m,,drop=FALSE]
    stopifnot(nrow(d)==2L)
    for(k in c("AUC","Brier","One_Minus_Brier","ABscore","ABscore_Lower","ABscore_Upper"))
      if(!isTRUE(all.equal(d[[k]][1],d[[k]][2],tolerance=1e-14)))stop(k,"不应随分类阈值变化。")
    stopifnot(abs(d$ABscore[1]-.5*(d$AUC[1]+1-d$Brier[1]))<1e-12)
  }
  z
}

pa17_ab_scores <- function(metrics,cfg) {
  out <- list();expected <- c(Training=196L,Validation=84L,Prospective=58L)
  for(ss in PA17_SET_ORDER) {
    d <- metrics[metrics$Set==ss&metrics$ThresholdRule=="Youden",,drop=FALSE]
    if(nrow(d)!=length(cfg$models)||anyDuplicated(d$Model)||!setequal(d$Model,cfg$models))
      stop(ss,"的ABscore比较需要全部18模型；须完整提供196训练CV、84验证和58前瞻性指标。")
    d <- d[match(cfg$models,d$Model),,drop=FALSE]
    if(anyNA(d$N)||any(d$N!=expected[ss])||any(!is.finite(d$ABscore)))
      stop(ss,"的样本数或ABscore无效；训练按196名患者计数，不按3920条CV预测计数。")
    d$w1_AUROC <- .5;d$w2_One_Minus_Brier <- .5
    d$Weighted_AUROC <- .5*d$AUC;d$Weighted_One_Minus_Brier <- .5*(1-d$Brier)
    d$ABscore <- d$Weighted_AUROC+d$Weighted_One_Minus_Brier
    d$ABscore_Rank <- rank(-d$ABscore,ties.method="min")
    d$Prediction_Source <- if(ss=="Training")"Patient mean of 20 out-of-fold probabilities" else "Frozen model; training-fitted preprocessing"
    d$Evaluation_Role <- switch(ss,Training="Development repeated-CV estimate; selection/tuning not nested",
      Validation="Held-out algorithm comparison by ABscore",Prospective="Prospective frozen-model evaluation")
    d$F1_at_0p5 <- vapply(d$Model,function(m) {
      a <- metrics[metrics$Set==ss&metrics$ThresholdRule=="0.5"&metrics$Model==m,,drop=FALSE]
      if(nrow(a)!=1L||abs(a$ABscore-d$ABscore[d$Model==m])>1e-12)
        stop("ABscore阈值不变性核对失败。")
      a$F1_Score
    },numeric(1))
    d$Primary_Model_Prespecified <- nzchar(cfg$primary_model)&d$Model==cfg$primary_model
    d <- d[order(-d$ABscore,-d$AUC,match(d$Model,cfg$models)),,drop=FALSE]
    rownames(d) <- NULL;out[[ss]] <- d
  }
  z <- do.call(rbind,out);rownames(z) <- NULL;z
}


pa17_netbenefit_compare <- function(pred,thresholds,cfg,metrics=NULL) {
  out <- list();j <- 0L
  for(ss in pa17_active_sets(pred))for(m in cfg$models) {
    d <- pred[pred$Set==ss&pred$Model==m,,drop=FALSE];y <- d$Actual;p <- d$Probability
    t <- thresholds$Youden_Threshold[match(m,thresholds$Model)]
    a <- pa17_classification(y,p,t);b <- pa17_classification(y,p,.5)
    n <- length(y);nb_y <- pa17_net_benefit(y,p,t);nb_5 <- pa17_net_benefit(y,p,.5)
    common <- pa17_net_benefit(y,p,t,utility_threshold=.5)
    get_ci <- function(rule,side) {
      if(is.null(metrics))return(NA_real_)
      z <- metrics[metrics$Set==ss&metrics$Model==m&metrics$ThresholdRule==rule,,drop=FALSE]
      if(nrow(z)!=1L)return(NA_real_)
      z[[paste0("NetBenefit_",side)]]
    }
    j <- j+1L
    out[[j]] <- data.frame(Set=ss,Model=m,N=n,Youden_Threshold=t,
      Youden_CostWeight=t/(1-t),Weight_at_0p5=1,
      TP_Youden=unname(a["TP"]),TN_Youden=unname(a["TN"]),FP_Youden=unname(a["FP"]),FN_Youden=unname(a["FN"]),
      TP_0p5=unname(b["TP"]),TN_0p5=unname(b["TN"]),FP_0p5=unname(b["FP"]),FN_0p5=unname(b["FN"]),
      NB_at_Youden=nb_y,NB_at_Youden_Lower=get_ci("Youden","Lower"),NB_at_Youden_Upper=get_ci("Youden","Upper"),
      NB_at_0p5=nb_5,NB_at_0p5_Lower=get_ci("0.5","Lower"),NB_at_0p5_Upper=get_ci("0.5","Upper"),
      Delta_NB_DifferentWeights=nb_y-nb_5,
      TreatAll_at_Youden=mean(y)-(1-mean(y))*t/(1-t),TreatAll_at_0p5=2*mean(y)-1,TreatNone=0,
      NB_YoudenDecisions_CommonWeight0p5=common,NB_0p5Decisions_CommonWeight0p5=nb_5,
      Delta_NB_CommonWeight0p5=common-nb_5,
      Note="Exploratory hypothetical action. Threshold-specific NB changes utility weights; not evidence for surgery vs medication or AVS omission.",
      stringsAsFactors=FALSE)
  }
  z <- do.call(rbind,out);rownames(z) <- NULL;z
}

pa17_dca <- function(pred,thresholds,cfg) {
  do.call(rbind,lapply(split(pred,list(pred$Set,pred$Model),drop=TRUE),function(d) {
    t <- thresholds$Youden_Threshold[match(d$Model[1],thresholds$Model)]
    grid <- sort(unique(c(seq(.01,.99,by=.01),.5,t)));y <- d$Actual;p <- d$Probability
    data.frame(Set=d$Set[1],Model=d$Model[1],Threshold=grid,
      NetBenefit=vapply(grid,function(th)pa17_net_benefit(y,p,th),numeric(1)),
      TreatAll=mean(y)-(1-mean(y))*grid/(1-grid),TreatNone=0,
      AtYouden=abs(grid-t)<1e-12,At0p5=abs(grid-.5)<1e-12)
  }))
}


pa17_rank_plot <- function(d,score="ABscore",title="Model Performance Comparison",cfg) {
  if(length(unique(d$Set))!=1L)stop("一张ABscore排名图只能使用一个队列。")
  d <- d[order(-d[[score]],-d$AUC,match(d$Model,cfg$models)),,drop=FALSE]
  d$Score <- d[[score]];d$Y <- nrow(d)-seq_len(nrow(d))+1L
  xr <- range(d$Score,finite=TRUE);span <- max(diff(xr),.03)
  left <- xr[1]-.04*span;right <- xr[2]+.20*span
  breaks <- pretty(xr,n=3);breaks <- breaks[breaks>=xr[1]&breaks<=xr[2]]
  if(!length(breaks))breaks <- mean(xr)
  best <- d[1,,drop=FALSE]
  ggplot2::ggplot(d,ggplot2::aes(Score,Y))+
    ggplot2::geom_point(ggplot2::aes(size=Score,color=Score),alpha=.9)+
    ggplot2::geom_text(data=d[-1,,drop=FALSE],ggplot2::aes(label=sprintf("%.3f",Score)),hjust=-.4,size=3.6)+
    ggplot2::geom_text(data=best,ggplot2::aes(label=sprintf("%.3f",Score)),hjust=-.4,size=4,color="#EF273E")+
    ggplot2::annotate("rect",xmin=left-.02*span,xmax=right,ymin=best$Y-.4,ymax=best$Y+.4,
      fill=NA,color="#EF273E",linetype="dashed",linewidth=.7)+
    ggplot2::scale_size_continuous(name=score,range=c(2.4,6),breaks=breaks)+
    ggplot2::scale_color_gradient(name=score,low="#B7D3E9",high="#4A3C85",breaks=breaks,guide="legend")+
    ggplot2::scale_y_continuous(breaks=d$Y,labels=d$Model,expand=ggplot2::expansion(add=.6))+
    ggplot2::coord_cartesian(xlim=c(left,right),clip="off")+
    ggplot2::labs(title=title,x=score,y="Model Name",
      subtitle=paste0(pa17_set_title(d$Set[1],d$N[1]),"; ABscore = [AUROC + (1 - Brier)] / 2"),
      caption="w1 = w2 = 0.5. Higher is better. Ranking is descriptive; ABscore is independent of the classification cutoff.")+
    ggplot2::theme_minimal(base_size=12)+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),
      plot.title=ggplot2::element_text(face="bold",hjust=.5),plot.subtitle=ggplot2::element_text(size=8,hjust=.5),
      plot.caption=ggplot2::element_text(size=8),plot.margin=ggplot2::margin(12,24,12,10))
}

pa17_figures <- function(pred,metrics,ab,nb,bins,dca,thresholds,cfg) {
  dir <- file.path(cfg$output_dir,"figures");dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  cols <- PA17_COLORS[cfg$models];sets <- pa17_active_sets(pred);plots <- list()
  theme <- ggplot2::theme_minimal(base_size=11)+ggplot2::theme(plot.title=ggplot2::element_text(face="bold",hjust=.5),
    legend.position="bottom",panel.grid.minor=ggplot2::element_blank())
  draw_roc <- function(selected_sets) {
    par(mfrow=c(1,length(selected_sets)),mar=c(4.5,4.5,3.5,1))
    for(ss in selected_sets) {
      one <- pred[pred$Set==ss,,drop=FALSE]
      curves <- lapply(cfg$models,function(m) {
        d <- one[one$Model==m,,drop=FALSE]
        pROC::roc(d$Actual,d$Probability,levels=c(0,1),direction="<",quiet=TRUE)
      });names(curves) <- cfg$models
      plot(curves[[1]],legacy.axes=TRUE,col=cols[1],lwd=2,xlab="1 - Specificity",ylab="Sensitivity",
        main=pa17_set_title(ss,length(unique(one$SourceRow))))
      for(m in cfg$models[-1])lines(curves[[m]],col=cols[m],lwd=2)
      labels <- vapply(cfg$models,function(m) {
        ci <- as.numeric(pROC::ci.auc(curves[[m]],method="delong"))
        sprintf("%s: %.3f [%.3f-%.3f]",m,ci[2],ci[1],ci[3])
      },"")
      legend("bottomright",legend=labels,col=cols,lwd=2,bty="n",cex=.58,y.intersp=.9)
    }
  }
  save_roc <- function(selected_sets,stem,width=14,height=7) {
    pdf(file.path(dir,paste0(stem,".pdf")),width=width,height=height)
    tryCatch(draw_roc(selected_sets),finally=dev.off())
    png(file.path(dir,paste0(stem,".png")),width=width,height=height,units="in",res=300)
    tryCatch(draw_roc(selected_sets),finally=dev.off())
  }
  if(all(c("Training","Validation")%in%sets))
    save_roc(c("Training","Validation"),"Figure01_ROC_TrainingCV_Validation_18Models")
  for(ss in sets)save_roc(ss,paste0("Figure01_ROC_",ss,"_18Models"),9,8)
  for(rule in c("Youden","0.5")) {
    met <- metrics[metrics$ThresholdRule==rule,,drop=FALSE]
    keys <- c("Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score")
    long <- do.call(rbind,lapply(keys,function(k)data.frame(Set=met$Set,Model=met$Model,Metric=k,Value=met[[k]])))
    long$Metric <- factor(long$Metric,keys);long$Model <- factor(long$Model,cfg$models)
    long$Set <- factor(long$Set,sets)
    performance_plot <- function(d)ggplot2::ggplot(d,ggplot2::aes(Metric,Value,color=Model,group=Model))+
      ggplot2::geom_line(linewidth=.7)+ggplot2::geom_point(size=1.6)+ggplot2::facet_wrap(~Set,nrow=1)+
      ggplot2::scale_color_manual(values=cols)+ggplot2::coord_cartesian(ylim=c(0,1))+
      ggplot2::labs(title=paste("Model performance at",if(rule=="Youden")"locked training-CV Youden thresholds"else"threshold 0.5"),
        x=NULL,y="Performance",color=NULL)+theme+ggplot2::guides(color=ggplot2::guide_legend(nrow=3,byrow=TRUE))
    stem <- paste0("Figure02_Performance_",gsub("\\.","p",rule))
    pa17_save_plot(performance_plot(long),file.path(dir,paste0(stem,"_AllCohorts_18Models")),7*length(sets),7)
    for(ss in sets)pa17_save_plot(performance_plot(long[long$Set==ss,,drop=FALSE]),
      file.path(dir,paste0(stem,"_",ss,"_18Models")),10,7)
  }
  met <- metrics[metrics$ThresholdRule=="Youden",,drop=FALSE]
  met <- met[order(match(met$Set,sets),match(met$Model,cfg$models)),,drop=FALSE]
  bins$Model <- factor(bins$Model,cfg$models);bins$Set <- factor(bins$Set,sets)
  lab <- met;lab$Y <- rep(seq(.5,.04,length.out=length(cfg$models)),length(sets))
  lab$Set <- factor(lab$Set,sets)
  lab$Label <- sprintf("%s: B=%.3f [%.3f-%.3f]",lab$Model,lab$Brier,lab$Brier_Lower,lab$Brier_Upper)
  box <- data.frame(Set=factor(sets,sets),xmin=.48,xmax=.998,ymin=.015,ymax=.55)
  calibration_plot <- function(selected_sets) {
    bb <- bins[bins$Set%in%selected_sets,,drop=FALSE];ll <- lab[lab$Set%in%selected_sets,,drop=FALSE]
    bx <- box[box$Set%in%selected_sets,,drop=FALSE]
    ggplot2::ggplot()+ggplot2::geom_abline(intercept=0,slope=1,linetype="dashed",color="grey50")+
      ggplot2::geom_line(data=bb,ggplot2::aes(MeanPredicted,Observed,color=Model,group=Model),linewidth=.65)+
      ggplot2::geom_point(data=bb,ggplot2::aes(MeanPredicted,Observed,color=Model),size=1.5)+
      ggplot2::geom_rect(data=bx,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),fill="white",color="grey75",alpha=.95)+
      ggplot2::geom_segment(data=ll,ggplot2::aes(x=.50,xend=.53,y=Y,yend=Y,color=Model))+
      ggplot2::geom_text(data=ll,ggplot2::aes(x=.54,y=Y,label=Label),hjust=0,size=2.2)+
      ggplot2::facet_wrap(~Set,nrow=1)+ggplot2::scale_color_manual(values=cols)+ggplot2::coord_equal(xlim=c(0,1),ylim=c(0,1))+
      ggplot2::labs(title="Calibration of frozen original probabilities",x="Predicted probability",y="Observed success proportion")+
      theme+ggplot2::theme(legend.position="none")
  }
  pa17_save_plot(calibration_plot(sets),file.path(dir,"Figure03_Calibration_WithBrier_AllCohorts_18Models"),7*length(sets),8)
  for(ss in sets)pa17_save_plot(calibration_plot(ss),file.path(dir,paste0("Figure03_Calibration_WithBrier_",ss,"_18Models")),9,8)
  dca$Set <- factor(dca$Set,sets)
  dca_plot <- function(selected_sets) {
    dd <- dca[dca$Set%in%selected_sets,,drop=FALSE]
    bench <- unique(dd[,c("Set","Threshold","TreatAll")])
    markers <- rbind(transform(dd[dd$AtYouden,,drop=FALSE],Rule="Youden"),transform(dd[dd$At0p5,,drop=FALSE],Rule="0.5"))
    ggplot2::ggplot(dd,ggplot2::aes(Threshold,NetBenefit,color=Model,group=Model))+
      ggplot2::geom_line(linewidth=.65)+ggplot2::geom_line(data=bench,ggplot2::aes(Threshold,TreatAll),inherit.aes=FALSE,
        color="grey45",linetype="dashed")+ggplot2::geom_hline(yintercept=0,linetype="dotted",color="grey40")+
      ggplot2::geom_point(data=markers,ggplot2::aes(shape=Rule),size=2)+ggplot2::facet_wrap(~Set,nrow=1)+
      ggplot2::scale_color_manual(values=cols)+ggplot2::scale_shape_manual(values=c(Youden=17,`0.5`=16))+
      ggplot2::coord_cartesian(xlim=c(.01,.99),ylim=c(-.1,.55))+
      ggplot2::labs(title="Exploratory DCA: Youden and 0.5 markers",x="Probability threshold",y="Net benefit",
        caption="Hypothetical event-positive action. This analysis does not establish benefit from surgery or omission of AVS.")+theme+
      ggplot2::guides(color=ggplot2::guide_legend(nrow=3,byrow=TRUE))
  }
  pa17_save_plot(dca_plot(sets),file.path(dir,"Figure04_DCA_Youden_0p5_AllCohorts_18Models"),7*length(sets),7)
  for(ss in sets)pa17_save_plot(dca_plot(ss),file.path(dir,paste0("Figure04_DCA_Youden_0p5_",ss,"_18Models")),10,7)
  for(ss in PA17_SET_ORDER) {
    aa <- ab[ab$Set==ss,,drop=FALSE];if(!nrow(aa))next
    rank_plot <- pa17_rank_plot(aa,"ABscore","Model Performance Comparison",cfg)
    pa17_save_plot(rank_plot,file.path(dir,paste0("Figure08_",ss,"_Model_Performance_Comparison_ABscore")),10,9)
    score_keys <- c("AUC","Brier","One_Minus_Brier","F1_Score","ABscore")
    component <- do.call(rbind,lapply(score_keys,function(k)data.frame(Model=aa$Model,Metric=k,Value=aa[[k]])))
    component$Model <- factor(component$Model,levels=rev(aa$Model));component$Metric <- factor(component$Metric,score_keys)
    component_plot <- ggplot2::ggplot(component,ggplot2::aes(Value,Model))+
      ggplot2::geom_point(color="#4A3C85",size=2.4)+
      ggplot2::geom_text(ggplot2::aes(label=sprintf("%.3f",Value)),hjust=-.15,size=2.4)+
      ggplot2::facet_wrap(~Metric,ncol=3,scales="free_x",labeller=ggplot2::as_labeller(c(
        AUC="AUROC",Brier="Brier",One_Minus_Brier="1 - Brier",F1_Score="F1 (Youden)",ABscore="ABscore")))+
      ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.08,.40)))+
      ggplot2::labs(title=paste0(pa17_set_title(ss,aa$N[1]),": individual metrics and ABscore"),x="Value",y=NULL,
        subtitle="ABscore = 0.5*AUROC + 0.5*(1-Brier). F1 uses locked Youden cutoffs and is reported separately.",
        caption="Brier: lower is better; other panels: higher is better. Panel scales differ.")+theme+
      ggplot2::theme(axis.text.y=ggplot2::element_text(size=8),strip.text=ggplot2::element_text(face="bold"))
    pa17_save_plot(component_plot,file.path(dir,paste0("Figure09_",ss,"_SingleMetrics_And_ABscore")),15,11)
    nbd <- nb[nb$Set==ss,,drop=FALSE];nbd <- nbd[match(aa$Model,nbd$Model),,drop=FALSE]
    nbl <- rbind(data.frame(Model=nbd$Model,Rule="Youden",NB=nbd$NB_at_Youden),
      data.frame(Model=nbd$Model,Rule="0.5",NB=nbd$NB_at_0p5))
    nbl$Model <- factor(nbl$Model,levels=aa$Model)
    nb_plot <- function(z)ggplot2::ggplot(z,ggplot2::aes(Model,NB,fill=Rule))+
      ggplot2::geom_col(position="dodge",width=.72)+ggplot2::geom_hline(yintercept=0,color="grey35")+
      ggplot2::scale_fill_manual(values=c(Youden="#B51629",`0.5`="#2166AC"))+theme+
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=40,hjust=1))
    p <- nb_plot(nbl)+ggplot2::labs(title=paste0(pa17_set_title(ss,aa$N[1]),": Youden versus 0.5 net benefit"),
      x=NULL,y="Threshold-specific net benefit",
      caption="Thresholds imply different utility weights. Differences are descriptive; the clinical action remains hypothetical.")
    pa17_save_plot(p,file.path(dir,paste0("Figure10A_",ss,"_NB_Youden_vs_0p5")),14,6.5)
    nbl$NB[nbl$Rule=="Youden"] <- nbd$NB_YoudenDecisions_CommonWeight0p5
    pc <- nb_plot(nbl)+ggplot2::labs(title=paste0(pa17_set_title(ss,aa$N[1]),": decision rules at a common utility weight"),
      y="Net benefit at common utility threshold 0.5",caption="Both decision rules use FP weight=1; supplementary hypothetical utility comparison.")
    pa17_save_plot(pc,file.path(dir,paste0("Figure10B_",ss,"_NB_CommonWeight0p5")),14,6.5)
    plots[[ss]] <- list(ABscore=rank_plot,components=component_plot,netbenefit=p,netbenefit_common_weight=pc)
  }
  invisible(plots)
}

pa17_tables <- function(metrics,ab,nb,chosen,thresholds,top7,cfg) {
  fci <- function(a,l,u)sprintf("%.3f (%.3f, %.3f)",a,l,u)
  specs <- list();sets <- PA17_SET_ORDER[PA17_SET_ORDER%in%metrics$Set]
  spec <- function(data,title,note,widths)list(data=data,title=title,note=note,widths=widths)
  specs$Final_Top7 <- spec(top7[,c("Rank","RawVariable","Variable","Coefficient","AbsCoefficient")],
    "Final LASSO lambda.min Top 7 predictors","Ranked by absolute standardized coefficient; excludes intercept. Selected on 196 training patients.",c(.4,2,2,1,1))
  td <- thresholds[,c("Model","Youden_Threshold","ROC_Max_Youden_J","TrainingCV_Sensitivity","TrainingCV_Specificity","Fallback_0p5")]
  td[,2:5] <- lapply(td[,2:5],function(x)sprintf("%.6f",x))
  specs$Youden_Thresholds <- spec(td,"Model-specific Youden cutoffs from training CV",
    "Unrounded training repeated-CV mean probabilities determine cutoffs. The same cutoffs are locked for both validation cohorts; probability >= cutoff defines Yes.",c(1.1,1.1,.9,1.3,1.3,1))
  for(ss in sets)for(rule in c("Youden","0.5")) {
    d <- metrics[metrics$Set==ss&metrics$ThresholdRule==rule,,drop=FALSE];d <- d[match(cfg$models,d$Model),,drop=FALSE]
    out <- data.frame(Model=d$Model,Threshold=sprintf("%.6f",d$Threshold),
      Accuracy=fci(d$Accuracy,d$Accuracy_Lower,d$Accuracy_Upper),AUROC=fci(d$AUC,d$AUC_low,d$AUC_high),
      TP=d$TP,TN=d$TN,FP=d$FP,FN=d$FN,
      Sensitivity=fci(d$Sensitivity,d$Sensitivity_Lower,d$Sensitivity_Upper),
      Specificity=fci(d$Specificity,d$Specificity_Lower,d$Specificity_Upper),
      PPV=fci(d$PPV,d$PPV_Lower,d$PPV_Upper),NPV=fci(d$NPV,d$NPV_Lower,d$NPV_Upper),
      F1=fci(d$F1_Score,d$F1_Score_Lower,d$F1_Score_Upper),Brier=fci(d$Brier,d$Brier_Lower,d$Brier_Upper),check.names=FALSE)
    specs[[paste0("Performance_",ss,"_",gsub("\\.","p",rule))]] <- spec(out,
      paste("Model performance:",pa17_set_title(ss,d$N[1]),"at",rule),
      paste0("AUROC CI: conditional DeLong. Other CIs: ",cfg$bootstrap_B," patient bootstraps with saved probabilities and locked thresholds; no refitting. Training CV is development output."),
      c(1.1,.85,1.7,1.7,.35,.35,.35,.35,1.7,1.7,1.7,1.7,1.7,1.7))
  }
  for(ss in PA17_SET_ORDER) {
    aa <- ab[ab$Set==ss,,drop=FALSE];if(!nrow(aa))next
    out <- data.frame(Model=aa$Model,N=aa$N,Youden=sprintf("%.6f",aa$Threshold),
      AUROC=fci(aa$AUC,aa$AUC_low,aa$AUC_high),Brier=fci(aa$Brier,aa$Brier_Lower,aa$Brier_Upper),
      `1-Brier`=fci(aa$One_Minus_Brier,aa$One_Minus_Brier_Lower,aa$One_Minus_Brier_Upper),
      F1_Youden=fci(aa$F1_Score,aa$F1_Score_Lower,aa$F1_Score_Upper),F1_0p5=sprintf("%.3f",aa$F1_at_0p5),
      ABscore=fci(aa$ABscore,aa$ABscore_Lower,aa$ABscore_Upper),Rank=aa$ABscore_Rank,check.names=FALSE)
    specs[[paste0(ss,"_SingleMetrics_ABscore")]] <- spec(out,paste0(pa17_set_title(ss,aa$N[1]),": single metrics and ABscore"),
      paste0("ABscore=0.5*AUROC+0.5*(1-Brier). F1 is separate; the same training-derived Youden cutoff is used in all three cohorts. Cohort rankings are not averaged.",
        if(ss=="Training")" Training: 196 patient means of 20 out-of-fold predictions; selection/tuning are not nested, so this is a potentially optimistic development estimate."else""),
      c(1.1,.45,.85,1.7,1.7,1.7,1.7,.85,1.7,.5))
    d <- nb[nb$Set==ss,,drop=FALSE];d <- d[match(aa$Model,d$Model),,drop=FALSE]
    nd <- data.frame(Model=d$Model,Youden=sprintf("%.6f",d$Youden_Threshold),
      `Youden FP weight`=sprintf("%.4f",d$Youden_CostWeight),
      `NB at Youden`=fci(d$NB_at_Youden,d$NB_at_Youden_Lower,d$NB_at_Youden_Upper),
      `NB at 0.5`=fci(d$NB_at_0p5,d$NB_at_0p5_Lower,d$NB_at_0p5_Upper),
      `Delta, different weights`=sprintf("%.5f",d$Delta_NB_DifferentWeights),
      `Youden rule, common weight`=sprintf("%.5f",d$NB_YoudenDecisions_CommonWeight0p5),
      `Delta, common weight`=sprintf("%.5f",d$Delta_NB_CommonWeight0p5),check.names=FALSE)
    specs[[paste0(ss,"_NetBenefit")]] <- spec(nd,paste0(pa17_set_title(ss,d$N[1]),": Youden and 0.5 net benefit"),
      "NB=TP/n-FP/n*pt/(1-pt). Different-threshold columns use different utility weights; common-weight columns fix FP weight=1. Exploratory hypothetical action; not evidence for AVS omission or treatment effects.",
      c(1.2,1,1,1.6,1.6,1.4,1.6,1.4))
  }
  hp <- data.frame(Model=chosen$Model,Algorithm=unname(PA17_FULL_NAMES[chosen$Model]),
    Parameters=chosen$Selected_Params,Mean_CV_AUC=sprintf("%.4f",chosen$Mean_CV_AUC),
    Mean_CV_Brier=sprintf("%.4f",chosen$Mean_CV_Brier),check.names=FALSE)
  specs$Final_Hyperparameters <- spec(hp,"Final 18-model hyperparameters",
    "Shared stratified 5-fold x20 repeated CV; highest mean fold AUROC, ties by Brier then grid order. All 18 frozen models and preprocessing are reused in both validation cohorts. No nested CV.",c(1,2.2,5.5,1,1))
  dir <- file.path(cfg$output_dir,"tables");dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  tc <- pau_default_config();tc$table_width <- 17;tc$table_font_size <- 8
  for(nm in names(specs)) {
    sp <- specs[[nm]];pa17_csv(sp$data,file.path(dir,paste0(nm,".csv")))
    view <- pau_table_draw(sp,tc)
    pdf(file.path(dir,paste0(nm,".pdf")),width=view$width,height=view$height)
    tryCatch(view$draw(),finally=dev.off())
    png(file.path(dir,paste0(nm,".png")),width=view$width,height=view$height,units="in",res=300)
    tryCatch(view$draw(),finally=dev.off())
  }
  pau_tables_html(specs,file.path(dir,"All_18Models_ThreeLineTables.html"))
  if(cfg$export_docx) {
    doc <- officer::read_docx();doc <- officer::body_set_default_section(doc,officer::prop_section(
      page_size=officer::page_size(orient="landscape"),page_margins=officer::page_mar(top=.5,bottom=.5,left=.5,right=.5)))
    for(i in seq_along(specs)) {
      if(i>1L)doc <- officer::body_add_break(doc)
      sp <- specs[[i]];ft <- pau_three_line_flextable(sp,tc)
      ft <- flextable::width(ft,j=seq_len(ncol(sp$data)),width=10.5*sp$widths/sum(sp$widths))
      doc <- officer::body_add_par(doc,sp$title,style="heading 2");doc <- flextable::body_add_flextable(doc,ft)
      doc <- officer::body_add_par(doc,sp$note)
    }
    print(doc,target=file.path(dir,"All_18Models_ThreeLineTables.docx"))
  }
  invisible(specs)
}


# 仅使用已保存预测更新三组报告；本段不初始化Python，不拟合模型、不重选阈值。
pa17_report_prediction_audit <- function(pred,cv_raw,cfg) {
  required<-c("Set","Model","SourceRow","Actual","Probability","N_Repeat")
  if(!is.data.frame(pred)||!all(required%in%names(pred)))stop("三组预测表缺少必要列。")
  raw_required<-c("Model","SourceRow","Repeat","Actual","Probability")
  if(!is.data.frame(cv_raw)||!all(raw_required%in%names(cv_raw)))
    stop("缺少训练集20次折外原始预测，无法核对训练ABscore的数据来源。")
  expected<-c(Training=196L,Validation=84L,Prospective=58L)
  out<-list();j<-0L
  for(ss in PA17_SET_ORDER)for(m in cfg$models) {
    d<-pred[pred$Set==ss&pred$Model==m,,drop=FALSE]
    if(nrow(d)!=expected[ss]||anyNA(d$SourceRow)||anyDuplicated(d$SourceRow))
      stop(ss,"/",m,"的患者数或患者索引无效。")
    pa17_prob(d$Probability,nrow(d))
    delta<-NA_real_
    if(ss=="Training") {
      if(anyNA(d$N_Repeat)||any(d$N_Repeat!=20L))stop(m,"训练患者必须各有20次折外预测。")
      z<-cv_raw[cv_raw$Model==m,,drop=FALSE]
      if(nrow(z)!=196L*20L||anyNA(z[,c("SourceRow","Repeat","Actual")])||
         anyDuplicated(z[,c("SourceRow","Repeat")])||!setequal(z$SourceRow,d$SourceRow)||
         !setequal(z$Repeat,seq_len(20L))||any(table(z$SourceRow)!=20L))
        stop(m,"的原始CV记录须包含196名患者，每人每次重复恰有一个折外预测。")
      pa17_prob(z$Probability,nrow(z))
      if(any(z$Actual!=d$Actual[match(z$SourceRow,d$SourceRow)]))stop(m,"原始CV与患者均值预测的结局不一致。")
      mu<-tapply(z$Probability,z$SourceRow,mean)
      delta<-max(abs(d$Probability-as.numeric(mu[as.character(d$SourceRow)])))
      if(!is.finite(delta)||delta>1e-12)stop(m,"训练评分概率不是20次折外预测的患者均值。")
    }
    j<-j+1L
    out[[j]]<-data.frame(Set=ss,Model=m,N=nrow(d),
      Prediction_Source=if(ss=="Training")"Mean of 20 out-of-fold probabilities per patient"else"Frozen model probability",
      CV_Predictions_Per_Patient=if(ss=="Training")20L else NA_integer_,
      TrainingMean_MaxAbsDifference=delta,stringsAsFactors=FALSE)
  }
  do.call(rbind,out)
}

pa17_export_abscore_reports <- function(pred,thresholds,cfg,chosen,top7,cv_raw) {
  dir<-cfg$output_dir;dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  audit<-pa17_report_prediction_audit(pred,cv_raw,cfg)
  metrics<-pa17_evaluate(pred,thresholds,cfg)
  ab<-pa17_ab_scores(metrics,cfg)
  nb<-pa17_netbenefit_compare(pred,thresholds,cfg,metrics)
  bins<-do.call(rbind,lapply(split(pred,list(pred$Set,pred$Model),drop=TRUE),pa17_bins,groups=cfg$calibration_groups))
  dca<-pa17_dca(pred,thresholds,cfg)
  pa17_csv(audit,file.path(dir,"ABscore_3Cohorts_Prediction_Source_Audit.csv"))
  pa17_csv(metrics,file.path(dir,"Performance_Youden_And_0p5_All18_AllCohorts.csv"))
  pa17_csv(ab,file.path(dir,"TrainingCV_Validation_Prospective_SingleMetrics_ABscore.csv"))
  # Retain the old two-validation-cohort filename with its original scope.
  pa17_csv(ab[ab$Set%in%c("Validation","Prospective"),,drop=FALSE],
    file.path(dir,"Validation_And_Prospective_SingleMetrics_ABscore.csv"))
  for(ss in PA17_SET_ORDER) {
    pa17_csv(ab[ab$Set==ss,,drop=FALSE],file.path(dir,paste0(ss,"_SingleMetrics_ABscore.csv")))
    pa17_csv(nb[nb$Set==ss,,drop=FALSE],file.path(dir,paste0(ss,"_NetBenefit_Youden_vs_0p5.csv")))
  }
  pa17_csv(nb,file.path(dir,"NetBenefit_Youden_vs_0p5_All18_AllCohorts.csv"))
  pa17_csv(bins,file.path(dir,"Calibration_TieAware_Groups.csv"))
  pa17_csv(dca,file.path(dir,"DCA_Original_Probabilities_AllCohorts.csv"))
  tables<-pa17_tables(metrics,ab,nb,chosen,thresholds,top7,cfg)
  plots<-pa17_figures(pred,metrics,ab,nb,bins,dca,thresholds,cfg)
  list(metrics=metrics,AB_scores=ab,net_benefit=nb,calibration=bins,dca=dca,
    tables=tables,plots=plots,report_audit=audit)
}

pa17_refresh_abscore_reports <- function(result,output_dir=NULL,export_docx=NULL) {
  if(is.character(result)&&length(result)==1L)result<-readRDS(normalizePath(result,mustWork=TRUE))
  required<-c("config","predictions","cv_predictions","thresholds","parameters","top7","output_dir",
    "split","prospective_raw","prospective_path","features")
  if(!is.list(result)||!all(required%in%names(result)))stop("请提供上一版完整PA17_RESULTS或完整结果RDS，而非单个模型bundle。")
  cfg<-result$config
  if(!identical(cfg$models,PA17_MODELS)||!identical(cfg$tabpfn_version,"V2")||
     !identical(cfg$tabpfn_package_version,"9.1.0"))stop("此更新入口要求18模型、TabPFN V2和tabpfn9.1.0的已完成结果。")
  if(is.null(output_dir))output_dir<-file.path(result$output_dir,"ABscore_3Cohorts_Report")
  if(!is.character(output_dir)||length(output_dir)!=1L||is.na(output_dir)||!nzchar(output_dir))stop("output_dir须为有效目录。")
  if(!is.null(export_docx)) {
    if(!is.logical(export_docx)||length(export_docx)!=1L||is.na(export_docx))stop("export_docx须为TRUE或FALSE。")
    cfg$export_docx<-export_docx
  }
  packages_cfg<-cfg;packages_cfg$models<-character(0);pa17_install_r(packages_cfg)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE);cfg$output_dir<-normalizePath(output_dir,mustWork=TRUE)
  report<-pa17_export_abscore_reports(result$predictions,result$thresholds,cfg,
    result$parameters,result$top7,result$cv_predictions)
  for(nm in names(report))result[[nm]]<-report[[nm]]
  result$config<-cfg;result$output_dir<-cfg$output_dir
  result$ABscore_training<-report$AB_scores[report$AB_scores$Set=="Training",,drop=FALSE]
  result$ABscore_validation<-report$AB_scores[report$AB_scores$Set=="Validation",,drop=FALSE]
  result$ABscore_prospective<-report$AB_scores[report$AB_scores$Set=="Prospective",,drop=FALSE]
  path<-file.path(cfg$output_dir,"PA18_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
  pa17_save_rds(result,path);pa17_write_notes(result)
  capture.output(sessionInfo(),file=file.path(cfg$output_dir,"R_sessionInfo_ReportRefresh.txt"))
  message("已复用保存的预测更新三组报告，未重跑筛选、模型、CV或Youden阈值：",cfg$output_dir)
  invisible(result)
}

pa17_version_table <- function(cfg,rv,pyv,weights) {
  py<-jsonlite::fromJSON(pyv)
  rmap<-c(LR="stats",DT="rpart",RF="ranger",KNN="kknn",SVM="e1071",NNet="nnet",
    XGBoost="xgboost",LightGBM="lightgbm",ElasticNet="glmnet",GAM="mgcv",LASSO="glmnet")
  pmap<-c(EBM="interpret-core",TabPFN="tabpfn",AdaBoost="scikit-learn",NaiveBayes="scikit-learn",
    TabM="tabm",GaussianProcess="scikit-learn",CatBoost="catboost")
  implementation<-c(LR="stats::glm",DT="rpart::rpart",RF="ranger::ranger",KNN="kknn::kknn",
    SVM="e1071::svm",NNet="nnet::nnet",XGBoost="xgboost::xgb.train",LightGBM="lightgbm::lgb.train",
    ElasticNet="glmnet::glmnet(alpha tuned)",GAM="mgcv::gam",LASSO="glmnet::glmnet(alpha=1)",
    EBM="interpret.glassbox.ExplainableBoostingClassifier",TabPFN="TabPFNClassifier.create_default_for_version(ModelVersion.V2)",
    AdaBoost="sklearn.ensemble.AdaBoostClassifier",NaiveBayes="sklearn.naive_bayes.GaussianNB",
    TabM="tabm.TabM.make + rtdl_num_embeddings.LinearReLUEmbeddings",
    GaussianProcess="sklearn.gaussian_process.GaussianProcessClassifier",
    CatBoost="catboost.CatBoostClassifier")
  do.call(rbind,lapply(cfg$models,function(m){
    isr<-m%in%names(rmap);pkg<-if(isr)unname(rmap[m])else unname(pmap[m])
    version<-if(isr)unname(rv[pkg])else as.character(py[[pkg]])
    data.frame(Model=m,Language=if(isr)"R"else"Python",Package=pkg,Implementation=unname(implementation[m]),
      Software_Version=version,Model_Generation=if(m=="TabPFN")"V2"else"",
      Weight_Path=if(m=="TabPFN")weights$path else"",Weight_SHA256=if(m=="TabPFN")weights$sha256 else"",
      stringsAsFactors=FALSE)
  }))
}

pa17_write_notes <- function(result) {
  cfg <- result$config
  writeLines(c("PA: 29-variable feature selection; actual LASSO lambda.min Top7; 18 algorithms.",
    "Positive outcome Result=1 (Yes): complete success as defined in the original study data.",
    paste("Split:",result$split$origin),"Training=196; held-out validation=84; seed52; exact 7:3.",
    paste("Prospective validation: n=",nrow(result$prospective_raw),"; source=",result$prospective_path),
    "The 58-row file is an outcome-complete evaluable cohort; it does not establish the total prospective enrollment count.",
    "Report total enrollment, cancellations, loss to follow-up, missing outcomes and prediction failures separately from evaluable n=58.",
    "Record verification of patient identity and inclusion dates remains necessary when the CSVs contain no patient IDs/dates.",
    "Feature selection: all29 separately enter Boruta, GA, univariable Logistic P<0.05 and RFECV.",
    "Boruta includes Confirmed+Tentative. Univariable continuous OR is per training-imputed SD; Gender Male vs Female.",
    "Selector CV preserves shared stratified10-fold x1; four-method intersection enters LASSO/ElasticNet with both lambda rules.",
    "Predictors are the seven largest absolute nonzero standardized LASSO lambda.min coefficients; stop if fewer than seven.",
    paste("Predictors:",paste(result$features,collapse=", ")),
    "Model fitting: shared stratified5-fold x20 repeatedCV, 100 validation folds; NOT nestedCV.",
    "Tune by mean fold AUROC; exact ties by mean Brier then grid order.",
    "The same CV selects hyperparameters and supplies training predictions. Upstream selection uses all196 training patients.",
    "Training plots are development outputs and can be optimistic; this is not unbiased full-pipeline CV evaluation.",
    "Each training patient has20 CV probabilities; average within patient for training figures and Youden thresholds.",
    "Youden maximizes sensitivity+specificity-1 on training CV only; ties closest to0.5 then larger cutoff.",
    "No finite interior optimum: mark fallback0.5. Probability>=cutoff is Yes. Cutoffs are retained without rounding.",
    "Youden is not automatically F1-optimal or clinical-utility-optimal.",
    "All18 models refit on all196 patients, save frozen preprocessing and hyperparameters, then predict84 and58.",
    "Neither validation cohort tunes variables, parameters, preprocessing, early stopping, or thresholds.",
    paste("Prespecified model-stage log_labs:",cfg$log_labs,"; AGE/Gender/BMI/SBP/DBP never logged."),
    "Median imputation, Gender mode and optional z-scaling are learned inside each CV training fold and finally on196 only.",
    "Python: EBM, TabPFN V2(tabpfn9.1.0), AdaBoost, GaussianNB, official TabM0.0.3, GaussianProcessClassifier, CatBoost1.2.10.",
    "CatBoost: CPU Ordered boosting, fixed CV-selected iterations, no eval_set/validation early stopping; native CBM frozen models.",
    "FeatureSelection style follows PA29_FeatureSelection_配色调整_Complete_1018.R; numerical selection rules are unchanged.",
    "TabM uses LinearReLUEmbeddings, AdamW, mean member BCE loss, mean member probabilities, fixed CV-selected epochs, no external early stopping.",
    "GPC uses Laplace classification with constant-times-RBF or Matern kernels optimized on each training fold only.",
    "Synthetic preflight verifies V2 architecture/weights and the new models before variable selection and model CV.",
    "ABscore=0.5*AUROC+0.5*(1-Brier). Both terms come from the SAME cohort.",
    "196 trainingCV,84 held-out and58 prospective ABscores and ranks are computed separately; cohort scores are never averaged.",
    "Training ABscore uses196 patient means of20 out-of-fold probabilities, not refitted in-sample probabilities and not3920 independent observations.",
    "All three cohorts export the same ABscore bubble ranking, individual-metric panels, Youden/0.5 net-benefit figures and three-line tables.",
    "Training ABscore is a development estimate;84 ABscore remains the algorithm-comparison criterion, while58 is reported as prospective evaluation.",
    "AUROC/Brier/1-Brier/ABscore are threshold-independent. F1/confusion matrices/net benefit depend on decision rules.",
    "F1 is reported separately; it never enters ABscore. Previous ABF composite scores are not calculated.",
    "ABscore is a study-defined exploratory comparison, not a validated clinical utility measure.",
    "If84 ranks select an algorithm, the84 cohort is used for selection.58 can independently validate an algorithm locked beforehand.",
    "If58 ranks select/change the algorithm,58 becomes a comparison/selection cohort; an unused cohort is needed for independent validation.",
    paste("Primary algorithm declared in configuration before prospective evaluation:",if(nzchar(cfg$primary_model))cfg$primary_model else"None declared"),
    "NB=TP/n-FP/n*pt/(1-pt). Youden versus0.5 changes utility weights; those differences are descriptive.",
    "Supplementary common-weight analysis evaluates both decision rules at FP weight=1 (utility threshold0.5).",
    "DCA/NB on postoperative outcome labels assume a hypothetical event-positive action; no action benefit was measured.",
    "These curves do not establish that surgery beats medication, that outcomes improve, or that AVS can be omitted.",
    "AUC DeLong and paired patient-bootstrap CIs condition on fixed predictions and fixed cutoffs; no refitting.",
    "Repeated folds are dependent; sample size remains196, not100 independent studies.",
    "Frozen models are reloaded and held-out predictions must agree within1e-5 before prospective predictions.",
    "References: https://search.r-project.org/CRAN/refmans/pROC/html/coords.html",
    "https://github.com/yandex-research/tabm",
    "https://catboost.ai/docs/en/concepts/python-reference_catboostclassifier",
    "https://scikit-learn.org/stable/modules/generated/sklearn.gaussian_process.GaussianProcessClassifier.html",
    "https://scikit-learn.org/stable/modules/generated/sklearn.ensemble.AdaBoostClassifier.html"),
    file.path(cfg$output_dir,"Methods_And_Interpretation.txt"),useBytes=TRUE)
}

# =============================================================================
# 配置：开发196/84；模型CV5x20；固定Youden；前瞻性58；ABscore等权两项
# =============================================================================


pa17_config <- function() {
  pins <- c(EBM="interpret-core==0.7.8",TabPFN="tabpfn==9.1.0",TabM="tabm==0.0.3",
    Embeddings="rtdl_num_embeddings==0.0.12",Sklearn="scikit-learn==1.9.1",CatBoost="catboost==1.2.10")
  base <- list(input_csv=getOption("pa17.input",""),prospective_csv=getOption("pa17.prospective",""),
    output_dir=getOption("pa17.output",""),
    seed=52L,expected_n=280L,train_n=196L,test_n=84L,prospective_n=58L,train_fraction=.70,
    cv_k=5L,cv_repeats=20L,cv_seed=52002L,model_seed=52003L,bootstrap_seed=52006L,
    features=NULL,models=PA17_MODELS,log_labs=getOption("pa17.log_labs",TRUE),
    scale_models=c("LR","ElasticNet","LASSO","GAM","KNN","SVM","NNet","NaiveBayes","TabM","GaussianProcess"),
    install_r=getOption("pa17.install_r",TRUE),install_python=getOption("pa17.install_python",TRUE),
    python_env=getOption("pa17.python_env","pa17-v2-tabm-python311"),python_executable=getOption("pa17.python",""),
    python_versions=pins,tabpfn_version="V2",tabpfn_package_version="9.1.0",
    tabpfn_device=getOption("pa17.device","cpu"),threads=1L,
    retry_stale_proxy_direct=getOption("pa17.retry_stale_proxy_direct",TRUE),
    rf_trees=800L,ebm_rounds=5000L,nnet_maxit=1500L,search="compact",resume=TRUE,
    bootstrap_B=2000L,calibration_groups=5L,export_docx=TRUE,
    selection_mode=getOption("pa17.selection_mode","reuse_or_run"),
    selection_rds=getOption("pa17.selection_rds",""),split_column=getOption("pa17.split_column",NULL),
    split_csv=getOption("pa17.split_csv",""),id_column=getOption("pa17.id_column",NULL),
    primary_model=getOption("pa17.primary_model",""),weights=c(AUROC=.5,One_Minus_Brier=.5))
  cfg <- utils::modifyList(base,getOption("pa17.config",list()),keep.null=TRUE)
  cfg$seed<-52L;cfg$expected_n<-280L;cfg$train_n<-196L;cfg$test_n<-84L;cfg$prospective_n<-58L
  cfg$cv_k<-5L;cfg$cv_repeats<-20L;cfg$models<-PA17_MODELS
  cfg$weights<-c(AUROC=.5,One_Minus_Brier=.5)
  cfg$tabpfn_version<-"V2";cfg$tabpfn_package_version<-"9.1.0";cfg$python_versions<-pins
  for(nm in c("input_csv","prospective_csv","output_dir","split_csv","selection_rds","primary_model","python_env","python_executable"))
    if(!is.character(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))stop(nm,"须为单个字符串。")
  if(nzchar(cfg$primary_model)&&!cfg$primary_model%in%cfg$models)stop("primary_model不是18模型之一。")
  if(!is.numeric(cfg$bootstrap_B)||length(cfg$bootstrap_B)!=1L||!is.finite(cfg$bootstrap_B)||
     cfg$bootstrap_B<20L||cfg$bootstrap_B!=as.integer(cfg$bootstrap_B))stop("bootstrap_B须为>=20的整数，正式分析默认2000。")
  cfg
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

pa17_read_prospective <- function(cfg,development_path) {
  path <- cfg$prospective_csv
  if(!nzchar(path)) {
    local <- file.path(dirname(development_path),"Validation_B_58.csv")
    if(file.exists(local))path <- local else {
      if(!interactive())stop("请用options(pa17.prospective='58例CSV绝对路径')指定前瞻性数据。")
      message("请选择58例前瞻性验证CSV；该组不用于训练或阈值选择。")
      path <- file.choose()
    }
  }
  path <- normalizePath(path,mustWork=TRUE)
  if(!grepl("\\.csv$",path,ignore.case=TRUE))stop("前瞻性输入须为CSV文件。")
  full <- NULL
  for(enc in c("UTF-8-BOM","GB18030","UTF-8")) {
    z <- tryCatch(suppressWarnings(read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
      fileEncoding=enc)),error=function(e)NULL)
    if(!is.null(z)&&all(c("Result",PAU_CANDIDATES)%in%names(z))){full <- z;break}
  }
  if(is.null(full))stop("58例CSV读取失败或缺少Result/原29变量。")
  raw <- pau_normalize(full)
  if(nrow(raw)!=cfg$prospective_n)stop("本次前瞻性验证要求58例；实际",nrow(raw),"例。")
  list(raw=raw,full=full,path=path)
}

pa17_cohort_audit <- function(dat,prospective,sp,cfg,dir) {
  key <- function(raw)apply(pau_numeric(raw),1L,function(a)paste(format(a,digits=16,trim=TRUE),collapse="|"))
  kd <- key(dat$raw);kb <- key(prospective$raw);overlap <- intersect(kd,kb)
  id_checked <- FALSE;id_overlap <- NA_integer_
  if(!is.null(cfg$id_column)) {
    nm <- cfg$id_column
    if(length(nm)!=1L||!nm%in%names(dat$full)||!nm%in%names(prospective$full))stop("指定患者ID列在两份CSV中须同时存在。")
    aa <- trimws(as.character(dat$full[[nm]]));bb <- trimws(as.character(prospective$full[[nm]]))
    if(anyNA(aa)||anyNA(bb)||any(!nzchar(aa))||any(!nzchar(bb))||anyDuplicated(aa)||anyDuplicated(bb))
      stop("患者ID缺失或同一队列有重复ID。")
    id_overlap <- length(intersect(aa,bb));id_checked <- TRUE
  }
  audit <- data.frame(Set=PA17_SET_ORDER,N=c(length(sp$train),length(sp$test),nrow(prospective$raw)),
    Events=c(sum(dat$raw$Result[sp$train]=="Yes"),sum(dat$raw$Result[sp$test]=="Yes"),sum(prospective$raw$Result=="Yes")),
    Candidate_Count=29L,Source_Path=c(dat$path,dat$path,prospective$path),
    Source_MD5=c(rep(unname(tools::md5sum(dat$path)),2L),unname(tools::md5sum(prospective$path))),
    Development_Prospective_ExactPredictorOverlap=length(overlap),Patient_ID_Checked=id_checked,Patient_ID_Overlap=id_overlap,
    Note=if(id_checked)"IDs checked; verify inclusion dates against source records"else"No patient IDs in audit; exact-profile check does not prove independent patients")
  pa17_csv(audit,file.path(dir,"Cohort_Input_Audit.csv"))
  if(length(overlap)||(!is.na(id_overlap)&&id_overlap>0L))
    stop("开发与前瞻性存在相同患者ID/完全相同29变量记录；请核实队列重叠后再独立验证。核查表已保存。")
  missing <- rbind(data.frame(Set="Development",Variable=PAU_CANDIDATES,Missing=colSums(is.na(dat$raw[,PAU_CANDIDATES,drop=FALSE]))),
    data.frame(Set="Prospective",Variable=PAU_CANDIDATES,Missing=colSums(is.na(prospective$raw[,PAU_CANDIDATES,drop=FALSE]))))
  pa17_csv(missing,file.path(dir,"Candidate_Missingness_Audit.csv"))
  audit
}

pa17_selection <- function(dat,sp,cfg,dir,envir=.GlobalEnv) {
  mode <- match.arg(cfg$selection_mode,c("reuse_or_run","rerun","reuse_only"))
  tr <- dat$raw[sp$train,,drop=FALSE];te <- dat$raw[sp$test,,drop=FALSE]
  prior <- list()
  if(mode!="rerun") {
    if(nzchar(cfg$selection_rds))prior[["Provided RDS"]] <- readRDS(normalizePath(cfg$selection_rds,mustWork=TRUE))
    if(exists("pa_selection29_uni",envir=envir,inherits=FALSE))prior[["pa_selection29_uni"]] <- get("pa_selection29_uni",envir=envir)
    if(exists("PA29_14_RESULTS",envir=envir,inherits=FALSE))prior[["PA29_14_RESULTS$selection"]] <- get("PA29_14_RESULTS",envir=envir)$selection
    for(nm in names(prior)) {
      z <- prior[[nm]]
      same <- tryCatch(pa29_top7_valid_selection(z) &&
        identical(pau_keys(z$train_raw),pau_keys(tr)) && identical(pau_keys(z$test_raw),pau_keys(te)),
        error=function(e)FALSE)
      if(same) {message("复用完整29变量、同一196/84患者的筛选结果: ",nm);return(z)}
    }
    if(mode=="reuse_only")stop("未找到与本次196/84完全匹配的29变量筛选结果。")
  }
  sc <- utils::modifyList(pau_default_config(),getOption("pa17.selection_config",list()),keep.null=TRUE)
  sc <- pau_enforce_10fold(pau_normalize_enet_config(sc));sc$split_seed <- 52L
  sc$data_path <- dat$path;sc$work_dir <- dirname(dat$path);sc$data_file <- basename(dat$path)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  context <- list(data_file=dat$path,source_md5=unname(tools::md5sum(dat$path)),
    split=data.frame(SourceRow=c(sp$train,sp$test),Set=c(rep("Training",196L),rep("Test",84L))),
    split_origin=sp$origin,test_raw=te,output_dir=dir)
  message("在196例训练患者上重新执行29变量四方法筛选；84例不参加筛选。")
  pau_fit_pipeline(tr,sc,dir,run_context=context)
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

pa17_numeric_features <- function(x,features) {
  if(!all(features%in%names(x)))stop("缺少模型预测列: ",paste(setdiff(features,names(x)),collapse=", "))
  d <- x[,features,drop=FALSE]
  for(nm in features) {
    if(nm=="Gender")d[[nm]] <- pau_binary(d[[nm]],"gender") else {
      old <- d[[nm]];z <- suppressWarnings(as.numeric(as.character(old)))
      if(any(!is.na(old)&nzchar(trimws(as.character(old)))&is.na(z)))stop("预测列存在非数值: ",nm)
      d[[nm]] <- z
    }
  }
  if(any(!is.finite(as.matrix(d)) & !is.na(as.matrix(d))))stop("预测变量含Inf。")
  d
}

pa17_fit_prep <- function(x,cfg) {
  d <- pa17_numeric_features(x,cfg$features)
  labs <- setdiff(cfg$features,c("AGE","Gender","BMI","SBP","DBP"))
  if(isTRUE(cfg$log_labs)) {
    if(any(as.matrix(d[,labs,drop=FALSE])<=0,na.rm=TRUE))stop("实验室变量存在<=0值，无法直接取log。")
    d[labs] <- lapply(d[labs],log)
  }
  fill <- vapply(d,function(z)median(z,na.rm=TRUE),numeric(1))
  if("Gender"%in%cfg$features)fill["Gender"] <- as.numeric(names(which.max(table(d$Gender))))
  if(any(!is.finite(fill)))stop("当前CV训练折存在整列缺失。")
  for(nm in names(d))d[[nm]][is.na(d[[nm]])] <- fill[nm]
  mu <- vapply(d,mean,numeric(1));sdv <- vapply(d,sd,numeric(1));sdv[!is.finite(sdv)|sdv<1e-12] <- 1
  list(features=cfg$features,log_labs=cfg$log_labs,log_columns=labs,median=fill,mean=mu,sd=sdv,
    scale_models=cfg$scale_models)
}

pa17_bake <- function(prep,x,model) {
  d <- pa17_numeric_features(x,prep$features)
  if(isTRUE(prep$log_labs)) {
    if(any(as.matrix(d[,prep$log_columns,drop=FALSE])<=0,na.rm=TRUE))stop("新数据实验室变量存在<=0值。")
    d[prep$log_columns] <- lapply(d[prep$log_columns],log)
  }
  for(nm in names(d))d[[nm]][is.na(d[[nm]])] <- prep$median[nm]
  if(model%in%prep$scale_models)for(nm in names(d))d[[nm]] <- (d[[nm]]-prep$mean[nm])/prep$sd[nm]
  out <- as.matrix(d);storage.mode(out) <- "double"
  if(any(!is.finite(out)))stop("预处理后仍有非有限数值。")
  out
}

pa17_cv_tune <- function(model,x,y,folds,cfg,fingerprint,cpdir) {
  if(length(folds)!=100L)stop("本研究模型CV必须为5折×20次，共100个验证折。")
  candidates <- pa17_grid(model,cfg)
  if(model=="KNN") {
    kmax <- min(vapply(folds,function(f)length(f$train)-1L,integer(1)))
    candidates <- Filter(function(h)h$k<=kmax,candidates)
  }
  nc <- length(candidates);if(!nc)stop(model,"没有可用的调参候选。")
  scores <- briers <- matrix(NA_real_,nc,length(folds))
  fold_predictions <- vector("list",length(folds));all_errors <- list();all_warnings <- character()
  for(fi in seq_along(folds)) {
    f <- folds[[fi]];path <- file.path(cpdir,sprintf("CV_%03d_%s.rds",fi,model))
    if(cfg$resume && file.exists(path)) {
      z <- readRDS(path)
      if(!identical(z$fingerprint,fingerprint) || !identical(z$valid,f$valid) ||
         !identical(z$candidates,candidates))stop("CV检查点与当前设计不匹配。")
      pa17_log(cfg,"续跑：",model," fold ",fi,"/100")
    } else {
      pa17_log(cfg,"Repeated CV：",model," fold ",fi,"/100，Repeat ",f$repeat_id," Fold ",f$fold)
      prep <- pa17_fit_prep(x[f$train,,drop=FALSE],cfg)
      xtr <- pa17_bake(prep,x[f$train,,drop=FALSE],model);xva <- pa17_bake(prep,x[f$valid,,drop=FALSE],model)
      ytr <- y[f$train];yva <- y[f$valid]
      probs <- matrix(NA_real_,length(f$valid),nc);au <- br <- rep(NA_real_,nc)
      errors <- list();warnings <- character();ee <- 0L
      record_error <- function(ci,e) {
        ee <<- ee+1L;errors[[ee]] <<- data.frame(Model=model,FoldID=fi,Candidate=ci,
          Params=pa17_params_text(candidates[[ci]]),Error=conditionMessage(e))
      }
      if(model%in%c("LASSO","ElasticNet")) {
        for(alpha in unique(vapply(candidates,function(h)h$alpha,numeric(1)))) {
          ii <- which(vapply(candidates,function(h)h$alpha==alpha,logical(1)))
          tryCatch({
            lam <- vapply(candidates[ii],function(h)h$lambda,numeric(1))
            fit <- glmnet::glmnet(xtr,ytr,family="binomial",alpha=alpha,
              lambda=sort(unique(c(lam,10^seq(1,-4,length.out=80))),decreasing=TRUE),standardize=FALSE,maxit=100000)
            ps <- as.matrix(predict(fit,newx=xva,s=lam,type="response"))
            for(j in seq_along(ii)) {
              p <- pa17_prob(ps[,j],length(yva));probs[,ii[j]] <- p
              au[ii[j]] <- pa17_auc(yva,p);br[ii[j]] <- mean((yva-p)^2)
            }
          },error=function(e)for(ci in ii)record_error(ci,e))
        }
      } else for(ci in seq_len(nc)) {
        fit <- NULL
        tryCatch(withCallingHandlers({
          fit <- pa17_fit(model,xtr,ytr,candidates[[ci]],cfg$model_seed+fi,cfg)
          p <- pa17_predict(fit,xva);probs[,ci] <- p;au[ci] <- pa17_auc(yva,p);br[ci] <- mean((yva-p)^2)
        },warning=function(w){warnings <<- unique(c(warnings,conditionMessage(w)));invokeRestart("muffleWarning")}),
          error=function(e)record_error(ci,e),finally=pa17_release(fit))
      }
      z <- list(fingerprint=fingerprint,valid=f$valid,candidates=candidates,probabilities=probs,
        auc=au,brier=br,failures=if(length(errors))do.call(rbind,errors)else NULL,warnings=warnings)
      pa17_save_rds(z,path)
    }
    scores[,fi] <- z$auc;briers[,fi] <- z$brier;fold_predictions[[fi]] <- z$probabilities
    if(!is.null(z$failures))all_errors[[length(all_errors)+1L]] <- z$failures
    all_warnings <- unique(c(all_warnings,z$warnings))
  }
  ok <- rowSums(is.finite(scores))==100L & rowSums(is.finite(briers))==100L
  tab <- data.frame(Model=model,Candidate=seq_len(nc),
    Selected_Params=vapply(candidates,pa17_params_text,character(1)),
    Mean_CV_AUC=ifelse(ok,rowMeans(scores),NA_real_),SD_CV_AUC=apply(scores,1,sd,na.rm=TRUE),
    Mean_CV_Brier=ifelse(ok,rowMeans(briers),NA_real_),N_Valid_Folds=rowSums(is.finite(scores)),All_Folds_OK=ok)
  pa17_csv(tab,file.path(cfg$output_dir,paste0(model,"_CV_All_Candidates.csv")))
  if(!any(ok)) {
    if(length(all_errors))pa17_csv(do.call(rbind,all_errors),file.path(cfg$output_dir,paste0(model,"_Candidate_Failures.csv")))
    stop(model,"所有候选参数均未通过100折；查看错误表。")
  }
  best <- order(-tab$Mean_CV_AUC,tab$Mean_CV_Brier,tab$Candidate,na.last=TRUE)[1L]
  tab$Selected <- seq_len(nc)==best
  raw <- do.call(rbind,lapply(seq_along(folds),function(fi) {
    f <- folds[[fi]]
    data.frame(Model=model,Repeat=f$repeat_id,Fold=f$fold,FoldID=fi,TrainingRow=f$valid,
      Actual=y[f$valid],Probability=fold_predictions[[fi]][,best])
  }))
  if(anyDuplicated(raw[,c("Repeat","TrainingRow")]))stop("同患者同重复出现多个CV预测。")
  avg <- do.call(rbind,lapply(seq_along(y),function(i) {
    p <- raw$Probability[raw$TrainingRow==i]
    if(length(p)!=20L)stop("每位训练患者必须有20次CV预测。")
    data.frame(Set="Training",Model=model,TrainingRow=i,Actual=y[i],Probability=mean(p),
      Probability_SD=sd(p),N_Repeat=20L)
  }))
  list(hp=candidates[[best]],selected=tab[best,,drop=FALSE],summary=tab,
    raw_predictions=raw,mean_predictions=avg,fold_auc=scores[best,],fold_brier=briers[best,],
    failures=if(length(all_errors))do.call(rbind,all_errors)else NULL,warnings=all_warnings)
}

pa17_predict_saved <- function(model_dir,newdata,models=PA17_MODELS,device="cpu",classify=FALSE) {
  cfg<-pa17_config();cfg$models<-models;cfg$tabpfn_device<-device
  pa17_install_r(cfg);pa17_init_python(cfg)
  ans<-data.frame(Row=seq_len(nrow(newdata)))
  for(m in models) {
    b<-readRDS(file.path(model_dir,paste0(m,"_bundle.rds")));fit<-b$fit
    if(m=="TabPFN"&&(!identical(b$metadata$tabpfn_model_version,"V2")||
                     !identical(b$metadata$tabpfn_package_version,"9.1.0")))
      stop("本预测接口仅加载本次V2、tabpfn9.1.0冻结模型。")
    if(m=="XGBoost")fit$object<-xgboost::xgb.load(file.path(model_dir,b$native_file))
    if(m=="LightGBM")fit$object<-lightgbm::lgb.load(file.path(model_dir,b$native_file))
    if(m%in%PA17_PYTHON_MODELS)fit$object<-reticulate::py$pa17_py_load(m,file.path(model_dir,b$native_file),device)
    p<-tryCatch({
      if(m=="TabPFN") {
        actual<-jsonlite::fromJSON(reticulate::py$pa17_py_weight_info(fit$object))
        if(!identical(actual$sha256,b$metadata$tabpfn_weight_sha256))stop("重载的V2权重指纹不一致。")
      }
      pa17_predict(fit,pa17_bake(b$prep,newdata,m))
    },finally=pa17_release(fit))
    ans[[m]]<-p
    if(classify)ans[[paste0(m,"_YoudenClass")]]<-as.integer(p>=b$metadata$youden_threshold)
  }
  ans
}


run_pa17_abscore <- function(cfg=pa17_config(),envir=.GlobalEnv) {
  if(!identical(cfg$tabpfn_version,"V2")||!identical(cfg$tabpfn_package_version,"9.1.0"))
    stop("本18模型脚本固定TabPFN V2 / tabpfn9.1.0。")
  dat <- pa17_read_full(cfg);sp <- pa17_resolve_split(dat,cfg,envir)
  prospective <- pa17_read_prospective(cfg,dat$path)
  if(length(unique(dat$raw$Result[sp$train]))!=2L||length(unique(dat$raw$Result[sp$test]))!=2L)
    stop("196训练和84验证都须含No/Yes两种结局。")
  if(!nzchar(cfg$output_dir))cfg$output_dir <- file.path(dirname(dat$path),"PA29_Top7_18Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1018")
  else if(!identical(basename(sub("[/\\\\]+$","",cfg$output_dir)),"PA18_V2_TabM_CatBoost"))
    cfg$output_dir<-file.path(cfg$output_dir,"PA18_V2_TabM_CatBoost")
  dir.create(cfg$output_dir,recursive=TRUE,showWarnings=FALSE)
  root <- normalizePath(cfg$output_dir,mustWork=TRUE);cfg$output_dir <- root
  cfg$input_csv <- dat$path;cfg$prospective_csv <- prospective$path
  audit <- pa17_cohort_audit(dat,prospective,sp,cfg,root)
  pa17_install_r(cfg);pa17_init_python(cfg)
  message("V2 / tabpfn9.1.0、TabM/NB/GPC及CatBoost预检：使用独立合成数据，不使用患者数据。")
  preflight_json <- reticulate::py$pa17_py_preflight(cfg$tabpfn_device,as.integer(cfg$threads))
  preflight <- jsonlite::fromJSON(preflight_json,simplifyVector=FALSE)
  tabpfn_weight_info <- preflight$TabPFN;cfg$tabpfn_weight_sha256<-tabpfn_weight_info$sha256
  writeLines(preflight_json,file.path(root,"Python_Models_Preflight.json"))
  writeLines(jsonlite::toJSON(tabpfn_weight_info,auto_unbox=TRUE,pretty=TRUE),file.path(root,"TabPFN_V2_Weight_Info.json"))
  selection_dir <- file.path(root,"01_FeatureSelection_29vars")
  selection <- pa17_selection(dat,sp,cfg,selection_dir,envir)
  selection <- pa17_style_featureselection(selection,selection_dir)
  pa29_top7_selection_reports(selection,selection_dir)
  pa17_save_rds(selection,file.path(selection_dir,
    "PA_29vars_Boruta_GA_UnivLogistic_RFECV_Then_LASSO_ENet_Complete.rds"))
  top <- pa17_top7(selection,root);cfg$features <- top$features
  assign("pa_selection29_uni",selection,envir=envir)
  dir <- file.path(root,"02_18Models_CV5x20_ABscore");cfg$output_dir <- dir
  for(d in c(dir,file.path(dir,"figures"),file.path(dir,"tables"),file.path(dir,"models")))
    dir.create(d,recursive=TRUE,showWarnings=FALSE)
  x <- pa17_numeric_features(dat$raw,cfg$features);y <- as.integer(dat$raw$Result=="Yes")
  xtr <- x[sp$train,,drop=FALSE];ytr <- y[sp$train];xte <- x[sp$test,,drop=FALSE];yte <- y[sp$test]
  null_p <- mean(ytr);folds <- pa17_folds(ytr,5L,20L,cfg$cv_seed)
  pk <- pa17_packages(cfg$models,cfg$export_docx)
  rv <- setNames(vapply(pk,function(p)as.character(utils::packageVersion(p)),""),pk)
  pyv <- reticulate::py$pa17_py_check(as.list(PA17_PYTHON_MODELS),cfg$threads)
  semantics <- list(pa17_grid,pa17_fit_prep,pa17_bake,pa17_fit,pa17_predict,pa17_cv_tune,pa17_folds)
  cv_cfg <- cfg
  # 验证文件、评分及Bootstrap配置不参与CV缓存身份，也不会改变训练参数。
  cv_cfg[c("input_csv","prospective_csv","output_dir","split_csv","selection_rds","id_column",
    "bootstrap_seed","bootstrap_B","calibration_groups","export_docx","primary_model","weights","resume")] <- NULL
  fingerprint <- pa17_hash(list(schema="pa18_cv5x20_abscore_v2_catboost_styledfs_v1",cfg=cv_cfg,split=sp,
    training_data=xtr,training_outcome=ytr,R=R.version.string,R_packages=rv,Python=pyv,TabPFN_Weights=tabpfn_weight_info,
    code=c(vapply(semantics,function(f)paste(deparse(f),collapse="\n"),""),PA17_PYTHON)))
  cpdir <- file.path(dir,"checkpoints",substr(fingerprint,1,12));dir.create(cpdir,recursive=TRUE,showWarnings=FALSE)
  pa17_save_rds(cfg,file.path(dir,"Run_config.rds"))
  writeLines(jsonlite::toJSON(cfg,auto_unbox=TRUE,pretty=TRUE),file.path(dir,"Run_config.json"))
  pa17_csv(data.frame(SourceRow=seq_len(280L),Result=y,Set=ifelse(seq_len(280L)%in%sp$train,"Training","Validation"),
    Source_MD5=unname(tools::md5sum(dat$path))),file.path(dir,"Split_seed52_196_84.csv"))
  pa17_csv(audit,file.path(dir,"Cohort_Input_Audit.csv"))
  pa17_csv(data.frame(Package=names(rv),Version=rv),file.path(dir,"R_package_versions.csv"))
  writeLines(pyv,file.path(dir,"Python_package_versions.json"))
  versions17<-pa17_version_table(cfg,rv,pyv,tabpfn_weight_info)
  pa17_csv(versions17,file.path(dir,"Model_Implementation_Versions_18.csv"))
  fold_audit <- do.call(rbind,lapply(folds,function(f)data.frame(Repeat=f$repeat_id,Fold=f$fold,
    FoldID=f$id,TrainingRow=f$valid,SourceRow=sp$train[f$valid],Role="CVValidation")))
  pa17_csv(fold_audit,file.path(dir,"RepeatedCV_5fold20_Patient_Assignments.csv"))
  model_dir <- file.path(dir,"models");prep <- pa17_fit_prep(xtr,cfg)
  cv_raw <- cv_mean <- validations <- parameters <- thresholds <- diagnostics <- list()
  pa17_log(cfg,"196训练/84验证/58前瞻性；18模型；模型CV=5折×20次；筛选CV沿用10折。")
  for(m in cfg$models) {
    tuned <- pa17_cv_tune(m,xtr,ytr,folds,cfg,fingerprint,cpdir)
    raw <- tuned$raw_predictions;raw$SourceRow <- sp$train[raw$TrainingRow];cv_raw[[m]] <- raw
    avg <- tuned$mean_predictions;avg$SourceRow <- sp$train[avg$TrainingRow];cv_mean[[m]] <- avg
    th <- pa17_youden(ytr,avg$Probability,m);thresholds[[m]] <- th;parameters[[m]] <- tuned$selected
    if(!is.null(tuned$failures))diagnostics[[m]] <- tuned$failures
    if(length(tuned$warnings))cat(paste0(m,": ",tuned$warnings,"\n"),file=file.path(dir,"Model_warnings.txt"),append=TRUE)
    fit <- NULL
    tryCatch({
      fit <- pa17_fit(m,pa17_bake(prep,xtr,m),ytr,tuned$hp,cfg$model_seed+900000L+match(m,cfg$models),cfg)
      p <- pa17_predict(fit,pa17_bake(prep,xte,m))
      validations[[m]] <- data.frame(Set="Validation",Model=m,TrainingRow=NA_integer_,Actual=yte,
        Probability=p,Probability_SD=NA_real_,N_Repeat=NA_integer_,SourceRow=sp$test)
      metadata <- list(features=cfg$features,positive_class=1L,training_rows=sp$train,fingerprint=fingerprint,
        youden_threshold=th$Youden_Threshold,null_probability=null_p,R_packages=rv,Python=pyv,
        primary_model_prespecified=cfg$primary_model,prospective_used_for_training=FALSE,
        tabpfn_model_version=if(m=="TabPFN")"V2"else NULL,
        tabpfn_package_version=if(m=="TabPFN")"9.1.0"else NULL,
        tabpfn_weight_sha256=if(m=="TabPFN")cfg$tabpfn_weight_sha256 else NULL)
      pa17_save_model(fit,prep,cfg,model_dir,metadata)
    },finally=pa17_release(fit))
    pa17_csv(do.call(rbind,thresholds),file.path(dir,"Model_Youden_Thresholds_From_TrainingCV.csv"))
    pa17_csv(do.call(rbind,validations),file.path(dir,"Validation_Frozen_Probabilities.csv"))
  }
  threshold_table <- do.call(rbind,thresholds);rownames(threshold_table) <- NULL
  chosen <- do.call(rbind,parameters);rownames(chosen) <- NULL
  # 先确认18个冻结模型能恢复84例概率，再用同一套冻结对象预测58例；不调用fit或CV。
  restored <- pa17_predict_saved(model_dir,xte,device=cfg$tabpfn_device)
  verify <- do.call(rbind,lapply(cfg$models,function(m) {
    delta <- max(abs(restored[[m]]-validations[[m]]$Probability))
    if(!is.finite(delta)||delta>1e-5)stop(m,"冻结模型重载预测不一致。")
    data.frame(Model=m,MaxAbsDifference=delta,Pass=TRUE)
  }))
  pa17_csv(verify,file.path(dir,"Frozen_Model_Reload_Verification.csv"))
  xb <- pa17_numeric_features(prospective$raw,cfg$features);yb <- as.integer(prospective$raw$Result=="Yes")
  bwide <- pa17_predict_saved(model_dir,xb,device=cfg$tabpfn_device,classify=TRUE)
  bwide$Actual <- yb
  bpred <- do.call(rbind,lapply(cfg$models,function(m)data.frame(Set="Prospective",Model=m,
    TrainingRow=NA_integer_,Actual=yb,Probability=bwide[[m]],Probability_SD=NA_real_,
    N_Repeat=NA_integer_,SourceRow=seq_len(nrow(xb)))))
  pred <- rbind(do.call(rbind,cv_mean),do.call(rbind,validations),bpred);rownames(pred) <- NULL
  pa17_csv(bwide,file.path(dir,"Prospective58_Frozen_Probabilities_Wide.csv"))
  pa17_csv(bpred,file.path(dir,"Prospective58_Frozen_Probabilities_Long.csv"))
  report <- pa17_export_abscore_reports(pred,threshold_table,cfg,chosen,top$table,do.call(rbind,cv_raw))
  metrics<-report$metrics;ab<-report$AB_scores;nb<-report$net_benefit
  bins<-report$calibration;dca<-report$dca;tables<-report$tables;plots<-report$plots
  pa17_csv(do.call(rbind,cv_raw),file.path(dir,"Training_SelectedParams_RepeatedCV_RawPredictions.csv"))
  pa17_csv(do.call(rbind,cv_mean),file.path(dir,"Training_PatientMean_RepeatedCV_Predictions.csv"))
  pa17_csv(pred,file.path(dir,"All_TrainingCV_Validation_Prospective_Predictions.csv"))
  pa17_csv(chosen,file.path(dir,"Final_18Models_Selected_Hyperparameters.csv"))
  if(length(diagnostics))pa17_csv(do.call(rbind,diagnostics),file.path(dir,"CV_Candidate_Failures.csv"))
  result <- list(config=cfg,features=cfg$features,top7=top$table,selection=selection,split=sp,
    python_preflight=preflight,tabpfn_weight_info=tabpfn_weight_info,implementation_versions=versions17,
    fingerprint=fingerprint,thresholds=threshold_table,null_probability=null_p,
    cv_predictions=do.call(rbind,cv_raw),predictions=pred,metrics=metrics,AB_scores=ab,
    ABscore_training=ab[ab$Set=="Training",,drop=FALSE],
    ABscore_validation=ab[ab$Set=="Validation",,drop=FALSE],ABscore_prospective=ab[ab$Set=="Prospective",,drop=FALSE],
    report_audit=report$report_audit,
    prospective_predictions=bpred,prospective_raw=prospective$raw,prospective_path=prospective$path,cohort_audit=audit,
    net_benefit=nb,calibration=bins,dca=dca,parameters=chosen,model_dir=model_dir,tables=tables,plots=plots,
    selection_output_dir=selection_dir,output_dir=dir)
  pa17_save_rds(result,file.path(root,"PA18_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds"))
  pa17_write_notes(result);capture.output(sessionInfo(),file=file.path(dir,"R_sessionInfo.txt"))
  pa17_log(cfg,"完成：",dir)
  invisible(result)
}

PA17_SOURCE_FILE <- local({
  paths<-lapply(sys.frames(),function(f)if(exists("ofile",envir=f,inherits=FALSE))get("ofile",envir=f)else NULL)
  paths<-Filter(function(x)is.character(x)&&length(x)==1L&&file.exists(x),paths)
  if(length(paths))normalizePath(paths[[length(paths)]],mustWork=TRUE) else {
    arg<-grep("^--file=",commandArgs(FALSE),value=TRUE)
    if(length(arg))normalizePath(sub("^--file=","",arg[1]),mustWork=FALSE)else""
  }
})

pa17_start_background <- function(cfg=pa17_config(),script=PA17_SOURCE_FILE) {
  if(!requireNamespace("rstudioapi",quietly=TRUE))install.packages("rstudioapi",repos="https://cloud.r-project.org")
  if(!rstudioapi::isAvailable())stop("自动后台启动需要RStudio；也可在新的R会话运行本完整脚本。")
  if(!nzchar(script)||!file.exists(script))stop("无法定位完整脚本，请重新source下载的R文件。")
  # Select both datasets in the main interactive session; child jobs are non-interactive.
  dat<-pa17_read_full(cfg);prospective<-pa17_read_prospective(cfg,dat$path)
  cfg$input_csv<-dat$path;cfg$prospective_csv<-prospective$path
  options_to_copy<-options()[grepl("^(pa17\\.|pa29\\.|pau\\.)",names(options()))]
  options_to_copy<-options_to_copy[!grepl("token|password|secret|api.?key",names(options_to_copy),ignore.case=TRUE)]
  temp_cfg<-tempfile("pa17_background_config_",fileext=".rds")
  saveRDS(list(config=cfg,options=options_to_copy),temp_cfg,version=3)
  quote_r<-function(x)paste(capture.output(dput(enc2utf8(x))),collapse="\n")
  worker<-tempfile("pa17_background_",fileext=".R")
  writeLines(enc2utf8(c(
    paste0("settings<-readRDS(",quote_r(temp_cfg),")"),
    "if(length(settings$options))options(settings$options)",
    "options(pa17.autorun=FALSE,pa17.background_child=TRUE)",
    paste0("source(",quote_r(normalizePath(script)),",encoding='UTF-8')"),
    "PA17_RESULTS<-run_pa17_abscore(settings$config)",
    "message('18-model analysis finished: ',PA17_RESULTS$output_dir)")),worker,useBytes=TRUE)
  started<-Sys.time()
  id<-rstudioapi::jobRunScript(worker,name="PA18 - TabPFN V2 + TabM + NB + GPC + CatBoost",
    encoding="UTF-8",workingDir=dirname(dat$path),importEnv=FALSE,exportEnv="")
  root<-cfg$output_dir
  if(!nzchar(root))root<-file.path(dirname(dat$path),"PA29_Top7_18Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1018")
  else if(!identical(basename(sub("[/\\\\]+$","",root)),"PA18_V2_TabM_CatBoost"))root<-file.path(root,"PA18_V2_TabM_CatBoost")
  message("已启动独立后台18模型分析，无需重启当前R；请在Jobs面板查看进度。")
  message("运行期间保持主会话开启；完成后可运行 PA17_RESULTS <- pa17_read_background_result()。")
  invisible(list(job_id=id,started=started,worker=worker,output_root=root,
    result_file=file.path(root,"PA18_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")))
}

pa17_read_background_result <- function(job=PA17_BACKGROUND_JOB) {
  path<-job$result_file
  if(!file.exists(path)||file.info(path)$mtime<job$started-1)
    stop("本次后台任务尚未生成最终结果；请先查看Jobs日志。")
  readRDS(path)
}

if(isTRUE(getOption("pa17.autorun",TRUE))) {
  has_python<-requireNamespace("reticulate",quietly=TRUE)&&reticulate::py_available(initialize=FALSE)
  mode<-getOption("pa17.background","auto")
  background<-!isTRUE(getOption("pa17.background_child",FALSE))&&
    (isTRUE(mode)||(identical(mode,"auto")&&has_python))
  if(background)PA17_BACKGROUND_JOB<-pa17_start_background()
  else PA17_RESULTS<-run_pa17_abscore()
}

