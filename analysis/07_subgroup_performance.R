# =============================================================================
# 最新1112结局更新版 2026-11-12
# 默认读取Validation_B_58_最新1112.csv，也识别Prospective_58_最新1112.csv及其(1)下载副本。
# 39、42号Result均须为1；只允许这两例已确认的0→1修正，不静默修改输入文件。
# 使用最新结局重算前瞻ROC/DeLong CI、Brier/分类指标及患者Bootstrap CI、PR/AUPRC/AP及CI、校准和DCA。
# 原模型、7个输入、训练/验证数据、冻结概率、未取整训练Youden阈值及图形排版保留。
# 训练/验证的已保存性能和PR区间通过一致性核对后复用；前瞻指标和PR区间始终重新计算。
# 本脚本的标准输出仍为A-D三队列性能+E验证84例八条亚组线；不增加其他面板。
# 新增结局与406个模型输入的核对表，另存最新标签的完整绘图RDS；不覆盖旧CSV/RDS。
#
# 运行：options(pa.tabpfnsg.autorun=TRUE); source(file.choose(),encoding="UTF-8")
# 可指定：options(pa.tabpfnsg.pro_csv="/完整路径/Validation_B_58_最新1112.csv")
# 缓存缺少原始7变量时，自动沿原source路径查找主分析RDS；仍找不到时提示选择，或指定：
# options(pa.tabpfnsg.reference_input="/原主分析目录/PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
# 此文件只读取原始预测和原始CV记录，不加载模型、不需要Python或训练Bootstrap预测RDS。
# 以下保留原完整绘图与亚组函数。
# -----------------------------------------------------------------------------
# TabPFN V2 | Three-cohort A-D + all eight Validation84 subgroup curves in ONE E
# 根据附图1的四个亚组，将8条performance折线合并到同一E图；第二行其余位置留空。
# 第一行A=ROC、B=Calibration、C=PR、D=DCA，保持上一版格式及D图双轴总高度；前瞻数值按最新结局更新。
# 2026-10-22 | 完整独立R脚本，不需要source此前的绘图脚本。
# 2026-10-29 | 仅修正C图PR绘图起点及D图横轴标题，其余保持原版。
# C图有(0,0)伪影时从首个实际阳性召回点开始绘制；正常PR曲线不变。
# PRROC积分及CI方法、冻结预测与曲线导出规则不变；前瞻积分、CI和曲线按最新结局更新。
#
# 【最简单运行方式】
# options(pa.tabpfnsg.autorun=TRUE)
# source(file.choose(), encoding="UTF-8")  # 此次弹窗选择本R脚本
# 当前R环境已有 PA_TABPFN_3COHORT_RESULTS 和 PA_TABPFN_SUBGROUPS 时自动读取；前瞻结局仍以最新CSV为准。
# 否则会提示选择：
# 1) PA_TabPFN_ThreeCohorts_Combined_Performance_Complete.rds
#    ——上一份三队列绘图脚本输出的完整RDS；也支持原PA17/PA18主分析完整RDS。
# 2) TabPFN_Validation84_Subgroup_Results.rds
#    ——此前亚组分析输出的完整RDS；其patient_audit须保留84名患者的分组信息。
# 三队列RDS与亚组RDS会核对SourceRow、实际结局、原预测概率及未取整Youden阈值。
# 无需加载TabPFN/Python模型；不重新训练、不重新划分、不为亚组重新选择阈值。
#
# 【固定路径，可选】先设置再source：
# options(pa.tabpfnsg.cohort_input="/路径/PA_TabPFN_ThreeCohorts_Combined_Performance_Complete.rds",
#         pa.tabpfnsg.subgroup_input="/路径/TabPFN_Validation84_Subgroup_Results.rds")
# 【仅加载函数】
# options(pa.tabpfnsg.autorun=FALSE)
# source(file.choose(), encoding="UTF-8")
# PA_TABPFN_3COHORT_SUBGROUP_RESULTS <- run_pa_tabpfn_three_cohorts_subgroups(
#   cohort_input=PA_TABPFN_3COHORT_RESULTS, subgroup_input=PA_TABPFN_SUBGROUPS)
#
# 【固定分组及线型】分组仅使用Validation 84例，与附图1一致：
# Gender: Male实线 / Female虚线；原编码1=Male、0=Female。
# Age: >53 years实线 / <=53 years虚线。
# AVS: LI >16实线 / LI <=16虚线。
# KCNJ5: Mutant实线 / Wild-type虚线；原编码1=Mutant、0=Wild-type。
# 四类亚组分别沿用附图1的蓝、红、绿、紫；KCNJ5基因符号使用斜体。
# 虚线使用短密线型"22"；E图实线/虚线统一lwd=1.5，圆点cex=0.90。
# 同色实线为实心圆，虚线为空心圆；图例同步显示这两种圆点。
#
# 【合并后的E图】实际绘图区仍为3.56 x 3.56英寸；图例紧贴E图上方按四列排列。
# 指标顺序：Accuracy、Sensitivity、Specificity、PPV、NPV、F1_Score。
# E图纵轴固定0.38..1.02；仅标注0.4、0.5、0.6、0.7、0.8、0.9、1.0。
# 低于下限的指标仅在图中超出视窗，仍在完整表中，并标记Outside_Display_Window。
# 本次E图范围按上述要求固定，旧pa.tabpfnsg.ylim选项不会影响本图。
# 分组值缺失时，仅在该项亚组分析排除该患者，并导出可用人数，不填补分组。
# 训练/验证已有兼容的三队列绘图RDS时复用AUPRC/AP及置信区间；缺少时按原方法补充。
# 前瞻队列按最新结局重算性能及PR区间，默认2000次患者Bootstrap；亚组折线仍为验证集原点估计。
#
# 【输出】固定在 ${PA_WORK_DIR} 下新建时间戳文件夹。
# figures/Figure07_Combined_AtoE_TabPFN_ThreeCohorts_ValidationSubgroups.pdf / .png
# figures/FigureE_All_Subgroups_Performance_Validation84.pdf / .png
# tables/Validation84_Subgroup_Classification_Performance_Long.csv
# tables/Validation84_Subgroup_Classification_Performance_Wide.csv
# tables/Validation84_Subgroup_Availability.csv
# tables/Validation84_SourceRow_Probability_Threshold_Match.csv
# tables/Combined_Panel_Layout.csv、完整三队列指标及图像索引。
# data/患者、分组及曲线坐标；完整结果RDS、说明及R会话信息。
# 每次运行均新建文件夹，不覆盖此前结果；旧 pa.tabpfnsg.output_parent 选项不影响本版输出位置。
# =============================================================================

PA3_SET_ORDER <- c("Training","Validation","Prospective")
PA3_EXPECTED_N <- c(Training=196L,Validation=84L,Prospective=58L)
PA3_OUTPUT_PARENT <- Sys.getenv("PA_WORK_DIR", unset = ".")
PA3_CODE_VERSION <- "2026-11-12-three-cohorts-validation84-latest1112"
PA3_LATEST_CSV <- "Validation_B_58_最新1112.csv"
PA3_FEATURES <- c("A18OHB","A18OH11DOX","Cortisone","A18OHF","A18OXOF","Androstenedione","T")
PA3_SCRIPT_FILE <- local({
  p<-""
  for(fr in sys.frames()) {
    z<-get0("ofile",envir=fr,inherits=FALSE)
    if(is.character(z)&&length(z)==1L&&!is.na(z)&&nzchar(z))p<-z
  }
  if(nzchar(p))normalizePath(p,winslash="/",mustWork=FALSE)else""
})

PA3_COLORS <- c(Training="#0072B2",Validation="#D55E00",Prospective="#009E73")

pa3_prob <- function(p,n=NULL) {
  if(is.factor(p))p<-as.character(p)
  p<-suppressWarnings(as.numeric(p))
  if((!is.null(n)&&length(p)!=n)||any(!is.finite(p))||any(p<0|p>1))
    stop("概率须为完整有限数值且位于[0,1]，不自动删除或修改患者概率。")
  p
}

pa3_seed <- function(seed, expr) {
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

pa3_auc <- function(y,p) {
  if (length(unique(y))!=2L) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(y,pa3_prob(p,length(y)),levels=c(0,1),direction="<",quiet=TRUE)))
}

pa3_auc_fast <- function(y,p) {
  n1 <- sum(y==1L);n0 <- sum(y==0L)
  if(!n1||!n0)return(NA_real_)
  (sum(rank(p,ties.method="average")[y==1L])-n1*(n1+1)/2)/(n1*n0)
}

pa3_classification <- function(y,p,threshold=.5) {
  h <- as.integer(p>=threshold)
  tp <- sum(y==1L&h==1L);tn <- sum(y==0L&h==0L);fp <- sum(y==0L&h==1L);fn <- sum(y==1L&h==0L)
  ratio <- function(a,b)if(b>0)a/b else NA_real_
  c(Accuracy=(tp+tn)/length(y),Sensitivity=ratio(tp,tp+fn),Specificity=ratio(tn,tn+fp),
    PPV=ratio(tp,tp+fp),NPV=ratio(tn,tn+fn),F1_Score=ratio(2*tp,2*tp+fp+fn),TP=tp,TN=tn,FP=fp,FN=fn)
}

pa3_net_benefit <- function(y,p,decision_threshold,utility_threshold=decision_threshold) {
  if(length(utility_threshold)!=1L||!is.finite(utility_threshold)||utility_threshold<=0||utility_threshold>=1)
    return(NA_real_)
  h <- p>=decision_threshold
  (sum(y==1L&h)-sum(y==0L&h)*utility_threshold/(1-utility_threshold))/length(y)
}

pa3_score_point <- function(y,p,t) {
  auc <- pa3_auc_fast(y,p);cls <- pa3_classification(y,p,t)
  bs <- mean((y-p)^2)
  c(AUC=auc,cls,Brier=bs,One_Minus_Brier=1-bs,
    NetBenefit=pa3_net_benefit(y,p,t),ABscore=.5*auc+.5*(1-bs))
}

pa3_calibration_point <- function(y,p) {
  p <- pa3_prob(p,length(y)); z <- qlogis(pmax(1e-6,pmin(1-1e-6,p)))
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

pa3_bins <- function(d,groups=5L) {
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

pa3_active_sets <- function(pred) {
  sets <- PA3_SET_ORDER[PA3_SET_ORDER%in%as.character(pred$Set)]
  if(!length(sets))stop("未找到任何有效评价队列。")
  sets
}

pa3_evaluate <- function(pred,thresholds,cfg,null_p=NULL) {
  out <- list();j <- 0L;sets <- pa3_active_sets(pred)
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
    # 同一队列及两个阈值共享患者Bootstrap索引，不重拟合/不重选阈值。
    bi <- pa3_seed(cfg$bootstrap_seed+match(ss,PA3_SET_ORDER),
      replicate(cfg$bootstrap_B,sample.int(length(y),replace=TRUE)))
    for(m in cfg$models) {
      p <- pa3_prob(aligned[[m]]$Probability,length(y))
      t <- thresholds$Youden_Threshold[match(m,thresholds$Model)]
      if(length(t)!=1L||!is.finite(t)||t<=0||t>=1)stop(m,"缺少有效的训练Youden阈值。")
      rc <- pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)
      aci <- as.numeric(pROC::ci.auc(rc,method="delong"));cal <- pa3_calibration_point(y,p)
      for(rule in c("Youden","0.5")) {
        th <- if(rule=="Youden")t else .5
        point <- pa3_score_point(y,p,th)
        boot <- vapply(seq_len(cfg$bootstrap_B),function(b) {
          ii <- bi[,b];pa3_score_point(y[ii],p[ii],th)[fields]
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

pa3_report_prediction_audit <- function(pred,cv_raw,cfg) {
  required<-c("Set","Model","SourceRow","Actual","Probability","N_Repeat")
  if(!is.data.frame(pred)||!all(required%in%names(pred)))stop("三组预测表缺少必要列。")
  raw_required<-c("Model","SourceRow","Repeat","Actual","Probability")
  if(!is.data.frame(cv_raw)||!all(raw_required%in%names(cv_raw)))
    stop("缺少训练集20次折外原始预测，无法核对训练ABscore的数据来源。")
  expected<-c(Training=196L,Validation=84L,Prospective=58L)
  out<-list();j<-0L
  for(ss in PA3_SET_ORDER)for(m in cfg$models) {
    d<-pred[pred$Set==ss&pred$Model==m,,drop=FALSE]
    if(nrow(d)!=expected[ss]||anyNA(d$SourceRow)||anyDuplicated(d$SourceRow))
      stop(ss,"/",m,"的患者数或患者索引无效。")
    pa3_prob(d$Probability,nrow(d))
    delta<-NA_real_
    if(ss=="Training") {
      if(anyNA(d$N_Repeat)||any(d$N_Repeat!=20L))stop(m,"训练患者必须各有20次折外预测。")
      z<-cv_raw[cv_raw$Model==m,,drop=FALSE]
      if(nrow(z)!=196L*20L||anyNA(z[,c("SourceRow","Repeat","Actual")])||
         anyDuplicated(z[,c("SourceRow","Repeat")])||!setequal(z$SourceRow,d$SourceRow)||
         !setequal(z$Repeat,seq_len(20L))||any(table(z$SourceRow)!=20L))
        stop(m,"的原始CV记录须包含196名患者，每人每次重复恰有一个折外预测。")
      pa3_prob(z$Probability,nrow(z))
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

pa3_pr_coordinates_one <- function(y,p) {
  p <- pa3_prob(p,length(y))
  if(!length(y)||anyNA(y)||any(!y%in%c(0L,1L))||length(unique(y))!=2L)
    stop("PR计算要求完整0/1结局，且阳性与阴性患者均存在。")
  o <- order(p,decreasing=TRUE);ys <- y[o];ps <- p[o]
  ends <- c(which(diff(ps)!=0),length(ps));tp <- cumsum(ys)[ends]
  # (Recall=0, Precision=1) is a drawing anchor with no predicted positives.
  # All patients with an exactly identical score enter together, independent of row order.
  data.frame(PR_Threshold=c(Inf,ps[ends]),Recall=c(0,tp/sum(y)),
    Precision=c(1,tp/ends),TP=c(0,tp),FP=c(0,ends-tp),
    Predicted_Positive=c(0,ends),Is_Plot_Anchor=c(TRUE,rep(FALSE,length(ends))))
}

pa3_average_precision <- function(y,p) {
  if(length(unique(y))!=2L)return(NA_real_)
  o<-order(p,decreasing=TRUE);s<-p[o];a<-as.integer(y[o]==1L)
  # Evaluate all observations with the same probability at the SAME threshold.
  ends<-c(which(diff(s)!=0),length(s));tp<-cumsum(a)[ends]
  sum(diff(c(0,tp))/sum(a)*(tp/ends))
}

pa3_pr_object <- function(y,p,curve=FALSE) {
  if(anyNA(y)||any(!y%in%c(0L,1L))||length(unique(y))!=2L)
    stop("AUPRC需要同时包含0和1的完整二分类结局。")
  p<-pa3_prob(p,length(y))
  # PRROC class0 means POSITIVE/foreground, class1 means NEGATIVE/background.
  PRROC::pr.curve(scores.class0=p[y==1L],scores.class1=p[y==0L],
    curve=curve,dg.compute=FALSE,minStepSize=.25)
}

pa3_pr_point <- function(y,p) {
  if(length(unique(y))!=2L)return(c(AUPRC=NA_real_,AveragePrecision=NA_real_))
  pr<-pa3_pr_object(y,p)
  z<-c(AUPRC=unname(pr$auc.integral),AveragePrecision=pa3_average_precision(y,p))
  if(any(!is.finite(z))||any(z < -1e-10 | z > 1+1e-10))
    stop("PR积分计算返回了无效结果。")
  z
}

pa3_pr_thresholds <- function(d) {
  o<-order(d$Probability,decreasing=TRUE);s<-d$Probability[o];y<-d$Actual[o]
  ends<-c(which(diff(s)!=0),length(s))
  tp<-cumsum(y==1L)[ends];fp<-ends-tp
  n1<-sum(y==1L);n0<-sum(y==0L)
  data.frame(Set=d$Set[1],Model=d$Model[1],PR_Threshold=s[ends],
    Recall=tp/n1,Precision=tp/(tp+fp),TP=tp,FP=fp,TN=n0-fp,FN=n1-tp,
    Positive_Predictions=tp+fp,stringsAsFactors=FALSE)
}

pa3_pr_analysis <- function(pred,cfg) {
  summaries<-curves<-coordinates<-empirical<-boot_rows<-prevalence<-list();j<-0L
  fields<-c("AUPRC","AveragePrecision")
  for(ss in pa3_active_sets(pred)) {
    one<-pred[pred$Set==ss,,drop=FALSE];ids<-sort(unique(one$SourceRow))
    aligned<-lapply(cfg$models,function(m) {
      d<-one[one$Model==m,,drop=FALSE]
      if(nrow(d)!=length(ids)||anyDuplicated(d$SourceRow))
        stop(ss,"/",m,"的PR评价患者缺失或重复。")
      d<-d[match(ids,d$SourceRow),,drop=FALSE]
      if(anyNA(d$SourceRow))stop("PR评价患者顺序无法对齐。")
      d
    });names(aligned)<-cfg$models;y<-aligned[[1]]$Actual
    if(anyNA(y)||any(!y%in%c(0L,1L))||length(unique(y))!=2L)
      stop("PR评价结局须为完整0/1且两类均存在。")
    if(!all(vapply(aligned,function(d)identical(d$Actual,y),logical(1))))
      stop("同一队列各模型的PR评价结局不一致。")
    prevalence[[ss]]<-data.frame(Set=ss,N=length(y),Events=sum(y==1L),
      NonEvents=sum(y==0L),Event_Prevalence=mean(y==1L),
      PR_Reference_Baseline=mean(y==1L),Positive_Class=1L,
      Positive_Class_Label=cfg$pr_positive_label,Prevalence=mean(y==1L),
      AUPRC_NoSkill_Baseline=mean(y==1L),
      Prediction_Source=if(ss=="Training")"Patient means of 20 OOF probabilities"else
        "Frozen-model probabilities",stringsAsFactors=FALSE)
    # The same ordinary patient-bootstrap indices as pa3_evaluate, shared by
    # the two classification thresholds. Repeated-CV rows are never sampled as independent patients.
    bi<-pa3_seed(cfg$bootstrap_seed+match(ss,PA3_SET_ORDER),
      replicate(cfg$bootstrap_B,sample.int(length(y),replace=TRUE)))
    boot_events<-colSums(matrix(y[bi],nrow=length(y),ncol=cfg$bootstrap_B))
    message("计算 ",ss," 的AUPRC及AP：",length(y),"名患者，Bootstrap B=",cfg$bootstrap_B)
    for(m in cfg$models) {
      d<-aligned[[m]];p<-pa3_prob(d$Probability,length(y))
      obj<-pa3_pr_object(y,p,curve=TRUE)
      point<-c(AUPRC=unname(obj$auc.integral),AveragePrecision=pa3_average_precision(y,p))
      if(any(!is.finite(point))||any(point < -1e-10 | point > 1+1e-10))
        stop(ss,"/",m,"的PR积分计算无效。")
      boot<-vapply(seq_len(cfg$bootstrap_B),function(b) {
        ii<-bi[,b];pa3_pr_point(y[ii],p[ii])
      },numeric(length(fields)))
      rownames(boot)<-fields;ci<-list()
      for(k in seq_along(fields)) {
        v<-boot[k,is.finite(boot[k,])]
        if(length(v)<2L)stop(ss,"/",m,"的AUPRC有效Bootstrap次数不足。")
        interval<-unname(quantile(v,c(.025,.975),type=7))
        ci[[paste0(fields[k],"_Lower")]]<-interval[1]
        ci[[paste0(fields[k],"_Upper")]]<-interval[2]
        ci[[paste0(fields[k],"_BootValid")]]<-length(v)
      }
      j<-j+1L
      summaries[[j]]<-cbind(prevalence[[ss]],data.frame(Model=m),
        as.data.frame(as.list(point)),as.data.frame(ci),
        data.frame(Bootstrap_B=cfg$bootstrap_B,AUPRC_BootRequested=cfg$bootstrap_B,
          AUPRC_Minus_Baseline=unname(point["AUPRC"])-mean(y==1L),
          AUPRC_CI_Method="Ordinary patient-bootstrap percentile 95% CI; fixed predictions",
          CI_Method="Ordinary patient-bootstrap percentile 95% CI; fixed predictions",
          AUPRC_Method="PRROC::pr.curve auc.integral; piecewise non-linear interpolation",
          AveragePrecision_Method="Non-interpolated AP; identical scores grouped",
          stringsAsFactors=FALSE))
      co<-as.matrix(obj$curve)
      if(!nrow(co)||any(!is.finite(co[,1:2]))||any(co[,1:2] < -1e-10 | co[,1:2] > 1+1e-10))
        stop(ss,"/",m,"的PR曲线坐标无效。")
      curves[[j]]<-data.frame(Set=ss,Model=m,Point_Index=seq_len(nrow(co)),
        Recall=co[,1],Precision=co[,2],PRROC_Threshold=co[,3],stringsAsFactors=FALSE)
      coordinates[[j]]<-cbind(data.frame(Set=ss,Model=m),pa3_pr_coordinates_one(y,p))
      empirical[[j]]<-pa3_pr_thresholds(d)
      boot_rows[[j]]<-data.frame(Set=ss,Model=m,Bootstrap_Replicate=seq_len(cfg$bootstrap_B),
        Resample=seq_len(cfg$bootstrap_B),N=length(y),Events=boot_events,NonEvents=length(y)-boot_events,
        AUPRC=boot["AUPRC",],AveragePrecision=boot["AveragePrecision",],
        Valid=is.finite(boot["AUPRC",]),Reason=ifelse(is.finite(boot["AUPRC",]),"",
          "Resample contains only one outcome class"),stringsAsFactors=FALSE)
    }
  }
  bind<-function(x){z<-do.call(rbind,x);rownames(z)<-NULL;z}
  list(summary=bind(summaries),curves=bind(curves),coordinates=bind(coordinates),empirical=bind(empirical),
    bootstrap=bind(boot_rows),prevalence=bind(prevalence))
}

pa3_metrics <- function(result,p,thresholds,cfg) {
  d<-result$metrics;sets<-pa3_active_sets(p)
  point_fields<-c("AUC","Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score",
    "TP","TN","FP","FN","Brier","One_Minus_Brier","NetBenefit","ABscore")
  required<-c("Set","Model","N","ThresholdRule","Threshold",point_fields,
    "AUC_low","AUC_high","Brier_Lower","Brier_Upper","ABscore_Lower","ABscore_Upper")
  if(is.data.frame(d)&&all(required%in%names(d))) {
    d<-d[d$Set%in%sets&d$Model%in%cfg$models,,drop=FALSE]
    if(nrow(d)!=length(sets)*length(cfg$models)*2L||anyDuplicated(d[,c("Set","Model","ThresholdRule")]))
      stop("已保存性能表未完整覆盖所需队列的TabPFN×2阈值记录。")
    for(i in seq_len(nrow(d))) {
      row<-d[i,,drop=FALSE];z<-p[p$Set==row$Set&p$Model==row$Model,,drop=FALSE]
      if(!row$ThresholdRule%in%c("Youden","0.5"))stop("未知阈值类型。")
      threshold<-if(row$ThresholdRule=="Youden")
        thresholds$Youden_Threshold[match(row$Model,thresholds$Model)]else .5
      if(row$N!=nrow(z)||abs(row$Threshold-threshold)>1e-12)stop("保存指标与当前样本量/阈值不一致。")
      expected<-pa3_score_point(z$Actual,z$Probability,threshold)
      actual<-as.numeric(unlist(row[1,point_fields],use.names=FALSE));names(actual)<-point_fields
      if(!identical(is.na(actual),is.na(expected[point_fields]))||
         any(abs(actual-expected[point_fields])>1e-10,na.rm=TRUE))
        stop(row$Set,"/",row$Model,"的保存指标与当前概率不一致，停止复用。")
    }
    d$Metric_Source<-"Reused verified original complete-analysis metrics and CIs"
    message("已核对并复用原性能指标及95%CI；不重新拟合、不重新选择阈值。")
  } else {
    message("完整性能表不可用：只对已冻结概率进行患者Bootstrap，B=",cfg$bootstrap_B,"；不拟合模型。")
    d<-pa3_evaluate(p,thresholds,cfg)
    d$Metric_Source<-"Recomputed from fixed probabilities/cutoffs using original patient-bootstrap method"
  }
  d<-d[order(match(d$Set,PA3_SET_ORDER),match(d$ThresholdRule,c("Youden","0.5")),
    match(d$Model,cfg$models)),,drop=FALSE]
  rownames(d)<-NULL
  d
}

pa3_roc_data <- function(pred,cfg) {
  do.call(rbind,lapply(PA3_SET_ORDER,function(ss)do.call(rbind,lapply(cfg$models,function(m) {
    d<-pred[pred$Set==ss&pred$Model==m,,drop=FALSE]
    rc<-pROC::roc(d$Actual,d$Probability,levels=c(0,1),direction="<",quiet=TRUE)
    data.frame(Set=ss,Model=m,FPR=1-rc$specificities,Sensitivity=rc$sensitivities,
      ROC_Threshold=rc$thresholds)
  }))))
}

pa3_smooth_calibration <- function(pred,bins,cfg) {
  curves<-diagnostics<-list();j<-0L
  for(ss in PA3_SET_ORDER)for(m in cfg$models) {
    d<-pred[pred$Set==ss&pred$Model==m,,drop=FALSE]
    nd<-length(unique(d$Probability));note<-character();method<-"LOESS"
    grid<-seq(min(d$Probability),max(d$Probability),length.out=cfg$loess_n)
    fit<-NULL;values<-NULL
    if(nd>=4L) {
      fit<-tryCatch(withCallingHandlers(stats::loess(Actual~Probability,data=d,
        span=cfg$loess_span,degree=cfg$loess_degree,family="gaussian",
        control=stats::loess.control(surface="interpolate")),
        warning=function(w){note<<-unique(c(note,conditionMessage(w)));invokeRestart("muffleWarning")}),
        error=function(e){note<<-unique(c(note,conditionMessage(e)));NULL})
      if(!is.null(fit))values<-tryCatch(as.numeric(predict(fit,
        newdata=data.frame(Probability=grid))),error=function(e)NULL)
    }
    if(is.null(values)||any(!is.finite(values))) {
      b<-bins[bins$Set==ss&bins$Model==m,,drop=FALSE]
      grid<-b$MeanPredicted;values<-b$Observed
      method<-if(length(grid)>1L)"Grouped fallback"else"Constant probability"
    }
    j<-j+1L
    curves[[j]]<-data.frame(Set=ss,Model=m,MeanPredicted=grid,Observed=values,Method=method)
    diagnostics[[j]]<-data.frame(Set=ss,Model=m,N=nrow(d),Unique_Probabilities=nd,
      Method=method,LOESS_Span=cfg$loess_span,LOESS_Degree=cfg$loess_degree,
      Display_Grid_N=length(grid),LOESS_Surface="interpolate",
      N_DisplayPoints_Outside_0_1=sum(values<0|values>1),
      Detail=paste(note,collapse=" | "),stringsAsFactors=FALSE)
  }
  list(curves=do.call(rbind,curves),diagnostics=do.call(rbind,diagnostics))
}

pa3_dca_data <- function(pred,thresholds,cfg) {
  do.call(rbind,lapply(PA3_SET_ORDER,function(ss)do.call(rbind,lapply(cfg$models,function(m) {
    d<-pred[pred$Set==ss&pred$Model==m,,drop=FALSE];y<-d$Actual;p<-d$Probability
    prevalence<-mean(y);th<-thresholds$Youden_Threshold[match(m,thresholds$Model)]
    grid<-sort(unique(c(seq(0,.99,by=.005),.5,th)))
    nb<-vapply(grid,function(t)(sum(y==1L&p>=t)-sum(y==0L&p>=t)*t/(1-t))/length(y),numeric(1))
    all<-prevalence-(1-prevalence)*grid/(1-grid)
    data.frame(Set=ss,Model=m,Threshold=grid,Prevalence=prevalence,
      NetBenefit=nb,StandardizedNetBenefit=nb/prevalence,
      TreatAll=all,StandardizedTreatAll=all/prevalence,TreatNone=0,
      AtYouden=abs(grid-th)<1e-12,At0p5=abs(grid-.5)<1e-12)
  }))))
}

pa3_pchip <- function(x,y) {
  # PCHIP slopes (Fritsch-Butland weighted harmonic means), evaluated in base R.
  # Continuous first derivatives, exact node values, no local overshoot.
  # See scipy.interpolate.PchipInterpolator documentation; no Python is required.
  x <- as.numeric(x);y <- as.numeric(y);n <- length(x)
  if(n<2L||length(y)!=n||any(!is.finite(x))||any(!is.finite(y))||any(diff(x)<=0))
    stop("PCHIP requires finite coordinates and strictly increasing x.")
  h <- diff(x);delta <- diff(y)/h
  if(n==2L)return(stats::splinefunH(x,y,rep(delta,2L)))
  slopes <- numeric(n)
  for(i in seq.int(2L,n-1L)) {
    a <- delta[i-1L];b <- delta[i]
    if(a==0||b==0||sign(a)!=sign(b))slopes[i] <- 0 else {
      w1 <- 2*h[i]+h[i-1L];w2 <- h[i]+2*h[i-1L]
      slopes[i] <- (w1+w2)/(w1/a+w2/b)
    }
  }
  edge <- function(h0,h1,d0,d1) {
    m <- ((2*h0+h1)*d0-h0*d1)/(h0+h1)
    if(sign(m)!=sign(d0))0 else if(sign(d0)!=sign(d1)&&abs(m)>3*abs(d0))3*d0 else m
  }
  slopes[1] <- edge(h[1],h[2],delta[1],delta[2])
  slopes[n] <- edge(h[n-1L],h[n-2L],delta[n-1L],delta[n-2L])
  stats::splinefunH(x,y,slopes)
}

pa3_dca_display <- function(dca,cfg) {
  # Coarse reference nodes are genuine frozen-probability NB estimates.
  # Between-node curves are for display only; never substitute them in metric tables.
  node_x <- seq(cfg$dca_xlim[1],cfg$dca_xlim[2],by=cfg$dca_display_step)
  dense_x <- seq(cfg$dca_xlim[1],cfg$dca_xlim[2],length.out=cfg$dca_display_n)
  nodes <- curves <- diagnostics <- list();j <- 0L
  for(ss in PA3_SET_ORDER)for(m in cfg$models) {
    raw <- dca[dca$Set==ss&dca$Model==m,,drop=FALSE]
    if(!nrow(raw)||any(!is.finite(raw$StandardizedNetBenefit)))
      stop(ss,"/",m,"缺少有限原始DCA数据。")
    ix <- vapply(node_x,function(t)which.min(abs(raw$Threshold-t)),integer(1))
    if(any(abs(raw$Threshold[ix]-node_x)>1e-10))
      stop("原始DCA网格未覆盖参考0.05阈值节点。")
    at <- raw[ix,,drop=FALSE];at$Threshold <- node_x
    f <- pa3_pchip(node_x,at$StandardizedNetBenefit)
    y <- as.numeric(f(dense_x))
    if(any(!is.finite(y)))stop("DCA显示插值产生非有限值。")
    prevalence <- at$Prevalence[1]
    # Treat-all is evaluated analytically, not interpolated or smoothed.
    all <- prevalence-(1-prevalence)*dense_x/(1-dense_x)
    j <- j+1L
    nodes[[j]] <- at
    curves[[j]] <- data.frame(Set=ss,Model=m,Threshold=dense_x,Prevalence=prevalence,
      NetBenefit_Display=y*prevalence,StandardizedNetBenefit_Display=y,
      StandardizedTreatAll=all/prevalence,TreatNone=0,
      Display_Method="Cubic Hermite interpolation of exact 0.05-grid NB nodes")
    diagnostics[[j]] <- data.frame(Set=ss,Model=m,Node_N=length(node_x),
      Display_Grid_N=length(dense_x),Node_Step=cfg$dca_display_step,
      Method=cfg$dca_display_method,
      MaxAbsDifference_At_ExactNodes=max(abs(f(node_x)-at$StandardizedNetBenefit)),
      Original_DenseThreshold_N=nrow(raw),stringsAsFactors=FALSE)
  }
  list(nodes=do.call(rbind,nodes),curves=do.call(rbind,curves),
    diagnostics=do.call(rbind,diagnostics))
}

# =============================================================================
# Input, checks and configuration. All names are independent of the old pa.top6.*.
# =============================================================================
pa3_config <- function(result) {
  original<-if(is.list(result$source_model_config))result$source_model_config else result$config
  if(!is.list(original))original<-list()
  opt<-function(k,default)getOption(paste0("pa.tabpfn3.",k),default)
  cfg<-list(models="TabPFN",bootstrap_B=opt("bootstrap_B",2000L),
    bootstrap_seed=opt("seed",if(is.null(original$bootstrap_seed))52006L else original$bootstrap_seed),
    png_dpi=opt("png_dpi",300L),save_png=opt("save_png",TRUE),install_r=opt("install_r",TRUE),
    output_parent=PA3_OUTPUT_PARENT,colors=opt("colors",PA3_COLORS),
    family="sans",loess_span=opt("loess_span",.75),loess_degree=2L,loess_n=501L,
    dca_display_step=.05,dca_display_n=801L,dca_display_method="PCHIP",
    dca_xlim=c(0,.8),dca_ylim=c(-.08,1.04),
    pr_positive_label="Outcome = 1",font_title=14,font_axis=13,font_tick=11,font_legend=10)
  for(nm in c("bootstrap_B","bootstrap_seed","png_dpi"))
    if(!is.numeric(cfg[[nm]])||length(cfg[[nm]])!=1L||!is.finite(cfg[[nm]])||
       cfg[[nm]]!=as.integer(cfg[[nm]]))stop(nm,"须为单个有限整数。")
  if(cfg$bootstrap_B<20L||cfg$png_dpi<72L||cfg$bootstrap_seed<0)
    stop("Bootstrap次数须>=20，PNG分辨率须>=72，随机种子须>=0。")
  for(nm in c("save_png","install_r"))if(!is.logical(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))
    stop(nm,"须为TRUE或FALSE。")
  if(!is.numeric(cfg$loess_span)||length(cfg$loess_span)!=1L||!is.finite(cfg$loess_span)||
     cfg$loess_span<.5||cfg$loess_span>1.5)stop("LOESS span须在0.5..1.5之间。")
  if(!is.character(cfg$output_parent)||length(cfg$output_parent)!=1L||is.na(cfg$output_parent))
    stop("output_parent须为单个目录路径。")
  if(!is.character(cfg$colors)||!all(PA3_SET_ORDER%in%names(cfg$colors)))
    stop("colors须为按Training、Validation、Prospective命名的颜色向量。")
  cfg$colors<-cfg$colors[PA3_SET_ORDER]
  tryCatch(grDevices::col2rgb(cfg$colors),error=function(e)stop("颜色代码无效。"))
  for(nm in c("cv_k","cv_repeats"))if(!is.null(original[[nm]])&&
    original[[nm]]!=if(nm=="cv_k")5L else 20L)stop("原分析应为5折×20次CV，请核对输入。")
  if(!is.null(original$tabpfn_version)&&!identical(original$tabpfn_version,"V2"))
    stop("所选结果记录的TabPFN并非本研究V2模型。")
  if(!is.null(original$tabpfn_package_version)&&!identical(as.character(original$tabpfn_package_version),"9.1.0"))
    stop("所选结果记录的tabpfn软件包不是原研究9.1.0，请核对来源。")
  cfg
}

pa3_require <- function(cfg) {
  pkgs<-c("pROC","PRROC")
  missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)&&cfg$install_r)utils::install.packages(missing,repos="https://cloud.r-project.org")
  missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing))stop("请先安装R包：",paste(missing,collapse=", "))
  invisible(TRUE)
}

pa3_is_result <- function(x) {
  is.list(x)&&is.data.frame(x$predictions)&&is.data.frame(x$thresholds)&&
    all(c("Set","Model","SourceRow","Actual","Probability")%in%names(x$predictions))&&
    all(PA3_SET_ORDER%in%as.character(x$predictions$Set))&&
    "TabPFN"%in%as.character(x$predictions$Model)
}

pa3_read_csv_folder <- function(folder) {
  read_one<-function(names,required=TRUE) {
    paths<-file.path(folder,names);paths<-paths[file.exists(paths)]
    if(!length(paths)) {
      if(required)stop("同目录缺少：",paste(names,collapse=" 或 "))
      return(NULL)
    }
    utils::read.csv(paths[1],check.names=FALSE,stringsAsFactors=FALSE,fileEncoding="UTF-8-BOM")
  }
  list(predictions=read_one("All_TrainingCV_Validation_Prospective_Predictions.csv"),
    cv_predictions=read_one("Training_SelectedParams_RepeatedCV_RawPredictions.csv"),
    thresholds=read_one("Model_Youden_Thresholds_From_TrainingCV.csv"),
    metrics=read_one(c("Performance_Youden_And_0p5_All18_AllCohorts.csv",
                      "Performance_Youden_And_0p5_All17_AllCohorts.csv"),FALSE),
    config=if(file.exists(file.path(folder,"Run_config.rds")))readRDS(file.path(folder,"Run_config.rds"))else list(),
    output_dir=folder)
}

pa3_load_input <- function(input=NULL,envir=.GlobalEnv) {
  if(is.null(input)||identical(input,"")) {
    for(nm in c("PA18_RESULTS","PA17_RESULTS","PA_TOP6_RESULTS","PA_TOP9_RESULTS","PA_TABPFN_3COHORT_RESULTS")) {
      if(exists(nm,envir=envir,inherits=FALSE)) {
        x<-get(nm,envir=envir)
        if(pa3_is_result(x))return(list(result=x,origin=paste0("In-memory ",nm)))
      }
    }
    if(!interactive())stop("请用options(pa.tabpfn3.input='主分析完整结果RDS路径')指定输入。")
    message("请选择主分析完整结果RDS（含三队列预测、原始CV预测、训练Youden阈值），或主分析三队列预测CSV。")
    input<-file.choose()
  }
  if(is.list(input)) {
    if(!pa3_is_result(input))stop("输入list不含本研究TabPFN三队列预测和阈值表。")
    return(list(result=input,origin="Explicit result object"))
  }
  if(!is.character(input)||length(input)!=1L||is.na(input)||!nzchar(input))stop("输入路径无效。")
  path<-normalizePath(path.expand(input),mustWork=TRUE)
  if(dir.exists(path)) {
    if(file.exists(file.path(path,"All_TrainingCV_Validation_Prospective_Predictions.csv"))) {
      x<-pa3_read_csv_folder(path)
    } else {
      candidates<-file.path(path,c("PA_TabPFN_ThreeCohorts_Combined_Performance_Complete.rds",
                                    "PA_Top6_ThreeCohorts_ReferencePlots_Complete.rds"))
      candidates<-candidates[file.exists(candidates)]
      if(!length(candidates))stop("目录内未找到主分析三队列预测CSV或支持的完整绘图RDS，请直接指定主分析完整RDS。")
      path<-candidates[1];x<-readRDS(path)
    }
  } else if(grepl("\\.rds$",path,ignore.case=TRUE))x<-readRDS(path)
  else if(basename(path)=="All_TrainingCV_Validation_Prospective_Predictions.csv")x<-pa3_read_csv_folder(dirname(path))
  else stop("请选择主分析完整RDS，或All_TrainingCV_Validation_Prospective_Predictions.csv。")
  if(!pa3_is_result(x))stop("输入不是含TabPFN三队列预测和训练阈值的完整结果。单个模型bundle/SHAP RDS/亚组RDS不可替代。")
  list(result=x,origin=path)
}

pa3_recover_cv <- function(result,origin,envir=.GlobalEnv) {
  if(is.data.frame(result$cv_predictions))return(list(data=result$cv_predictions,origin="Input result$cv_predictions"))
  override<-getOption("pa.tabpfn3.cv_input",NULL)
  if(!is.null(override)) {
    path<-normalizePath(path.expand(override),mustWork=TRUE)
    z<-if(grepl("\\.rds$",path,ignore.case=TRUE))readRDS(path)else
      utils::read.csv(path,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding="UTF-8-BOM")
    if(is.list(z)&&!is.data.frame(z))z<-z$cv_predictions
    if(!is.data.frame(z))stop("cv_input须为原始CV预测CSV，或含cv_predictions的完整RDS。")
    return(list(data=z,origin=path))
  }
  for(nm in c("PA18_RESULTS","PA17_RESULTS"))if(exists(nm,envir=envir,inherits=FALSE)) {
    z<-get(nm,envir=envir)
    if(is.list(z)&&is.data.frame(z$cv_predictions))return(list(data=z$cv_predictions,origin=paste0(nm,"$cv_predictions")))
  }
  previous<-result$source
  if(is.character(previous)&&length(previous)==1L&&file.exists(previous)&&
     grepl("\\.rds$",previous,ignore.case=TRUE)) {
    z<-readRDS(previous)
    if(is.list(z)&&is.data.frame(z$cv_predictions))return(list(data=z$cv_predictions,origin=previous))
  }
  roots<-unique(c(if(file.exists(origin))if(dir.exists(origin))origin else dirname(origin),
    if(is.character(result$output_dir))c(result$output_dir,dirname(result$output_dir)),
    if(is.character(previous)&&length(previous)==1L&&file.exists(previous))
      if(dir.exists(previous))previous else dirname(previous)))
  for(d in roots) {
    f<-file.path(d,"Training_SelectedParams_RepeatedCV_RawPredictions.csv")
    if(file.exists(f))return(list(data=utils::read.csv(f,stringsAsFactors=FALSE,
      check.names=FALSE,fileEncoding="UTF-8-BOM"),origin=f))
  }
  stop("所选绘图RDS未保存原始cv_predictions，且未找到伴随CV文件。请改选主分析完整结果RDS，",
       "或用options(pa.tabpfn3.cv_input='Training_SelectedParams_RepeatedCV_RawPredictions.csv的路径')指定原始CV。")
}

pa3_select <- function(result,cfg,origin,envir=.GlobalEnv) {
  p<-result$predictions
  required<-c("Set","Model","SourceRow","Actual","Probability","N_Repeat")
  if(!all(required%in%names(p)))stop("预测表缺少：",paste(setdiff(required,names(p)),collapse=", "))
  p$Set<-as.character(p$Set);p$Model<-as.character(p$Model)
  p<-p[p$Set%in%PA3_SET_ORDER&p$Model=="TabPFN",,drop=FALSE]
  num<-function(x)suppressWarnings(as.numeric(if(is.factor(x))as.character(x)else x))
  p$Actual<-num(p$Actual);p$N_Repeat<-num(p$N_Repeat)
  p$Probability<-pa3_prob(p$Probability,nrow(p))
  if(is.factor(p$SourceRow))p$SourceRow<-as.character(p$SourceRow)
  p<-p[order(match(p$Set,PA3_SET_ORDER),p$SourceRow),,drop=FALSE]
  th<-result$thresholds
  if(!all(c("Model","Youden_Threshold")%in%names(th)))stop("阈值表缺少Model或Youden_Threshold。")
  th<-th[as.character(th$Model)=="TabPFN",,drop=FALSE]
  if(nrow(th)!=1L)stop("TabPFN训练Youden阈值须恰好一行。")
  th$Youden_Threshold<-num(th$Youden_Threshold)
  if(!is.finite(th$Youden_Threshold)||th$Youden_Threshold<=0||th$Youden_Threshold>=1)
    stop("需要原分析保存的未四舍五入训练OOF Youden阈值，范围须在(0,1)。")
  cv_source<-pa3_recover_cv(result,origin,envir);cv<-cv_source$data
  raw_cols<-c("Model","SourceRow","Repeat","Actual","Probability")
  if(!all(raw_cols%in%names(cv)))stop("原始CV表缺少必要列。")
  cv<-cv[as.character(cv$Model)=="TabPFN",,drop=FALSE]
  cv$Model<-as.character(cv$Model)
  if(is.factor(cv$SourceRow))cv$SourceRow<-as.character(cv$SourceRow)
  cv$Repeat<-num(cv$Repeat);cv$Actual<-num(cv$Actual)
  cv$Probability<-pa3_prob(cv$Probability,nrow(cv))
  audit<-pa3_report_prediction_audit(p,cv,cfg)
  for(ss in PA3_SET_ORDER) {
    d<-p[p$Set==ss,,drop=FALSE]
    if(anyNA(d$Actual)||any(!d$Actual%in%c(0,1))||length(unique(d$Actual))!=2L)
      stop(ss,"须有完整0/1结局且同时包含两类。")
    if(any(!nzchar(d$SourceRow)))stop(ss,"存在空患者索引。")
  }
  if(length(intersect(p$SourceRow[p$Set=="Training"],p$SourceRow[p$Set=="Validation"])))
    stop("Training与Validation的原始开发集SourceRow存在重叠。")
  audit$Events<-vapply(audit$Set,function(ss)sum(p$Actual[p$Set==ss]),numeric(1))
  audit$Prevalence<-audit$Events/audit$N;audit$Raw_CV_Source<-cv_source$origin
  rownames(p)<-NULL;rownames(cv)<-NULL;rownames(th)<-NULL
  list(pred=p,thresholds=th,cv_raw=cv,audit=audit)
}

# ---- 最新CSV、冻结输入及结局标签核对 ------------------------------------------------------
pa3_outcome01 <- function(x) {
  z<-tolower(trimws(as.character(x)));y<-rep(NA_real_,length(z))
  y[z%in%c("0","no","false")]<-0;y[z%in%c("1","yes","true")]<-1
  if(anyNA(y))stop("Result/Actual须为无缺失的0/1或No/Yes。",call.=FALSE)
  y
}

pa3_latest_csv_read <- function(path) {
  for(enc in c("UTF-8-BOM","GB18030","")) {
    warned<-FALSE
    d<-tryCatch(withCallingHandlers(utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
      fileEncoding=enc,na.strings=c("","NA")),warning=function(w){warned<<-TRUE;invokeRestart("muffleWarning")}),
      error=function(e)NULL)
    if(is.data.frame(d)&&ncol(d)>1L&&(!warned||!nzchar(enc)))return(d)
  }
  stop("无法读取最新前瞻CSV：",path,call.=FALSE)
}

pa3_latest_csv_path <- function() {
  p<-getOption("pa.tabpfnsg.pro_csv",getOption("pa.tabpfn3.pro_csv",""))
  if(!is.character(p)||length(p)!=1L||is.na(p))stop("pa.tabpfnsg.pro_csv须为单个CSV路径。",call.=FALSE)
  if(nzchar(p)) {
    p<-path.expand(p)
    if(!file.exists(p))stop("找不到指定的最新前瞻CSV：",p,call.=FALSE)
  } else {
    roots<-unique(c(PA3_OUTPUT_PARENT,if(nzchar(PA3_SCRIPT_FILE))dirname(PA3_SCRIPT_FILE),getwd()))
    names<-c(PA3_LATEST_CSV,"Prospective_58_最新1112.csv",
      "Validation_B_58_最新1112(1).csv","Prospective_58_最新1112(1).csv")
    candidates<-unique(unlist(lapply(names,function(n)file.path(roots,n)),use.names=FALSE))
    candidates<-candidates[file.exists(candidates)]
    if(length(candidates))p<-candidates[1L]else {
      if(!interactive())stop("找不到最新1112 CSV；请设置options(pa.tabpfnsg.pro_csv='/完整路径/Validation_B_58_最新1112.csv')。",call.=FALSE)
      message("请选择最新前瞻CSV：Validation_B_58_最新1112.csv（或Prospective_58_最新1112.csv）。")
      p<-file.choose()
    }
  }
  if(!grepl("\\.csv$",p,ignore.case=TRUE))stop("最新前瞻数据须为CSV文件。",call.=FALSE)
  normalizePath(p,winslash="/",mustWork=TRUE)
}

pa3_model_values <- function(d) {
  if(!all(PA3_FEATURES%in%names(d)))stop("原始数据缺少模型变量：",paste(setdiff(PA3_FEATURES,names(d)),collapse=", "),call.=FALSE)
  x<-d[,PA3_FEATURES,drop=FALSE]
  for(n in PA3_FEATURES) {
    old<-x[[n]];v<-suppressWarnings(as.numeric(as.character(old)))
    if(any(!is.na(old)&nzchar(trimws(as.character(old)))&is.na(v))||any(is.infinite(v)))
      stop("模型变量",n,"含非数值或Inf。",call.=FALSE)
    x[[n]]<-v
  }
  x
}

pa3_confirmed_label_change <- function(sr,old,new) {
  !is.na(sr)&!is.na(old)&!is.na(new)&sr%in%c(39L,42L)&old==0&new==1
}

# 从所选结果、其source链或同一冻结主分析恢复原始7变量，避免仅核对标签就复用不匹配的预测。
pa3_prospective_reference <- function(source,selected,envir=.GlobalEnv) {
  p<-selected$pred[selected$pred$Set=="Prospective",,drop=FALSE]
  seen<-character();failures<-character()
  inspect<-function(z,label,strict=FALSE) {
    if(!is.list(z))return(NULL)
    raw<-if(is.data.frame(z$prospective_input_reference))z$prospective_input_reference else z$prospective_raw
    if(!is.data.frame(raw))return(NULL)
    check<-function() {
      if(nrow(raw)!=58L||anyDuplicated(names(raw))||!pa3_is_result(z))
        stop("参考结果须含58例原始输入及匹配的三队列预测。")
      sr<-if("SourceRow"%in%names(raw))suppressWarnings(as.numeric(as.character(raw$SourceRow)))else seq_len(58L)
      if(anyNA(sr)||anyDuplicated(sr)||!setequal(sr,seq_len(58L)))stop("参考输入SourceRow须为1–58。")
      d<-z$predictions[as.character(z$predictions$Set)=="Prospective"&as.character(z$predictions$Model)=="TabPFN",,drop=FALSE]
      ids<-suppressWarnings(as.numeric(as.character(d$SourceRow)))
      if(nrow(d)!=58L||anyNA(ids)||anyDuplicated(ids)||!setequal(ids,p$SourceRow))
        stop("参考结果的前瞻患者编号与所选冻结预测不一致。")
      m<-match(as.character(p$SourceRow),as.character(ids))
      if(max(abs(pa3_prob(d$Probability[m],58L)-p$Probability))>1e-12)
        stop("参考结果的前瞻预测概率与所选结果不一致。")
      th<-z$thresholds;th<-th[as.character(th$Model)=="TabPFN",,drop=FALSE]
      if(nrow(th)!=1L||!is.finite(as.numeric(as.character(th$Youden_Threshold)))||
         abs(as.numeric(as.character(th$Youden_Threshold))-selected$thresholds$Youden_Threshold)>1e-12)
        stop("参考结果与所选结果的训练Youden阈值不一致。")
      x<-pa3_model_values(raw)
      x<-cbind(data.frame(SourceRow=sr),x);x<-x[match(as.numeric(p$SourceRow),sr),,drop=FALSE]
      rownames(x)<-NULL
      list(data=x,labels=pa3_outcome01(d$Actual[m]),origin=label)
    }
    tryCatch(check(),error=function(e) {
      if(strict)stop(label,"：",conditionMessage(e),call.=FALSE)
      failures<<-c(failures,paste(label,conditionMessage(e)));NULL
    })
  }
  walk<-function(z,label,depth=0L) {
    ref<-inspect(z,label,strict=TRUE)
    if(!is.null(ref))return(ref)
    if(depth>=5L||!is.list(z))return(NULL)
    paths<-unique(c(if(is.character(z$source))z$source,
      if(is.list(z$sources)&&is.character(z$sources$result))z$sources$result))
    paths<-paths[!is.na(paths)&nzchar(paths)&grepl("\\.rds$",paths,ignore.case=TRUE)]
    for(path in paths)if(file.exists(path)) {
      path<-normalizePath(path,winslash="/",mustWork=TRUE)
      if(path%in%seen)next
      seen<<-c(seen,path);q<-tryCatch(readRDS(path),error=function(e)NULL)
      ref<-walk(q,path,depth+1L);if(!is.null(ref))return(ref)
    }
    NULL
  }
  explicit<-getOption("pa.tabpfnsg.reference_input",getOption("pa.tabpfn3.reference_input",NULL))
  if(!is.null(explicit)&&!identical(explicit,"")) {
    if(is.list(explicit))ref<-walk(explicit,"Explicit frozen reference object")else {
      if(!is.character(explicit)||length(explicit)!=1L||is.na(explicit)||!file.exists(path.expand(explicit)))
        stop("找不到pa.tabpfnsg.reference_input指定的冻结主分析RDS。",call.=FALSE)
      path<-normalizePath(path.expand(explicit),winslash="/",mustWork=TRUE);seen<-c(seen,path)
      ref<-walk(readRDS(path),path)
    }
    if(is.null(ref))stop("指定的参考结果未保存前瞻58例原始7变量。",call.=FALSE)
    return(ref)
  }
  ref<-walk(source$result,source$origin);if(!is.null(ref))return(ref)
  for(n in c("PA17_RESULTS","PA18_RESULTS","PA_TABPFN_3COHORT_RESULTS","PA_TABPFN_3COHORT_SUBGROUP_RESULTS"))
    if(exists(n,envir=envir,inherits=FALSE)) {
      z<-get(n,envir=envir,inherits=FALSE);ref<-inspect(z,paste0("In-memory ",n))
      if(!is.null(ref))return(ref)
    }
  path<-file.path(PA3_OUTPUT_PARENT,"PA29_Top7_17Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1015",
    "PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
  if(file.exists(path)) {
    z<-readRDS(path);ref<-inspect(z,path)
    if(!is.null(ref))return(ref)
  }
  if(!interactive())stop("所选绘图RDS未保存原始7变量，且原source路径不可用。请设置pa.tabpfnsg.reference_input为匹配的原主分析完整RDS，以核对58例输入。",call.=FALSE)
  message("请选择匹配的原主分析完整RDS（含prospective_raw、三队列预测及阈值），用于核对7个模型输入。")
  path<-normalizePath(file.choose(),winslash="/",mustWork=TRUE);ref<-walk(readRDS(path),path)
  if(is.null(ref))stop("所选参考RDS未保存前瞻58例的原始7变量。",call.=FALSE)
  ref
}

pa3_refresh_prospective <- function(source,selected,envir=.GlobalEnv) {
  path<-pa3_latest_csv_path();hash<-unname(tools::md5sum(path));P<-pa3_latest_csv_read(path)
  if(!identical(hash,unname(tools::md5sum(path))))stop("读取期间CSV发生变化，请重新运行。",call.=FALSE)
  if(nrow(P)!=58L||anyDuplicated(names(P))||!all(c("Result",PA3_FEATURES)%in%names(P)))
    stop("最新CSV须有58个数据行、Result及全部7个模型变量，列名不能重复。",call.=FALSE)
  p<-selected$pred;ii<-which(p$Set=="Prospective");d<-p[ii,,drop=FALSE]
  sr<-suppressWarnings(as.numeric(as.character(d$SourceRow)))
  if(anyNA(sr)||anyDuplicated(sr)||!setequal(sr,seq_len(58L)))
    stop("前瞻SourceRow须对应最新CSV的数据行1–58，不能使用按预测概率排序的Rank。",call.=FALSE)
  y<-pa3_outcome01(P$Result)[sr]
  if(any(y[match(c(39L,42L),sr)]!=1))stop("39、42号Result尚未修正为1，请选择最新1112 CSV。",call.=FALSE)
  old<-pa3_outcome01(d$Actual);original<-old
  previous<-source$result$outcome_audit
  if(is.data.frame(previous)&&all(c("SourceRow","Actual_Original_Cache")%in%names(previous))) {
    m<-match(sr,previous$SourceRow)
    if(anyNA(m)||anyDuplicated(previous$SourceRow))stop("既有结局核对表的患者编号不完整或重复。",call.=FALSE)
    original<-pa3_outcome01(previous$Actual_Original_Cache[m])
  }
  check<-function(yy,label) {
    bad<-which(yy!=y&!pa3_confirmed_label_change(sr,yy,y))
    if(length(bad))stop(label,"与最新CSV的Result不一致（SourceRow ",paste(sr[bad],collapse=", "),
      "）。仅允许39、42号已确认的0→1修正，请核对患者顺序及数据版本。",call.=FALSE)
  }
  check(old,"绘图缓存标签");check(original,"原标签记录")
  ref<-pa3_prospective_reference(source,selected,envir);check(ref$labels,"冻结参考标签")
  xx<-as.matrix(pa3_model_values(P[sr,,drop=FALSE]));yy<-as.matrix(ref$data[,PA3_FEATURES,drop=FALSE])
  same<-(is.na(xx)&is.na(yy))|(!is.na(xx)&!is.na(yy)&abs(xx-yy)<=1e-6)
  input_audit<-data.frame(SourceRow=rep(sr,each=7L),Feature=rep(PA3_FEATURES,times=58L),
    Latest_CSV_Value=as.vector(t(xx)),Frozen_Reference_Value=as.vector(t(yy)),
    Match=as.vector(t(same)),Reference_Source=ref$origin,stringsAsFactors=FALSE)
  bad<-which(!input_audit$Match)
  if(length(bad))stop("最新CSV的7个模型输入与冻结记录不一致：",
    paste(head(sprintf("SourceRow %d: %s",input_audit$SourceRow[bad],input_audit$Feature[bad]),12L),collapse="；"),
    "。请核对行顺序；输入确有修改时需先重新生成预测，不能复用旧概率。",call.=FALSE)
  t<-selected$thresholds$Youden_Threshold
  category<-function(yy)ifelse(d$Probability>=t,ifelse(yy==1,"TP","FP"),ifelse(yy==1,"FN","TN"))
  audit<-data.frame(SourceRow=sr,Actual_Cached=old,Actual_Original_Cache=original,
    Actual_Frozen_Reference=ref$labels,Actual_Latest_CSV=y,Probability_Frozen=d$Probability,
    Category_Cached=category(old),Category_Latest=category(y),
    Outcome_Updated=old!=y|original!=y|ref$labels!=y,Latest_CSV=path,Latest_CSV_MD5=hash,stringsAsFactors=FALSE)
  audit<-audit[order(audit$SourceRow),,drop=FALSE];rownames(audit)<-NULL
  p$Actual[ii]<-y;selected$pred<-p
  selected$audit$Events<-vapply(selected$audit$Set,function(s)sum(p$Actual[p$Set==s]),numeric(1))
  selected$audit$Prevalence<-selected$audit$Events/selected$audit$N
  reference<-ref$data[order(ref$data$SourceRow),,drop=FALSE];rownames(reference)<-NULL
  message("最新前瞻结局已核对：Result=1 ",sum(y==1),"例，Result=0 ",sum(y==0),"例；406个模型输入匹配，冻结概率及阈值保留。")
  list(selected=selected,file=path,md5=hash,audit=audit,changes=audit[audit$Outcome_Updated,,drop=FALSE],
    input_audit=input_audit,reference=reference,reference_source=ref$origin)
}

pa3_bind_frames <- function(a,b) {
  if(is.null(a))return(b)
  if(is.null(b))return(a)
  fields<-union(names(a),names(b))
  for(n in setdiff(fields,names(a)))a[[n]]<-rep(NA,nrow(a))
  for(n in setdiff(fields,names(b)))b[[n]]<-rep(NA,nrow(b))
  out<-rbind(a[,fields,drop=FALSE],b[,fields,drop=FALSE]);rownames(out)<-NULL;out
}

pa3_outcome_metadata <- function(prepared) {
  u<-prepared$outcome_update
  list(outcome_source=u$file,outcome_source_md5=u$md5,outcome_audit=u$audit,outcome_changes=u$changes,
    model_input_audit=u$input_audit,prospective_input_reference=u$reference,prospective_reference_source=u$reference_source)
}

pa3_outcome_notes <- function(u) {
  c(paste("Outcome CSV:",u$file),paste("Outcome CSV MD5:",u$md5),
    sprintf("Latest prospective outcomes: Yes=%d; No=%d; SourceRow 39 and 42 are both Yes.",
      sum(u$audit$Actual_Latest_CSV==1),sum(u$audit$Actual_Latest_CSV==0)),
    paste("Historical outcome corrections (SourceRow):",paste(u$audit$SourceRow[u$audit$Outcome_Updated],collapse=", ")),
    paste("Frozen seven-feature reference:",u$reference_source),
    "All 406 prospective model-input values were checked against the frozen reference.",
    "Prospective performance, PR intervals, calibration and DCA use the latest outcomes; original probabilities and cutoff are retained.",
    "Prospective CIs use patient resampling of fixed predictions, not new TabPFN training/bootstrap fits.")
}

pa3_write_outcome_audit <- function(prepared,out) {
  u<-prepared$outcome_update
  save<-function(d,name)utils::write.csv(d,file.path(out,"tables",name),row.names=FALSE,na="NA",fileEncoding="UTF-8")
  save(u$audit,"Prospective58_Outcome_Label_Audit.csv");save(u$changes,"Prospective58_Outcome_Label_Changes.csv")
  save(u$input_audit,"Prospective58_Seven_Model_Input_Check.csv")
  utils::write.csv(u$reference,file.path(out,"data","Prospective58_Frozen_Seven_Model_Inputs.csv"),
    row.names=FALSE,na="NA",fileEncoding="UTF-8")
}

pa3_new_dir <- function(parent) {
  dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(parent))stop("无法创建输出父目录：",parent)
  prefix<-file.path(parent,paste0("TabPFN_ThreeCohorts_Combined_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  out<-prefix;i<-1L
  while(file.exists(out)){i<-i+1L;out<-paste0(prefix,"_",i)}
  if(!dir.create(out))stop("无法创建新输出目录：",out)
  normalizePath(out,mustWork=TRUE)
}

# =============================================================================
# Same plotting window for the three cohorts; every curve is grouped by Set.
# =============================================================================
pa3_performance_long <- function(metrics,rule) {
  d<-metrics[metrics$ThresholdRule==rule,,drop=FALSE]
  keys<-c("Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score")
  z<-do.call(rbind,lapply(keys,function(k)data.frame(Set=d$Set,Metric=k,Value=d[[k]],
    ThresholdRule=rule,Threshold=d$Threshold)))
  z$Metric<-factor(z$Metric,levels=keys)
  z$Undefined<-!is.finite(z$Value);rownames(z)<-NULL;z
}

pa3_summary_long <- function(metrics,pr) {
  d<-metrics[metrics$ThresholdRule=="Youden",,drop=FALSE]
  pp<-pr$summary[match(d$Set,pr$summary$Set),,drop=FALSE]
  keys<-c("AUROC","AUPRC","1 - Brier","ABscore")
  values<-list(d$AUC,pp$AUPRC,1-d$Brier,d$ABscore)
  lows<-list(d$AUC_low,pp$AUPRC_Lower,1-d$Brier_Upper,d$ABscore_Lower)
  highs<-list(d$AUC_high,pp$AUPRC_Upper,1-d$Brier_Lower,d$ABscore_Upper)
  z<-do.call(rbind,lapply(seq_along(keys),function(i)data.frame(Set=d$Set,Model="TabPFN",N=d$N,
    Metric=keys[i],Value=values[[i]],Lower=lows[[i]],Upper=highs[[i]])))
  z$Metric<-factor(z$Metric,levels=keys)
  z$X<-as.integer(z$Metric)+c(Training=-.18,Validation=0,Prospective=.18)[z$Set]
  z$CI_Method<-ifelse(z$Metric=="AUROC","DeLong 95% CI","Patient-bootstrap percentile 95% CI")
  rownames(z)<-NULL;z
}

# =============================================================================
# PPT-matched plotting: base graphics for exact in-panel legends and DCA axes.
# Panels A/B/C/E have square drawing regions; D includes its lower axis in the same height budget.
# =============================================================================
pa3_labels <- function()setNames(PA3_SET_ORDER,PA3_SET_ORDER)

pa3_panel_setup <- function(cfg,frame=NULL) {
  if(!is.null(frame))par(fig=frame$fig,new=isTRUE(frame$new))
  par(mar=c(7.2,4.8,1.60,.95),mgp=c(2.7,.9,0),family=cfg$family,
      cex=1,cex.axis=.85,cex.lab=1,font.lab=1,las=0,
      xaxs="i",yaxs="i",pty="s",xpd=FALSE)
  if(!is.null(frame)) {
    par(pty=if(is.null(frame$pty))"s"else frame$pty)
    par(mai=frame$mai,mgp=c(2.1,.75,0))
  }
}

pa3_panel_tag <- function(tag=NULL,y_offset_inch=NULL) {
  if(is.null(tag)||!nzchar(tag))return(invisible(NULL))
  u<-par("usr")
  y_offset<-if(is.null(y_offset_inch)).012*diff(u[3:4])else
    y_offset_inch*diff(u[3:4])/par("pin")[2]
  text(u[1]-.035*diff(u[1:2]),u[4]+y_offset,
       labels=tag,adj=c(0,0),font=2,cex=1.15,xpd=NA)
  invisible(NULL)
}

pa3_ticks01 <- function() {
  axis(1,at=seq(0,1,.2),labels=sprintf("%.1f",seq(0,1,.2)))
  axis(2,at=seq(0,1,.2),labels=sprintf("%.1f",seq(0,1,.2)))
}

pa3_inside_legend <- function(where,labels,cfg,title=NULL,colors=cfg$colors[PA3_SET_ORDER],
                              lty=rep(1,length(labels)),lwd=rep(1.8,length(labels)),
                              cex=.65,white=FALSE,inset=c(.008,.012)) {
  legend(where,legend=labels,title=title,title.adj=0,title.font=2,
    col=colors,lty=lty,lwd=lwd,bty=if(white)"o"else"n",box.col=NA,
    bg=if(white)"white"else NA,cex=cex,y.intersp=1.04,x.intersp=.65,
    seg.len=1.6,inset=inset)
}

pa3_roc_plot <- function(roc,metrics,cfg) {
  force(roc);force(metrics);force(cfg)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    plot(NA_real_,NA_real_,xlim=c(-.04,1.04),ylim=c(-.04,1.04),axes=FALSE,
      xlab="1 - Specificity",ylab="Sensitivity")
    pa3_ticks01();box(lwd=.8);abline(0,1,col="grey70",lwd=.8)
    for(ss in PA3_SET_ORDER) {
      z<-roc[roc$Set==ss,,drop=FALSE]
      lines(z$FPR,z$Sensitivity,col=cfg$colors[ss],lwd=1.8)
    }
    d<-metrics[metrics$ThresholdRule=="Youden",,drop=FALSE]
    d<-d[match(PA3_SET_ORDER,d$Set),,drop=FALSE]
    lab<-sprintf("%s: AUC = %.3f [%.3f-%.3f]",pa3_labels()[d$Set],d$AUC,d$AUC_low,d$AUC_high)
    pa3_inside_legend("bottomright",lab,cfg,cex=.65)
    pa3_panel_tag(tag)
  }
}

pa3_calibration_plot <- function(smooth,bins,metrics,cfg,grouped=FALSE) {
  force(smooth);force(bins);force(metrics);force(cfg);force(grouped)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    plot(NA_real_,NA_real_,xlim=c(-.04,1.04),ylim=c(-.04,1.04),axes=FALSE,
      xlab="Predicted Probability",ylab="Observed Proportion")
    # Match the light major/minor grid and open frame in the reference PPT.
    abline(v=seq(0,1,.05),h=seq(0,1,.05),col="#F3F3F3",lwd=1.1)
    abline(v=seq(0,1,.1),h=seq(0,1,.1),col="#E8E8E8",lwd=1.5)
    axis(1,at=seq(0,1,.1),labels=sprintf("%.1f",seq(0,1,.1)),tick=FALSE,col.axis="grey30",las=1)
    axis(2,at=seq(0,1,.1),labels=sprintf("%.1f",seq(0,1,.1)),tick=FALSE,col.axis="grey30",las=1)
    abline(0,1,lty=2,lwd=3.0,col="black")
    d<-if(grouped)bins else smooth$curves
    for(ss in PA3_SET_ORDER) {
      z<-d[d$Set==ss,,drop=FALSE]
      if(!grouped)z$Observed[!is.finite(z$Observed)|z$Observed<0|z$Observed>1]<-NA_real_
      lines(z$MeanPredicted,z$Observed,col=cfg$colors[ss],lwd=3.8)
      if(grouped) {
        arrows(z$MeanPredicted,z$Observed_Lower,z$MeanPredicted,z$Observed_Upper,
          angle=90,code=3,length=.035,col=cfg$colors[ss],lwd=.8)
        points(z$MeanPredicted,z$Observed,pch=16,col=cfg$colors[ss],cex=.8)
      } else if(sum(is.finite(z$Observed))==1L) {
        points(z$MeanPredicted,z$Observed,pch=16,col=cfg$colors[ss],cex=.8)
      }
    }
    met<-metrics[metrics$ThresholdRule=="Youden",,drop=FALSE]
    met<-met[match(PA3_SET_ORDER,met$Set),,drop=FALSE]
    lab<-sprintf("%s: B=%.3f [%.3f-%.3f]",pa3_labels()[met$Set],
      met$Brier,met$Brier_Lower,met$Brier_Upper)
    pa3_inside_legend("bottomright",lab,cfg,title="Brier [95% CI]",white=TRUE,
      lwd=rep(3,3),cex=.65)
    pa3_panel_tag(tag)
  }
}

pa3_dca_plot <- function(display,cfg,standardized=TRUE) {
  force(display);force(cfg);force(standardized)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    plot(NA_real_,NA_real_,xlim=cfg$dca_xlim,ylim=cfg$dca_ylim,axes=FALSE,
      xlab="Threshold probability",ylab=if(standardized)"Standardized Net Benefit"else"Net Benefit")
    abline(v=seq(0,.8,.2),h=seq(0,1,.2),col="#ECECEC",lwd=.8)
    for(i in seq_along(PA3_SET_ORDER)) {
      z<-display$curves[display$curves$Set==PA3_SET_ORDER[i],,drop=FALSE]
      all<-if(standardized)z$StandardizedTreatAll else z$StandardizedTreatAll*z$Prevalence
      lines(z$Threshold,all,col="grey60",lty=i+1L,lwd=.9)
    }
    abline(h=0,col="black",lwd=.8)
    for(ss in PA3_SET_ORDER) {
      z<-display$curves[display$curves$Set==ss,,drop=FALSE]
      v<-if(standardized)z$StandardizedNetBenefit_Display else z$NetBenefit_Display
      lines(z$Threshold,v,col=cfg$colors[ss],lwd=2)
    }
    axis(1,at=seq(0,.8,.2),labels=sprintf("%.1f",seq(0,.8,.2)))
    axis(2,at=seq(0,1,.2),labels=sprintf("%.1f",seq(0,1,.2)))
    # Same two lower parallel axes as the PPT. pt = C/(C+B).
    axis(1,at=c(1/101,1/6,1/3,9/19,5/8,4/5),
      labels=c("1:100","1:5","1:2","9:10","5:3","4:1"),line=4.25,cex.axis=.83)
    mtext("Cost:Benefit Ratio",side=1,line=6,cex=.90)
    lab<-c(pa3_labels(),paste0("Treat all: ",PA3_SET_ORDER),"Treat none")
    pa3_inside_legend("bottomleft",lab,cfg,
      colors=c(unname(cfg$colors[PA3_SET_ORDER]),rep("grey60",3),"black"),
      lty=c(1,1,1,2,3,4,1),lwd=c(2,2,2,.9,.9,.9,.8),cex=.65,inset=c(.01,.065))
    pa3_panel_tag(tag,y_offset_inch=if(is.null(frame))NULL else frame$tag_y_offset_inch)
  }
}

# Display only: remove an artificial (0,0) endpoint and interpolation before
# the first observed positive-recall threshold. Curves without this artifact
# retain every original coordinate; never force Precision=1.
pa3_pr_display_coordinates <- function(d,empirical) {
  needed<-c("Recall","Precision")
  if(!is.data.frame(d)||!all(needed%in%names(d))||
     !is.data.frame(empirical)||!all(needed%in%names(empirical)))
    stop("PR绘图需要原PRROC曲线及对应患者的经验PR坐标。")
  r<-as.numeric(d$Recall);p<-as.numeric(d$Precision)
  observed<-empirical$Recall[is.finite(empirical$Recall)&empirical$Recall>0]
  if(!length(observed))stop("PR经验坐标缺少实际阳性召回点。")
  minimum<-min(observed)
  finite<-is.finite(r)&is.finite(p)
  if(any(r[finite]< -1e-10|r[finite]>1+1e-10|p[finite]< -1e-10|p[finite]>1+1e-10))
    stop("PR绘图坐标必须位于[0,1]。")
  artifact<-any(finite&abs(r)<=1e-12&abs(p)<=1e-12)
  keep<-if(artifact)finite&r>0&r>=minimum-1e-12 else finite
  d[keep,,drop=FALSE]
}

pa3_pr_plot <- function(pr,cfg,pred=NULL) {
  force(pr);force(cfg);force(pred)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    plot(NA_real_,NA_real_,xlim=c(-.04,1.04),ylim=c(-.04,1.04),axes=FALSE,
      xlab="Recall (Sensitivity)",ylab="Precision (PPV)")
    pa3_ticks01();box(lwd=.8)
    for(ss in PA3_SET_ORDER) {
      base<-pr$prevalence$Event_Prevalence[match(ss,pr$prevalence$Set)]
      abline(h=base,col=cfg$colors[ss],lty=2,lwd=.9)
    }
    for(ss in PA3_SET_ORDER) {
      d<-pr$curves[pr$curves$Set==ss,,drop=FALSE]
      d<-d[order(d$Point_Index),,drop=FALSE]
      empirical<-if(is.data.frame(pred)) {
        z<-pred[pred$Set==ss,,drop=FALSE]
        pa3_pr_coordinates_one(z$Actual,z$Probability)
      } else {
        z<-if(is.data.frame(pr$coordinates))pr$coordinates else pr$empirical
        if(!is.data.frame(z)||!"Set"%in%names(z))
          stop("PR修正绘图需要原冻结预测或经验PR坐标。")
        z[z$Set==ss,,drop=FALSE]
      }
      d<-pa3_pr_display_coordinates(d,empirical)
      lines(d$Recall,d$Precision,col=cfg$colors[ss],lwd=1.8)
    }
    d<-pr$summary[match(PA3_SET_ORDER,pr$summary$Set),,drop=FALSE]
    lab<-sprintf("%s: AUPRC = %.3f [%.3f-%.3f]",pa3_labels()[d$Set],
      d$AUPRC,d$AUPRC_Lower,d$AUPRC_Upper)
    baseline<-pr$prevalence$Event_Prevalence[match(PA3_SET_ORDER,pr$prevalence$Set)]
    lab<-c(lab,sprintf("%s baseline = %.3f",PA3_SET_ORDER,baseline))
    pa3_inside_legend("bottomright",lab,cfg,colors=rep(unname(cfg$colors[PA3_SET_ORDER]),2),
      lty=c(1,1,1,2,2,2),lwd=c(1.8,1.8,1.8,.9,.9,.9),cex=.62)
    pa3_panel_tag(tag)
  }
}

pa3_performance_plot <- function(metrics,thresholds,cfg,rule="Youden") {
  force(metrics);force(thresholds);force(cfg);force(rule)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    z<-pa3_performance_long(metrics,rule)
    finite<-z$Value[is.finite(z$Value)]
    lower<-if(length(finite))max(0,min(.5,floor((min(finite)-.04)*10)/10))else 0
    lim<-if(rule=="Youden")c(.65,1.00)else c(lower,1.02)
    ticks<-if(rule=="Youden")seq(.65,1,.05)else seq(0,1,.1)
    ticks<-ticks[ticks>=lim[1]&ticks<=lim[2]]
    keys<-levels(z$Metric)
    plot(NA_real_,NA_real_,xlim=c(.6,6.4),ylim=lim,axes=FALSE,
      xlab="",ylab="Performance Value")
    abline(v=1:6,h=ticks,col="#E8E8E8",lwd=1.5)
    labels<-if(rule=="Youden")sprintf("%.2f",ticks)else sprintf("%.1f",ticks)
    axis(2,at=ticks,labels=labels,tick=FALSE,col.axis="grey30",las=1)
    axis(1,at=1:6,labels=c("Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score"),
      tick=FALSE,font=2,cex.axis=if(is.null(frame)).75 else .70,col.axis="grey30",las=1,
      gap.axis=if(is.null(frame))1 else 0)
    for(ss in PA3_SET_ORDER) {
      d<-z[z$Set==ss,,drop=FALSE];d<-d[match(keys,as.character(d$Metric)),,drop=FALSE]
      # Coordinate clipping only: retain original finite values and NA gaps.
      lines(1:6,d$Value,col=cfg$colors[ss],lwd=3.0)
      points(1:6,d$Value,col=cfg$colors[ss],pch=16,cex=1.65)
    }
    pa3_inside_legend("bottomleft",pa3_labels(),cfg,lwd=rep(3,3),cex=.68,
      white=TRUE,inset=c(.012,.035))
    pa3_panel_tag(tag)
  }
}

pa3_summary_plot <- function(z,cfg) {
  force(z);force(cfg)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    finite<-c(z$Value,z$Lower,z$Upper);finite<-finite[is.finite(finite)]
    low<-max(0,min(.5,floor((min(finite)-.03)*10)/10))
    plot(NA_real_,NA_real_,xlim=c(.55,4.45),ylim=c(low,1.02),axes=FALSE,
      xlab="",ylab="Estimate (95% CI)")
    abline(v=1:4,h=seq(0,1,.1),col="#E8E8E8",lwd=.8)
    axis(1,at=1:4,labels=levels(z$Metric),cex.axis=.85)
    axis(2,at=seq(0,1,.1),labels=sprintf("%.1f",seq(0,1,.1)),las=1)
    box(lwd=.8)
    for(ss in PA3_SET_ORDER) {
      d<-z[z$Set==ss,,drop=FALSE]
      arrows(d$X,d$Lower,d$X,d$Upper,angle=90,code=3,length=.045,col=cfg$colors[ss],lwd=1.1)
      points(d$X,d$Value,pch=16,cex=.9,col=cfg$colors[ss])
    }
    pa3_inside_legend("bottomleft",pa3_labels(),cfg,white=TRUE,cex=.68)
    pa3_panel_tag(tag)
  }
}

pa3_combined_geometry <- function() {
  # Previous: each 6.8 x 7.1 inch cell, 12pt base text, square plot region.
  # Keep A/B/C/E squares and the total figure unchanged; fit both DCA axes inside D's cell.
  previous_side<-min(6.8-.2*(4.8+.95),7.1-.2*(7.2+1.60))
  side<-previous_side*2/3
  mai<-c(.75,.76,.28,.15) # bottom, left, top, right, in inches
  cell_width<-side+sum(mai[c(2,4)])
  cell_height<-side+sum(mai[c(1,3)])
  width<-4*cell_width;height<-2*cell_height
  frames<-lapply(seq_len(5L),function(i) {
    column<-if(i<=4L)i else 1L
    row<-if(i<=4L)1L else 2L
    margins<-mai
    # The Cost:Benefit title at line 6 replaces the primary title's line-2.1
    # position in the total height budget. 12pt base graphics uses 0.2 inch per line.
    # Allocate that difference below DCA by shortening only its plotting region.
    if(i==4L)margins[1]<-mai[1]+.2*(6-2.1)
    left<-(column-1)*cell_width
    top<-height-(row-1)*cell_height
    bottom<-top-cell_height
    bounds<-pmax(0,pmin(1,c(left/width,(left+cell_width)/width,bottom/height,top/height)))
    list(fig=bounds,
      mai=margins,pty=if(i==4L)"m"else"s",
      tag_y_offset_inch=.012*side,new=i>1L)
  })
  list(previous_side=previous_side,side=side,scale=2/3,
    width=width,height=height,frames=frames,
    horizontal_gap=sum(mai[c(2,4)]),vertical_gap=sum(mai[c(1,3)]))
}

pa3_combined_plot <- function(plots,geometry=pa3_combined_geometry()) {
  # A=old A; B=old B; C=old E; D=old C; E=old D. Old F is excluded.
  panels<-plots[c("ROC","Calibration","PR","DCA","Performance_Youden")]
  force(panels);force(geometry)
  function(tag=NULL) {
    layout(1)
    par(oma=c(0,0,0,0))
    for(i in seq_along(panels))panels[[i]](tag=LETTERS[i],frame=geometry$frames[[i]])
    invisible(NULL)
  }
}

pa3_save_plot <- function(plot,stem,cfg,width=6.8,height=7.1,type=stem) {
  if(!is.function(plot))stop("作图对象应为无标题的绘图函数。")
  tmpdir<-file.path(cfg$output_dir,".graphics_tmp");dir.create(tmpdir,showWarnings=FALSE)
  save_one<-function(ext) {
    temporary<-tempfile("plot_",tmpdir,fileext=paste0(".",ext))
    on.exit(unlink(temporary),add=TRUE)
    if(ext=="pdf")grDevices::pdf(temporary,width=width,height=height,family="Helvetica",
      pointsize=12,useDingbats=FALSE,bg="white")
    else grDevices::png(temporary,width=width,height=height,units="in",res=cfg$png_dpi,
      pointsize=12,bg="white")
    tryCatch(plot(),finally=grDevices::dev.off())
    if(!file.exists(temporary)||file.info(temporary)$size<100L)stop("图像保存失败：",stem)
    target<-file.path(cfg$output_dir,"figures",paste0(stem,".",ext))
    if(file.exists(target)||!file.rename(temporary,target))stop("未能保存到新文件：",target)
    target
  }
  pdf<-save_one("pdf");png<-if(cfg$save_png)save_one("png")else""
  data.frame(Figure=stem,Type=type,PDF=pdf,PNG=png,Width_Inch=width,Height_Inch=height,
    stringsAsFactors=FALSE)
}


pa3_notes <- function(source,cfg,selected) {
  text<-c("TabPFN V2: Training / Validation / Prospective on the same axes.",
    paste("Input:",source$origin),paste("Output:",cfg$output_dir),
    "Training n=196: means of 20 repeated-CV out-of-fold probabilities per patient, verified from 3920 raw predictions.",
    "This development estimate is not nested CV. Resampling 196 patient means does not capture complete feature-selection/tuning/fitting uncertainty.",
    "Validation n=84 and Prospective n=58: original frozen-model probabilities. No model fitting, refitting or recalibration occurs.",
    "Positive class is Actual=1, unchanged from the source analysis.",
    paste("TabPFN training-OOF Youden cutoff (full precision):",sprintf("%.17g",selected$thresholds$Youden_Threshold)),
    "The original unrounded training cutoff is locked across cohorts. Additional classification estimates use a common cutoff of 0.5.",
    "AUROC, AUPRC, AP, Brier, 1-Brier and ABscore do not depend on the classification cutoff.",
    "AUROC: pROC, levels=c(0,1), direction='<'; plotted AUROC CI is DeLong (AUC_low/AUC_high), not the supplemental bootstrap AUC_Lower/AUC_Upper.",
    "Training/Validation saved metric values/CIs are reused after verification when a compatible table exists; otherwise they use the original fixed-prediction evaluation method. Prospective metrics/CIs are always recomputed using the latest outcomes.",
    paste("Fallback patient-bootstrap B:",cfg$bootstrap_B,"; seed:",cfg$bootstrap_seed),
    "Fallback CIs are ordinary patient-bootstrap percentile intervals. No model, feature-selection step, threshold or clinical data split is refitted.",
    "Bootstrap uses 196, 84 or 58 patient rows in the respective cohort, never the 3920 repeated-CV rows.",
    "AUPRC: PRROC::pr.curve(scores.class0=event probabilities, scores.class1=nonevent probabilities, dg.compute=FALSE)$auc.integral.",
    "AP is separately exported: non-interpolated sum of increments in recall times precision, with exactly tied probabilities entering together.",
    "A PR curve with a (0,0) drawing artifact is displayed from its first observed positive-recall threshold, omitting the zero endpoint and earlier fractional-count interpolation. This display rule does not alter computed AUPRC/AP or their CIs; Precision=1 is never forced. Prospective PR quantities use the latest outcomes.",
    "Each cohort's PR no-skill baseline equals its own observed event proportion. AUPRC varies with prevalence and case mix.",
    "Single-class PR bootstrap draws are invalid and excluded from PR intervals; requested and valid counts and reasons are exported.",
    "Brier is mean((Actual-Probability)^2) on original probabilities; 1-Brier CI is (1-Brier upper, 1-Brier lower).",
    "ABscore=0.5*AUROC+0.5*(1-Brier) is the source study's exploratory composite, not a mean across cohorts.",
    paste("Calibration display: quadratic LOESS degree=2; span=",cfg$loess_span,"; 501 evaluation points per cohort within its observed probability range."),
    "LOESS is exploratory display only and never replaces probabilities. Values outside 0..1 are hidden without clamping, and retained unchanged in the CSV.",
    "Grouped calibration: five tie-aware groups with Wilson intervals. Identical predicted probabilities are not split.",
    "DCA raw NB(pt)=TP/n-FP/n*pt/(1-pt); standardized NB=NB/observed event prevalence in the same cohort.",
    "All three cohort-specific treat-all references are shown, using their own prevalence. Treat-none is zero for all cohorts.",
    "DCA display retains the reference's exact 0.05 threshold nodes and shape-preserving cubic Hermite (PCHIP) interpolation over 0..0.8.",
    "DCA interpolation affects presentation only. Unchanged empirical NB on a dense 0.005 grid over 0..0.99 is separately exported.",
    "The Cost:Benefit axis uses the exact threshold relation pt=C/(C+B), equivalently C:B=pt:(1-pt).",
    "DCA describes hypothetical decisions under this outcome definition and does not by itself establish treatment benefit.",
    "Undefined PPV/NPV remain NA, with gaps rather than replaced values. The Youden classification display is fixed to 0.65..1.00, using coordinate clipping only; the 0.5 display retains adaptive limits. Original metric values are unchanged and out-of-window estimates are flagged in the export.",
    "Plots compare cohorts descriptively. Overlapping/non-overlapping CIs are not a formal test of cohort differences.",
    "PPT format: ROC and PR have a boxed frame without grid; calibration and classification use the reference light grid and open frame; DCA has two parallel lower axes.",
    "All metric legends are inside the main drawing region; no plot titles, subtitles or exterior captions are generated. All panel letters share one normalized upper-left anchor.",
    "Cohort names in plot legends omit sample-size labels. Calibration legend title is 'Brier [95% CI]', without 'Cohort' or surrounding parentheses. Prospective intervals use the latest outcomes.",
    "Figure07 A/B/C/E squares retain physical sides of 3.56 inches, exactly 2/3 of the earlier 5.34 inches. DCA retains the same width and is shortened vertically to fit its complete Cost:Benefit axis within the same overall height as PR. Figure dimensions and the other panels are unchanged. The compact classification x-axis labels use cex.axis=0.70; other fonts and line widths are retained.",
    "The PR legend remains at the bottom right. In Figure07, PR and DCA share the same top position; DCA's Cost:Benefit title is aligned with the PR horizontal-axis title. Standalone DCA is unchanged.",
    "DCA cohort-specific treat-all references are gray with distinct dashed line types; model colors stay blue/orange/green.",
    "All outputs are written in a new timestamped folder. Original RDS, CSV, model bundles, thresholds and predictions are not overwritten.",
    "Figure07 layout: row 1 = A ROC, B LOESS calibration, C PR, D DCA; row 2 = E classification at locked Youden in column 1, with columns 2-4 blank. Original F remains a standalone Figure06 only.")
  writeLines(enc2utf8(text),file.path(cfg$output_dir,"Methods_And_Usage_Notes.txt"),useBytes=TRUE)
}

run_pa_tabpfn_three_cohorts <- function(input=getOption("pa.tabpfn3.input",NULL),envir=.GlobalEnv) {
  source<-pa3_load_input(input,envir);result<-source$result
  prepared<-pasg_prepare_cohorts(source,envir)
  cfg<-prepared$config;selected<-prepared$selected
  pred<-selected$pred;thresholds<-selected$thresholds
  message("TabPFN三队列来源核对通过：196名Training患者、84名Validation患者、58名Prospective患者。")
  metrics<-prepared$metrics;pr<-prepared$pr;roc<-prepared$roc
  bins<-prepared$calibration_bins;smooth<-prepared$calibration_smooth
  dca<-prepared$dca;dca_display<-prepared$dca_display
  summary_long<-pa3_summary_long(metrics,pr)
  parent<-cfg$output_parent
  if(!nzchar(parent)) {
    parent<-result$output_dir
    if(!is.character(parent)||length(parent)!=1L||is.na(parent)||!dir.exists(parent))
      parent<-if(file.exists(source$origin))if(dir.exists(source$origin))source$origin else dirname(source$origin)else getwd()
  }
  cfg$output_dir<-pa3_new_dir(path.expand(parent))
  for(nm in c("figures","data","tables"))dir.create(file.path(cfg$output_dir,nm),showWarnings=FALSE)
  csv<-function(x,name,where="data")utils::write.csv(x,file.path(cfg$output_dir,where,name),
    row.names=FALSE,fileEncoding="UTF-8",na="NA")
  pa3_write_outcome_audit(prepared,cfg$output_dir)
  csv(pred,"TabPFN_ThreeCohorts_Fixed_Predictions.csv")
  csv(selected$cv_raw,"TabPFN_Training_Raw20Repeat_OOF_Predictions.csv")
  csv(thresholds,"TabPFN_Locked_TrainingOOF_Youden_Threshold.csv")
  csv(selected$audit,"Prediction_Source_Audit.csv","tables")
  csv(metrics,"TabPFN_ThreeCohorts_Performance_Youden_And_0p5.csv","tables")
  csv(pr$summary,"TabPFN_ThreeCohorts_AUPRC_And_AP.csv","tables")
  csv(summary_long,"TabPFN_AUROC_AUPRC_OneMinusBrier_ABscore_95CI.csv","tables")
  csv(pr$prevalence,"Cohort_Events_And_PR_Baselines.csv","tables")
  csv(roc,"ROC_Coordinates.csv");csv(pr$curves,"PRROC_Curve_Coordinates.csv")
  csv(pr$coordinates,"PR_Empirical_Coordinates_With_Anchor.csv")
  csv(pr$empirical,"PR_Empirical_Threshold_Coordinates.csv")
  csv(pr$bootstrap,"AUPRC_And_AP_PatientBootstrap_Draws.csv")
  csv(bins,"Calibration_TieAware5Groups_WilsonCI.csv")
  csv(smooth$curves,"Calibration_LOESS_Unmodified_Coordinates.csv")
  csv(smooth$diagnostics,"Calibration_Smoothing_Diagnostics.csv","tables")
  csv(dca,"DCA_Raw_And_Standardized_DenseGrid.csv")
  csv(dca_display$nodes,"DCA_Exact_Nodes_Step0p05.csv")
  csv(dca_display$curves,"DCA_Display_PCHIP_Coordinates.csv")
  csv(dca_display$diagnostics,"DCA_Display_Diagnostics.csv","tables")
  perf_long<-rbind(pa3_performance_long(metrics,"Youden"),pa3_performance_long(metrics,"0.5"))
  perf_long$Display_Ymin<-ifelse(perf_long$ThresholdRule=="Youden",.65,NA_real_)
  perf_long$Display_Ymax<-ifelse(perf_long$ThresholdRule=="Youden",1,NA_real_)
  perf_long$Outside_Display_Window<-ifelse(perf_long$ThresholdRule=="Youden"&is.finite(perf_long$Value),
    perf_long$Value<.65|perf_long$Value>1,NA)
  csv(perf_long,"Classification_Performance_Long_And_Undefined_Audit.csv","tables")
  plots<-list(ROC=pa3_roc_plot(roc,metrics,cfg),
    Calibration=pa3_calibration_plot(smooth,bins,metrics,cfg),
    DCA=pa3_dca_plot(dca_display,cfg),
    Performance_Youden=pa3_performance_plot(metrics,thresholds,cfg,"Youden"),
    PR=pa3_pr_plot(pr,cfg,pred),Overall_Metrics=pa3_summary_plot(summary_long,cfg))
  stems<-c("Figure01_ROC_TabPFN_ThreeCohorts","Figure02_Calibration_TabPFN_ThreeCohorts",
    "Figure03_DCA_TabPFN_ThreeCohorts","Figure04_Performance_Youden_TabPFN_ThreeCohorts",
    "Figure05_PR_TabPFN_ThreeCohorts","Figure06_Overall_Metrics_TabPFN_ThreeCohorts")
  manifest<-lapply(seq_along(plots),function(i)pa3_save_plot(plots[[i]],stems[i],cfg,type=names(plots)[i]))
  combined_geometry<-pa3_combined_geometry()
  combined<-pa3_combined_plot(plots,combined_geometry)
  combined_layout<-data.frame(Label=LETTERS[1:5],Original_Label=c("A","B","E","C","D"),
    Plot=c("ROC","Calibration","PR","DCA","Performance_Youden"),
    Row=c(1L,1L,1L,1L,2L),Column=c(1L,2L,3L,4L,1L))
  csv(combined_layout,"Combined_Panel_Layout.csv","tables")
  manifest[[7]]<-pa3_save_plot(combined,"Figure07_Combined_AtoE_TabPFN_ThreeCohorts",cfg,
    width=combined_geometry$width,height=combined_geometry$height,type="Combined_AtoE")
  plots$Performance_0p5<-pa3_performance_plot(metrics,thresholds,cfg,"0.5")
  plots$Calibration_Grouped<-pa3_calibration_plot(smooth,bins,metrics,cfg,TRUE)
  manifest[[8]]<-pa3_save_plot(plots$Performance_0p5,"FigureS01_Performance_0p5_TabPFN_ThreeCohorts",cfg,type="Performance_0p5")
  manifest[[9]]<-pa3_save_plot(plots$Calibration_Grouped,"FigureS02_Calibration_Grouped_TabPFN_ThreeCohorts",cfg,type="Grouped_Calibration")
  manifest<-do.call(rbind,manifest);rownames(manifest)<-NULL
  csv(manifest,"Figure_File_Index.csv","tables")
  pa3_notes(source,cfg,selected)
  note_path<-file.path(cfg$output_dir,"Methods_And_Usage_Notes.txt")
  note_lines<-c(pa3_outcome_notes(prepared$outcome_update),"",readLines(note_path,warn=FALSE,encoding="UTF-8"))
  writeLines(note_lines,note_path,useBytes=TRUE)
  output<-list(version=PA3_CODE_VERSION,config=cfg,models="TabPFN",source=source$origin,source_fingerprint=result$fingerprint,
    features=result$features,source_model_config=if(is.null(result$source_model_config))result$config else result$source_model_config,
    predictions=pred,cv_predictions=selected$cv_raw,thresholds=thresholds,metrics=metrics,
    prediction_audit=selected$audit,roc=roc,pr=pr,summary_metrics=summary_long,
    calibration_bins=bins,calibration_smooth=smooth,dca=dca,dca_display=dca_display,
    classification_long=perf_long,combined_layout=combined_layout,
    combined_geometry=combined_geometry,manifest=manifest,output_dir=cfg$output_dir)
  output<-c(output,pa3_outcome_metadata(prepared))
  saveRDS(output,file.path(cfg$output_dir,"PA_TabPFN_ThreeCohorts_Combined_Performance_Complete.rds"),version=3)
  capture.output(utils::sessionInfo(),file=file.path(cfg$output_dir,"R_sessionInfo.txt"))
  unlink(file.path(cfg$output_dir,".graphics_tmp"),recursive=TRUE)
  print(metrics[metrics$ThresholdRule=="Youden",c("Set","N","AUC","AUC_low","AUC_high",
    "AUPRC","Brier","ABscore","Accuracy","Sensitivity","Specificity")],row.names=FALSE)
  message("完成：9份PDF",if(cfg$save_png)" + 9份PNG"else"","；完整数据/表格/RDS已保存至：",cfg$output_dir)
  invisible(output)
}


# =============================================================================
# Validation84 subgroup replacement for Figure E: all eight curves in one panel.
# =============================================================================
PASG_MODIFIERS <- c("Sex","Age","AVS_LI","KCNJ5")
PASG_TITLES <- c(Sex="Gender",Age="Age",AVS_LI="AVS",KCNJ5="KCNJ5")
PASG_GROUPS <- list(Sex=c("Male","Female"),
  Age=c("Age >53 years","Age <=53 years"),
  AVS_LI=c("AVS LI >16","AVS LI <=16"),
  KCNJ5=c("KCNJ5 Mutant","KCNJ5 Wild-type"))
PASG_COLORS <- c(Sex="#276FBF",Age="#B23A48",AVS_LI="#16856A",KCNJ5="#8B50A4")
PASG_METRICS <- c("Accuracy","Sensitivity","Specificity","PPV","NPV","F1_Score")
PASG_DASH_LTY <- "22"
PASG_LINE_LWD <- 1.5
PASG_POINT_CEX <- 0.90
PASG_POINT_PCH <- 21L
PASG_POINT_LWD <- 0.8
PASG_VERSION <- "2026-11-12-three-cohorts-validation84-subgroups-latest1112"

pasg_num <- function(x) suppressWarnings(as.numeric(if(is.factor(x))as.character(x)else x))

pasg_load_cohort <- function(input=NULL,envir=.GlobalEnv) {
  if(is.null(input)||identical(input,"")) {
    for(nm in c("PA_TABPFN_3COHORT_SUBGROUP_RESULTS","PA_TABPFN_3COHORT_RESULTS")) {
      if(exists(nm,envir=envir,inherits=FALSE)) {
        x<-get(nm,envir=envir)
        if(pa3_is_result(x))return(list(result=x,origin=paste0("In-memory ",nm)))
      }
    }
  }
  if((is.null(input)||identical(input,""))&&interactive()) {
    for(nm in c("PA18_RESULTS","PA17_RESULTS"))if(exists(nm,envir=envir,inherits=FALSE)) {
      x<-get(nm,envir=envir)
      if(pa3_is_result(x))return(list(result=x,origin=paste0("In-memory ",nm)))
    }
    message("请选择上一份三队列绘图的完整RDS：PA_TabPFN_ThreeCohorts_Combined_Performance_Complete.rds；也可选原PA17/PA18主分析完整RDS。")
    input<-file.choose()
  }
  pa3_load_input(input,envir)
}

pasg_is_subgroup <- function(x) {
  is.list(x)&&is.data.frame(x$patient_audit)&&is.data.frame(x$performance)&&
    is.numeric(x$threshold)&&length(x$threshold)==1L
}

pasg_load_subgroups <- function(input=NULL,cohort=NULL,envir=.GlobalEnv) {
  if(is.null(input)||identical(input,"")) {
    if(is.list(cohort)&&pasg_is_subgroup(cohort$subgroup_results))
      return(list(result=cohort$subgroup_results,origin="Embedded subgroup_results"))
    if(exists("PA_TABPFN_SUBGROUPS",envir=envir,inherits=FALSE)) {
      x<-get("PA_TABPFN_SUBGROUPS",envir=envir)
      if(pasg_is_subgroup(x))return(list(result=x,origin="In-memory PA_TABPFN_SUBGROUPS"))
    }
    if(!interactive())stop("请设置options(pa.tabpfnsg.subgroup_input='TabPFN_Validation84_Subgroup_Results.rds的路径')，或传入已完成亚组分析对象。")
    message("请选择原亚组完整结果：TabPFN_Validation84_Subgroup_Results.rds（含84人patient_audit）。")
    input<-file.choose()
  }
  if(is.list(input)) {x<-input;origin<-"Explicit subgroup result object"}
  else {
    if(!is.character(input)||length(input)!=1L||is.na(input)||!nzchar(input))stop("亚组输入须为完整RDS路径或已有亚组结果对象。")
    origin<-normalizePath(path.expand(input),mustWork=TRUE)
    if(dir.exists(origin))origin<-file.path(origin,"TabPFN_Validation84_Subgroup_Results.rds")
    if(!file.exists(origin)||!grepl("\\.rds$",origin,ignore.case=TRUE))stop("请选择TabPFN_Validation84_Subgroup_Results.rds。")
    x<-readRDS(origin)
  }
  if(is.list(x)&&pasg_is_subgroup(x$subgroup_results))x<-x$subgroup_results
  if(!pasg_is_subgroup(x))stop("所选文件不含patient_audit、performance及原threshold。请选择此前亚组分析输出的完整RDS，而非图片、临床CSV或单个模型文件。")
  list(result=x,origin=origin)
}

pasg_reuse_pr <- function(result,pred,cfg) {
  pr<-result$pr;sets<-pa3_active_sets(pred)
  needed<-c("Set","N","AUPRC","AUPRC_Lower","AUPRC_Upper", "AUPRC_BootValid",
    "AveragePrecision","AveragePrecision_Lower","AveragePrecision_Upper","AveragePrecision_BootValid")
  ready<-is.list(pr)&&is.data.frame(pr$summary)&&all(needed%in%names(pr$summary))&&
    all(sets%in%as.character(pr$summary$Set))&&
    is.data.frame(pr$curves)&&all(c("Set","Point_Index","Recall","Precision")%in%names(pr$curves))&&
    is.data.frame(pr$prevalence)&&all(c("Set","Event_Prevalence")%in%names(pr$prevalence))
  if(!ready)return(pa3_pr_analysis(pred,cfg))
  for(ss in sets) {
    z<-pred[pred$Set==ss,,drop=FALSE];s<-pr$summary[as.character(pr$summary$Set)==ss,,drop=FALSE]
    point<-pa3_pr_point(z$Actual,z$Probability)
    if(nrow(s)!=1L||s$N!=nrow(z)||
       any(!is.finite(c(s$AUPRC,s$AveragePrecision)))||
       abs(s$AUPRC-point["AUPRC"])>1e-10||abs(s$AveragePrecision-point["AveragePrecision"])>1e-10)
      stop(ss,"的缓存PR指标与当前冻结预测不一致，请选择匹配的三队列结果RDS。")
    limits<-unlist(s[c("AUPRC_Lower","AUPRC_Upper","AveragePrecision_Lower","AveragePrecision_Upper")],use.names=FALSE)
    if(any(!is.finite(limits))||any(limits<0|limits>1)||s$AUPRC_Lower>s$AUPRC_Upper||
       s$AveragePrecision_Lower>s$AveragePrecision_Upper)stop("缓存PR置信区间无效。")
    obj<-pa3_pr_object(z$Actual,z$Probability,curve=TRUE)
    expected<-as.matrix(obj$curve)[,1:2,drop=FALSE]
    c0<-pr$curves[as.character(pr$curves$Set)==ss,,drop=FALSE]
    c0<-c0[order(c0$Point_Index),,drop=FALSE]
    observed<-as.matrix(c0[,c("Recall","Precision"),drop=FALSE])
    if(!identical(dim(expected),dim(observed))||any(!is.finite(observed))||
       any(abs(expected-observed)>1e-10))stop(ss,"的缓存PR曲线与当前预测不匹配。")
    prevalence<-pr$prevalence$Event_Prevalence[as.character(pr$prevalence$Set)==ss]
    if(length(prevalence)!=1L||!is.finite(prevalence)||abs(prevalence-mean(z$Actual))>1e-12)
      stop(ss,"的缓存PR基准线与实际阳性率不一致。")
  }
  message("已核对并复用",paste(sets,collapse=" / "),"的PR曲线及AUPRC/AP置信区间。")
  lapply(pr,function(x)if(is.data.frame(x)&&"Set"%in%names(x))x[as.character(x$Set)%in%sets,,drop=FALSE]else x)
}

pasg_prepare_cohorts <- function(source,envir=.GlobalEnv) {
  result<-source$result;cfg<-pa3_config(result);pa3_require(cfg)
  # A previous three-cohort drawing RDS retains its own graphical settings.
  # Preserve these so A-D are reproduced even after starting a new R session.
  saved<-result$config
  if(is.list(result$pr)&&is.list(result$calibration_smooth)&&is.list(saved)&&
     is.character(saved$colors)&&all(PA3_SET_ORDER%in%names(saved$colors))) {
    keep<-c("colors","family","loess_span","loess_degree","loess_n", "dca_display_step",
      "dca_display_n","dca_display_method","dca_xlim","dca_ylim", "pr_positive_label",
      "font_title","font_axis","font_tick","font_legend")
    for(nm in keep)if(!is.null(saved[[nm]]))cfg[[nm]]<-saved[[nm]]
  }
  selected<-pa3_select(result,cfg,source$origin,envir)
  updated<-pa3_refresh_prospective(source,selected,envir);selected<-updated$selected
  pred<-selected$pred;thresholds<-selected$thresholds
  # 缓存中前瞻指标/PR区间可能仍基于旧结局，不能复用；训练和验证分别通过原核查后保留。
  stable<-pred[pred$Set%in%c("Training","Validation"),,drop=FALSE]
  pro<-pred[pred$Set=="Prospective",,drop=FALSE]
  stable_metrics<-pa3_metrics(result,stable,thresholds,cfg)
  message("按最新前瞻结局重新计算性能及95%CI，患者Bootstrap B=",cfg$bootstrap_B,"；冻结模型与概率不变。")
  pro_metrics<-pa3_evaluate(pro,thresholds,cfg)
  pro_metrics$Metric_Source<-"Recomputed from latest prospective outcomes and fixed original probabilities/cutoffs"
  metrics<-pa3_bind_frames(stable_metrics,pro_metrics)
  stable_pr<-pasg_reuse_pr(result,stable,cfg);pro_pr<-pa3_pr_analysis(pro,cfg)
  pr<-list()
  for(nm in union(names(stable_pr),names(pro_pr))) {
    x<-stable_pr[[nm]];y<-pro_pr[[nm]]
    pr[[nm]]<-if(is.data.frame(x)||is.data.frame(y))pa3_bind_frames(x,y)else if(!is.null(x))x else y
  }
  for(nm in c("AUPRC","AUPRC_Lower","AUPRC_Upper","AUPRC_BootValid", "AveragePrecision",
              "AveragePrecision_Lower","AveragePrecision_Upper","AveragePrecision_BootValid","Prevalence")) {
    v<-if(nm=="Prevalence")pr$prevalence$Event_Prevalence[match(metrics$Set,pr$prevalence$Set)]else
      pr$summary[[nm]][match(metrics$Set,pr$summary$Set)]
    metrics[[nm]]<-v
  }
  roc<-pa3_roc_data(pred,cfg)
  bins<-do.call(rbind,lapply(PA3_SET_ORDER,function(ss)pa3_bins(pred[pred$Set==ss,,drop=FALSE],5L)))
  smooth<-pa3_smooth_calibration(pred,bins,cfg)
  dca<-pa3_dca_data(pred,thresholds,cfg);display<-pa3_dca_display(dca,cfg)
  list(config=cfg,selected=selected,predictions=pred,thresholds=thresholds,metrics=metrics,
    pr=pr,roc=roc,calibration_bins=bins,calibration_smooth=smooth,dca=dca,dca_display=display,outcome_update=updated)
}

pasg_verify_subgroups <- function(a,cohort) {
  d<-a$patient_audit
  needed<-c("SourceRow","Actual","Probability",PASG_MODIFIERS)
  if(nrow(d)!=84L||!all(needed%in%names(d)))stop("亚组RDS须含Validation84及SourceRow、Actual、Probability、Sex、Age、AVS_LI、KCNJ5。")
  ids<-pasg_num(d$SourceRow)
  if(any(!is.finite(ids))||any(ids<1|ids>280|ids!=as.integer(ids))||anyDuplicated(ids))
    stop("亚组SourceRow须为原280人开发集的唯一行号，不能使用重新编号的1:84。")
  d$SourceRow<-as.integer(ids);d$Actual<-pasg_num(d$Actual)
  d$Probability<-pa3_prob(d$Probability,84L)
  if(anyNA(d$Actual)||any(!d$Actual%in%c(0,1)))stop("亚组实际结局须为原始0/1，不能缺失。")
  t<-a$threshold;locked<-cohort$thresholds$Youden_Threshold
  if(length(t)!=1L||!is.finite(t)||t<=0||t>=1||abs(t-locked)>1e-12)
    stop("亚组与三队列的训练OOF Youden阈值不一致，请选择同一冻结模型的两份结果。")
  if("Threshold"%in%names(d)&&any(!is.finite(pasg_num(d$Threshold))|abs(pasg_num(d$Threshold)-t)>1e-12))
    stop("亚组患者阈值与锁定阈值不一致。")
  predicted<-as.integer(d$Probability>=t)
  if("Predicted"%in%names(d)&&!identical(as.integer(d$Predicted),predicted))stop("亚组预测分类未使用共同的训练阈值。")
  d$Predicted<-predicted
  for(mod in PASG_MODIFIERS) {
    d[[mod]]<-as.character(d[[mod]])
    bad<-!is.na(d[[mod]])&!d[[mod]]%in%PASG_GROUPS[[mod]]
    if(any(bad))stop("亚组结果的",mod,"分组标签无法匹配：",paste(unique(d[[mod]][bad]),collapse=", "),"。请使用此前原版亚组完整RDS。")
  }
  # Validate the saved threshold-derived categories against raw values when present.
  for(check in list(list(value="AGE",group="Age",cut=53),list(value="AVS_LI_Value",group="AVS_LI",cut=16))) {
    if(check$value%in%names(d)) {
      v<-pasg_num(d[[check$value]]);expected<-ifelse(is.na(v),NA_character_,
        ifelse(v>check$cut,PASG_GROUPS[[check$group]][1],PASG_GROUPS[[check$group]][2]))
      observed<-d[[check$group]]
      if(!identical(is.na(expected),is.na(observed))||any(expected!=observed,na.rm=TRUE))
        stop(check$group,"的已保存分组与原始数值及固定切点不一致。")
    }
  }
  val<-cohort$predictions[cohort$predictions$Set=="Validation",,drop=FALSE]
  if(nrow(val)!=84L||anyDuplicated(val$SourceRow)||!setequal(as.character(d$SourceRow),as.character(val$SourceRow)))
    stop("两份结果的Validation84患者SourceRow不一致，停止合并。")
  val<-val[match(as.character(d$SourceRow),as.character(val$SourceRow)),,drop=FALSE]
  delta<-abs(d$Probability-val$Probability)
  if(any(d$Actual!=val$Actual)||any(delta>1e-12))
    stop("两份结果的Validation实际结局或冻结预测概率不一致，停止合并。请选同一分析版本的三队列和亚组RDS。")
  audit<-data.frame(SourceRow=d$SourceRow,Actual_Subgroup=d$Actual,Actual_ThreeCohorts=val$Actual,
    Probability_Subgroup=d$Probability,Probability_ThreeCohorts=val$Probability,
    Absolute_Probability_Difference=delta,Threshold_Subgroup=t,Threshold_ThreeCohorts=locked,
    Outcome_Matched=d$Actual==val$Actual,Probability_Matched=delta<=1e-12)
  message("亚组与三队列Validation84逐患者核对通过：SourceRow、实际结局、冻结概率及训练Youden阈值一致。")
  list(data=d,threshold=t,audit=audit)
}

pasg_estimates <- function(a,verified,ylim) {
  d<-verified$data;t<-verified$threshold
  raw<-if(is.data.frame(a$raw_performance))a$raw_performance else a$performance
  needed<-c("Modifier","Group","N","Metric","Estimate")
  if(!all(needed%in%names(raw)))stop("亚组原性能表缺少Modifier、Group、N、Metric或Estimate。")
  rows<-availability<-list();k<-0L
  for(mod in PASG_MODIFIERS) {
    availability[[mod]]<-data.frame(Modifier=mod,Display_Modifier=PASG_TITLES[mod],
      N_Overall=84L,N_Available=sum(!is.na(d[[mod]])),N_Missing=sum(is.na(d[[mod]])),
      Group1=PASG_GROUPS[[mod]][1],N_Group1=sum(d[[mod]]==PASG_GROUPS[[mod]][1],na.rm=TRUE),
      Group2=PASG_GROUPS[[mod]][2],N_Group2=sum(d[[mod]]==PASG_GROUPS[[mod]][2],na.rm=TRUE),row.names=NULL)
    for(j in 1:2) {
      group<-PASG_GROUPS[[mod]][j]
      z<-d[!is.na(d[[mod]])&d[[mod]]==group,,drop=FALSE]
      if(!nrow(z))stop(PASG_TITLES[mod]," / ",group,"没有可用患者，无法绘制双亚组折线。")
      calc<-pa3_classification(z$Actual,z$Probability,t)
      for(metric in PASG_METRICS) {
        source_metric<-if(metric=="F1_Score")"F1"else metric
        old<-raw[as.character(raw$Modifier)==mod&as.character(raw$Group)==group&
          as.character(raw$Metric)==source_metric,,drop=FALSE]
        point<-unname(calc[metric])
        if(nrow(old)!=1L||old$N!=nrow(z)||
           !isTRUE(all.equal(as.numeric(old$Estimate),point,tolerance=1e-10)))
          stop("原亚组性能表与患者审计不一致：",mod," / ",group," / ",source_metric)
        estimate<-as.numeric(old$Estimate)
        k<-k+1L
        rows[[k]]<-data.frame(Modifier=mod,Display_Modifier=unname(PASG_TITLES[mod]),Group=group,
          Group_Index=j,Line_Type=if(j==1L)"Solid"else"Dashed",
          Line_Type_R=if(j==1L)"solid"else PASG_DASH_LTY,Color=unname(PASG_COLORS[mod]),
          N=nrow(z),N_Yes=sum(z$Actual==1L),N_No=sum(z$Actual==0L),Threshold=t,
          Metric=metric,Metric_Index=match(metric,PASG_METRICS),Value=estimate,
          Recomputed_For_Verification=point,
          TP=unname(calc["TP"]),TN=unname(calc["TN"]),FP=unname(calc["FP"]),FN=unname(calc["FN"]),
          Display_Ymin=ylim[1],Display_Ymax=ylim[2],
          Outside_Display_Window=if(is.finite(estimate))estimate<ylim[1]|estimate>ylim[2]else NA,
          Undefined=!is.finite(estimate),
          Metric_Source="Reused original subgroup estimate; verified from frozen probabilities and common cutoff",
          stringsAsFactors=FALSE)
      }
    }
  }
  bind<-function(x){z<-do.call(rbind,x);rownames(z)<-NULL;z}
  long<-bind(rows)
  wide<-unique(long[,c("Modifier","Display_Modifier","Group","Group_Index","Line_Type","Color",
    "N","N_Yes","N_No","Threshold","TP","TN","FP","FN")])
  for(metric in PASG_METRICS) {
    v<-long[long$Metric==metric,,drop=FALSE]
    wide[[metric]]<-v$Value[match(paste(wide$Modifier,wide$Group),paste(v$Modifier,v$Group))]
  }
  list(long=long,wide=wide,availability=bind(availability))
}

pasg_group_legend <- function(mod) switch(mod,
  Sex=c("Male","Female"),Age=c(">53 years","<=53 years"),
  AVS_LI=c("LI >16","LI <=16"),
  KCNJ5=expression(italic("KCNJ5")~"Mutant",italic("KCNJ5")~"Wild-type"))

pasg_eight_line_legend <- function(cfg) {
  # Keep the eight entries in four paired columns, using the original top margin.
  # The 1.02 upper limit leaves little in-panel headroom, so keys sit above E.
  u<-par("usr");dx<-diff(u[1:2]);dy<-diff(u[3:4]);gap<-.012*dx
  measure<-function(mod,ce)legend(x=u[1],y=u[4],legend=pasg_group_legend(mod),
    col=rep(unname(PASG_COLORS[mod]),2),lty=c("solid",PASG_DASH_LTY),lwd=rep(PASG_LINE_LWD,2),
    pch=rep(PASG_POINT_PCH,2),pt.bg=c(unname(PASG_COLORS[mod]),"white"),
    pt.cex=PASG_POINT_CEX,pt.lwd=PASG_POINT_LWD,
    cex=ce,bty="n",seg.len=1.6,x.intersp=.65,y.intersp=1.04,plot=FALSE)
  for(ce in seq(.68,.50,-.01)) {
    sizes<-lapply(PASG_MODIFIERS,measure,ce=ce)
    widths<-vapply(sizes,function(z)z$rect$w,numeric(1))
    total<-sum(widths)+3*gap
    if(total<=.98*dx)break
  }
  if(total>.98*dx)stop("E图图例无法在现有宽度内完整排列。")
  height<-max(vapply(sizes,function(z)z$rect$h,numeric(1)))
  x<-u[1]+(dx-total)/2;y<-u[4]+.30*dy/par("pin")[2]
  old_xpd<-par("xpd");on.exit(par(xpd=old_xpd),add=TRUE);par(xpd=NA)
  # Cover grid lines only in the narrow legend strip; leave values at y=1 visible.
  rect(x-.006*dx,u[4]-.04*dy/par("pin")[2],x+total+.006*dx,y+.006*dy,
    col="white",border=NA)
  for(j in seq_along(PASG_MODIFIERS)) {
    mod<-PASG_MODIFIERS[j]
    legend(x=x,y=y,legend=pasg_group_legend(mod),
      col=rep(unname(PASG_COLORS[mod]),2),lty=c("solid",PASG_DASH_LTY),lwd=rep(PASG_LINE_LWD,2),
      pch=rep(PASG_POINT_PCH,2),pt.bg=c(unname(PASG_COLORS[mod]),"white"),
      pt.cex=PASG_POINT_CEX,pt.lwd=PASG_POINT_LWD,
      cex=ce,bty="n",seg.len=1.6,x.intersp=.65,y.intersp=1.04)
    x<-x+widths[j]+gap
  }
  invisible(list(cex=ce,width=total,height=height,bottom=y-height))
}

pasg_performance_plot <- function(performance,mod=NULL,cfg,ylim=c(.38,1.02)) {
  force(performance);force(mod);force(cfg);force(ylim)
  function(tag=NULL,frame=NULL) {
    pa3_panel_setup(cfg,frame)
    plot(NA_real_,NA_real_,xlim=c(.6,6.4),ylim=ylim,axes=FALSE,xlab="",ylab="Performance Value")
    ticks<-seq(.4,1,.1)
    abline(v=1:6,h=ticks,col="#E8E8E8",lwd=1.5)
    axis(2,at=ticks,labels=sprintf("%.1f",ticks),tick=FALSE,col.axis="grey30",las=1)
    axis(1,at=1:6,labels=PASG_METRICS,tick=FALSE,font=2,
      cex.axis=if(is.null(frame)).75 else .70,col.axis="grey30",las=1,
      gap.axis=if(is.null(frame))1 else 0)
    modifiers<-if(is.null(mod))PASG_MODIFIERS else mod
    for(current in modifiers)for(j in 1:2) {
      z<-performance[performance$Modifier==current&performance$Group_Index==j,,drop=FALSE]
      z<-z[match(PASG_METRICS,z$Metric),,drop=FALSE]
      # The original finite values are plotted, including values outside the viewport.
      # Undefined PPV/NPV remain NA and create gaps; they are never replaced or clamped.
      lines(1:6,z$Value,col=PASG_COLORS[current],lty=if(j==1L)"solid"else PASG_DASH_LTY,lwd=PASG_LINE_LWD)
    }
    # Draw markers after every curve so subsequent lines do not run through hollow points.
    for(current in modifiers)for(j in 1:2) {
      z<-performance[performance$Modifier==current&performance$Group_Index==j,,drop=FALSE]
      z<-z[match(PASG_METRICS,z$Metric),,drop=FALSE]
      points(1:6,z$Value,col=PASG_COLORS[current],
        bg=if(j==1L)unname(PASG_COLORS[current])else"white",
        pch=PASG_POINT_PCH,cex=PASG_POINT_CEX,lwd=PASG_POINT_LWD)
    }
    if(is.null(mod))pasg_eight_line_legend(cfg)
    else legend("bottomleft",legend=pasg_group_legend(mod),
      col=rep(unname(PASG_COLORS[mod]),2),lty=c("solid",PASG_DASH_LTY),lwd=rep(PASG_LINE_LWD,2),
      pch=rep(PASG_POINT_PCH,2),pt.bg=c(unname(PASG_COLORS[mod]),"white"),
      pt.cex=PASG_POINT_CEX,pt.lwd=PASG_POINT_LWD,
      cex=.68,bty="o",box.col=NA,bg="white",inset=c(.012,.035),
      seg.len=1.6,x.intersp=.65,y.intersp=1.04)
    pa3_panel_tag(tag)
  }
}

pasg_combined_geometry <- function() {
  # Preserve A-D and the original E position/size; remaining second-row cells stay blank.
  pa3_combined_geometry()
}

pasg_combined_plot <- function(panels,geometry=pasg_combined_geometry()) {
  force(panels);force(geometry)
  if(length(panels)!=5L)stop("Combined图需要A-E五个绘图函数。")
  function(tag=NULL) {
    layout(1);par(oma=c(0,0,0,0))
    for(i in 1:5)panels[[i]](tag=LETTERS[i],frame=geometry$frames[[i]])
    invisible(NULL)
  }
}

pasg_single_plot <- function(plot,tag,frame) {
  force(plot);force(tag);force(frame)
  function() {
    layout(1);par(oma=c(0,0,0,0))
    f<-frame;f$fig<-c(0,1,0,1);f$new<-FALSE
    plot(tag=tag,frame=f)
  }
}

pasg_new_dir <- function(parent) {
  parent<-path.expand(parent)
  if(!dir.exists(parent)&&!dir.create(parent,recursive=TRUE))stop("无法创建输出父目录：",parent)
  stem<-file.path(parent,paste0("TabPFN_3Cohorts_ValidationSubgroups_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  out<-stem;i<-1L
  while(dir.exists(out)||file.exists(out)){i<-i+1L;out<-paste0(stem,"_",sprintf("%03d",i))}
  if(!dir.create(out))stop("无法创建新的输出目录。")
  normalizePath(out,mustWork=TRUE)
}

run_pa_tabpfn_three_cohorts_subgroups <- function(
  cohort_input=getOption("pa.tabpfnsg.cohort_input",getOption("pa.tabpfn3.input",NULL)),
  subgroup_input=getOption("pa.tabpfnsg.subgroup_input",NULL),envir=.GlobalEnv) {
  source<-pasg_load_cohort(cohort_input,envir)
  prepared<-pasg_prepare_cohorts(source,envir)
  subgroup_source<-pasg_load_subgroups(subgroup_input,source$result,envir)
  verified<-pasg_verify_subgroups(subgroup_source$result,prepared)
  # The current figure request takes precedence over previous-session ylim options.
  ylim<-c(.38,1.02)
  estimates<-pasg_estimates(subgroup_source$result,verified,ylim)
  cfg<-prepared$config
  parent<-PA3_OUTPUT_PARENT
  if(!is.character(parent)||length(parent)!=1L||is.na(parent)||!nzchar(parent))stop("输出父目录须为单个非空路径。")
  cfg$output_dir<-pasg_new_dir(parent);cfg$output_parent<-parent;cfg$subgroup_ylim<-ylim
  for(nm in c("figures","tables","data"))dir.create(file.path(cfg$output_dir,nm))
  csv<-function(x,name,where="tables")utils::write.csv(x,file.path(cfg$output_dir,where,name),
    row.names=FALSE,na="NA",fileEncoding="UTF-8")
  pa3_write_outcome_audit(prepared,cfg$output_dir)
  csv(prepared$metrics,"TabPFN_ThreeCohorts_Performance_Youden_And_0p5.csv")
  csv(prepared$pr$summary,"TabPFN_ThreeCohorts_AUPRC_And_AP.csv")
  csv(prepared$selected$audit,"ThreeCohorts_Prediction_Source_Audit.csv")
  csv(estimates$long,"Validation84_Subgroup_Classification_Performance_Long.csv")
  csv(estimates$wide,"Validation84_Subgroup_Classification_Performance_Wide.csv")
  csv(estimates$availability,"Validation84_Subgroup_Availability.csv")
  csv(verified$audit,"Validation84_SourceRow_Probability_Threshold_Match.csv")
  csv(prepared$predictions,"TabPFN_ThreeCohorts_Fixed_Predictions.csv","data")
  csv(prepared$selected$cv_raw,"TabPFN_Training_Raw20Repeat_OOF_Predictions.csv","data")
  csv(prepared$thresholds,"TabPFN_Locked_TrainingOOF_Youden_Threshold.csv","data")
  csv(verified$data,"Validation84_Patient_Audit_And_Subgroups.csv","data")
  csv(prepared$roc,"ROC_Coordinates.csv","data")
  csv(prepared$pr$curves,"PRROC_Curve_Coordinates.csv","data")
  csv(prepared$pr$prevalence,"PR_Cohort_Prevalence_Baselines.csv","data")
  csv(prepared$pr$bootstrap,"AUPRC_And_AP_PatientBootstrap_Draws.csv","data")
  csv(prepared$calibration_bins,"Calibration_TieAware5Groups_WilsonCI.csv","data")
  csv(prepared$calibration_smooth$curves,"Calibration_LOESS_Unmodified_Coordinates.csv","data")
  csv(prepared$dca,"DCA_Raw_And_Standardized_DenseGrid.csv","data")
  csv(prepared$dca_display$curves,"DCA_Display_PCHIP_Coordinates.csv","data")
  panels<-list(ROC=pa3_roc_plot(prepared$roc,prepared$metrics,cfg),
    Calibration=pa3_calibration_plot(prepared$calibration_smooth,prepared$calibration_bins,prepared$metrics,cfg),
    PR=pa3_pr_plot(prepared$pr,cfg,prepared$predictions),DCA=pa3_dca_plot(prepared$dca_display,cfg))
  panels$All_Subgroups<-pasg_performance_plot(estimates$long,mod=NULL,cfg=cfg,ylim=ylim)
  geometry<-pasg_combined_geometry()
  combined<-pasg_combined_plot(panels,geometry)
  manifest<-list(pa3_save_plot(combined,"Figure07_Combined_AtoE_TabPFN_ThreeCohorts_ValidationSubgroups",cfg,
    width=geometry$width,height=geometry$height,type="Combined_AtoE"))
  # The separate eight-line E figure has exactly the same physical plotting size.
  cell_width<-geometry$width/4;cell_height<-geometry$height/2
  one<-pasg_single_plot(panels[[5L]],"E",geometry$frames[[5L]])
  manifest[[2L]]<-pa3_save_plot(one,"FigureE_All_Subgroups_Performance_Validation84",cfg,
    width=cell_width,height=cell_height,type="Validation_Subgroups_Eight_Lines")
  manifest<-do.call(rbind,manifest);rownames(manifest)<-NULL
  panel_map<-data.frame(Label=LETTERS[1:5],
    Plot=c("ROC","Calibration","PR","DCA","Validation_Subgroups_Eight_Lines"),
    Cohort=c(rep("Training / Validation / Prospective",4),"Validation n=84"),
    Row=c(rep(1L,4),2L),Column=c(1:4,1L),
    Solid=c(rep("",4),"Male; >53 years; LI >16; KCNJ5 Mutant"),
    Dashed=c(rep("",4),"Female; <=53 years; LI <=16; KCNJ5 Wild-type"))
  csv(panel_map,"Combined_Panel_Layout.csv");csv(manifest,"Figure_File_Index.csv")
  notes<-c("TabPFN V2: original three-cohort panels A-D with all eight Validation84 subgroup curves in one E panel.",PASG_VERSION,
    pa3_outcome_notes(prepared$outcome_update),
    paste("Three-cohort source:",source$origin),paste("Subgroup source:",subgroup_source$origin),
    paste("Output:",cfg$output_dir),
    "The original model, preprocessing, features, patient splits, probabilities and common training-OOF Youden cutoff remain frozen.",
    "Training: 196 patient means of 20 OOF probabilities, verified against 3920 original repeat predictions. Validation=84; Prospective=58.",
    "The Validation subgroup audit is joined by original SourceRow and checked against actual outcomes, frozen probabilities and the common cutoff.",
    "Subgroups are ONLY the Validation84 patients shown in reference Figure 1. The four modifiers overlap and do not form independent cohorts.",
    "E combines four pairs: Gender Male solid / Female dashed; Age >53 solid / <=53 dashed; AVS LI>16 solid / LI<=16 dashed; KCNJ5 Mutant solid / Wild-type dashed.",
    "E solid and dashed curves and legend keys use lwd=1.5. Markers use pch=21 and cex=0.90: solid curves have color-filled circles, dashed curves have white-filled open circles. Legend keys carry the same marker styles. Curves are drawn before markers to keep hollow centers clear. Dashed lines retain lty='22'.",
    "Subgroup colors: Gender blue #276FBF; Age red #B23A48; AVS green #16856A; KCNJ5 purple #8B50A4. Both members of each pair share the same color.",
    "KCNJ5 gene symbols are italic. No sample-size suffixes or plot titles are added. E's eight legend entries remain in four compact paired columns, placed immediately above its plotting region within the original top-margin space. The narrow white legend strip does not cover values at y=1.0.",
    "All eight subgroup estimates are reused from the saved subgroup performance table and verified against frozen predictions. No subgroup threshold is optimized.",
    "E contains eight curves across six fixed-cutoff point estimates without confidence bars; no new subgroup bootstrap is required for these lines.",
    "A-D retain the original graphical settings. Prospective ROC/DeLong CI, Brier/classification metrics and patient-bootstrap CIs, PR/AUPRC/AP and CIs, calibration and DCA are recomputed from the latest outcomes and frozen probabilities. The PR baseline and DCA treat-all references use the latest cohort-specific event prevalence.",
    "C curves with a (0,0) drawing artifact start at their first observed positive-recall threshold without forcing Precision=1. D retains the x-axis title Threshold probability. The original PRROC integration and DCA display algorithms are unchanged.",
    "Compatible Training/Validation complete metrics and PR intervals are reused after verification; missing intervals use the original patient-bootstrap methods. Prospective metrics and PR intervals are always recomputed, even when the input RDS already has updated labels.",
    "The DCA plot retains its shortened plotting region so the complete Cost:Benefit axis fits within the PR panel's total vertical extent.",
    "E retains its original physical 3.56 x 3.56 inch plot size, axes, six-metric order, markers and light grid. Legend text is fitted to the same width to keep all eight entries visible. The other second-row cells remain blank.",
    "E uses a fixed 0.38..1.02 viewport with ticks only at 0.4,0.5,0.6,0.7,0.8,0.9,1.0. Earlier pa.tabpfnsg.ylim option values do not affect this figure.",
    paste("Subgroup y-axis window:",paste(ylim,collapse=" to "),". Finite values outside the window remain unchanged and are flagged in the long CSV."),
    "Undefined metrics remain NA and create gaps. Missing subgroup labels are excluded only from that modifier; availability is exported and no labels are imputed.",
    "A difference between subgroup curves is descriptive and is not a formal interaction test. Original subgroup test results are retained in subgroup_results, not recalculated here.",
    "Outputs are in a new timestamped folder; no previous result files are overwritten.")
  writeLines(enc2utf8(notes),file.path(cfg$output_dir,"Methods_And_Usage_Notes.txt"),useBytes=TRUE)
  output<-list(version=PASG_VERSION,config=cfg,models="TabPFN",source=source$origin,
    source_model_config=if(is.null(source$result$source_model_config))source$result$config else source$result$source_model_config,
    features=source$result$features,source_fingerprint=source$result$source_fingerprint,
    predictions=prepared$predictions,cv_predictions=prepared$selected$cv_raw,thresholds=prepared$thresholds,
    metrics=prepared$metrics,pr=prepared$pr,roc=prepared$roc,calibration_bins=prepared$calibration_bins,
    calibration_smooth=prepared$calibration_smooth,dca=prepared$dca,dca_display=prepared$dca_display,
    subgroup_source=subgroup_source$origin,subgroup_results=subgroup_source$result,
    subgroup_patient_audit=verified$data,subgroup_performance=estimates$long,subgroup_wide=estimates$wide,
    subgroup_availability=estimates$availability,validation_match_audit=verified$audit,
    combined_layout=panel_map,combined_geometry=geometry,manifest=manifest,output_dir=cfg$output_dir)
  output<-c(output,pa3_outcome_metadata(prepared))
  saveRDS(output,file.path(cfg$output_dir,"PA_TabPFN_ThreeCohorts_ValidationSubgroups_Combined_Complete.rds"),version=3)
  capture.output(utils::sessionInfo(),file=file.path(cfg$output_dir,"R_sessionInfo.txt"))
  unlink(file.path(cfg$output_dir,".graphics_tmp"),recursive=TRUE)
  print(estimates$wide[,c("Display_Modifier","Group","N",PASG_METRICS)],row.names=FALSE)
  below<-sum(estimates$long$Outside_Display_Window,na.rm=TRUE)
  message("完成：第一行A-D保留，第二行仅E，共8条线；实线实心圆、短密虚线空心圆，纵轴0.38–1.02。")
  if(below>0L)message(below,"个亚组指标位于指定y轴视窗外；完整原值保留于Validation84_Subgroup_Classification_Performance_Long.csv。")
  message("已保存2份PDF",if(cfg$save_png)" + 2份PNG"else"","及完整表格/RDS：",cfg$output_dir)
  invisible(output)
}

if(isTRUE(getOption("pa.tabpfnsg.autorun",TRUE))) {
  PA_TABPFN_3COHORT_SUBGROUP_RESULTS<-run_pa_tabpfn_three_cohorts_subgroups()
}
