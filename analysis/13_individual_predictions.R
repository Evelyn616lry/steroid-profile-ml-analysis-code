# =============================================================================
# v9_1112 完整版 2026-11-12（基于用户上传的v9）
# 默认前瞻数据：Prospective_58_最新1112.csv；39、42号的Result均应为1。
# 同时兼容Validation_B_58_最新1112.csv及两个文件名的(1)下载副本，优先读取Prospective_58。
# 以最新CSV的Result重新计算分类、分层成功率、校准、准确率、亚组和误判分析。
# 复用冻结预测、锁定阈值、B=2000 bootstrap预测及SHAP，不重新拟合模型。
# 只接受已确认的39、42号0→1标签修正；其余标签或7个模型输入不一致时停止。
# 输出00_Outcome_Label_Audit.csv与00b_Outcome_Label_Changes.csv；不改写输入CSV/RDS。
# 下方保留v9全部分析、图形、10份个体报告及运行入口。
# -----------------------------------------------------------------------------
# v9 合并版 2026-11-01（基于v8；其余分析与输出不变）
# 运行：source(file.choose(), encoding = "UTF-8")；路径与参数见下方PA_V9_CONFIG，运行前核对与v7运行入口相同。
# - 个体报告：各队列该层完全成功率括号内改用逗号，如“85.9% (55/64, 95% CI 75.0–93.4%)”。
# - Fig4_Applicability_Domain_NoPatientNumbers：B图横轴标题分两行（标题宽于方框时自动分行），B图右侧留白恢复15点；
#   标注版Fig4方框较宽，横轴标题仍为一行。
# -----------------------------------------------------------------------------
# v8 合并版 2026-11-01（基于v7；原运行入口Run_PA_TabPFN_Prospective58_v7.R已并入本文件，只需运行这一个文件）
# - 个体报告：去掉PDF首页空白页（先构建图形再打开输出设备）；标题去掉“(research use only)”；概率条横轴加刻度；
#   标题改为“Predicted probability: 0.963 …”，概率值红色；适用性图说明改为一行
#   “Light bar: training P1–P99. Dark bar: middle 50%. Red point: outside training P1–P99.”；
#   “Research use only. The effect …”；“(known only after follow-up, shown for illustration)”；
#   报告中其余“;”一律改为“.”，其后首个单词首字母大写。
# - Fig4_Applicability_Domain_NoPatientNumbers：两个方框边长缩短为原来的3/4（4.8 → 3.6英寸）；标注版不变。
# -----------------------------------------------------------------------------
# v7 完整个体分析脚本 2026-11-01（基于v6；其余分析与输出不变）
# - Fig4：另存一版不标注患者编号的图（Fig4_Applicability_Domain_NoPatientNumbers）；原标注版保留。
# - 个体报告：删去页首“Prospective patient … | frozen TabPFN V2 … | outcome …”一行；概率条增加横轴线；
#   删去“How to read this report”及其前三条说明；Summary改写（Outcome stratum加粗并另起一行写训练、验证、
#   前瞻三队列该层完全成功率；删去At the locked threshold一句；Prediction stability、Applicability、
#   Main contributing steroids加粗）并移到页末两行加粗说明之前；页末文字两端对齐，左右留白相等。
# - 个体报告增加第37、43例（共10例）。
# - 无图形设备时量取文字宽度改用临时Cairo PDF设备（正确处理≤、≥、–等字符），不影响输出。
# -----------------------------------------------------------------------------
# v6 完整个体分析脚本 2026-11-01（基于v5；其余分析与输出不变）
# - Fig3：按Figure05_Combined_OE_AUROC_OneMinusBrier的字体、字号、线宽和列间距重排；KCNJ5统一字体并斜体；
#   列标题紧靠表格（不接触），表格纵向紧凑。
# - Fig4：A图例加粗、分三行对齐、移入方框右下角；9、17号编号与引线同图B（红色粗体）；B图例加粗、移入方框顶部；
#   两个方框均为正方形；B横轴标题一行。
# - 个体报告：第6、9、11、12、17、22、33、40例。
# - 新增预测准确率：前瞻队列（及训练OOF、验证）总体与低/中/高三层准确率（Clopper-Pearson 95% CI），
#   以及影响准确率的因素（探索性）：14–16表、README与草稿。
# -----------------------------------------------------------------------------
# v4 完整个体分析脚本 2026-11-01
# 本文件基于用户提供的Individual_Level_Complete_v3.R，保留全部分析模块。
# - 三层缓解率：Clopper-Pearson精确95% CI，一位小数；默认复用0.38/0.65。
# - Report_Patient11/17：上方为修改4参考样式的SHAP箭头瀑布图；适用性图改为其下方全宽显示。
# - Fig3：参考claude版及调整9脚本；验证/前瞻成对行，N/O/E表、O/E森林图、AUROC与1-Brier条图。
#   Overall、Gender、Age、AVS、KCNJ5共9组；图3采用独立固定种子20261021、2000次患者bootstrap。
# - Fig4B：红色超范围点标注原始前瞻患者编号；与报告编号一致，绝不使用预测排序后的Rank替代。
# - 复用冻结概率、锁定阈值、已有SHAP和B=2000训练bootstrap缓存；本脚本不调用Python。
# - Age分界53 years，AVS分界LI=16；缺失值不填补为任何一组，另存各分层可用人数。
# 运行：source(file.choose(), encoding="UTF-8")；默认不覆盖已有输出。
# =============================================================================
# =============================================================================
# PA研究：前瞻性58例——冻结TabPFN V2的个体患者层面分析（模块四）
# 人群层面的AUROC和校准说明不了单个预测是否可靠。本脚本回答三个问题：每个预测有多稳定、模型依据什么、
# 哪些患者超出了模型的适用范围。
#
# 1. 个体预测不稳定性（Riley & Collins 2023）：训练集196例的bootstrap样本分别作为TabPFN上下文
#    （同一预训练权重、7个类固醇、同一超参数；预处理按样本重估；不调参、不训练），重新预测58例；冻结模型本身不变。
#    输出每例95%不确定区间、不稳定性图（冻结p̂对bootstrap p̂）、平均绝对预测误差MAPE、
#    分类不稳定指数CII（在0.424处分类与冻结模型不同的bootstrap比例），并列出CII>0.2的患者。
#    bootstrap再预测需要Python/TabPFN，已由前瞻专图C脚本完成；本脚本只读取其结果，不需要Python。
#    默认读取最新的 Prospective58_FigureC_EH_*/Prospective58_Bootstrap_Predictions.rds（2000次，与图A及图注一致）。
#    200次那份与2000次的前200次完全相同（同一种子）；只用200次：options(pa.ind.B_prefer = 200L)。
# 2. SHAP个例：TP、TN、FP、FN各取离阈值最远的一例（错误例即高置信度错误）画瀑布图；另给四类患者的平均SHAP。
# 3. 误判分析：FP对TN、FN对TP比较性别、年龄、KCNJ5、AVS LI、结节大小、高血压病程、降压药种数；
#    在验证集与前瞻队列中分别检查Gender、Age、AVS和KCNJ5亚组是否被高估（平均预测概率−实际完全成功率、假阳性比例、
#    以logit p̂为offset且只含亚组项的logistic模型）。
#    结节大小、病程、降压药种数取自模块三的补充文件 Prospective58_ClinicalScore_Variables.csv；
#    文件不存在时这三项显示 not available，其余分析照常。
# 4. 适用域：每例7个类固醇是否在训练集P1–P99内；对数标准化空间中到训练集中心的Mahalanobis距离和到最近
#    训练患者的欧氏距离，以训练患者留一法距离的P95（边缘）、P99（超出）为界；敏感性分析报告去掉这些患者后的性能。
# 5. 个体预测总览图：58例按p̂排序，带不确定区间，按实际结局着色，标出阈值与三层风险分组；
#    橙色区间为CII>0.2，菱形为类固醇谱不典型者；右侧各层完全成功率附Clopper-Pearson精确95% CI（保留一位小数）。
#    三队列各层成功率及95% CI另存12表（个体报告中的分层成功率同样带CI）。
# 6. 一页式个体报告：默认第6、9、11、12、17、22、33、37、40、43例（预测概率及区间、风险层、主要贡献激素、适用域提示），作补充图。
# 7. 预测准确率：锁定阈值下判对的比例，总体及低、中、高三层（Clopper-Pearson精确95% CI）；
#    影响因素（探索性）：风险层、实际结局、CII、不确定区间是否跨阈值、适用域、性别、年龄、KCNJ5、AVS LI，
#    分类变量用Fisher精确检验（2×2给条件MLE比值比），连续变量用Wilcoxon秩和检验及单变量logistic回归。
#
# 运行：source(file.choose(), encoding = "UTF-8")
# 输出：${PA_WORK_DIR}/ 下新建
#       Prospective58_Individual_Level_年月日_时分秒/（每次新建，不覆盖旧结果）
# 需要R包ggplot2（≥3.4）、patchwork、ggrepel和pROC；补充文件为Excel时需要readxl。
#
# 可选设置（source前运行）：
# options(pa.ind.B_prefer = 200L)                    # 只用200次bootstrap
# options(pa.ind.boot_rds = "/路径/Prospective58_Bootstrap_Predictions.rds")
# options(pa.ind.report_patients = c(11L, 17L))      # 个体报告的患者（前瞻组内编号1–58）；默认6、9、11、12、17、22、33、37、40、43
# options(pa.ind.cases = c(TP=11L, TN=43L, FP=37L, FN=17L))  # 指定SHAP个例
# options(pa.ind.cii_cut = 0.2)                      # CII界值
# options(pa.ind.report_outcome = FALSE)             # 个体报告不显示实际结局
# options(pa.ind.fig3_cohorts = "Prospective")       # Fig3仅显示前瞻队列；默认验证+前瞻
# options(pa.ind.fig3_families = c("Sex","KCNJ5"))   # Fig3仅显示Gender与KCNJ5（仍保留Overall）
# options(pa.ind.fig3_B = 2000L, pa.ind.fig3_seed = 20261021L) # 图3描述性患者bootstrap；不重新训练模型
# =============================================================================

PAIND_VERSION <- "2026-11-12-prospective58-individual-level-v9-Prospective1112-LatestOutcomes"
PAIND_PARENT <- Sys.getenv("PA_WORK_DIR", unset = ".")
PAIND_MAIN_DIR <- file.path(PAIND_PARENT,"PA29_Top7_17Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1015")
PAIND_RESULTS <- file.path(PAIND_MAIN_DIR,"PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds")
PAIND_SHAP <- file.path(PAIND_MAIN_DIR,"02_17Models_CV5x20_ABscore",
  "SHAP_TabPFN_V2_Top7_Validation84_Prospective58_SharedBackground","TabPFN_SHAP_Both_Cohorts_Results.rds")
PAIND_DEV_CSV <- file.path(PAIND_PARENT,"Training_Test_196+84_280.csv")
PAIND_PRO_FILENAME <- "Prospective_58_最新1112.csv"
PAIND_PRO_CSV <- file.path(PAIND_PARENT,PAIND_PRO_FILENAME)
PAIND_CLINICAL <- file.path(PAIND_PARENT,"Prospective58_ClinicalScore_Variables.csv")

# 运行设置（原v7运行入口的PA_V7_CONFIG）。通常只需确认work_dir；文件不在默认位置时填写绝对路径，留空则用默认位置。
PA_V9_CONFIG <- list(
  work_dir = PAIND_PARENT,
  main_rds = "",      # PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds
  boot_rds = "",      # Prospective58_Bootstrap_Predictions.rds，B=2000
  shap_rds = "",      # TabPFN_SHAP_Both_Cohorts_Results.rds
  dev_csv = "",       # Training_Test_196+84_280.csv
  pro_csv = "",       # Prospective_58_最新1112.csv；留空时从work_dir读取该文件
  clinical = "",      # 可选：Prospective58_ClinicalScore_Variables.csv；缺失仍可运行
  dpi = 600L,
  install = TRUE      # 自动安装缺少的ggplot2、patchwork、ggrepel、pROC
)
# 本文件路径（写入运行记录）；source()时取得，交互粘贴运行时为NA
PAIND_SCRIPT_FILE <- local({
  p <- NA_character_
  for (fr in sys.frames()) {
    z <- get0("ofile", envir = fr, inherits = FALSE)
    if (is.character(z) && length(z) == 1L && !is.na(z) && nzchar(z)) p <- z
  }
  if (is.na(p)) p else normalizePath(p, winslash = "/", mustWork = FALSE)
})
PAIND_FEATURES <- c("A18OHF","A18OXOF","A18OH11DOX","T","A18OHB","Cortisone","Androstenedione")
PAIND_LABELS <- c(A18OHF="18-OHF",A18OXOF="18-OXOF",A18OH11DOX="18-OH-DOC",T="T",A18OHB="18-OHB",
  Cortisone="Cortisone",Androstenedione="Androstenedione")
PAIND_UNITS <- c(A18OHF="pg/mL",A18OXOF="pg/mL",A18OH11DOX="pg/mL",T="ng/mL",A18OHB="pg/mL",
  Cortisone="ng/mL",Androstenedione="ng/mL")
PAIND_NO <- "#A52C60"; PAIND_YES <- "#F7D13D"; PAIND_BLUE <- "#3B7EA1"; PAIND_ORANGE <- "#D97628"; PAIND_RED <- "#B2182B"
PAIND_TIER_COL <- c(Low="#F6E7EE",Intermediate="#F1F1F1",High="#FDF6DA")
PAIND_CAT_COL <- c(TP="#C79A00",FN="#F0D27A",TN="#A52C60",FP="#D98BAE")
PAIND_CASES <- data.frame(Category=c("TP","TN","FP","FN"),
  Title=c("True positive","True negative","False positive","False negative"),stringsAsFactors=FALSE)

# ---- 选项与准备 -----------------------------------------------------------------------
paind_options <- function() {
  op <- function(n,d) getOption(paste0("pa.ind.",n),d)
  o <- list(input=op("input",""),boot_rds=op("boot_rds",""),B_prefer=op("B_prefer",2000L),
    shap_rds=op("shap_rds",""),dev_csv=op("dev_csv",""),pro_csv=op("pro_csv",""),clinical=op("clinical",""),
    output_parent=op("output_parent",PAIND_PARENT),cii_cut=op("cii_cut",.2),tier_cuts=op("tier_cuts",c(.38,.65)),
    tier_npv=op("tier_npv",.85),tier_ppv=op("tier_ppv",.85),tier_min_n=op("tier_min_n",20L),tier_step=op("tier_step",.01),
    cases=op("cases",NULL),report_patients=op("report_patients",c(6L,9L,11L,12L,17L,22L,33L,37L,40L,43L)),scatter_B=op("scatter_B",200L),
    gender_male_code=op("gender_male_code","1"),kcnj5_mutant_code=op("kcnj5_mutant_code","1"),
    B_sub=op("B_sub",2000L),seed=op("seed",20261031L),report_outcome=op("report_outcome",TRUE),
    install=op("install",TRUE),dpi=op("dpi",600L),font=op("font","sans"),tags=op("tags",TRUE),
    axis_title_size=op("axis_title_size",14),age_cut=op("age_cut",53),avs_cut=op("avs_cut",16),
    fig3_families=op("fig3_families",c("Sex","Age","AVS_LI","KCNJ5")),
    fig3_cohorts=op("fig3_cohorts",c("Validation","Prospective")),
    fig3_seed=op("fig3_seed",20261021L),fig3_B=op("fig3_B",2000L),fig3_unit_in=op("fig3_unit_in",.32))
  for(nm in c("input","boot_rds","shap_rds","dev_csv","pro_csv","clinical","output_parent","font"))
    if(!is.character(o[[nm]])||length(o[[nm]])!=1L||is.na(o[[nm]]))stop("pa.ind.",nm,"须为单个字符串。",call.=FALSE)
  int1 <- function(nm,lo,hi) {
    z<-o[[nm]]
    if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<lo||z>hi||z!=round(z))
      stop("pa.ind.",nm,"须为",lo,"至",hi,"的整数。",call.=FALSE)
    as.integer(z)
  }
  num1 <- function(nm,lo,hi) {
    z<-o[[nm]]
    if(length(z)!=1L||!is.numeric(z)||!is.finite(z)||z<=lo||z>=hi)stop("pa.ind.",nm,"须在(",lo,", ",hi,")内。",call.=FALSE)
    as.numeric(z)
  }
  o$tier_min_n<-int1("tier_min_n",5,150);o$scatter_B<-int1("scatter_B",20,5000);o$B_sub<-int1("B_sub",200,20000)
  o$seed<-int1("seed",1,2147483000);o$dpi<-int1("dpi",72,1200)
  o$cii_cut<-num1("cii_cut",0,1);o$tier_npv<-num1("tier_npv",.5,1);o$tier_ppv<-num1("tier_ppv",.5,1)
  o$tier_step<-num1("tier_step",0,.1);o$axis_title_size<-num1("axis_title_size",0,40)
  o$age_cut<-num1("age_cut",0,120);o$avs_cut<-num1("avs_cut",0,1000)
  o$fig3_seed<-int1("fig3_seed",1,2147483000);o$fig3_B<-int1("fig3_B",200,20000)
  o$fig3_unit_in<-num1("fig3_unit_in",.1,.8)
  for(nm in c("fig3_families","fig3_cohorts")) {
    allowed<-if(nm=="fig3_families")c("Sex","Age","AVS_LI","KCNJ5") else c("Validation","Prospective")
    z<-o[[nm]]
    if(!is.character(z)||!length(z)||anyNA(z)||any(!z%in%allowed)||anyDuplicated(z))
      stop("pa.ind.",nm,"须为以下项目的不重复字符向量：",paste(allowed,collapse=", "),call.=FALSE)
    o[[nm]]<-allowed[allowed%in%z]  # 固定参考顺序，显示筛选不改变bootstrap顺序
  }
  z<-o$B_prefer
  if(length(z)!=1L||!(is.na(z)||(is.numeric(z)&&z>=20&&z==round(z))))
    stop("pa.ind.B_prefer须为NA或bootstrap次数（如200L、2000L）。",call.=FALSE)
  for(nm in c("report_outcome","install","tags"))
    if(!is.logical(o[[nm]])||length(o[[nm]])!=1L||is.na(o[[nm]]))stop("pa.ind.",nm,"须为TRUE或FALSE。",call.=FALSE)
  z<-o$report_patients
  if(!is.numeric(z)||!length(z)||any(!is.finite(z))||any(z<1|z>58|z!=round(z))||anyDuplicated(z))
    stop("pa.ind.report_patients须为不重复的前瞻组内编号（1–58），例如c(6L,9L,11L,12L,17L,22L,33L,37L,40L,43L)。",call.=FALSE)
  o$report_patients<-sort(as.integer(z))
  if(!is.null(o$tier_cuts)) {
    z<-o$tier_cuts
    if(!is.numeric(z)||length(z)!=2L||any(!is.finite(z))||z[1]<=0||z[2]>=1||z[1]>=z[2])
      stop("pa.ind.tier_cuts须为两个递增且在(0,1)内的数。",call.=FALSE)
  }
  if(!is.null(o$cases)) {
    z<-o$cases
    if(!is.numeric(z)||is.null(names(z))||!all(names(z)%in%PAIND_CASES$Category)||anyDuplicated(names(z)))
      stop("pa.ind.cases须为命名整数，例如c(TP=11L,TN=43L,FP=37L,FN=17L)。",call.=FALSE)
  }
  o$gender_male_code<-as.character(o$gender_male_code)[1];o$kcnj5_mutant_code<-as.character(o$kcnj5_mutant_code)[1]
  o
}

paind_packages <- function(o) {
  pk<-c("ggplot2","patchwork","ggrepel","pROC")
  miss<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(miss)&&isTRUE(o$install))utils::install.packages(miss,repos="https://cloud.r-project.org")
  miss<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
  if(length(miss))stop("请先安装R包：",paste(miss,collapse=", "),call.=FALSE)
  if(utils::packageVersion("ggplot2")<"3.4.0")stop("需要ggplot2>=3.4.0，请更新ggplot2。",call.=FALSE)
  invisible(TRUE)
}

paind_new_dir <- function(parent,stem="Prospective58_Individual_Level") {
  parent<-path.expand(parent);dir.create(parent,recursive=TRUE,showWarnings=FALSE)
  if(!dir.exists(parent))stop("无法创建输出父文件夹：",parent,call.=FALSE)
  base<-file.path(normalizePath(parent,winslash="/",mustWork=TRUE),paste0(stem,"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  out<-base;i<-1L
  while(file.exists(out)){i<-i+1L;out<-sprintf("%s_%02d",base,i)}
  if(!dir.create(out))stop("无法创建输出文件夹：",out,call.=FALSE)
  normalizePath(out,winslash="/",mustWork=TRUE)
}

paind_seed <- function(seed,expr) {
  had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  old<-if(had)get(".Random.seed",envir=.GlobalEnv) else NULL
  on.exit({if(had)assign(".Random.seed",old,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection");force(expr)
}

paind_y <- function(x) {
  z<-tolower(trimws(as.character(x)));y<-rep(NA_integer_,length(z))
  y[z%in%c("0","no","false")]<-0L;y[z%in%c("1","yes","true")]<-1L
  y
}

# 依次尝试UTF-8（含BOM）、GB18030、系统默认编码；出现编码警告即换下一种，避免静默截断
paind_read_csv <- function(path) {
  for(enc in c("UTF-8-BOM","GB18030","")) {
    warned<-FALSE
    z<-tryCatch(withCallingHandlers(utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
      fileEncoding=enc,na.strings=c("","NA")),warning=function(w){warned<<-TRUE;invokeRestart("muffleWarning")}),
      error=function(e)NULL)
    if(is.data.frame(z)&&ncol(z)>1L&&(!warned||!nzchar(enc)))return(z)
  }
  stop("无法读取：",path,call.=FALSE)
}
paind_read_table <- function(path) {
  if(grepl("\\.xlsx?$",path,ignore.case=TRUE)) {
    if(!requireNamespace("readxl",quietly=TRUE))stop("读取Excel需要readxl包；请安装readxl或另存为CSV。",call.=FALSE)
    return(as.data.frame(readxl::read_excel(path),stringsAsFactors=FALSE))
  }
  paind_read_csv(path)
}
paind_col <- function(d,nm) {i<-match(tolower(nm),tolower(trimws(names(d))));if(is.na(i))NULL else d[[i]]}
paind_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

# 已核对的结局修正按原始CSV数据行号SourceRow识别，不按概率排序后的Rank识别。
# Result=1表示本研究的完全成功/缓解结局；本函数不把CSV中的0静默改为1。
paind_confirmed_outcome_change <- function(row,from,to) {
  !is.na(row)&!is.na(from)&!is.na(to)&row%in%c(39L,42L)&from==0L&to==1L
}

paind_pro_csv_path <- function(o) {
  path<-o$pro_csv
  if(nzchar(path)) {
    path<-path.expand(path)
    if(!file.exists(path))stop("找不到指定的最新前瞻CSV：",path,
      "。请在PA_V9_CONFIG$pro_csv填写有效路径。",call.=FALSE)
  } else {
    script_dir<-if(is.character(PAIND_SCRIPT_FILE)&&length(PAIND_SCRIPT_FILE)==1L&&
      !is.na(PAIND_SCRIPT_FILE)&&nzchar(PAIND_SCRIPT_FILE))dirname(PAIND_SCRIPT_FILE)else character()
    roots<-unique(c(o$output_parent,script_dir,getwd()))
    filenames<-c(PAIND_PRO_FILENAME,"Validation_B_58_最新1112.csv",
      "Prospective_58_最新1112(1).csv","Validation_B_58_最新1112(1).csv")
    candidates<-unique(unlist(lapply(filenames,function(n)file.path(roots,n)),use.names=FALSE))
    candidates<-candidates[file.exists(candidates)]
    if(length(candidates))path<-candidates[1L]else {
      if(!interactive())stop("找不到",PAIND_PRO_FILENAME,
        "；请将该文件放入工作目录，或填写PA_V9_CONFIG$pro_csv。",call.=FALSE)
      message("请选择最新前瞻58例CSV：",PAIND_PRO_FILENAME)
      path<-file.choose()
    }
  }
  if(!grepl("\\.csv$",path,ignore.case=TRUE))stop("最新前瞻数据须为CSV文件。",call.=FALSE)
  normalizePath(path,winslash="/",mustWork=TRUE)
}

paind_apply_latest_outcomes <- function(o,M,b) {
  path<-paind_pro_csv_path(o);P<-paind_read_csv(path);d<-b$prospective
  if(nrow(P)!=58L||!"Result"%in%names(P))
    stop("最新前瞻CSV须含58个数据行及Result列。",call.=FALSE)
  sr<-d$SourceRow
  if(anyNA(sr)||anyDuplicated(sr)||!setequal(sr,seq_len(58L)))
    stop("前瞻SourceRow须完整对应原始CSV的1–58行。",call.=FALSE)
  y<-paind_y(P$Result)[sr]
  if(anyNA(y))stop("最新前瞻CSV的Result须为0/1且无缺失。",call.=FALSE)
  if(any(y[match(c(39L,42L),sr)]!=1L))
    stop("39、42号Result尚未修正为1；请选择Prospective_58_最新1112.csv。",call.=FALSE)
  z<-M$pred[as.character(M$pred$Set)=="Prospective",,drop=FALSE]
  m<-match(as.character(sr),trimws(as.character(z$SourceRow)))
  if(anyNA(m))stop("最新前瞻CSV与主分析SourceRow无法匹配。",call.=FALSE)
  cached<-paind_y(d$Actual);main_y<-paind_y(z$Actual[m])
  check<-function(old,label) {
    bad<-which(is.na(old)|(old!=y&!paind_confirmed_outcome_change(sr,old,y)))
    if(length(bad))stop(label,"与最新CSV的Result不一致（SourceRow ",
      paste(sr[bad],collapse=", "),"）。仅允许39、42号已确认的0→1修正；请核对患者顺序及缓存。",call.=FALSE)
  }
  check(cached,"bootstrap缓存");check(main_y,"主分析缓存")
  category<-function(yy)ifelse(d$Probability>=b$threshold,ifelse(yy==1L,"TP","FP"),ifelse(yy==1L,"FN","TN"))
  audit<-data.frame(CohortRow=d$CohortRow,SourceRow=sr,
    Actual_Bootstrap_Cache=cached,Actual_Main_Cache=main_y,Actual_Latest_CSV=y,
    Probability=d$Probability,Category_Bootstrap_Cache=category(cached),Category_Latest=category(y),
    Outcome_Updated=cached!=y|main_y!=y,Latest_CSV=path,stringsAsFactors=FALSE)
  d$Actual_Bootstrap_Cache<-cached;d$Actual_Main_Cache<-main_y
  d$Actual<-y;d$Outcome_Updated<-audit$Outcome_Updated
  d$Latest_Outcome_Applied<-TRUE;b$prospective<-d
  list(b=b,file=path,audit=audit)
}

paind_outcome_audit_lines <- function(R) {
  a<-R$outcome_audit;ids<-a$SourceRow[a$Outcome_Updated]
  c(paste0("最新结局来源：",R$outcome_source),
    sprintf("最新Result：1=%d例，0=%d例；39、42号均为1。",sum(a$Actual_Latest_CSV==1L),sum(a$Actual_Latest_CSV==0L)),
    paste0("与任一冻结缓存标签不同的SourceRow：",if(length(ids))paste(ids,collapse=", ") else "无（缓存已同步）"),
    "预测概率、冻结阈值、bootstrap预测与SHAP值保持不变；所有结局相关汇总使用最新Result。")
}

# ---- 读取输入 -------------------------------------------------------------------------
paind_load_main <- function(o) {
  path<-o$input
  if(!nzchar(path)&&file.exists(PAIND_RESULTS))path<-PAIND_RESULTS
  if(nzchar(path)) {
    if(!file.exists(path))stop("找不到主分析结果：",path,call.=FALSE)
    src<-normalizePath(path,winslash="/",mustWork=TRUE);message("主分析结果：",src);result<-readRDS(src)
  } else if(exists("PA17_RESULTS",envir=.GlobalEnv,inherits=FALSE)) {
    result<-get("PA17_RESULTS",envir=.GlobalEnv);src<-"session object PA17_RESULTS"
  } else {
    if(!interactive())stop("请用options(pa.ind.input='主分析完整结果RDS')指定输入。",call.=FALSE)
    message("请选择主分析完整结果RDS（PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds）。")
    src<-normalizePath(file.choose(),winslash="/",mustWork=TRUE);result<-readRDS(src)
  }
  p<-if(is.list(result))result[["predictions"]] else NULL
  if(!is.data.frame(p)||!all(c("Set","Model","SourceRow","Actual","Probability")%in%names(p)))
    stop("所选对象不是主分析完整结果。",call.=FALSE)
  th<-result[["thresholds"]]
  if(!is.data.frame(th)||!all(c("Model","Youden_Threshold")%in%names(th)))stop("主分析结果缺少阈值表。",call.=FALSE)
  th<-th[as.character(th$Model)=="TabPFN",,drop=FALSE]
  thr<-suppressWarnings(as.numeric(as.character(th$Youden_Threshold)))[1]
  if(!is.finite(thr))stop("主分析结果缺少TabPFN训练OOF Youden阈值。",call.=FALSE)
  list(result=result,source=src,pred=p[as.character(p$Model)=="TabPFN",,drop=FALSE],thr=thr)
}

# 默认取文件夹名时间最新者；设置B_prefer时只在该B的文件中选
paind_find_boot <- function(o) {
  if(nzchar(o$boot_rds)) {
    if(!file.exists(o$boot_rds))stop("找不到bootstrap结果：",o$boot_rds,call.=FALSE)
    return(normalizePath(o$boot_rds,winslash="/",mustWork=TRUE))
  }
  dirs<-list.files(o$output_parent,pattern="^Prospective58_FigureC_EH_[0-9]{8}_[0-9]{6}",full.names=TRUE)
  cand<-file.path(sort(dirs,decreasing=TRUE),"Prospective58_Bootstrap_Predictions.rds");cand<-cand[file.exists(cand)]
  if(length(cand)&&!is.na(o$B_prefer)) {
    Bs<-vapply(cand,function(f)tryCatch(as.integer(readRDS(f)[["B"]])[1],error=function(e)NA_integer_),integer(1))
    cand<-cand[!is.na(Bs)&Bs==as.integer(o$B_prefer)]
    if(!length(cand))stop("没有找到B=",o$B_prefer,"的Prospective58_Bootstrap_Predictions.rds。",call.=FALSE)
  }
  if(length(cand))return(normalizePath(cand[1],winslash="/",mustWork=TRUE))
  if(!interactive())stop("找不到Prospective58_Bootstrap_Predictions.rds；请先运行前瞻专图C脚本（计算模式），",
    "或用options(pa.ind.boot_rds=路径)指定。",call.=FALSE)
  message("请选择前瞻专图C脚本生成的Prospective58_Bootstrap_Predictions.rds。")
  normalizePath(file.choose(),winslash="/",mustWork=TRUE)
}

paind_load_boot <- function(path,M) {
  b<-readRDS(path);message("bootstrap再预测结果：",path)
  need<-c("B","threshold","training","validation","prospective","boot_prospective","boot_validation")
  if(!is.list(b)||!all(need%in%names(b)))stop("所选文件不是前瞻专图C脚本生成的Prospective58_Bootstrap_Predictions.rds。",call.=FALSE)
  cols<-c("CohortRow","SourceRow","Actual","Probability")
  for(k in c("training","validation","prospective"))
    if(!is.data.frame(b[[k]])||!all(cols%in%names(b[[k]])))stop("bootstrap结果中",k,"表的列不完整。",call.=FALSE)
  if(nrow(b$training)!=196L||nrow(b$validation)!=84L||nrow(b$prospective)!=58L)stop("bootstrap结果的队列例数不对。",call.=FALSE)
  B<-as.integer(b$B)[1]
  if(!is.matrix(b$boot_prospective)||nrow(b$boot_prospective)!=B||ncol(b$boot_prospective)!=58L||anyNA(b$boot_prospective))
    stop("前瞻组bootstrap预测矩阵不完整。",call.=FALSE)
  if(!is.matrix(b$boot_validation)||nrow(b$boot_validation)!=B||ncol(b$boot_validation)!=84L||anyNA(b$boot_validation))
    stop("验证组bootstrap预测矩阵不完整。",call.=FALSE)
  # 矩阵各列对应队列表各行；按组内编号排序，矩阵列同步调整
  for(k in c("validation","prospective")) {
    mk<-paste0("boot_",k);i<-order(b[[k]]$CohortRow)
    b[[k]]<-b[[k]][i,,drop=FALSE];rownames(b[[k]])<-NULL;b[[mk]]<-b[[mk]][,i,drop=FALSE]
  }
  sets<-c(training="Training",validation="Validation",prospective="Prospective")
  for(k in names(sets)) {
    d<-b[[k]];d$CohortRow<-as.integer(d$CohortRow);d$SourceRow<-as.integer(d$SourceRow)
    d$Actual<-as.integer(d$Actual);d$Probability<-as.numeric(d$Probability);b[[k]]<-d
    z<-M$pred[as.character(M$pred$Set)==sets[[k]],,drop=FALSE]
    if(nrow(z)!=nrow(d)||anyNA(z$SourceRow)||anyDuplicated(trimws(as.character(z$SourceRow))))
      stop(sets[[k]],"的主分析患者编号不完整或重复。",call.=FALSE)
    m<-match(as.character(d$SourceRow),trimws(as.character(z$SourceRow)))
    if(anyNA(m))stop(sets[[k]],"的SourceRow与主分析不一致。",call.=FALSE)
    ya<-paind_y(z$Actual[m])
    allowed<-if(k=="prospective")paind_confirmed_outcome_change(d$SourceRow,d$Actual,ya)|
      paind_confirmed_outcome_change(d$SourceRow,ya,d$Actual) else rep(FALSE,nrow(d))
    if(anyNA(ya)||anyNA(d$Actual)||any(!d$Actual%in%c(0L,1L))||any(ya!=d$Actual&!allowed))
      stop(sets[[k]],"的结局与主分析不一致。",call.=FALSE)
    mp<-paind_num(z$Probability[m])
    if(any(!is.finite(mp))||any(!is.finite(d$Probability))||any(d$Probability<0|d$Probability>1)||
        max(abs(mp-d$Probability))>1e-6)stop(sets[[k]],"的冻结预测与主分析不一致。",call.=FALSE)
  }
  b$threshold<-as.numeric(b$threshold)[1]
  if(abs(b$threshold-M$thr)>1e-8)stop("bootstrap结果的阈值与主分析不一致。",call.=FALSE)
  b$B<-B;b$file<-path;b
}

paind_load_shap <- function(o,pro) {
  path<-o$shap_rds
  if(!nzchar(path)&&file.exists(PAIND_SHAP))path<-PAIND_SHAP
  if(!nzchar(path)) {
    if(!interactive())stop("找不到前瞻SHAP结果；请用options(pa.ind.shap_rds=路径)指定。",call.=FALSE)
    message("请选择前瞻性SHAP结果：TabPFN_SHAP_Both_Cohorts_Results.rds。");path<-file.choose()
  }
  if(!file.exists(path))stop("找不到前瞻SHAP结果：",path,call.=FALSE)
  path<-normalizePath(path,winslash="/",mustWork=TRUE);message("前瞻SHAP结果：",path)
  z<-readRDS(path);a<-if(is.list(z)&&is.list(z[["Prospective"]]))z[["Prospective"]] else z
  need<-c("S","probability","baseline","display","cohort_rows","source_rows","features","y")
  if(!is.list(a)||!all(need%in%names(a)))stop("所选RDS不是本研究的SHAP结果。",call.=FALSE)
  cohort<-a[["cohort"]]  # 用[[精确取名，避免$部分匹配到cohort_rows
  if(!is.null(cohort)&&!identical(as.character(cohort),"Prospective"))stop("所选SHAP结果不是前瞻58例。",call.=FALSE)
  f<-as.character(unlist(a$features))
  if(length(f)!=7L||!setequal(f,PAIND_FEATURES))stop("SHAP结果不是本研究7变量模型。",call.=FALSE)
  S<-as.matrix(a$S);storage.mode(S)<-"double";if(is.null(colnames(S)))colnames(S)<-f;S<-S[,f,drop=FALSE]
  lab<-a$labels;if(is.list(lab))lab<-unlist(lab)
  if(!is.null(lab)&&is.null(names(lab))&&length(lab)==length(f))names(lab)<-f
  if(is.null(lab)||!all(f%in%names(lab)))lab<-PAIND_LABELS[f]
  disp<-as.data.frame(a$display)
  if(!all(f%in%names(disp)))stop("SHAP结果缺少原始浓度显示值。",call.=FALSE)
  for(nm in f)disp[[nm]]<-as.numeric(disp[[nm]])
  out<-list(S=S,probability=as.numeric(a$probability),baseline=as.numeric(a$baseline)[1],display=disp,
    cohort_rows=as.integer(a$cohort_rows),source_rows=as.integer(a$source_rows),features=f,labels=lab[f],
    y=paind_y(a$y),file=path)
  if(nrow(S)!=58L||ncol(S)!=7L||nrow(disp)!=58L||length(out$probability)!=58L||length(out$y)!=58L||
     length(out$cohort_rows)!=58L||length(out$source_rows)!=58L||anyNA(out$cohort_rows)||
     anyDuplicated(out$cohort_rows)||!setequal(out$cohort_rows,seq_len(58L))||anyNA(out$source_rows)||
     anyDuplicated(out$source_rows)||anyNA(out$y)||!is.finite(out$baseline)||
     any(!is.finite(out$probability))||any(out$probability<0|out$probability>1))
    stop("SHAP须完整覆盖前瞻58例，且编号、结局与概率均有效。",call.=FALSE)
  if(any(!is.finite(S))||max(abs(out$baseline+rowSums(S)-out$probability))>1e-5)stop("SHAP加和与预测概率不一致。",call.=FALSE)
  m<-match(out$cohort_rows,pro$CohortRow)
  if(anyNA(m))stop("SHAP结果含前瞻58例以外的编号。",call.=FALSE)
  if(any(out$source_rows!=pro$SourceRow[m]))stop("SHAP的SourceRow与前瞻预测不一致。",call.=FALSE)
  allowed<-if("Latest_Outcome_Applied"%in%names(pro))pro$Latest_Outcome_Applied[m]%in%TRUE&
    paind_confirmed_outcome_change(out$source_rows,out$y,pro$Actual[m]) else rep(FALSE,58L)
  if(any(out$y!=pro$Actual[m]&!allowed))stop("SHAP结果中的结局与最新前瞻队列不一致。",call.=FALSE)
  if(max(abs(out$probability-pro$Probability[m]))>1e-5)stop("SHAP结果的概率与冻结预测不一致。",call.=FALSE)
  out$y_cached<-out$y;out$y<-as.integer(pro$Actual[m])
  out
}

# 临床特征与7个类固醇原始值：前瞻取最新1112 CSV，训练与验证取Training_Test_196+84_280.csv
paind_load_clinical <- function(o,M,b,shap) {
  cfg<-M$result[["config"]];notes<-character(0)
  pick<-function(opt,key,default) {
    if(nzchar(opt))return(opt)
    v<-if(is.list(cfg))unlist(cfg[[key]]) else NULL
    if(length(v)&&!is.na(v[1])&&nzchar(v[1])&&file.exists(v[1]))return(v[1])
    default
  }
  # 不回退到主分析RDS中保存的旧prospective_csv路径。
  pro_csv<-paind_pro_csv_path(o);dev_csv<-pick(o$dev_csv,"input_csv",PAIND_DEV_CSV)
  for(f in c(pro_csv,dev_csv))if(!file.exists(f))
    stop("找不到原始数据：",f,"（可用options(pa.ind.pro_csv / pa.ind.dev_csv)指定）。",call.=FALSE)
  P<-paind_read_csv(pro_csv);D<-paind_read_csv(dev_csv)
  need<-c("Result","AGE","Gender","KCNJ5","AVS",PAIND_FEATURES)
  for(z in list(list(P,pro_csv),list(D,dev_csv))) {
    miss<-setdiff(need,names(z[[1]]))
    if(length(miss))stop(z[[2]],"缺少列：",paste(miss,collapse=", "),call.=FALSE)
  }
  take<-function(X,d,lab) {
    if(any(d$SourceRow<1L|d$SourceRow>nrow(X)))stop(lab,"的SourceRow超出原始数据行数。",call.=FALSE)
    X<-X[d$SourceRow,,drop=FALSE];y<-paind_y(X$Result)
    if(anyNA(y)||any(y!=d$Actual))stop(lab,"原始数据的Result与预测表不一致，行号对应可能有误。",call.=FALSE)
    rownames(X)<-NULL;X
  }
  Pp<-take(P,b$prospective,"前瞻");Dv<-take(D,b$validation,"验证");Dt<-take(D,b$training,"训练")
  # 0/1或文字编码均可；默认Gender 1=男、KCNJ5 1=突变（可用options改）
  code_of<-function(x,yes_words,no_words,yes_code) {
    z<-tolower(trimws(as.character(x)));yc<-tolower(trimws(yes_code));out<-rep(NA,length(z))
    out[z%in%c(yes_words,yc)]<-TRUE;out[z%in%no_words|(z%in%c("0","1")&z!=yc)]<-FALSE
    out
  }
  male_of<-function(x)code_of(x,c("male","m","男","男性"),c("female","f","女","女性"),o$gender_male_code)
  mut_of<-function(x)code_of(x,c("mutant","mutation","mut","突变","突变型"),c("wild type","wildtype","wild-type","wt","野生型"),
    o$kcnj5_mutant_code)
  raw<-M$result[["prospective_raw"]]
  if(is.data.frame(raw)&&"Gender"%in%names(raw)&&nrow(raw)==nrow(P)) {
    lab<-tolower(trimws(as.character(raw$Gender[b$prospective$SourceRow])))
    if(all(lab%in%c("male","female"))&&any((lab=="male")!=male_of(Pp$Gender),na.rm=TRUE))
      stop("Gender编码与主分析中的性别文字不一致；请设置options(pa.ind.gender_male_code)。",call.=FALSE)
  }
  steroid<-function(X,lab) {
    S<-as.data.frame(lapply(stats::setNames(PAIND_FEATURES,PAIND_FEATURES),function(f)paind_num(X[[f]])))
    if(any(S<=0,na.rm=TRUE))stop(lab,"有类固醇浓度≤0，无法取对数。",call.=FALSE)
    S
  }
  St<-steroid(Dt,"训练");Sv<-steroid(Dv,"验证");Sp<-steroid(Pp,"前瞻")
  mm<-match(shap$cohort_rows,b$prospective$CohortRow)
  xx<-as.matrix(Sp[mm,shap$features]);yy<-as.matrix(shap$display[,shap$features])
  if(anyNA(mm)||any(is.na(xx)!=is.na(yy))||any(is.infinite(xx))||any(is.infinite(yy)))
    stop("最新CSV的7个模型输入与冻结SHAP记录不一致（缺失值或编号不匹配）。",call.=FALSE)
  delta<-abs(xx-yy);bad<-which(!is.na(delta)&delta>1e-6,arr.ind=TRUE)
  if(nrow(bad)) {
    details<-unique(sprintf("SourceRow %d: %s",shap$source_rows[bad[,1]],shap$features[bad[,2]]))
    stop("最新CSV的7个模型输入与冻结SHAP记录不一致：",paste(head(details,12L),collapse="；"),
      "。输入变化需先重新生成预测、bootstrap和SHAP，不能复用旧缓存。",call.=FALSE)
  }
  # 模块三补充文件：结节大小、高血压病程、降压药种数（仅前瞻队列）
  extra<-data.frame(Nodule_mm=rep(NA_real_,58),HTN_months=rep(NA_real_,58),N_drugs=rep(NA_real_,58))
  cpath<-if(nzchar(o$clinical))o$clinical else PAIND_CLINICAL
  if(nzchar(o$clinical)&&!file.exists(cpath))stop("找不到临床变量文件：",cpath,call.=FALSE)
  if(file.exists(cpath)) {
    cl<-paind_read_table(cpath);sr<-paind_col(cl,"SourceRow")
    if(is.null(sr))stop("临床变量文件须有SourceRow列（最新前瞻CSV中的数据行号1–58）。",call.=FALSE)
    sr<-sub("\\.0+$","",trimws(as.character(sr)));keep<-!is.na(sr)&nzchar(sr)   # 去掉Excel末尾空行
    cl<-cl[keep,,drop=FALSE];sr<-sr[keep]
    if(anyDuplicated(sr))stop("临床变量文件的SourceRow有重复。",call.=FALSE)
    m<-match(as.character(b$prospective$SourceRow),sr)
    res<-paind_col(cl,"Result")
    if(!is.null(res)) {
      ry<-paind_y(res)[m];bad<-which(!is.na(ry)&ry!=b$prospective$Actual)
      allowed<-if("Latest_Outcome_Applied"%in%names(b$prospective))b$prospective$Latest_Outcome_Applied%in%TRUE&
        paind_confirmed_outcome_change(b$prospective$SourceRow,ry,b$prospective$Actual) else rep(FALSE,nrow(b$prospective))
      forbidden<-bad[!allowed[bad]]
      if(length(forbidden))stop("临床变量文件的Result与最新CSV结局不一致（SourceRow ",
        paste(b$prospective$SourceRow[forbidden],collapse=", "),"），请核对行顺序。",call.=FALSE)
      if(length(bad))notes<-c(notes,paste0("补充临床文件SourceRow ",
        paste(b$prospective$SourceRow[bad],collapse=", "),"仍为旧Result=0；本次以最新CSV的Result=1为准。"))
    }
    g<-function(nm){z<-paind_col(cl,nm);if(is.null(z))rep(NA_real_,58) else paind_num(z)[m]}
    extra$Nodule_mm<-g("Largest_Nodule_mm");extra$HTN_months<-g("HTN_Duration_Months")
    yrs<-g("HTN_Duration_Years");i<-is.na(extra$HTN_months);extra$HTN_months[i]<-12*yrs[i]
    extra$N_drugs<-g("N_Antihypertensive_Drugs")
    nn<-colSums(!is.na(extra))
    notes<-c(notes,sprintf("补充临床文件：%s；结节大小%d例、高血压病程%d例、降压药种数%d例有数据。",
      normalizePath(cpath,winslash="/",mustWork=TRUE),nn[[1]],nn[[2]],nn[[3]]))
  } else notes<-c(notes,paste0("未找到",cpath,"：结节大小、高血压病程、降压药种数显示为not available。",
    "填好模块三的模板并另存为该文件名后重新运行即可。"))
  mk<-function(X,d,ex) {
    out<-data.frame(CohortRow=d$CohortRow,Male=male_of(X$Gender),Age=paind_num(X$AGE),
      KCNJ5_Mutant=mut_of(X$KCNJ5),AVS_LI=paind_num(X$AVS),stringsAsFactors=FALSE)
    out$KCNJ5_WT<-!out$KCNJ5_Mutant
    cbind(out,ex)
  }
  none<-data.frame(Nodule_mm=rep(NA_real_,nrow(Dv)),HTN_months=rep(NA_real_,nrow(Dv)),N_drugs=rep(NA_real_,nrow(Dv)))
  pro_c<-mk(Pp,b$prospective,extra);val_c<-mk(Dv,b$validation,none)
  if(anyNA(pro_c$Male)||anyNA(val_c$Male))stop("Gender编码无法识别；请设置options(pa.ind.gender_male_code)。",call.=FALSE)
  if(anyNA(pro_c$KCNJ5_Mutant)||anyNA(val_c$KCNJ5_Mutant))warning("部分患者KCNJ5编码无法识别，按缺失处理。",call.=FALSE)
  notes<-c(notes,sprintf("编码核对（280例开发数据）：Gender=男 %d例，KCNJ5=突变 %d例；请与Table 1核对。",
    sum(male_of(D$Gender),na.rm=TRUE),sum(mut_of(D$KCNJ5),na.rm=TRUE)))
  list(pro=pro_c,val=val_c,steroids=list(Training=St,Validation=Sv,Prospective=Sp),files=c(pro_csv,dev_csv),notes=notes)
}

# ---- 通用统计量 ------------------------------------------------------------------------
paind_q <- function(x,pr=c(.025,.975)) {
  x<-x[is.finite(x)]
  if(length(x)<2L)return(rep(NA_real_,length(pr)))
  as.numeric(stats::quantile(x,pr,names=FALSE,type=7))
}
paind_wilson <- function(x,n,level=.95) {
  if(!n)return(c(NA_real_,NA_real_))
  z<-stats::qnorm(1-(1-level)/2);p<-x/n;den<-1+z^2/n
  ctr<-(p+z^2/(2*n))/den;half<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/den
  c(max(0,ctr-half),min(1,ctr+half))
}
paind_exact <- function(x,n) if(n>0L)as.numeric(stats::binom.test(x,n)$conf.int) else c(NA_real_,NA_real_)
paind_delong <- function(y,s) {
  psi<-outer(s[y==1L],s[y==0L],function(a,b)(a>b)+.5*(a==b));auc<-mean(psi)
  se<-sqrt(stats::var(rowMeans(psi))/sum(y==1L)+stats::var(colMeans(psi))/sum(y==0L));z<-stats::qnorm(.975)
  c(AUC=auc,Lower=max(0,auc-z*se),Upper=min(1,auc+z*se))
}
paind_lp <- function(p) stats::qlogis(pmin(pmax(p,1e-6),1-1e-6))
paind_fnum <- function(x,d) {
  x<-round(as.numeric(x),d);x[!is.na(x)&x==0]<-0
  out<-formatC(x,format="f",digits=d);out[is.na(x)]<-""
  gsub("-","−",out,fixed=TRUE)
}
paind_fmt <- function(est,lo,hi,d) {
  e<-paind_fnum(est,d);l<-paind_fnum(lo,d);u<-paind_fnum(hi,d)
  sep<-ifelse(!is.na(lo)&round(lo,d)<0," to ","–")
  ifelse(is.na(est),"",ifelse(is.na(lo)|is.na(hi),e,paste0(e," (",l,sep,u,")")))
}
paind_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")

# ---- 第1部分：个体预测不稳定性（与前瞻专图C脚本相同的定义） ------------------------------
paind_individual <- function(df,P,thr,cii_cut) {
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
paind_instability_summary <- function(ind,cohort,B,cii_cut) {
  mis<-ind$Category%in%c("FP","FN");un<-ind$CII>cii_cut
  data.frame(Cohort=cohort,N=nrow(ind),Bootstrap_Models=B,Mean_MAPE=mean(ind$MAPE),Median_MAPE=stats::median(ind$MAPE),
    Max_MAPE=max(ind$MAPE),Median_UI95_Width=stats::median(ind$UI95_Width),Max_UI95_Width=max(ind$UI95_Width),
    N_UI_Crosses_Threshold=sum(ind$UI_Crosses_Threshold),CII_Cut=cii_cut,N_CII_Above_Cut=sum(un),
    N_CII_Above_Cut_Correct=sum(un&!mis),N_CII_Above_Cut_Misclassified=sum(un&mis),N_Misclassified=sum(mis),
    Max_CII=max(ind$CII),N_Frozen_Outside_UI=sum(!ind$Frozen_Inside_UI),stringsAsFactors=FALSE)
}

# 三层切点：与前瞻专图C、模块三相同的规则，只用训练OOF预测
paind_tier_cuts <- function(tr,thr,o) {
  if(!is.null(o$tier_cuts))return(list(cuts=as.numeric(o$tier_cuts),source="Locked training-derived cut points (0.38 / 0.65 by default)",derived=FALSE))
  p<-tr$Probability;y<-tr$Actual;grid<-unique(round(seq(o$tier_step,1-o$tier_step,by=o$tier_step),10))
  low<-vapply(grid,function(g){lo<-p<g;g<=thr&&sum(lo)>=o$tier_min_n&&mean(y[lo]==0L)>=o$tier_npv},logical(1))
  high<-vapply(grid,function(g){hi<-p>=g;g>=thr&&sum(hi)>=o$tier_min_n&&mean(y[hi]==1L)>=o$tier_ppv},logical(1))
  if(!any(low)||!any(high))stop("训练OOF中找不到满足条件的三层切点。",call.=FALSE)
  list(cuts=c(max(grid[low]),min(grid[high])),source="Derived from training out-of-fold predictions",derived=TRUE)
}
paind_tier_of <- function(p,cuts) factor(ifelse(p<cuts[1],"Low",ifelse(p>=cuts[2],"High","Intermediate")),
  levels=c("Low","Intermediate","High"))
paind_tier_labels <- function(cuts) {
  z<-if(all(abs(cuts*100-round(cuts*100))<1e-8))sprintf("%.2f",cuts) else sprintf("%.3f",cuts)
  c(Low=paste0("<",z[1]),Intermediate=paste0(z[1],"–",z[2]),High=paste0("≥",z[2]))
}
paind_tier_table <- function(df,cohort,cuts) {
  tier<-paind_tier_of(df$Probability,cuts);tl<-paind_tier_labels(cuts)
  do.call(rbind,lapply(levels(tier),function(k){i<-tier==k;n<-sum(i);x<-sum(df$Actual[i]==1L);ci<-paind_exact(x,n)
    data.frame(Cohort=cohort,Tier=k,Probability_Range=unname(tl[k]),N=n,Yes=x,
      Observed_Yes_Rate=if(n)x/n else NA_real_,Exact_Lower95=ci[1],Exact_Upper95=ci[2],stringsAsFactors=FALSE)}))
}

# ---- 第2部分：SHAP个例 ------------------------------------------------------------------
paind_select_cases <- function(pro,thr,o) {
  pro$Distance<-abs(pro$Probability-thr);out<-PAIND_CASES;out$CohortRow<-NA_integer_;out$Rule<-NA_character_
  for(k in seq_len(nrow(out))) {
    cg<-out$Category[k];cand<-pro[pro$Category==cg,,drop=FALSE]
    manual<-if(!is.null(o$cases)&&cg%in%names(o$cases))o$cases[[cg]] else NA
    if(!is.na(manual)) {
      if(!as.integer(manual)%in%cand$CohortRow)stop("pa.ind.cases中",cg,"=",manual,"不属于该类别。",call.=FALSE)
      out$CohortRow[k]<-as.integer(manual);out$Rule[k]<-"User-specified";next
    }
    if(!nrow(cand)){out$Rule[k]<-"No patient in this category";next}
    i<-order(-cand$Distance,cand$CII,cand$CohortRow)[1L]
    out$CohortRow[k]<-cand$CohortRow[i];out$Rule[k]<-"Farthest from threshold within category (ties: lower CII)"
  }
  m<-match(out$CohortRow,pro$CohortRow)
  out$N_In_Category<-vapply(out$Category,function(z)sum(pro$Category==z),integer(1))
  out$Probability<-pro$Probability[m];out$UI95_Lower<-pro$UI95_Lower[m];out$UI95_Upper<-pro$UI95_Upper[m]
  out$CII<-pro$CII[m];out
}
paind_case_shap <- function(cases,a) {
  do.call(rbind,lapply(seq_len(nrow(cases)),function(k){row<-cases$CohortRow[k];i<-match(row,a$cohort_rows)
    if(is.na(i))return(NULL)
    s<-a$S[i,];o<-order(-abs(s));f<-a$features[o]
    data.frame(Category=cases$Category[k],CohortRow=row,Rank_by_Abs_SHAP=seq_along(o),Feature=f,
      Label=unname(a$labels[f]),Value=vapply(f,function(nm)a$display[[nm]][i],numeric(1)),
      Unit=unname(PAIND_UNITS[f]),SHAP=unname(s[o]),Baseline=a$baseline,Prediction=a$probability[i],
      stringsAsFactors=FALSE)}))
}
paind_case_text <- function(cs,cases) {
  vapply(seq_len(nrow(cases)),function(k){z<-cs[cs$CohortRow%in%cases$CohortRow[k],,drop=FALSE]
    if(!nrow(z))return(sprintf("%s: no patient.",cases$Title[k]))
    top<-z[seq_len(min(3,nrow(z))),,drop=FALSE]
    sprintf("%s, patient %d (predicted %.3f): %s.",cases$Title[k],cases$CohortRow[k],z$Prediction[1],
      paste(sprintf("%s %s %s (%+.3f)",top$Label,trimws(formatC(top$Value,format="fg",digits=4)),top$Unit,top$SHAP),
        collapse="; "))},character(1))
}
paind_shap_by_category <- function(pro,a) {
  cg_of<-pro$Category[match(a$cohort_rows,pro$CohortRow)]
  do.call(rbind,lapply(c("TP","TN","FP","FN"),function(cg){i<-which(cg_of==cg);if(!length(i))return(NULL)
    data.frame(Category=cg,N=length(i),Feature=a$features,Label=unname(a$labels[a$features]),
      Mean_SHAP=colMeans(a$S[i,,drop=FALSE]),Mean_Abs_SHAP=colMeans(abs(a$S[i,,drop=FALSE])),
      stringsAsFactors=FALSE,row.names=NULL)}))
}

# ---- 第3部分：误判分析 -------------------------------------------------------------------
paind_compare <- function(df,cohort,A,Bm,labA,labB) {
  vars<-list(c("Male","Male sex","cat","0"),c("KCNJ5_WT","KCNJ5 wild type","cat","0"),c("Age","Age (years)","cont","0"),
    c("AVS_LI","AVS lateralization index","cont","1"),c("Nodule_mm","Largest nodule (mm)","cont","0"),
    c("HTN_months","Hypertension duration (months)","cont","0"),c("N_drugs","Antihypertensive drugs (n)","cont","0"),
    c("Probability","Predicted probability","cont","3"))
  do.call(rbind,lapply(vars,function(v){
    x<-df[[v[1]]];xa<-x[A];xb<-x[Bm];dg<-as.integer(v[4]);na_a<-sum(!is.na(xa));na_b<-sum(!is.na(xb))
    row<-data.frame(Cohort=cohort,Comparison=paste(labA,"vs",labB),Variable=v[2],Group_A=labA,N_A=sum(A),
      Summary_A="not available",Group_B=labB,N_B=sum(Bm),Summary_B="not available",P=NA_real_,Test="",stringsAsFactors=FALSE)
    if(!na_a&&!na_b)return(row)
    ok<-na_a>=3L&&na_b>=3L
    if(v[3]=="cat") {
      s<-function(z){z<-z[!is.na(z)];if(!length(z))"not available" else sprintf("%d/%d (%.0f%%)",sum(z),length(z),100*mean(z))}
      row$Summary_A<-s(xa);row$Summary_B<-s(xb)
      if(ok)row$P<-tryCatch(stats::fisher.test(matrix(c(sum(xa,na.rm=TRUE),sum(!xa,na.rm=TRUE),
        sum(xb,na.rm=TRUE),sum(!xb,na.rm=TRUE)),2L))$p.value,error=function(e)NA_real_)
      row$Test<-if(ok)"Fisher exact" else "Not tested (fewer than 3 patients)"
    } else {
      s<-function(z){z<-z[!is.na(z)];if(!length(z))return("not available")
        q<-stats::quantile(z,c(.25,.5,.75),names=FALSE,type=7)
        sprintf(paste0("%.",dg,"f [%.",dg,"f, %.",dg,"f]"),q[2],q[1],q[3])}
      row$Summary_A<-s(xa);row$Summary_B<-s(xb)
      if(ok)row$P<-tryCatch(suppressWarnings(stats::wilcox.test(xa,xb,exact=FALSE)$p.value),error=function(e)NA_real_)
      row$Test<-if(ok)"Wilcoxon rank-sum" else "Not tested (fewer than 3 patients)"
    }
    row}))
}

paind_subgroup_definitions <- function(df,age_cut=53,avs_cut=16) {
  lab<-function(x)format(x,trim=TRUE,scientific=FALSE)
  meta<-data.frame(
    Modifier=c("Overall","Gender","Gender","Age","Age","AVS","AVS","KCNJ5","KCNJ5","Combined","Combined"),
    Subgroup=c("Overall","Male","Female",paste0("Age >",lab(age_cut)," years"),paste0("Age ≤",lab(age_cut)," years"),
      paste0("AVS LI >",lab(avs_cut)),paste0("AVS LI ≤",lab(avs_cut)),"KCNJ5 mutant","KCNJ5 wild type",
      "Male and KCNJ5 wild type","Female or KCNJ5 mutant"),
    Display=c("Overall","Male","Female",paste0(">",lab(age_cut)," years"),paste0("≤",lab(age_cut)," years"),
      paste0("LI >",lab(avs_cut)),paste0("LI ≤",lab(avs_cut)),"Mutant","Wild-type","Male and wild-type","Female or mutant"),
    SeedOffset=c(7L,1L,2L,8L,9L,10L,11L,4L,3L,5L,6L),stringsAsFactors=FALSE)
  masks<-list(rep(TRUE,nrow(df)),df$Male,!df$Male,df$Age>age_cut,df$Age<=age_cut,
    df$AVS_LI>avs_cut,df$AVS_LI<=avs_cut,!df$KCNJ5_WT,df$KCNJ5_WT,
    df$Male&df$KCNJ5_WT,!(df$Male&df$KCNJ5_WT))
  names(masks)<-meta$Subgroup
  list(meta=meta,masks=masks)
}

paind_subgroups <- function(df,cohort,thr,B,seed,age_cut=53,avs_cut=16) {
  defs<-paind_subgroup_definitions(df,age_cut,avs_cut)
  do.call(rbind,lapply(seq_len(nrow(defs$meta)),function(k) {
    mask<-defs$masks[[k]];i<-which(mask%in%TRUE);n<-length(i)
    y<-df$Actual[i];p<-df$Probability[i];ci<-paind_exact(sum(y),n)
    # Preserve the six original subgroup bootstrap streams when adding new rows.
    d<-if(n>=5L)paind_seed(seed+defs$meta$SeedOffset[k],{
      idx<-matrix(sample.int(n,n*B,replace=TRUE),nrow=n)
      colMeans(matrix(p[idx],nrow=n))-colMeans(matrix(y[idx],nrow=n))
    }) else NA_real_
    dq<-paind_q(d);neg<-sum(y==0L);pos<-sum(y==1L)
    fp<-sum(y==0L&p>=thr);fn<-sum(y==1L&p<thr);fw<-paind_wilson(fp,neg)
    data.frame(Cohort=cohort,Subgroup=defs$meta$Subgroup[k],Modifier=defs$meta$Modifier[k],
      Display=defs$meta$Display[k],Subgroup_Order=k,N=n,Events=sum(y),Expected=sum(p),
      Available_In_Modifier=sum(!is.na(mask)),Missing_In_Modifier=sum(is.na(mask)),
      Observed_Rate=if(n)mean(y) else NA_real_,Observed_Lower95=ci[1],Observed_Upper95=ci[2],
      Mean_Predicted=if(n)mean(p) else NA_real_,Predicted_minus_Observed=if(n)mean(p)-mean(y) else NA_real_,
      Difference_Lower95=dq[1],Difference_Upper95=dq[2],OE=if(sum(p)>0)sum(y)/sum(p) else NA_real_,
      FP=fp,Non_Success=neg,FP_Rate=if(neg)fp/neg else NA_real_,FP_Rate_Lower95=fw[1],FP_Rate_Upper95=fw[2],
      FN=fn,Success=pos,FN_Rate=if(pos)fn/pos else NA_real_,stringsAsFactors=FALSE)
  }))
}

# glm(y ~ offset(logit p̂) + 亚组)：系数为该亚组与其余患者校准截距之差；<0表示该亚组相对被高估
paind_subgroup_tests <- function(df,cohort,age_cut=53,avs_cut=16) {
  lp<-paind_lp(df$Probability);y<-df$Actual
  terms<-list("Male vs female"=df$Male,"KCNJ5 wild type vs mutant"=df$KCNJ5_WT,
    "Male and KCNJ5 wild type vs others"=df$Male&df$KCNJ5_WT,
    "Older vs younger age group"=df$Age>age_cut,"Higher vs lower AVS LI group"=df$AVS_LI>avs_cut)
  do.call(rbind,lapply(names(terms),function(nm){x<-as.numeric(terms[[nm]]);ok<-!is.na(x)
    dd<-data.frame(y=y[ok],x=x[ok],lp=lp[ok])
    fit<-tryCatch(suppressWarnings(stats::glm(y~x+offset(lp),family=stats::binomial(),data=dd)),error=function(e)NULL)
    co<-if(is.null(fit))NULL else summary(fit)$coefficients
    if(is.null(co)||!"x"%in%rownames(co))return(data.frame(Cohort=cohort,Contrast=nm,N=sum(ok),
      Log_Odds_Difference=NA_real_,Lower95=NA_real_,Upper95=NA_real_,P=NA_real_,stringsAsFactors=FALSE))
    z<-stats::qnorm(.975);e<-co["x","Estimate"];se<-co["x","Std. Error"]
    data.frame(Cohort=cohort,Contrast=nm,N=sum(ok),Log_Odds_Difference=e,Lower95=e-z*se,Upper95=e+z*se,
      P=co["x","Pr(>|z|)"],stringsAsFactors=FALSE)}))
}

# ---- 第4部分：适用域 ---------------------------------------------------------------------
paind_ad_fit <- function(Xtr) {
  X<-as.matrix(Xtr);L<-log(X);med<-apply(L,2,stats::median,na.rm=TRUE)
  for(j in seq_len(ncol(L)))L[is.na(L[,j]),j]<-med[j]
  mu<-colMeans(L);sdv<-apply(L,2,stats::sd);Z<-sweep(sweep(L,2,mu,"-"),2,sdv,"/");n<-nrow(Z)
  Si<-solve(stats::cov(Z))
  d2loo<-vapply(seq_len(n),function(i){Zi<-Z[-i,,drop=FALSE];v<-Z[i,]-colMeans(Zi)
    sum(v*(solve(stats::cov(Zi))%*%v))},numeric(1))
  DD<-as.matrix(stats::dist(Z));diag(DD)<-Inf;nnloo<-apply(DD,1,min)
  qq<-function(M,p)apply(M,2,stats::quantile,probs=p,na.rm=TRUE,names=FALSE,type=7)
  # 训练患者按同一规则（相对其余195例的P1–P99）被标记的比例＝分布不变时的预期标记率
  rng_loo<-vapply(seq_len(n),function(i){lo<-qq(X[-i,,drop=FALSE],.01);hi<-qq(X[-i,,drop=FALSE],.99)
    any(X[i,]<lo|X[i,]>hi,na.rm=TRUE)},logical(1))
  list(med=med,mu=mu,sd=sdv,Z=Z,Si=Si,d2_loo=d2loo,nn_loo=nnloo,p_lo=qq(X,.01),p_hi=qq(X,.99),
    d2_thr=stats::quantile(d2loo,c(.95,.99),names=FALSE,type=7),nn_thr=stats::quantile(nnloo,c(.95,.99),names=FALSE,type=7),
    chi2_99=stats::qchisq(.99,ncol(X)),range_rate_loo=mean(rng_loo),n=n)
}
paind_ad_eval <- function(fit,X,ids,cohort) {
  X<-as.matrix(X);L<-log(X);imp<-is.na(L)
  for(j in seq_len(ncol(L)))L[imp[,j],j]<-fit$med[j]
  Z<-sweep(sweep(L,2,fit$mu,"-"),2,fit$sd,"/")
  d2<-rowSums((Z%*%fit$Si)*Z)
  nn<-apply(Z,1,function(z)sqrt(min(colSums((t(fit$Z)-z)^2))))
  lo<-sweep(X,2,fit$p_lo,"<");hi<-sweep(X,2,fit$p_hi,">");lo[is.na(lo)]<-FALSE;hi[is.na(hi)]<-FALSE
  f<-colnames(X)
  txt<-vapply(seq_len(nrow(X)),function(i){w<-character(0)
    if(any(lo[i,]))w<-c(w,paste0(PAIND_LABELS[f[lo[i,]]]," (low)"))
    if(any(hi[i,]))w<-c(w,paste0(PAIND_LABELS[f[hi[i,]]]," (high)"))
    paste(w,collapse="; ")},character(1))
  pr<-function(v,ref)vapply(v,function(x)100*mean(ref<=x),numeric(1))
  d<-data.frame(Cohort=cohort,CohortRow=ids,Mahalanobis_D2=unname(d2),Mahalanobis_Percentile=unname(pr(d2,fit$d2_loo)),
    Mahalanobis_Above_Chi2_099=unname(d2>fit$chi2_99),NN_Distance=unname(nn),NN_Percentile=unname(pr(nn,fit$nn_loo)),
    N_Steroids_Outside_P1_P99=unname(rowSums(lo|hi)),Steroids_Outside_P1_P99=txt,Any_Imputed=unname(rowSums(imp)>0),
    stringsAsFactors=FALSE)
  d$Range_Flag<-d$N_Steroids_Outside_P1_P99>0
  d$Distance_Flag_P95<-d$Mahalanobis_D2>fit$d2_thr[1]|d$NN_Distance>fit$nn_thr[1]
  d$Distance_Flag_P99<-d$Mahalanobis_D2>fit$d2_thr[2]|d$NN_Distance>fit$nn_thr[2]
  d$AD_Status<-ifelse(d$Distance_Flag_P99,"Outside",ifelse(d$Distance_Flag_P95|d$Range_Flag,"Borderline","Within"))
  rownames(d)<-NULL;d
}
paind_ad_reference <- function(fit) {
  f<-PAIND_FEATURES
  data.frame(Item=c(paste0(PAIND_LABELS[f]," P1 (",PAIND_UNITS[f],")"),paste0(PAIND_LABELS[f]," P99 (",PAIND_UNITS[f],")"),
      "Mahalanobis D2, training leave-one-out P95","Mahalanobis D2, training leave-one-out P99",
      "Mahalanobis D2, chi-square (7 df) 0.99 quantile (reference only)",
      "Nearest-neighbour distance, training leave-one-out P95","Nearest-neighbour distance, training leave-one-out P99",
      "Training patients with any steroid outside P1-P99 of the other training patients (leave-one-out), proportion"),
    Value=c(unname(fit$p_lo[f]),unname(fit$p_hi[f]),fit$d2_thr,fit$chi2_99,fit$nn_thr,fit$range_rate_loo),
    stringsAsFactors=FALSE)
}
# CITL与校准斜率：profile likelihood CI（与模块二相同；失败时退回Wald）
paind_ci_glm <- function(fit,parm) {
  est<-unname(stats::coef(fit)[parm]);se<-sqrt(unname(stats::vcov(fit)[parm,parm]))
  ci<-tryCatch(as.numeric(suppressWarnings(suppressMessages(stats::confint(fit,parm=parm)))),error=function(e)NULL)
  if(length(ci)!=2L||any(!is.finite(ci)))ci<-est+c(-1,1)*stats::qnorm(.975)*se
  c(est,ci)
}
paind_perf <- function(y,p,thr,label,excluded) {
  nm<-c("AUROC","AUROC_Lower95","AUROC_Upper95","Brier","Scaled_Brier","OE","CITL","CITL_Lower95","CITL_Upper95",
    "Slope","Slope_Lower95","Slope_Upper95","TP","FN","FP","TN","Sensitivity","Sensitivity_Lower95","Sensitivity_Upper95",
    "Specificity","Specificity_Lower95","Specificity_Upper95","PPV","PPV_Lower95","PPV_Upper95","NPV","NPV_Lower95","NPV_Upper95")
  v<-stats::setNames(rep(NA_real_,length(nm)),nm)
  if(length(unique(y))==2L) {
    dl<-paind_delong(y,p);br<-mean((p-y)^2);ybar<-mean(y);dd<-data.frame(y=y,lp=paind_lp(p))
    fi<-suppressWarnings(stats::glm(y~1+offset(lp),family=stats::binomial(),data=dd))
    fs<-suppressWarnings(stats::glm(y~lp,family=stats::binomial(),data=dd))
    pr<-p>=thr;TP<-sum(y==1L&pr);FN<-sum(y==1L&!pr);FP<-sum(y==0L&pr);TN<-sum(y==0L&!pr)
    w<-function(x,m)c(if(m)x/m else NA_real_,paind_wilson(x,m))
    v[]<-c(dl[["AUC"]],dl[["Lower"]],dl[["Upper"]],br,1-br/(ybar*(1-ybar)),mean(y)/mean(p),
      paind_ci_glm(fi,"(Intercept)"),paind_ci_glm(fs,"lp"),TP,FN,FP,TN,w(TP,TP+FN),w(TN,TN+FP),w(TP,TP+FP),w(TN,TN+FN))
  }
  cbind(data.frame(Analysis=label,N=length(y),Events=sum(y),Excluded_Patients=excluded,stringsAsFactors=FALSE),
    as.data.frame(as.list(v)))
}
paind_sensitivity <- function(pro,thr) {
  sets<-list("All prospective patients"=rep(FALSE,nrow(pro)),
    "Excluding distance > training P99 (outside)"=pro$Distance_Flag_P99,
    "Excluding distance > training P95"=pro$Distance_Flag_P95,
    "Excluding any steroid outside training P1-P99"=pro$Range_Flag,
    "Excluding any applicability flag"=pro$AD_Status!="Within")
  out<-do.call(rbind,lapply(names(sets),function(nm){x<-sets[[nm]]%in%TRUE
    r<-paind_perf(pro$Actual[!x],pro$Probability[!x],thr,nm,if(any(x))paste(pro$CohortRow[x],collapse=", ") else "none")
    r$N_Excluded<-sum(x);r}))
  rownames(out)<-NULL;out
}

# ---- 第7部分：预测准确率（总体与三层）及影响因素（探索性） -----------------------------------
# 准确率＝锁定阈值下判对的比例（Clopper-Pearson精确95% CI）。默认切点下低层全部判为No、高层全部判为Yes，
# 故低层准确率＝该层未完全成功的比例，高层准确率＝该层完全成功的比例。
paind_accuracy_tiers <- function(df,cohort,thr,cuts,cii_cut) {
  tier<-paind_tier_of(df$Probability,cuts);tl<-paind_tier_labels(cuts)
  y<-as.integer(df$Actual);pr<-as.integer(df$Probability>=thr);ok<-pr==y
  cii<-if("CII"%in%names(df))df$CII else rep(NA_real_,nrow(df))
  strata<-c(list(Overall=rep(TRUE,nrow(df))),stats::setNames(lapply(levels(tier),function(k)tier==k),levels(tier)))
  do.call(rbind,lapply(names(strata),function(k) {
    i<-strata[[k]];n<-sum(i);x<-sum(ok[i]);ci<-paind_exact(x,n);mis<-i&!ok
    data.frame(Cohort=cohort,Stratum=k,Probability_Range=if(k=="Overall")"All" else unname(tl[k]),N=n,Correct=x,
      Accuracy=if(n)x/n else NA_real_,Exact_Lower95=ci[1],Exact_Upper95=ci[2],
      TP=sum(i&y==1L&pr==1L),FN=sum(i&y==1L&pr==0L),FP=sum(i&y==0L&pr==1L),TN=sum(i&y==0L&pr==0L),
      Predicted_Yes=sum(pr[i]),Observed_Yes=sum(y[i]),Misclassified=sum(mis),
      Misclassified_CII_Above_Cut=if(all(is.na(cii)))NA_integer_ else sum(mis&cii>cii_cut,na.rm=TRUE),
      Median_CII_Correct=if(any(i&ok&!is.na(cii)))stats::median(cii[i&ok],na.rm=TRUE) else NA_real_,
      Median_CII_Misclassified=if(any(mis&!is.na(cii)))stats::median(cii[mis],na.rm=TRUE) else NA_real_,
      stringsAsFactors=FALSE)
  }))
}

# 分类因素：各水平准确率；Fisher精确检验（三层为Fisher-Freeman-Halton）；二分类给误判的条件MLE比值比（相对参照水平）
paind_accuracy_factors <- function(df,cohort,thr,cuts,o) {
  y<-as.integer(df$Actual);pr<-as.integer(df$Probability>=thr);ok<-pr==y
  cls<-ifelse(y==1L,ifelse(ok,"TP","FN"),ifelse(ok,"TN","FP"))
  k<-function(x)format(x,trim=TRUE,scientific=FALSE)
  tl<-gsub("–","-",gsub("≥",">=",paind_tier_labels(cuts),fixed=TRUE),fixed=TRUE);lev3<-c("Low","Intermediate","High")
  f<-list(
    list("Risk stratum",as.character(paind_tier_of(df$Probability,cuts)),lev3,paste0(lev3," (",tl[lev3],")")),
    list("Observed outcome",ifelse(y==1L,"Yes","No"),c("Yes","No"),
      c("Complete success (accuracy = sensitivity)","No complete success (accuracy = specificity)")),
    list("Classification instability",ifelse(df$CII>o$cii_cut,"Unstable","Stable"),c("Stable","Unstable"),
      c(paste0("CII <= ",k(o$cii_cut)),paste0("CII > ",k(o$cii_cut)))),
    list("95% uncertainty interval",ifelse(df$UI_Crosses_Threshold,"Crosses","OneSide"),c("OneSide","Crosses"),
      c("Entirely on one side of the threshold","Crosses the threshold")),
    list("Applicability domain",ifelse(df$AD_Status=="Within","Within","Flagged"),c("Within","Flagged"),
      c("Within training data","Borderline or outside")),
    list("Gender",ifelse(df$Male,"Male","Female"),c("Female","Male"),c("Female","Male")),
    list("Age",ifelse(df$Age>o$age_cut,"Older","Younger"),c("Younger","Older"),
      c(paste0("<= ",k(o$age_cut)," years"),paste0("> ",k(o$age_cut)," years"))),
    list("KCNJ5",ifelse(df$KCNJ5_WT,"WT","Mutant"),c("Mutant","WT"),c("Mutant","Wild type")),
    list("AVS LI",ifelse(df$AVS_LI>o$avs_cut,"High","Low"),c("Low","High"),c(paste0("<= ",k(o$avs_cut)),paste0("> ",k(o$avs_cut)))))
  do.call(rbind,lapply(f,function(z) {
    v<-as.character(z[[2]]);lev<-z[[3]];keep<-!is.na(v)&v%in%lev
    tab<-table(factor(v[keep],levels=lev),factor(ok[keep],levels=c(FALSE,TRUE)))   # 列：判错、判对
    use<-rowSums(tab)>0;P<-NA_real_;test<-"Not tested"
    if(sum(use)>=2L&&all(colSums(tab[use,,drop=FALSE])>0)) {
      P<-tryCatch(stats::fisher.test(tab[use,,drop=FALSE])$p.value,error=function(e)NA_real_)
      test<-if(sum(use)==2L)"Fisher exact" else "Fisher-Freeman-Halton exact"
    }
    or<-c(NA_real_,NA_real_,NA_real_)
    if(length(lev)==2L&&all(use)&&all(colSums(tab)>0)) {
      ft<-tryCatch(stats::fisher.test(tab[2:1,,drop=FALSE]),error=function(e)NULL)   # 第2水平相对参照水平的误判比值比
      if(!is.null(ft))or<-c(unname(ft$estimate),ft$conf.int[1:2])
    }
    do.call(rbind,lapply(seq_along(lev),function(j) {
      i<-keep&v==lev[j];n<-sum(i);x<-sum(ok[i]);ci<-paind_exact(x,n);two_lev<-length(lev)==2L&&j==2L
      data.frame(Cohort=cohort,Factor=z[[1]],Level=z[[4]][j],Reference_Level=j==1L,N=n,Correct=x,
        Accuracy=if(n)x/n else NA_real_,Exact_Lower95=ci[1],Exact_Upper95=ci[2],Misclassified=n-x,
        FP=sum(cls[i]=="FP"),FN=sum(cls[i]=="FN"),OR_Misclassification_vs_Reference=if(two_lev)or[1] else NA_real_,
        OR_Lower95=if(two_lev)or[2] else NA_real_,OR_Upper95=if(two_lev)or[3] else NA_real_,
        P_Factor=P,Test=test,Missing_In_Factor=sum(is.na(z[[2]])),stringsAsFactors=FALSE)
    }))
  }))
}

# 连续因素：判对与判错者的中位数[IQR]、Wilcoxon秩和检验、单变量logistic回归（误判的OR，每单位）
paind_accuracy_continuous <- function(df,cohort,thr) {
  y<-as.integer(df$Actual);ok<-as.integer(df$Probability>=thr)==y;mis<-!ok
  df$Distance_From_Threshold<-abs(df$Probability-thr)
  vars<-list(c("Distance_From_Threshold","Distance from threshold, |p - threshold|","0.1","3"),
    c("CII","Classification instability index","0.1","3"),c("UI95_Width","Width of 95% uncertainty interval","0.1","3"),
    c("MAPE","Mean absolute prediction error","0.05","3"),c("Age","Age (years)","10","0"),
    c("AVS_LI","AVS lateralization index","10","1"),c("Mahalanobis_D2","Squared Mahalanobis distance (D2)","5","1"),
    c("NN_Distance","Distance to nearest training patient","0.5","2"),c("Nodule_mm","Largest nodule (mm)","5","0"),
    c("HTN_months","Hypertension duration (months)","12","0"),c("N_drugs","Antihypertensive drugs (n)","1","0"))
  do.call(rbind,lapply(vars,function(v) {
    x<-if(v[1]%in%names(df))paind_num(df[[v[1]]]) else rep(NA_real_,nrow(df))
    keep<-is.finite(x);u<-as.numeric(v[3]);dg<-as.integer(v[4])
    s<-function(z){z<-z[is.finite(z)];if(!length(z))return("not available")
      q<-stats::quantile(z,c(.25,.5,.75),names=FALSE,type=7)
      sprintf(paste0("%.",dg,"f [%.",dg,"f, %.",dg,"f]"),q[2],q[1],q[3])}
    row<-data.frame(Cohort=cohort,Variable=v[2],OR_Unit=v[3],N=sum(keep),N_Misclassified=sum(keep&mis),
      Correct_Median_IQR=s(x[ok]),Misclassified_Median_IQR=s(x[mis]),P_Wilcoxon=NA_real_,
      OR_Misclassification_per_Unit=NA_real_,OR_Lower95=NA_real_,OR_Upper95=NA_real_,P_Logistic=NA_real_,Note="",
      stringsAsFactors=FALSE)
    if(sum(keep&ok)<3L||sum(keep&mis)<3L) {
      row$Note<-if(!any(keep))"not available" else "Not tested (fewer than 3 patients in a group)";return(row)
    }
    row$P_Wilcoxon<-tryCatch(suppressWarnings(stats::wilcox.test(x[keep&mis],x[keep&ok],exact=FALSE)$p.value),
      error=function(e)NA_real_)
    if(stats::sd(x[keep])>0) {
      dd<-data.frame(m=as.integer(mis[keep]),z=x[keep]/u);warn<-character(0)
      fit<-tryCatch(withCallingHandlers(stats::glm(m~z,family=stats::binomial(),data=dd),
        warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)NULL)
      if(!is.null(fit)&&is.finite(stats::coef(fit)[["z"]])) {
        r<-paind_ci_glm(fit,"z")
        row$OR_Misclassification_per_Unit<-exp(r[1]);row$OR_Lower95<-exp(r[2]);row$OR_Upper95<-exp(r[3])
        row$P_Logistic<-summary(fit)$coefficients["z","Pr(>|z|)"]
        if(length(warn))row$Note<-"Possible separation; interpret with caution"
      }
    }
    row
  }))
}

# ---- 作图（字号、配色与前瞻专图C、B–E一致） -------------------------------------------------
paind_theme <- function(o,base=11) ggplot2::theme_bw(base_size=base,base_family=o$font)+
  ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),panel.grid.major=ggplot2::element_line(colour="grey93",linewidth=.25),
    axis.title=ggplot2::element_text(face="bold",size=o$axis_title_size,colour="black"),
    axis.text=ggplot2::element_text(size=10,colour="black"),legend.title=ggplot2::element_text(face="bold",size=10),
    legend.text=ggplot2::element_text(size=9),plot.title=ggplot2::element_text(face="bold",size=12),
    plot.tag=ggplot2::element_text(face="bold",size=18,family=o$font),
    plot.margin=ggplot2::margin(5,6,5,5),plot.background=ggplot2::element_rect(fill="white",colour=NA))
paind_tags <- function(o) if(isTRUE(o$tags))patchwork::plot_annotation(tag_levels="A") else patchwork::plot_annotation()
paind_save <- function(p,name,out,w,h,dpi) {
  # v8：先构建图形（报告构建时要量取文字宽度），再打开输出设备；否则量取会在新设备上先开出一页，PDF首页空白
  force(p)
  dir.create(file.path(out,"figures"),showWarnings=FALSE);base<-file.path(out,"figures",name)
  dev<-if(capabilities("cairo"))grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(base,".pdf"),p,width=w,height=h,units="in",device=dev,bg="white",limitsize=FALSE)
  ggplot2::ggsave(paste0(base,".png"),p,width=w,height=h,units="in",dpi=dpi,device="png",bg="white",limitsize=FALSE)
  invisible(p)
}
# 图例放入面板内：ggplot2>=3.5.0用legend.position.inside，旧版用数值legend.position
paind_legend_inside <- function(pos,just) {
  if(utils::packageVersion("ggplot2")>="3.5.0")
    ggplot2::theme(legend.position="inside",legend.position.inside=pos,legend.justification.inside=just)
  else ggplot2::theme(legend.position=pos,legend.justification=just)
}
# 量取文字宽度需要图形设备：已有设备则直接使用；否则临时打开Cairo PDF设备（可正确处理≤、≥、–等字符），
# 无Cairo时退回pdf(NULL)。返回关闭函数，只关闭本函数打开的设备。
paind_measure_device <- function() {
  if(grDevices::dev.cur()!=1L)return(function()invisible(NULL))
  f<-""
  if(isTRUE(capabilities("cairo"))){f<-tempfile(fileext=".pdf");grDevices::cairo_pdf(f)} else grDevices::pdf(NULL)
  d<-grDevices::dev.cur()
  function(){if(d%in%grDevices::dev.list())grDevices::dev.off(d);if(nzchar(f))unlink(f);invisible(NULL)}
}
# 文字宽度（点）
paind_text_width_pt <- function(s,size,face="plain",family="sans") {
  close_dev<-paind_measure_device();on.exit(close_dev(),add=TRUE)
  grid::convertWidth(grid::grobWidth(grid::textGrob(s,gp=grid::gpar(fontsize=size,fontface=face,fontfamily=family))),
    "bigpts",valueOnly=TRUE)
}
# 面板尺寸固定（英寸）的patchwork图的整体宽高
paind_patch_size <- function(p,pad=.04) {
  close_dev<-paind_measure_device();on.exit(close_dev(),add=TRUE)
  g<-patchwork::patchworkGrob(p)
  c(sum(grid::convertWidth(g$widths,"in",valueOnly=TRUE)),sum(grid::convertHeight(g$heights,"in",valueOnly=TRUE)))+pad
}

# 图1：预测不稳定性（A 冻结p̂对bootstrap p̂；B CII；C MAPE）
paind_plot_instability <- function(pro,P,prow,thr,o) {
  P<-P[,match(pro$CohortRow,prow),drop=FALSE];Bs<-min(o$scatter_B,nrow(P))
  pro$Outcome<-factor(ifelse(pro$Actual==1L,"Yes","No"),levels=c("No","Yes"))
  long<-data.frame(Frozen=rep(pro$Probability,each=Bs),Bootstrap=as.vector(P[seq_len(Bs),,drop=FALSE]))
  note<-if(Bs<nrow(P))sprintf("First %d of %d bootstrap models",Bs,nrow(P)) else sprintf("%d bootstrap models",Bs)
  ux<-ggplot2::scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2),expand=ggplot2::expansion(add=.01))
  fill<-ggplot2::scale_fill_manual(values=c(No=PAIND_NO,Yes=PAIND_YES),breaks=c("No","Yes"),name="Observed Result",drop=FALSE)
  vth<-function()ggplot2::geom_vline(xintercept=thr,linetype="22",colour="grey35",linewidth=.4)
  sq<-ggplot2::theme(aspect.ratio=1)
  A<-ggplot2::ggplot(long,ggplot2::aes(Frozen,Bootstrap))+
    ggplot2::geom_abline(slope=1,intercept=0,colour="grey55",linewidth=.4)+vth()+
    ggplot2::geom_hline(yintercept=thr,linetype="22",colour="grey35",linewidth=.4)+
    ggplot2::geom_point(colour="grey20",alpha=.14,size=.6,stroke=0)+ux+
    ggplot2::annotate("text",x=.02,y=.98,label=note,hjust=0,vjust=1,size=3.1,family=o$font)+
    ggplot2::scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.2),expand=ggplot2::expansion(add=.01))+
    ggplot2::labs(x="Frozen model prediction",y="Bootstrap model prediction")+paind_theme(o)+sq
  Bp<-ggplot2::ggplot(pro,ggplot2::aes(Probability,CII))+vth()+
    ggplot2::geom_hline(yintercept=o$cii_cut,linetype="dotted",colour="grey35",linewidth=.45)+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome),shape=21,size=2.4,colour="grey15",stroke=.3)+fill+ux+
    ggplot2::scale_y_continuous(limits=c(0,max(.5,max(pro$CII))),expand=ggplot2::expansion(mult=c(.02,.05)))+
    ggplot2::labs(x="Frozen model prediction",y="Classification instability index")+paind_theme(o)+sq
  Cp<-ggplot2::ggplot(pro,ggplot2::aes(Probability,MAPE))+vth()+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome),shape=21,size=2.4,colour="grey15",stroke=.3)+fill+ux+
    ggplot2::scale_y_continuous(limits=c(0,NA),expand=ggplot2::expansion(mult=c(.02,.08)))+
    ggplot2::labs(x="Frozen model prediction",y="Mean absolute prediction error")+paind_theme(o)+sq
  patchwork::wrap_plots(A,Bp,Cp,nrow=1,guides="collect")+paind_tags(o)&ggplot2::theme(legend.position="bottom")
}

# SHAP瀑布图：与前瞻专图B–E相同的箭头样式、阈值竖线和标签放置规则
paind_waterfall_data <- function(a,row) {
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

paind_waterfall <- function(a,o,cohort_row,threshold=NULL,title=NULL,subtitle=NULL,
                            xlab="Predicted probability of complete success",threshold_colour=PAIND_BLUE,
                            show_threshold=TRUE,compact=FALSE) {
  xlab<-gsub("[[:space:]]+"," ",xlab) # x轴标题保持一行
  row<-match(cohort_row,a$cohort_rows)
  if(is.na(row))stop("患者编号不在SHAP结果中。",call.=FALSE)
  w<-paind_waterfall_data(a,row);d<-w$steps;tt<-w$totals;p<-nrow(d)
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
  cw<-getOption("pa.ind.wf_char_width",if(compact).014 else .022) # 每个字符约占横轴范围的比例（合图中约80 mm宽的方框）
  if(length(cw)!=1L||!is.numeric(cw)||!is.finite(cw)||cw<=0||cw>.08)
    stop("pa.ind.wf_char_width须在(0,0.08]内。")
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
      size=3.4,family=o$font,fontface="bold",show.legend=FALSE)+
    ggplot2::geom_text(data=d[d$Small,,drop=FALSE],
      ggplot2::aes(x=TextX,y=Y,label=Text,hjust=TextHjust),
      size=3.1,family=o$font,color="black")+
    ggplot2::geom_text(data=tt,ggplot2::aes(x=total_text_x,y=Y,label=sprintf("%.3f",Value)),
      hjust=0,size=3.3,family=o$font,color="black",fontface="bold")+
    ggplot2::scale_fill_manual(values=c(Increase=PAIND_YES,Decrease=PAIND_NO),guide="none")+
    ggplot2::scale_color_manual(values=c(Increase="black",Decrease="white"),guide="none")+
    ggplot2::scale_y_continuous(breaks=0:(p+1L),labels=c("Baseline",d$Label,"Prediction"),expand=c(0,0))+
    ggplot2::scale_x_continuous(breaks=br,labels=function(z)format(z,trim=TRUE,scientific=FALSE),expand=c(0,0))+
    ggplot2::coord_cartesian(xlim=xl,ylim=w$ylim,expand=FALSE,clip="on")+
    ggplot2::labs(x=xlab,y=NULL,title=title,subtitle=subtitle)+
    paind_theme(o,base=10)+ggplot2::theme(aspect.ratio=if(compact)NULL else 1,
      axis.title.x=ggplot2::element_text(size=if(compact)9.3 else 10,face="bold",margin=ggplot2::margin(t=3)),
      axis.text.x=ggplot2::element_text(size=8.5,colour="black"),
      axis.text.y=ggplot2::element_text(size=if(compact)8.8 else 10,face="bold",colour="black"),
      plot.title=ggplot2::element_text(size=10.5,face="bold",hjust=if(compact)0 else .5),
      plot.subtitle=ggplot2::element_text(size=8.5,lineheight=1.05),
      plot.margin=ggplot2::margin(5,12,5,8),
      panel.grid.major.y=ggplot2::element_line(colour="grey93",linewidth=.25))
  attr(g,"paind_waterfall_data")<-w
  attr(g,"paind_label_layout")<-list(xlim=xl,step_left=lo,step_right=hi,total_right=total_hi)
  g
}

paind_plot_cases <- function(cases,pro,a,thr,o) {
  panels<-lapply(seq_len(nrow(cases)),function(k) {
    z<-cases[k,,drop=FALSE]
    if(is.na(z$CohortRow)||!z$CohortRow%in%a$cohort_rows)
      return(ggplot2::ggplot()+ggplot2::theme_void()+ggplot2::labs(title=paste(z$Title,"- no patient")))
    paind_waterfall(a,o,z$CohortRow,threshold=thr,title=sprintf("%s (Patient %d)",z$Title,z$CohortRow),subtitle=NULL)
  })
  patchwork::wrap_plots(panels,ncol=2)
}

# 图2b：四类患者的平均SHAP（颜色＝实际结局，浅色三角＝误判）
paind_plot_shap_category <- function(sc,o) {
  lev<-c("TP","FN","TN","FP");d<-sc[sc$Category%in%lev,,drop=FALSE]
  ord<-stats::aggregate(Mean_Abs_SHAP~Label,data=d,FUN=mean);ord<-as.character(ord$Label[order(ord$Mean_Abs_SHAP)])
  off<-c(TP=.27,FN=.09,TN=-.09,FP=-.27)
  d$Y<-match(d$Label,ord)+unname(off[d$Category]);d$Category<-factor(d$Category,levels=lev)
  nn<-vapply(lev,function(k){z<-d$N[d$Category==k];if(length(z))as.integer(z[1]) else 0L},integer(1))
  lab<-sprintf("%s (n = %d)",lev,nn)
  ggplot2::ggplot(d,ggplot2::aes(x=Mean_SHAP,y=Y,fill=Category,shape=Category))+
    ggplot2::geom_hline(yintercept=seq_len(length(ord)-1L)+.5,colour="grey92",linewidth=.3)+
    ggplot2::geom_vline(xintercept=0,colour="grey45",linewidth=.4)+
    ggplot2::geom_segment(ggplot2::aes(x=0,xend=Mean_SHAP,yend=Y),colour="grey60",linewidth=.3)+
    ggplot2::geom_point(size=2.8,colour="grey15",stroke=.35)+
    ggplot2::scale_fill_manual(values=PAIND_CAT_COL,breaks=lev,labels=lab,name=NULL,drop=FALSE)+
    ggplot2::scale_shape_manual(values=c(TP=21,FN=24,TN=21,FP=24),breaks=lev,labels=lab,name=NULL,drop=FALSE)+
    ggplot2::scale_y_continuous(breaks=seq_along(ord),labels=ord,expand=ggplot2::expansion(add=.5))+
    ggplot2::labs(x="Mean SHAP value (contribution to predicted probability)",y=NULL)+
    paind_theme(o)+ggplot2::theme(legend.position="top",panel.grid.major.y=ggplot2::element_blank(),
      axis.text.y=ggplot2::element_text(face="bold",size=11),axis.title.x=ggplot2::element_text(size=12))
}
# 图3：亚组平均预测概率与实际完全成功率（箭头由实际指向预测；向右＝高估）
# Fig3: calibration and discrimination, with validation/prospective paired rows.
# Reference: the supplied validation-subgroup Figure05 script.
PAIND_FAM_COL <- c(Overall="black",Sex="#276FBF",Age="#B23A48",AVS_LI="#16856A",KCNJ5="#8B50A4")
PAIND_FAM_TITLE <- c(Sex="Gender",Age="Age",AVS_LI="AVS",KCNJ5="KCNJ5")

paind_fig3_groups <- function(df,age_cut=53,avs_cut=16) {
  k<-function(x)format(x,trim=TRUE,scientific=FALSE)
  g<-list(list("Overall","Overall","Overall",rep(TRUE,nrow(df))),
    list("Sex","Male","Male",df$Male),list("Sex","Female","Female",!df$Male),
    list("Age",paste0("Age >",k(age_cut)," years"),paste0(">",k(age_cut)," years"),df$Age>age_cut),
    list("Age",paste0("Age <=",k(age_cut)," years"),paste0("≤",k(age_cut)," years"),df$Age<=age_cut),
    list("AVS_LI",paste0("AVS LI >",k(avs_cut)),paste0("LI >",k(avs_cut)),df$AVS_LI>avs_cut),
    list("AVS_LI",paste0("AVS LI <=",k(avs_cut)),paste0("LI ≤",k(avs_cut)),df$AVS_LI<=avs_cut),
    list("KCNJ5","KCNJ5 Mutant","Mutant",!df$KCNJ5_WT),
    list("KCNJ5","KCNJ5 Wild-type","Wild-type",df$KCNJ5_WT))
  lapply(g,function(z)list(Family=z[[1]],Group=z[[2]],Label=z[[3]],Index=which(z[[4]]%in%TRUE),
    Missing=sum(is.na(z[[4]]))))
}

paind_auc <- function(y,p) {
  n1<-sum(y==1L);n0<-sum(y==0L)
  if(!n1||!n0)return(NA_real_)
  (sum(rank(p,ties.method="average")[y==1L])-n1*(n1+1)/2)/(n1*n0)
}

paind_fig3_metrics <- function(df,cohort,o) {
  if(anyNA(df$Actual)||any(!is.finite(df$Probability))||any(!df$Actual%in%c(0L,1L))||
     any(df$Probability<0|df$Probability>1))stop("Fig3需要完整的0/1结局及冻结预测概率。",call.=FALSE)
  grp<-paind_fig3_groups(df,o$age_cut,o$avs_cut);B<-o$fig3_B
  # The original O/E routine skips its RNG draws for single-outcome subgroups.
  # Keep that stream separate from the performance bootstrap, which draws all nonempty groups.
  # Thus both reference routines are reproduced even if a subgroup has one outcome class.
  oe_boot<-paind_seed(o$fig3_seed,lapply(grp,function(gg) {
    y<-df$Actual[gg$Index];p<-df$Probability[gg$Index];n<-length(y)
    values<-rep(NA_real_,B)
    if(n&&sum(y)>0L&&sum(y)<n&&sum(p)>0)for(b in seq_len(B)) {
      ix<-sample.int(n,n,replace=TRUE);e<-sum(p[ix])
      if(e>0)values[b]<-sum(y[ix])/e
    }
    values
  }))
  br_boot<-paind_seed(o$fig3_seed,lapply(grp,function(gg) {
    y<-df$Actual[gg$Index];p<-df$Probability[gg$Index];n<-length(y)
    values<-rep(NA_real_,B)
    if(n)for(b in seq_len(B)) {
      ix<-sample.int(n,n,replace=TRUE);values[b]<-mean((y[ix]-p[ix])^2)
    }
    values
  }))
  do.call(rbind,lapply(seq_along(grp),function(j) {
    gg<-grp[[j]];y<-df$Actual[gg$Index];p<-df$Probability[gg$Index];n<-length(y);O<-sum(y);E<-sum(p)
    ov<-oe_boot[[j]];ov<-ov[is.finite(ov)];bv<-br_boot[[j]];bv<-bv[is.finite(bv)]
    qo<-qb<-ac<-c(NA_real_,NA_real_)
    oe_status<-if(!n)"No patients" else if(E<=0)"Expected count is zero" else if(O==0L||O==n)
      "Single observed outcome class; bootstrap CI not reported" else if(length(ov)<ceiling(.8*B))
      "Too few valid bootstrap replicates" else if(stats::sd(ov)<=1e-12)"Zero bootstrap variance; O/E CI not reported" else "OK"
    if(identical(oe_status,"OK"))qo<-paind_q(ov)
    if(n&&length(bv)>=ceiling(.8*B))qb<-paind_q(bv)
    auc<-if(n)paind_auc(y,p) else NA_real_
    if(n&&min(O,n-O)>=2L) {
      roc<-pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)
      ac<-tryCatch(as.numeric(pROC::ci.auc(roc,method="delong",conf.level=.95))[c(1,3)],
        error=function(e)c(NA_real_,NA_real_))
    }
    data.frame(Cohort=cohort,Family=gg$Family,Group=gg$Group,Label=gg$Label,N=n,O=O,E=E,
      Missing_In_Modifier=gg$Missing,Observed_Rate=if(n)O/n else NA_real_,Mean_Predicted=if(n)E/n else NA_real_,
      OE=if(n&&E>0)O/E else NA_real_,OE_Lower=qo[1],OE_Upper=qo[2],OE_Status=oe_status,
      AUROC=auc,AUROC_Lower=ac[1],AUROC_Upper=ac[2],
      OMB=if(n)1-mean((y-p)^2) else NA_real_,OMB_Lower=1-qb[2],OMB_Upper=1-qb[1],
      Bootstrap_B=B,Bootstrap_Seed=o$fig3_seed,OE_Bootstrap_Valid=length(ov),Brier_Bootstrap_Valid=length(bv),
      Patient_Order=paste(if("CohortRow"%in%names(df))df$CohortRow[gg$Index] else gg$Index,collapse=","),
      stringsAsFactors=FALSE)
  }))
}

# v6：行位置以PDF点（1/72英寸）计，Pos＝距第1行中心的距离。
# 单队列与参考Figure05相同（数据行16.52点，分层标题与相邻数据行13.01点）；
# 验证/前瞻成对行纵向紧凑：同一亚组两行13.0点，相邻亚组16.5点，分层标题与相邻数据行12.5点。
paind_fig3_rows <- function(tab,o) {
  coh<-o$fig3_cohorts;families<-c("Overall",intersect(names(PAIND_FAM_TITLE),o$fig3_families))
  z<-tab[tab$Cohort%in%coh&tab$Family%in%families,,drop=FALSE]
  if(anyDuplicated(paste(z$Cohort,z$Group,sep="|")))stop("Fig3含重复的队列/亚组记录。",call.=FALSE)
  two<-length(coh)==2L
  s_pair<-if(two)13.0 else 16.52;s_group<-if(two)16.5 else 16.52;s_head<-if(two)12.5 else 13.01
  out<-list()
  put<-function(type,family,label,group=NA_character_,cohort=NA_character_)
    out[[length(out)+1L]]<<-data.frame(Type=type,Family=family,Label=label,Group=group,Cohort=cohort,stringsAsFactors=FALSE)
  for(family in families) {
    if(family!="Overall")put("header",family,PAIND_FAM_TITLE[[family]])
    for(group in unique(z$Group[z$Family==family])) {
      label<-z$Label[match(group,z$Group)]
      for(cohort in coh)put("data",family,label,group,cohort)
    }
  }
  if(!length(out))stop("Fig3没有可绘制的亚组。",call.=FALSE)
  rr<-do.call(rbind,out);rr$Pos<-0
  if(nrow(rr)>1L)for(k in 2:nrow(rr))rr$Pos[k]<-rr$Pos[k-1L]+
    if(rr$Type[k]=="header"||rr$Type[k-1L]=="header")s_head else if(identical(rr$Group[k],rr$Group[k-1L]))s_pair else s_group
  pts<-rr[rr$Type=="data",,drop=FALSE]
  ii<-match(paste(pts$Cohort,pts$Group,sep="|"),paste(z$Cohort,z$Group,sep="|"))
  if(anyNA(ii))stop("Fig3的亚组与队列记录不完整。",call.=FALSE)
  pts<-cbind(pts,z[ii,setdiff(names(z),c("Cohort","Family","Group","Label")),drop=FALSE]);rownames(pts)<-NULL
  list(rows=rr,points=pts,total=max(rr$Pos),families=families,cohorts=coh,two=two,pair_step=s_pair)
}

# v6：按参考Figure05_Combined_OE_AUROC_OneMinusBrier的PDF实测尺寸作图（单位：PDF点，1/72英寸）。
# 字号：表格10.24点（参考geom_text 3.6 mm），列标题与轴标题11.38点粗体（4 mm），刻度10点，图例9.6点，脚注9点；
# 线宽、标记大小、列间距同参考图。KCNJ5用普通字符串加fontface绘制（标题粗斜体、图例斜体），与其他文字同一字体，
# 不再用plotmath（plotmath会把KCNJ5逐字拆开且数字5不倾斜）。列标题紧靠表格：标题中心至横线8.6点（下伸字母不触线），
# 横线至第1行中心9.0点。
paind_plot_fig3 <- function(tab,o) {
  lay<-paind_fig3_rows(tab,o);pts<-lay$points;rr<-lay$rows;two<-lay$two
  fs_cell<-3.6*72.27/25.4;fs_head<-4*72.27/25.4;fs_tick<-10;fs_leg<-9.6;fs_note<-9
  # 量字宽需要已打开的图形设备；没有时临时打开Cairo PDF设备
  close_dev<-paind_measure_device();on.exit(close_dev(),add=TRUE)
  tw<-function(s,size,face="plain") {
    s<-unique(as.character(s));s<-s[!is.na(s)&nzchar(s)]
    if(!length(s))return(0)
    max(vapply(s,function(z)grid::convertWidth(grid::grobWidth(grid::textGrob(z,gp=grid::gpar(fontsize=size,
      fontface=face,fontfamily=o$font))),"bigpts",valueOnly=TRUE),numeric(1)))
  }
  fmt<-function(x,d=2)ifelse(is.finite(x),formatC(x,format="f",digits=d),"NE")
  pts$OE_Text<-ifelse(is.finite(pts$OE),paste0(fmt(pts$OE)," (",fmt(pts$OE_Lower),", ",fmt(pts$OE_Upper),")"),"NE")
  oe_title<-"O/E (95% CI)"
  face_of<-function(family)ifelse(family=="KCNJ5","bold.italic","bold")
  hdr<-rr[rr$Type=="header",,drop=FALSE]
  # 横向位置：各列间隙取参考图实测值（点）
  x_sub<-9.86
  w_sub<-max(tw(pts$Label,fs_cell),tw("Subgroup",fs_head,"bold"),
    tw(hdr$Label[hdr$Family!="KCNJ5"],fs_cell,"bold"),tw(hdr$Label[hdr$Family=="KCNJ5"],fs_cell,"bold.italic"))
  x_coh<-x_sub+w_sub+8.44
  w_coh<-if(two)max(tw(pts$Cohort,fs_cell),tw("Cohort",fs_head,"bold")) else 0
  n_left<-if(two)x_coh+w_coh+8.44 else x_coh
  w_n<-max(tw(pts$N,fs_cell),tw("N",fs_head,"bold"));w_o<-max(tw(pts$O,fs_cell),tw("O",fs_head,"bold"))
  w_e<-max(tw(fmt(pts$E),fs_cell),tw("E",fs_head,"bold"))
  x_n<-n_left+w_n/2;x_o<-x_n+w_n/2+11.35+w_o/2;x_e<-x_o+w_o/2+8.16+w_e/2
  f_left<-x_e+w_e/2+8.79;f_right<-f_left+136.8
  w_oe<-max(tw(pts$OE_Text,fs_cell),tw(oe_title,fs_head,"bold"));x_oe<-f_right+8.85+w_oe/2
  b_w<-107.04;b_left<-x_oe+w_oe/2+19.08;b_left<-c(b_left,b_left+b_w+19.92);b_right<-b_left+b_w
  W<-b_right[2]+15.22
  # 纵向位置：先按距上缘的距离（ft）计算，再换算为grid坐标
  tick<-1.8*72/25.4
  ft_hdr<-13;ft_rule<-ft_hdr+8.6;ft_first<-ft_rule+9.0
  ft_axis<-ft_first+lay$total+11.5;ft_tick<-ft_axis+tick;ft_title<-ft_tick+17.1
  ft_leg<-ft_title+26.95+if(two)c(0,15) else 0
  ft_note<-max(ft_leg)+14.13
  H<-ft_note+23
  Y<-function(ft)H-ft
  rr$Y<-Y(ft_first+rr$Pos);pts$Y<-Y(ft_first+pts$Pos);hdr<-rr[rr$Type=="header",,drop=FALSE]
  items<-list(grid::rectGrob(gp=grid::gpar(fill="white",col=NA)))
  add<-function(g){items[[length(items)+1L]]<<-g;invisible(NULL)}
  bp<-function(x)grid::unit(x,"bigpts")
  txt<-function(label,x,y,size=fs_cell,face="plain",just="centre",col="black",lh=1.05)
    add(grid::textGrob(label,x=bp(x),y=bp(y),just=just,gp=grid::gpar(fontsize=size,fontface=face,
      fontfamily=o$font,col=col,lineheight=lh)))
  # 线宽以点给出（lwd 1 = 0.75点）
  seg<-function(x0,x1,y0,y1=y0,col="black",width=.53,lty=1,arrow=NULL)
    add(grid::segmentsGrob(x0=bp(x0),x1=bp(x1),y0=bp(y0),y1=bp(y1),arrow=arrow,
      gp=grid::gpar(col=col,fill=col,lwd=width/.75,lty=lty,lineend="butt")))
  box<-function(x,y,w,h,col)add(grid::rectGrob(x=bp(x),y=bp(y),width=bp(w),height=bp(h),gp=grid::gpar(fill=col,col=NA)))
  mark<-function(x,y,shape,col,size) {
    if(shape=="circle")add(grid::circleGrob(x=bp(x),y=bp(y),r=bp(size/2),gp=grid::gpar(col=NA,fill=col)))
    else add(grid::rectGrob(x=bp(x),y=bp(y),width=bp(size),height=bp(size),gp=grid::gpar(col=NA,fill=col)))
  }
  shape_of<-function(cohort)if(two&&cohort=="Prospective")"circle" else "square"
  alpha_of<-function(cohort,kind)if(!two)(if(kind=="bar").87 else 1) else
    if(cohort=="Validation")(if(kind=="bar").40 else .45) else (if(kind=="bar").87 else 1)
  family_col<-function(family,cohort,kind="point")grDevices::adjustcolor(PAIND_FAM_COL[[family]],alpha.f=alpha_of(cohort,kind))
  # 列标题与表头横线
  xs<-c(Subgroup=x_sub,N=x_n,O=x_o,E=x_e);if(two)xs<-c(xs[1],Cohort=x_coh,xs[-1])
  for(nm in names(xs))txt(nm,xs[[nm]],Y(ft_hdr),fs_head,"bold",if(nm%in%c("Subgroup","Cohort"))"left" else "centre")
  txt("Observed / Expected",(f_left+f_right)/2,Y(ft_hdr),fs_head,"bold")
  txt(oe_title,x_oe,Y(ft_hdr),fs_head,"bold")
  for(j in 1:2)txt(c("AUROC","1-Brier")[j],(b_left[j]+b_right[j])/2,Y(ft_hdr),fs_head,"bold")
  seg(x_sub,b_right[2],Y(ft_rule),width=.53)
  # 左侧表格
  for(k in seq_len(nrow(hdr)))txt(hdr$Label[k],x_sub,hdr$Y[k],fs_cell,face_of(hdr$Family[k]),"left")
  gl<-unique(pts[c("Group","Label")])
  for(k in seq_len(nrow(gl)))txt(gl$Label[k],x_sub,mean(pts$Y[pts$Group==gl$Group[k]]),fs_cell,"plain","left")
  for(k in seq_len(nrow(pts))) {
    z<-pts[k,,drop=FALSE]
    if(two)txt(z$Cohort,x_coh,z$Y,fs_cell,"plain","left")
    txt(z$N,x_n,z$Y);txt(z$O,x_o,z$Y);txt(fmt(z$E),x_e,z$Y);txt(z$OE_Text,x_oe,z$Y)
  }
  # 坐标轴：轴线1.28点、刻度线1.17点、刻度长1.8 mm、刻度文字距刻度3点
  draw_axis<-function(left,right,lim,breaks,labels) {
    map<-function(v)left+(right-left)*(v-lim[1])/diff(lim)
    seg(left,right,Y(ft_axis),width=1.28)
    for(i in seq_along(breaks)) {
      seg(map(breaks[i]),map(breaks[i]),Y(ft_axis),Y(ft_tick),width=1.17)
      txt(labels[i],map(breaks[i]),Y(ft_tick+3),fs_tick,"plain",c("centre","top"))
    }
  }
  # O/E森林图；超出0–1.5者以箭头标示
  fx<-function(v)f_left+(f_right-f_left)*v/1.5
  seg(fx(1),fx(1),Y(ft_axis),Y(ft_rule)-3.7,col="grey45",width=1.17,lty="dashed")
  any_arrow<-FALSE
  for(k in seq_len(nrow(pts))) {
    z<-pts[k,,drop=FALSE];cc<-family_col(z$Family,z$Cohort);sh<-shape_of(z$Cohort)
    if(all(is.finite(c(z$OE_Lower,z$OE_Upper))))
      seg(fx(min(1.5,max(0,z$OE_Lower))),fx(min(1.5,max(0,z$OE_Upper))),z$Y,col=cc,width=1.71)
    if(is.finite(z$OE)&&z$OE>=0&&z$OE<=1.5)mark(fx(z$OE),z$Y,sh,cc,if(sh=="circle")7.6 else if(two)7.0 else 7.6)
    if((is.finite(z$OE_Upper)&&z$OE_Upper>1.5)||(is.finite(z$OE)&&z$OE>1.5)) {
      any_arrow<-TRUE
      seg(fx(1.43),fx(1.495),z$Y,col=cc,width=1.49,arrow=grid::arrow(length=grid::unit(1.3,"mm"),type="closed"))
    }
  }
  fb<-seq(0,1.5,.25)
  draw_axis(f_left,f_right,c(0,1.5),fb,vapply(fb,function(v)format(v,trim=TRUE,scientific=FALSE),character(1)))
  txt(oe_title,(f_left+f_right)/2,Y(ft_title),fs_head,"bold",c("centre","top"))
  # AUROC与1-Brier条图：各自下限包含估计值与CI下限；刻度保留一位小数
  lim_of<-function(v){v<-v[is.finite(v)];lower<-if(length(v))floor(10*min(v)+1e-9)/10 else .6
    c(max(0,min(.6,lower)),1)}
  bar_limits<-list();bar_h<-if(two).91*lay$pair_step else 15.09
  for(j in seq_len(2)) {
    est<-c("AUROC","OMB")[j];lo<-paste0(est,"_Lower");hi<-paste0(est,"_Upper")
    left<-b_left[j];right<-b_right[j];lim<-lim_of(c(pts[[est]],pts[[lo]]));bar_limits[[est]]<-lim
    map<-function(v)left+(right-left)*(pmin(1,pmax(lim[1],v))-lim[1])/diff(lim)
    ticks<-if(diff(lim)>.45)seq(lim[1],1,.2) else seq(lim[1],1,.1)
    if(abs(utils::tail(ticks,1)-1)>1e-8)ticks<-sort(unique(c(ticks,1)))
    for(t in ticks[ticks>lim[1]+1e-8&ticks<1-1e-8])seg(map(t),map(t),Y(ft_axis),Y(ft_rule),col="grey94",width=.85)
    for(k in seq_len(nrow(pts))) {
      z<-pts[k,,drop=FALSE]
      if(!is.finite(z[[est]])){txt("NE",left+6,z$Y,fs_leg,"plain","left","grey40");next}
      xe<-map(z[[est]]);box((left+xe)/2,z$Y,xe-left,bar_h,family_col(z$Family,z$Cohort,"bar"))
      if(all(is.finite(c(z[[lo]],z[[hi]]))))seg(map(z[[lo]]),map(z[[hi]]),z$Y,width=1.17)
      sh<-if(two)shape_of(z$Cohort) else "circle"
      mark(xe,z$Y,sh,"black",if(sh=="circle")4.4 else 4.0)
    }
    draw_axis(left,right,lim,ticks,sprintf("%.1f",ticks))
  }
  txt("Performance (95% CI)",(b_left[1]+b_right[2])/2,Y(ft_title),fs_head,"bold",c("centre","top"))
  # 图例居中于两条图下方：键宽4 mm、色块9.8点（同参考图）；KCNJ5斜体
  key<-11.34;kfill<-9.8
  legend_row<-function(labels,faces,draws,y,size=fs_leg) {
    w<-vapply(seq_along(labels),function(k)tw(labels[k],size,faces[k]),numeric(1))
    avail<-b_right[2]-b_left[1];fixed<-length(labels)*(key+2)+8.16*(length(labels)-1)
    if(fixed+sum(w)>avail){sc<-max(.5,(avail-fixed)/sum(w));size<-size*sc;w<-w*sc}
    x<-(b_left[1]+b_right[2])/2-(fixed+sum(w))/2
    for(k in seq_along(labels)) {
      draws[[k]](x+key/2,y);txt(labels[k],x+key+2,y,size,faces[k],"left");x<-x+key+2+w[k]+8.16
    }
  }
  fams<-lay$families
  labs<-unname(c(Overall="Overall",Sex="Gender",Age="Age",AVS_LI="AVS",KCNJ5="KCNJ5")[fams])
  legend_row(labs,ifelse(fams=="KCNJ5","italic","plain"),lapply(fams,function(f) {
    col<-grDevices::adjustcolor(PAIND_FAM_COL[[f]],alpha.f=.87);function(x,y)box(x,y,kfill,kfill,col)}),Y(ft_leg[1]))
  if(two)legend_row(c("Validation","Prospective"),c("plain","plain"),list(
    function(x,y){box(x,y,kfill,kfill,grDevices::adjustcolor("grey35",alpha.f=.40));mark(x,y,"square","black",4.0)},
    function(x,y){box(x,y,kfill,kfill,grDevices::adjustcolor("grey35",alpha.f=.87));mark(x,y,"circle","black",4.4)}),Y(ft_leg[2]))
  txt(paste0("O = observed complete success; E = sum of frozen probabilities; O/E < 1 indicates over-prediction.\n",
      "O/E and 1-Brier: ",o$fig3_B," patient-bootstrap resamples; AUROC: DeLong 95% CI. NE = not estimable.",
      if(any_arrow)" Arrows mark O/E intervals beyond 0–1.5." else ""),
    6.25,Y(ft_note),fs_note,"plain",c("left","top"),lh=.9)
  g<-grid::gTree(children=do.call(grid::gList,items))
  attr(g,"paind_fig3_points")<-pts;attr(g,"paind_fig3_axis_limits")<-bar_limits
  list(plot=g,width=W/72,height=H/72)
}

paind_fig3_legend <- function(R,o) {
  f3<-R$fig3;coh<-o$fig3_cohorts
  n<-function(co)as.integer(f3$N[f3$Cohort==co&f3$Family=="Overall"][1])
  head<-if(length(coh)==2L)sprintf(paste("Subgroup calibration and discrimination of frozen TabPFN V2 in the validation (n = %d)",
    "and prospective (n = %d) cohorts. For each subgroup, the upper row is validation (light squares and bars)",
    "and the lower row is prospective (solid circles and darker bars)."),n("Validation"),n("Prospective")) else
    sprintf("Subgroup calibration and discrimination of frozen TabPFN V2 in the %s cohort (n = %d).",tolower(coh),n(coh))
  paste(head,"O denotes observed complete success; E is the sum of the original frozen probabilities.",
    sprintf("The O/E forest shows percentile 95%% CIs from %d ordinary within-subgroup patient-bootstrap resamples (seed %d);",
      o$fig3_B,o$fig3_seed),"the dashed reference is O/E = 1. Values below 1 indicate over-prediction.",
    "Bars show AUROC with DeLong 95% CIs and 1-Brier with bootstrap percentile 95% CIs.",
    sprintf("Age is split at %s years and AVS LI at %s. Missing subgroup values are excluded only from the relevant analysis.",
      format(o$age_cut),format(o$avs_cut)),
    "The combined Gender/KCNJ5 rows are retained in table 08 but omitted from this figure. Subgroups overlap and analyses are exploratory.",
    "The axis minimum for each performance panel is chosen to include its displayed estimates and lower confidence limits.",
    "CI, confidence interval; LI, lateralization index; O/E, observed-to-expected ratio; NE, not estimable.")
}


paind_ad_plot_data <- function(fit,Sp,pros_ids) {
  X<-as.matrix(Sp)
  if(!all(PAIND_FEATURES%in%colnames(X)))stop("适用域绘图缺少7种激素原始值。",call.=FALSE)
  X<-X[,PAIND_FEATURES,drop=FALSE]
  if(length(pros_ids)!=nrow(X)||anyNA(pros_ids)||anyDuplicated(pros_ids))
    stop("前瞻适用域图的患者编号与激素数据行不匹配。",call.=FALSE)
  Z<-sweep(sweep(log(X),2,fit$mu,"-"),2,fit$sd,"/")
  zr<-data.frame(Feature=PAIND_FEATURES,lo=(log(fit$p_lo)-fit$mu)/fit$sd,hi=(log(fit$p_hi)-fit$mu)/fit$sd,
    q1=apply(fit$Z,2,stats::quantile,.25,names=FALSE),q3=apply(fit$Z,2,stats::quantile,.75,names=FALSE))
  outside<-sweep(X,2,fit$p_lo,"<")|sweep(X,2,fit$p_hi,">")
  pts<-data.frame(Feature=rep(PAIND_FEATURES,each=nrow(X)),Patient=rep(pros_ids,length(PAIND_FEATURES)),
    Value=as.vector(X),z=as.vector(Z),Outside=as.vector(outside),stringsAsFactors=FALSE)
  lev<-rev(PAIND_FEATURES);zr$Y<-match(zr$Feature,lev)
  pts$Y<-match(pts$Feature,lev)+paind_seed(1L,stats::runif(nrow(pts),-.15,.15))
  pts$Out<-factor(ifelse(pts$Outside%in%TRUE,"Outside training P1-P99","Within training P1-P99"),
    levels=c("Within training P1-P99","Outside training P1-P99"))
  list(ranges=zr,points=pts,levels=lev)
}

# labels=FALSE：不标注患者编号（A的9、17号及B红点旁编号均不画，图注相应删去编号说明），其余与标注版相同
# side：两个正方形方框的边长（英寸）；标注版4.8，v8不标注版取其3/4即3.6
paind_plot_ad <- function(fit,ad,Sp,o,pros_ids=NULL,labels=TRUE,side=4.8) {
  if(is.null(pros_ids))pros_ids<-ad$CohortRow[ad$Cohort=="Prospective"]
  tr<-data.frame(Cohort="Training (leave-one-out)",D2=fit$d2_loo,NN=fit$nn_loo,CohortRow=NA_integer_)
  nw<-data.frame(Cohort=ad$Cohort,D2=ad$Mahalanobis_D2,NN=ad$NN_Distance,CohortRow=ad$CohortRow)
  lv<-c("Training (leave-one-out)","Validation","Prospective")
  d<-rbind(tr,nw);d$Cohort<-factor(d$Cohort,levels=lv)
  lab<-nw[nw$Cohort=="Prospective"&(nw$D2>fit$d2_thr[1]|nw$NN>fit$nn_thr[1]),,drop=FALSE]
  # v6：A图例加粗、分三行左对齐，移入方框右下角；9、17号的编号与引线同图B（红色粗体3.0、grey45细线）
  A<-ggplot2::ggplot(d,ggplot2::aes(D2,NN,colour=Cohort,size=Cohort,alpha=Cohort))+
    ggplot2::geom_vline(xintercept=fit$d2_thr,linetype=c("dashed","solid"),colour="grey40",linewidth=.4)+
    ggplot2::geom_hline(yintercept=fit$nn_thr,linetype=c("dashed","solid"),colour="grey40",linewidth=.4)+
    ggplot2::geom_point()+
    (if(labels)ggrepel::geom_text_repel(data=lab,ggplot2::aes(D2,NN,label=CohortRow),inherit.aes=FALSE,
      colour=PAIND_RED,size=3.0,fontface="bold",family=o$font,nudge_y=.12,seed=1L,
      min.segment.length=0,segment.color="grey45",segment.size=.25,box.padding=.22,point.padding=.15,max.overlaps=Inf) else NULL)+
    ggplot2::scale_colour_manual(values=stats::setNames(c("grey60",PAIND_BLUE,PAIND_ORANGE),lv),breaks=lv,name=NULL)+
    ggplot2::scale_size_manual(values=stats::setNames(c(1.3,1.9,2.3),lv),breaks=lv,name=NULL)+
    ggplot2::scale_alpha_manual(values=stats::setNames(c(.55,.8,.95),lv),breaks=lv,name=NULL)+
    ggplot2::guides(colour=ggplot2::guide_legend(ncol=1),size=ggplot2::guide_legend(ncol=1),alpha=ggplot2::guide_legend(ncol=1))+
    ggplot2::labs(x="Squared Mahalanobis distance (D²)",y="Distance to nearest training patient",
      caption=paste0("Dashed: training P95; solid: training P99 (leave-one-out).",
        if(labels)"\nNumbers identify prospective patients above P95." else ""))+
    paind_theme(o)+ggplot2::theme(axis.title=ggplot2::element_text(size=11.3,face="bold"),
      plot.caption=ggplot2::element_text(size=8.5,hjust=0),legend.text=ggplot2::element_text(size=8.8,face="bold"),
      legend.direction="vertical",legend.key.height=grid::unit(4.2,"mm"),
      legend.background=ggplot2::element_rect(fill="white",colour=NA),legend.key=ggplot2::element_rect(fill=NA,colour=NA),
      legend.margin=ggplot2::margin(3,4,3,4),plot.margin=ggplot2::margin(6,8,6,8))+
    paind_legend_inside(c(.985,.015),c(1,0))
  dat<-paind_ad_plot_data(fit,Sp,pros_ids);zr<-dat$ranges;pts<-dat$points
  red<-pts[pts$Outside%in%TRUE&is.finite(pts$z),,drop=FALSE]
  xr<-range(c(zr$lo,zr$hi,pts$z),finite=TRUE);span<-max(diff(xr),1);xr<-xr+c(-.10,.10)*span
  ol<-levels(pts$Out)
  # 横轴标题：宽于方框时分两行（v9：不标注版3.6英寸方框为两行；标注版4.8英寸方框仍为一行）
  xtB<-"Log-standardized concentration (training mean 0, SD 1)"
  if(paind_text_width_pt(xtB,11.3,"bold",o$font)>72*side)xtB<-"Log-standardized concentration\n(training mean 0, SD 1)"
  # v6：B图例加粗，移入方框内最上方（纵轴上端留出空白，图例不压18-OHF行）；横轴标题一行
  Bp<-ggplot2::ggplot()+
    ggplot2::geom_segment(data=zr,ggplot2::aes(x=lo,xend=hi,y=Y,yend=Y),colour="grey82",linewidth=5)+
    ggplot2::geom_segment(data=zr,ggplot2::aes(x=q1,xend=q3,y=Y,yend=Y),colour="grey60",linewidth=5)+
    ggplot2::geom_point(data=pts,ggplot2::aes(x=z,y=Y,fill=Out),shape=21,size=1.9,colour="grey20",stroke=.25,na.rm=TRUE)+
    (if(labels)ggrepel::geom_text_repel(data=red,ggplot2::aes(x=z,y=Y,label=Patient),inherit.aes=FALSE,
      colour=PAIND_RED,size=3.0,fontface="bold",family=o$font,seed=17L,nudge_y=.23,
      min.segment.length=0,segment.color="grey45",segment.size=.25,box.padding=.25,point.padding=.15,
      force=1.5,max.overlaps=Inf,max.iter=20000,max.time=2,xlim=xr,ylim=c(.5,7.45)) else NULL)+
    ggplot2::scale_fill_manual(values=stats::setNames(c("white",PAIND_RED),ol),breaks=ol,name=NULL,drop=FALSE)+
    ggplot2::scale_y_continuous(breaks=seq_along(dat$levels),labels=unname(PAIND_LABELS[dat$levels]),
      expand=ggplot2::expansion(add=c(.55,1.05)))+
    ggplot2::coord_cartesian(xlim=xr,clip="off")+
    ggplot2::labs(x=xtB,y=NULL,
      caption=paste0("Light bar: training P1-P99; dark bar: training interquartile range.",
        if(labels)"\nNumbers beside red points identify prospective patients (original cohort IDs)." else ""))+
    paind_theme(o)+ggplot2::theme(axis.text.y=ggplot2::element_text(face="bold",size=10.5),
      plot.caption=ggplot2::element_text(size=8.5,hjust=0),axis.title.x=ggplot2::element_text(size=11.3,face="bold"),
      legend.text=ggplot2::element_text(size=8.8,face="bold"),legend.direction="horizontal",
      legend.background=ggplot2::element_rect(fill="white",colour=NA),legend.key=ggplot2::element_rect(fill=NA,colour=NA),
      legend.margin=ggplot2::margin(2,4,2,4),plot.margin=ggplot2::margin(6,15,6,8))+
    paind_legend_inside(c(.5,.985),c(.5,1))
  # 两个方框均为固定边长的正方形（英寸）；整图尺寸由排版结果计算，不留多余空白
  S<-side
  p<-patchwork::wrap_plots(A,Bp,nrow=1)+
    patchwork::plot_layout(widths=grid::unit(c(S,S),"in"),heights=grid::unit(S,"in"))+paind_tags(o)
  sz<-tryCatch(paind_patch_size(p),error=function(e)c(NA_real_,NA_real_))
  if(!all(is.finite(sz))||sz[1]<2*S||sz[2]<S)sz<-c(2*S+2.7,S+1.5)
  attr(p,"paind_size")<-sz
  attr(p,"paind_ad_outliers")<-red[c("Patient","Feature","Value","z","Outside")]
  p
}

# 图5：个体预测总览（同图A，另标CII>界值与类固醇谱不典型者）
paind_plot_overview <- function(pro,tiers,ts,thr,B,cases,o) {
  d<-pro[order(pro$Rank),,drop=FALSE];n<-nrow(d);cuts<-tiers$cuts;tl<-paind_tier_labels(cuts)
  d$Outcome<-factor(ifelse(d$Actual==1L,"Yes","No"),levels=c("No","Yes"))
  d$Stability<-factor(ifelse(d$CII>o$cii_cut,"Unstable","Stable"),levels=c("Stable","Unstable"))
  d$Profile<-factor(ifelse(d$AD_Status=="Within","Typical","Atypical"),levels=c("Typical","Atypical"))
  tn<-c("Low","Intermediate","High");lower<-c(0,cuts);upper<-c(cuts,1);mid<-(lower+upper)/2
  ts<-ts[match(tn,ts$Tier),,drop=FALSE]
  cnt<-ifelse(ts$N>0,sprintf("Yes %d/%d (%s%%)",ts$Yes,ts$N,formatC(100*ts$Observed_Yes_Rate,format="f",digits=1)),"No patients")
  # 各层实际完全成功率的Clopper-Pearson精确95% CI；保留一位小数
  ci_txt<-ifelse(ts$N>0,sprintf("95%% CI %s–%s%%",formatC(100*ts$Exact_Lower95,format="f",digits=1),
    formatC(100*ts$Exact_Upper95,format="f",digits=1)),"")
  sp<-pmin(.042,(upper-lower)/4.4);xr<-n+1.9
  cs<-d[d$CohortRow%in%cases$CohortRow,,drop=FALSE];cs$Lab<-cases$Category[match(cs$CohortRow,cases$CohortRow)]
  up<-cs$UI95_Upper+.075<=1;cs$LabelY<-ifelse(up,cs$UI95_Upper+.03,cs$UI95_Lower-.03);cs$LabelV<-ifelse(up,0,1)
  xb<-unique(c(1L,if(n>=10L)seq(10L,n,by=10L),n))
  ggplot2::ggplot(d,ggplot2::aes(x=Rank,y=Probability))+
    ggplot2::annotate("rect",xmin=-Inf,xmax=Inf,ymin=c(-Inf,cuts),ymax=c(cuts,Inf),fill=unname(PAIND_TIER_COL[tn]),colour=NA)+
    ggplot2::geom_hline(yintercept=thr,linetype="22",colour="grey15",linewidth=.5)+
    ggplot2::annotate("text",x=.4,y=thr,label=sprintf("Threshold %.3f",thr),hjust=0,vjust=-.55,size=3.1,
      family=o$font,colour="grey15")+
    ggplot2::geom_linerange(ggplot2::aes(ymin=UI95_Lower,ymax=UI95_Upper,colour=Stability),linewidth=.5)+
    ggplot2::geom_point(ggplot2::aes(fill=Outcome,shape=Profile),size=2.4,colour="grey15",stroke=.35)+
    ggplot2::geom_text(data=cs,ggplot2::aes(x=Rank,y=LabelY,label=Lab,vjust=LabelV),inherit.aes=FALSE,
      fontface="bold",size=3.3,family=o$font)+
    ggplot2::annotate("text",x=xr,y=mid+1.5*sp,label=tn,hjust=0,fontface="bold",size=3.1,family=o$font)+
    ggplot2::annotate("text",x=xr,y=mid+.5*sp,label=unname(tl[tn]),hjust=0,size=3,family=o$font)+
    ggplot2::annotate("text",x=xr,y=mid-.5*sp,label=cnt,hjust=0,size=3,family=o$font)+
    ggplot2::annotate("text",x=xr,y=mid-1.5*sp,label=ci_txt,hjust=0,size=3,family=o$font)+
    ggplot2::scale_fill_manual(values=c(No=PAIND_NO,Yes=PAIND_YES),breaks=c("No","Yes"),name="Observed Result",drop=FALSE)+
    ggplot2::scale_colour_manual(values=c(Stable="grey45",Unstable=PAIND_ORANGE),breaks=c("Stable","Unstable"),
      labels=c(sprintf("95%% uncertainty interval (%d bootstrap models)",B),sprintf("95%% uncertainty interval, CII > %s",format(o$cii_cut))),
      name=NULL,drop=FALSE)+
    ggplot2::scale_shape_manual(values=c(Typical=21,Atypical=23),breaks=c("Typical","Atypical"),
      labels=c("Steroid profile within training data","Atypical steroid profile"),name=NULL,drop=FALSE)+
    ggplot2::guides(fill=ggplot2::guide_legend(order=1,override.aes=list(shape=21,size=3)),
      colour=ggplot2::guide_legend(order=2,override.aes=list(linewidth=.8)),
      shape=ggplot2::guide_legend(order=3,override.aes=list(fill="white",size=3)))+
    ggplot2::scale_x_continuous(breaks=xb,expand=ggplot2::expansion(add=.9))+
    ggplot2::scale_y_continuous(breaks=seq(0,1,.2),labels=function(z)formatC(z,format="f",digits=1),
      expand=ggplot2::expansion(add=.015))+
    ggplot2::coord_cartesian(xlim=c(1,n),ylim=c(0,1),clip="off")+
    ggplot2::labs(x="Patients ranked by predicted probability",y="Predicted probability of complete success")+
    paind_theme(o)+ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="top",legend.justification="left",
      legend.box="vertical",legend.box.just="left",legend.direction="horizontal",legend.margin=ggplot2::margin(0,0,0,0),
      legend.spacing.y=grid::unit(1,"mm"),legend.key=ggplot2::element_rect(fill=NA,colour=NA),
      legend.title=ggplot2::element_text(face="bold",size=9.5),plot.margin=ggplot2::margin(8,112,5,5))
}

# 第6部分：一页式个体报告（文字用grid排版并按宽度自动换行）
paind_text_grob <- function(paras,heading=NULL,size=9,heading_size=size+1,width=112,family="sans",colour="black",gap=3.5,lh=1.18) {
  items<-list();y<-2
  add<-function(txt,fs,face) {
    w<-paste(strwrap(txt,width=width),collapse="\n");nl<-length(strsplit(w,"\n",fixed=TRUE)[[1]])
    items[[length(items)+1L]]<<-list(t=w,fs=fs,face=face,y=y);y<<-y+nl*fs*lh+gap
  }
  if(!is.null(heading))add(heading,heading_size,"bold")
  for(p in paras)add(p,size,"plain")
  gl<-lapply(items,function(z)grid::textGrob(z$t,x=grid::unit(4,"pt"),y=grid::unit(1,"npc")-grid::unit(z$y,"pt"),
    just=c("left","top"),gp=grid::gpar(fontsize=z$fs,fontface=z$face,fontfamily=family,col=colour,lineheight=lh)))
  grid::gTree(children=do.call(grid::gList,gl))
}
# v8：“;”改为“.”，其后首个小写字母改为大写（如“P1–P99; distances”→“P1–P99. Distances”）
paind_semicolon_to_period <- function(x) {
  x<-gsub(";([[:space:]]*)(\\p{Ll})",".\\1\\U\\2",x,perl=TRUE)
  gsub(";",".",x,fixed=TRUE)
}
# v8：分段着色的单行标题（用于概率条标题，概率值红色）。各段依次紧接排列，左端对齐所在面板；
# 字宽在绘图时按同一字体计算，基线位于面板上缘之上“5.5点标题下边距＋字体下伸高度”处，与ggplot的plot.title一致。
# 字体设在gTree的gp上（annotation_custom会替换grob的viewport，但保留gp）。
paind_rich_title <- function(parts,cols,size=12,face="bold",family="sans") {
  y<-grid::unit(1,"npc")+grid::unit(5.5,"pt")+grid::unit(1,"strdescent","gjpqyQ")
  x<-grid::unit(0,"npc");kids<-vector("list",length(parts))
  for(k in seq_along(parts)) {
    kids[[k]]<-grid::textGrob(parts[k],x=x,y=y,just=c("left","bottom"),gp=grid::gpar(col=cols[k]))
    x<-x+grid::unit(1,"strwidth",parts[k])
  }
  grid::gTree(children=do.call(grid::gList,kids),gp=grid::gpar(fontsize=size,fontface=face,fontfamily=family))
}

# v7：两端对齐的文字块。paras为段落列表，每段含segs（若干list(text,face)片段）、size、gap（段前距，点）、col。
# 按固定宽度width_pt（点）断行；非段末行把剩余宽度平均分到词间，段末行左对齐；文字块在所在区域水平居中，
# 左右留白相等。词宽用当前图形设备量取，height_pt属性为文字块所需高度（点）。
paind_justify <- function(paras,width_pt,family="sans",lead=1.30,top_pt=2,bottom_pt=3) {
  close_dev<-paind_measure_device();on.exit(close_dev(),add=TRUE)
  mw<-function(s,size,face)grid::convertWidth(grid::grobWidth(grid::textGrob(s,gp=grid::gpar(fontsize=size,
    fontface=face,fontfamily=family))),"bigpts",valueOnly=TRUE)
  kids<-list();y<-top_pt;started<-FALSE
  for(p in paras) {
    words<-character(0);faces<-character(0)
    for(sg in p$segs) {
      w<-strsplit(trimws(sg$text),"[[:space:]]+")[[1]];w<-w[nzchar(w)]
      words<-c(words,w);faces<-c(faces,rep(sg$face,length(w)))
    }
    if(!length(words))next
    ww<-vapply(seq_along(words),function(k)mw(words[k],p$size,faces[k]),numeric(1))
    sp<-mw("n n",p$size,"plain")-mw("nn",p$size,"plain")
    lines<-list();cur<-integer(0);cw<-0
    for(k in seq_along(words)) {
      add<-if(length(cur))sp+ww[k] else ww[k]
      if(length(cur)&&cw+add>width_pt+.01){lines[[length(lines)+1L]]<-cur;cur<-k;cw<-ww[k]}
      else{cur<-c(cur,k);cw<-cw+add}
    }
    lines[[length(lines)+1L]]<-cur
    if(started)y<-y+p$gap
    started<-TRUE
    for(li in seq_along(lines)) {
      idx<-lines[[li]];n<-length(idx)
      g<-if(li<length(lines)&&n>1L)(width_pt-sum(ww[idx]))/(n-1L) else sp
      xs<-c(0,cumsum(ww[idx]+g))[seq_len(n)]
      base<-y+.92*p$size
      for(j in seq_len(n))kids[[length(kids)+1L]]<-grid::textGrob(words[idx[j]],
        x=grid::unit(.5,"npc")+grid::unit(xs[j]-width_pt/2,"bigpts"),y=grid::unit(1,"npc")-grid::unit(base,"bigpts"),
        just=c("left","bottom"),gp=grid::gpar(fontsize=p$size,fontface=faces[idx[j]],fontfamily=family,col=p$col))
      y<-y+lead*p$size
    }
  }
  g<-grid::gTree(children=do.call(grid::gList,kids))
  attr(g,"height_pt")<-y+bottom_pt
  g
}

# v7：报告页末文字（Summary与两行加粗说明）。Outcome stratum与Prediction stability加粗，其后的句子另起一行；
# Applicability、Main contributing steroids的标签加粗；增加验证队列该层完全成功率；删去At the locked threshold一句。
paind_report_paras <- function(row,ctx,o) {
  pro<-ctx$pro;r<-pro[match(row,pro$CohortRow),,drop=FALSE];a<-ctx$shap;i<-match(row,a$cohort_rows)
  tl<-paind_tier_labels(ctx$tiers$cuts);tier<-as.character(r$Tier);ts<-ctx$tier_table
  rate<-function(co){z<-ts[ts$Cohort==co&ts$Tier==tier,,drop=FALSE]
    if(!nrow(z)||!z$N[1])"n/a" else sprintf("%.1f%% (%d/%d, 95%% CI %.1f–%.1f%%)",100*z$Observed_Yes_Rate[1],z$Yes[1],z$N[1],
      100*z$Exact_Lower95[1],100*z$Exact_Upper95[1])}
  s<-a$S[i,];f<-a$features;val<-vapply(f,function(nm)trimws(formatC(a$display[[nm]][i],format="fg",digits=4)),character(1))
  top<-order(-abs(s))[1:3];unstable<-r$CII>o$cii_cut;pc<-function(x)sprintf("%.0f",x)
  ad_body<-switch(r$AD_Status,
    Within=sprintf("steroid profile within the training data (all seven steroids inside training P1–P99; distances at training percentiles %s and %s).",
      pc(r$Mahalanobis_Percentile),pc(r$NN_Percentile)),
    Borderline=paste("BORDERLINE.",if(r$Range_Flag)paste0("Outside training P1–P99: ",r$Steroids_Outside_P1_P99,".") else "",
      sprintf("Mahalanobis distance at training percentile %s; nearest-neighbour distance at percentile %s.",
        pc(r$Mahalanobis_Percentile),pc(r$NN_Percentile))),
    Outside=paste(sprintf("OUTSIDE the training data (Mahalanobis distance at training percentile %s; nearest-neighbour distance at percentile %s).",
      pc(r$Mahalanobis_Percentile),pc(r$NN_Percentile)),if(r$Range_Flag)paste0("Outside training P1–P99: ",r$Steroids_Outside_P1_P99,".") else ""))
  tseg<-function(text,face="plain")list(text=text,face=face)
  tpar<-function(segs,size=8.5,gap=2.5,col="black")list(segs=segs,size=size,gap=gap,col=col)
  out<-list(tpar(list(tseg("Summary","bold")),size=9.5,gap=0),
    tpar(list(tseg(sprintf("Outcome stratum: %s (%s)",tier,unname(tl[tier])),"bold")),gap=2),
    tpar(list(tseg(sprintf("Complete success in this stratum: %s of training patients, %s of validation patients and %s of prospective patients.",
      rate("Training"),rate("Validation"),rate("Prospective")))),gap=0),
    tpar(list(tseg(paste("Prediction stability:",if(unstable)"UNSTABLE." else "stable."),"bold"))),
    tpar(list(tseg(sprintf("%.0f%% of %d bootstrap models classify this patient differently (CII %.2f). %s",100*r$CII,ctx$B,r$CII,
      if(r$UI_Crosses_Threshold)"The uncertainty interval crosses the threshold." else "The uncertainty interval lies on one side of the threshold."))),gap=0),
    tpar(list(tseg("Applicability:","bold"),tseg(gsub("  +"," ",trimws(ad_body))))),
    tpar(list(tseg("Main contributing steroids:","bold"),tseg(paste0(paste(sprintf("%s %s %s (%+.3f)",unname(a$labels[f[top]]),val[top],
      unname(PAIND_UNITS[f[top]]),s[top]),collapse="; "),".")))),
    tpar(list(tseg(if(unstable||r$AD_Status!="Within")"Caution: unstable prediction and/or atypical steroid profile; do not use this estimate on its own." else
      "No stability or applicability warning."))),
    tpar(list(tseg("Research use only. The effect of the model on clinical decisions has not been evaluated.","bold")),size=8.1,gap=5,col="grey15"))
  if(isTRUE(o$report_outcome))out[[length(out)+1L]]<-tpar(list(tseg(sprintf(
    "Observed outcome (known only after follow-up, shown for illustration): %s.",
    if(r$Actual==1L)"complete success" else "no complete success"),"bold")),size=8.1,gap=.5,col="grey15")
  # v8：报告中的“;”一律改为“.”，其后首个单词首字母大写
  lapply(out,function(p){p$segs<-lapply(p$segs,function(sg){sg$text<-paind_semicolon_to_period(sg$text);sg});p})
}

paind_report <- function(row,ctx,o) {
  pro<-ctx$pro;r<-pro[match(row,pro$CohortRow),,drop=FALSE];a<-ctx$shap;i<-match(row,a$cohort_rows)
  thr<-ctx$thr;cuts<-ctx$tiers$cuts;tl<-paind_tier_labels(cuts)
  # v7：页首只保留标题，删去患者编号、模型与结局说明行；v8：标题去掉“(research use only)”
  hdr<-patchwork::wrap_elements(full=paind_text_grob(character(0),heading="Individual prediction report",
    size=9.5,heading_size=15,family=o$font))
  tb<-data.frame(xmin=c(0,cuts),xmax=c(cuts,1),Tier=c("Low","Intermediate","High"))
  tb$lab<-paste0(tb$Tier," (",unname(tl[tb$Tier]),")")
  # v7：增加横轴线；纵向下限由-0.60改为-0.66，使阈值标签与轴线之间留出间隙；v8：横轴加刻度
  # v8：标题改为“Predicted probability: 0.963 (…)”，概率值红色。ggplot标题本身设为透明以保留原有位置与高度，
  # 可见标题由同一字体的分段文字叠加在原标题位置（左端对齐面板，基线同ggplot标题）
  ttl<-c("Predicted probability: ",sprintf("%.3f",r$Probability),
    sprintf(" (95%% uncertainty interval %.3f–%.3f)",r$UI95_Lower,r$UI95_Upper))
  g1<-ggplot2::ggplot()+
    ggplot2::geom_rect(data=tb,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=0,ymax=1,fill=Tier),colour="grey70",linewidth=.3)+
    ggplot2::geom_text(data=tb,ggplot2::aes(x=(xmin+xmax)/2,y=1.32,label=lab),size=3.2,family=o$font)+
    ggplot2::geom_vline(xintercept=thr,linetype="22",colour="grey15",linewidth=.5)+
    ggplot2::annotate("text",x=thr,y=-.42,label=sprintf("Threshold %.3f",thr),size=3,family=o$font)+
    ggplot2::annotate("segment",x=r$UI95_Lower,xend=r$UI95_Upper,y=.5,yend=.5,linewidth=1.4,colour="grey20")+
    ggplot2::annotate("segment",x=c(r$UI95_Lower,r$UI95_Upper),xend=c(r$UI95_Lower,r$UI95_Upper),y=.36,yend=.64,
      linewidth=1,colour="grey20")+
    ggplot2::annotate("point",x=r$Probability,y=.5,shape=21,size=5,fill=PAIND_RED,colour="black",stroke=.6)+
    ggplot2::annotation_custom(paind_rich_title(ttl,c("black",PAIND_RED,"black"),size=12,face="bold",family=o$font),
      xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf)+
    ggplot2::scale_fill_manual(values=PAIND_TIER_COL,guide="none")+
    ggplot2::scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.1),expand=c(.01,.01))+
    ggplot2::coord_cartesian(ylim=c(-.66,1.55),clip="off")+
    ggplot2::labs(x="Predicted probability of complete success",y=NULL,title=paste(ttl,collapse=""))+
    ggplot2::theme_minimal(base_family=o$font)+ggplot2::theme(axis.text.y=ggplot2::element_blank(),
      panel.grid=ggplot2::element_blank(),axis.text.x=ggplot2::element_text(size=9.5,colour="black"),
      axis.line.x=ggplot2::element_line(colour="grey20",linewidth=.5),
      axis.ticks.x=ggplot2::element_line(colour="grey20",linewidth=.5),axis.ticks.length.x=grid::unit(2.75,"pt"),
      axis.title.x=ggplot2::element_text(size=10),plot.title=ggplot2::element_text(face="bold",size=12,colour="transparent"),
      plot.background=ggplot2::element_rect(fill="white",colour=NA),plot.margin=ggplot2::margin(4,14,4,10))
  g2<-paind_waterfall(a,o,row,threshold=thr,title="Contributing steroids",subtitle=NULL,compact=TRUE)
  fit<-ctx$ad_fit;x<-unlist(ctx$steroids_pro[match(row,ctx$steroid_rows),PAIND_FEATURES])
  zr<-data.frame(Feature=PAIND_FEATURES,lo=(log(fit$p_lo)-fit$mu)/fit$sd,hi=(log(fit$p_hi)-fit$mu)/fit$sd,
    q1=apply(fit$Z,2,stats::quantile,.25,names=FALSE),q3=apply(fit$Z,2,stats::quantile,.75,names=FALSE),
    z=(log(x)-fit$mu)/fit$sd,Out=x<fit$p_lo|x>fit$p_hi)
  lv<-as.character(paind_waterfall_data(a,i)$steps$Feature);zr$Feature<-factor(zr$Feature,levels=lv);zr$Out<-ifelse(zr$Out%in%TRUE,"Outside","Inside")
  g3<-ggplot2::ggplot(zr,ggplot2::aes(y=Feature))+
    ggplot2::geom_vline(xintercept=0,colour="grey80",linewidth=.3)+
    ggplot2::geom_segment(ggplot2::aes(x=lo,xend=hi,yend=Feature),colour="grey82",linewidth=4.5)+
    ggplot2::geom_segment(ggplot2::aes(x=q1,xend=q3,yend=Feature),colour="grey60",linewidth=4.5)+
    ggplot2::geom_point(ggplot2::aes(x=z,fill=Out),shape=21,size=3.2,colour="black",stroke=.5)+
    ggplot2::scale_fill_manual(values=c(Inside="white",Outside=PAIND_RED),guide="none")+
    ggplot2::scale_y_discrete(labels=unname(PAIND_LABELS[lv]))+
    ggplot2::labs(x="Position in the training distribution (log-standardized concentration)",y=NULL,title="Applicability check",
      subtitle="Light bar: training P1–P99. Dark bar: middle 50%. Red point: outside training P1–P99.")+
    paind_theme(o,base=10)+ggplot2::theme(axis.text.y=ggplot2::element_text(face="bold",size=9.5),
      axis.title.x=ggplot2::element_text(size=9.3),plot.subtitle=ggplot2::element_text(size=8.5),
      plot.title=ggplot2::element_text(size=10.5,face="bold"),plot.margin=ggplot2::margin(6,18,5,8))
  # v7：Summary与末两行加粗说明置于页末，两端对齐；文字块宽度＝页宽−2×9.5点并水平居中（左右留白均为9.5点）
  W<-if(is.null(ctx$report_text_width_pt))8.27*72-19 else ctx$report_text_width_pt
  txt<-paind_justify(paind_report_paras(row,ctx,o),W,o$font)
  h<-max(c(attr(txt,"height_pt"),ctx$report_text_height_pt))
  g_sum<-patchwork::wrap_elements(full=txt)
  hdr/g1/g2/g3/g_sum+patchwork::plot_layout(heights=grid::unit(c(.30,1.20,3.10,2.30,h/72),c("in","null","null","null","in")))&
    ggplot2::theme(plot.background=ggplot2::element_rect(fill="white",colour=NA))
}

# ---- 文字草稿与README ----------------------------------------------------------------------
paind_drafts <- function(R,o) {
  P<-R$instability[R$instability$Cohort=="Prospective",,drop=FALSE];ad<-R$ad[R$ad$Cohort=="Prospective",,drop=FALSE]
  sg<-R$subgroups;st<-R$subgroup_tests;sens<-R$sensitivity;fit<-R$ad_fit;rk<-R$shap_rank;cut<-format(o$cii_cut)
  g<-function(co,s,k)sg[[k]][sg$Cohort==co&sg$Subgroup==s]
  dif<-function(co,s)sprintf("%s (95%% CI %s to %s)",paind_fnum(g(co,s,"Predicted_minus_Observed"),3),
    paind_fnum(g(co,s,"Difference_Lower95"),3),paind_fnum(g(co,s,"Difference_Upper95"),3))
  tst<-function(co,ct){z<-st[st$Cohort==co&st$Contrast==ct,,drop=FALSE]
    sprintf("%s (95%% CI %s to %s; P = %s)",paind_fnum(z$Log_Odds_Difference,2),paind_fnum(z$Lower95,2),paind_fnum(z$Upper95,2),
      formatC(z$P,format="f",digits=3))}
  sv<-function(k,full=FALSE)if(!full&&isTRUE(sens$N_Excluded[k]==0))"unchanged (no patient excluded)" else
    sprintf("%s (n = %d)",paind_fmt(sens$AUROC[k],sens$AUROC_Lower95[k],sens$AUROC_Upper95[k],3),sens$N[k])
  tl<-paind_tier_labels(R$tiers$cuts)
  tp<-R$tier_table[R$tier_table$Cohort=="Prospective",,drop=FALSE];tp<-tp[match(c("Low","Intermediate","High"),tp$Tier),,drop=FALSE]
  tr<-function(k,lab)sprintf("%d of %d %s patients (%.1f%%; 95%% CI %.1f%%–%.1f%%)",tp$Yes[k],tp$N[k],lab,
    100*tp$Observed_Yes_Rate[k],100*tp$Exact_Lower95[k],100*tp$Exact_Upper95[k])
  # 预测准确率（第7部分）
  at<-R$accuracy_tiers;af<-R$accuracy_factors;ac<-R$accuracy_continuous
  arow<-function(co,st)at[at$Cohort==co&at$Stratum==st,,drop=FALSE]
  apct<-function(r)sprintf("%.1f%% (%d/%d; 95%% CI %.1f%%–%.1f%%)",100*r$Accuracy,r$Correct,r$N,100*r$Exact_Lower95,100*r$Exact_Upper95)
  ashort<-function(r)sprintf("%.1f%% (%d/%d)",100*r$Accuracy,r$Correct,r$N)
  frow<-function(fac,j)af[af$Cohort=="Prospective"&af$Factor==fac,,drop=FALSE][j,,drop=FALSE]
  fp<-function(p)if(length(p)!=1L||is.na(p))"not tested" else if(p<.001)"P < 0.001" else sprintf("P = %.3f",p)
  fpair<-function(fac,l1,l2){a<-frow(fac,1);b<-frow(fac,2)
    sprintf("%.1f%% %s and %.1f%% %s (%s)",100*a$Accuracy,l1,100*b$Accuracy,l2,fp(a$P_Factor))}
  crow<-function(v,lab){z<-ac[ac$Cohort=="Prospective"&ac$Variable==v,,drop=FALSE]
    sprintf("%s %s in correctly versus %s in misclassified patients (%s)",lab,z$Correct_Median_IQR,z$Misclassified_Median_IQR,
      fp(z$P_Wilcoxon))}
  ap<-arow("Prospective","Overall");al<-arow("Prospective","Low");ai<-arow("Prospective","Intermediate");ah<-arow("Prospective","High")
  agec<-format(o$age_cut);avsc<-format(o$avs_cut)
  single_class<-R$tiers$cuts[1]<=R$thr&&R$thr<=R$tiers$cuts[2]
  acc_methods<-paste("Prediction accuracy was defined as the proportion of patients correctly classified at the locked threshold and was",
    "calculated overall and within the low, intermediate and high probability strata, with Clopper–Pearson exact 95% CIs.",
    if(single_class)paste("Because every low-stratum patient was classified as unlikely and every high-stratum patient as likely to",
      "achieve complete success, stratum accuracy equals the observed proportion without and with complete success, respectively.") else "",
    "Factors potentially associated with misclassification (probability stratum, observed outcome, CII above the cut-off, an",
    "uncertainty interval crossing the threshold, applicability flags, gender, age, KCNJ5 status and AVS LI) were examined with",
    "Fisher's exact test (Fisher–Freeman–Halton test for the three strata); continuous variables were compared between correctly",
    "and incorrectly classified patients with the Wilcoxon rank-sum test and univariable logistic regression. These analyses were",
    "exploratory; because few patients were misclassified, no multivariable model was fitted and P values were not adjusted for",
    "multiple testing.")
  acc_results<-c(
    sprintf(paste("In the prospective cohort, %d of %d patients were correctly classified at the locked threshold (accuracy %s).",
      "Accuracy was %s in the low-probability stratum, %s in the intermediate stratum and %s in the high-probability stratum (%s)."),
      ap$Correct,ap$N,sprintf("%.1f%%; 95%% CI %.1f%%–%.1f%%",100*ap$Accuracy,100*ap$Exact_Lower95,100*ap$Exact_Upper95),
      apct(al),apct(ai),apct(ah),fp(frow("Risk stratum",1)$P_Factor)),
    sprintf(paste("Of the %d misclassified patients, %d were false positives and %d false negatives; accuracy was %s among patients",
      "with complete success (sensitivity) and %s among those without (specificity) (%s)."),
      ap$Misclassified,ap$FP,ap$FN,apct(frow("Observed outcome",1)),apct(frow("Observed outcome",2)),
      fp(frow("Observed outcome",1)$P_Factor)),
    sprintf(paste("A CII above %s was present in %d of %d misclassified patients in the low stratum, %d of %d in the intermediate",
      "stratum and %d of %d in the high stratum."),cut,al$Misclassified_CII_Above_Cut,al$Misclassified,
      ai$Misclassified_CII_Above_Cut,ai$Misclassified,ah$Misclassified_CII_Above_Cut,ah$Misclassified),
    paste0("Accuracy was ",paste(c(
      fpair("Classification instability",paste0("with CII ≤ ",cut),paste0("with CII > ",cut)),
      fpair("95% uncertainty interval","when the uncertainty interval lay on one side of the threshold","when it crossed the threshold"),
      fpair("Applicability domain","within the applicability domain","in borderline or outside patients"),
      fpair("Gender","in women","in men"),
      fpair("Age",paste0("in patients aged ≤",agec," years"),paste0("in those aged >",agec," years")),
      fpair("KCNJ5","in KCNJ5-mutant patients","in wild-type patients")),collapse="; "),"; and ",
      fpair("AVS LI",paste0("with AVS LI ≤",avsc),paste0("with AVS LI >",avsc)),"."),
    paste0(paste(c(crow("Distance from threshold, |p - threshold|","Median [IQR] distance from the threshold was"),
      crow("Classification instability index","the CII was"),crow("Age (years)","age was")),collapse="; "),"."),
    sprintf(paste("By stratum (low, intermediate, high), accuracy was %s, %s and %s in the training cohort (out-of-fold predictions)",
      "and %s, %s and %s in the validation cohort."),ashort(arow("Training","Low")),ashort(arow("Training","Intermediate")),
      ashort(arow("Training","High")),ashort(arow("Validation","Low")),ashort(arow("Validation","Intermediate")),
      ashort(arow("Validation","High"))))
  c("METHODS (draft)","",
    sprintf(paste("Individual prediction instability was assessed following Riley and Collins. We drew %d bootstrap samples of the 196",
      "training patients and used each as the TabPFN context, with the same pretrained weights, seven steroids and hyperparameters;",
      "preprocessing was refitted in each sample and nothing was tuned. Each bootstrap model predicted the prospective patients; the",
      "frozen model was not changed. For each patient we report the 2.5th–97.5th percentiles of the bootstrap predictions (95%%",
      "uncertainty interval), the mean absolute difference between bootstrap and frozen-model predictions (MAPE), and the classification",
      "instability index (CII), the proportion of bootstrap models whose classification at the locked threshold (%.3f) differed from",
      "that of the frozen model. A CII above %s was taken to indicate an unstable classification."),R$B,R$thr,cut),"",
    sprintf(paste("Observed complete-success rates in the low (%s), intermediate (%s) and high (%s) probability strata are reported",
      "with Clopper–Pearson exact 95%% CIs."),tl[["Low"]],tl[["Intermediate"]],tl[["High"]]),"",
    gsub("  +"," ",acc_methods),"",
    paste("In each classification category (true positive, true negative, false positive, false negative), the patient whose prediction",
      "lay farthest from the threshold was explained with SHAP values (exact Kernel SHAP over all 128 coalitions of the seven steroids;",
      "100 training patients as background)."),"",
    paste("False positives were compared with true negatives, and false negatives with true positives, using Fisher's exact and Wilcoxon",
      "rank-sum tests (exploratory). To examine whether the over-prediction in men and in KCNJ5 wild-type patients seen in the validation",
      "cohort recurred, we compared the mean predicted probability with the observed rate of complete success in each subgroup (bootstrap",
      "95% CI for the difference) and fitted logistic models with the logit of the predicted probability as an offset and subgroup",
      "membership as the only covariate; a negative coefficient means lower observed than predicted odds relative to the other patients."),"",
    sprintf(paste("Subgroups comprised Gender (male/female), Age (> %s / <= %s years), AVS LI (> %s / <= %s), KCNJ5 (mutant/wild type),",
      "and the original combined subgroups. Missing age or AVS values were excluded only from the corresponding subgroup analysis.",
      "The figure reports observed rates with exact 95%% CIs, mean frozen probabilities, and false positives among patients without complete success."),
      format(o$age_cut),format(o$age_cut),format(o$avs_cut),format(o$avs_cut)),"",
    paste("Applicability was assessed on log-transformed steroids standardized to the training mean and SD. For each patient we recorded",
      "whether any steroid lay outside the training 1st–99th percentiles, the squared Mahalanobis distance to the training centroid and the",
      "Euclidean distance to the nearest training patient. Distances were compared with their leave-one-out distribution among training",
      "patients: above the 95th percentile was classed as borderline and above the 99th percentile as outside the training data.",
      "Performance was recalculated after excluding flagged patients."),"",
    "RESULTS (draft; numbers filled in by the script)","",
    sprintf(paste("Across the %d prospective patients, the median width of the 95%% uncertainty interval was %.2f and the mean MAPE %.3f.",
      "The interval crossed the threshold in %d patients. %d patients had a CII above %s, including %d of the %d misclassified patients."),
      P$N,P$Median_UI95_Width,P$Mean_MAPE,P$N_UI_Crosses_Threshold,P$N_CII_Above_Cut,cut,P$N_CII_Above_Cut_Misclassified,P$N_Misclassified),"",
    paste0("In the prospective cohort, complete success occurred in ",tr(1,"low-probability"),", ",tr(2,"intermediate-probability"),
      " and ",tr(3,"high-probability"),"."),"",
    paste(acc_results,collapse=" "),"",
    paste(sprintf("%s had the largest mean absolute SHAP value (%.3f), followed by %s (%.3f) and %s (%.3f).",
      names(rk)[1],rk[[1]],names(rk)[2],rk[[2]],names(rk)[3],rk[[3]]),paste(R$case_text,collapse=" ")),"",
    sprintf(paste("In the validation cohort, the mean predicted probability exceeded the observed rate of complete success by %s in men and %s",
      "in KCNJ5 wild-type patients. In the prospective cohort the differences were %s and %s. Subgroup coefficients in the offset models",
      "were %s for men and %s for KCNJ5 wild type (validation: %s and %s). Among prospective patients without complete success, false",
      "positives occurred in %d of %d men and %d of %d women, and in %d of %d KCNJ5 wild-type and %d of %d KCNJ5-mutant patients."),
      dif("Validation","Male"),dif("Validation","KCNJ5 wild type"),dif("Prospective","Male"),dif("Prospective","KCNJ5 wild type"),
      tst("Prospective","Male vs female"),tst("Prospective","KCNJ5 wild type vs mutant"),
      tst("Validation","Male vs female"),tst("Validation","KCNJ5 wild type vs mutant"),
      g("Prospective","Male","FP"),g("Prospective","Male","Non_Success"),g("Prospective","Female","FP"),g("Prospective","Female","Non_Success"),
      g("Prospective","KCNJ5 wild type","FP"),g("Prospective","KCNJ5 wild type","Non_Success"),
      g("Prospective","KCNJ5 mutant","FP"),g("Prospective","KCNJ5 mutant","Non_Success")),"",
    sprintf(paste("%d prospective patients (%.0f%%) had at least one steroid outside the training 1st–99th percentiles (%.0f%% of training",
      "patients by leave-one-out). %d exceeded the 95th percentile of the training distance distribution%s and %d the 99th percentile.",
      "The AUROC was %s in all patients; excluding patients above the 95th percentile, %s; excluding patients with any steroid outside",
      "the training range, %s; excluding all flagged patients, %s."),
      sum(ad$Range_Flag),100*mean(ad$Range_Flag),100*fit$range_rate_loo,sum(ad$Distance_Flag_P95),
      if(any(ad$Distance_Flag_P95))paste0(" (patients ",paste(ad$CohortRow[ad$Distance_Flag_P95],collapse=", "),")") else "",
      sum(ad$Distance_Flag_P99),sv(1,TRUE),sv(3),sv(4),sv(5)),"",
    "(Tests are exploratory; the prospective cohort is small.)","",
    "[FIGURE 3 METHODS]",
    sprintf(paste("Figure 3 uses the original frozen probabilities and ordinary within-subgroup patient resampling",
      "(%d replicates; seed %d), retaining the reference order Overall, Gender, Age, AVS, KCNJ5.",
      "The O/E and Brier routines use separate reproducible RNG scopes to follow the supplied validation script",
      "even when single-outcome subgroups cause O/E bootstrap resampling to be skipped.",
      "O/E and 1-Brier intervals are percentile 95%% CIs; AUROC intervals use pROC DeLong with fixed direction.",
      "Figure 3 bootstrapping does not refit TabPFN and is distinct from the training-bootstrap prediction intervals."),
      o$fig3_B,o$fig3_seed),"",
    "[FIGURE 3 LEGEND]",paind_fig3_legend(R,o),"",
    "[FIGURE 3 NUMERIC SUMMARY; all computed rows, including display-filtered rows]",
    sprintf("%s | %s | n=%d, O=%d, E=%.2f; O/E %s; AUROC %s; 1-Brier %s.",
      R$fig3$Cohort,R$fig3$Group,R$fig3$N,R$fig3$O,R$fig3$E,
      paind_fmt(R$fig3$OE,R$fig3$OE_Lower,R$fig3$OE_Upper,2),
      paind_fmt(R$fig3$AUROC,R$fig3$AUROC_Lower,R$fig3$AUROC_Upper,2),
      paind_fmt(R$fig3$OMB,R$fig3$OMB_Lower,R$fig3$OMB_Upper,2)),"",
    "O/E < 1 indicates average over-prediction. A CI containing 1 does not establish adequate calibration.",
    "Subgroup or cohort differences require direct comparisons; subgroup-specific CIs alone do not test those differences.",
    "Use one prespecified overall-analysis CI procedure in the manuscript; do not select a different CI by figure.")
}

paind_readme <- function(R,o,out) {
  P<-R$instability[R$instability$Cohort=="Prospective",,drop=FALSE];ad<-R$ad[R$ad$Cohort=="Prospective",,drop=FALSE]
  un<-R$pro[R$pro$CII>o$cii_cut,,drop=FALSE];un<-un[order(-un$CII),,drop=FALSE]
  sg<-R$subgroups;st<-R$subgroup_tests;sens<-R$sensitivity;fit<-R$ad_fit
  g<-function(co,s,k)sg[[k]][sg$Cohort==co&sg$Subgroup==s]
  line_sg<-function(s)sprintf("  %s：验证 预测%.3f vs 实际%.3f（差%+.3f）；前瞻 预测%.3f vs 实际%.3f（差%+.3f，95%%CI %+.3f至%+.3f）；前瞻假阳性%d/%d",
    s,g("Validation",s,"Mean_Predicted"),g("Validation",s,"Observed_Rate"),g("Validation",s,"Predicted_minus_Observed"),
    g("Prospective",s,"Mean_Predicted"),g("Prospective",s,"Observed_Rate"),g("Prospective",s,"Predicted_minus_Observed"),
    g("Prospective",s,"Difference_Lower95"),g("Prospective",s,"Difference_Upper95"),g("Prospective",s,"FP"),g("Prospective",s,"Non_Success"))
  line_st<-function(ct){z<-st[st$Contrast==ct,,drop=FALSE];v<-z[z$Cohort=="Validation",,drop=FALSE];p<-z[z$Cohort=="Prospective",,drop=FALSE]
    sprintf("  %s：验证 %+.2f（%+.2f至%+.2f，P=%.3f）；前瞻 %+.2f（%+.2f至%+.2f，P=%.3f）",ct,v$Log_Odds_Difference,v$Lower95,v$Upper95,v$P,
      p$Log_Odds_Difference,p$Lower95,p$Upper95,p$P)}
  cm<-R$comparisons[R$comparisons$Cohort=="Prospective",,drop=FALSE]
  cm_lines<-sprintf("  %s｜%s：%s vs %s（%s）",cm$Comparison,cm$Variable,cm$Summary_A,cm$Summary_B,
    ifelse(is.na(cm$P),ifelse(nzchar(cm$Test),cm$Test,"—"),paste0("P=",formatC(cm$P,format="f",digits=3))))
  fl<-ad$AD_Status!="Within"
  at<-R$accuracy_tiers;af<-R$accuracy_factors[R$accuracy_factors$Cohort=="Prospective",,drop=FALSE]
  ac<-R$accuracy_continuous[R$accuracy_continuous$Cohort=="Prospective"&R$accuracy_continuous$N>0,,drop=FALSE]
  pfmt<-function(p)ifelse(is.na(p),"未检验",ifelse(p<.001,"P<0.001",paste0("P=",formatC(p,format="f",digits=3))))
  nmis<-at$Misclassified[at$Cohort=="Prospective"&at$Stratum=="Overall"]
  c("PA研究：前瞻性58例冻结TabPFN V2的个体患者层面分析（模块四）",
    paste0("脚本版本：",PAIND_VERSION,"；生成时间：",format(Sys.time(),"%Y-%m-%d %H:%M:%S")),
    paind_outcome_audit_lines(R),"",
    paste0("输出文件夹：",out),paste0("bootstrap再预测结果：",R$boot_file,"（B=",R$B,"）"),paste0("SHAP结果：",R$shap_file),
    paste0("原始数据：",paste(R$clinical_files,collapse="；")),paste0("锁定阈值：",format(R$thr,digits=10),
      "；三层切点：",paste(R$tiers$cuts,collapse=" / "),"（",R$tiers$source,"）"),"",
    "【三层完全成功率（Clopper-Pearson精确95% CI；12表）】",
    sprintf("  %s %s（%s）：%d/%d = %.1f%%（95%% CI %.1f%%–%.1f%%）",R$tier_table$Cohort,R$tier_table$Tier,
      R$tier_table$Probability_Range,R$tier_table$Yes,R$tier_table$N,100*R$tier_table$Observed_Yes_Rate,
      100*R$tier_table$Exact_Lower95,100*R$tier_table$Exact_Upper95),"",
    paste0("【1 个体预测不稳定性】B=",R$B,"；95% UI中位宽度",sprintf("%.3f",P$Median_UI95_Width),"；平均MAPE ",sprintf("%.3f",P$Mean_MAPE),
      "；UI跨越阈值",P$N_UI_Crosses_Threshold,"例；CII>",format(o$cii_cut),"共",P$N_CII_Above_Cut,"例（判对",P$N_CII_Above_Cut_Correct,
      "例、判错",P$N_CII_Above_Cut_Misclassified,"例；全部误判",P$N_Misclassified,"例）。这些患者的预测不宜单独用于术前谈话："),
    if(nrow(un))paste0("  ",paste(sprintf("第%d例（%s，p̂=%.3f，CII=%.2f）",un$CohortRow,un$Category,un$Probability,un$CII),collapse="；")) else "  无",
    "","【2 SHAP个例】",paste0("  ",R$case_text),
    paste0("  平均|SHAP|：",paste(sprintf("%s %.3f",names(R$shap_rank),R$shap_rank),collapse="，")),"",
    "【3 误判分析】（探索性；FN例数很少，只作描述。06表含验证集）",cm_lines,"",
    "  Overall、Gender、Age、AVS、KCNJ5和组合亚组（平均预测概率−实际完全成功率）：",
    vapply(unique(sg$Subgroup),line_sg,character(1)),
    "  校准截距差（offset模型中的亚组系数；<0＝该亚组相对被高估）：",
    line_st("Male vs female"),line_st("KCNJ5 wild type vs mutant"),line_st("Male and KCNJ5 wild type vs others"),
    paste0("  ",R$clinical_notes),"",
    "【3b Fig3：O/E、AUROC、1-Brier组合图；08b表】",
    paste0("  显示队列：",paste(o$fig3_cohorts,collapse=" / "),"；显示分层：",
      paste(c("Overall",o$fig3_families),collapse=" / ")),
    paste0("  O/E与1-Brier：各亚组普通患者bootstrap ",o$fig3_B,"次，种子",o$fig3_seed,
      "；AUROC为pROC DeLong 95% CI；与训练bootstrap预测不确定区间不同。"),
    "  图例与共享横轴标题使用明确的物理列位置，不依赖patchwork内部元素名。",
    "  v6：字体、字号、线宽与列间距取Figure05_Combined_OE_AUROC_OneMinusBrier的实测值；KCNJ5斜体（分层标题粗斜体）；列标题紧靠表格。",
    "  所有9组均按固定参考顺序计算；显示筛选不改变抽样结果。缺失分层变量者仅从相应分层排除。",
    "  O/E<1表示平均高估；区间包含1不等于证明校准良好；组间差异需直接比较。",
    "  与调整9的原始数值精确一致还依赖相同数据、患者顺序及R随机数设置。总体CI在正文应采用统一预先指定方法。","",
    paste0("【4 适用域】训练集留一法距离界值：Mahalanobis D² P95=",sprintf("%.1f",fit$d2_thr[1]),"、P99=",sprintf("%.1f",fit$d2_thr[2]),
      "（χ²₇ 0.99分位数",sprintf("%.1f",fit$chi2_99),"，仅供参考）；最近邻距离 P95=",sprintf("%.2f",fit$nn_thr[1]),
      "、P99=",sprintf("%.2f",fit$nn_thr[2]),"。"),
    sprintf("  前瞻：≥1个类固醇超出训练P1–P99 %d例（%.0f%%；训练患者按同一规则留一法为%.0f%%）；距离超过P95 %d例、超过P99 %d例；D²>χ²₇(0.99) %d例。",
      sum(ad$Range_Flag),100*mean(ad$Range_Flag),100*fit$range_rate_loo,sum(ad$Distance_Flag_P95),sum(ad$Distance_Flag_P99),
      sum(ad$Mahalanobis_Above_Chi2_099)),
    sprintf("  状态：Within %d、Borderline %d、Outside %d。",sum(ad$AD_Status=="Within"),sum(ad$AD_Status=="Borderline"),sum(ad$AD_Status=="Outside")),
    if(any(fl))paste0("  标记者：",paste(sprintf("第%d例（%s%s）",ad$CohortRow[fl],ad$AD_Status[fl],
      ifelse(nzchar(ad$Steroids_Outside_P1_P99[fl]),paste0("；",ad$Steroids_Outside_P1_P99[fl]),"；距离")),collapse="；")) else "  无标记者",
    "  敏感性分析（11表）：",
    paste0("  ",vapply(seq_len(nrow(sens)),function(k)sprintf("%s：n=%d，AUROC %s，Brier %.3f，排除：%s",sens$Analysis[k],sens$N[k],
      paind_fmt(sens$AUROC[k],sens$AUROC_Lower95[k],sens$AUROC_Upper95[k],3),sens$Brier[k],sens$Excluded_Patients[k]),character(1))),"",
    paste0("【5 总览图】figures/Fig5_Individual_Overview_Prospective58：同图A；橙色区间＝CII>",format(o$cii_cut),
      "；菱形＝类固醇谱不典型（Borderline或Outside）；TP/TN/FP/FN为SHAP个例。"),
    paste0("【6 个体报告】figures/Report_Patient*.pdf：第",paste(o$report_patients,collapse="、"),
      "例（A4一页：预测概率条、箭头瀑布图、完整宽度适用性图；Summary与末两行加粗说明置于页末，两端对齐，左右留白相等）。"),"",
    "【7 预测准确率】锁定阈值下判对的比例；Clopper-Pearson精确95% CI（14表；训练为OOF预测）",
    sprintf("  %s %s（%s）：%d/%d = %.1f%%（95%% CI %.1f%%–%.1f%%）；TP %d、FN %d、FP %d、TN %d",at$Cohort,at$Stratum,
      at$Probability_Range,at$Correct,at$N,100*at$Accuracy,100*at$Exact_Lower95,100*at$Exact_Upper95,at$TP,at$FN,at$FP,at$TN),
    "  前瞻队列：影响准确率的因素（探索性；15表分类因素、16表连续因素，两表另含验证队列对照）",
    sprintf("  %s｜%s：%d/%d = %.1f%%（%.1f%%–%.1f%%）；FP %d、FN %d；%s",af$Factor,af$Level,af$Correct,af$N,100*af$Accuracy,
      100*af$Exact_Lower95,100*af$Exact_Upper95,af$FP,af$FN,pfmt(af$P_Factor)),
    sprintf("  %s：判对 %s vs 判错 %s；Wilcoxon %s%s",ac$Variable,ac$Correct_Median_IQR,ac$Misclassified_Median_IQR,
      pfmt(ac$P_Wilcoxon),ifelse(is.na(ac$OR_Misclassification_per_Unit),"",sprintf("；误判OR（每%s）%.2f（%.2f–%.2f）",
        ac$OR_Unit,ac$OR_Misclassification_per_Unit,ac$OR_Lower95,ac$OR_Upper95))),
    sprintf("  前瞻误判%d例，未拟合多变量模型；各因素检验未作多重比较校正，仅作描述。",nmis),"",
    "【输出】",
    "  00_Outcome_Label_Audit.csv：58例在主分析、bootstrap、SHAP缓存中的标签与最新CSV标签对照",
    "  00b_Outcome_Label_Changes.csv：与任一缓存标签不同的患者；01表的Actual及其余结局相关结果均使用最新CSV",
    "  01_Individual_Predictions_UI_MAPE_CII_AD.csv：58例逐例结果（区间、MAPE、CII、风险层、分类、临床特征、适用域）",
    "  02_Instability_Summary.csv（验证与前瞻）；03_Unstable_Patients_CII.csv",
    "  04_SHAP_Cases.csv；05_SHAP_Mean_by_Category.csv",
    "  06_Misclassification_Characteristics.csv；07_Misclassified_Patients.csv",
    "  08_Subgroup_Overprediction_Sex_KCNJ5.csv：保留平均预测−实际及组合亚组；09表为探索性校准截距对比",
    "  08b_Subgroup_OE_AUROC_Brier_Fig3.csv：验证与前瞻全部9组的N/O/E、O/E、AUROC、1-Brier及95% CI、种子及抽样顺序",
    "  13_Subgroup_Data_Availability.csv：各分层可用和缺失人数；Age/AVS缺失者仅从对应亚组排除",
    "  10_Applicability_Domain_Per_Patient.csv（验证与前瞻）；10b_Applicability_Training_Reference.csv",
    "  10c_Applicability_Outside_Point_Patient_IDs.csv：图4B红点对应的原始前瞻患者编号、激素及浓度；11表为敏感性分析",
    "  12_Tier_Observed_Rates_95CI.csv：训练、验证、前瞻三层完全成功率及Clopper-Pearson 95% CI",
    "  14_Prediction_Accuracy_Overall_by_Tier.csv：训练OOF、验证、前瞻的总体及低/中/高三层预测准确率（95% CI）与TP/FN/FP/TN",
    "  15_Prediction_Accuracy_by_Patient_Factor.csv：各分类因素水平的准确率、误判比值比（Fisher条件MLE）与P值（前瞻、验证）",
    "  16_Prediction_Accuracy_Continuous_Factors.csv：连续因素在判对/判错者中的中位数[IQR]、Wilcoxon P、单变量logistic误判OR",
    "  figures/：Fig1不稳定性、Fig2 SHAP个例、Fig2b平均SHAP、Fig3_Subgroup_OE_AUROC_Brier组合图、Fig4适用域、Fig5总览、Report个体报告",
    "  figures/Fig4_Applicability_Domain_NoPatientNumbers：Fig4不标注患者编号的版本（图注相应删去编号说明；方框边长为标注版的3/4）",
    "  Run_Input_Audit.txt、Run_SessionInfo.txt：本次运行的输入文件、冻结阈值、报告病例及R环境（运行入口生成）",
    "  Methods_Results_Draft.txt；Prospective58_Individual_Level_Results.rds","",
    "【说明】",
    "  bootstrap再预测由前瞻专图C脚本完成（需Python/TabPFN），本脚本只读取，结果与图A、图注一致。",
    paste0("  图1A只画前",min(o$scatter_B,R$B),"个bootstrap模型以免过密",
      if(min(o$scatter_B,R$B)==200L&&R$B>200L)"（与200次那份结果相同）" else "","；区间、MAPE、CII均用全部",R$B,"个。"),
    "  CII界值和适用域界值是描述性的，未经验证；分组检验为探索性分析。")
}

# ---- 主流程 ------------------------------------------------------------------------------
paind_run <- function() {
  t0<-Sys.time();o<-paind_options();paind_packages(o)
  M<-paind_load_main(o);b<-paind_load_boot(paind_find_boot(o),M);thr<-b$threshold
  if(!is.na(o$B_prefer)&&b$B!=o$B_prefer)
    stop("所选bootstrap文件实际B=",b$B,"，但pa.ind.B_prefer=",o$B_prefer,"。请核对文件，或显式设置所需次数。",call.=FALSE)
  # 先完成标签、编号和7个输入的核查，再创建输出目录和计算结局相关汇总。
  latest<-paind_apply_latest_outcomes(o,M,b);b<-latest$b;o$pro_csv<-latest$file
  a<-paind_load_shap(o,b$prospective);cl<-paind_load_clinical(o,M,b,a)
  audit<-latest$audit
  audit$Actual_SHAP_Cache<-a$y_cached[match(audit$CohortRow,a$cohort_rows)]
  audit$Outcome_Updated<-audit$Outcome_Updated|audit$Actual_SHAP_Cache!=audit$Actual_Latest_CSV
  b$prospective$Actual_SHAP_Cache<-audit$Actual_SHAP_Cache
  b$prospective$Outcome_Updated<-audit$Outcome_Updated
  message("最新结局已核对：Result=1 ",sum(b$prospective$Actual==1L),"例，Result=0 ",sum(b$prospective$Actual==0L),
    "例；缓存标签更新 ",sum(audit$Outcome_Updated),"例。")
  out<-paind_new_dir(o$output_parent);message("本次结果写入：",out)
  # 第1部分
  pro<-paind_individual(b$prospective,b$boot_prospective,thr,o$cii_cut)
  val<-paind_individual(b$validation,b$boot_validation,thr,o$cii_cut)
  tiers<-paind_tier_cuts(b$training,thr,o)
  pro$Tier<-paind_tier_of(pro$Probability,tiers$cuts);val$Tier<-paind_tier_of(val$Probability,tiers$cuts)
  tt<-rbind(paind_tier_table(b$training,"Training",tiers$cuts),paind_tier_table(b$validation,"Validation",tiers$cuts),
    paind_tier_table(b$prospective,"Prospective",tiers$cuts))
  inst<-rbind(paind_instability_summary(val,"Validation",b$B,o$cii_cut),paind_instability_summary(pro,"Prospective",b$B,o$cii_cut))
  # 第2部分
  cases<-paind_select_cases(pro,thr,o)
  cs<-paind_case_shap(cases,a);ctext<-paind_case_text(cs,cases);scat<-paind_shap_by_category(pro,a)
  rk<-sort(stats::setNames(colMeans(abs(a$S)),unname(a$labels[a$features])),decreasing=TRUE)
  # 临床特征
  mrg<-function(x,y){z<-merge(x,y,by="CohortRow",all.x=TRUE,sort=FALSE);z<-z[order(z$CohortRow),,drop=FALSE];rownames(z)<-NULL;z}
  pro<-mrg(pro,cl$pro);val<-mrg(val,cl$val)
  # 第4部分（先算，误判表要用）
  fit<-paind_ad_fit(cl$steroids$Training)
  adp<-paind_ad_eval(fit,cl$steroids$Prospective,b$prospective$CohortRow,"Prospective")
  adv<-paind_ad_eval(fit,cl$steroids$Validation,b$validation$CohortRow,"Validation")
  pro<-mrg(pro,adp[,names(adp)!="Cohort",drop=FALSE]);val<-mrg(val,adv[,names(adv)!="Cohort",drop=FALSE])
  ad<-rbind(adv,adp);sens<-paind_sensitivity(pro,thr)
  # 第7部分：预测准确率（训练OOF、验证、前瞻的总体与三层）及影响因素（前瞻与验证）
  acc_t<-rbind(paind_accuracy_tiers(b$training,"Training",thr,tiers$cuts,o$cii_cut),
    paind_accuracy_tiers(val,"Validation",thr,tiers$cuts,o$cii_cut),
    paind_accuracy_tiers(pro,"Prospective",thr,tiers$cuts,o$cii_cut))
  acc_f<-rbind(paind_accuracy_factors(pro,"Prospective",thr,tiers$cuts,o),paind_accuracy_factors(val,"Validation",thr,tiers$cuts,o))
  acc_c<-rbind(paind_accuracy_continuous(pro,"Prospective",thr),paind_accuracy_continuous(val,"Validation",thr))
  # 第3部分
  cmp<-rbind(paind_compare(pro,"Prospective",pro$Category=="FP",pro$Category=="TN","FP","TN"),
    paind_compare(pro,"Prospective",pro$Category=="FN",pro$Category=="TP","FN","TP"),
    paind_compare(val,"Validation",val$Category=="FP",val$Category=="TN","FP","TN"),
    paind_compare(val,"Validation",val$Category=="FN",val$Category=="TP","FN","TP"))
  mis<-pro[pro$Category%in%c("FP","FN"),c("CohortRow","SourceRow","Category","Actual","Probability","UI95_Lower","UI95_Upper",
    "CII","Tier","Male","Age","KCNJ5_WT","AVS_LI","Nodule_mm","HTN_months","N_drugs","AD_Status","Steroids_Outside_P1_P99"),drop=FALSE]
  mis<-mis[order(mis$Category,-abs(mis$Probability-thr)),,drop=FALSE]
  message("亚组高估分析（",o$B_sub,"次bootstrap）……")
  sg<-rbind(paind_subgroups(val,"Validation",thr,o$B_sub,o$seed,o$age_cut,o$avs_cut),
    paind_subgroups(pro,"Prospective",thr,o$B_sub,o$seed+100L,o$age_cut,o$avs_cut))
  st<-rbind(paind_subgroup_tests(val,"Validation",o$age_cut,o$avs_cut),
    paind_subgroup_tests(pro,"Prospective",o$age_cut,o$avs_cut))
  message("Fig3 O/E与性能汇总（",o$fig3_B,"次患者bootstrap；固定参考顺序）……")
  f3<-rbind(paind_fig3_metrics(val,"Validation",o),paind_fig3_metrics(pro,"Prospective",o))
  R<-list(version=PAIND_VERSION,thr=thr,B=b$B,boot_file=b$file,shap_file=a$file,clinical_files=cl$files,
    outcome_source=latest$file,outcome_audit=audit,outcome_changes=audit[audit$Outcome_Updated,,drop=FALSE],
    clinical_notes=cl$notes,pro=pro,val=val,tiers=tiers,tier_table=tt,instability=inst,cases=cases,case_shap=cs,
    case_text=ctext,shap_category=scat,shap_rank=rk,comparisons=cmp,misclassified=mis,subgroups=sg,subgroup_tests=st,
    fig3=f3,ad_fit=fit,ad=ad,sensitivity=sens,accuracy_tiers=acc_t,accuracy_factors=acc_f,accuracy_continuous=acc_c,options=o)
  # 图
  message("作图……")
  paind_save(paind_plot_instability(pro,b$boot_prospective,b$prospective$CohortRow,thr,o),
    "Fig1_Prediction_Instability_Prospective58",out,13,4.9,o$dpi)
  paind_save(paind_plot_cases(cases,pro,a,thr,o),"Fig2_SHAP_Cases_TP_TN_FP_FN",out,11,9.8,o$dpi)
  paind_save(paind_plot_shap_category(scat,o),"Fig2b_Mean_SHAP_by_Classification",out,7.6,5.6,o$dpi)
  fg3<-paind_plot_fig3(f3,o)
  paind_save(fg3$plot,"Fig3_Subgroup_OE_AUROC_Brier",out,fg3$width,fg3$height,o$dpi)
  ad_plot<-paind_plot_ad(fit,ad,cl$steroids$Prospective,o,b$prospective$CohortRow)
  fz<-attr(ad_plot,"paind_size")
  paind_save(ad_plot,"Fig4_Applicability_Domain",out,fz[1],fz[2],o$dpi)
  # v7：另存不标注患者编号的版本；v8：其方框边长为标注版的3/4
  ad_plot0<-paind_plot_ad(fit,ad,cl$steroids$Prospective,o,b$prospective$CohortRow,labels=FALSE,side=4.8*3/4)
  fz0<-attr(ad_plot0,"paind_size")
  paind_save(ad_plot0,"Fig4_Applicability_Domain_NoPatientNumbers",out,fz0[1],fz0[2],o$dpi)
  paind_csv(attr(ad_plot,"paind_ad_outliers"),file.path(out,"10c_Applicability_Outside_Point_Patient_IDs.csv"))
  ov<-paind_plot_overview(pro,tiers,tt[tt$Cohort=="Prospective",,drop=FALSE],thr,b$B,cases,o)
  paind_save(ov,"Fig5_Individual_Overview_Prospective58",out,8.6,6,o$dpi)
  ctx<-list(pro=pro,shap=a,thr=thr,B=b$B,tiers=tiers,tier_table=tt,ad_fit=fit,steroids_pro=cl$steroids$Prospective,
    steroid_rows=b$prospective$CohortRow,report_text_width_pt=8.27*72-19)
  # v7：各报告页末文字块取同一高度（所有报告患者中的最大值），各页图形大小一致
  ctx$report_text_height_pt<-max(vapply(o$report_patients,function(row)
    attr(paind_justify(paind_report_paras(row,ctx,o),ctx$report_text_width_pt,o$font),"height_pt"),numeric(1)))
  for(row in o$report_patients)paind_save(paind_report(row,ctx,o),sprintf("Report_Patient%02d",row),out,8.27,11.69,o$dpi)
  # 表与文字
  keep<-c("CohortRow","SourceRow","Actual","Actual_Bootstrap_Cache","Actual_Main_Cache","Actual_SHAP_Cache","Outcome_Updated",
    "Probability","Tier","Predicted","Category","Bootstrap_Median","UI95_Lower",
    "UI95_Upper","UI95_Width","UI_Crosses_Threshold","MAPE","CII","Classification_Unstable","Male","Age","KCNJ5_WT","AVS_LI",
    "Nodule_mm","HTN_months","N_drugs","Mahalanobis_D2","Mahalanobis_Percentile","Mahalanobis_Above_Chi2_099","NN_Distance",
    "NN_Percentile","N_Steroids_Outside_P1_P99","Steroids_Outside_P1_P99","Range_Flag","Distance_Flag_P95","Distance_Flag_P99","AD_Status")
  paind_csv(audit,file.path(out,"00_Outcome_Label_Audit.csv"))
  paind_csv(R$outcome_changes,file.path(out,"00b_Outcome_Label_Changes.csv"))
  paind_csv(pro[,keep],file.path(out,"01_Individual_Predictions_UI_MAPE_CII_AD.csv"))
  paind_csv(inst,file.path(out,"02_Instability_Summary.csv"))
  un<-pro[pro$CII>o$cii_cut,c("CohortRow","Category","Probability","UI95_Lower","UI95_Upper","CII","Tier","AD_Status"),drop=FALSE]
  paind_csv(un[order(-un$CII),,drop=FALSE],file.path(out,"03_Unstable_Patients_CII.csv"))
  paind_csv(cs,file.path(out,"04_SHAP_Cases.csv"));paind_csv(scat,file.path(out,"05_SHAP_Mean_by_Category.csv"))
  paind_csv(cmp,file.path(out,"06_Misclassification_Characteristics.csv"))
  paind_csv(mis,file.path(out,"07_Misclassified_Patients.csv"))
  paind_csv(sg,file.path(out,"08_Subgroup_Overprediction_Sex_KCNJ5.csv"))
  paind_csv(f3,file.path(out,"08b_Subgroup_OE_AUROC_Brier_Fig3.csv"))
  paind_csv(st,file.path(out,"09_Subgroup_Calibration_Intercept_Tests.csv"))
  paind_csv(unique(sg[c("Cohort","Modifier","Available_In_Modifier","Missing_In_Modifier")]),
    file.path(out,"13_Subgroup_Data_Availability.csv"))
  paind_csv(ad,file.path(out,"10_Applicability_Domain_Per_Patient.csv"))
  paind_csv(paind_ad_reference(fit),file.path(out,"10b_Applicability_Training_Reference.csv"))
  paind_csv(sens,file.path(out,"11_Sensitivity_Excluding_Flagged.csv"))
  tt_out<-tt;tt_out$Probability_Range<-gsub("≥",">=",gsub("–","-",tt_out$Probability_Range,fixed=TRUE),fixed=TRUE)
  paind_csv(tt_out,file.path(out,"12_Tier_Observed_Rates_95CI.csv"))
  acc_out<-acc_t;acc_out$Probability_Range<-gsub("≥",">=",gsub("–","-",acc_out$Probability_Range,fixed=TRUE),fixed=TRUE)
  paind_csv(acc_out,file.path(out,"14_Prediction_Accuracy_Overall_by_Tier.csv"))
  paind_csv(acc_f,file.path(out,"15_Prediction_Accuracy_by_Patient_Factor.csv"))
  paind_csv(acc_c,file.path(out,"16_Prediction_Accuracy_Continuous_Factors.csv"))
  saveRDS(R,file.path(out,"Prospective58_Individual_Level_Results.rds"),version=3)
  writeLines(paind_readme(R,o,out),file.path(out,"README_Individual_Level.txt"),useBytes=TRUE)
  writeLines(c("[DATA VERSION / 结局版本核对]",paind_outcome_audit_lines(R),"",paind_drafts(R,o)),
    file.path(out,"Methods_Results_Draft.txt"),useBytes=TRUE)
  P<-inst[inst$Cohort=="Prospective",,drop=FALSE]
  cat(sprintf("\n前瞻58例：B=%d；95%% UI中位宽度%.3f；平均MAPE %.3f；UI跨越阈值%d例；CII>%s %d例（含误判%d/%d例）\n",
    b$B,P$Median_UI95_Width,P$Mean_MAPE,P$N_UI_Crosses_Threshold,format(o$cii_cut),P$N_CII_Above_Cut,
    P$N_CII_Above_Cut_Misclassified,P$N_Misclassified))
  cat("\n亚组（平均预测−实际）：\n")
  print(sg[sg$Subgroup%in%c(unique(sg$Subgroup)),
    c("Cohort","Subgroup","N","Observed_Rate","Mean_Predicted","Predicted_minus_Observed","FP","Non_Success")],row.names=FALSE,digits=3)
  cat("\n适用域（前瞻）：",paste(c("Within","Borderline","Outside"),
    vapply(c("Within","Borderline","Outside"),function(k)sum(adp$AD_Status==k),integer(1)),sep="=",collapse="，"),"\n",sep="")
  cat("\n敏感性分析：\n");print(sens[,c("Analysis","N","AUROC","AUROC_Lower95","AUROC_Upper95","Brier")],row.names=FALSE,digits=3)
  cat("\n预测准确率（锁定阈值；Clopper-Pearson 95% CI）：\n")
  print(acc_t[,c("Cohort","Stratum","N","Correct","Accuracy","Exact_Lower95","Exact_Upper95","FP","FN")],row.names=FALSE,digits=3)
  if(interactive())print(ov)
  message(sprintf("完成，用时%.1f分钟。全部输出：%s",as.numeric(difftime(Sys.time(),t0,units="mins")),out))
  invisible(R)
}

# ---- 运行入口（自v8起：原Run_PA_TabPFN_Prospective58_v7.R并入本文件，内容不变） ------------------------
# 固定全部运行参数（运行结束后恢复原有选项）；运行前核对例数、原始患者编号、冻结概率、结局、完整SHAP与B=2000缓存；
# 输出文件夹另存Run_Input_Audit.txt与Run_SessionInfo.txt。不重新拟合TabPFN；不会用模拟数据替代研究输入。
pa_run_v9 <- function(cfg = PA_V9_CONFIG) {
  choose <- function(path, label) {
    if (is.character(path) && length(path) == 1L && nzchar(path) && file.exists(path))
      return(normalizePath(path, winslash = "/", mustWork = TRUE))
    if (!interactive()) stop("找不到", label, "；请在PA_V9_CONFIG中填写完整路径。", call. = FALSE)
    message("请选择：", label)
    normalizePath(file.choose(), winslash = "/", mustWork = TRUE)
  }
  nonempty <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  work <- path.expand(cfg$work_dir)
  model_dir <- file.path(work, "PA29_Top7_17Models_CV5x20_ABscore_Prospective58_TabPFN_V2_1015")
  pick <- function(key, default, label) choose(if (nonempty(cfg[[key]])) cfg[[key]] else default, label)
  main <- pick("main_rds", file.path(model_dir, "PA17_CV5x20_ABscore_3Cohorts_TabPFN_V2_Complete.rds"),
    "主分析完整结果RDS（含冻结预测及训练OOF阈值；不是模块四输出RDS）")
  shap <- pick("shap_rds", file.path(model_dir, "02_17Models_CV5x20_ABscore",
    "SHAP_TabPFN_V2_Top7_Validation84_Prospective58_SharedBackground", "TabPFN_SHAP_Both_Cohorts_Results.rds"),
    "前瞻58例SHAP结果RDS")
  dev <- pick("dev_csv", file.path(work, "Training_Test_196+84_280.csv"), "开发队列280例原始CSV")
  pro <- paind_pro_csv_path(list(
    pro_csv = if (nonempty(cfg$pro_csv)) cfg$pro_csv else "",
    output_parent = work
  ))
  clinical <- if (nonempty(cfg$clinical)) choose(cfg$clinical, "可选的补充临床变量文件") else ""
  # 未填写补充临床文件时，仅从工作目录寻找默认文件
  default_clinical <- file.path(work, "Prospective58_ClinicalScore_Variables.csv")
  if (!nzchar(clinical) && file.exists(default_clinical)) clinical <- default_clinical
  if (nzchar(clinical) && grepl("\\.xlsx?$", clinical, ignore.case = TRUE) &&
      !requireNamespace("readxl", quietly = TRUE)) {
    if (!isTRUE(cfg$install)) stop("读取Excel补充文件需要readxl。", call. = FALSE)
    utils::install.packages("readxl", repos = "https://cloud.r-project.org")
  }

  old_opts <- options(
    pa.ind.input = main, pa.ind.shap_rds = shap, pa.ind.dev_csv = dev, pa.ind.pro_csv = pro,
    pa.ind.clinical = clinical, pa.ind.output_parent = work,
    pa.ind.boot_rds = if (nonempty(cfg$boot_rds)) choose(cfg$boot_rds, "B=2000的bootstrap预测缓存RDS") else "",
    pa.ind.B_prefer = 2000L, pa.ind.B_sub = 2000L, pa.ind.seed = 20261031L,
    pa.ind.fig3_B = 2000L, pa.ind.fig3_seed = 20261021L,
    pa.ind.fig3_cohorts = c("Validation", "Prospective"),
    pa.ind.fig3_families = c("Sex", "Age", "AVS_LI", "KCNJ5"),
    pa.ind.tier_cuts = c(0.38, 0.65), pa.ind.cii_cut = 0.2,
    pa.ind.age_cut = 53, pa.ind.avs_cut = 16,
    pa.ind.gender_male_code = "1", pa.ind.kcnj5_mutant_code = "1",
    pa.ind.report_patients = c(6L, 9L, 11L, 12L, 17L, 22L, 33L, 37L, 40L, 43L),
    pa.ind.cases = NULL, pa.ind.report_outcome = TRUE, pa.ind.tags = TRUE,
    pa.ind.font = "sans", pa.ind.dpi = cfg$dpi, pa.ind.install = cfg$install
  )
  on.exit(options(old_opts), add = TRUE)
  opt <- paind_options()
  paind_packages(opt)
  boot_path <- paind_find_boot(opt)
  options(pa.ind.boot_rds = boot_path)  # 已包含在old_opts的退出恢复范围内

  # 运行前核对：例数、原始患者编号、冻结概率、结局、完整SHAP与B=2000缓存
  M <- paind_load_main(paind_options())
  b <- paind_load_boot(boot_path, M)
  if (!identical(b$B, 2000L)) stop("所选缓存不是B=2000，请重新选择。", call. = FALSE)
  if (!is.finite(b$threshold) || b$threshold <= 0 || b$threshold >= 1)
    stop("冻结阈值无效。", call. = FALSE)
  for (co in c("training", "validation", "prospective")) {
    d <- b[[co]]
    if (anyNA(d$CohortRow) || anyDuplicated(d$CohortRow) ||
        !setequal(d$CohortRow, seq_len(nrow(d))) || anyNA(d$SourceRow) || anyDuplicated(d$SourceRow))
      stop(co, "的患者编号不完整或重复。", call. = FALSE)
    if (anyNA(d$Actual) || any(!d$Actual %in% c(0L, 1L)) || any(!is.finite(d$Probability)) ||
        any(d$Probability < 0 | d$Probability > 1)) stop(co, "的结局或冻结概率无效。", call. = FALSE)
  }
  for (co in c("validation", "prospective")) {
    x <- b[[paste0("boot_", co)]]
    if (any(!is.finite(x)) || any(x < 0 | x > 1)) stop(co, "的bootstrap概率无效。", call. = FALSE)
  }
  latest <- paind_apply_latest_outcomes(paind_options(), M, b)
  b <- latest$b
  a <- paind_load_shap(paind_options(), b$prospective)
  if (nrow(a$S) != 58L || ncol(a$S) != 7L || anyDuplicated(a$cohort_rows) ||
      !setequal(a$cohort_rows, b$prospective$CohortRow)) stop("SHAP须完整覆盖前瞻58例。", call. = FALSE)
  m <- match(a$cohort_rows, b$prospective$CohortRow)
  if (length(a$source_rows) != 58L || anyNA(a$source_rows) ||
      any(a$source_rows != b$prospective$SourceRow[m])) stop("SHAP的原始SourceRow与冻结预测不一致。", call. = FALSE)
  # 同时核对最新CSV中的7个模型输入，不能仅凭标签更新就复用不匹配的预测。
  invisible(paind_load_clinical(paind_options(), M, b, a))
  message(sprintf("核对通过：训练196 / 验证84 / 前瞻58；B=%d；使用原始冻结阈值 %.10f。", b$B, b$threshold))
  message("Gender按1=男、KCNJ5按1=突变读取；如原始数据编码不同，请先修改本文件运行入口的对应设置。")

  # 每次新建输出目录，不覆盖旧结果。无图形设备时用Cairo量字宽，正确处理≤等符号。
  if (grDevices::dev.cur() == 1L && capabilities("cairo")) {
    measure_file <- tempfile(fileext = ".pdf")
    grDevices::cairo_pdf(measure_file)
    measure_device <- grDevices::dev.cur()
    on.exit({
      if (measure_device %in% grDevices::dev.list()) grDevices::dev.off(measure_device)
      unlink(measure_file)
    }, add = TRUE)
  }
  dirs_before <- list.dirs(work, recursive = FALSE, full.names = TRUE)
  result <- paind_run()
  created <- setdiff(list.dirs(work, recursive = FALSE, full.names = TRUE), dirs_before)
  created <- created[grepl("^Prospective58_Individual_Level_", basename(created))]
  if (length(created) == 1L) {
    audit <- c(paste0("Version: ", PAIND_VERSION), paste0("Analysis script: ", PAIND_SCRIPT_FILE),
      paste0("Main RDS: ", main), paste0("Bootstrap RDS: ", boot_path), paste0("SHAP RDS: ", shap),
      paste0("Development CSV: ", dev), paste0("Prospective CSV: ", pro),
      paind_outcome_audit_lines(result),
      sprintf("Frozen threshold: %.12f; B=%d; tier cuts=0.38/0.65", b$threshold, b$B),
      paste0("Reports: ", paste(opt$report_patients, collapse = ", ")), "No TabPFN refitting by this module.")
    writeLines(audit, file.path(created, "Run_Input_Audit.txt"), useBytes = TRUE)
    writeLines(capture.output(utils::sessionInfo()), file.path(created, "Run_SessionInfo.txt"), useBytes = TRUE)
    attr(result, "output_dir") <- created
    message("全部输出：", created)
  }
  invisible(result)
}

# 设置options(pa.ind.autorun = FALSE)后再source则只加载函数、不运行
if(isTRUE(getOption("pa.ind.autorun",TRUE))) PA_PROS_INDIVIDUAL <- pa_run_v9()
