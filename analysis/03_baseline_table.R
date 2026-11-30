# ==============================================================================
# Table 1: current 338-patient study, preserving the supplied reference table
# Development: Training 196 + Validation 84 = 280; Prospective validation: 58.
# Overall / Complete success / No complete success refer to DEVELOPMENT 280 only.
# Two P columns: outcome groups within development; Training versus Validation.
# Prospective 58 is descriptive only, as in the supplied reference table.
#
# RStudio run:
# options(pa.table1.autorun=TRUE)
# source(file.choose(), encoding="UTF-8")  # select THIS R script
# Select the original-scale development280 CSV, then prospective58 CSV.
# A combined338 CSV with Training/Validation/Prospective Set labels also works.
# If development280 has no Set, reuse the ORIGINAL locked model membership:
#   - current train_raw/test_raw (or train_raw/validation_raw) objects;
#   - a patient-level Set mapping CSV, or the original full-analysis RDS containing
#     raw patient membership. A feature-selection/PDP/plot-only RDS is insufficient.
# No new random split is made. Seed52 by itself does not identify the old patients.
#
# Optional paths (set before source; NULL restores the file-selection workflow):
# options(pa.table1.development="/path/to/development280.csv")
# options(pa.table1.prospective="/path/to/prospective58.csv")
# options(pa.table1.split="/path/to/original_split_mapping.csv")
# options(pa.table1.split="/path/to/original_complete_analysis.rds")
# options(pa.table1.training_rows=c(...))  # exact196 ORIGINAL rows of this CSV
# options(pa.table1.id_column="PatientID") # optional explicit patient identifier
# Every ordinary run creates a NEW timestamped folder under:
# ${PA_WORK_DIR}
# Old pa.table1.output settings are ignored by this version's default run.
# Same-second repeat runs receive suffixes _01, _02, etc. Existing results remain.
# options(pa.table1.autorun=FALSE) # load functions only
# PA_TABLE1_338_RESULTS <- run_pa_table1_338()
#
# Values remain on the original scale: no imputation, log transform or z-scoring.
# Gender0=Female/1=Male; KCNJ50=Wild type/1=Mutant; Result1=Complete success.
# Reference statistics retained: development-only normality rule; pooled-variance
# Student t test or asymptotic continuity-corrected Wilcoxon; Fisher exact test.
# Reference Word format retained: Times New Roman7.5pt; A4landscape; nine columns;
# top/header-bottom/table-bottom rules only; no vertical/body grid lines.
# Units remain exactly as in the supplied reference; no unit conversion is made.
# Required Word packages: install.packages(c("flextable","officer"))
# ==============================================================================

B338_PARENT <- Sys.getenv("PA_WORK_DIR", unset = ".")
B338_NEW_OUTPUT_DIR <- function(parent=B338_PARENT,now=Sys.time()) {
  base<-file.path(parent,paste0("Table1_Baseline_338_",
    format(now,"%Y%m%d_%H%M%S",tz="Asia/Shanghai")))
  candidate<-base;i<-0L
  while(file.exists(candidate)||dir.exists(candidate)) {
    i<-i+1L;candidate<-paste0(base,sprintf("_%02d",i))
  }
  candidate
}
B338_N <- c(Training=196L,Validation=84L,Prospective=58L)
B338_EVENTS <- c(Training=95L,Validation=41L,Prospective=28L)
B338_LABELS <- c(
  AGE="Age at diagnosis (years)",Gender="Gender [n (%)]",
  BMI="BMI (kg/m\u00b2)",SBP="SBP (mmHg)",DBP="DBP (mmHg)",
  ALDO="Aldosterone (pg/mL)",A18OHB="18-OHB (pg/mL)",
  A18OH11DOX="18-OH-DOC (pg/mL)",Corticosterone="Corticosterone (ng/mL)",
  Deoxycorticosterone="Deoxycorticosterone (ng/mL)",A17OHP="17-OHP (ng/mL)",
  Deoxycortisol="11-Deoxycortisol (ng/mL)",Cortisol="Cortisol (\u00b5g/dL)",
  Cortisone="Cortisone (ng/mL)",A18OHF="18-OHF (pg/mL)",A18OXOF="18-OXOF (pg/mL)",
  DHEAS="DHEA-S (\u00b5g/dL)",Androstenedione="Androstenedione (ng/mL)",
  T="T (ng/mL)",P="P (ng/mL)",E2="E2 (pg/mL)",LH="LH (mIU/mL)",
  FSH="FSH (mIU/mL)",PRL="PRL (ng/mL)",AngII="AngII (pg/mL)",Renin="Renin (pg/mL)",
  ACTH="ACTH (pg/mL)",NMN="NMN (ng/mL)",MN="MN (pg/mL)",
  KCNJ5="KCNJ5 genotype [n (%)]",AVS="AVS LI")

b338_clean <- function(z) trimws(gsub("[[:space:]\u00a0\u3000]+"," ",as.character(z)))
b338_binary <- function(z,v) {
  maps<-list(
    Result=c("0"=0L,"no"=0L,"n"=0L,"false"=0L,"no complete success"=0L,
      "1"=1L,"yes"=1L,"y"=1L,"true"=1L,"complete success"=1L),
    Gender=c("0"=0L,"female"=0L,"f"=0L,"1"=1L,"male"=1L,"m"=1L),
    KCNJ5=c("0"=0L,"wt"=0L,"wildtype"=0L,"wild type"=0L,"wild"=0L,"no"=0L,
      "1"=1L,"mutant"=1L,"mutation"=1L,"yes"=1L))
  s<-tolower(b338_clean(z));missing<-is.na(z)|s%in%c("","na","nan","n/a","null")
  out<-unname(maps[[v]][s]);bad<-!missing&is.na(out)
  if(any(bad))stop(v," 出现未定义编码：",paste(unique(s[bad]),collapse=", "))
  out[missing]<-NA_integer_;as.integer(out)
}
b338_numeric <- function(z,v) {
  s<-b338_clean(z);missing<-is.na(z)|tolower(s)%in%c("","na","nan","n/a","null")
  out<-suppressWarnings(as.numeric(s))
  if(any(!missing&!is.finite(out)))stop(v," 含非数值/无穷值，请核对原始CSV。")
  out[missing]<-NA_real_;out
}
b338_column <- function(z,v) {
  if(v%in%c("Result","Gender","KCNJ5"))b338_binary(z,v)else b338_numeric(z,v)
}
b338_frame <- function(x,label="data") {
  if(!is.data.frame(x))stop(label," 必须是data.frame。")
  x<-as.data.frame(x,stringsAsFactors=FALSE);names(x)<-b338_clean(names(x))
  if(anyDuplicated(names(x)))stop(label," 存在重复列名。")
  x
}
b338_read <- function(x,label) {
  if(is.data.frame(x))return(list(data=b338_frame(x,label),source=paste0("<",label," data.frame>")))
  if(!is.character(x)||length(x)!=1L||is.na(x)||!file.exists(x))stop(label," 输入文件不存在。")
  x<-normalizePath(x,winslash="/",mustWork=TRUE)
  if(!grepl("\\.csv$",x,ignore.case=TRUE))stop(label," 请使用原始尺度CSV；RDS仅用于恢复患者分组。")
  # Read as character first to preserve leading zeros in patient identifiers.
  d<-utils::read.csv(x,check.names=FALSE,stringsAsFactors=FALSE,colClasses="character",
    fileEncoding="UTF-8-BOM",na.strings=c("","NA","NaN","N/A"))
  list(data=b338_frame(d,label),source=x)
}
b338_validate_raw <- function(d,n,label,events) {
  d<-b338_frame(d,label);needed<-c("Result",names(B338_LABELS))
  if(nrow(d)!=n)stop(label," 实际",nrow(d),"例，应为",n,"例。")
  if(!all(needed%in%names(d)))stop(label," 缺少变量：",paste(setdiff(needed,names(d)),collapse=", "))
  for(v in needed)d[[v]]<-b338_column(d[[v]],v)
  if(anyNA(d$Result))stop(label," Result缺失，不能自动归为0。")
  if(sum(d$Result==1L)!=events)stop(label," Result=1人数为",sum(d$Result==1L),
    "，当前冻结338例研究应为",events,"；请核对CSV及结局编码。")
  d
}
b338_set <- function(z) {
  s<-tolower(gsub("[[:space:]_()/-]+","",b338_clean(z)))
  ans<-rep(NA_character_,length(s))
  ans[s%in%c("train","training","trainingset","trainingcohort","训练","训练集")]<-"Training"
  ans[s%in%c("test","testing","testset","testcohort","validation","valid","val",
    "validationset","validationcohort","internalvalidation","validationa","测试","测试集","验证","验证集")]<-"Validation"
  ans[s%in%c("prospective","prospectivevalidation","prospectivecohort","prospectivevalidationset",
    "prospectivevalidationcohort","temporalvalidation","validationb","前瞻","前瞻性验证","前瞻性验证集")]<-"Prospective"
  if(anyNA(ans))stop("无法识别队列标签：",paste(unique(as.character(z)[is.na(ans)]),collapse=", "))
  ans
}
b338_set_column <- function(d) {
  for(nm in c("Set","Cohort","Dataset","Split","set","cohort","dataset","split")) {
    if(nm%in%names(d)) {
      a<-tryCatch(b338_set(d[[nm]]),error=function(e)NULL)
      if(!is.null(a))return(list(column=nm,value=a))
    }
  }
  NULL
}
b338_check_split <- function(z,d) {
  z<-b338_set(z)
  if(length(z)!=280L||any(z=="Prospective")||
    sum(z=="Training")!=196L||sum(z=="Validation")!=84L)
    stop("原分组必须恰好为Training196 / Validation84，不能重新抽样或仅修改表头。")
  for(ss in c("Training","Validation"))if(sum(d$Result[z==ss]==1L)!=B338_EVENTS[[ss]])
    stop(ss," 的阳性人数与冻结研究不一致（应为",B338_EVENTS[[ss]],"）。")
  z
}
b338_indices <- function(i,n=280L) {
  if(!is.numeric(i)||anyNA(i)||any(!is.finite(i))||any(i!=as.integer(i))||
    length(i)!=196L||any(i<1|i>n)||anyDuplicated(i))stop("training_rows须为本CSV中196个不重复的原始训练行号。")
  out<-rep("Validation",n);out[as.integer(i)]<-"Training";out
}
b338_keys <- function(d,columns) {
  formatted<-lapply(columns,function(v) {
    x<-b338_column(d[[v]],v);y<-rep("<NA>",length(x));ok<-!is.na(x)
    y[ok]<-trimws(formatC(x[ok],format="fg",digits=12,width=0,decimal.mark=".",drop0trailing=TRUE));y
  })
  do.call(paste,c(formatted,list(sep="\r")))
}
b338_match_split <- function(d,s,z,label,id_column=NULL,allow_csv_rows=FALSE) {
  s<-b338_frame(s,label);z<-b338_set(z)
  if(length(z)!=nrow(s))stop(label," 分组标签与数据行数不同。")
  keep<-z%in%c("Training","Validation");s<-s[keep,,drop=FALSE];z<-z[keep]
  if(!nrow(s))stop(label," 无开发队列患者。")
  if(!"Result"%in%names(s)&&"Actual"%in%names(s))s$Result<-s$Actual
  common<-intersect(c("Result",names(B338_LABELS)),names(s))
  validate_location<-function(where,match_description) {
    if(anyNA(where)||length(where)!=280L)stop("患者无法完整匹配。")
    if("Result"%in%common&&!identical(b338_binary(s$Result[where],"Result"),d$Result))
      stop("匹配后的Result与原始CSV不一致。")
    if(length(common)>=8L&&!identical(b338_keys(d,common),b338_keys(s[where,,drop=FALSE],common)))
      stop("患者ID虽匹配，原尺度字段不一致；可能提供了插补/变换后的数据。")
    list(Set=b338_check_split(z[where],d),Source=label,Matched_variables=match_description)
  }
  # Prefer verified patient identifiers when both sides contain them.
  ids<-unique(c(id_column,"PatientID","Patient_ID","patient_id","patientID","StudyID","Study_ID","SampleID","ID","id"))
  for(nm in ids[ids%in%intersect(names(d),names(s))]) {
    kd<-b338_clean(d[[nm]]);ks<-b338_clean(s[[nm]])
    if(anyNA(kd)||any(!nzchar(kd))||anyDuplicated(kd)||anyNA(ks)||any(!nzchar(ks)))next
    # Repeated predictions from different models/repeats must agree on membership.
    entries<-split(z,ks)
    if(any(vapply(entries,function(a)length(unique(a))!=1L,logical(1))))next
    first<-match(unique(ks),ks);loc<-match(kd,ks[first])
    if(anyNA(loc))next
    return(validate_location(first[loc],paste0("Patient identifier: ",nm,
      if(length(common)>=8L)paste0("; original-scale fields: ",paste(common,collapse=", "))else"")))
  }
  # Use original-scale profiles, including missing values, when no stable ID exists.
  if(length(common)>=8L&&all(c("Result","Gender")%in%common)) {
    kd<-b338_keys(d,common);ks<-b338_keys(s,common)
    if(!anyDuplicated(kd)) {
      entries<-split(z,ks)
      if(all(vapply(entries,function(a)length(unique(a))==1L,logical(1)))) {
        first<-match(unique(ks),ks);loc<-match(kd,ks[first])
        if(!anyNA(loc))return(validate_location(first[loc],paste(common,collapse=", ")))
      }
    }
  }
  # Explicit patient-split exports may use CSV_Row, tied to the same original CSV
  # and its unchanged row order. SourceRow is deliberately not guessed as CSV_Row.
  if(allow_csv_rows&&"CSV_Row"%in%names(s)) {
    ii<-b338_numeric(s$CSV_Row,"CSV_Row")
    if(length(ii)==280L&&!anyNA(ii)&&!anyDuplicated(ii)&&setequal(ii,seq_len(280L)))
      return(validate_location(match(seq_len(280L),ii),"Explicit CSV_Row mapping for the unchanged input CSV order"))
  }
  stop(label," 无法与当前280例原始CSV唯一匹配；需带患者ID/Set的分组表，或含原尺度患者数据的完整RDS。")
}
b338_scan_split <- function(object,d,label,id_column=NULL,allow_csv_rows=FALSE) {
  answers<-list();errors<-character();visited<-0L
  add<-function(s,z,path) {
    ans<-tryCatch(b338_match_split(d,s,z,path,id_column,allow_csv_rows),error=function(e)e)
    if(inherits(ans,"error"))errors<<-c(errors,conditionMessage(ans))else answers[[length(answers)+1L]]<<-ans
  }
  walk<-function(x,path,depth=0L) {
    visited<<-visited+1L
    if(visited>1000L||depth>6L)return(invisible(NULL))
    if(is.data.frame(x)) {
      info<-b338_set_column(x)
      if(!is.null(info))add(x,info$value,paste0(path,"$",info$column))
      return(invisible(NULL))
    }
    if(!is.list(x)||is.null(names(x)))return(invisible(NULL))
    pick<-function(nm) {
      at<-match(tolower(nm),tolower(names(x)));at<-at[!is.na(at)]
      if(length(at))names(x)[at[1L]]else NULL
    }
    tr<-pick(c("train_raw","training_raw","train_data_raw","raw_train","training","train","train_data"))
    va<-pick(c("validation_raw","valid_raw","test_raw","validation_data_raw","raw_test","validation","test","test_data","validation_data"))
    if(!is.null(tr)&&!is.null(va)&&is.data.frame(x[[tr]])&&is.data.frame(x[[va]])) {
      common<-intersect(names(x[[tr]]),names(x[[va]]))
      if(nrow(x[[tr]])==196L&&nrow(x[[va]])==84L) {
        s<-rbind(x[[tr]][,common,drop=FALSE],x[[va]][,common,drop=FALSE])
        add(s,c(rep("Training",196L),rep("Validation",84L)),paste0(path,": ",tr," + ",va))
      }
    }
    # Saved indices are used only together with their associated raw data.
    raw_name<-pick(c("raw","data_raw","raw_data","development_raw","baseline_data"))
    index_name<-pick(c("inTrain","train_idx","train_index","training_indices","training_rows"))
    if(!is.null(raw_name)&&!is.null(index_name)&&is.data.frame(x[[raw_name]])) {
      ix<-tryCatch(b338_indices(as.vector(x[[index_name]]),nrow(x[[raw_name]])),error=function(e)NULL)
      if(!is.null(ix))add(x[[raw_name]],ix,paste0(path,": ",raw_name," + ",index_name))
    }
    skip<-c("models","model","fits","fitted","finalmodel","final_model","pipelines","tuning","cv_models","calibration","roc","pr","bootstrap","config")
    for(nm in names(x)[!tolower(names(x))%in%skip]) {
      child<-x[[nm]]
      if(is.data.frame(child)||(is.list(child)&&!is.object(child)))walk(child,paste0(path,"$",nm),depth+1L)
    }
  }
  walk(object,label)
  if(!length(answers))return(list(answer=NULL,errors=unique(errors)))
  base<-answers[[1L]]$Set
  if(any(!vapply(answers,function(a)identical(a$Set,base),logical(1))))
    stop(label," 中存在相互冲突的有效患者分组，请核对原始划分。")
  list(answer=answers[[1L]],errors=unique(errors))
}
b338_resolve_split <- function(d,split=NULL,training_rows=NULL,envir=.GlobalEnv,id_column=NULL) {
  direct<-b338_set_column(d)
  if(!is.null(direct))return(list(Set=b338_check_split(direct$value,d),
    Source=paste0("Original CSV ",direct$column," column"),Matched_variables="Direct patient labels"))
  if(!is.null(training_rows))return(list(Set=b338_check_split(b338_indices(training_rows),d),
    Source="User-supplied original training_rows",Matched_variables="Explicit original CSV row indices"))
  supplied<-function(value) {
    if(is.character(value)&&length(value)==1L) {
      if(!file.exists(value))stop("患者分组文件不存在：",value)
      label<-normalizePath(value,winslash="/",mustWork=TRUE)
      obj<-if(grepl("\\.rds$",value,ignore.case=TRUE))readRDS(value)else b338_read(value,"Split mapping")$data
    }else {obj<-value;label<-"Supplied locked split object"}
    ans<-b338_scan_split(obj,d,label,id_column,allow_csv_rows=TRUE)
    if(is.null(ans$answer))stop("该文件未提供可核验的原始196/84患者分组。\n",
      paste(head(ans$errors,4L),collapse="\n"),
      "\n请使用原始Set分组CSV/含原始患者数据的完整主分析RDS，或明确填写原始training_rows。")
    ans$answer
  }
  if(!is.null(split))return(supplied(split))
  # Explicitly named objects only; no rerun of the predictive-model script.
  keep<-c("train_raw","test_raw","validation_raw","valid_raw","raw","data_raw","raw_data",
    "inTrain","train_idx","train_index","training_rows","full_data_raw",
    "full_data_bagimpute_original_order","PA17_RESULTS","PA18_RESULTS","PA16_RESULTS",
    "PA29_RESULTS","PA_RESULTS")
  found<-keep[vapply(keep,exists,logical(1),envir=envir,inherits=FALSE)]
  if(length(found)) {
    cached<-mget(found,envir=envir,inherits=FALSE)
    ans<-b338_scan_split(cached,d,"Current model R session",id_column)
    if(!is.null(ans$answer))return(ans$answer)
    if(length(ans$errors))message("已检测到缓存，但未与当前原始280例完整匹配；请指定当前研究的分组来源。")
  }
  if(!interactive())stop("没有已锁定的196/84分组。请提供split=原分组CSV/RDS，或原始training_rows；本脚本不重新随机划分。")
  message("请选择当前338例研究的原患者分组CSV，或含原始患者分组的主分析完整RDS。")
  supplied(file.choose())
}

run_pa_table1_338 <- function(
  development=getOption("pa.table1.development",NULL),
  prospective=getOption("pa.table1.prospective",NULL),
  split=getOption("pa.table1.split",NULL),
  training_rows=getOption("pa.table1.training_rows",NULL),
  output_dir="",
  envir=.GlobalEnv,write_word=getOption("pa.table1.write_word",TRUE)) {
  if(!is.logical(write_word)||length(write_word)!=1L||is.na(write_word))stop("write_word必须为TRUE或FALSE。")
  if(write_word) {
    pk<-c("flextable","officer");missing<-pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
    if(length(missing))stop("请先安装：install.packages(c(",paste(sprintf('"%s"',missing),collapse=", "),"))")
  }
  if(is.null(development)) {
    paths<-c(file.path(B338_PARENT,"Training_Test_196+84_280.csv"),
      file.path(dirname(B338_PARENT),"Training_Test_196+84_280.csv"))
    paths<-paths[file.exists(paths)]
    if(length(paths))development<-paths[1L]else {
      if(!interactive())stop("请提供development=开发队列280例原始CSV（也可为有Set标签的338例CSV）。")
      message("请选择开发队列280例原始CSV，或含三队列Set标签的338例原始CSV。")
      development<-file.choose()
    }
  }
  dev_input<-b338_read(development,"Development");d<-dev_input$data
  combined<-nrow(d)==338L
  if(combined) {
    info<-b338_set_column(d)
    if(is.null(info))stop("338例合并CSV必须包含Training / Validation / Prospective队列标签。")
    if(sum(info$value=="Prospective")!=58L)stop("合并CSV的Prospective人数不是58。")
    q<-d[info$value=="Prospective",,drop=FALSE]
    q$.Table1_InputRow<-which(info$value=="Prospective")
    d$.Table1_InputRow<-seq_len(nrow(d))
    d<-d[info$value!="Prospective",,drop=FALSE]
    if(!is.null(prospective))stop("已经使用338例合并CSV，请将prospective参数设为NULL。")
    pro_input<-list(data=q,source=dev_input$source)
  } else {
    d$.Table1_InputRow<-seq_len(nrow(d))
    if(is.null(prospective)) {
      base<-if(file.exists(dev_input$source))dirname(dev_input$source)else B338_PARENT
      paths<-file.path(base,c("Validation_B_58.csv","Prospective_58.csv","Prospective58.csv","Validation_Prospective_58.csv"))
      paths<-paths[file.exists(paths)]
      if(length(paths))prospective<-paths[1L]else {
        if(!interactive())stop("请提供prospective=前瞻性58例原始CSV。")
        message("请选择前瞻性时间验证队列58例原始CSV。")
        prospective<-file.choose()
      }
    }
    pro_input<-b338_read(prospective,"Prospective");q<-pro_input$data
    if(identical(dev_input$source,pro_input$source)&&!is.data.frame(development))stop("开发与前瞻队列不能使用同一个文件。")
    q$.Table1_InputRow<-seq_len(nrow(q))
  }
  d<-b338_validate_raw(d,280L,"Development",136L)
  q<-b338_validate_raw(q,58L,"Prospective",28L)
  split_info<-b338_resolve_split(d,split,training_rows,envir,getOption("pa.table1.id_column",NULL))
  d$Set<-factor(split_info$Set,levels=c("Training","Validation"))
  cfg<-list(output_dir=output_dir,write_word=write_word,
    development_source=dev_input$source,prospective_source=pro_input$source,
    normality_alpha=getOption("pa.table1.normality_alpha",.05),
    force_mean_sd=getOption("pa.table1.force_mean_sd",character()),
    force_median_iqr=getOption("pa.table1.force_median_iqr",character()),
    ttest_var_equal=getOption("pa.table1.ttest_var_equal",TRUE),
    digits_continuous=2L,digits_percent=1L,show_p_stars=getOption("pa.table1.show_p_stars",TRUE),
    word_font_size=getOption("pa.table1.word_font_size",7.5))
  if(!is.character(cfg$output_dir)||length(cfg$output_dir)!=1L||is.na(cfg$output_dir))stop("output_dir须为单个目录路径。")
  if(!nzchar(cfg$output_dir))cfg$output_dir<-B338_NEW_OUTPUT_DIR()
  if(file.exists(file.path(cfg$output_dir,"Table1_Baseline_338_Complete.rds")))
    stop("输出目录已有完成结果，请另选新文件夹。")
  if(!is.numeric(cfg$normality_alpha)||length(cfg$normality_alpha)!=1L||!is.finite(cfg$normality_alpha)||cfg$normality_alpha<=0||cfg$normality_alpha>=1)stop("normality_alpha须在0与1之间。")
  for(nm in c("ttest_var_equal","show_p_stars"))if(!is.logical(cfg[[nm]])||length(cfg[[nm]])!=1L||is.na(cfg[[nm]]))stop(nm,"须为TRUE/FALSE。")
  if(!is.numeric(cfg$word_font_size)||length(cfg$word_font_size)!=1L||!is.finite(cfg$word_font_size)||cfg$word_font_size<6)stop("word_font_size须为至少6的有限字号。")
  ans<-b338_analyze(d,q,split_info,cfg)
  message("Table1完成；总338=Training196 + Validation84 + Prospective58。\n输出目录：",cfg$output_dir)
  if(cfg$write_word)message("Word：",ans$docx_file)
  invisible(ans)
}

b338_analyze <- function(baseline_data,prospective_data,split_info,cfg) {
  analysis_vars <- names(B338_LABELS)
  variable_labels <- B338_LABELS
  categorical_vars <- c("Gender","KCNJ5")
  continuous_vars <- setdiff(analysis_vars,categorical_vars)
  NORMALITY_ALPHA <- cfg$normality_alpha
  FORCE_MEAN_SD <- cfg$force_mean_sd
  FORCE_MEDIAN_IQR <- cfg$force_median_iqr
  TTEST_VAR_EQUAL <- cfg$ttest_var_equal
  DIGITS_CONTINUOUS <- cfg$digits_continuous
  DIGITS_PERCENT <- cfg$digits_percent
  SHOW_P_STARS <- cfg$show_p_stars
  WORD_FONT_SIZE <- cfg$word_font_size
  baseline_out_dir <- cfg$output_dir
  data_file <- cfg$development_source
  prospective_file <- cfg$prospective_source
  # 因子仅用于展示/统计，数值编码已严格验证。
  baseline_data$Gender <- factor(baseline_data$Gender, levels = c(0, 1), labels = c("Female", "Male"))
  baseline_data$KCNJ5 <- factor(baseline_data$KCNJ5, levels = c(0, 1), labels = c("Wild type", "Mutant"))
  prospective_data$Gender <- factor(
    prospective_data$Gender, levels = c(0, 1), labels = c("Female", "Male")
  )
  prospective_data$KCNJ5 <- factor(
    prospective_data$KCNJ5, levels = c(0, 1), labels = c("Wild type", "Mutant")
  )
  group_rows <- list(
    Overall = seq_len(nrow(baseline_data)),
    Complete = which(baseline_data$Result == 1L),
    Incomplete = which(baseline_data$Result == 0L),
    Training = which(baseline_data$Set == "Training"),
    Validation = which(baseline_data$Set == "Validation"),
    Prospective = seq_len(nrow(prospective_data))
  )
  # 每个组的行号始终用于各自的数据，避免将58例混入280例总体。
  get_group_values <- function(variable, group) {
    if (group == "Prospective") {
      prospective_data[[variable]][group_rows[[group]]]
    } else {
      baseline_data[[variable]][group_rows[[group]]]
    }
  }
  development_summary_groups <- c("Overall", "Complete", "Incomplete", "Training", "Validation")
  group_n <- vapply(group_rows, length, integer(1))
  stopifnot(group_n[["Complete"]] + group_n[["Incomplete"]] == group_n[["Overall"]],
            group_n[["Training"]] + group_n[["Validation"]] == group_n[["Overall"]])

  dir.create(baseline_out_dir, recursive = TRUE, showWarnings = FALSE)
  write_output_csv <- function(d, filename) {
    utils::write.csv(d, file.path(baseline_out_dir, filename),
                     row.names = FALSE, fileEncoding = "UTF-8", na = "")
  }
  write_output_csv(
    data.frame(CSV_Row = seq_len(nrow(baseline_data)), Input_File_Row = baseline_data$.Table1_InputRow, Set = as.character(baseline_data$Set),
               Result = baseline_data$Result, Split_source = split_info$Source),
    "Patient_Split_Mapping_280.csv"
  )
  write_output_csv(
    data.frame(
      CSV_Row = seq_len(nrow(prospective_data)), Input_File_Row = prospective_data$.Table1_InputRow,
      Set = "Prospective", Result = prospective_data$Result,
      Source_file = basename(prospective_file)
    ),
    "Prospective_Cohort_Mapping_58.csv"
  )
  cohort_outcome_counts <- data.frame(
    Cohort = c("Development overall", "Training", "Validation", "Prospective validation"),
    N = c(group_n[["Overall"]], group_n[["Training"]], group_n[["Validation"]],
          group_n[["Prospective"]]),
    Result_0 = c(
      sum(baseline_data$Result == 0L),
      sum(baseline_data$Result[group_rows$Training] == 0L),
      sum(baseline_data$Result[group_rows$Validation] == 0L),
      sum(prospective_data$Result == 0L)
    ),
    Result_1 = c(
      sum(baseline_data$Result == 1L),
      sum(baseline_data$Result[group_rows$Training] == 1L),
      sum(baseline_data$Result[group_rows$Validation] == 1L),
      sum(prospective_data$Result == 1L)
    )
  )
  write_output_csv(cohort_outcome_counts, "Cohort_Outcome_Counts.csv")

  # 4. 开发队列总体/四亚组及前瞻性验证组的缺失和正态性检查 --------------------------
  missing_rows <- list()
  normality_rows <- list()
  a <- 1L
  b <- 1L
  for (v in analysis_vars) {
    for (g in names(group_rows)) {
      values <- get_group_values(v, g)
      missing_rows[[a]] <- data.frame(
        Variable = v, Group = g, N_total = length(values),
        N_observed = sum(!is.na(values)), N_missing = sum(is.na(values)),
        Missing_percent = 100 * mean(is.na(values))
      )
      a <- a + 1L
      if (!v %in% continuous_vars) next
      values <- values[!is.na(values)]
      status <- "OK"
      sw <- NULL
      if (length(values) < 3L || length(values) > 5000L) {
        status <- "Not tested: sample size outside 3-5000"
      } else if (length(unique(values)) < 2L) {
        status <- "Not tested: constant variable"
      } else {
        sw <- tryCatch(stats::shapiro.test(values), error = function(e) e)
        if (inherits(sw, "error")) {
          status <- paste0("Error: ", conditionMessage(sw))
          sw <- NULL
        }
      }
      normality_rows[[b]] <- data.frame(
        Variable = v, Group = g, N = length(values),
        W = if (is.null(sw)) NA_real_ else unname(sw$statistic),
        P_value = if (is.null(sw)) NA_real_ else sw$p.value,
        Status = status
      )
      b <- b + 1L
    }
  }
  missingness <- do.call(rbind, missing_rows)
  normality_results <- do.call(rbind, normality_rows)
  write_output_csv(missingness, "Missingness_Overall_Result_Training_Validation_Prospective.csv")
  write_output_csv(normality_results, "Normality_Overall_Result_Training_Validation_Prospective.csv")

  if (length(intersect(FORCE_MEAN_SD, FORCE_MEDIAN_IQR))) stop("同一变量不能同时强制两种统计格式。")
  if (length(setdiff(c(FORCE_MEAN_SD, FORCE_MEDIAN_IQR), continuous_vars))) {
    stop("强制格式的变量必须来自本表的连续变量。")
  }
  summary_type <- setNames(rep("Median_IQR", length(continuous_vars)), continuous_vars)
  format_decision <- lapply(continuous_vars, function(v) {
    q <- normality_results[
      normality_results$Variable == v &
        normality_results$Group %in% development_summary_groups, , drop = FALSE
    ]
    all_pass <- nrow(q) == length(development_summary_groups) &&
      all(q$Status == "OK") && all(!is.na(q$P_value)) && all(q$P_value > NORMALITY_ALPHA)
    type <- if (all_pass) "Mean_SD" else "Median_IQR"
    source <- "Development overall and four subgroups; same format applied to prospective cohort"
    if (v %in% FORCE_MEAN_SD) { type <- "Mean_SD"; source <- "Manual override" }
    if (v %in% FORCE_MEDIAN_IQR) { type <- "Median_IQR"; source <- "Manual override" }
    data.frame(Variable = v, Summary_type = type, Decision_source = source)
  })
  format_decision <- do.call(rbind, format_decision)
  summary_type[format_decision$Variable] <- format_decision$Summary_type
  write_output_csv(format_decision, "Variable_Summary_Format.csv")

  # 5. 描述统计及两组比较 ----------------------------------------------------------
  fmt_number <- function(z, digits = DIGITS_CONTINUOUS) {
    if (length(z) != 1L || !is.finite(z)) return("\u2014")
    trimws(formatC(z, format = "f", digits = digits, width = 0, decimal.mark = "."))
  }
  summarize_continuous <- function(z, type) {
    z <- z[!is.na(z)]
    if (!length(z)) return("\u2014")
    if (type == "Mean_SD") {
      return(paste0(fmt_number(mean(z)), " (", fmt_number(stats::sd(z)), ")"))
    }
    q <- stats::quantile(z, probs = c(0.25, 0.5, 0.75), type = 7, names = FALSE)
    paste0(fmt_number(q[2L]), " [", fmt_number(q[1L]), ", ", fmt_number(q[3L]), "]")
  }
  summarize_category <- function(z, level) {
    denominator <- sum(!is.na(z))
    if (!denominator) return("\u2014")
    count <- sum(z == level, na.rm = TRUE)
    paste0(count, " (", fmt_number(100 * count / denominator, DIGITS_PERCENT), "%)")
  }
  p_display <- function(p) {
    if (length(p) != 1L || !is.finite(p)) return("\u2014")
    text <- if (p < 0.001) "<0.001" else fmt_number(p, 3L)
    stars <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
    paste0(text, if (SHOW_P_STARS) stars else "")
  }
  compare_variable <- function(v, rows1, rows2, comparison) {
    z1 <- baseline_data[[v]][rows1]
    z2 <- baseline_data[[v]][rows2]
    z1 <- z1[!is.na(z1)]
    z2 <- z2[!is.na(z2)]
    method <- if (v %in% categorical_vars) {
      "Fisher exact"
    } else if (summary_type[[v]] == "Mean_SD") {
      if (TTEST_VAR_EQUAL) "Student t-test (pooled variance)" else "Welch t-test"
    } else {
      "Wilcoxon rank-sum (asymptotic, continuity corrected)"
    }
    warning_text <- character()
    fit <- tryCatch(
      withCallingHandlers({
        if (!length(z1) || !length(z2)) stop("A comparison group has no observed values")
        if (v %in% categorical_vars) {
          lev <- levels(baseline_data[[v]])
          contingency <- cbind(
            tabulate(match(as.character(z1), lev), nbins = length(lev)),
            tabulate(match(as.character(z2), lev), nbins = length(lev))
          )
          contingency <- contingency[rowSums(contingency) > 0, , drop = FALSE]
          if (nrow(contingency) < 2L) stop("Only one category is observed")
          stats::fisher.test(contingency, alternative = "two.sided")
        } else if (summary_type[[v]] == "Mean_SD") {
          if (length(z1) < 2L || length(z2) < 2L) stop("t-test requires at least two observations per group")
          stats::t.test(z1, z2, paired = FALSE, alternative = "two.sided",
                        var.equal = TTEST_VAR_EQUAL)
        } else {
          if (length(unique(c(z1, z2))) < 2L) stop("The pooled variable is constant")
          stats::wilcox.test(z1, z2, paired = FALSE, alternative = "two.sided",
                             exact = FALSE, correct = TRUE)
        }
      }, warning = function(w) {
        warning_text <<- c(warning_text, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
      error = function(e) e
    )
    p <- if (inherits(fit, "error")) NA_real_ else fit$p.value
    status <- if (inherits(fit, "error")) "Not estimable" else if (!is.finite(p)) {
      "Not estimable"
    } else if (length(warning_text)) "Warning" else "OK"
    detail <- if (inherits(fit, "error")) conditionMessage(fit) else paste(unique(warning_text), collapse = " | ")
    data.frame(Variable = v, Comparison = comparison, N_group1 = length(z1),
               N_group2 = length(z2), Method = method, P_value = p, Status = status,
               Detail = detail, stringsAsFactors = FALSE)
  }

  comparison_rows <- list()
  table_rows <- list()
  i <- 1L
  j <- 1L
  make_display_row <- function(v, label, type, values, p_result = "", p_set = "") {
    data.frame(
      Variable_name = v, Row_type = type, Variables = label,
      Overall = values[["Overall"]], Complete = values[["Complete"]],
      Incomplete = values[["Incomplete"]], P_Result = p_result,
      Training = values[["Training"]], Validation = values[["Validation"]], P_Set = p_set,
      Prospective = values[["Prospective"]],
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }
  for (v in analysis_vars) {
    p1 <- compare_variable(v, group_rows$Complete, group_rows$Incomplete, "Result: 1 vs 0")
    p2 <- compare_variable(v, group_rows$Training, group_rows$Validation, "Training vs Validation")
    comparison_rows[[i]] <- p1
    comparison_rows[[i + 1L]] <- p2
    i <- i + 2L
    if (v %in% continuous_vars) {
      values <- vapply(names(group_rows), function(g) {
        summarize_continuous(get_group_values(v, g), summary_type[[v]])
      }, character(1))
      table_rows[[j]] <- make_display_row(
        v, variable_labels[[v]], "Continuous", values, p_display(p1$P_value), p_display(p2$P_value)
      )
      j <- j + 1L
    } else {
      empty <- setNames(rep("", length(group_rows)), names(group_rows))
      table_rows[[j]] <- make_display_row(
        v, variable_labels[[v]], "Category_header", empty, p_display(p1$P_value), p_display(p2$P_value)
      )
      j <- j + 1L
      for (level in levels(baseline_data[[v]])) {
        values <- vapply(names(group_rows), function(g) {
          summarize_category(get_group_values(v, g), level)
        }, character(1))
        table_rows[[j]] <- make_display_row(v, level, "Category_level", values)
        j <- j + 1L
      }
      if (anyNA(baseline_data[[v]]) || anyNA(prospective_data[[v]])) {
        values <- vapply(names(group_rows), function(g) {
          as.character(sum(is.na(get_group_values(v, g))))
        }, character(1))
        table_rows[[j]] <- make_display_row(v, "Missing, n", "Missing", values)
        j <- j + 1L
      }
    }
  }
  table1_internal <- do.call(rbind, table_rows)
  table1_display <- table1_internal[, c(
    "Variables", "Overall", "Complete", "Incomplete", "P_Result", "Training", "Validation", "P_Set",
    "Prospective"
  ), drop = FALSE]
  comparison_results <- do.call(rbind, comparison_rows)
  write_output_csv(table1_display, "Table1_Baseline_338_Development280_Prospective58.csv")
  write_output_csv(comparison_results, "Comparison_Tests_Unrounded_Pvalues.csv")

  issues <- comparison_results[comparison_results$Status != "OK", , drop = FALSE]
  if (nrow(issues)) {
    write_output_csv(issues, "Comparison_Test_Issues.csv")
    message("有 ", nrow(issues), " 项比较需要核对，详见 Comparison_Test_Issues.csv。")
  }

  # 6. Reference nine-column Word table: Development280 + Prospective58 ---------------------
  normality_note <- paste0(
    "Continuous variables are presented as mean (SD) when the Shapiro-Wilk P values ",
    "are >0.05 in the development cohort overall and all four development subgroups, ",
    "and as median [Q1, Q3] otherwise. The summary format is determined from the ",
    "development cohort and applied unchanged to the prospective validation cohort. ",
    "The same format is used across all six descriptive columns for each variable. "
  )
  if (length(c(FORCE_MEAN_SD, FORCE_MEDIAN_IQR))) {
    normality_note <- paste0(
      normality_note, "Prespecified overrides: mean (SD), ",
      if (length(FORCE_MEAN_SD)) paste(FORCE_MEAN_SD, collapse = ", ") else "none",
      "; median [Q1, Q3], ",
      if (length(FORCE_MEDIAN_IQR)) paste(FORCE_MEDIAN_IQR, collapse = ", ") else "none", ". "
    )
  }
  note_text <- paste0(
    "Note. ", normality_note,
    "Continuous variables summarized as mean (SD) were compared using ",
    if (TTEST_VAR_EQUAL) "Student's t-test (pooled variance)" else "Welch's t-test",
    "; other continuous variables were compared using the two-sided Wilcoxon rank-sum test ",
    "(normal approximation with continuity correction). Categorical variables are presented ",
    "as n (%) and compared using the two-sided Fisher exact test. Percentages use non-missing ",
    "observations as denominators; missing categorical values, if present, are listed separately. ",
    "The first P-value column compares Result=1 (complete success) with Result=0 ",
    "(no complete success); the second compares the training and validation cohorts. ",
    "The overall, complete success and no complete success columns refer only to the ",
    "280-patient development cohort. The 58 prospective validation patients are shown ",
    "separately in the rightmost column and are not included in either P-value comparison. ",
    "P values are unadjusted. ",
    if (SHOW_P_STARS) "*P<0.05, **P<0.01, ***P<0.001. " else "",
    "\u2014 indicates that a statistic or test could not be estimated."
  )
  abbreviations_text <- paste0(
    "Abbreviations: BMI, body mass index; SBP, systolic blood pressure; DBP, diastolic blood pressure; ",
    "SD, standard deviation; Q1/Q3, first/third quartile; 18-OHB, 18-hydroxycorticosterone; ",
    "18-OH-DOC, 18-hydroxy-11-deoxycorticosterone; 17-OHP, 17-hydroxyprogesterone; ",
    "18-OHF, 18-hydroxycortisol; 18-OXOF, 18-oxocortisol; DHEA-S, dehydroepiandrosterone sulfate; ",
    "T, testosterone; P, progesterone; E2, estradiol; LH, luteinizing hormone; ",
    "FSH, follicle-stimulating hormone; PRL, prolactin; AngII, angiotensin II; ",
    "ACTH, adrenocorticotropic hormone; NMN, normetanephrine; MN, metanephrine; ",
    "KCNJ5, potassium inwardly rectifying channel subfamily J member 5; ",
    "AVS, adrenal venous sampling; LI, lateralization index."
  )

  docx_file <- NA_character_
  ft_baseline <- NULL
  if (cfg$write_word) {
    ft_baseline <- flextable::flextable(table1_display)
    ft_baseline <- flextable::set_header_labels(
      ft_baseline,
      Variables = "Variables",
      Overall = paste0("Overall\n(n=", group_n[["Overall"]], ")"),
      Complete = paste0("Complete success\n(n=", group_n[["Complete"]], ")"),
      Incomplete = paste0("No complete success\n(n=", group_n[["Incomplete"]], ")"),
      P_Result = "P value",
      Training = paste0("Training cohort\n(n=", group_n[["Training"]], ")"),
      Validation = paste0("Validation cohort\n(n=", group_n[["Validation"]], ")"),
      P_Set = "P value",
      Prospective = paste0("Prospective validation\n(n=", group_n[["Prospective"]], ")")
    )
    ft_baseline <- flextable::font(ft_baseline, fontname = "Times New Roman", part = "all")
    ft_baseline <- flextable::fontsize(ft_baseline, size = WORD_FONT_SIZE, part = "all")
    ft_baseline <- flextable::bold(ft_baseline, part = "header")
    ft_baseline <- flextable::italic(ft_baseline, j = c("P_Result", "P_Set"), part = "header")
    ft_baseline <- flextable::align(ft_baseline, align = "center", part = "all")
    ft_baseline <- flextable::align(ft_baseline, j = "Variables", align = "left", part = "all")
    ft_baseline <- flextable::valign(ft_baseline, valign = "center", part = "all")
    ft_baseline <- flextable::padding(
      ft_baseline, padding.top = 1, padding.bottom = 1,
      padding.left = 2, padding.right = 2, part = "all"
    )
    ft_baseline <- flextable::line_spacing(ft_baseline, space = 1, part = "all")
    level_rows <- which(table1_internal$Row_type %in% c("Category_level", "Missing"))
    if (length(level_rows)) {
      ft_baseline <- flextable::padding(
        ft_baseline, i = level_rows, j = "Variables", padding.left = 10, part = "body"
      )
    }
    column_widths <- c(
      Variables = 1.76, Overall = 1.30, Complete = 1.30, Incomplete = 1.30,
      P_Result = 0.54, Training = 1.30, Validation = 1.30, P_Set = 0.54,
      Prospective = 1.30
    )
    # 总宽10.64英寸，适合A4横向及左右各0.45英寸页边距。
    for (name in names(column_widths)) {
      ft_baseline <- flextable::width(ft_baseline, j = name, width = column_widths[[name]])
    }
    ft_baseline <- flextable::set_table_properties(
      ft_baseline, layout = "fixed", align = "center",
      opts_word = list(split = FALSE, repeat_headers = TRUE)
    )
    ft_baseline <- flextable::border_remove(ft_baseline)
    ft_baseline <- flextable::hline_top(
      ft_baseline, part = "header", border = officer::fp_border(color = "black", width = 1.2)
    )
    ft_baseline <- flextable::hline_bottom(
      ft_baseline, part = "header", border = officer::fp_border(color = "black", width = 0.7)
    )
    ft_baseline <- flextable::hline_bottom(
      ft_baseline, part = "body", border = officer::fp_border(color = "black", width = 1.2)
    )

    doc_baseline <- officer::read_docx()
    doc_baseline <- officer::body_set_default_section(
      doc_baseline, officer::prop_section(
        page_size = officer::page_size(orient = "landscape"),
        page_margins = officer::page_mar(top = 0.45, bottom = 0.45, left = 0.45, right = 0.45)
      )
    )
    add_paragraph <- function(doc, text, size = 7.5, bold = FALSE, keep = FALSE) {
      officer::body_add_fpar(
        doc, officer::fpar(
          officer::ftext(
            text, officer::fp_text(font.family = "Times New Roman", font.size = size, bold = bold)
          ),
          fp_p = officer::fp_par(text.align = "left", padding = 0,
                                line_spacing = 1, keep_with_next = keep)
        )
      )
    }
    doc_baseline <- add_paragraph(
      doc_baseline,
      "Table 1. Baseline characteristics of the development and prospective validation cohorts.",
      size = 9.5, bold = TRUE, keep = TRUE
    )
    doc_baseline <- flextable::body_add_flextable(doc_baseline, ft_baseline)
    doc_baseline <- add_paragraph(doc_baseline, note_text)
    doc_baseline <- add_paragraph(doc_baseline, abbreviations_text)
    docx_file <- file.path(baseline_out_dir, "Table1_Baseline_338_Development280_Prospective58.docx")
    print(doc_baseline, target = docx_file)

  }

  file_fingerprint <- function(x) {
    if (is.character(x) && length(x)==1L && file.exists(x)) unname(tools::md5sum(x)) else NA_character_
  }
  settings <- data.frame(
    Setting=c("Study_total_N","Development_overall_N","Training_N","Validation_N","Prospective_N",
      "Development_input","Prospective_input","Development_MD5","Prospective_MD5",
      "Split_source","Matched_variables","Random_partition_performed","Data_processing",
      "Normality_alpha","T_test_var_equal","Positive_outcome","Summary_format_basis",
      "Word_generated","Word_font_size","Word_page"),
    Value=c("338","280","196","84","58",data_file,prospective_file,
      file_fingerprint(data_file),file_fingerprint(prospective_file),split_info$Source,
      split_info$Matched_variables,"FALSE","Raw original-scale values; no imputation/log transform/z-scoring",
      as.character(NORMALITY_ALPHA),as.character(TTEST_VAR_EQUAL),"Result=1; complete success",
      "Development overall and four development subgroups; same format applied to prospective58",
      as.character(cfg$write_word),as.character(WORD_FONT_SIZE),"Reference A4 landscape; nine columns; three-line table"),
    stringsAsFactors=FALSE)
  write_output_csv(settings,"Analysis_Settings.csv")
  utils::capture.output(utils::sessionInfo(),file=file.path(baseline_out_dir,"SessionInfo.txt"))
  writeLines(c(note_text,abbreviations_text),file.path(baseline_out_dir,"Table1_Legend.txt"),useBytes=TRUE)
  outcome_audit <- cohort_outcome_counts
  stopifnot(identical(as.integer(outcome_audit$N),c(280L,196L,84L,58L)),
    identical(as.integer(outcome_audit$Result_1),c(136L,95L,41L,28L)))
  output <- list(output_dir=baseline_out_dir,docx_file=docx_file,table=table1_display,
    table_internal=table1_internal,group_n=group_n,cohort_outcome_counts=cohort_outcome_counts,
    missingness=missingness,normality=normality_results,format_decision=format_decision,
    comparisons=comparison_results,legend=note_text,abbreviations=abbreviations_text,
    split=split_info,config=cfg,analysis_settings=settings)
  saveRDS(output,file.path(baseline_out_dir,"Table1_Baseline_338_Complete.rds"),version=3)
  print(cohort_outcome_counts,row.names=FALSE)
  print(table1_display,row.names=FALSE)
  if(cfg$write_word)stopifnot(file.exists(docx_file))
  invisible(output)
}

if(isTRUE(getOption("pa.table1.autorun",TRUE))) {
  PA_TABLE1_338_RESULTS <- run_pa_table1_338()
}
