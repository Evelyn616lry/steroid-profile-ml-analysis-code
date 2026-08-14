################################################################################
# 8 Models Hyperparameter Tuning by Repeated Stratified CV
# vars6 <- c("A18OHF", "A18OHB", "Cortisone", "A18OH11DOX", "A18OXOF", "T")
################################################################################

suppressPackageStartupMessages({
  library(caret)
  library(pROC)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(rpart)
  library(ranger)
  library(xgboost)
  library(lightgbm)
  library(kknn)
  library(e1071)
  library(nnet)
  library(DescTools)
  library(rmda)
})

for (pkg in c("ipred", "rpart", "ranger", "xgboost", "lightgbm",
              "kknn", "e1071", "nnet", "DescTools", "rmda")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing package: ", pkg, ". Please install it first.")
  }
}

# ==============================================================================
# User settings
# ==============================================================================

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  source_file <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
  if (!is.null(source_file)) return(dirname(normalizePath(source_file)))
  normalizePath(getwd())
}

script_dir <- resolve_script_dir()
repo_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
data_file <- file.path(repo_dir, "data", "synthetic_sample_data.csv")
output_dir <- file.path(repo_dir, "outputs")

K_TUNE <- 5
R_TUNE <- 20

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

# ==============================================================================
# Data preparation: start from the input table with missing values
# ==============================================================================

raw <- read.csv(
  data_file,
  header = TRUE,
  fileEncoding = "UTF-8",
  check.names = FALSE
)

if (!"Result" %in% names(raw)) {
  result_idx <- grep("Result$", names(raw))
  if (length(result_idx) == 1) names(raw)[result_idx] <- "Result"
}

to_result_factor <- function(x) {
  z <- trimws(as.character(x))
  factor(
    ifelse(z %in% c("1", "Yes", "YES", "yes", "Y", "y"), "Yes", "No"),
    levels = c("No", "Yes")
  )
}

to_gender_factor <- function(x) {
  z <- trimws(as.character(x))
  factor(
    ifelse(z %in% c("1", "Male", "MALE", "male", "M", "m"), "Male", "Female"),
    levels = c("Female", "Male")
  )
}

raw$Result <- to_result_factor(raw$Result)
raw$Gender <- to_gender_factor(raw$Gender)

candidate <- setdiff(names(raw), "Result")
vars6 <- c("A18OHF", "A18OHB", "Cortisone", "A18OH11DOX", "A18OXOF", "T")
stopifnot(all(vars6 %in% candidate))

cat("\n========== Input data missingness ==========\n")
print(colSums(is.na(raw[, c("Result", vars6), drop = FALSE])))

set.seed(52)
inTrain <- createDataPartition(raw$Result, p = 0.70, list = FALSE)
train_raw <- raw[inTrain, , drop = FALSE]
test_raw  <- raw[-inTrain, , drop = FALSE]

cat("\nTraining set outcome distribution:\n")
print(table(train_raw$Result))
cat("\nTest set outcome distribution:\n")
print(table(test_raw$Result))

cat("\n========== Missingness after the train/test split ==========\n")
cat("\nTraining missing:\n")
print(colSums(is.na(train_raw[, c("Result", vars6), drop = FALSE])))
cat("\nTest missing:\n")
print(colSums(is.na(test_raw[, c("Result", vars6), drop = FALSE])))

# Candidate-predictor matrix used by bagImpute.
num_feats <- function(df) {
  d <- df[, candidate, drop = FALSE]
  d$Gender <- ifelse(as.character(d$Gender) == "Male", 1L, 0L)
  d[] <- lapply(d, function(z) as.numeric(as.character(z)))
  d
}

mk_data <- function(imp, sub) {
  d <- as.data.frame(imp)
  d$Gender <- sub$Gender
  data.frame(Result = sub$Result, d, check.names = FALSE)
}

make_fac <- function(df, vars) {
  d <- df[, c("Result", vars), drop = FALSE]
  d$Result <- factor(d$Result, levels = c("No", "Yes"))
  if ("Gender" %in% names(d)) {
    d$Gender <- factor(d$Gender, levels = c("Female", "Male"))
  }
  d
}

to_num_model <- function(df, vars) {
  d <- df[, vars, drop = FALSE]
  if ("Gender" %in% names(d)) {
    d$Gender <- ifelse(as.character(d$Gender) == "Male", 1L, 0L)
  }
  data.matrix(d)
}

scale_by_train <- function(Xtr, Xva) {
  ctr <- colMeans(Xtr)
  csd <- apply(Xtr, 2, sd)
  csd[csd == 0 | is.na(csd)] <- 1
  list(
    Xtr_s = scale(Xtr, center = ctr, scale = csd),
    Xva_s = scale(Xva, center = ctr, scale = csd),
    center = ctr,
    scale = csd
  )
}

AUC <- function(y, p) {
  ok <- is.finite(as.numeric(p)) & !is.na(y)
  if (length(unique(y[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(
    pROC::roc(y[ok], as.numeric(p)[ok], quiet = TRUE,
              levels = c(0, 1), direction = "<")
  ))
}

ROC01 <- function(y, p) {
  pROC::roc(y, as.numeric(p), quiet = TRUE, levels = c(0, 1), direction = "<")
}

safe_prob_yes <- function(prob) {
  if (is.null(dim(prob))) return(as.numeric(prob))
  if ("Yes" %in% colnames(prob)) return(as.numeric(prob[, "Yes"]))
  as.numeric(prob[, ncol(prob)])
}

clip_prob <- function(p) {
  p <- as.numeric(p)
  p[p < 1e-6] <- 1e-6
  p[p > 1 - 1e-6] <- 1 - 1e-6
  p
}

calc_metrics <- function(y01, prob, threshold = 0.5) {
  cm <- caret::confusionMatrix(
    factor(ifelse(prob > threshold, 1, 0), levels = c(0, 1)),
    factor(y01, levels = c(0, 1)),
    positive = "1"
  )
  ppv <- as.numeric(cm$byClass["Pos Pred Value"])
  sen <- as.numeric(cm$byClass["Sensitivity"])
  data.frame(
    Accuracy = round(as.numeric(cm$overall["Accuracy"]), 4),
    Sensitivity = round(sen, 4),
    Specificity = round(as.numeric(cm$byClass["Specificity"]), 4),
    PPV = round(ppv, 4),
    NPV = round(as.numeric(cm$byClass["Neg Pred Value"]), 4),
    F1_Score = round(2 * ppv * sen / (ppv + sen), 4)
  )
}

auc_ci_text <- function(y, p) {
  tryCatch({
    r <- ROC01(y, p)
    ci <- pROC::ci.auc(r)
    sprintf("%.4f [%.4f, %.4f]", as.numeric(pROC::auc(r)), ci[1], ci[3])
  }, error = function(e) NA_character_)
}

summarize_auc_vec <- function(x) {
  data.frame(
    Mean_AUC = round(mean(x, na.rm = TRUE), 4),
    SD = round(sd(x, na.rm = TRUE), 4),
    SE = round(sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))), 4),
    P2.5 = round(quantile(x, 0.025, na.rm = TRUE), 4),
    P97.5 = round(quantile(x, 0.975, na.rm = TRUE), 4),
    N_Folds = sum(!is.na(x))
  )
}

param_string <- function(x, drop_names = c("Model", "Mean_AUC", "SD", "SE", "P2.5", "P97.5", "N_Folds")) {
  z <- x[, setdiff(names(x), drop_names), drop = FALSE]
  if (ncol(z) == 0) return("none")
  keep <- !is.na(unlist(z)) & trimws(as.character(unlist(z))) != ""
  z <- z[, keep, drop = FALSE]
  if (ncol(z) == 0) return("none")
  paste(paste(names(z), unlist(z), sep = "="), collapse = "; ")
}

# ==============================================================================
# No-leak fold preparation
# Each CV fold: fit bagImpute on fold-training data and apply it to fold-validation data
# ==============================================================================

prepare_cv_folds <- function(train_raw, vars, folds_idx) {
  out <- vector("list", length(folds_idx))
  
  for (i in seq_along(folds_idx)) {
    tr_idx <- folds_idx[[i]]
    va_idx <- setdiff(seq_len(nrow(train_raw)), tr_idx)
    
    tr_raw <- train_raw[tr_idx, , drop = FALSE]
    va_raw <- train_raw[va_idx, , drop = FALSE]
    
    pp <- preProcess(num_feats(tr_raw), method = "bagImpute")
    trd <- mk_data(predict(pp, num_feats(tr_raw)), tr_raw)
    vad <- mk_data(predict(pp, num_feats(va_raw)), va_raw)
    
    ftr <- make_fac(trd, vars)
    fva <- make_fac(vad, vars)
    Xtr <- to_num_model(trd, vars)
    Xva <- to_num_model(vad, vars)
    sc <- scale_by_train(Xtr, Xva)
    
    out[[i]] <- list(
      ftr = ftr,
      fva = fva,
      Xtr = Xtr,
      Xva = Xva,
      Xtr_s = as.matrix(sc$Xtr_s),
      Xva_s = as.matrix(sc$Xva_s),
      str = data.frame(Result = ftr$Result, sc$Xtr_s, check.names = FALSE),
      sva = data.frame(Result = fva$Result, sc$Xva_s, check.names = FALSE),
      ytr = ifelse(trd$Result == "Yes", 1L, 0L),
      yva = ifelse(vad$Result == "Yes", 1L, 0L)
    )
    
    if (i %% 10 == 0) {
      cat("  Prepared folds:", i, "/", length(folds_idx), "\n")
    }
  }
  
  out
}

# ==============================================================================
# No-leak final train/test preparation
# Final models: fit bagImpute on the full training set and apply it to the test set
# ==============================================================================

prepare_final_data <- function(train_raw, test_raw, vars) {
  pp <- preProcess(num_feats(train_raw), method = "bagImpute")
  trd <- mk_data(predict(pp, num_feats(train_raw)), train_raw)
  ted <- mk_data(predict(pp, num_feats(test_raw)),  test_raw)
  
  ftr <- make_fac(trd, vars)
  fte <- make_fac(ted, vars)
  Xtr <- to_num_model(trd, vars)
  Xte <- to_num_model(ted, vars)
  sc <- scale_by_train(Xtr, Xte)
  
  stopifnot(sum(is.na(ftr[, c("Result", vars)])) == 0)
  stopifnot(sum(is.na(fte[, c("Result", vars)])) == 0)
  
  list(
    ftr = ftr,
    fte = fte,
    Xtr = Xtr,
    Xte = Xte,
    Xtr_s = as.matrix(sc$Xtr_s),
    Xte_s = as.matrix(sc$Xva_s),
    str = data.frame(Result = ftr$Result, sc$Xtr_s, check.names = FALSE),
    ste = data.frame(Result = fte$Result, sc$Xva_s, check.names = FALSE),
    ytr = ifelse(trd$Result == "Yes", 1L, 0L),
    yte = ifelse(ted$Result == "Yes", 1L, 0L),
    pp = pp,
    center = sc$center,
    scale = sc$scale,
    train_data_imputed = trd,
    test_data_imputed = ted
  )
}

# ==============================================================================
# Generic CV evaluator
# ==============================================================================

eval_grid_cv <- function(cv_folds, grid, model_name, predict_fun) {
  res <- vector("list", nrow(grid))
  
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, , drop = FALSE]
    aucs <- rep(NA_real_, length(cv_folds))
    
    for (j in seq_along(cv_folds)) {
      aucs[j] <- tryCatch({
        pr <- predict_fun(cv_folds[[j]], g, j)
        AUC(cv_folds[[j]]$yva, pr)
      }, error = function(e) NA_real_)
    }
    
    s <- summarize_auc_vec(aucs)
    res[[i]] <- cbind(Model = model_name, grid[i, , drop = FALSE], s)
    cat(sprintf("  %-8s grid %d/%d: mean AUC=%.4f\n",
                model_name, i, nrow(grid), s$Mean_AUC))
  }
  
  do.call(rbind, res)
}

select_best <- function(res) {
  model_name <- if ("Model" %in% names(res)) unique(na.omit(res$Model))[1] else "unknown"
  res <- res[!is.na(res$Mean_AUC), , drop = FALSE]
  if (nrow(res) == 0) stop("No valid tuning result for model: ", model_name)
  res[order(-res$Mean_AUC, -res$P2.5), , drop = FALSE][1, , drop = FALSE]
}

# ==============================================================================
# Tuning functions
# ==============================================================================

tune_lr <- function(cv_folds) {
  aucs <- sapply(seq_along(cv_folds), function(i) {
    fd <- cv_folds[[i]]
    m <- suppressWarnings(glm(Result ~ ., data = fd$ftr, family = binomial))
    AUC(fd$yva, predict(m, fd$fva, type = "response"))
  })
  cbind(Model = "LR", Parameter = "none", summarize_auc_vec(aucs))
}

tune_dt <- function(cv_folds) {
  grid <- expand.grid(
    cp = c(0.001, 0.003, 0.005, 0.01, 0.02, 0.05, 0.10),
    minsplit = c(20, 30, 40),
    maxdepth = c(2, 3, 4)
  )
  eval_grid_cv(cv_folds, grid, "DT", function(fd, g, fold_id) {
    m <- rpart(
      Result ~ .,
      data = fd$ftr,
      method = "class",
      control = rpart.control(
        cp = g$cp,
        minsplit = g$minsplit,
        minbucket = max(7, floor(g$minsplit / 3)),
        maxdepth = g$maxdepth,
        xval = 0
      )
    )
    predict(m, fd$fva, type = "prob")[, "Yes"]
  })
}

tune_rf <- function(cv_folds, p) {
  grid <- expand.grid(
    mtry = sort(unique(pmax(1, pmin(p, c(1, floor(sqrt(p)), p))))),
    splitrule = c("gini", "extratrees"),
    min.node.size = c(10, 20, 30)
  )
  eval_grid_cv(cv_folds, grid, "RF", function(fd, g, fold_id) {
    set.seed(1000 + fold_id)
    m <- suppressWarnings(ranger(
      Result ~ .,
      data = fd$ftr,
      num.trees = 800,
      mtry = min(g$mtry, p),
      splitrule = as.character(g$splitrule),
      min.node.size = g$min.node.size,
      max.depth = 10,
      regularization.factor = 0.8,
      regularization.usedepth = TRUE,
      probability = TRUE,
      verbose = FALSE
    ))
    predict(m, data = fd$fva)$predictions[, "Yes"]
  })
}

tune_knn <- function(cv_folds, n_train) {
  grid <- expand.grid(
    k = unique(pmin(c(25, 35, 45, 55, 65, 75, 95, 115), n_train - 1)),
    distance = c(1, 2),
    kernel = c("gaussian", "rectangular")
  )
  eval_grid_cv(cv_folds, grid, "KNN", function(fd, g, fold_id) {
    k_use <- min(g$k, nrow(fd$str) - 1)
    kknn(
      Result ~ .,
      train = fd$str,
      test = fd$sva,
      k = k_use,
      distance = g$distance,
      kernel = as.character(g$kernel)
    )$prob[, "Yes"]
  })
}

tune_svm <- function(cv_folds) {
  grid <- expand.grid(
    cost = 2^(-5:2),
    gamma = 2^(-9:-2)
  )
  eval_grid_cv(cv_folds, grid, "SVM", function(fd, g, fold_id) {
    set.seed(2000 + fold_id)
    m <- svm(
      Result ~ .,
      data = fd$str,
      kernel = "radial",
      cost = g$cost,
      gamma = g$gamma,
      probability = TRUE,
      scale = FALSE
    )
    safe_prob_yes(attr(predict(m, fd$sva, probability = TRUE), "probabilities"))
  })
}

tune_nnet <- function(cv_folds) {
  grid <- expand.grid(
    size = c(1, 2, 3),
    decay = c(0.01, 0.05, 0.10, 0.30, 1.00)
  )
  eval_grid_cv(cv_folds, grid, "NNet", function(fd, g, fold_id) {
    set.seed(3000 + fold_id)
    m <- nnet::nnet(
      x = fd$Xtr_s,
      y = fd$ytr,
      size = g$size,
      decay = g$decay,
      entropy = TRUE,
      linout = FALSE,
      trace = FALSE,
      maxit = 1000,
      MaxNWts = 10000
    )
    clip_prob(predict(m, fd$Xva_s, type = "raw"))
  })
}

tune_xgb <- function(cv_folds) {
  grid <- expand.grid(
    max_depth = c(2, 3),
    min_child_weight = c(3, 5),
    gamma = c(0.1, 0.3),
    eta = c(0.03, 0.05),
    subsample = 0.7,
    colsample_bytree = 0.7,
    lambda = 2,
    alpha = 1,
    nrounds = c(50, 100, 150)
  )
  
  res <- vector("list", nrow(grid))
  
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, , drop = FALSE]
    aucs <- rep(NA_real_, length(cv_folds))
    iters <- rep(NA_integer_, length(cv_folds))
    
    for (j in seq_along(cv_folds)) {
      fd <- cv_folds[[j]]
      fold_res <- tryCatch({
        spw <- sum(fd$ytr == 0) / sum(fd$ytr == 1)
        params <- list(
          objective = "binary:logistic",
          eval_metric = "auc",
          max_depth = as.integer(g$max_depth),
          eta = as.numeric(g$eta),
          gamma = as.numeric(g$gamma),
          min_child_weight = as.numeric(g$min_child_weight),
          subsample = as.numeric(g$subsample),
          colsample_bytree = as.numeric(g$colsample_bytree),
          reg_lambda = as.numeric(g$lambda),
          reg_alpha = as.numeric(g$alpha),
          scale_pos_weight = as.numeric(spw),
          nthread = 1
        )
        set.seed(4000 + j)
        m <- xgb.train(
          params = params,
          data = xgb.DMatrix(fd$Xtr, label = fd$ytr),
          nrounds = as.integer(g$nrounds),
          verbose = 0
        )
        pr <- predict(m, xgb.DMatrix(fd$Xva))
        list(auc = AUC(fd$yva, pr), iter = as.integer(g$nrounds))
      }, error = function(e) list(auc = NA_real_, iter = NA_integer_))
      
      aucs[j] <- fold_res$auc
      iters[j] <- fold_res$iter
    }
    
    s <- summarize_auc_vec(aucs)
    s$BestIter_Median <- as.integer(round(median(iters, na.rm = TRUE)))
    s$BestIter_Mean <- as.integer(round(mean(iters, na.rm = TRUE)))
    res[[i]] <- cbind(Model = "XGBoost", grid[i, , drop = FALSE], s)
    cat(sprintf("  %-8s grid %d/%d: mean AUC=%.4f iter=%d\n",
                "XGBoost", i, nrow(grid), s$Mean_AUC, s$BestIter_Median))
  }
  
  do.call(rbind, res)
}

tune_lgb <- function(cv_folds) {
  grid <- expand.grid(
    num_leaves = c(7, 15),
    max_depth = c(2, 3),
    learning_rate = c(0.03, 0.05),
    min_data_in_leaf = c(20, 30),
    lambda_l1 = c(0, 1),
    lambda_l2 = 1,
    nrounds = c(50, 100, 150)
  )
  
  res <- vector("list", nrow(grid))
  
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, , drop = FALSE]
    aucs <- rep(NA_real_, length(cv_folds))
    iters <- rep(NA_integer_, length(cv_folds))
    
    for (j in seq_along(cv_folds)) {
      fd <- cv_folds[[j]]
      fold_res <- tryCatch({
        params <- list(
          objective = "binary",
          metric = "auc",
          feature_pre_filter = FALSE,
          num_leaves = g$num_leaves,
          max_depth = g$max_depth,
          learning_rate = g$learning_rate,
          min_data_in_leaf = g$min_data_in_leaf,
          lambda_l1 = g$lambda_l1,
          lambda_l2 = g$lambda_l2,
          verbosity = -1
        )
        set.seed(5000 + j)
        m <- lgb.train(
          params = params,
          data = lgb.Dataset(fd$Xtr, label = fd$ytr,
                             params = list(feature_pre_filter = FALSE)),
          nrounds = as.integer(g$nrounds),
          verbose = -1
        )
        pr <- predict(m, fd$Xva)
        list(auc = AUC(fd$yva, pr), iter = as.integer(g$nrounds))
      }, error = function(e) list(auc = NA_real_, iter = NA_integer_))
      
      aucs[j] <- fold_res$auc
      iters[j] <- fold_res$iter
    }
    
    s <- summarize_auc_vec(aucs)
    s$BestIter_Median <- as.integer(round(median(iters, na.rm = TRUE)))
    s$BestIter_Mean <- as.integer(round(mean(iters, na.rm = TRUE)))
    res[[i]] <- cbind(Model = "LightGBM", grid[i, , drop = FALSE], s)
    cat(sprintf("  %-8s grid %d/%d: mean AUC=%.4f iter=%d\n",
                "LightGBM", i, nrow(grid), s$Mean_AUC, s$BestIter_Median))
  }
  
  do.call(rbind, res)
}

# ==============================================================================
# Final fit and train/test evaluation
# ==============================================================================

fit_final_models <- function(final_data, selected, label) {
  models <- list()
  probs_train <- list()
  probs_test <- list()
  ytr <- final_data$ytr
  yte <- final_data$yte
  
  models$LR <- glm(Result ~ ., data = final_data$ftr, family = binomial)
  probs_train$LR <- predict(models$LR, final_data$ftr, type = "response")
  probs_test$LR <- predict(models$LR, final_data$fte, type = "response")
  
  p_dt <- selected$DT
  models$DT <- rpart(
    Result ~ .,
    data = final_data$ftr,
    method = "class",
    control = rpart.control(
      cp = as.numeric(p_dt$cp),
      minsplit = as.integer(p_dt$minsplit),
      minbucket = max(7, floor(as.integer(p_dt$minsplit) / 3)),
      maxdepth = as.integer(p_dt$maxdepth),
      xval = 0
    )
  )
  probs_train$DT <- predict(models$DT, final_data$ftr, type = "prob")[, "Yes"]
  probs_test$DT <- predict(models$DT, final_data$fte, type = "prob")[, "Yes"]
  
  p_rf <- selected$RF
  set.seed(123)
  models$RF <- ranger(
    Result ~ .,
    data = final_data$ftr,
    num.trees = 800,
    mtry = as.integer(p_rf$mtry),
    splitrule = as.character(p_rf$splitrule),
    min.node.size = as.integer(p_rf$min.node.size),
    max.depth = 10,
    regularization.factor = 0.8,
    regularization.usedepth = TRUE,
    probability = TRUE,
    verbose = FALSE
  )
  probs_train$RF <- predict(models$RF, data = final_data$ftr)$predictions[, "Yes"]
  probs_test$RF <- predict(models$RF, data = final_data$fte)$predictions[, "Yes"]
  
  p_knn <- selected$KNN
  models$KNN <- p_knn
  probs_train$KNN <- kknn(
    Result ~ ., train = final_data$str, test = final_data$str,
    k = as.integer(p_knn$k),
    distance = as.numeric(p_knn$distance),
    kernel = as.character(p_knn$kernel)
  )$prob[, "Yes"]
  probs_test$KNN <- kknn(
    Result ~ ., train = final_data$str, test = final_data$ste,
    k = as.integer(p_knn$k),
    distance = as.numeric(p_knn$distance),
    kernel = as.character(p_knn$kernel)
  )$prob[, "Yes"]
  
  p_svm <- selected$SVM
  set.seed(123)
  models$SVM <- svm(
    Result ~ .,
    data = final_data$str,
    kernel = "radial",
    cost = as.numeric(p_svm$cost),
    gamma = as.numeric(p_svm$gamma),
    probability = TRUE,
    scale = FALSE
  )
  probs_train$SVM <- safe_prob_yes(attr(predict(models$SVM, final_data$str, probability = TRUE), "probabilities"))
  probs_test$SVM <- safe_prob_yes(attr(predict(models$SVM, final_data$ste, probability = TRUE), "probabilities"))
  
  p_nn <- selected$NNet
  set.seed(123)
  models$NNet <- nnet::nnet(
    x = final_data$Xtr_s,
    y = final_data$ytr,
    size = as.integer(p_nn$size),
    decay = as.numeric(p_nn$decay),
    entropy = TRUE,
    linout = FALSE,
    trace = FALSE,
    maxit = 1000,
    MaxNWts = 10000
  )
  probs_train$NNet <- clip_prob(predict(models$NNet, final_data$Xtr_s, type = "raw"))
  probs_test$NNet <- clip_prob(predict(models$NNet, final_data$Xte_s, type = "raw"))
  
  p_xgb <- selected$XGBoost
  spw <- sum(ytr == 0) / sum(ytr == 1)
  xgb_params <- list(
    objective = "binary:logistic",
    eval_metric = "auc",
    max_depth = as.integer(p_xgb$max_depth),
    eta = as.numeric(p_xgb$eta),
    gamma = as.numeric(p_xgb$gamma),
    min_child_weight = as.numeric(p_xgb$min_child_weight),
    subsample = as.numeric(p_xgb$subsample),
    colsample_bytree = as.numeric(p_xgb$colsample_bytree),
    reg_lambda = as.numeric(p_xgb$lambda),
    reg_alpha = as.numeric(p_xgb$alpha),
    scale_pos_weight = as.numeric(spw),
    nthread = 1
  )
  set.seed(123)
  models$XGBoost <- xgb.train(
    params = xgb_params,
    data = xgb.DMatrix(final_data$Xtr, label = ytr),
    nrounds = as.integer(p_xgb$nrounds),
    verbose = 0
  )
  probs_train$XGBoost <- predict(models$XGBoost, xgb.DMatrix(final_data$Xtr))
  probs_test$XGBoost <- predict(models$XGBoost, xgb.DMatrix(final_data$Xte))
  
  p_lgb <- selected$LightGBM
  lgb_params <- list(
    objective = "binary",
    metric = "auc",
    feature_pre_filter = FALSE,
    num_leaves = as.integer(p_lgb$num_leaves),
    max_depth = as.integer(p_lgb$max_depth),
    learning_rate = as.numeric(p_lgb$learning_rate),
    min_data_in_leaf = as.integer(p_lgb$min_data_in_leaf),
    lambda_l1 = as.numeric(p_lgb$lambda_l1),
    lambda_l2 = as.numeric(p_lgb$lambda_l2),
    verbosity = -1
  )
  set.seed(123)
  models$LightGBM <- lgb.train(
    params = lgb_params,
    data = lgb.Dataset(final_data$Xtr, label = ytr,
                       params = list(feature_pre_filter = FALSE)),
    nrounds = as.integer(p_lgb$nrounds),
    verbose = -1
  )
  probs_train$LightGBM <- predict(models$LightGBM, final_data$Xtr)
  probs_test$LightGBM <- predict(models$LightGBM, final_data$Xte)
  
  model_order <- c("LR", "DT", "RF", "KNN", "SVM", "NNet", "XGBoost", "LightGBM")
  
  auc_table <- do.call(rbind, lapply(model_order, function(m) {
    data.frame(
      VarSet = label,
      Model = m,
      TrainAUC = round(AUC(ytr, probs_train[[m]]), 4),
      TestAUC = round(AUC(yte, probs_test[[m]]), 4),
      TrainAUC_95CI = auc_ci_text(ytr, probs_train[[m]]),
      TestAUC_95CI = auc_ci_text(yte, probs_test[[m]]),
      Brier_Train = round(DescTools::BrierScore(ytr, probs_train[[m]]), 4),
      Brier_Test = round(DescTools::BrierScore(yte, probs_test[[m]]), 4),
      stringsAsFactors = FALSE
    )
  }))
  auc_table$Drop <- round(auc_table$TrainAUC - auc_table$TestAUC, 4)
  auc_table <- auc_table[order(-auc_table$TestAUC), ]
  
  perf_train <- do.call(rbind, lapply(model_order, function(m) {
    cbind(VarSet = label, Set = "Training", Model = m,
          calc_metrics(ytr, probs_train[[m]]))
  }))
  perf_test <- do.call(rbind, lapply(model_order, function(m) {
    cbind(VarSet = label, Set = "Test", Model = m,
          calc_metrics(yte, probs_test[[m]]))
  }))
  
  list(
    models = models,
    probs_train = probs_train,
    probs_test = probs_test,
    y_train = ytr,
    y_test = yte,
    auc_table = auc_table,
    perf_table = rbind(perf_train, perf_test),
    final_data = final_data
  )
}

# ==============================================================================
# Run pipeline
# ==============================================================================

run_tuned_pipeline <- function(train_raw, test_raw, vars, label) {
  cat("\n============================================================\n")
  cat("Running tuned 8-model pipeline:", label, "\n")
  cat("Tuning design:", K_TUNE, "fold x", R_TUNE, "repeats\n")
  cat("============================================================\n")
  
  set.seed(2024)
  folds_idx <- caret::createMultiFolds(train_raw$Result, k = K_TUNE, times = R_TUNE)
  cat("Number of validation folds:", length(folds_idx), "\n")
  
  cat("\nPreparing no-leak CV folds...\n")
  cv_folds <- prepare_cv_folds(train_raw, vars, folds_idx)
  p <- length(vars)
  
  cat("\nTuning LR...\n")
  lr_res <- tune_lr(cv_folds)
  
  cat("\nTuning DT...\n")
  dt_res_all <- tune_dt(cv_folds)
  dt_best <- select_best(dt_res_all)
  
  cat("\nTuning RF...\n")
  rf_res_all <- tune_rf(cv_folds, p)
  rf_best <- select_best(rf_res_all)
  
  cat("\nTuning KNN...\n")
  knn_res_all <- tune_knn(cv_folds, nrow(train_raw))
  knn_best <- select_best(knn_res_all)
  
  cat("\nTuning SVM...\n")
  svm_res_all <- tune_svm(cv_folds)
  svm_best <- select_best(svm_res_all)
  
  cat("\nTuning NNet...\n")
  nnet_res_all <- tune_nnet(cv_folds)
  nnet_best <- select_best(nnet_res_all)
  
  cat("\nTuning XGBoost...\n")
  xgb_res_all <- tune_xgb(cv_folds)
  xgb_best <- select_best(xgb_res_all)
  
  cat("\nTuning LightGBM...\n")
  lgb_res_all <- tune_lgb(cv_folds)
  lgb_best <- select_best(lgb_res_all)
  
  selected <- list(
    LR = lr_res,
    DT = dt_best,
    RF = rf_best,
    KNN = knn_best,
    SVM = svm_best,
    NNet = nnet_best,
    XGBoost = xgb_best,
    LightGBM = lgb_best
  )
  
  all_tuning <- bind_rows(
    lr_res, dt_res_all, rf_res_all, knn_res_all,
    svm_res_all, nnet_res_all, xgb_res_all, lgb_res_all
  )
  
  selected_table <- bind_rows(selected)
  selected_table$Selected_Params <- apply(selected_table, 1, function(z) {
    zz <- as.data.frame(as.list(z), stringsAsFactors = FALSE)
    param_string(zz)
  })
  selected_table <- selected_table[, c("Model", "Selected_Params", "Mean_AUC", "SD", "SE", "P2.5", "P97.5", "N_Folds")]
  selected_table$VarSet <- label
  selected_table <- selected_table[, c("VarSet", "Model", "Selected_Params", "Mean_AUC", "SD", "SE", "P2.5", "P97.5", "N_Folds")]
  selected_table <- selected_table[order(-selected_table$Mean_AUC), ]
  
  cat("\n===== Selected hyperparameters from repeated CV =====\n")
  print(selected_table, row.names = FALSE)
  
  write.csv(all_tuning,
            paste0("eight_models_5fold_20repeats_full_tuning_results_", label, "_no_leakage.csv"),
            row.names = FALSE)
  write.csv(selected_table,
            paste0("eight_models_5fold_20repeats_selected_hyperparameters_", label, "_no_leakage.csv"),
            row.names = FALSE)
  
  model_order <- c("LR", "DT", "RF", "KNN", "SVM", "NNet", "XGBoost", "LightGBM")
  model_colors <- c(
    LR = "red", DT = "blue", RF = "green", KNN = "purple",
    SVM = "orange", NNet = "brown", XGBoost = "pink", LightGBM = "cyan"
  )
  
  get_selected_nrounds <- function(p, default = 100L) {
    if ("nrounds" %in% names(p) && !is.na(p$nrounds[1])) return(max(1L, as.integer(p$nrounds[1])))
    if ("BestIter_Median" %in% names(p) && !is.na(p$BestIter_Median[1])) return(max(1L, as.integer(p$BestIter_Median[1])))
    default
  }
  
  selected_cv_predict_fold <- function(fd, selected, model_name, fold_id) {
    if (model_name == "LR") {
      m <- suppressWarnings(glm(Result ~ ., data = fd$ftr, family = binomial))
      return(predict(m, fd$fva, type = "response"))
    }
    if (model_name == "DT") {
      p <- selected$DT
      m <- rpart(Result ~ ., data = fd$ftr, method = "class",
                 control = rpart.control(cp = as.numeric(p$cp[1]),
                                         minsplit = as.integer(p$minsplit[1]),
                                         minbucket = max(7, floor(as.integer(p$minsplit[1]) / 3)),
                                         maxdepth = as.integer(p$maxdepth[1]),
                                         xval = 0))
      return(predict(m, fd$fva, type = "prob")[, "Yes"])
    }
    if (model_name == "RF") {
      p <- selected$RF
      set.seed(1000 + fold_id)
      m <- suppressWarnings(ranger(Result ~ ., data = fd$ftr,
                                   num.trees = 800,
                                   mtry = as.integer(p$mtry[1]),
                                   splitrule = as.character(p$splitrule[1]),
                                   min.node.size = as.integer(p$min.node.size[1]),
                                   max.depth = 10,
                                   regularization.factor = 0.8,
                                   regularization.usedepth = TRUE,
                                   probability = TRUE,
                                   verbose = FALSE))
      return(predict(m, data = fd$fva)$predictions[, "Yes"])
    }
    if (model_name == "KNN") {
      p <- selected$KNN
      k_use <- min(as.integer(p$k[1]), nrow(fd$str) - 1)
      return(kknn(Result ~ ., train = fd$str, test = fd$sva,
                  k = k_use,
                  distance = as.numeric(p$distance[1]),
                  kernel = as.character(p$kernel[1]))$prob[, "Yes"])
    }
    if (model_name == "SVM") {
      p <- selected$SVM
      set.seed(2000 + fold_id)
      m <- svm(Result ~ ., data = fd$str,
               kernel = "radial",
               cost = as.numeric(p$cost[1]),
               gamma = as.numeric(p$gamma[1]),
               probability = TRUE,
               scale = FALSE)
      return(safe_prob_yes(attr(predict(m, fd$sva, probability = TRUE), "probabilities")))
    }
    if (model_name == "NNet") {
      p <- selected$NNet
      set.seed(3000 + fold_id)
      m <- nnet::nnet(x = fd$Xtr_s, y = fd$ytr,
                      size = as.integer(p$size[1]),
                      decay = as.numeric(p$decay[1]),
                      entropy = TRUE,
                      linout = FALSE,
                      trace = FALSE,
                      maxit = 1000,
                      MaxNWts = 10000)
      return(clip_prob(predict(m, fd$Xva_s, type = "raw")))
    }
    if (model_name == "XGBoost") {
      p <- selected$XGBoost
      spw <- sum(fd$ytr == 0) / sum(fd$ytr == 1)
      params <- list(
        objective = "binary:logistic",
        eval_metric = "auc",
        max_depth = as.integer(p$max_depth[1]),
        eta = as.numeric(p$eta[1]),
        gamma = as.numeric(p$gamma[1]),
        min_child_weight = as.numeric(p$min_child_weight[1]),
        subsample = as.numeric(p$subsample[1]),
        colsample_bytree = as.numeric(p$colsample_bytree[1]),
        reg_lambda = as.numeric(p$lambda[1]),
        reg_alpha = as.numeric(p$alpha[1]),
        scale_pos_weight = spw,
        nthread = 1
      )
      set.seed(4000 + fold_id)
      m <- xgb.train(params = params,
                     data = xgb.DMatrix(fd$Xtr, label = fd$ytr),
                     nrounds = get_selected_nrounds(p),
                     verbose = 0)
      return(predict(m, xgb.DMatrix(fd$Xva)))
    }
    if (model_name == "LightGBM") {
      p <- selected$LightGBM
      params <- list(
        objective = "binary",
        metric = "auc",
        feature_pre_filter = FALSE,
        num_leaves = as.integer(p$num_leaves[1]),
        max_depth = as.integer(p$max_depth[1]),
        learning_rate = as.numeric(p$learning_rate[1]),
        min_data_in_leaf = as.integer(p$min_data_in_leaf[1]),
        lambda_l1 = as.numeric(p$lambda_l1[1]),
        lambda_l2 = as.numeric(p$lambda_l2[1]),
        verbosity = -1
      )
      set.seed(5000 + fold_id)
      m <- lgb.train(params = params,
                     data = lgb.Dataset(fd$Xtr, label = fd$ytr,
                                        params = list(feature_pre_filter = FALSE)),
                     nrounds = get_selected_nrounds(p),
                     verbose = -1)
      return(predict(m, fd$Xva))
    }
    rep(NA_real_, length(fd$yva))
  }
  
  cv_selected_mat <- t(sapply(seq_along(cv_folds), function(i) {
    fd <- cv_folds[[i]]
    out <- setNames(rep(NA_real_, length(model_order)), model_order)
    for (m in model_order) {
      out[m] <- tryCatch({
        pr <- selected_cv_predict_fold(fd, selected, m, i)
        AUC(fd$yva, pr)
      }, error = function(e) NA_real_)
    }
    if (i %% 5 == 0) cat("  Selected-parameter CV completed", i, "/", length(cv_folds), "\n")
    out
  }))
  
  cv_selected_summary <- data.frame(
    Model = colnames(cv_selected_mat),
    Mean_AUC = round(colMeans(cv_selected_mat, na.rm = TRUE), 4),
    SD = round(apply(cv_selected_mat, 2, sd, na.rm = TRUE), 4),
    SE = round(apply(cv_selected_mat, 2, sd, na.rm = TRUE) / sqrt(colSums(!is.na(cv_selected_mat))), 4),
    P2.5 = round(apply(cv_selected_mat, 2, quantile, 0.025, na.rm = TRUE), 4),
    P97.5 = round(apply(cv_selected_mat, 2, quantile, 0.975, na.rm = TRUE), 4),
    N_Folds = colSums(!is.na(cv_selected_mat)),
    row.names = NULL
  )
  cv_selected_summary <- cv_selected_summary[order(-cv_selected_summary$Mean_AUC), ]
  
  write.csv(cv_selected_mat,
            paste0("eight_models_5fold_20repeats_selected_CV_AUC_matrix_", label, "_no_leakage.csv"),
            row.names = FALSE)
  write.csv(cv_selected_summary,
            paste0("eight_models_5fold_20repeats_selected_CV_AUC_summary_", label, "_no_leakage.csv"),
            row.names = FALSE)
  
  cv_selected_long <- data.frame(
    Model = rep(colnames(cv_selected_mat), each = nrow(cv_selected_mat)),
    AUC = as.vector(cv_selected_mat)
  )
  cv_selected_long$Model <- factor(cv_selected_long$Model, levels = cv_selected_summary$Model)
  
  write.csv(cv_selected_long,
            paste0("eight_models_5fold_20repeats_selected_CV_AUC_long_", label, "_no_leakage.csv"),
            row.names = FALSE)
  
  p_cv_selected <- ggplot(cv_selected_long, aes(Model, AUC, fill = Model)) +
    geom_boxplot(alpha = 0.75, width = 0.6, outlier.size = 0.6) +
    scale_fill_manual(values = model_colors) +
    labs(
      title = sprintf("Repeated Stratified Cross-Validation of 8 Models (%d-Fold x %d Repeats)", K_TUNE, R_TUNE),
      y = "Fold AUC",
      x = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x = element_text(angle = 30, hjust = 1)
    )
  
  print(p_cv_selected)
  ggsave(paste0("eight_models_5fold_20repeats_selected_CV_AUC_boxplot_", label, "_no_leakage.pdf"),
         p_cv_selected, width = 9, height = 5)
  
  pairwise_cv_test <- function(m1, m2, mat) {
    x <- mat[, m1]
    y <- mat[, m2]
    ok <- complete.cases(x, y)
    x <- x[ok]
    y <- y[ok]
    d <- x - y
    wt <- tryCatch(wilcox.test(x, y, paired = TRUE, exact = FALSE), error = function(e) NULL)
    data.frame(
      Model_1 = m1,
      Model_2 = m2,
      N_pairs = length(d),
      Mean_AUC_1 = round(mean(x, na.rm = TRUE), 4),
      Mean_AUC_2 = round(mean(y, na.rm = TRUE), 4),
      Delta_Mean_AUC_1minus2 = round(mean(d, na.rm = TRUE), 4),
      SD_Delta = round(sd(d, na.rm = TRUE), 4),
      Median_Delta = round(median(d, na.rm = TRUE), 4),
      P2.5_Delta = round(quantile(d, 0.025, na.rm = TRUE), 4),
      P97.5_Delta = round(quantile(d, 0.975, na.rm = TRUE), 4),
      Pct_Model1_ge_Model2 = round(100 * mean(x >= y, na.rm = TRUE), 1),
      Wilcoxon_p = ifelse(is.null(wt), NA_real_, as.numeric(wt$p.value)),
      row.names = NULL
    )
  }
  
  pair_order <- cv_selected_summary$Model
  comb <- t(combn(pair_order, 2))
  cv_selected_pairwise <- do.call(rbind, apply(comb, 1, function(z) {
    pairwise_cv_test(z[1], z[2], cv_selected_mat)
  }))
  cv_selected_pairwise$Wilcoxon_p_BH <- p.adjust(cv_selected_pairwise$Wilcoxon_p, method = "BH")
  cv_selected_pairwise <- cv_selected_pairwise[order(cv_selected_pairwise$Wilcoxon_p_BH), ]
  
  write.csv(cv_selected_pairwise,
            paste0("eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_", label, "_no_leakage.csv"),
            row.names = FALSE)
  
  cat("\nRefitting final models on full training set and evaluating train/test...\n")
  final_data <- prepare_final_data(train_raw, test_raw, vars)
  final_res <- fit_final_models(final_data, selected, label)
  
  final_auc <- merge(
    final_res$auc_table,
    selected_table[, c("Model", "Mean_AUC", "SD", "P2.5", "P97.5", "Selected_Params")],
    by = "Model",
    all.x = TRUE
  )
  names(final_auc)[names(final_auc) == "Mean_AUC"] <- "TuningCV_Mean_AUC"
  names(final_auc)[names(final_auc) == "SD"] <- "TuningCV_SD"
  names(final_auc)[names(final_auc) == "P2.5"] <- "TuningCV_P2.5"
  names(final_auc)[names(final_auc) == "P97.5"] <- "TuningCV_P97.5"
  final_auc <- final_auc[order(-final_auc$TestAUC), ]
  
  cat("\n===== Final train/test AUC after tuning =====\n")
  print(final_auc, row.names = FALSE)
  
  write.csv(final_auc,
            paste0("eight_models_5fold_20repeats_selected_train_test_AUC_", label, "_no_leakage.csv"),
            row.names = FALSE)
  write.csv(final_res$perf_table,
            paste0("eight_models_5fold_20repeats_selected_train_test_metrics_", label, "_no_leakage.csv"),
            row.names = FALSE)
  
  rocs_tr <- lapply(model_order, function(m) ROC01(final_res$y_train, final_res$probs_train[[m]]))
  rocs_te <- lapply(model_order, function(m) ROC01(final_res$y_test, final_res$probs_test[[m]]))
  names(rocs_tr) <- names(rocs_te) <- model_order
  
  roc_legend_with_ci <- function(rocs, model_order) {
    sapply(model_order, function(m) {
      ci <- as.numeric(pROC::ci.auc(rocs[[m]]))
      sprintf("%s: AUC = %.3f [%.3f-%.3f]",
              m, as.numeric(pROC::auc(rocs[[m]])), ci[1], ci[3])
    })
  }
  
  pdf(paste0("eight_models_5fold_20repeats_selected_train_test_ROC_", label, "_no_leakage.pdf"),
      width = 14, height = 6.2)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.2, 1.2))
  plot(rocs_tr[["LR"]], col = model_colors["LR"], lwd = 2,
       main = "Training ROC Curve",
       xlab = "1 - Specificity", ylab = "Sensitivity",
       legacy.axes = TRUE, cex.axis = 0.8)
  for (m in model_order[-1]) lines(rocs_tr[[m]], col = model_colors[m], lwd = 2)
  legend("bottomright", bty = "n", cex = 0.72,
         col = model_colors[model_order], lwd = 3, seg.len = 2,
         y.intersp = 0.95,
         legend = roc_legend_with_ci(rocs_tr, model_order))
  
  plot(rocs_te[["LR"]], col = model_colors["LR"], lwd = 2,
       main = "Test ROC Curve",
       xlab = "1 - Specificity", ylab = "Sensitivity",
       legacy.axes = TRUE, cex.axis = 0.8)
  for (m in model_order[-1]) lines(rocs_te[[m]], col = model_colors[m], lwd = 2)
  legend("bottomright", bty = "n", cex = 0.72,
         col = model_colors[model_order], lwd = 3, seg.len = 2,
         y.intersp = 0.95,
         legend = roc_legend_with_ci(rocs_te, model_order))
  dev.off()
  
  list(
    selected = selected,
    selected_table = selected_table,
    tuning_all = all_tuning,
    cv_selected = list(
      mat = cv_selected_mat,
      summary = cv_selected_summary,
      pairwise = cv_selected_pairwise
    ),
    final = final_res,
    final_data = final_data,
    final_auc = final_auc
  )
}

# ==============================================================================
# Execute
# ==============================================================================

res_tuned6 <- run_tuned_pipeline(train_raw, test_raw, vars6, "6_predictors")

cat("\n========== Tuning + final train/test evaluation completed ==========\n")
cat("Primary outputs:\n")
cat("  eight_models_5fold_20repeats_selected_hyperparameters_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_full_tuning_results_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_CV_AUC_boxplot_6_predictors_no_leakage.pdf\n")
cat("  eight_models_5fold_20repeats_selected_CV_AUC_summary_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_train_test_AUC_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_train_test_metrics_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_train_test_ROC_6_predictors_no_leakage.pdf\n")



# ==============================================================================
# Output module
#   1) CV AUC boxplot
#   2) Paired CV Wilcoxon tests and BH-adjusted P-value heatmap
#   3) Training/test performance line plot
#   4) Brier-score table
#   5) Calibration curves
#   6) Decision-curve analysis
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DescTools)
  library(rmda)
})

stopifnot(exists("res_tuned6"))
stopifnot(!is.null(res_tuned6$cv_selected))
stopifnot(!is.null(res_tuned6$final))

label <- "6_predictors"

model_order <- c("LR", "DT", "RF", "KNN", "SVM", "NNet", "XGBoost", "LightGBM")

model_colors <- c(
  LR = "red",
  DT = "blue",
  RF = "green",
  KNN = "purple",
  SVM = "orange",
  NNet = "brown",
  XGBoost = "pink",
  LightGBM = "cyan"
)

# ==============================================================================
# 1. CV AUC boxplot
# ==============================================================================

cv_selected_mat <- res_tuned6$cv_selected$mat
cv_selected_summary <- res_tuned6$cv_selected$summary
cv_selected_pairwise <- res_tuned6$cv_selected$pairwise

cv_selected_long <- data.frame(
  Model = rep(colnames(cv_selected_mat), each = nrow(cv_selected_mat)),
  AUC = as.vector(cv_selected_mat)
)

cv_selected_long$Model <- factor(
  cv_selected_long$Model,
  levels = cv_selected_summary$Model
)

write.csv(
  cv_selected_mat,
  paste0("eight_models_5fold_20repeats_selected_CV_AUC_matrix_", label, "_no_leakage.csv"),
  row.names = FALSE
)

write.csv(
  cv_selected_summary,
  paste0("eight_models_5fold_20repeats_selected_CV_AUC_summary_", label, "_no_leakage.csv"),
  row.names = FALSE
)

write.csv(
  cv_selected_long,
  paste0("eight_models_5fold_20repeats_selected_CV_AUC_long_", label, "_no_leakage.csv"),
  row.names = FALSE
)

p_cv_selected <- ggplot(cv_selected_long, aes(Model, AUC, fill = Model)) +
  geom_boxplot(alpha = 0.75, width = 0.6, outlier.size = 0.6) +
  scale_fill_manual(values = model_colors) +
  labs(
    title = sprintf(
      "Repeated Stratified Cross-Validation of 8 Models (%d-Fold x %d Repeats)",
      K_TUNE, R_TUNE
    ),
    y = "Fold AUC",
    x = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

print(p_cv_selected)

ggsave(
  paste0("eight_models_5fold_20repeats_selected_CV_AUC_boxplot_", label, "_no_leakage.pdf"),
  p_cv_selected,
  width = 9,
  height = 5
)

# ==============================================================================
# 2. Paired Wilcoxon tests, BH-adjusted P-value matrix, and heatmap
# ==============================================================================

if (!"Wilcoxon_p_BH" %in% names(cv_selected_pairwise)) {
  cv_selected_pairwise$Wilcoxon_p_BH <- p.adjust(
    cv_selected_pairwise$Wilcoxon_p,
    method = "BH"
  )
}

fmt_p <- function(p) {
  ifelse(
    is.na(p),
    NA,
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

cv_selected_pairwise$Wilcoxon_p_fmt <- fmt_p(cv_selected_pairwise$Wilcoxon_p)
cv_selected_pairwise$Wilcoxon_p_BH_fmt <- fmt_p(cv_selected_pairwise$Wilcoxon_p_BH)

cv_selected_pairwise <- cv_selected_pairwise[
  order(cv_selected_pairwise$Wilcoxon_p_BH),
]

write.csv(
  cv_selected_pairwise,
  paste0("eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_", label, "_no_leakage.csv"),
  row.names = FALSE
)

pair_order <- cv_selected_summary$Model

p_mat <- matrix(
  NA_real_,
  nrow = length(pair_order),
  ncol = length(pair_order),
  dimnames = list(pair_order, pair_order)
)

delta_mat <- matrix(
  NA_real_,
  nrow = length(pair_order),
  ncol = length(pair_order),
  dimnames = list(pair_order, pair_order)
)

for (i in seq_len(nrow(cv_selected_pairwise))) {
  m1 <- cv_selected_pairwise$Model_1[i]
  m2 <- cv_selected_pairwise$Model_2[i]
  
  p_mat[m1, m2] <- cv_selected_pairwise$Wilcoxon_p_BH[i]
  p_mat[m2, m1] <- cv_selected_pairwise$Wilcoxon_p_BH[i]
  
  delta_mat[m1, m2] <- cv_selected_pairwise$Delta_Mean_AUC_1minus2[i]
  delta_mat[m2, m1] <- -cv_selected_pairwise$Delta_Mean_AUC_1minus2[i]
}

diag(p_mat) <- 1
diag(delta_mat) <- 0

write.csv(
  p_mat,
  paste0("eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_p_matrix_", label, "_no_leakage.csv")
)

write.csv(
  delta_mat,
  paste0("eight_models_5fold_20repeats_selected_CV_pairwise_delta_AUC_matrix_", label, "_no_leakage.csv")
)

p_long <- as.data.frame(p_mat)
p_long$Model_1 <- rownames(p_long)

p_long <- tidyr::pivot_longer(
  p_long,
  cols = -Model_1,
  names_to = "Model_2",
  values_to = "BH_adjusted_p"
)

p_long$Model_1 <- factor(p_long$Model_1, levels = pair_order)
p_long$Model_2 <- factor(p_long$Model_2, levels = pair_order)

p_long$Significance <- cut(
  p_long$BH_adjusted_p,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("P < 0.001", "P < 0.01", "P < 0.05", "NS")
)

p_long$Label <- ifelse(
  is.na(p_long$BH_adjusted_p),
  "",
  ifelse(p_long$BH_adjusted_p < 0.001, "<0.001", sprintf("%.3f", p_long$BH_adjusted_p))
)

p_heat <- ggplot(p_long, aes(Model_1, Model_2, fill = Significance)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Label), size = 3) +
  scale_fill_manual(
    values = c(
      "P < 0.001" = "#B2182B",
      "P < 0.01" = "#EF8A62",
      "P < 0.05" = "#FDDBC7",
      "NS" = "grey85"
    ),
    na.value = "white"
  ) +
  labs(
    title = "Pairwise Comparison of 8 Models in Repeated Stratified Cross-Validation",
    subtitle = sprintf(
      "%s: Paired Wilcoxon signed-rank test with BH correction (%d-Fold x %d Repeats)",
      label, K_TUNE, R_TUNE
    ),
    x = NULL,
    y = NULL,
    fill = "Adjusted P value"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

print(p_heat)

ggsave(
  paste0("eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_p_heatmap_", label, "_no_leakage.pdf"),
  p_heat,
  width = 8,
  height = 6
)

# ==============================================================================
# 3. Training/test performance line plot
# ==============================================================================

perf_table <- res_tuned6$final$perf_table

metric_order <- c("Accuracy", "Sensitivity", "Specificity", "PPV", "NPV", "F1_Score")

perf_long <- perf_table %>%
  tidyr::pivot_longer(
    cols = all_of(metric_order),
    names_to = "Metric",
    values_to = "Value"
  )

perf_long$Model <- factor(perf_long$Model, levels = model_order)
perf_long$Metric <- factor(perf_long$Metric, levels = metric_order)
perf_long$Set <- factor(perf_long$Set, levels = c("Training", "Test"))

p_perf <- ggplot(perf_long, aes(Metric, Value, group = Model, color = Model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ Set, nrow = 1) +
  scale_color_manual(values = model_colors) +
  scale_y_continuous(limits = c(0.45, 1.0), breaks = seq(0.5, 1.0, 0.1)) +
  labs(
    title = "Performance Metrics of 8 Models",
    x = NULL,
    y = "Performance Value",
    color = "Model"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(face = "bold", size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.key.height = grid::unit(2, "mm")
  )

print(p_perf)

ggsave(
  paste0("performance_line_plot_train_test_5fold_20repeats_selected_", label, "_no_leakage.pdf"),
  p_perf,
  width = 10,
  height = 5.5
)

# ==============================================================================
# 4. Brier-score table and calibration-curve data
# ==============================================================================

brier_boot_ci <- function(actual, predicted, R = 1000, conf_level = 0.95) {
  actual <- as.numeric(actual)
  predicted <- as.numeric(predicted)
  ok <- is.finite(predicted) & !is.na(actual)
  actual <- actual[ok]
  predicted <- predicted[ok]
  
  brier <- DescTools::BrierScore(actual, predicted)
  
  if (length(actual) < 5) {
    return(data.frame(
      Brier = brier,
      Brier_low = NA_real_,
      Brier_high = NA_real_
    ))
  }
  
  set.seed(2024)
  boot_vals <- replicate(R, {
    idx <- sample(seq_along(actual), replace = TRUE)
    DescTools::BrierScore(actual[idx], predicted[idx])
  })
  
  ci <- quantile(
    boot_vals,
    probs = c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2),
    na.rm = TRUE
  )
  
  data.frame(
    Brier = brier,
    Brier_low = as.numeric(ci[1]),
    Brier_high = as.numeric(ci[2])
  )
}

build_brier_table <- function(probs, y01, set_name) {
  out <- do.call(rbind, lapply(model_order, function(m) {
    cbind(
      Set = set_name,
      Model = m,
      brier_boot_ci(y01, probs[[m]], R = 1000)
    )
  }))
  
  out$Brier_Label <- sprintf(
    "%s: B=%.3f [%.3f-%.3f]",
    out$Model,
    out$Brier,
    out$Brier_low,
    out$Brier_high
  )
  
  out
}

brier_train <- build_brier_table(
  res_tuned6$final$probs_train,
  res_tuned6$final$y_train,
  "Training"
)

brier_test <- build_brier_table(
  res_tuned6$final$probs_test,
  res_tuned6$final$y_test,
  "Test"
)

brier_table <- rbind(brier_train, brier_test)

brier_table[, c("Brier", "Brier_low", "Brier_high")] <- round(
  brier_table[, c("Brier", "Brier_low", "Brier_high")],
  4
)

write.csv(
  brier_table,
  paste0("Brier_train_test_5fold_20repeats_selected_", label, "_no_leakage.csv"),
  row.names = FALSE
)

build_calibration_raw_data <- function(probs, y01, set_name) {
  do.call(rbind, lapply(model_order, function(m) {
    df <- data.frame(
      Set = set_name,
      Model = m,
      Probability = as.numeric(probs[[m]]),
      Actual = as.numeric(y01)
    )
    df[is.finite(df$Probability) & !is.na(df$Actual), , drop = FALSE]
  }))
}

cal_train <- build_calibration_raw_data(
  res_tuned6$final$probs_train,
  res_tuned6$final$y_train,
  "Training"
)

cal_test <- build_calibration_raw_data(
  res_tuned6$final$probs_test,
  res_tuned6$final$y_test,
  "Test"
)

cal_all <- rbind(cal_train, cal_test)

cal_all <- cal_all %>%
  left_join(
    brier_table[, c("Set", "Model", "Brier_Label")],
    by = c("Set", "Model")
  )

cal_all$Model <- factor(cal_all$Model, levels = model_order)
cal_all$Brier_Label <- factor(
  cal_all$Brier_Label,
  levels = unlist(lapply(c("Training", "Test"), function(s) {
    brier_table$Brier_Label[brier_table$Set == s]
  }))
)

plot_calibration_one_set <- function(cal_df, set_name) {
  df <- cal_df %>% filter(Set == set_name)
  
  legend_levels <- brier_table$Brier_Label[brier_table$Set == set_name]
  color_values <- model_colors[brier_table$Model[brier_table$Set == set_name]]
  names(color_values) <- legend_levels
  
  p <- ggplot(df, aes(Probability, Actual, color = Brier_Label)) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      linewidth = 1,
      span = 0.75
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "black",
      linewidth = 0.8
    ) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
    scale_color_manual(values = color_values, drop = FALSE) +
    labs(
      title = paste0(set_name, " Calibration Curve"),
      x = "Predicted Probability",
      y = "Observed Proportion",
      color = "Model (Brier [95% CI])"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      legend.position = c(0.99, 0.02),
      legend.justification = c(1, 0),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 10, face = "bold"),
      axis.line = element_line(color = "black")
    )
  
  p
}

p_cal_train <- plot_calibration_one_set(cal_all, "Training")
p_cal_test <- plot_calibration_one_set(cal_all, "Test")

print(p_cal_train)
print(p_cal_test)

ggsave(
  paste0("calibration_Brier_training_5fold_20repeats_selected_", label, "_no_leakage.pdf"),
  p_cal_train,
  width = 8,
  height = 6
)

ggsave(
  paste0("calibration_Brier_test_5fold_20repeats_selected_", label, "_no_leakage.pdf"),
  p_cal_test,
  width = 8,
  height = 6
)

# Combined training and test calibration curves, side by side
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("The patchwork package is required: install.packages('patchwork')")
}
library(patchwork)

p_cal_train_side <- p_cal_train +
  ggtitle("Training Calibration Curve") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "bottom"
  )

p_cal_test_side <- p_cal_test +
  ggtitle("Test Calibration Curve") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "bottom"
  )

p_cal_combined <- p_cal_train_side + p_cal_test_side +
  plot_layout(ncol = 2)

ggsave(
  filename = paste0("calibration_Brier_train_test_5fold_20repeats_selected_", label, "_no_leakage.pdf"),
  plot = p_cal_combined,
  width = 16,
  height = 7,
  device = "pdf"
)

# ==============================================================================
# 5. Decision-curve analysis
# ==============================================================================

make_dca_data <- function(probs, y01) {
  data.frame(
    Result = as.numeric(y01),
    LR = as.numeric(probs$LR),
    DT = as.numeric(probs$DT),
    RF = as.numeric(probs$RF),
    KNN = as.numeric(probs$KNN),
    SVM = as.numeric(probs$SVM),
    NNet = as.numeric(probs$NNet),
    XGBoost = as.numeric(probs$XGBoost),
    LightGBM = as.numeric(probs$LightGBM)
  )
}

dca_train_data <- make_dca_data(
  res_tuned6$final$probs_train,
  res_tuned6$final$y_train
)

dca_test_data <- make_dca_data(
  res_tuned6$final$probs_test,
  res_tuned6$final$y_test
)

make_dca_list <- function(dca_data) {
  lapply(model_order, function(m) {
    rmda::decision_curve(
      as.formula(paste0("Result ~ ", m)),
      data = dca_data,
      family = binomial(link = "logit"),
      thresholds = seq(0, 0.8, 0.05),
      confidence.intervals = FALSE,
      bootstraps = 10
    )
  })
}

dca_train <- make_dca_list(dca_train_data)
dca_test <- make_dca_list(dca_test_data)

add_dca_legend <- function() {
  legend(
    "bottomleft",
    legend = model_order,
    col = model_colors[model_order],
    lwd = 2,
    cex = 0.75,
    bty = "n",
    y.intersp = 0.82,
    x.intersp = 0.55,
    inset = c(0.02, 0.08)
  )
}

pdf(
  paste0("DCA_train_test_5fold_20repeats_selected_", label, "_no_leakage.pdf"),
  width = 12,
  height = 5.5
)

par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.2, 1.2))

rmda::plot_decision_curve(
  dca_train,
  curve.names = model_order,
  col = model_colors[model_order],
  lwd = 2,
  confidence.intervals = FALSE,
  legend.position = "none"
)
title(main = "Training DCA Curve", line = 1, font.main = 2)
add_dca_legend()

rmda::plot_decision_curve(
  dca_test,
  curve.names = model_order,
  col = model_colors[model_order],
  lwd = 2,
  confidence.intervals = FALSE,
  legend.position = "none"
)
title(main = "Test DCA Curve", line = 1, font.main = 2)
add_dca_legend()

dev.off()

# ==============================================================================
# 6. Complete output list
# ==============================================================================

cat("\n========== Tuning + final train/test evaluation completed ==========\n")
cat("Primary outputs:\n")
cat("  eight_models_5fold_20repeats_selected_hyperparameters_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_full_tuning_results_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_CV_AUC_boxplot_6_predictors_no_leakage.pdf\n")
cat("  eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_CV_pairwise_Wilcoxon_BH_p_heatmap_6_predictors_no_leakage.pdf\n")
cat("  eight_models_5fold_20repeats_selected_train_test_AUC_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_train_test_metrics_6_predictors_no_leakage.csv\n")
cat("  eight_models_5fold_20repeats_selected_train_test_ROC_6_predictors_no_leakage.pdf\n")
cat("  performance_line_plot_train_test_5fold_20repeats_selected_6_predictors_no_leakage.pdf\n")
cat("  Brier_train_test_5fold_20repeats_selected_6_predictors_no_leakage.csv\n")
cat("  calibration_Brier_training_5fold_20repeats_selected_6_predictors_no_leakage.pdf\n")
cat("  calibration_Brier_test_5fold_20repeats_selected_6_predictors_no_leakage.pdf\n")
cat("  calibration_Brier_train_test_5fold_20repeats_selected_6_predictors_no_leakage.pdf\n")
cat("  DCA_train_test_5fold_20repeats_selected_6_predictors_no_leakage.pdf\n")
