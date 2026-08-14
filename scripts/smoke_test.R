suppressPackageStartupMessages({
  library(caret)
  library(pROC)
})

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  normalizePath(getwd())
}

repo_dir <- normalizePath(file.path(resolve_script_dir(), ".."), mustWork = TRUE)
data_file <- file.path(repo_dir, "data", "synthetic_sample_data.csv")
raw <- read.csv(data_file, fileEncoding = "UTF-8", check.names = FALSE)

raw$Result <- factor(ifelse(raw$Result == 1, "Yes", "No"), levels = c("No", "Yes"))
raw$Gender <- factor(ifelse(raw$Gender == 1, "Male", "Female"), levels = c("Female", "Male"))

candidate <- setdiff(names(raw), "Result")
selected <- c("A18OHF", "A18OHB", "Cortisone", "A18OH11DOX", "A18OXOF", "T")

numeric_predictors <- function(data) {
  output <- data[, candidate, drop = FALSE]
  output$Gender <- ifelse(data$Gender == "Male", 1L, 0L)
  output[] <- lapply(output, function(value) as.numeric(as.character(value)))
  output
}

set.seed(52)
training_index <- createDataPartition(raw$Result, p = 0.70, list = FALSE)
training_raw <- raw[training_index, , drop = FALSE]
test_raw <- raw[-training_index, , drop = FALSE]

imputer <- preProcess(numeric_predictors(training_raw), method = "bagImpute")
training_x <- predict(imputer, numeric_predictors(training_raw))
test_x <- predict(imputer, numeric_predictors(test_raw))

training_data <- data.frame(
  Result = training_raw$Result,
  training_x[, selected, drop = FALSE],
  check.names = FALSE
)
test_data <- data.frame(
  Result = test_raw$Result,
  test_x[, selected, drop = FALSE],
  check.names = FALSE
)

stopifnot(sum(is.na(training_data)) == 0, sum(is.na(test_data)) == 0)
model <- glm(Result ~ ., data = training_data, family = binomial())
probability <- predict(model, newdata = test_data, type = "response")
stopifnot(length(probability) == nrow(test_data), all(is.finite(probability)))

auc <- as.numeric(
  pROC::auc(
    pROC::roc(test_data$Result, probability, levels = c("No", "Yes"), quiet = TRUE)
  )
)

cat("Smoke test passed.\n")
cat("Training rows:", nrow(training_data), "\n")
cat("Test rows:", nrow(test_data), "\n")
cat("Demonstration test AUC:", sprintf("%.3f", auc), "\n")
cat("This AUC is based on synthetic data and is not a manuscript result.\n")
