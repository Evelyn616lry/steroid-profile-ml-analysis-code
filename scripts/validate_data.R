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

expected_columns <- c(
  "Result", "AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB",
  "A18OH11DOX", "Corticosterone", "Deoxycorticosterone", "A17OHP",
  "Deoxycortisol", "Cortisol", "Cortisone", "A18OHF", "A18OXOF", "DHEAS",
  "Androstenedione", "T", "P", "E2", "LH", "FSH", "PRL", "AngII",
  "Renin", "ACTH", "NMN", "MN"
)

stopifnot(file.exists(data_file))
data <- read.csv(data_file, fileEncoding = "UTF-8", check.names = FALSE)

if (!identical(names(data), expected_columns)) {
  stop("Column names or order do not match the documented schema.")
}
if (nrow(data) < 120) stop("At least 120 rows are needed for the supplied KNN grid.")
if (anyDuplicated(data)) stop("Duplicate complete rows were detected.")
if (!identical(sort(unique(data$Result)), c(0L, 1L))) {
  stop("Result must contain both binary levels 0 and 1.")
}
if (!all(na.omit(data$Gender) %in% c(0, 1))) stop("Gender must be coded 0/1.")
selected_predictors <- c(
  "A18OHF", "A18OHB", "Cortisone", "A18OH11DOX", "A18OXOF", "T"
)
if (!all(vapply(data[selected_predictors], is.numeric, logical(1)))) {
  stop("All six selected predictors must be numeric.")
}
if (any(vapply(data[selected_predictors], function(x) all(is.na(x)), logical(1)))) {
  stop("A selected predictor contains no observed values.")
}

cat("Synthetic data validation passed.\n")
cat("Rows:", nrow(data), "\n")
cat("Columns:", ncol(data), "\n")
cat("Outcome prevalence:", sprintf("%.3f", mean(data$Result == 1)), "\n")
cat("Missing values in selected predictors:\n")
print(colSums(is.na(data[selected_predictors])))
