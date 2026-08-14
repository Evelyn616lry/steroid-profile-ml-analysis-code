required_packages <- c(
  "caret", "pROC", "dplyr", "tidyr", "ggplot2", "rpart", "ranger",
  "xgboost", "lightgbm", "kknn", "e1071", "nnet", "DescTools", "rmda",
  "ipred", "patchwork"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) == 0) {
  message("All required R packages are already installed.")
} else {
  message("Installing missing packages: ", paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

still_missing <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(still_missing)) {
  stop(
    "Packages still unavailable: ", paste(still_missing, collapse = ", "),
    ". LightGBM may require platform-specific installation; see its official documentation."
  )
}

