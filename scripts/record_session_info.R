resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  normalizePath(getwd())
}

repo_dir <- normalizePath(file.path(resolve_script_dir(), ".."), mustWork = TRUE)
packages <- c(
  "caret", "pROC", "dplyr", "tidyr", "ggplot2", "rpart", "ranger",
  "xgboost", "lightgbm", "kknn", "e1071", "nnet", "DescTools", "rmda",
  "ipred", "patchwork"
)

lines <- c(
  capture.output(sessionInfo()),
  "",
  "Package versions:",
  vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
      paste0(package, " ", as.character(utils::packageVersion(package)))
    } else {
      paste0(package, " NOT INSTALLED")
    }
  }, character(1))
)

writeLines(lines, file.path(repo_dir, "sessionInfo.txt"), useBytes = TRUE)
cat("Wrote", file.path(repo_dir, "sessionInfo.txt"), "\n")

