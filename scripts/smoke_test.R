file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_dir <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."))
source(file.path(repo_dir, "scripts", "validate_data.R"), encoding = "UTF-8")
training <- synthetic[synthetic$Cohort == "Training", c("Result", selected), drop = FALSE]
training <- training[complete.cases(training), , drop = FALSE]
prospective <- synthetic[synthetic$Cohort == "Prospective", c("Result", selected), drop = FALSE]
training[selected] <- lapply(training[selected], log)
prospective[selected] <- lapply(prospective[selected], log)
fit <- glm(Result ~ ., data = training, family = binomial())
probability <- predict(fit, newdata = prospective, type = "response")
stopifnot(length(probability) == 58L, all(is.finite(probability)),
          all(probability >= 0 & probability <= 1))
out <- file.path(repo_dir, "outputs", "demo")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(SampleID = synthetic$SampleID[synthetic$Cohort == "Prospective"],
                     Actual = prospective$Result, Probability = probability),
          file.path(out, "synthetic_prospective_predictions.csv"), row.names = FALSE)
message("Seven-steroid synthetic demonstration passed using a complete-case logistic model.")
message("The study TabPFN workflow is implemented in analysis/02_development_18models.R.")
source(file.path(repo_dir, "scripts", "export_manuscript_results.R"))
algorithms <- read.csv(file.path(repo_dir, "config", "manuscript_algorithms.csv"))
mock <- list(predictions = data.frame(Model = algorithms$model, Probability = 0.5))
test_output <- tempfile("manuscript_export_")
export_manuscript_results(mock, test_output, repo_dir)
exported <- read.csv(file.path(test_output, "predictions_17algorithms.csv"))
stopifnot(nrow(exported) == 17L, "CatBoost" %in% exported$Model,
          !"GaussianProcess" %in% exported$Model)
unlink(test_output, recursive = TRUE)
