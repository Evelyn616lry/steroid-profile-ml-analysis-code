file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_dir <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."))
synthetic <- read.csv(file.path(repo_dir, "data", "synthetic_sample_data.csv"), check.names = FALSE)
predictors <- c("AGE", "Gender", "BMI", "SBP", "DBP", "ALDO", "A18OHB", "A18OH11DOX",
                "Corticosterone", "Deoxycorticosterone", "A17OHP", "Deoxycortisol", "Cortisol",
                "Cortisone", "A18OHF", "A18OXOF", "DHEAS", "Androstenedione", "T", "P", "E2",
                "LH", "FSH", "PRL", "AngII", "Renin", "ACTH", "NMN", "MN")
selected <- c("A18OHB", "A18OH11DOX", "Cortisone", "A18OHF", "A18OXOF", "Androstenedione", "T")
expected <- c("SampleID", "Cohort", "Result", predictors, "KCNJ5", "AVS")
stopifnot(identical(names(synthetic), expected), nrow(synthetic) == 338L,
          !anyDuplicated(synthetic$SampleID), !anyDuplicated(synthetic),
          all(synthetic$Result %in% 0:1), all(synthetic$Gender %in% 0:1),
          sum(synthetic$Cohort == "Training") == 196L,
          sum(synthetic$Cohort == "Validation") == 84L,
          sum(synthetic$Cohort == "Prospective") == 58L,
          sum(is.na(synthetic[predictors])) == 172L)
prospective <- synthetic[synthetic$Cohort == "Prospective", , drop = FALSE]
stopifnot(!anyNA(prospective[predictors]))
for (name in setdiff(predictors, c("AGE", "Gender", "BMI", "SBP", "DBP"))) {
  stopifnot(all(na.omit(synthetic[[name]]) > 0))
}
stopifnot(length(selected) == 7L, all(c("A18OHB", "Androstenedione") %in% selected))
message("Synthetic cohort schema and missingness checks passed.")
