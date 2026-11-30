packages <- c("caret", "ipred", "rpart", "ranger", "pROC", "glmnet", "GA", "Boruta",
              "ggplot2", "dplyr", "tidyr", "ggridges", "VennDiagram", "e1071", "nnet", "kknn",
              "xgboost", "lightgbm", "mgcv", "reticulate", "jsonlite", "flextable", "officer",
              "patchwork", "ggrepel", "mice", "missRanger", "RANN", "car", "detectseparation",
              "DescTools", "rmda", "readxl", "plotly", "htmlwidgets", "scales", "viridisLite")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
unavailable <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(unavailable)) stop("Packages requiring installation: ", paste(unavailable, collapse = ", "))
