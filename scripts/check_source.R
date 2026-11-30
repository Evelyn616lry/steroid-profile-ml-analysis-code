files <- list.files(c("analysis", "scripts", "config"), pattern = "\\.[Rr]$", full.names = TRUE, recursive = TRUE)
stopifnot(length(files) >= 20L)
for (path in files) parse(file = path, encoding = "UTF-8")
message("R syntax checks passed for ", length(files), " files.")
selection <- read.csv("config/manuscript_algorithms.csv")
stopifnot(sum(selection$include_in_manuscript) == 17L,
          selection$include_in_manuscript[selection$model == "CatBoost"] == 1L,
          selection$include_in_manuscript[selection$model == "GaussianProcess"] == 0L)
