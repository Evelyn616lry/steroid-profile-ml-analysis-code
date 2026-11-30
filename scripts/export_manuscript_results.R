export_manuscript_results <- function(results, output_dir, repo_dir) {
  if (is.character(results)) results <- readRDS(results)
  selection <- read.csv(file.path(repo_dir, "config", "manuscript_algorithms.csv"))
  models <- selection$model[selection$include_in_manuscript == 1L]
  stopifnot(length(models) == 17L, !anyDuplicated(models))
  if (!is.data.frame(results$predictions)) stop("The study results object requires a predictions table.")
  missing_models <- setdiff(models, unique(results$predictions$Model))
  if (length(missing_models)) stop("Missing model results: ", paste(missing_models, collapse = ", "))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  fields <- c("predictions", "metrics", "parameters", "thresholds", "AB_scores",
              "cv_predictions", "prospective_predictions", "implementation_versions")
  for (name in fields) {
    table <- results[[name]]
    if (!is.data.frame(table) || !"Model" %in% names(table)) next
    table <- table[table$Model %in% models, , drop = FALSE]
    table <- table[order(match(table$Model, models)), , drop = FALSE]
    write.csv(table, file.path(output_dir, paste0(name, "_17algorithms.csv")), row.names = FALSE)
  }
  write.csv(selection, file.path(output_dir, "algorithm_inclusion.csv"), row.names = FALSE)
  message("Exported the 17 manuscript algorithms from the existing 18-algorithm results.")
  invisible(output_dir)
}
