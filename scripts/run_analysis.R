args <- commandArgs(trailingOnly = TRUE)
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_dir <- normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."))
if (!length(args) || identical(args, "--demo")) {
  source(file.path(repo_dir, "scripts", "smoke_test.R"), encoding = "UTF-8")
  quit(status = 0)
}
value <- function(flag) {
  position <- match(flag, args)
  if (is.na(position) || position == length(args)) stop("Supply ", flag, " and its value.")
  args[position + 1L]
}
stage <- value("--stage")
stages <- c(
  "feature-selection" = "01_feature_selection.R", development = "02_development_18models.R",
  baseline = "03_baseline_table.R", distributions = "04_predictor_distributions.R",
  vif = "05_multicollinearity.R", performance = "06_tabpfn_performance.R",
  subgroups = "07_subgroup_performance.R", shap = "08_shap.R",
  "shap-interactions" = "09_shap_interactions.R", pdp = "10_partial_dependence.R",
  "pdp-3d" = "11_partial_dependence_3d.R", bootstrap = "12_prospective_bootstrap.R",
  individual = "13_individual_predictions.R", sensitivity = "14_imputation_sensitivity.R",
  "internal-bootstrap" = "15_bootstrap_internal_validation.R",
  "pdp-outcomes" = "16_pdp_outcome_overlay.R", "stratum-ci" = "17_stratum_wilson_intervals.R"
)
if (!stage %in% c(names(stages), "manuscript-export")) stop("Unknown analysis stage: ", stage)
config_path <- normalizePath(value("--config"), mustWork = TRUE)
cfg <- source(config_path, local = new.env(parent = globalenv()), encoding = "UTF-8")$value
if (!is.list(cfg)) stop("The configuration file must return a named list.")
defaults <- list(workspace = file.path(repo_dir, "outputs", "study"),
                 development_csv = "", prospective_csv = "", main_rds = "",
                 model_dir = "", shap_rds = "", bootstrap_rds = "", python = "",
                 options = list(), stage_options = list())
cfg <- modifyList(defaults, cfg, keep.null = TRUE)
dir.create(cfg$workspace, recursive = TRUE, showWarnings = FALSE)
cfg$workspace <- normalizePath(cfg$workspace)
Sys.setenv(PA_WORK_DIR = cfg$workspace)
opts <- list(
  pa17.input = cfg$development_csv, pa17.prospective = cfg$prospective_csv,
  pa17.output = cfg$workspace, pa17.primary_model = "TabPFN",
  pa.fs.source = cfg$development_csv,
  pa.fs.output = file.path(cfg$workspace, "feature_selection"),
  pa.eda.work_dir = cfg$workspace, pa.eda.development_file = cfg$development_csv,
  pa.eda.prospective_file = cfg$prospective_csv,
  pa.table1.development = cfg$development_csv, pa.table1.prospective = cfg$prospective_csv,
  pa.vif.input = cfg$development_csv,
  pa.tabpfn3.input = cfg$main_rds, pa.tabpfn3.pro_csv = cfg$prospective_csv,
  pa.tabpfnsg.cohort_input = cfg$main_rds, pa.tabpfnsg.pro_csv = cfg$prospective_csv,
  pa.tabshap.results_rds = cfg$main_rds, pa.tabshap.model_dir = cfg$model_dir,
  pa.tabshap.python = cfg$python, pa.tabshap.background = FALSE,
  pa.tabpdp.results_rds = cfg$main_rds, pa.tabpdp.model_dir = cfg$model_dir,
  pa.tabpdp.python = cfg$python, pa.tabpdp.background = FALSE,
  pa.pros.results_rds = cfg$main_rds, pa.pros.shap_rds = cfg$shap_rds,
  pa.pros.boot_rds = cfg$bootstrap_rds, pa.pros.pro_csv = cfg$prospective_csv,
  pa.pros.background = FALSE, pa.pros.B = 2000L,
  pa.tabboot.results_rds = cfg$main_rds, pa.tabboot.model_dir = cfg$model_dir,
  pa.tabboot.python = cfg$python, pa.tabboot.background = FALSE,
  si.work_dir = cfg$workspace, si.main_rds = cfg$main_rds,
  si.pro_csv = cfg$prospective_csv, si.noimp_dir = dirname(cfg$development_csv),
  si.boot_script = file.path(repo_dir, "analysis", "12_prospective_bootstrap.R"),
  si.python = cfg$python, si.background = FALSE,
  si.methods = c("native", "bag", "median", "knn", "mice", "rf")
)
opts <- opts[!vapply(opts, function(x) is.character(x) && length(x) == 1L && !nzchar(x), logical(1))]
options(modifyList(opts, cfg$options, keep.null = TRUE))
if (!is.null(cfg$stage_options[[stage]])) options(cfg$stage_options[[stage]])
source(file.path(repo_dir, "scripts", "export_manuscript_results.R"))
if (stage == "manuscript-export") {
  if (!file.exists(cfg$main_rds)) stop("Supply the existing 18-algorithm main_rds.")
  export_manuscript_results(cfg$main_rds, file.path(cfg$workspace, "manuscript_17algorithms"), repo_dir)
  quit(status = 0)
}
analysis_file <- file.path(repo_dir, "analysis", stages[[stage]])
if (stage == "individual") {
  options(pa.ind.autorun = FALSE)
  source(analysis_file, encoding = "UTF-8")
  individual_cfg <- modifyList(PA_V9_CONFIG, list(
    work_dir = cfg$workspace, main_rds = cfg$main_rds, boot_rds = cfg$bootstrap_rds,
    shap_rds = cfg$shap_rds, dev_csv = cfg$development_csv, pro_csv = cfg$prospective_csv))
  PA_PROS_INDIVIDUAL <- pa_run_v9(individual_cfg)
} else {
  source(analysis_file, encoding = "UTF-8")
  if (stage == "development") {
    export_manuscript_results(PA17_RESULTS, file.path(cfg$workspace, "manuscript_17algorithms"), repo_dir)
  }
}
