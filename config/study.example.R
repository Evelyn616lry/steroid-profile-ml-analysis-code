# Set these environment variables to your authorized local study files.
# Additional original-script settings can be passed through options/stage_options.
list(
  workspace = Sys.getenv("PA_WORK_DIR", file.path("outputs", "study")),
  development_csv = Sys.getenv("PA_DEVELOPMENT_CSV", ""),
  prospective_csv = Sys.getenv("PA_PROSPECTIVE_CSV", ""),
  main_rds = Sys.getenv("PA_MAIN_RDS", ""),
  model_dir = Sys.getenv("PA_MODEL_DIR", ""),
  shap_rds = Sys.getenv("PA_SHAP_RDS", ""),
  bootstrap_rds = Sys.getenv("PA_BOOTSTRAP_RDS", ""),
  python = Sys.getenv("RETICULATE_PYTHON", ""),
  options = list(),
  stage_options = list(
    # Set pa.pros.mode to "compute" to create the 2,000-bootstrap cache.
    bootstrap = list(pa.pros.mode = "replot"),
    sensitivity = list(si.n_boot = 2000L)
  )
)
