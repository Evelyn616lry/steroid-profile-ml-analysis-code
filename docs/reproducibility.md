# Reproducing the study analyses

The study team ran the 18-algorithm extension and selected 17 algorithms
for the manuscript presentation, excluding GaussianProcess. The original
18-algorithm implementation remains in `analysis/02_development_18models.R`.
`config/manuscript_algorithms.csv` specifies the presentation set.
`scripts/export_manuscript_results.R` filters existing saved tables to that
set and preserves the saved probabilities, thresholds, hyperparameters,
and performance values.

Source provenance and SHA-256 checksums are recorded in
`analysis/source_inventory.csv`. The public copies replace the original
workstation root with `PA_WORK_DIR`. Algorithm implementations, random
seeds, hyperparameter grids, audit checks, and inferential calculations
remain in their supplied source form.

The main source contains both feature-selection preprocessing and model
preprocessing implementations. Its per-fold fallback imputation and the
study's already completed primary input table are distinct inputs to the
analysis. The primary study bagged-tree processing and the alternatives
used in the sensitivity analysis are also exposed in the corresponding
source functions. Matching the archived primary analysis requires its
completed input table, saved split, run configuration, and fitted
preprocessing objects. Training cross-validation performance is conditional
on the selected panel and the completed analysis inputs.

## Local study configuration

Copy `config/study.example.R` to `config/study.local.R` and fill its local
file paths or set the listed environment variables. `development_csv`
supplies the development table appropriate to the selected stage. For the
imputation sensitivity stage, it points to the raw incomplete table named
`Training_Test_196+84_280_NoImputation.csv`, as required by the original
sensitivity source. `prospective_csv` supplies the complete 58-patient
prospective table. The sensitivity source checks the 30 events and the
permitted outcome-label corrections recorded in the study.

`main_rds` is the archived full study result. `model_dir` contains the
matching model bundles and native files. `shap_rds` and `bootstrap_rds`
identify the matching SHAP result and prospective bootstrap cache.
Fitted TabPFN artifacts contain the labeled training context, so access
follows the study's participant-data governance.

Run an individual stage from the repository root

```bash
Rscript scripts/run_analysis.R --stage feature-selection --config config/study.local.R
Rscript scripts/run_analysis.R --stage development --config config/study.local.R
Rscript scripts/run_analysis.R --stage shap --config config/study.local.R
Rscript scripts/run_analysis.R --stage bootstrap --config config/study.local.R
Rscript scripts/run_analysis.R --stage individual --config config/study.local.R
Rscript scripts/run_analysis.R --stage sensitivity --config config/study.local.R
Rscript scripts/run_analysis.R --stage manuscript-export --config config/study.local.R
```

Available stages also include baseline, distributions, vif, performance,
subgroups, shap-interactions, pdp, pdp-3d, internal-bootstrap, pdp-outcomes,
and stratum-ci. Each original script documents its complete option names
and required intermediate files. Additional settings go in `options` or
`stage_options` in the local configuration.

The prospective bootstrap source defaults to replotting the saved cache.
Set `pa.pros.mode = "compute"` in its stage options to generate the
2,000-bootstrap result. PDP follow-up and interaction plots require their
preceding SHAP or PDP result files, whose paths are specified with the
options documented in those source headers.

## Missing-data sensitivity

The release entry point selects the manuscript methods through
`si.methods = c("native", "bag", "median", "knn", "mice", "rf")`.
The original v6 source also retains A9-A12 exploratory methods. The
prospective inputs remain complete across all methods, while changes to
development preprocessing can alter the fitted training context.

## Environment and validation scope

Install R dependencies using `scripts/install_packages.R`. The pinned
Python packages from the original development source are listed in
`environment/requirements-study.txt`. R 4.5.2 and the TabPFN V2 checkpoint
with `tabpfn == 9.1.0` identify the principal study environment. Each full
source writes its own software versions and session information when run.
The earlier eight-algorithm environment record is retained under its
explicit legacy filename.

Automated checks parse the released R scripts, validate the artificial
cohort schema, and exercise the quick seven-steroid logistic example.
The complete 18-model 5-fold by 20-repeat training, 2,000-model bootstrap,
and restricted-data manuscript estimates require the study artifacts and
their original runtime. The original model freeze and validation chronology apply to the
archived study artifacts.
