# Steroid profile machine learning in primary aldosteronism

Analysis code for predicting complete clinical and biochemical success
according to PASO criteria after unilateral adrenalectomy at Ruijin
Hospital. The model uses seven preoperative steroids, including
androstenedione, with development and internal validation cohorts of
196 and 84 patients and a same-center prospective cohort of 58 patients.

This release collects the supplied study source scripts for preprocessing,
29-candidate feature selection, model development, validation, subgroup
analyses, SHAP explanations, partial dependence, bootstrap uncertainty,
applicability assessment, and missing-data sensitivity analyses.
`analysis/source_inventory.csv` records source provenance and checksums.

## Algorithms

The actual development script ran 18 algorithms. The manuscript presents
TabPFN, SVM, LR, LASSO, NNet, XGBoost, TabM, ElasticNet, GAM, RF, EBM,
NaiveBayes, LightGBM, CatBoost, KNN, AdaBoost, and DT. GaussianProcess
remains in the original extension. The presentation export uses the
inclusion flags in `config/manuscript_algorithms.csv` to select the 17
manuscript algorithms from the saved results.

## Quick example

The artificial example contains all 29 candidate predictors, the seven
final steroid inputs, and the AVS and KCNJ5 subgroup fields. It is generated
from an independent seed without participant inputs. The prospective
example has complete measurements. See `data/README.md` for its schema
and generation details.

With Python 3 and R installed, run from the repository root

```bash
python scripts/generate_synthetic_sample.py
Rscript scripts/check_source.R
Rscript scripts/validate_data.R
Rscript scripts/run_analysis.R --demo
```

The quick example uses a complete-case logistic model and writes its
artificial prospective probabilities to `outputs/demo/`. The original
TabPFN analysis and 18-model comparison have their own study entry points.

## Study workflow

The original study scripts are in `analysis/`. Install R dependencies with
`Rscript scripts/install_packages.R` and configure the matching Python
environment using `environment/requirements-study.txt`. Copy
`config/study.example.R` to `config/study.local.R` and provide authorized
local input and artifact paths. Then run individual stages

```bash
Rscript scripts/run_analysis.R --stage development --config config/study.local.R
Rscript scripts/run_analysis.R --stage sensitivity --config config/study.local.R
Rscript scripts/run_analysis.R --stage manuscript-export --config config/study.local.R
```

The full dependency order, stage names, original option interfaces, and
validation scope are described in [the reproduction guide](docs/reproducibility.md).

## Data and code availability

The clinical and steroid datasets are available from the corresponding
author subject to the institutional data-use approval described in the
manuscript. Reproducing its numerical estimates requires the authorized
study data and matching frozen artifacts. The included artificial data
support inspection of the expected schema and a short executable example.

All code for data preprocessing, feature selection, model development,
validation, and sensitivity analyses, together with a synthetic example
dataset, is publicly available at
https://github.com/Evelyn616lry/steroid-profile-ml-analysis-code.

The study web calculator is available at https://pa-clinical-outcome.top.

## License

The analysis code is released under the existing MIT License. TabPFN and
other dependencies retain their respective licenses and checkpoint access
conditions.
