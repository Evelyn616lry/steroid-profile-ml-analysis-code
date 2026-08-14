# Steroid-profile machine-learning analysis in primary aldosteronism

This repository contains the R code used to demonstrate data preprocessing,
hyperparameter tuning, model development, and evaluation for eight binary
classification algorithms. The workflow uses six predictors:
18-hydroxycortisol, 18-hydroxycorticosterone, cortisone,
18-hydroxy-11-deoxycorticosterone, 18-oxocortisol, and testosterone.

> **Important:** The included CSV is fully synthetic. It is intended to show
> the expected data structure and allow the code to run. It contains no real
> participant records and must not be used for clinical inference or to
> reproduce the numerical results in the associated manuscript.

## Repository structure

```text
.
├── README.md
├── LICENSE
├── CITATION.cff.template
├── data/
│   ├── README.md
│   ├── data_dictionary.csv
│   ├── synthetic_sample_data.csv
│   └── synthetic_validation_report.json
├── scripts/
│   ├── install_packages.R
│   ├── validate_data.R
│   ├── smoke_test.R
│   ├── run_analysis.R
│   ├── record_session_info.R
│   └── generate_synthetic_sample.py
├── outputs/
└── sessionInfo.txt
```

## Requirements

- R 4.5 or a compatible recent release
- The R packages listed in `scripts/install_packages.R`
- Python 3 with NumPy and Pandas only if the synthetic dataset needs to be
  regenerated from an authorized local copy of the restricted source data

## Run the demonstration

From the repository root:

```bash
Rscript scripts/install_packages.R
Rscript scripts/validate_data.R
Rscript scripts/smoke_test.R
Rscript scripts/run_analysis.R
```

The smoke test checks the no-leakage split, training-only imputation, and a
simple model fit. The full repeated cross-validation workflow performs many
model fits and can take a substantial amount of time. Results are written to
`outputs/`. No absolute local file paths are required.

## Reproducibility

Random seeds are fixed in the analysis. The supplied `sessionInfo.txt` records
the environment used to validate this release. The workflow performs the
training/test split before imputation, and imputation is refitted within each
cross-validation training fold to reduce information leakage.

## Data availability

The original participant-level data are not included because they are subject
to privacy, ethics, and data-use restrictions. Requests for access should be
directed to the corresponding author and remain subject to institutional
approval and applicable data-use agreements.

The synthetic dataset was generated with a Gaussian copula and empirical
marginal distributions. Its schema, broad marginal distributions, correlation
structure, and missingness patterns resemble the restricted table, but every
row is newly generated. The included quality report confirms that no complete
synthetic row exactly matches a source row.

## Code availability statement

Suggested text for the manuscript after replacing `USERNAME` and
`REPOSITORY`:

> The R code used for data processing, model development, and model evaluation,
> together with a synthetic example dataset for demonstrating the analysis
> workflow, is publicly available at
> https://github.com/USERNAME/REPOSITORY. The synthetic dataset contains no real
> participant records and cannot reproduce the numerical results reported in
> the manuscript.

## Before public release

1. Replace the manuscript-title and author placeholders in
   `CITATION.cff.template`, then rename it to `CITATION.cff`.
2. Confirm the assay units in `data/data_dictionary.csv` against the final
   manuscript and Table 1.
3. Replace the repository URL in this README.
4. Create a GitHub release such as `v1.0.0`; optionally archive that release in
   Zenodo and add its DOI to the Code Availability statement.

## License

The analysis code is released under the MIT License. The synthetic data are
provided for demonstration and methodological review only.
