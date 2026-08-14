# Synthetic demonstration data

`synthetic_sample_data.csv` contains 200 fully synthetic observations and the
same 30-column schema expected by `scripts/run_analysis.R`. KCNJ5 and AVS are
not included because they are not predictors in the supplied model workflow.

The file was generated locally from summary structure learned from a restricted
338-row clinical table. A Gaussian copula was used to approximate dependence
between variables, and new values were obtained through interpolated empirical
marginal distributions. Observed missingness patterns were sampled conditional
on the binary outcome. Extreme empirical tails were truncated at the 1st and
99th percentiles.

Privacy and quality checks for this release:

- exact matches to complete source rows: 0;
- duplicate synthetic rows: 0;
- source outcome prevalence: 0.4852;
- synthetic outcome prevalence: 0.4850;
- maximum absolute difference in column missingness rate: 0.0060;
- mean absolute error between pairwise Spearman correlations: 0.0653.

These checks reduce disclosure risk but do not make the synthetic table a
scientific substitute for the original cohort. Results obtained from it are
demonstrations only. The restricted source CSV must never be added to this
repository.

`synthetic_validation_report.json` contains the machine-readable validation
summary. `data_dictionary.csv` defines all fields. Assay units marked for
confirmation must be reconciled against the final manuscript before release.
