# Synthetic example cohorts

`synthetic_sample_data.csv` contains 338 independent artificial records, with
demonstration cohort labels of Training (196), Validation (84), and
Prospective (58). The development and prospective files contain the
corresponding 280 and 58 rows for examining the full study input schema.

The generator uses an independent random seed, log-normal latent factors,
and illustrative laboratory scales. It consumes no participant data.
The example includes 29 candidate predictors, KCNJ5 and AVS subgroup fields,
and the seven steroid model inputs including androstenedione.

Nineteen development records have nine missing measurements together and
one further record has missing testosterone. The 172 missing cells illustrate
grouped missingness. All prospective candidate measurements are complete.
The affected variables and artificial rows are generated for this example.

Result is a binary stand-in for the joint PASO outcome of complete clinical
and complete biochemical success. The demonstration cohort labels are
fixed for the quick example. The original development workflow computes
its own exact seed-52 stratified 196/84 split from the supplied development
table and checks any user-supplied split against that rule.

The quick demonstration fits a complete-case logistic model on the seven
log-transformed steroids. Reproducing manuscript estimates requires the
authorized study inputs and matching frozen model artifacts.

Regenerate all three CSVs and the generation report with

```bash
python scripts/generate_synthetic_sample.py
```
