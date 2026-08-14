#!/usr/bin/env python3
"""Generate a privacy-conscious synthetic CSV from a restricted source table.

The script estimates a Gaussian copula from the source data, draws new latent
records, maps them back through empirical marginal distributions, and applies
source-like missingness patterns. It never copies or exports source rows.

This utility is for repository maintainers. The restricted input data must not
be committed to GitHub.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd


BINARY_COLUMNS = {"Result", "Gender", "KCNJ5"}
PROTECTED_COLUMNS = {"Result", "Gender"}
EXCLUDED_OUTPUT_COLUMNS = {"KCNJ5", "AVS"}
STANDARD_NORMAL = NormalDist()


def normal_cdf(values: np.ndarray) -> np.ndarray:
    return np.fromiter(
        (STANDARD_NORMAL.cdf(float(value)) for value in np.ravel(values)),
        dtype=float,
        count=values.size,
    ).reshape(values.shape)


def normal_ppf(values: pd.Series) -> np.ndarray:
    array = values.to_numpy(dtype=float)
    return np.fromiter(
        (STANDARD_NORMAL.inv_cdf(float(value)) for value in array),
        dtype=float,
        count=len(array),
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--rows", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20260813)
    return parser.parse_args()


def nearest_correlation(matrix: np.ndarray, shrinkage: float = 0.08) -> np.ndarray:
    """Return a stable positive-semidefinite correlation matrix."""
    matrix = np.nan_to_num(matrix, nan=0.0, posinf=0.0, neginf=0.0)
    matrix = (matrix + matrix.T) / 2
    np.fill_diagonal(matrix, 1.0)
    matrix = (1 - shrinkage) * matrix + shrinkage * np.eye(matrix.shape[0])
    eigenvalues, eigenvectors = np.linalg.eigh(matrix)
    eigenvalues = np.clip(eigenvalues, 1e-6, None)
    matrix = (eigenvectors * eigenvalues) @ eigenvectors.T
    scale = np.sqrt(np.diag(matrix))
    return matrix / np.outer(scale, scale)


def latent_table(source: pd.DataFrame) -> pd.DataFrame:
    """Convert observed columns to rank-normal latent scores."""
    latent = pd.DataFrame(index=source.index, columns=source.columns, dtype=float)
    for column in source.columns:
        observed = source[column].dropna()
        if observed.empty:
            raise ValueError(f"Column {column!r} contains no observed values")
        ranks = source[column].rank(method="average", na_option="keep")
        u = (ranks - 0.5) / len(observed)
        latent[column] = normal_ppf(u.clip(1e-4, 1 - 1e-4))
        latent[column] = latent[column].fillna(latent[column].median())
    return latent


def is_integer_column(series: pd.Series) -> bool:
    observed = series.dropna().to_numpy(dtype=float)
    return bool(len(observed) and np.allclose(observed, np.rint(observed)))


def inverse_empirical(column: str, source: pd.Series, u: np.ndarray) -> np.ndarray:
    """Map uniforms to an empirical marginal without resampling source values."""
    observed = source.dropna().to_numpy(dtype=float)
    if column in BINARY_COLUMNS:
        probability_one = float(np.mean(observed == 1))
        count_one = int(round(probability_one * len(u)))
        values = np.zeros(len(u), dtype=int)
        if count_one:
            values[np.argsort(u)[-count_one:]] = 1
        return values

    # Avoid recreating source extrema and interpolate between observations.
    probabilities = np.clip(u, 0.01, 0.99)
    values = np.quantile(observed, probabilities, method="linear")
    if is_integer_column(source):
        return np.rint(values).astype(int)
    return np.round(values, 3)


def apply_missingness(
    synthetic: pd.DataFrame,
    source: pd.DataFrame,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Sample observed missingness patterns conditional on the outcome."""
    source_patterns = source.isna()
    for outcome in sorted(source["Result"].dropna().unique()):
        source_index = source.index[source["Result"] == outcome]
        target_index = synthetic.index[synthetic["Result"] == outcome]
        if len(target_index) == 0:
            continue
        sampled = rng.choice(
            source_index,
            size=len(target_index),
            replace=len(target_index) > len(source_index),
        )
        sampled_patterns = source_patterns.loc[sampled].to_numpy(dtype=bool)
        for row_position, target_row in enumerate(target_index):
            columns_to_blank = source.columns[sampled_patterns[row_position]]
            columns_to_blank = [c for c in columns_to_blank if c not in PROTECTED_COLUMNS]
            synthetic.loc[target_row, columns_to_blank] = np.nan
    return synthetic


def normalized_hashes(frame: pd.DataFrame) -> pd.Series:
    normalized = frame.copy()
    for column in normalized.columns:
        if pd.api.types.is_numeric_dtype(normalized[column]):
            normalized[column] = normalized[column].round(6)
    normalized = normalized.astype(object).where(pd.notna(normalized), "<NA>")
    return pd.util.hash_pandas_object(normalized, index=False)


def avoid_exact_matches(
    synthetic: pd.DataFrame,
    source: pd.DataFrame,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Jitter a nonbinary continuous value if a full source row is reproduced."""
    source_hashes = set(normalized_hashes(source).tolist())
    adjustable = [
        c
        for c in synthetic.columns
        if c not in BINARY_COLUMNS and not is_integer_column(source[c])
    ]
    for _ in range(10):
        hashes = normalized_hashes(synthetic)
        matches = [i for i, value in enumerate(hashes) if value in source_hashes]
        if not matches:
            return synthetic
        for row_index in matches:
            available = [c for c in adjustable if pd.notna(synthetic.loc[row_index, c])]
            column = rng.choice(available)
            synthetic.loc[row_index, column] = round(
                float(synthetic.loc[row_index, column]) * rng.uniform(0.997, 1.003), 3
            )
    raise RuntimeError("Could not eliminate all exact source-row matches")


def quality_report(source: pd.DataFrame, synthetic: pd.DataFrame, seed: int) -> dict:
    source_hashes = set(normalized_hashes(source).tolist())
    synthetic_hashes = normalized_hashes(synthetic)
    numeric_columns = list(source.select_dtypes(include=[np.number]).columns)

    source_corr = source[numeric_columns].corr(method="spearman").fillna(0)
    synthetic_corr = synthetic[numeric_columns].corr(method="spearman").fillna(0)
    upper = np.triu_indices_from(source_corr, k=1)
    corr_mae = float(
        np.mean(np.abs(source_corr.to_numpy()[upper] - synthetic_corr.to_numpy()[upper]))
    )

    return {
        "generator": "Gaussian copula with empirical marginal distributions",
        "seed": seed,
        "source_rows_used_for_estimation": int(len(source)),
        "synthetic_rows": int(len(synthetic)),
        "columns": int(synthetic.shape[1]),
        "exact_source_row_matches": int(sum(h in source_hashes for h in synthetic_hashes)),
        "duplicate_synthetic_rows": int(synthetic_hashes.duplicated().sum()),
        "source_result_prevalence": round(float(source["Result"].mean()), 4),
        "synthetic_result_prevalence": round(float(synthetic["Result"].mean()), 4),
        "maximum_absolute_missing_rate_difference": round(
            float((source.isna().mean() - synthetic.isna().mean()).abs().max()), 4
        ),
        "spearman_correlation_mae": round(corr_mae, 4),
        "notice": (
            "Synthetic data are for code execution only and are not suitable for "
            "clinical inference or reproduction of manuscript estimates."
        ),
    }


def main() -> None:
    args = parse_args()
    if args.rows < 120:
        raise ValueError("Use at least 120 rows so the supplied model grid can run")

    source = pd.read_csv(args.input)
    if not all(pd.api.types.is_numeric_dtype(source[c]) for c in source.columns):
        raise TypeError("This generator currently expects numeric or binary columns only")
    required = {"Result", "Gender", "A18OHF", "A18OHB", "Cortisone", "A18OH11DOX", "A18OXOF", "T"}
    missing_required = sorted(required.difference(source.columns))
    if missing_required:
        raise ValueError(f"Missing required columns: {missing_required}")

    rng = np.random.default_rng(args.seed)
    latent = latent_table(source)
    correlation = nearest_correlation(latent.corr(method="pearson").to_numpy())
    latent_draws = rng.multivariate_normal(
        mean=np.zeros(len(source.columns)), cov=correlation, size=args.rows
    )
    uniforms = normal_cdf(latent_draws)

    synthetic = pd.DataFrame(
        {
            column: inverse_empirical(column, source[column], uniforms[:, position])
            for position, column in enumerate(source.columns)
        },
        columns=source.columns,
    )
    synthetic = apply_missingness(synthetic, source, rng)
    synthetic = avoid_exact_matches(synthetic, source, rng)

    for column in source.columns:
        if column in BINARY_COLUMNS or is_integer_column(source[column]):
            synthetic[column] = synthetic[column].astype("Int64")

    public_columns = [c for c in source.columns if c not in EXCLUDED_OUTPUT_COLUMNS]
    public_source = source[public_columns].copy()
    synthetic = synthetic[public_columns].copy()
    synthetic = avoid_exact_matches(synthetic, public_source, rng)

    report = quality_report(public_source, synthetic, args.seed)
    report["excluded_columns"] = sorted(EXCLUDED_OUTPUT_COLUMNS)
    if report["exact_source_row_matches"] != 0:
        raise RuntimeError("Privacy check failed: an exact source-row match remains")
    if report["duplicate_synthetic_rows"] != 0:
        raise RuntimeError("Quality check failed: duplicate synthetic rows remain")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    synthetic.to_csv(args.output, index=False, encoding="utf-8", lineterminator="\n")
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
