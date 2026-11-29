"""Measure how close each top-100 sits to the challenge reference set.

Usage:
    uv run python scripts/run_reference_pressure.py
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
import polars as pl
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.fasta_io import read_fasta_report
from amp_rerun.harvest import fetch_pair
from amp_rerun.reference import describe_pressure, load_reference

RESULTS = pathlib.Path("results")
DATA = pathlib.Path("data")
REFERENCE = DATA / "antibacterial.fasta"
BOOTSTRAP_DRAWS = 10000
MIN_DISTINCT = 3

CORRELATIONS = [
    ("frac_in_band", "similarity_excess_z", "threshold pressure vs redundancy"),
    ("frac_in_band", "delta_charge_per_residue", "threshold pressure vs charge shift"),
    ("top_maxsim_median", "similarity_excess_z", "closeness to reference vs redundancy"),
    ("shift_median", "similarity_excess_z", "shift toward reference vs redundancy"),
]


def spearman_with_ci(
    x: np.ndarray, y: np.ndarray, seed: int = 0
) -> tuple[float, float, float, float]:
    """Spearman correlation with a percentile bootstrap interval."""
    rng = np.random.default_rng(seed)
    observed = stats.spearmanr(x, y)
    draws = []
    for _ in range(BOOTSTRAP_DRAWS):
        i = rng.integers(0, len(x), len(x))
        if len(set(x[i])) < MIN_DISTINCT or len(set(y[i])) < MIN_DISTINCT:
            continue
        draws.append(stats.spearmanr(x[i], y[i]).statistic)
    return (
        float(observed.statistic),
        float(observed.pvalue),
        float(np.percentile(draws, 2.5)),
        float(np.percentile(draws, 97.5)),
    )


def main() -> None:
    """Compute reference pressure per submission and correlate it with the phase 0 outcomes."""
    reference = load_reference(REFERENCE)
    manifest = json.loads((DATA / "manifest.json").read_text())
    print(f"reference peptides: {len(reference)}")

    rows = []
    for record in manifest:
        files = fetch_pair(record)
        library, _ = read_fasta_report(files["library"])
        top, _ = read_fasta_report(files["top"])
        row: dict[str, object] = {"repo": record["repo"]}
        row.update(describe_pressure(library, top, reference))
        rows.append(row)
    table = pl.DataFrame(rows)
    table.write_csv(RESULTS / "reference_similarity.csv")

    joined = pl.read_csv(RESULTS / "phase0_with_method.csv").join(table, on="repo", how="inner")
    tests = []
    for xcol, ycol, label in CORRELATIONS:
        rho, p, lo, hi = spearman_with_ci(
            joined[xcol].to_numpy().astype(float), joined[ycol].to_numpy().astype(float)
        )
        tests.append(
            {
                "comparison": label,
                "x": xcol,
                "y": ycol,
                "spearman_rho": rho,
                "ci_lo": lo,
                "ci_hi": hi,
                "p": p,
                "n": joined.height,
            }
        )
    _, q_values, _, _ = multipletests([t["p"] for t in tests], method="fdr_bh")
    for test, q in zip(tests, q_values, strict=True):
        test["q_bh"] = float(q)
    pl.DataFrame(tests).write_csv(RESULTS / "threshold_tests.csv")

    print(
        f"candidates above the {0.80:.2f} cap, all submissions: {int(table['n_above_cap'].sum())}"
    )
    for test in tests:
        print(
            f"  {test['comparison']:40s} rho={test['spearman_rho']:+.2f} "
            f"[{test['ci_lo']:+.2f},{test['ci_hi']:+.2f}] q={test['q_bh']:.3f}"
        )


if __name__ == "__main__":
    main()
