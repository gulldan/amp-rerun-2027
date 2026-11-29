"""Overlay method descriptors and literature records on the phase 0 outcomes.

Usage:
    uv run python scripts/run_overlay.py
"""

from __future__ import annotations

import pathlib
import sys

import polars as pl

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.overlay import build_covariates, test_hypotheses

RESULTS = pathlib.Path("results")
DATA = pathlib.Path("data")


def main() -> None:
    """Build the joined table, run the declared comparisons and save both."""
    outcomes = pl.read_csv(RESULTS / "phase0_table.csv")
    covariates = build_covariates(DATA / "method_features.json", DATA / "literature.json")
    joined = outcomes.join(covariates, on="repo", how="inner")
    joined.write_csv(RESULTS / "phase0_with_method.csv")

    tests = test_hypotheses(joined)
    tests.write_csv(RESULTS / "hypothesis_tests.csv")

    print(f"submissions joined: {joined.height}")
    for row in tests.iter_rows(named=True):
        tag = f"q={row['q_bh']:.3f}" if row["kind"] == "prespecified" else "exploratory"
        print(
            f"  {row['comparison']:32s} -> {row['outcome']:24s} "
            f"rb={row['rank_biserial']:+.2f} [{row['ci_lo']:+.2f},{row['ci_hi']:+.2f}] "
            f"p={row['p']:.3f} {tag}"
        )


if __name__ == "__main__":
    main()
