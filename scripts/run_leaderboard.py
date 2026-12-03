"""Place the analysed submissions on the published phase 1 leaderboard.

Usage:
    uv run python scripts/run_leaderboard.py
"""

from __future__ import annotations

import pathlib
import sys

import polars as pl

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.leaderboard import place_submissions, test_placement

RESULTS = pathlib.Path("results")
DATA = pathlib.Path("data")


def main() -> None:
    """Classify the submissions, run the association tests and save both."""
    outcomes = pl.read_csv(RESULTS / "phase0_table.csv")
    placement = place_submissions(
        outcomes, DATA / "phase1_leaderboard.json", DATA / "writeup_repo_map.json"
    )
    placement.write_csv(RESULTS / "leaderboard_placement.csv")

    tests = test_placement(outcomes, placement)
    tests.write_csv(RESULTS / "leaderboard_tests.csv")

    counts = placement["placement"].value_counts().sort("placement")
    print(f"submissions analysed: {placement.height}")
    for row in counts.iter_rows(named=True):
        print(f"  {row['placement']:12s} {row['count']}")
    ambiguous = placement.filter(pl.col("n_writeups_matched") > 1)["repo"].to_list()
    print(f"  matched to more than one writeup: {len(ambiguous)}")

    for row in tests.iter_rows(named=True):
        ci = "" if row["ci_lo"] is None else f" [{row['ci_lo']:+.2f},{row['ci_hi']:+.2f}]"
        print(
            f"  {row['test']:30s} {row['subset']:34s} {row['quantity']:38s} "
            f"n={row['n']:2d} {row['estimate']:+.3f}{ci} p={row['p']:.3f}"
        )


if __name__ == "__main__":
    main()
