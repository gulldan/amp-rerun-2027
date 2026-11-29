"""Render the phase 0 figures from the saved results table.

Usage:
    uv run python scripts/make_figures.py
"""

from __future__ import annotations

import json
import pathlib
import sys

import polars as pl

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.fasta_io import read_fasta_report
from amp_rerun.figures import (
    PanelRecord,
    distribution_panels,
    method_effects,
    redundancy_scatter,
    reference_pull,
    shift_heatmap,
)
from amp_rerun.harvest import fetch_pair
from amp_rerun.properties import describe

RESULTS = pathlib.Path("results")
MANIFEST = pathlib.Path("data/manifest.json")

# Four submissions spanning the range of the effect, for the distribution panels.
EXAMPLES = [
    "jieluyan/Diff-AmPEP50",
    "ai-chem/AMP_competition",
    "reeshabh-rk/amp-challenge-2027",
    "Rebell-Leader/AMP-Challenge",
]
DESCRIPTOR = "charge_per_residue"


def main() -> None:
    """Render all phase 0 figures into the results directory."""
    table = pl.read_csv(RESULTS / "phase0_table.csv")
    manifest = {m["repo"]: m for m in json.loads(MANIFEST.read_text())}

    shift_heatmap(table, RESULTS / "fig1_shift_heatmap.png")
    redundancy_scatter(table, RESULTS / "fig3_redundancy.png")

    records: list[PanelRecord] = []
    for repo in EXAMPLES:
        row = table.filter(pl.col("repo") == repo).row(0, named=True)
        files = fetch_pair(manifest[repo])
        library, _ = read_fasta_report(files["library"])
        top, _ = read_fasta_report(files["top"])
        records.append(
            PanelRecord(
                label=repo.split("/")[0],
                delta=float(row[f"delta_{DESCRIPTOR}"]),
                library=describe(library)[DESCRIPTOR],
                top=describe(top)[DESCRIPTOR],
            )
        )
    distribution_panels(records, RESULTS / "fig2_distributions.png")

    reference_path = RESULTS / "reference_similarity.csv"
    threshold_path = RESULTS / "threshold_tests.csv"
    if reference_path.exists() and threshold_path.exists():
        joined = pl.read_csv(RESULTS / "phase0_with_method.csv").join(
            pl.read_csv(reference_path), on="repo", how="inner"
        )
        reference_pull(joined, pl.read_csv(threshold_path), RESULTS / "fig5_reference_pull.png")

    tests_path = RESULTS / "hypothesis_tests.csv"
    if tests_path.exists():
        method_effects(pl.read_csv(tests_path), RESULTS / "fig4_method_effects.png")
    print("wrote figures into", RESULTS)


if __name__ == "__main__":
    main()
