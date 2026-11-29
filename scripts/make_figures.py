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

from amp_rerun.fasta_io import read_fasta_report  # noqa: E402
from amp_rerun.figures import (  # noqa: E402
    distribution_panels,
    redundancy_scatter,
    shift_heatmap,
)
from amp_rerun.harvest import fetch_pair  # noqa: E402
from amp_rerun.properties import describe  # noqa: E402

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
    table = pl.read_csv(RESULTS / "phase0_table.csv")
    manifest = {m["repo"]: m for m in json.loads(MANIFEST.read_text())}

    shift_heatmap(table, RESULTS / "fig1_shift_heatmap.png")
    redundancy_scatter(table, RESULTS / "fig3_redundancy.png")

    records = []
    for repo in EXAMPLES:
        row = table.filter(pl.col("repo") == repo).row(0, named=True)
        files = fetch_pair(manifest[repo])
        library, _ = read_fasta_report(files["library"])
        top, _ = read_fasta_report(files["top"])
        records.append({
            "label": repo.split("/")[0],
            "delta": row[f"delta_{DESCRIPTOR}"],
            "library": describe(library)[DESCRIPTOR],
            "top": describe(top)[DESCRIPTOR],
        })
    distribution_panels(records, RESULTS / "fig2_distributions.png")
    print("wrote fig1_shift_heatmap.png, fig2_distributions.png, fig3_redundancy.png")


if __name__ == "__main__":
    main()
