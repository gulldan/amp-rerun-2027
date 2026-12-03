"""Merge every analysis layer into one table per submission.

Usage:
    uv run python scripts/build_master.py
"""

from __future__ import annotations

import json
import pathlib
import sys

import polars as pl

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.merge import build_master, declared_versus_measured

RESULTS = pathlib.Path("results")
DATA = pathlib.Path("data")

GROUPS = {
    "repo, owner, license, is_fork, parent, created, size": "repository identity",
    "duplicate_of": "set when the same project is committed under another account",
    "commit, library_path, top_path": "the exact artefacts analysed, pinned by commit",
    "has_outcomes, has_writeup, has_method": "coverage flags: which layers exist for this row",
    "method_*": "method descriptors extracted from the repository's own text and code",
    "writeup_*": "features extracted from the matched competition writeup",
    "outcome_*": "phase 0 measurements of the library-to-top-100 step",
    "reference_*": "closeness of the top-100 to the challenge reference set",
    "leaderboard_*": "where the submission sits on the published phase 1 leaderboard",
}


def main() -> None:
    """Build the merged table, the unmatched-writeup table and the data dictionary."""
    master = build_master(DATA, RESULTS)
    master.write_csv(RESULTS / "master_table.csv")

    matched = {
        m["file"]
        for m in json.loads((DATA / "writeup_repo_map.json").read_text())
        if m["repo"] and m["confidence"] in ("high", "medium")
    }
    writeups = pl.DataFrame(json.loads((DATA / "writeup_features.json").read_text()))
    unmatched = writeups.filter(~pl.col("file").is_in(list(matched))).drop(
        "repository_url", strict=False
    )
    unmatched = unmatched.with_columns(
        [pl.col(c).list.join(";") for c, t in unmatched.schema.items() if t == pl.List(pl.String)]
    )
    unmatched.write_csv(RESULTS / "writeups_unmatched.csv")

    agreement = declared_versus_measured(master)
    agreement.write_csv(RESULTS / "declared_versus_code.csv")

    lines = ["# Data dictionary: results/master_table.csv", ""]
    lines += [f"One row per entrant repository. {master.height} rows, {master.width} columns.", ""]
    lines += ["| Columns | Meaning |", "|---|---|"]
    lines += [f"| `{k}` | {v} |" for k, v in GROUPS.items()]
    lines += ["", "Coverage:", ""]
    for flag, label in [
        ("has_method", "method descriptors"),
        ("has_writeup", "matched writeup"),
        ("has_outcomes", "phase 0 outcomes"),
    ]:
        lines.append(f"- {label}: {int(master[flag].sum())} of {master.height}")
    note = (
        "A null in a layer means that layer was never collected for that row, "
        "not that the value is zero."
    )
    lines += ["", note]
    (RESULTS / "master_table_dictionary.md").write_text("\n".join(lines) + "\n")

    print(f"master_table.csv        {master.height} rows x {master.width} cols")
    print(f"writeups_unmatched.csv  {unmatched.height} writeups with no repository match")
    print(f"declared_versus_code.csv {agreement.height} rows")
    print(
        f"  generator family agrees: {int(agreement['generator_agrees'].sum())}/{agreement.height}"
    )
    print(
        f"  diversity claim agrees : {int(agreement['diversity_agrees'].sum())}/{agreement.height}"
    )


if __name__ == "__main__":
    main()
