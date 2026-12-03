"""Merge every layer of the analysis into one row per submission.

The layers are collected independently and at different coverage: repository
metadata and method descriptors exist for the whole corpus, phase 0 outcomes
only for submissions that commit both a library and a top-100, writeup features
only where a writeup could be matched to a repository. The merged table keeps
all of them with explicit coverage flags rather than dropping rows, so the
reader can see what is missing where.
"""

from __future__ import annotations

import json
import pathlib
from typing import cast

import polars as pl

ORGANISER = "szczurek-lab"
GOOD_MATCH = ("high", "medium")

# Same project committed under two accounts; see the README.
DUPLICATE_PAIR = ("ashi198/silo-amp-design", "grimmlab/silo-amp-design")


def _load(path: str | pathlib.Path) -> list[dict[str, object]]:
    return cast("list[dict[str, object]]", json.loads(pathlib.Path(path).read_text()))


def build_master(
    data_dir: str | pathlib.Path = "data", results_dir: str | pathlib.Path = "results"
) -> pl.DataFrame:
    """One row per entrant repository, with every layer joined on."""
    data = pathlib.Path(data_dir)
    results = pathlib.Path(results_dir)

    meta = pl.DataFrame(_load(data / "corpus_meta.json")).rename({"fork": "is_fork"})
    manifest = pl.DataFrame(
        [
            {
                k: v
                for k, v in m.items()
                if k in ("repo", "commit", "license", "library_path", "top_path")
            }
            for m in _load(data / "manifest.json")
        ]
    )

    # Submissions found through the writeups are in the manifest but not in the
    # phrase-search metadata; carry them with the fields that can be derived.
    missing = sorted(set(manifest["repo"]) - set(meta["repo"]))
    if missing:
        extra = manifest.filter(pl.col("repo").is_in(missing)).select(
            "repo",
            owner=pl.col("repo").str.split("/").list.first(),
            is_fork=pl.lit(value=False),
            parent=pl.lit(None, dtype=pl.String),
            created=pl.lit(None, dtype=pl.String),
            size=pl.lit(None, dtype=pl.Int64),
        )
        base = meta.select(extra.columns)
        extra = extra.cast(dict(base.schema))
        meta = pl.concat([base, extra], how="vertical")

    method = pl.DataFrame(
        [
            {
                "repo": d["repo"],
                "method_generator_family": d["generator_family"],
                "method_n_oracles": len(cast("list[str]", d["ranking_oracle_named"])),
                "method_oracles": ";".join(cast("list[str]", d["ranking_oracle_named"])),
                "method_ranker_self_trained": bool(d["ranker_is_self_trained"]),
                "method_diversity_step": bool(d["explicit_diversity_step"]),
                "method_charge_rule": bool(d["uses_charge_rule"]),
                "method_databases": ";".join(cast("list[str]", d["training_data_named"])),
                "method_evidence_quality": d["evidence_quality"],
            }
            for d in _load(data / "method_features.json")
        ]
    )

    wmatch = {d["file"]: d for d in _load(data / "writeup_repo_map.json")}
    writeup_rows = []
    for w in _load(data / "writeup_features.json"):
        match = wmatch.get(w["file"], {})
        if not match.get("repo") or match.get("confidence") not in GOOD_MATCH:
            continue
        writeup_rows.append(
            {
                "repo": match["repo"],
                "writeup_file": w["file"],
                "writeup_match_confidence": match["confidence"],
                "writeup_affiliation": w["affiliation"],
                "writeup_generator_family": w["generator_family"],
                "writeup_mentions_identity_screen": bool(w["mentions_identity_screen"]),
                "writeup_identity_metric": w["identity_metric_stated"],
                "writeup_diversity_step": bool(w["explicit_diversity_step"]),
                "writeup_claims_novelty": bool(w["claims_novelty"]),
                "writeup_ran_validator": bool(w["reports_validation_run"]),
            }
        )
    writeup = pl.DataFrame(writeup_rows).unique(subset=["repo"], keep="first")

    outcomes = pl.read_csv(results / "phase0_table.csv").drop(
        ["license", "commit", "skipped_library", "skipped_top"], strict=False
    )
    outcomes = outcomes.rename({c: f"outcome_{c}" for c in outcomes.columns if c != "repo"})
    reference = pl.read_csv(results / "reference_similarity.csv")
    reference = reference.rename({c: f"reference_{c}" for c in reference.columns if c != "repo"})
    leaderboard = pl.read_csv(results / "leaderboard_placement.csv")
    leaderboard = leaderboard.rename(
        {c: f"leaderboard_{c}" for c in leaderboard.columns if c != "repo"}
    )

    master = (
        meta.filter(pl.col("owner") != ORGANISER)
        .join(
            manifest.select(["repo", "commit", "library_path", "top_path"]), on="repo", how="left"
        )
        .join(method, on="repo", how="left")
        .join(writeup, on="repo", how="left")
        .join(outcomes, on="repo", how="left")
        .join(reference, on="repo", how="left")
        .join(leaderboard, on="repo", how="left")
    )
    master = master.with_columns(
        has_outcomes=pl.col("outcome_n_library").is_not_null(),
        has_writeup=pl.col("writeup_file").is_not_null(),
        has_method=pl.col("method_generator_family").is_not_null(),
        duplicate_of=pl.when(pl.col("repo") == DUPLICATE_PAIR[1])
        .then(pl.lit(DUPLICATE_PAIR[0]))
        .otherwise(pl.lit(None, dtype=pl.String)),
    )
    return master.sort(["has_outcomes", "repo"], descending=[True, False])


def declared_versus_measured(master: pl.DataFrame) -> pl.DataFrame:
    """Where a writeup and the repository's code disagree about the method."""
    both = master.filter(pl.col("has_writeup") & pl.col("has_method"))
    return both.select(
        "repo",
        "method_generator_family",
        "writeup_generator_family",
        generator_agrees=pl.col("method_generator_family") == pl.col("writeup_generator_family"),
        method_diversity_step=pl.col("method_diversity_step"),
        writeup_diversity_step=pl.col("writeup_diversity_step"),
        diversity_agrees=pl.col("method_diversity_step") == pl.col("writeup_diversity_step"),
    )
