"""Join method descriptors and literature records onto the phase 0 outcomes.

The method descriptors in ``data/method_features.json`` were extracted from each
repository's own text and code by a language model and are a judgement layer,
not a measurement: they are committed so that any reader can audit or correct
them. The literature records in ``data/literature.json`` come from OpenAlex and
are kept only where the tool name appears in the matched title and the work is
about peptides, which leaves several well-known tools deliberately unresolved
rather than wrongly matched.
"""

from __future__ import annotations

import json
import pathlib
from typing import TYPE_CHECKING, cast

import numpy as np
import polars as pl
from scipy import stats
from statsmodels.stats.multitest import multipletests

if TYPE_CHECKING:
    from collections.abc import Sequence

BOOTSTRAP_DRAWS = 10000
CI_LOW, CI_HIGH = 2.5, 97.5

# Declared before the join was inspected, except where marked exploratory.
HYPOTHESES: list[tuple[str, str, str, str]] = [
    ("Declares a diversity step", "explicit_diversity_step", "similarity_excess_z", "prespecified"),
    (
        "Ranks with a published oracle",
        "uses_published_oracle",
        "delta_charge_per_residue",
        "prespecified",
    ),
    (
        "Uses an explicit charge rule",
        "uses_charge_rule",
        "delta_charge_per_residue",
        "prespecified",
    ),
    ("Ranks with APEX", "uses_apex", "delta_charge_per_residue", "exploratory"),
    ("Ranks with APEX", "uses_apex", "similarity_excess_z", "exploratory"),
]


def rank_biserial(treated: np.ndarray, control: np.ndarray) -> float:
    """Rank-biserial correlation, the Mann-Whitney U expressed as an effect size."""
    u = stats.mannwhitneyu(treated, control, alternative="two-sided").statistic
    return float(2.0 * u / (len(treated) * len(control)) - 1.0)


def bootstrap_ci(
    treated: np.ndarray, control: np.ndarray, draws: int = BOOTSTRAP_DRAWS, seed: int = 0
) -> tuple[float, float]:
    """Percentile bootstrap interval for the rank-biserial correlation."""
    rng = np.random.default_rng(seed)
    vals = [
        rank_biserial(
            rng.choice(treated, len(treated), replace=True),
            rng.choice(control, len(control), replace=True),
        )
        for _ in range(draws)
    ]
    return float(np.percentile(vals, CI_LOW)), float(np.percentile(vals, CI_HIGH))


def build_covariates(
    features_path: str | pathlib.Path, literature_path: str | pathlib.Path
) -> pl.DataFrame:
    """Turn the extracted method descriptors into one row of covariates per submission."""
    features = json.loads(pathlib.Path(features_path).read_text())
    literature = json.loads(pathlib.Path(literature_path).read_text())
    published = {k for k, v in literature.items() if v.get("resolved")} | {"APEX", "APEX-pathogen"}

    rows = []
    for d in features:
        oracles: Sequence[str] = cast("Sequence[str]", d["ranking_oracle_named"])
        rows.append(
            {
                "repo": d["repo"],
                "generator_family": d["generator_family"],
                "n_oracles": len(oracles),
                "uses_published_oracle": any(
                    any(p.lower().split()[0] in o.lower() for p in published) for o in oracles
                ),
                "uses_apex": any("apex" in o.lower() for o in oracles),
                "ranker_is_self_trained": bool(d["ranker_is_self_trained"]),
                "explicit_diversity_step": bool(d["explicit_diversity_step"]),
                "uses_charge_rule": bool(d["uses_charge_rule"]),
                "n_objectives": len(set(d["ranking_objectives"]) - {"none_explicit"}),
                "n_databases": len(d["training_data_named"]),
                "evidence_quality": d["evidence_quality"],
            }
        )
    return pl.DataFrame(rows)


def test_hypotheses(table: pl.DataFrame) -> pl.DataFrame:
    """Run the declared comparisons and apply Benjamini-Hochberg to the pre-specified ones."""
    results = []
    for label, group, outcome, kind in HYPOTHESES:
        treated = table.filter(pl.col(group))[outcome].to_numpy()
        control = table.filter(~pl.col(group))[outcome].to_numpy()
        low, high = bootstrap_ci(treated, control)
        results.append(
            {
                "comparison": label,
                "outcome": outcome,
                "kind": kind,
                "n_true": len(treated),
                "n_false": len(control),
                "median_true": float(np.median(treated)),
                "median_false": float(np.median(control)),
                "rank_biserial": rank_biserial(treated, control),
                "ci_lo": low,
                "ci_hi": high,
                "p": float(stats.mannwhitneyu(treated, control, alternative="two-sided").pvalue),
            }
        )
    prespecified = [r for r in results if r["kind"] == "prespecified"]
    _, q_values, _, _ = multipletests([r["p"] for r in prespecified], method="fdr_bh")
    for row, q in zip(prespecified, q_values, strict=True):
        row["q_bh"] = float(q)
    for row in results:
        row.setdefault("q_bh", float("nan"))
    return pl.DataFrame(results)
