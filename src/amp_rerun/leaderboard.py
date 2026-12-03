"""Place the analysed submissions on the published phase 1 leaderboard and test for association.

The leaderboard itself is rendered client-side and could not be read as a table;
``data/phase1_leaderboard.json`` was transcribed from the organisers' comment on
each ranked writeup, which is why twelve of the twenty scores are absent while
all twenty ranks are present. Only ranks are used below: Spearman reads the score
as its rank anyway.

The writeup-to-repository map is the one already committed in
``data/writeup_repo_map.json``, with its own confidence levels. It is not
one-to-one, so a submission is placed here only when a ``high`` match carries it,
and the weaker matches are reported separately rather than folded in.
"""

from __future__ import annotations

import json
import pathlib
from typing import TYPE_CHECKING, cast

import numpy as np
import polars as pl
from scipy import stats

from amp_rerun.overlay import bootstrap_ci, rank_biserial

if TYPE_CHECKING:
    from collections.abc import Iterable

# The phase 0 quantities the leaderboard is tested against, with the sign left as measured.
METRICS: dict[str, str] = {
    "delta_charge_per_residue": "charge/residue shift (signed)",
    "abs_delta_charge_per_residue": "charge/residue shift (absolute)",
    "similarity_excess_z": "top-100 redundancy (SD above library)",
    "n_descriptors_shifted": "descriptors shifted (0-8)",
    "top_pairwise_similarity": "top-100 self-similarity",
    "delta_length": "length shift",
}


def place_submissions(
    outcomes: pl.DataFrame,
    leaderboard_path: str | pathlib.Path,
    repo_map_path: str | pathlib.Path,
) -> pl.DataFrame:
    """Classify every analysed submission by how firmly it sits on the leaderboard.

    Returns one row per analysed repository with the ranks its matched writeups
    hold and a ``placement`` of ``top20_high``, ``top20_weak``, ``outside`` or
    ``no_writeup``.
    """
    places = json.loads(pathlib.Path(leaderboard_path).read_text())
    rank_of = {cast("str", p["writeup"]): cast("int", p["rank"]) for p in places}
    matches: dict[str, list[dict[str, object]]] = {}
    for entry in json.loads(pathlib.Path(repo_map_path).read_text()):
        if entry["repo"]:
            matches.setdefault(cast("str", entry["repo"]), []).append(entry)

    rows = []
    for repo in outcomes["repo"].to_list():
        found = matches.get(repo, [])
        ranked = [
            (rank_of[f], cast("str", e["confidence"]))
            for e in found
            if (f := cast("str", e["file"])) in rank_of
        ]
        high = sorted(r for r, c in ranked if c == "high")
        weak = sorted(r for r, c in ranked if c != "high")
        if high:
            placement = "top20_high"
        elif weak:
            placement = "top20_weak"
        elif found:
            placement = "outside"
        else:
            placement = "no_writeup"
        rows.append(
            {
                "repo": repo,
                "placement": placement,
                "rank_high": high[0] if high else None,
                "ranks_weak": ",".join(str(r) for r in weak),
                "n_writeups_matched": len(found),
            }
        )
    return pl.DataFrame(rows)


def _metric(table: pl.DataFrame, repos: Iterable[str], metric: str) -> np.ndarray:
    column = "delta_charge_per_residue" if metric.startswith("abs_") else metric
    order = {r: i for i, r in enumerate(table["repo"].to_list())}
    values = table[column].to_numpy()[[order[r] for r in repos]].astype(float)
    return np.abs(values) if metric.startswith("abs_") else values


def test_placement(outcomes: pl.DataFrame, placement: pl.DataFrame) -> pl.DataFrame:
    """Correlate each phase 0 quantity with the published rank, and split by top-20 membership.

    The correlation is run twice: on the firmly placed submissions alone, and
    again with the weak matches admitted, so that the instability of the second
    set is visible rather than averaged away.
    """
    firm = placement.filter(pl.col("placement") == "top20_high")
    weak = placement.filter(pl.col("placement") == "top20_weak")
    inside = pl.concat([firm, weak])
    outside = placement.filter(pl.col("placement") == "outside")

    results = []
    for subset, label in ((firm, "high-confidence matches"), (inside, "weak matches admitted")):
        repos = subset["repo"].to_list()
        ranks = [
            r if r is not None else int(w.split(",")[0])
            for r, w in zip(subset["rank_high"], subset["ranks_weak"], strict=True)
        ]
        for metric, name in METRICS.items():
            # Negated: rank 1 is the best score, so -rank is monotone in the score itself.
            rho, p = stats.spearmanr(
                _metric(outcomes, repos, metric), -np.array(ranks, dtype=float)
            )
            results.append(
                {
                    "test": "spearman_vs_rank",
                    "subset": label,
                    "quantity": name,
                    "n": len(repos),
                    "estimate": float(rho),
                    "ci_lo": None,
                    "ci_hi": None,
                    "p": float(p),
                }
            )

    a_repos, b_repos = inside["repo"].to_list(), outside["repo"].to_list()
    for metric, name in METRICS.items():
        a, b = _metric(outcomes, a_repos, metric), _metric(outcomes, b_repos, metric)
        lo, hi = bootstrap_ci(a, b)
        results.append(
            {
                "test": "rank_biserial_top20_membership",
                "subset": f"in top 20 (n={len(a)}) vs outside (n={len(b)})",
                "quantity": name,
                "n": len(a) + len(b),
                "estimate": rank_biserial(a, b),
                "ci_lo": lo,
                "ci_hi": hi,
                "p": float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue),
            }
        )
    return pl.DataFrame(results)
