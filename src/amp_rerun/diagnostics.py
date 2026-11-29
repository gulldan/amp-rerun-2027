"""Selection diagnostics: how a submission's top-100 differs from its library.

The central quantity is Cliff's delta between the ranked top list and the full
generated library for each descriptor. Cliff's delta is a non-parametric effect
size in [-1, 1]: the probability that a randomly drawn top sequence scores
higher than a randomly drawn library sequence, minus the reverse. It needs no
distributional assumption and is insensitive to the very unequal group sizes
here (typically 100 against 50 000).
"""
from __future__ import annotations

import numpy as np
from rapidfuzz.distance import Indel
from rapidfuzz import process as rf_process
from scipy import stats

from .properties import DESCRIPTORS, describe

# Threshold for calling an effect non-negligible. Romano et al. (2006) map
# |delta| >= 0.33 to a medium or larger effect; it is used here as the
# pre-declared cutoff for "the selection shifted this property".
DELTA_MEDIUM = 0.33


def cliffs_delta(top: np.ndarray, library: np.ndarray) -> float:
    """Cliff's delta of ``top`` relative to ``library``, via the Mann-Whitney U."""
    n1, n2 = len(top), len(library)
    if n1 == 0 or n2 == 0:
        return float("nan")
    u = stats.mannwhitneyu(top, library, alternative="two-sided").statistic
    return float(2.0 * u / (n1 * n2) - 1.0)


def mean_pairwise_similarity(seqs: list[str], seed: int = 0,
                             max_n: int = 100) -> float:
    """Mean pairwise Levenshtein ratio within a set of sequences.

    Uses the indel-based normalised similarity, which is what
    ``Levenshtein.ratio`` computes and what the challenge rules refer to as the
    Levenshtein ratio.
    """
    rng = np.random.default_rng(seed)
    if len(seqs) > max_n:
        seqs = [seqs[i] for i in rng.choice(len(seqs), max_n, replace=False)]
    if len(seqs) < 2:
        return float("nan")
    m = rf_process.cdist(seqs, seqs, scorer=Indel.normalized_similarity, workers=-1)
    iu = np.triu_indices(len(seqs), k=1)
    return float(m[iu].mean())


def library_similarity_baseline(seqs: list[str], n_draws: int = 20,
                                size: int = 100, seed: int = 0) -> tuple[float, float]:
    """Mean and standard deviation of within-sample similarity for random
    draws from the library, matched in size to the top list."""
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_draws):
        idx = rng.choice(len(seqs), min(size, len(seqs)), replace=False)
        vals.append(mean_pairwise_similarity([seqs[i] for i in idx], max_n=size))
    return float(np.mean(vals)), float(np.std(vals, ddof=1))


def pair_integrity(library: list[str], top: list[str]) -> dict:
    """Check that a committed top list actually belongs to its committed library.

    Repositories commit whatever run they happened to keep, and a top list may
    come from a different run than the library stored beside it. A top list
    whose members are largely absent from the library cannot be used to measure
    what selection did to that library.
    """
    lib_set = set(library)
    in_lib = sum(s in lib_set for s in top)
    prefix = library[: len(top)] == top if len(library) >= len(top) else False
    return {
        "top_in_library_fraction": in_lib / len(top) if top else float("nan"),
        "top_is_library_prefix": bool(prefix),
        "library_unique_fraction": len(lib_set) / len(library) if library else float("nan"),
    }


def diagnose(library: list[str], top: list[str], seed: int = 0) -> dict:
    """Run the full battery for one submission."""
    lib_d = describe(library)
    top_d = describe(top)
    row: dict[str, float | int | str] = {
        "n_library": len(library),
        "n_top": len(top),
    }
    row.update(pair_integrity(library, top))
    for name in DESCRIPTORS:
        row[f"lib_{name}"] = float(np.mean(lib_d[name]))
        row[f"top_{name}"] = float(np.mean(top_d[name]))
        row[f"delta_{name}"] = cliffs_delta(top_d[name], lib_d[name])

    top_sim = mean_pairwise_similarity(top, seed=seed)
    base_mean, base_sd = library_similarity_baseline(library, seed=seed)
    row["top_pairwise_similarity"] = top_sim
    row["library_pairwise_similarity"] = base_mean
    row["library_pairwise_similarity_sd"] = base_sd
    row["similarity_excess_z"] = ((top_sim - base_mean) / base_sd) if base_sd > 0 else float("nan")

    shifted = [n for n in DESCRIPTORS if abs(row[f"delta_{n}"]) >= DELTA_MEDIUM]
    row["n_descriptors_shifted"] = len(shifted)
    row["shifted_descriptors"] = ";".join(shifted)
    return row
