"""Similarity of each submission's top-100 to the challenge reference set.

The challenge rules cap a top-100 candidate at 80% Levenshtein ratio against
the reference set of known antibacterial peptides, and a candidate above the
cap is replaced by the next valid one down the ranked list. That replacement is
an alternative explanation for the redundancy of the top lists, so it is worth
measuring directly rather than assuming either way.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from rapidfuzz.distance import Indel

# rapidfuzz exposes `process` lazily, so the symbol is invisible to static analysis.
from rapidfuzz.process import cdist  # ty: ignore[possibly-missing-import]

from .fasta_io import read_fasta

if TYPE_CHECKING:
    import pathlib
    from collections.abc import Sequence

IDENTITY_CAP = 0.80
BAND_LOW = 0.70
LIBRARY_SAMPLE = 2000


def max_similarity_to_reference(seqs: Sequence[str], reference: Sequence[str]) -> np.ndarray:
    """Highest Levenshtein ratio of each sequence against any reference peptide."""
    matrix = cdist(list(seqs), list(reference), scorer=Indel.normalized_similarity, workers=-1)
    return np.asarray(matrix).max(axis=1)


def describe_pressure(
    library: Sequence[str],
    top: Sequence[str],
    reference: Sequence[str],
    seed: int = 0,
    sample: int = LIBRARY_SAMPLE,
) -> dict[str, float | int]:
    """Compare the top list and a library sample by closeness to the reference set."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(library), min(sample, len(library)), replace=False)
    top_max = max_similarity_to_reference(top, reference)
    lib_max = max_similarity_to_reference([library[i] for i in idx], reference)
    return {
        "top_maxsim_median": float(np.median(top_max)),
        "top_maxsim_mean": float(top_max.mean()),
        "top_maxsim_max": float(top_max.max()),
        "n_above_cap": int((top_max > IDENTITY_CAP + 1e-9).sum()),
        "n_at_cap": int(np.isclose(top_max, IDENTITY_CAP, atol=1e-9).sum()),
        "frac_in_band": float(((top_max >= BAND_LOW) & (top_max <= IDENTITY_CAP)).mean()),
        "lib_maxsim_median": float(np.median(lib_max)),
        "shift_median": float(np.median(top_max) - np.median(lib_max)),
    }


def load_reference(path: str | pathlib.Path) -> list[str]:
    """Read the challenge reference FASTA."""
    return read_fasta(path)
