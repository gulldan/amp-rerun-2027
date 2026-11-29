"""Physicochemical descriptors for peptide sequences.

All descriptors are computed on the 20 canonical amino acids. Sequences are
assumed linear with free termini, which is what the AMP Challenge 2027 rules
require, so the N- and C-terminal charges are included in the net charge.
"""

from __future__ import annotations

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {a: i for i, a in enumerate(AA)}

# Kyte & Doolittle (1982) hydropathy.
KD = {
    "A": 1.8,
    "C": 2.5,
    "D": -3.5,
    "E": -3.5,
    "F": 2.8,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "K": -3.9,
    "L": 3.8,
    "M": 1.9,
    "N": -3.5,
    "P": -1.6,
    "Q": -3.5,
    "R": -4.5,
    "S": -0.8,
    "T": -0.7,
    "V": 4.2,
    "W": -0.9,
    "Y": -1.3,
}

# Eisenberg et al. (1984) normalised consensus hydrophobicity.
EISENBERG = {
    "A": 0.62,
    "C": 0.29,
    "D": -0.90,
    "E": -0.74,
    "F": 1.19,
    "G": 0.48,
    "H": -0.40,
    "I": 1.38,
    "K": -1.50,
    "L": 1.06,
    "M": 0.64,
    "N": -0.78,
    "P": 0.12,
    "Q": -0.85,
    "R": -2.53,
    "S": -0.18,
    "T": -0.05,
    "V": 1.08,
    "W": 0.81,
    "Y": 0.26,
}

# Side-chain charge at pH 7.0. Histidine is given a partial charge, the usual
# convention in the antimicrobial-peptide literature.
CHARGE = dict.fromkeys(AA, 0.0)
CHARGE.update({"K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0})

HYDROPHOBIC = set("AILMFWV")
AROMATIC = set("FWY")
CATIONIC = set("KR")

HELIX_ANGLE_DEG = 100.0
MOMENT_WINDOW = 11


def encode(sequences: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Pack sequences into an (n, max_len) int8 matrix, padded with -1."""
    n = len(sequences)
    max_len = max(len(s) for s in sequences)
    mat = np.full((n, max_len), -1, dtype=np.int8)
    for i, s in enumerate(sequences):
        mat[i, : len(s)] = [AA_INDEX[c] for c in s]
    return mat, (mat >= 0)


def _scale_vector(scale: dict[str, float]) -> np.ndarray:
    return np.array([scale[a] for a in AA], dtype=np.float64)


def _per_residue_sum(mat: np.ndarray, mask: np.ndarray, scale: dict[str, float]) -> np.ndarray:
    vec = _scale_vector(scale)
    vals = np.where(mask, vec[np.clip(mat, 0, None)], 0.0)
    return vals.sum(axis=1)


def _fraction(mat: np.ndarray, mask: np.ndarray, members: set[str]) -> np.ndarray:
    idx = np.zeros(len(AA), dtype=bool)
    for a in members:
        idx[AA_INDEX[a]] = True
    hits = idx[np.clip(mat, 0, None)] & mask
    return hits.sum(axis=1) / mask.sum(axis=1)


def hydrophobic_moment(
    mat: np.ndarray,
    mask: np.ndarray,
    window: int = MOMENT_WINDOW,
    angle_deg: float = HELIX_ANGLE_DEG,
) -> np.ndarray:
    """Maximum Eisenberg hydrophobic moment over sliding windows.

    The moment is the magnitude of the vector sum of per-residue hydrophobicity
    placed at ``angle_deg`` increments around a helical wheel, divided by the
    window length. Because the magnitude of a vector sum is invariant under a
    common rotation, absolute residue positions can be used instead of
    positions relative to each window start, which makes the sliding window a
    pair of cumulative sums.
    """
    vec = _scale_vector(EISENBERG)
    h = np.where(mask, vec[np.clip(mat, 0, None)], 0.0)
    pos = np.arange(mat.shape[1])
    theta = np.deg2rad(angle_deg) * pos
    c = h * np.cos(theta)
    s = h * np.sin(theta)
    zero = np.zeros((mat.shape[0], 1))
    cc = np.concatenate([zero, np.cumsum(c, axis=1)], axis=1)
    ss = np.concatenate([zero, np.cumsum(s, axis=1)], axis=1)
    lengths = mask.sum(axis=1)

    out = np.zeros(mat.shape[0])
    for w in range(1, mat.shape[1] + 1):
        # Only sequences at least as long as this window, and only the window
        # size we actually want to use for them.
        eff = np.minimum(lengths, window)
        use = eff == w
        if not use.any():
            continue
        n_windows = lengths[use] - w + 1
        starts_max = int(n_windows.max())
        sub_c = cc[use]
        sub_s = ss[use]
        best = np.zeros(use.sum())
        for start in range(starts_max):
            valid = start < n_windows
            dc = sub_c[:, start + w] - sub_c[:, start]
            ds = sub_s[:, start + w] - sub_s[:, start]
            mag = np.sqrt(dc**2 + ds**2) / w
            best = np.where(valid & (mag > best), mag, best)
        out[use] = best
    return out


def describe(sequences: list[str]) -> dict[str, np.ndarray]:
    """Return the descriptor battery for a list of sequences."""
    mat, mask = encode(sequences)
    length = mask.sum(axis=1).astype(np.float64)
    # Free termini contribute +1 (N) and -1 (C), which cancel, so the net
    # charge of a linear unmodified peptide is the side-chain sum.
    net_charge = _per_residue_sum(mat, mask, CHARGE)
    return {
        "length": length,
        "net_charge": net_charge,
        "charge_per_residue": net_charge / length,
        "kr_fraction": _fraction(mat, mask, CATIONIC),
        "hydrophobic_fraction": _fraction(mat, mask, HYDROPHOBIC),
        "aromatic_fraction": _fraction(mat, mask, AROMATIC),
        "gravy": _per_residue_sum(mat, mask, KD) / length,
        "hydrophobic_moment": hydrophobic_moment(mat, mask),
    }


DESCRIPTORS = [
    "length",
    "net_charge",
    "charge_per_residue",
    "kr_fraction",
    "hydrophobic_fraction",
    "aromatic_fraction",
    "gravy",
    "hydrophobic_moment",
]
