"""Figures for the phase 0 selection analysis."""

from __future__ import annotations

from typing import TYPE_CHECKING, TypedDict

import matplotlib.lines
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

if TYPE_CHECKING:
    import pathlib

from .diagnostics import DELTA_MEDIUM
from .properties import DESCRIPTORS


class PanelRecord(TypedDict):
    """One panel of the distribution figure."""

    label: str
    delta: float
    library: np.ndarray
    top: np.ndarray


def use_style() -> None:
    """Apply the figure style these panels were designed against.

    Kept in the package so the committed figures can be regenerated exactly,
    without depending on any ambient matplotlib configuration.
    """
    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "font.size": 8,
            "axes.titlesize": 8,
            "axes.labelsize": 8,
            "xtick.labelsize": 6,
            "ytick.labelsize": 6,
            "legend.fontsize": 7,
            "axes.titlepad": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "figure.constrained_layout.use": False,
        }
    )


PRETTY = {
    "length": "length",
    "net_charge": "net charge",
    "charge_per_residue": "charge\nper residue",
    "kr_fraction": "K+R\nfraction",
    "hydrophobic_fraction": "hydrophobic\nfraction",
    "aromatic_fraction": "aromatic\nfraction",
    "gravy": "GRAVY",
    "hydrophobic_moment": "hydrophobic\nmoment",
}
# Excess redundancy beyond this many standard deviations is drawn as a filled point.
REDUNDANCY_SD_THRESHOLD = 3.0
ACCENT = "#C44E52"
META_GREY = "#8C8C8C"
NEUTRAL = "#4C72B0"


def _owner(repo: str) -> str:
    return repo.split("/", maxsplit=1)[0]


def _labels(repos: list[str]) -> list[str]:
    """Owner names, disambiguated when one owner submitted twice."""
    seen: dict[str, int] = {}
    out = []
    for r in repos:
        name = _owner(r)
        seen[name] = seen.get(name, 0) + 1
        out.append(name if seen[name] == 1 else f"{name} ({seen[name]})")
    return out


def shift_heatmap(table: pl.DataFrame, path: str | pathlib.Path) -> None:
    """Cliff's delta for every descriptor and every submission."""
    use_style()
    t = table.sort("delta_charge_per_residue", descending=True)
    mat = np.column_stack([t[f"delta_{d}"].to_numpy() for d in DESCRIPTORS])
    rows = _labels(t["repo"].to_list())

    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    lim = float(np.abs(mat).max())
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    ax.set_xticks(range(len(DESCRIPTORS)))
    ax.set_xticklabels([PRETTY[d] for d in DESCRIPTORS])
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    ax.tick_params(axis="x", top=True, labeltop=True, bottom=False, labelbottom=False)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            strong = abs(v) >= 0.6 * lim
            ax.text(
                j,
                i,
                f"{v:+.2f}",
                ha="center",
                va="center",
                fontsize=5.5,
                color="white" if strong else "0.15",
                weight="bold" if abs(v) >= DELTA_MEDIUM else "normal",
            )
    ax.set_xticks(np.arange(-0.5, mat.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, mat.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.8)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label(
        "Cliff's $\\delta$, top-100 vs library\n(positive = selection increases the property)"
    )
    cb.outline.set_visible(False)
    ax.set_title(
        "Selection acts mostly on charge and hydrophobicity;\n"
        "bold cells are medium or larger effects",
        loc="left",
        pad=36,
    )
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def distribution_panels(
    records: list[PanelRecord],
    path: str | pathlib.Path,
    label: str = "charge per residue",
) -> None:
    """Show what a Cliff's delta of a given size looks like in the raw distribution."""
    use_style()
    fig, axes = plt.subplots(len(records), 1, figsize=(5.4, 1.35 * len(records)), sharex=True)
    for ax, rec in zip(np.atleast_1d(axes), records, strict=True):
        lib, top = rec["library"], rec["top"]
        bins = np.linspace(min(lib.min(), top.min()), max(lib.max(), top.max()), 60)
        ax.hist(lib, bins=bins, density=True, color="0.82", edgecolor="none")
        ax.hist(top, bins=bins, density=True, histtype="step", color=ACCENT, lw=1.4)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        ax.text(
            0.015,
            0.86,
            f"{rec['label']}   $\\delta$ = {rec['delta']:+.2f}",
            transform=ax.transAxes,
            va="top",
            fontsize=7,
        )
    np.atleast_1d(axes)[-1].set_xlabel(label)
    np.atleast_1d(axes)[0].set_title(
        "Ranking ranges from near-total separation to none at all", loc="left"
    )
    handles = [
        matplotlib.patches.Patch(facecolor="0.82", label="library (50,000)"),
        matplotlib.lines.Line2D([], [], color=ACCENT, lw=1.4, label="ranked top-100"),
    ]
    np.atleast_1d(axes)[0].legend(
        handles=handles, frameon=False, fontsize=6, loc="upper right", borderpad=0.2
    )
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def redundancy_scatter(table: pl.DataFrame, path: str | pathlib.Path) -> None:
    """Top-100 self-similarity against the library it was drawn from."""
    use_style()
    x = table["library_pairwise_similarity"].to_numpy()
    y = table["top_pairwise_similarity"].to_numpy()
    sd = table["library_pairwise_similarity_sd"].to_numpy()
    z = table["similarity_excess_z"].to_numpy()
    labels = _labels(table["repo"].to_list())

    fig, ax = plt.subplots(figsize=(5.6, 5.0))
    lo = min(x.min(), y.min()) - 0.02
    hi = max(x.max(), y.max()) + 0.02
    ax.plot([lo, hi], [lo, hi], color="0.45", lw=0.9, ls="--", zorder=1)
    ax.text(
        hi,
        hi,
        "no change  ",
        ha="right",
        va="bottom",
        color="0.45",
        fontsize=6,
        rotation=45,
        rotation_mode="anchor",
    )
    strong = z > REDUNDANCY_SD_THRESHOLD
    ax.errorbar(
        x[strong],
        y[strong],
        xerr=sd[strong],
        fmt="o",
        ms=5,
        color=ACCENT,
        ecolor="0.7",
        elinewidth=0.8,
        capsize=0,
        zorder=3,
    )
    ax.errorbar(
        x[~strong],
        y[~strong],
        xerr=sd[~strong],
        fmt="o",
        ms=5,
        mfc="white",
        mec=NEUTRAL,
        mew=1.1,
        ecolor="0.7",
        elinewidth=0.8,
        capsize=0,
        zorder=3,
    )
    order = np.argsort(z)
    for i in list(order[:2]) + list(order[-3:]):
        ax.annotate(
            labels[i],
            (x[i], y[i]),
            textcoords="offset points",
            xytext=(7, -1),
            fontsize=6,
            color="0.25",
        )
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("Mean pairwise similarity, 100 random library sequences")
    ax.set_ylabel("Mean pairwise similarity, ranked top-100")
    n_total = len(y)
    n_above = int((y > x).sum())
    n_strong = int(strong.sum())
    lead = (
        "Every top list is more redundant than its own library"
        if n_above == n_total
        else f"{n_above} of {n_total} top lists are more redundant than their own library"
    )
    ax.set_title(
        f"{lead};\n{n_strong} of {n_total} by more than three standard deviations",
        loc="left",
    )
    handles = [
        matplotlib.lines.Line2D(
            [], [], marker="o", ls="", color=ACCENT, ms=5, label="excess > 3 SD"
        ),
        matplotlib.lines.Line2D(
            [],
            [],
            marker="o",
            ls="",
            mfc="white",
            mec=NEUTRAL,
            mew=1.1,
            color="none",
            ms=5,
            label="within 3 SD",
        ),
    ]
    ax.legend(handles=handles, frameon=False, loc="upper left", fontsize=6)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def method_effects(tests: pl.DataFrame, path: str | pathlib.Path) -> None:
    """Effect size and interval for each declared comparison."""
    use_style()
    rb = tests["rank_biserial"].to_numpy()
    lo = tests["ci_lo"].to_numpy()
    hi = tests["ci_hi"].to_numpy()
    kinds = tests["kind"].to_list()
    short = {"similarity_excess_z": "redundancy excess", "delta_charge_per_residue": "charge shift"}
    labels = [
        f"{c}\n({a} vs {b})  \u2192  {short.get(o, o)}"
        for c, o, a, b in zip(
            tests["comparison"].to_list(),
            tests["outcome"].to_list(),
            tests["n_true"].to_list(),
            tests["n_false"].to_list(),
            strict=True,
        )
    ]
    y = np.arange(len(rb))[::-1]
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    ax.axvline(0, color="0.35", lw=0.9)
    for i, yy in enumerate(y):
        exploratory = kinds[i] == "exploratory"
        colour = ACCENT if exploratory else NEUTRAL
        ax.plot([lo[i], hi[i]], [yy, yy], color=META_GREY, lw=1.2, zorder=1)
        ax.plot(
            [rb[i]],
            [yy],
            "o",
            ms=6,
            color=colour,
            mfc=colour if exploratory else "white",
            mec=colour,
            mew=1.4,
            zorder=3,
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Rank-biserial correlation (95% bootstrap CI)")
    ax.set_title(
        "No pre-specified hypothesis separates the submissions;\n"
        "the one suggestive signal is exploratory",
        loc="left",
    )
    ax.plot([], [], "o", ms=6, mfc="white", mec=NEUTRAL, mew=1.4, label="pre-specified")
    ax.plot([], [], "o", ms=6, color=ACCENT, label="exploratory")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    ax.tick_params(axis="y", length=0)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def reference_pull(joined: pl.DataFrame, tests: pl.DataFrame, path: str | pathlib.Path) -> None:
    """Movement toward the reference set against redundancy of the top list."""
    use_style()
    row = tests.filter(pl.col("x") == "shift_median").row(0, named=True)
    x = joined["shift_median"].to_numpy()
    y = joined["similarity_excess_z"].to_numpy()
    names = _labels(joined["repo"].to_list())
    fig, ax = plt.subplots(figsize=(5.8, 4.4))
    ax.axvline(0, color="0.6", lw=0.8, ls=":")
    ax.scatter(x, y, s=34, color=ACCENT, zorder=3)
    order = np.argsort(x)
    for i in [*order[:2].tolist(), *order[-3:].tolist(), int(np.argmax(y))]:
        ax.annotate(
            names[i],
            (x[i], y[i]),
            textcoords="offset points",
            xytext=(6, 3),
            fontsize=6,
            color="0.25",
        )
    ax.set_xlabel(
        "Top-100 moves toward known AMPs\n"
        "(median max-similarity to reference, minus library baseline)"
    )
    ax.set_ylabel("Redundancy of top-100\n(SD above library baseline)")
    ax.set_title(
        "Top lists that chase resemblance to known AMPs\n"
        f"are the ones that collapse in diversity "
        f"(Spearman $\\rho$ = {row['spearman_rho']:+.2f}, "
        f"95% CI [{row['ci_lo']:+.2f}, {row['ci_hi']:+.2f}])",
        loc="left",
    )
    ax.margins(0.08)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
