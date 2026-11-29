"""Minimal FASTA reading."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import pathlib

VALID = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path: str | pathlib.Path) -> list[str]:
    """Read sequences, upper-cased, skipping non-canonical ones.

    Use ``read_fasta_report`` when the number of skipped records is also needed.
    """
    seqs, _ = read_fasta_report(path)
    return seqs


def read_fasta_report(path: str | pathlib.Path) -> tuple[list[str], int]:
    """Read sequences and report how many records were skipped as non-canonical."""
    seqs: list[str] = []
    skipped = 0
    chunks: list[str] = []

    def flush() -> None:
        nonlocal skipped
        if not chunks:
            return
        s = "".join(chunks).upper().replace("*", "")
        if s and set(s) <= VALID:
            seqs.append(s)
        elif s:
            skipped += 1

    with Path(path).open(encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                chunks = []
            else:
                chunks.append(line)
    flush()
    return seqs, skipped
