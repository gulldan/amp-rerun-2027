"""Minimal FASTA reading."""
from __future__ import annotations

import pathlib

VALID = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path: str | pathlib.Path) -> list[str]:
    """Read sequences, upper-cased, skipping any that contain non-canonical
    residues. The count of skipped records is available via ``read_fasta_report``."""
    seqs, _ = read_fasta_report(path)
    return seqs


def read_fasta_report(path: str | pathlib.Path) -> tuple[list[str], int]:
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

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                chunks = []
            else:
                chunks.append(line)
    flush()
    return seqs, skipped
