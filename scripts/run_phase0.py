"""Phase 0: measure what top-100 selection does to each submission's library.

Usage:
    uv run python scripts/run_phase0.py            # use cached manifest if present
    uv run python scripts/run_phase0.py --refresh  # re-discover submissions
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np
import polars as pl
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amp_rerun.diagnostics import DELTA_MEDIUM, diagnose  # noqa: E402
from amp_rerun.fasta_io import read_fasta_report  # noqa: E402
from amp_rerun.harvest import build_manifest, fetch_pair  # noqa: E402

MANIFEST = pathlib.Path("data/manifest.json")
RESULTS = pathlib.Path("results/phase0_table.csv")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true",
                        help="re-run discovery instead of using the stored manifest")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    if args.refresh or not MANIFEST.exists():
        manifest = build_manifest(MANIFEST)
    else:
        manifest = json.loads(MANIFEST.read_text())
    print(f"submissions in manifest: {len(manifest)}")

    rows = []
    for record in manifest:
        files = fetch_pair(record)
        library, skipped_lib = read_fasta_report(files["library"])
        top, skipped_top = read_fasta_report(files["top"])
        if len(library) < 1000 or len(top) < 10:
            print(f"  skip {record['repo']}: {len(library)} library, {len(top)} top")
            continue
        row = diagnose(library, top, seed=args.seed)
        row.update(repo=record["repo"], license=record["license"],
                   commit=record["commit"], skipped_library=skipped_lib,
                   skipped_top=skipped_top)
        rows.append(row)
        print(f"  {record['repo']:50s} delta_charge={row['delta_charge_per_residue']:+.3f}")

    table = pl.DataFrame(rows)
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    table.write_csv(RESULTS)

    delta = table["delta_charge_per_residue"].to_numpy()
    excess = table["similarity_excess_z"].to_numpy()
    positive = int((delta > 0).sum())
    print("\n--- phase 0 summary ---")
    print(f"submissions analysed:            {table.height}")
    print(f"pairs internally consistent:     {int((table['top_in_library_fraction'] == 1.0).sum())}")
    print(f"median Cliff's delta (charge):   {np.median(delta):+.3f}")
    print(f"positive sign:                   {positive}/{table.height} "
          f"(sign test p={stats.binomtest(positive, table.height, 0.5).pvalue:.4f})")
    print(f"|delta| >= {DELTA_MEDIUM}:                 {int((np.abs(delta) >= DELTA_MEDIUM).sum())}")
    print(f"redundancy > 3 SD above library: {int((excess > 3).sum())}/{table.height}")


if __name__ == "__main__":
    main()
