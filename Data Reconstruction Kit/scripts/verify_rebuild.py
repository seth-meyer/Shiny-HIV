"""Compare the rebuilt data/ with the published data release v1.0.0.

    python scripts/verify_rebuild.py                    # SHA-256 of each file against release_manifest_v1.0.0.json
    python scripts/verify_rebuild.py --content          # also compare contents of files whose bytes differ
                                                        # (downloads those published files into inputs/_published/)
    python scripts/verify_rebuild.py --against <dir>    # compare contents with a local copy of the published data/

Byte-identical files need the same library versions (requirements.txt) and, for the two population files, the same
floating-point maths library: their AtlasPlus-implied populations pass through exp(log(x)), whose last bit depends on
the platform. --content therefore compares the tables themselves (shape, column names and order, dtypes, values; floats
to a relative 1e-12, reporting the largest difference) and the JSON/GeoJSON structures. With new AtlasPlus exports the panel and the population
files will differ: AtlasPlus revises past years and adds new ones (see README.md, "Reproducing exactly vs updating").

# R: tools::md5sum() / digest::digest(file = f, algo = "sha256"); all.equal(arrow::read_parquet(a), read_parquet(b))
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from kit_common import DATA, INPUTS, download, release_manifest, release_url, sha256


ROUNDING = 1e-12      # largest relative difference still reported as floating-point rounding


def same_content(mine: Path, theirs: Path) -> tuple[bool, str]:
    """(matches, explanation). A table matches if its shape, columns, dtypes and non-float values are identical and
    every float differs from the published value by at most ROUNDING (relative); the largest difference is reported."""
    if mine.suffix != ".parquet":
        a, b = json.loads(mine.read_text()), json.loads(theirs.read_text())
        return (a == b), ("same JSON (bytes differ: formatting)" if a == b else "JSON content differs")
    a, b = pd.read_parquet(mine), pd.read_parquet(theirs)
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return False, f"shape/columns differ: {a.shape} {list(a.columns)} vs {b.shape} {list(b.columns)}"
    worst, notes = 0.0, []
    for c in a.columns:
        x, y = a[c], b[c]
        if x.dtype != y.dtype:
            notes.append(f"{c}: dtype {x.dtype} vs {y.dtype}")
        if pd.api.types.is_float_dtype(x) and pd.api.types.is_float_dtype(y):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            if not np.array_equal(np.isnan(xv), np.isnan(yv)):
                return False, f"{c}: missing values differ"
            ok = ~np.isnan(xv)
            rel = np.abs(xv[ok] - yv[ok]) / np.maximum(np.abs(yv[ok]), 1e-300)
            worst = max(worst, float(rel.max()) if rel.size else 0.0)
        elif not x.equals(y):
            return False, f"{c}: values differ in {int((x.astype(str) != y.astype(str)).sum()):,} rows"
    if notes:
        return False, "; ".join(notes)
    if worst == 0:
        return True, "same table, exactly (bytes differ: parquet metadata)"
    if worst <= ROUNDING:
        return True, f"same table to floating-point rounding (largest relative difference {worst:.1e})"
    return False, f"float values differ (largest relative difference {worst:.1e})"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--content", action="store_true", help="download and compare contents of differing files")
    ap.add_argument("--against", type=Path, default=None, help="local folder laid out like the published data/")
    a = ap.parse_args(argv)
    files = release_manifest()["files"]
    n_bad = 0
    for rel, meta in sorted(files.items()):
        mine = DATA / rel
        if not mine.exists():
            print(f"MISSING    {rel}")
            n_bad += 1
            continue
        if sha256(mine) == meta["sha256"]:
            print(f"identical  {rel}")
            continue
        theirs = None
        if a.against is not None:
            theirs = a.against / rel
        elif a.content:
            theirs = download(release_url(rel), INPUTS / "_published" / rel, meta["bytes"])
        if theirs is None:
            print(f"DIFFERENT  {rel}  (bytes; rerun with --content to compare contents)")
            n_bad += 1
            continue
        ok, why = same_content(mine, theirs)
        print(f"{'same' if ok else 'DIFFERENT':10s} {rel}  {why}")
        n_bad += not ok
    print(f"\n{len(files) - n_bad} of {len(files)} files match the published release")
    return 1 if n_bad else 0


if __name__ == "__main__":
    sys.exit(main())
