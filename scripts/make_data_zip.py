"""Write parquet_data.zip: copies of every parquet (and GeoJSON) file stif-app runs on, with a manifest README
(bytes and md5 of each file, its source, and which reproduction scripts read it).

    uv run python scripts/make_data_zip.py                       # -> parquet_data.zip in the project folder
    uv run python scripts/make_data_zip.py --out ~/Desktop/parquet_data.zip
    uv run python scripts/make_data_zip.py --exclude-restricted  # leave out the PS21-2102 workbook extracts

The reproduction scripts read only the AtlasPlus panel, the population table and the geography files. The three
data/ehe/*.parquet files are extracts of the restricted PS21-2102 workbook: the default includes them (the app runs
on them) and the README flags them as local-use only; --exclude-restricted leaves them out.

# R: zip::zip("parquet_data.zip", files = list.files("data", pattern = "parquet$|geojson$", recursive = TRUE))
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from stif import codegen                                    # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "parquet_data.zip")
    ap.add_argument("--exclude-restricted", action="store_true",
                    help="leave out data/ehe/*.parquet (PS21-2102 workbook extracts)")
    a = ap.parse_args(argv)
    zbytes = codegen.data_zip(include_restricted=not a.exclude_restricted)
    a.out.expanduser().write_bytes(zbytes)
    print(f"wrote {a.out} ({len(zbytes) / 1e6:.1f} MB)"
          + ("" if a.exclude_restricted else "; includes the restricted data/ehe files (see its README)"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
