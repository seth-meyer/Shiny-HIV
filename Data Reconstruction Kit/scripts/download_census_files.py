"""Download the Census boundary and adjacency files into inputs/census/ (no API key needed).

    python scripts/download_census_files.py --list     # name, source and size of each file; downloads nothing
    python scripts/download_census_files.py            # download whatever is missing (about 28 MB in all)

Files (U.S. Census Bureau, public domain):
  cb_2023_us_county_500k.zip   2023 cartographic boundary counties, 1:500,000 (the app's county map, centroids, areas)
  cb_2021_us_county_500k.zip   2021 counties: only Connecticut's eight legacy counties are used (they carry the
                               2000-2021 STI data; 2022+ Connecticut reports by planning region)
  cb_2021_us_state_500k.zip    2021 state outlines
  county_adjacency2025.txt     county adjacency file, 2025 (queen contiguity with shared-boundary lengths)

A file already present with the expected size is skipped. Instead of downloading, you can copy the same files from
anywhere you already keep them; the build only needs them in inputs/census/ under these names.

# R: purrr::iwalk(files, function(url, name) download.file(url, file.path("inputs/census", name), mode = "wb"))
"""
from __future__ import annotations

import argparse
import sys

from kit_common import CENSUS_DIR, CENSUS_FILES, download


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--list", action="store_true", help="list the files, sources and sizes; download nothing")
    a = ap.parse_args(argv)
    total = sum(size for _, size in CENSUS_FILES.values())
    for name, (url, size) in CENSUS_FILES.items():
        dest = CENSUS_DIR / name
        have = dest.exists() and dest.stat().st_size == size
        print(f"{name:30s} {size / 1e6:6.1f} MB  {'present' if have else 'missing':8s} {url}")
    print(f"{'total':30s} {total / 1e6:6.1f} MB")
    if a.list:
        return 0
    for name, (url, size) in CENSUS_FILES.items():
        dest = CENSUS_DIR / name
        if dest.exists() and dest.stat().st_size == size:
            continue
        print(f"downloading {name} ...")
        download(url, dest, size)
    print(f"done: {CENSUS_DIR}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
