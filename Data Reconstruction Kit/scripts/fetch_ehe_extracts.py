"""Fetch the three PS21-2102 (EHE) extracts from the published data release into inputs/ehe/.

    python scripts/fetch_ehe_extracts.py --list   # name, source and size; downloads nothing
    python scripts/fetch_ehe_extracts.py

Why: the EHE county typology, the CBO directory, the state EHE tiers and the 2020 Census county counts come from the
PS21-2102 workbook (ehe_counties_2020census_1.xlsx), which Seth Meyer assembled from public sources. It cannot be
downloaded from CDC or the Census Bureau. If you have the workbook, put it in inputs/ehe/ and skip this script
(rebuild_all.py then parses it). Otherwise this fetches its published extracts (about 80 KB in all):

  ehe/ehe_counties.parquet      one row per county: GEOID, state, county_name, population_2020, ehe, rural,
                                cbo_count, high_pop
  ehe/ehe_cbos.parquet          the CBO directory (cbo_name, county, state, jurisdiction, GEOID, population_2020)
  ehe/ehe_state_tiers.parquet   the workbook's _Tiers sheet (state EHE status and counts)

Each file is checked against the SHA-256 in the release manifest (release_manifest_v1.0.0.json).

# R: download.file(paste0(base, "/shiny-hiv/v1.0.0/ehe/", f), file.path("inputs/ehe", f), mode = "wb")
"""
from __future__ import annotations

import argparse
import sys

from kit_common import EHE_FILES, EHE_IN, download, release_manifest, release_url, sha256


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--list", action="store_true", help="list the files, sources and sizes; download nothing")
    a = ap.parse_args(argv)
    files = release_manifest()["files"]
    for name in EHE_FILES:
        meta = files[f"ehe/{name}"]
        print(f"{name:26s} {meta['bytes']:>8,} bytes  {release_url('ehe/' + name)}")
    if a.list:
        return 0
    bad = 0
    for name in EHE_FILES:
        meta, dest = files[f"ehe/{name}"], EHE_IN / name
        if not (dest.exists() and sha256(dest) == meta["sha256"]):
            download(release_url(f"ehe/{name}"), dest, meta["bytes"])
        ok = sha256(dest) == meta["sha256"]
        bad += not ok
        print(f"  {name}: {'sha256 matches the manifest' if ok else 'SHA-256 DOES NOT MATCH the manifest'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
