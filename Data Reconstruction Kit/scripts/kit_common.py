"""Paths, source URLs and small helpers shared by the kit's own scripts (not by the three copied build scripts).

Folder layout (everything under inputs/ and data/ is git-ignored):

    inputs/atlasplus/    AP <CL|GN|SY|HIV> <ST> <YY0>-<YY1>.csv   (AtlasPlus exports; see LLM_ATLASPLUS_EXPORT.md)
    inputs/census/       Census boundary zips and the county adjacency file (download_census_files.py)
    inputs/ehe/          ehe_counties_2020census_1.xlsx, if you have it; otherwise the three ehe/*.parquet
                         extracts from the published data release (fetch_ehe_extracts.py)
    data/                the rebuilt files, laid out as in the app (data/atlas, data/geo, ...)
    data/cache/acs/      ACS 5-year county population, one parquet per year (fetch_acs_population.py)

# R: the equivalent is a kit_common.R sourced at the top of each script (here::here() for the paths).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import urllib.request
from pathlib import Path

KIT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(KIT))                       # so `import stif` and the copied build scripts resolve to the kit

INPUTS = KIT / "inputs"
ATLAS_RAW = INPUTS / "atlasplus"
CENSUS_DIR = INPUTS / "census"
EHE_IN = INPUTS / "ehe"
STAGE = INPUTS / "_stage"                          # temporary layout the copied build scripts expect (rebuild_all.py)
DATA = KIT / "data"
ACS_CACHE = DATA / "cache" / "acs"
SECRETS = KIT / "secrets.toml"

WORKBOOK_NAME = "ehe_counties_2020census_1.xlsx"
EHE_FILES = ("ehe_counties.parquet", "ehe_cbos.parquet", "ehe_state_tiers.parquet")

# Census files: name -> (URL, size in bytes). Sizes are those of the copies the published data were built from;
# all four were still served unchanged on 2026-12-12 (HTTP HEAD).
CENSUS_FILES = {
    "cb_2023_us_county_500k.zip": ("https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_county_500k.zip",
                                   11_630_077),
    "cb_2021_us_county_500k.zip": ("https://www2.census.gov/geo/tiger/GENZ2021/shp/cb_2021_us_county_500k.zip",
                                   11_838_247),
    "cb_2021_us_state_500k.zip": ("https://www2.census.gov/geo/tiger/GENZ2021/shp/cb_2021_us_state_500k.zip",
                                  3_321_661),
    "county_adjacency2025.txt": ("https://www2.census.gov/geo/docs/reference/county_adjacency/county_adjacency2025.txt",
                                 1_062_648),
}

# The published data release (Cloudflare R2, public, read-only). Files are at <base>/<dataset>/<release>/<path>.
# The r2.dev origin is the development address; set SHINY_HIV_DATA_BASE_URL if the release has moved.
RELEASE_BASE = os.environ.get("SHINY_HIV_DATA_BASE_URL",
                              "https://pub-d10927e51f394326bd9e45b781816306.r2.dev").rstrip("/")
DATASET, RELEASE = "shiny-hiv", "v1.0.0"
LOCAL_MANIFEST = KIT / "release_manifest_v1.0.0.json"


def release_url(rel: str) -> str:
    return f"{RELEASE_BASE}/{DATASET}/{RELEASE}/{rel}"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, dest: Path, expect_bytes: int | None = None) -> Path:
    """Download url to dest (write-then-rename, so an interrupted download never looks complete).

    # R: download.file(url, tmp, mode = "wb"); file.rename(tmp, dest)
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "shiny-hiv-data-kit"})
    with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as fh:
        while block := r.read(1 << 20):
            fh.write(block)
    size = tmp.stat().st_size
    if expect_bytes is not None and size != expect_bytes:
        print(f"  note: {dest.name} is {size:,} bytes; the published data were built from a {expect_bytes:,}-byte copy "
              "(the source has changed since)")
    tmp.replace(dest)
    return dest


def release_manifest() -> dict:
    """The release manifest: the kit's own copy, else the published one."""
    if LOCAL_MANIFEST.exists():
        return json.loads(LOCAL_MANIFEST.read_text())
    with urllib.request.urlopen(release_url("manifest.json"), timeout=60) as r:
        return json.loads(r.read())
