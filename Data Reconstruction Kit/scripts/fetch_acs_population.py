"""Fetch ACS 5-year county total population (table B01003, variable B01003_001E) into data/cache/acs/.

    python scripts/fetch_acs_population.py 2010-2024

NEEDS A CENSUS API KEY (free): see CENSUS_API_KEY.md. The key is read from the CENSUS_API_KEY environment variable,
else from secrets.toml in the kit folder (CENSUS_API_KEY = "..."). It is never printed or written anywhere, and
secrets.toml is git-ignored.

One request per year: https://api.census.gov/data/<year>/acs/acs5?get=NAME,B01003_001E&for=county:*&in=state:*
Each year is written as data/cache/acs/acs5_population_<year>.parquet (GEOID, year, population); a year already
cached is skipped. The download itself is build_population.fetch_acs, the function the published data were built
with, called unchanged. The published data use the 2010-2024 releases (fetched 2026-11-18).

# R: tidycensus::get_acs(geography = "county", variables = "B01003_001", year = y, survey = "acs5")
"""
from __future__ import annotations

import argparse
import os
import sys
import tomllib

from kit_common import ACS_CACHE, SECRETS

import build_population  # noqa: E402  (the copied build script; kit_common put the kit on sys.path)


def have_key() -> bool:
    if os.environ.get("CENSUS_API_KEY"):
        return True
    if SECRETS.exists():
        return bool(tomllib.loads(SECRETS.read_text()).get("CENSUS_API_KEY"))
    return False


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("years", help="a year or a range, e.g. 2023 or 2010-2024")
    a = ap.parse_args(argv)
    lo, _, hi = a.years.partition("-")
    years = list(range(int(lo), int(hi or lo) + 1))
    missing = [y for y in years if not (ACS_CACHE / f"acs5_population_{y}.parquet").exists()]
    if not missing:
        print(f"ACS {years[0]}-{years[-1]} already cached in {ACS_CACHE}")
        return 0
    if not have_key():
        raise SystemExit("No Census API key. Get one free at https://api.census.gov/data/key_signup.html, then either\n"
                         "  export CENSUS_API_KEY=<your key>\n"
                         f"or put the line  CENSUS_API_KEY = \"<your key>\"  in {SECRETS} (git-ignored).\n"
                         "See CENSUS_API_KEY.md.")
    build_population.fetch_acs(missing, ACS_CACHE, SECRETS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
