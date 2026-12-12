"""Rebuild every data file of the Shiny-HIV data release into data/, from the inputs in inputs/.

    python scripts/rebuild_all.py                     # build; fetches missing ACS years (needs a Census API key)
    python scripts/rebuild_all.py --acs-years 2010-2024 --no-fetch

Prerequisites (README.md, steps 1-4):
  inputs/atlasplus/AP *.csv        the AtlasPlus exports (LLM_ATLASPLUS_EXPORT.md; check_atlasplus_exports.py)
  inputs/census/*                  download_census_files.py
  inputs/ehe/                      the PS21-2102 workbook ehe_counties_2020census_1.xlsx if you have it, else the three
                                   published extracts (fetch_ehe_extracts.py)
  data/cache/acs/                  ACS 5-year population (fetch_acs_population.py, or fetched here)

Steps, in the order the published data were built (README of Shiny-HIV, "Rebuild data/ from the sources"):
  1. build_atlas_panel.py   -> data/atlas/atlas_county_panel.parquet, atlas_manifest.csv
  2. build_reference.py     -> data/geo/*, data/ehe/*, data/reference/*
  3. build_population.py    -> data/population/county_population.parquet, state_population.parquet
The three build scripts are unchanged copies from Shiny-HIV/scripts. They expect the source folders of the original
project (HW5 and ehe-dashboard-shiny), so this script stages the inputs in that layout under inputs/_stage/ and passes
those folders, exactly as the original command lines did.

Without the workbook, step 2 copies the published ehe/*.parquet extracts instead of extracting them, and step 3
attaches the state EHE tiers from ehe_state_tiers.parquet instead of the workbook's _Tiers sheet; everything else
runs the same functions. Both routes give the published files (verify_rebuild.py).

# R: source() the three build scripts in order; fs::link_create() or file.copy() for the staging folders.
"""
from __future__ import annotations

import argparse
import shutil
import sys

import pandas as pd

from kit_common import (ACS_CACHE, ATLAS_RAW, CENSUS_DIR, CENSUS_FILES, DATA, EHE_FILES, EHE_IN, KIT, STAGE,
                        WORKBOOK_NAME)

import build_atlas_panel  # noqa: E402  (the copied build scripts; kit_common put the kit on sys.path)
import build_population  # noqa: E402
import build_reference  # noqa: E402
from stif.config import EHE_CBOS, EHE_COUNTIES, EHE_TIERS, POPULATION, STATE_POPULATION  # noqa: E402


def _need(path, hint: str) -> None:
    if not path.exists():
        raise SystemExit(f"missing {path.relative_to(KIT)}: {hint}")


def stage(with_workbook: bool) -> tuple:
    """Copy the inputs into the folder layout the original command lines pointed at: <hw5>/data/shapes/... and
    <ehe-dashboard>/data/... Copies (not links) keep it portable; they are about 30 MB and removed afterwards."""
    hw5, ehe = STAGE / "hw5", STAGE / "ehe-dashboard-shiny"
    shutil.rmtree(STAGE, ignore_errors=True)
    (hw5 / "data" / "shapes").mkdir(parents=True)
    (ehe / "data").mkdir(parents=True)
    for name in ("cb_2023_us_county_500k.zip", "cb_2021_us_state_500k.zip"):
        shutil.copy2(CENSUS_DIR / name, hw5 / "data" / "shapes" / name)
    shutil.copy2(CENSUS_DIR / "cb_2021_us_county_500k.zip", ehe / "data" / "cb_2021_us_county_500k.zip")
    for name in ("ehe_counties.parquet", "ehe_cbos.parquet") + ((WORKBOOK_NAME,) if with_workbook else ()):
        shutil.copy2(EHE_IN / name, ehe / "data" / name)
    return hw5, ehe


def state_table_from_tiers(county: pd.DataFrame) -> pd.DataFrame:
    """build_population.state_table, with the tiers read from the published ehe_state_tiers.parquet (the workbook's
    _Tiers sheet as build_reference.build_ehe saved it) instead of the workbook."""
    st = build_population.state_table(county, None)
    tiers = pd.read_parquet(EHE_IN / "ehe_state_tiers.parquet").dropna(subset=["state"])
    tiers = tiers.rename(columns={"population_2020_census": "tier_population_2020"})
    return st.merge(tiers[["state", "ehe_status", "n_ehe_counties", "largest_non_ehe_county",
                           "largest_non_ehe_pop"]], on="state", how="left")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--acs-years", default="2010-2024", help="ACS 5-year releases to include (default 2010-2024)")
    ap.add_argument("--no-fetch", action="store_true", help="never call the Census API; use data/cache/acs as it is")
    ap.add_argument("--keep-stage", action="store_true", help="keep inputs/_stage/ for inspection")
    a = ap.parse_args(argv)

    # ---- inputs -------------------------------------------------------------------------------------------------
    if not any(ATLAS_RAW.glob("AP *.csv")):
        raise SystemExit(f"no AtlasPlus exports in {ATLAS_RAW.relative_to(KIT)}: see LLM_ATLASPLUS_EXPORT.md")
    for name in CENSUS_FILES:
        _need(CENSUS_DIR / name, "run scripts/download_census_files.py")
    with_workbook = (EHE_IN / WORKBOOK_NAME).exists()
    if with_workbook:
        import build_ehe_from_workbook
        build_ehe_from_workbook.main([])
    else:
        for name in EHE_FILES:
            _need(EHE_IN / name, f"put {WORKBOOK_NAME} in inputs/ehe/ or run scripts/fetch_ehe_extracts.py")
    lo, _, hi = a.acs_years.partition("-")
    years = range(int(lo), int(hi or lo) + 1)
    missing = [y for y in years if not (ACS_CACHE / f"acs5_population_{y}.parquet").exists()]
    if missing and not a.no_fetch:
        import fetch_acs_population
        fetch_acs_population.main([f"{missing[0]}-{missing[-1]}"])
    elif missing:
        print(f"warning: ACS years {missing} are not cached; the population file will lack them")
    print(f"route: {'PS21-2102 workbook' if with_workbook else 'published ehe/*.parquet extracts'}")

    # ---- 1. AtlasPlus panel ---------------------------------------------------------------------------------------
    build_atlas_panel.main(["--raw", str(ATLAS_RAW)])

    # ---- 2. geography, adjacency, EHE, default regions -------------------------------------------------------------
    hw5, ehe = stage(with_workbook)
    adjacency = CENSUS_DIR / "county_adjacency2025.txt"
    if with_workbook:
        build_reference.main(["--hw5", str(hw5), "--ehe-dashboard", str(ehe), "--adjacency", str(adjacency)])
    else:
        build_reference.build_geo(hw5, ehe)
        build_reference.build_adjacency(adjacency)
        for name, dest in zip(EHE_FILES, (EHE_COUNTIES, EHE_CBOS, EHE_TIERS)):
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(EHE_IN / name, dest)
        print("ehe: published extracts copied")
        build_reference.build_default_regions()
        (DATA / "reference").mkdir(parents=True, exist_ok=True)
        shutil.copy2(adjacency, DATA / "reference" / adjacency.name)

    # ---- 3. population ----------------------------------------------------------------------------------------------
    if with_workbook:
        build_population.main(["--ehe-dashboard", str(ehe)])
    else:
        county = build_population.build(ehe, [ACS_CACHE, ehe / "data" / "cache" / "acs"])
        POPULATION.parent.mkdir(parents=True, exist_ok=True)
        county.to_parquet(POPULATION, index=False)
        state_table_from_tiers(county).to_parquet(STATE_POPULATION, index=False)
        print(county.groupby("source").agg(rows=("fips", "size"), counties=("fips", "nunique"),
                                           first=("year", "min"), last=("year", "max")).to_string())

    if not a.keep_stage:
        shutil.rmtree(STAGE, ignore_errors=True)
    print(f"\ndone: {DATA}. Next: python scripts/verify_rebuild.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
