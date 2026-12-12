"""Parse the PS21-2102 workbook into inputs/ehe/ehe_counties.parquet and inputs/ehe/ehe_cbos.parquet.

    python scripts/build_ehe_from_workbook.py      # reads inputs/ehe/ehe_counties_2020census_1.xlsx

Only for those who have the workbook (it is not downloadable; otherwise use fetch_ehe_extracts.py). The parsing rules
are copied unchanged from ehe-dashboard-shiny/data_loader.py (load_ehe_counties, load_cbo_directory), which wrote the
extracts the published data carry; only the file locations and the caching around them differ. rebuild_all.py runs
this automatically when the workbook is present. The state tiers (sheet _Tiers) are read by build_reference.py and
build_population.py themselves.

Workbook layout the parser relies on:
  * one sheet per state (sheet name = USPS code): county rows from row 2, columns name, ehe, population, fips, rural,
    cbo_count; a CBO listing follows below a blank row, so parsing stops at the first row without a 5-character FIPS;
  * HIGH_POP_CBO: (state, county name) of the curated high-population set (all 142 counties >= 500k plus 3 sub-500k
    EHE jurisdictions); membership is joined on (state, county_name), not re-derived from a population cut;
  * _Sources-CBO: the CBO directory (cbo_name, county, state, jurisdiction, GEOID);
  * sheets starting with "_" and HIGH_POP_CBO are not state sheets.
Puerto Rico (72) and the U.S. Virgin Islands (78) are dropped, after the high-population join.

# R: readxl::excel_sheets() + readxl::read_excel(sheet = s) per state, dplyr::bind_rows(); arrow::write_parquet()
"""
from __future__ import annotations

import sys

import pandas as pd

from kit_common import EHE_IN, WORKBOOK_NAME

EXCLUDED_PREFIXES = ("72", "78")


def _state_sheets(wb):
    """Per-state tabs only: excludes HIGH_POP_CBO and the _-prefixed sheets."""
    return [s for s in wb.sheetnames if not s.startswith("_") and s != "HIGH_POP_CBO"]


def ehe_counties(wb) -> pd.DataFrame:
    """One row per county: GEOID, state, county_name, population_2020, ehe, rural, cbo_count, high_pop."""
    rows = []
    for sheet in _state_sheets(wb):
        for r in wb[sheet].iter_rows(min_row=2, values_only=True):
            name, ehe, pop, fips, rural, cbo = r[:6]
            if name is None or not isinstance(fips, str) or len(fips) != 5:
                break   # the CBO block / trailing blanks
            rows.append({
                "GEOID": fips,
                "state": sheet,
                "county_name": str(name).strip(),
                "population_2020": pop,
                "ehe": int(ehe or 0),
                "rural": int(rural or 0),
                "cbo_count": int(cbo or 0),
            })
    df = pd.DataFrame(rows)
    hp = {
        (str(r[0]).strip(), str(r[1]).strip())
        for r in wb["HIGH_POP_CBO"].iter_rows(min_row=2, values_only=True)
        if r[0]
    }
    df["high_pop"] = [(s, n) in hp for s, n in zip(df["state"], df["county_name"])]
    # Territory exclusion (PR/USVI): applied last so the join above is total.
    return df[~df["GEOID"].str.startswith(EXCLUDED_PREFIXES)].reset_index(drop=True)


def cbo_directory(wb, counties: pd.DataFrame) -> pd.DataFrame:
    """cbo_name, county, state, jurisdiction, GEOID, population_2020 (population from the county table)."""
    rows = [
        {
            "cbo_name": str(r[0]).strip(),
            "county": str(r[1]).strip() if r[1] else "",
            "state": str(r[2]).strip() if r[2] else "",
            "jurisdiction": str(r[3]).strip() if r[3] else "",
            "GEOID": str(r[4]).strip(),
        }
        for r in wb["_Sources-CBO"].iter_rows(min_row=2, values_only=True)
        if r[0]
    ]
    df = pd.DataFrame(rows)
    df = df[~df["GEOID"].str.startswith(EXCLUDED_PREFIXES)]
    pops = counties[["GEOID", "population_2020"]]
    return df.merge(pops, on="GEOID", how="left").reset_index(drop=True)


def main(argv=None) -> int:
    import openpyxl

    path = EHE_IN / WORKBOOK_NAME
    if not path.exists():
        raise SystemExit(f"{path} not found. Without the workbook, run scripts/fetch_ehe_extracts.py instead.")
    wb = openpyxl.load_workbook(path, data_only=True)
    counties = ehe_counties(wb)
    cbos = cbo_directory(wb, counties)
    counties.to_parquet(EHE_IN / "ehe_counties.parquet", index=False)
    cbos.to_parquet(EHE_IN / "ehe_cbos.parquet", index=False)
    print(f"ehe: {len(counties):,} counties, {len(cbos)} CBOs -> {EHE_IN}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
