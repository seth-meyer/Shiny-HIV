"""Check the AtlasPlus exports in inputs/atlasplus/ before building: names, coverage, layout, filters and contents.

    python scripts/check_atlasplus_exports.py              # or --raw <folder>
    python scripts/check_atlasplus_exports.py --missing    # only the list of exports still to make

Expected: four exports per jurisdiction (50 states + DC; Puerto Rico is optional and dropped by the build), named
    AP <CODE> <ST> <YY0>-<YY1>.csv     CODE = HIV (diagnoses + prevalence together), CL, GN or SY
e.g. "AP HIV WI 08-24.csv", "AP CL WI 00-23.csv". Each file is checked for:
  * the Result-table layout: a line "Indicator,Year,Geography,FIPS,Cases,Rate per 100000" (DC: no Geography/FIPS
    columns; Alabama's HIV export lacks the FIPS header but not the FIPS values; both are handled). An export made
    from "Underlying data" (extra State, County, Age Group ... columns) is rejected: the parser would misread it;
  * the filters in the Title line: HIV "| All races/ethnicities | Both sexes | Ages 13 years and older | All
    transmission categories"; STIs the same with "All age groups";
  * the indicators (HIV: "HIV diagnoses" and "HIV prevalence"; CL "Chlamydia"; GN "Gonorrhea"; SY "Primary and
    Secondary Syphilis"), parsed by build_atlas_panel.parse_file, the build's own parser;
  * rows of other states (an export of several states under one name): they would be dropped by the build;
  * the years in the file against the years in its name.
Exit status 0 only if every jurisdiction has all four exports and no file has an error.

# R: purrr::map(files, check_one) |> dplyr::bind_rows(); tidyr::pivot_wider() for the coverage matrix.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from kit_common import ATLAS_RAW

import build_atlas_panel as bap  # noqa: E402  (the copied build script)
from stif.config import FIPS_TO_USPS  # noqa: E402

CODES = ("HIV", "CL", "GN", "SY")
FILTERS = {"HIV": "| All races/ethnicities | Both sexes | Ages 13 years and older | All transmission categories",
           "STI": "| All races/ethnicities | Both sexes | All age groups | All transmission categories"}
HEADERS = ("Indicator,Year,Geography,FIPS,Cases,Rate per 100000",
           "Indicator,Year,Geography,Cases,Rate per 100000",          # AL HIV: FIPS values without the FIPS header
           "Indicator,Year,Cases,Rate per 100000")                    # DC: one county, no geography columns
JURISDICTIONS = sorted(FIPS_TO_USPS.values())


def check_file(path: Path) -> tuple[list[str], list[str], dict]:
    """Errors, warnings and a summary for one export."""
    errors, warnings = [], []
    m = bap.NAME_RE.match(path.name)
    code, st, y0, y1 = m.group(1), m.group(2), 2000 + int(m.group(3)), 2000 + int(m.group(4))
    text = path.read_bytes().decode("utf-8-sig", errors="replace")
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    header = next((ln.strip() for ln in lines if ln.startswith("Indicator,Year")), None)
    if header is None:
        errors.append("no 'Indicator,Year,...' header line: not an AtlasPlus table export")
        return errors, warnings, {}
    if header not in HEADERS:
        errors.append(f"unexpected columns '{header}': export from the Result table, not 'Underlying data'")
    title = next((ln for ln in lines if ln.startswith("Title:")), "")
    want = FILTERS["HIV" if code == "HIV" else "STI"]
    if want not in title:
        errors.append(f"Title line does not end with the expected filters: {want}")
    if not lines[0].lstrip('"').startswith("Date Printed:"):
        warnings.append("first line is not 'Date Printed: ...'")
    try:
        df = bap.parse_file(path)
    except Exception as exc:                                   # noqa: BLE001  (report, keep checking other files)
        errors.append(f"parser error: {exc}")
        return errors, warnings, {}
    raw_rows = sum(1 for ln in lines[lines.index(next(x for x in lines if x.startswith("Indicator,Year"))) + 1:]
                   if ln.strip())
    if len(df) < raw_rows:
        warnings.append(f"{raw_rows - len(df)} of {raw_rows} rows are not {st} counties and will be dropped")
    want_ind = set(bap.INDICATORS[code])
    if set(df["indicator"]) != want_ind:
        errors.append(f"indicators {sorted(set(df['indicator']))}, expected {sorted(want_ind)}")
    years = df["year"].dropna()
    if len(years) and (int(years.min()) != y0 or int(years.max()) != y1):
        warnings.append(f"years {int(years.min())}-{int(years.max())} but the name says {y0}-{y1}")
    return errors, warnings, {"rows": len(df), "counties": df["fips"].nunique(),
                              "suppressed": int((df["cases_flag"] == "Data suppressed").sum())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--raw", type=Path, default=ATLAS_RAW, help="folder holding the AP *.csv exports")
    ap.add_argument("--missing", action="store_true", help="only list the exports still missing")
    a = ap.parse_args(argv)
    files = sorted(a.raw.glob("*.csv")) if a.raw.exists() else []
    named = [p for p in files if bap.NAME_RE.match(p.name)]
    have = {(bap.NAME_RE.match(p.name).group(1), bap.NAME_RE.match(p.name).group(2)) for p in named}
    missing = [f"AP {c} {s}" for s in JURISDICTIONS for c in CODES if (c, s) not in have]
    if a.missing:
        print("\n".join(missing) if missing else "nothing missing")
        return 1 if missing else 0

    n_err = 0
    for p in files:
        if p not in named:
            print(f"BAD NAME  {p.name}: expected 'AP <HIV|CL|GN|SY> <ST> <YY0>-<YY1>.csv'")
            n_err += 1
    dup = {}
    for p in named:
        key = bap.NAME_RE.match(p.name).group(1, 2)
        dup.setdefault(key, []).append(p.name)
    for key, names in dup.items():
        if len(names) > 1:
            print(f"NOTE      {' and '.join(names)}: overlapping exports; the build keeps, per county-year, the "
                  "file with the later end year, then the newer file")
    for p in named:
        if bap.NAME_RE.match(p.name).group(2) not in JURISDICTIONS:
            print(f"skipped   {p.name:24s} not a state or DC (the build drops it; Puerto Rico: D-02)")
            continue
        errors, warnings, info = check_file(p)
        n_err += bool(errors)
        status = "ERROR" if errors else ("WARN" if warnings else "ok")
        detail = (f"{info['rows']:>6,} rows {info['counties']:>4} counties {info['suppressed']:>5,} suppressed"
                  if info else "")
        print(f"{status:9s} {p.name:24s} {detail}")
        for msg in errors + warnings:
            print(f"            - {msg}")
    extra = sorted({s for _, s in have} - set(JURISDICTIONS))
    print(f"\n{len(named)} exports; {len(JURISDICTIONS) * len(CODES) - len(missing)} of "
          f"{len(JURISDICTIONS) * len(CODES)} required (51 jurisdictions x 4) present"
          + (f"; also {', '.join(extra)} (not used)" if extra else ""))
    if missing:
        print(f"missing ({len(missing)}): " + ", ".join(missing))
    print(f"files with errors: {n_err}")
    return 0 if not missing and not n_err else 1


if __name__ == "__main__":
    sys.exit(main())
