"""Build the national county panel, data/atlas/atlas_county_panel.parquet, from CDC AtlasPlus CSV exports.

    uv run python scripts/build_atlas_panel.py --raw "<HW5>/data/raw"

Input: the HW5 exports, `AP <CL|GN|SY|HIV> <ST> <YR0>-<YR1>.csv` (208 files, 52 jurisdictions, downloaded 2026-10-29).
The parser is HW5's st_parquet.py, vendored unchanged in behaviour: it reads rows by content (AP HIV AL has a
five-column header over six-column rows), handles DC's missing FIPS, thousands separators, "(COVID-19 Pandemic)" year
labels, and keeps "Data suppressed" / "Data not available" as flags, never as zeros.

Output (one row per county x measure x year, 50 states + DC; Puerto Rico is dropped, DECISIONS D-02):
    state, fips, county, disease, year, cases, rate, cases_flag, rate_flag,
    obs_status, cases_lo, cases_hi, prev_status, status_changed, run_length, source_file
plus data/atlas/atlas_manifest.csv (rows, years and status shares per state and measure).

# R: readr::read_lines() + a row parser, then dplyr::bind_rows(); arrow::write_parquet() at the end.
"""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stif import suppression as sp                                   # noqa: E402
from stif.config import ATLAS_MANIFEST, ATLAS_PANEL, FIPS_TO_USPS  # noqa: E402

NAME_RE = re.compile(r"^AP (SY|HIV|GN|CL) ([A-Z]{2}) (\d{2})-(\d{2})\.csv$")
INDICATORS = {
    "CL": {"Chlamydia": "chlamydia"},
    "GN": {"Gonorrhea": "gonorrhea"},
    "SY": {"Primary and Secondary Syphilis": "syphilis"},
    "HIV": {"HIV diagnoses": "hiv_diagnoses", "HIV prevalence": "hiv_prevalence"},
}
USPS_TO_FIPS = {v: k for k, v in FIPS_TO_USPS.items()}
SINGLE_COUNTY = {"DC": ("11001", "District of Columbia, DC")}
FIPS_RE = re.compile(r"\d{5}")
NUMBER_RE = re.compile(r"-?[\d,]*\.?\d+")
KEY = ["fips", "disease", "year"]


def _number(text: str):
    t = text.strip()
    if NUMBER_RE.fullmatch(t):
        return float(t.replace(",", "")), None
    return float("nan"), (t or "Blank")


def parse_file(path: Path) -> pd.DataFrame:
    """One AtlasPlus CSV -> long frame (HW5 st_parquet.parse_file)."""
    m = NAME_RE.match(path.name)
    if not m:
        raise ValueError(f"{path.name}: not an 'AP <X> <ST> <YR0>-<YR1>.csv' file")
    code, st = m.group(1), m.group(2)
    text = path.read_bytes().decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    head = next(i for i, ln in enumerate(lines) if ln.startswith("Indicator,Year"))
    rows = []
    for row in csv.reader(io.StringIO("\n".join(lines[head + 1:]))):
        if not row or not any(c.strip() for c in row) or len(row) < 4:
            continue
        indicator, year_text, middle, cases_text, rate_text = row[0], row[1], row[2:-2], row[-2], row[-1]
        fips = next((c.strip() for c in middle if FIPS_RE.fullmatch(c.strip())), None)
        geo = next((c.strip() for c in middle if c.strip() and not FIPS_RE.fullmatch(c.strip())), None)
        if fips is None and geo is None:
            if st not in SINGLE_COUNTY:
                continue
            fips, geo = SINGLE_COUNTY[st]
        year = re.match(r"\d{4}", year_text.strip())
        cases, cases_flag = _number(cases_text)
        rate, rate_flag = _number(rate_text)
        rows.append((indicator.strip(), int(year.group()) if year else None, geo, fips, cases, rate,
                     cases_flag, rate_flag))
    df = pd.DataFrame(rows, columns=["indicator", "year", "geography", "fips", "cases", "rate",
                                     "cases_flag", "rate_flag"])
    allowed = INDICATORS[code]
    bad = sorted(set(df["indicator"]) - set(allowed))
    if bad:
        raise ValueError(f"{path.name}: indicator(s) {bad} do not belong in an {code} file")
    df = df[df["fips"].str.startswith(USPS_TO_FIPS.get(st, "??"))]
    df["disease"] = df["indicator"].map(allowed)
    df["state"] = st
    df["source_file"] = path.name
    df["_file_end"] = 2000 + int(m.group(4))
    df["_mtime"] = path.stat().st_mtime
    return df


def build(raw: Path) -> pd.DataFrame:
    files = sorted(p for p in raw.glob("AP *.csv") if NAME_RE.match(p.name))
    files = [p for p in files if NAME_RE.match(p.name).group(2) in USPS_TO_FIPS]   # 50 states + DC (no PR)
    if not files:
        raise SystemExit(f"No AtlasPlus CSVs found in {raw}")
    df = pd.concat([parse_file(p) for p in files], ignore_index=True)
    # Overlapping downloads: the later end year, then the newer file, wins (HW5 rule).
    df = df.sort_values(["_file_end", "_mtime"]).drop_duplicates(KEY, keep="last")
    df["county"] = df["geography"].str.replace(r",\s*[A-Z]{2}$", "", regex=True)
    df["year"] = df["year"].astype("int16")
    df["obs_status"] = sp.obs_status(df["cases"], df["cases_flag"])
    df = pd.concat([df.reset_index(drop=True),
                    sp.censor_bounds(df["obs_status"], df["cases"].reset_index(drop=True),
                                     df["disease"].reset_index(drop=True))], axis=1)
    df = sp.add_status_dynamics(df)
    for c in ("state", "fips", "county", "disease", "cases_flag", "rate_flag", "source_file"):
        df[c] = df[c].astype("string")
    cols = ["state", "fips", "county", "disease", "year", "cases", "rate", "cases_flag", "rate_flag", "obs_status",
            "cases_lo", "cases_hi", "prev_status", "status_changed", "run_length", "source_file"]
    return df[cols].sort_values(["state", "disease", "fips", "year"]).reset_index(drop=True)


def manifest(df: pd.DataFrame) -> pd.DataFrame:
    g = df.groupby(["state", "disease"])
    out = g.agg(rows=("fips", "size"), counties=("fips", "nunique"), first_year=("year", "min"),
                last_year=("year", "max")).reset_index()
    shares = (pd.crosstab([df["state"], df["disease"]], df["obs_status"].astype(str), normalize="index")
              .add_prefix("share_").reset_index())
    out = out.merge(shares, on=["state", "disease"], how="left")
    out["rate_missing_with_count"] = g.apply(lambda d: int((d["rate"].isna() & d["cases"].notna()).sum()),
                                             include_groups=False).to_numpy()
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--raw", type=Path, required=True, help="folder holding the AP *.csv exports")
    a = ap.parse_args(argv)
    df = build(a.raw)
    ATLAS_PANEL.parent.mkdir(parents=True, exist_ok=True)
    tmp = ATLAS_PANEL.with_suffix(".tmp")
    df.to_parquet(tmp, index=False)
    tmp.replace(ATLAS_PANEL)
    manifest(df).to_csv(ATLAS_MANIFEST, index=False)
    print(f"{len(df):,} rows, {df['fips'].nunique():,} counties, {df['state'].nunique()} jurisdictions -> "
          f"{ATLAS_PANEL.relative_to(ROOT)}")
    print(df.groupby("disease")["obs_status"].value_counts().unstack().to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
