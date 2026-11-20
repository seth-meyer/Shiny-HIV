"""Build data/population/county_population.parquet and state_population.parquet.

    uv run python scripts/build_population.py --ehe-dashboard "<Paper 1>/ehe-dashboard-shiny"
    uv run python scripts/build_population.py --ehe-dashboard ... --fetch-acs 2010-2024   # on the Mac, needs network

One long table, one row per county x year x source. It is the single population source for the Population tab, for the
STI index's population weights and for the 13+ denominators that the suppression toggle needs (DECISIONS D-05):

  source         years        what
  acs5           cached years ACS 5-year total population, B01003_001E (data/cache/acs/, then the dashboard's cache);
                              retired codes recoded to current ones (ACS_RECODE)
  census2020     2020         2020 Census count from the PS21-2102 workbook (ehe_counties.parquet, population_2020)
  atlas_total    2000-2024    total population implied by AtlasPlus STI rates: median over the three STIs of
                              cases / rate x 100,000, county by county
  atlas_13plus   2008-2024    population aged 13+ implied by AtlasPlus HIV rates (prevalence first, then diagnoses)

`method` says how each value was obtained: published | recoded | merged (ACS, see ACS_RECODE) | implied | interpolated (log-linear inside a county's implied
years) | carried (nearest implied year held flat outside them) | state_share (13+ only: atlas_total x the state's median
13+ share, for counties whose HIV rates are never published).

ACS years that are not cached are fetched with --fetch-acs only (Census API key from CENSUS_API_KEY or the dashboard's
secrets.toml). The key is never printed or written anywhere.

# R: tidyr::pivot_longer(); zoo::na.approx(log(pop), rule = 2) within county for the interpolation.
"""
from __future__ import annotations

import argparse
import os
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stif.config import ATLAS_PANEL, FIPS_TO_USPS, POPULATION, STATE_POPULATION  # noqa: E402

MIN_RATE_FOR_SHARE = 50.0     # implied population is precise to < 0.1% above this rate (1-decimal rounding)


def implied(panel: pd.DataFrame, diseases: tuple[str, ...]) -> pd.DataFrame:
    """Median implied population per fips-year over the given measures (published cases > 0 and rate > 0)."""
    d = panel[panel["disease"].isin(diseases) & (panel["cases"] > 0) & (panel["rate"] > 0)].copy()
    d["pop"] = d["cases"].astype(float) / d["rate"].astype(float) * 1e5
    d["w"] = d["rate"].astype(float)     # precision rises with the rate; keep the median, but drop tiny-rate noise
    return d.groupby(["fips", "year"])["pop"].median().rename("pop").reset_index()


def fill_within_county(imp: pd.DataFrame, years: range) -> pd.DataFrame:
    """Log-linear interpolation between a county's implied years, flat beyond them. Returns fips, year, pop, method."""
    wide = np.log(imp.pivot(index="fips", columns="year", values="pop")).reindex(columns=list(years))
    inside = wide.interpolate(axis=1, limit_area="inside")
    full = inside.ffill(axis=1).bfill(axis=1)
    method = pd.DataFrame("carried", index=wide.index, columns=wide.columns)
    method[inside.notna()] = "interpolated"
    method[wide.notna()] = "implied"
    out = np.exp(full).stack().rename("population").reset_index()
    out = out.merge(method.stack().rename("method").reset_index(), on=["fips", "year"])
    return out


# Retired county codes in ACS vintages, mapped to the codes AtlasPlus and the 2023 map use (DECISIONS D-28).
# Renames keep their boundaries, so the value carries over unchanged; Bedford city's 2013 merger into Bedford County is a
# sum of the two published estimates. Valdez-Cordova (02261) was split in 2019 into Chugach (02063) and Copper River
# (02066); splitting its population would invent data, so it keeps its own code.
ACS_RECODE = {
    "46113": ("46102", "recoded"),     # Shannon County SD -> Oglala Lakota County (renamed 2015)
    "02270": ("02158", "recoded"),     # Wade Hampton Census Area AK -> Kusilvak Census Area (renamed 2015)
    "51515": ("51019", "merged"),      # Bedford city VA -> Bedford County (merged 2013)
}


def read_acs(acs_dirs: list[Path]) -> pd.DataFrame | None:
    """Every cached ACS year (this project's cache first, then the dashboard's), with retired codes recoded.

    `method` is published, recoded (a renamed county's value under its current code) or merged (Bedford County with
    Bedford city added, for the years the city was separate).

    # R: dplyr::mutate(fips = dplyr::recode(fips, !!!recode_map)) |> group_by(fips, year) |> summarise(sum(population))
    """
    seen, parts = set(), []
    for acs_dir in acs_dirs:
        if not acs_dir.exists():
            continue
        for f in sorted(acs_dir.glob("acs5_population_*.parquet")):
            if f.name in seen:
                continue
            seen.add(f.name)
            a = pd.read_parquet(f)
            parts.append(pd.DataFrame({"fips": a["GEOID"].astype(str).str.zfill(5), "year": a["year"].astype(int),
                                       "population": a["population"].astype(float)}))
    if not parts:
        return None
    acs = pd.concat(parts, ignore_index=True)
    if acs.duplicated(["fips", "year"]).any():
        raise SystemExit("ACS cache has duplicate county-years; check data/cache/acs.")
    old = acs["fips"].map(lambda f: ACS_RECODE.get(f, (f, "published"))[0])
    how = acs["fips"].map(lambda f: ACS_RECODE.get(f, (f, "published"))[1])
    acs = acs.assign(fips=old, how=how)
    # A rename must never meet its new code in the same year (that would double count); only the merger may.
    clash = acs[acs.duplicated(["fips", "year"], keep=False)]
    bad = clash[~clash["fips"].isin([new for new, kind in ACS_RECODE.values() if kind == "merged"])]
    if len(bad):
        raise SystemExit(f"Recoded ACS codes collide with existing codes: {sorted(set(bad['fips']))}")
    g = acs.groupby(["fips", "year"], as_index=False).agg(population=("population", "sum"), n=("how", "size"),
                                                          how=("how", lambda h: "recoded" if (h == "recoded").any()
                                                               else "published"))
    g["method"] = np.where(g["n"] > 1, "merged", g["how"])
    return g[["fips", "year", "population", "method"]].assign(source="acs5")


def build(ehe_dir: Path | None, acs_dirs: list[Path]) -> pd.DataFrame:
    panel = pd.read_parquet(ATLAS_PANEL)
    panel = panel.assign(cases=panel["cases"].astype(float), rate=panel["rate"].astype(float))
    states = panel.drop_duplicates("fips").set_index("fips")["state"]
    frames = []

    tot = fill_within_county(implied(panel, ("chlamydia", "gonorrhea", "syphilis")), range(2000, 2025))
    frames.append(tot.assign(source="atlas_total"))

    # 13+: prevalence is the primary source (larger counts, so a finer rate); diagnoses fill county-years without it.
    prev = implied(panel, ("hiv_prevalence",))
    dx = implied(panel, ("hiv_diagnoses",))
    imp13 = pd.concat([prev, dx[~dx.set_index(["fips", "year"]).index.isin(prev.set_index(["fips", "year"]).index)]])
    p13 = fill_within_county(imp13, range(2008, 2025))
    # Counties with no published HIV rate at all: atlas_total x the state's median 13+ share.
    both = (imp13.merge(implied(panel, ("chlamydia", "gonorrhea", "syphilis")).rename(columns={"pop": "tot"}),
                        on=["fips", "year"]))
    rate_ok = (panel[panel["disease"] == "hiv_prevalence"].set_index(["fips", "year"])["rate"] >= MIN_RATE_FOR_SHARE)
    both = both[both.set_index(["fips", "year"]).index.isin(rate_ok[rate_ok].index)]
    both["share"] = both["pop"] / both["tot"]
    both["state"] = both["fips"].map(states)
    share = both.groupby(["state", "fips"])["share"].median().groupby("state").median()
    missing = sorted(set(tot["fips"]) - set(p13["fips"]))
    fill = tot[tot["fips"].isin(missing) & tot["year"].between(2008, 2024)].copy()
    fill["population"] = fill["population"] * fill["fips"].map(states).map(share)
    fill["method"] = "state_share"
    p13 = pd.concat([p13, fill.dropna(subset=["population"])], ignore_index=True)
    frames.append(p13.assign(source="atlas_13plus"))

    if ehe_dir is not None:
        ehe = pd.read_parquet(ehe_dir / "data" / "ehe_counties.parquet")
        frames.append(pd.DataFrame({"fips": ehe["GEOID"].astype(str), "year": 2020,
                                    "population": ehe["population_2020"].astype(float),
                                    "method": "published", "source": "census2020"}))
    acs = read_acs(acs_dirs)
    if acs is not None:
        frames.append(acs)

    out = pd.concat(frames, ignore_index=True)
    out["fips"] = out["fips"].astype(str).str.zfill(5)
    out = out[out["fips"].str[:2].isin(FIPS_TO_USPS)].copy()
    out["state"] = out["fips"].str[:2].map(FIPS_TO_USPS)
    out["year"] = out["year"].astype("int16")
    out = out[["fips", "state", "year", "source", "population", "method"]]
    return out.sort_values(["source", "fips", "year"]).reset_index(drop=True)


def fetch_acs(years: list[int], acs_dir: Path, key_file: Path | None) -> None:
    """Download ACS 5-year county population for the given years into acs_dir (skips cached years)."""
    key = os.environ.get("CENSUS_API_KEY")
    if not key and key_file and key_file.exists():
        key = tomllib.loads(key_file.read_text()).get("CENSUS_API_KEY")
    if not key:
        raise SystemExit("No Census API key: set CENSUS_API_KEY or keep secrets.toml in the dashboard folder.")
    import json
    import urllib.request

    acs_dir.mkdir(parents=True, exist_ok=True)
    for y in years:
        dest = acs_dir / f"acs5_population_{y}.parquet"
        if dest.exists():
            continue
        url = (f"https://api.census.gov/data/{y}/acs/acs5?get=NAME,B01003_001E&for=county:*&in=state:*"
               f"&key={key}")
        with urllib.request.urlopen(url, timeout=90) as r:
            rows = json.loads(r.read())
        df = pd.DataFrame(rows[1:], columns=rows[0])
        df["GEOID"] = df["state"].str.zfill(2) + df["county"].str.zfill(3)
        df["population"] = pd.to_numeric(df["B01003_001E"], errors="coerce")
        df["year"] = y
        df[["GEOID", "year", "population"]].to_parquet(dest, index=False)
        print(f"  ACS {y}: {len(df):,} counties")


def state_table(county: pd.DataFrame, ehe_dir: Path | None) -> pd.DataFrame:
    """State totals per source and year (counties summed), with the PS21-2102 workbook's state EHE tier attached."""
    st = (county.groupby(["state", "source", "year"])
          .agg(population=("population", "sum"), counties=("fips", "nunique")).reset_index())
    if ehe_dir is not None:
        import openpyxl
        wb = openpyxl.load_workbook(ehe_dir / "data" / "ehe_counties_2020census_1.xlsx", data_only=True,
                                    read_only=True)
        rows = list(wb["_Tiers"].iter_rows(values_only=True))
        tiers = pd.DataFrame(rows[1:], columns=rows[0]).dropna(subset=["state"])
        tiers = tiers.rename(columns={"population_2020_census": "tier_population_2020"})
        st = st.merge(tiers[["state", "ehe_status", "n_ehe_counties", "largest_non_ehe_county",
                             "largest_non_ehe_pop"]], on="state", how="left")
    return st


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ehe-dashboard", type=Path, default=None, help="ehe-dashboard-shiny folder")
    ap.add_argument("--fetch-acs", default=None, help="years to download, e.g. 2016-2023 (needs network + key)")
    a = ap.parse_args(argv)
    # Downloads go to this project's own cache (data/cache/acs); the dashboard's cache is only read, never written.
    own_cache = POPULATION.parent.parent / "cache" / "acs"
    acs_dirs = [own_cache] + ([a.ehe_dashboard / "data" / "cache" / "acs"] if a.ehe_dashboard else [])
    if a.fetch_acs:
        lo, hi = (int(x) for x in a.fetch_acs.split("-"))
        fetch_acs(list(range(lo, hi + 1)), own_cache, a.ehe_dashboard / "secrets.toml" if a.ehe_dashboard else None)
    county = build(a.ehe_dashboard, acs_dirs)
    POPULATION.parent.mkdir(parents=True, exist_ok=True)
    county.to_parquet(POPULATION, index=False)
    state_table(county, a.ehe_dashboard).to_parquet(STATE_POPULATION, index=False)
    print(county.groupby("source").agg(rows=("fips", "size"), counties=("fips", "nunique"),
                                       first=("year", "min"), last=("year", "max")).to_string())
    print(county.groupby(["source", "method"]).size().to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
