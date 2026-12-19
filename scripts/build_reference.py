"""Build the geography, adjacency, EHE and default-region reference files the app reads.

    uv run python scripts/build_reference.py --hw5 "<HW5>" --ehe-dashboard "<ehe-dashboard-shiny>" \
        --adjacency "<path>/county_adjacency2025.txt"

Writes (all under data/):
  geo/counties.geojson      2023 cartographic counties (50 states + DC), simplified 0.005 degrees, coordinates rounded to
                            4 decimals, feature id = 5-digit FIPS; plus Connecticut's 8 legacy counties (2021 file),
                            which carry the 2000-2021 STI data (property `vintage` = 2021)
  geo/states.geojson        2021 state outlines, simplified 0.02 degrees, feature id = USPS code
  geo/county_info.parquet   fips, state, county, vintage, lon, lat (centroid of the largest part), area_km2
  geo/adjacency.parquet     queen-contiguity edges: Census county adjacency file (2025, CT planning regions) plus
                            polygon contiguity for the legacy CT counties (they are absent from the 2025 file)
  ehe/ehe_counties.parquet, ehe/ehe_cbos.parquet, ehe/ehe_state_tiers.parquet   PS21-2102 workbook extracts
                            (public data assembled by Seth; deployable in the data release, never committed; D-62)
  reference/default_regions.json   California's four regions from Paper STI Index v2 (TDA basins 1-10)

# R: sf::st_read() |> sf::st_transform(4326) |> rmapshaper::ms_simplify(); spdep::poly2nb() for the CT contiguity.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stif.config import (ADJACENCY, ATLAS_PANEL, COUNTY_INFO, DATA_DIR, DEFAULT_REGIONS,  # noqa: E402
                         FIPS_TO_USPS, GEO_COUNTIES, GEO_STATES, WWW_DIR)

# Files of data release v1.0.0 that the app no longer reads (D-87); kept here so the release can be rebuilt.
EHE_COUNTIES = DATA_DIR / "ehe" / "ehe_counties.parquet"
EHE_CBOS = DATA_DIR / "ehe" / "ehe_cbos.parquet"
EHE_TIERS = DATA_DIR / "ehe" / "ehe_state_tiers.parquet"

COUNTY_TOL, STATE_TOL, DP = 0.005, 0.02, 4
LEGACY_CT = [f"090{c:02d}" for c in (1, 3, 5, 7, 9, 11, 13, 15)]

# Paper STI Index v2 regions (R/STI_index_v2.r, "TDA MAP COUNTIES"): basins 1-3 = R1, 4-6 = R2, 7-8 = R3, 9-10 = R4.
CA_V2 = {
    "R1": ["Del Norte", "Siskiyou", "Humboldt", "Trinity", "Mendocino", "Shasta", "Tehama", "Modoc", "Lassen",
           "Plumas", "Sierra", "Nevada", "Glenn", "Butte", "Yuba", "Lake", "Colusa", "Yolo", "Sutter"],
    "R2": ["Sonoma", "Napa", "Solano", "Sacramento", "Placer", "El Dorado", "Amador", "Marin", "San Francisco",
           "San Mateo", "Alameda", "Contra Costa", "Santa Clara", "Stanislaus", "San Joaquin", "Calaveras",
           "Tuolumne", "Alpine"],
    "R3": ["Mono", "Fresno", "Madera", "Mariposa", "Merced", "San Benito", "Santa Cruz", "Monterey",
           "San Luis Obispo", "Santa Barbara", "Kings", "Tulare", "Kern", "Ventura", "Los Angeles", "Orange"],
    "R4": ["Inyo", "San Bernardino", "San Diego", "Riverside", "Imperial"],
}
CA_V2_NAMES = {"R1": "Superior", "R2": "Bay Area", "R3": "Central", "R4": "South"}


def _round(c):
    if isinstance(c, (int, float)):
        return round(float(c), DP)
    return [_round(x) for x in c]


def _features(gdf, id_col, props):
    from shapely.geometry import mapping
    feats = []
    for _, r in gdf.iterrows():
        g = mapping(r.geometry)
        feats.append({"type": "Feature", "id": r[id_col], "properties": {p: r[p] for p in props},
                      "geometry": {"type": g["type"], "coordinates": _round(g["coordinates"])}})
    return {"type": "FeatureCollection", "features": feats}


def build_geo(hw5: Path, ehe: Path) -> None:
    import geopandas as gpd

    c23 = gpd.read_file(hw5 / "data" / "shapes" / "cb_2023_us_county_500k.zip")
    c21 = gpd.read_file(ehe / "data" / "cb_2021_us_county_500k.zip")
    st = gpd.read_file(hw5 / "data" / "shapes" / "cb_2021_us_state_500k.zip")
    for g in (c23, c21):
        g["GEOID"] = g["GEOID"].astype(str).str.zfill(5)
    c23 = c23[c23["STATEFP"].isin(FIPS_TO_USPS)].assign(vintage=2023)
    legacy = c21[c21["GEOID"].isin(LEGACY_CT)].assign(vintage=2021)
    counties = pd.concat([c23, legacy.to_crs(c23.crs)], ignore_index=True)
    counties = gpd.GeoDataFrame(counties, crs=c23.crs)
    counties["state"] = counties["STATEFP"].map(FIPS_TO_USPS)
    counties["county"] = counties["NAMELSAD"].astype(str) if "NAMELSAD" in counties else counties["NAME"]

    # Centroids and areas in an equal-area projection (EPSG:5070, CONUS Albers; adequate for AK/HI distances too,
    # which are only used within a state).
    eq = counties.to_crs(epsg=5070)
    parts = eq.geometry.apply(lambda g: max(getattr(g, "geoms", [g]), key=lambda p: p.area))
    cent = gpd.GeoSeries(parts.centroid, crs=5070).to_crs(epsg=4326)
    info = pd.DataFrame({"fips": counties["GEOID"], "state": counties["state"], "county": counties["county"],
                         "vintage": counties["vintage"].astype(int), "lon": cent.x.round(5), "lat": cent.y.round(5),
                         "area_km2": (eq.geometry.area / 1e6).round(1)})
    COUNTY_INFO.parent.mkdir(parents=True, exist_ok=True)
    info.to_parquet(COUNTY_INFO, index=False)

    disp = counties.to_crs(epsg=4326)
    disp["geometry"] = disp.geometry.simplify(COUNTY_TOL, preserve_topology=True)
    GEO_COUNTIES.write_text(json.dumps(_features(disp, "GEOID", ["county", "state", "vintage"]),
                                       separators=(",", ":")))
    st["STATEFP"] = st["STATEFP"].astype(str).str.zfill(2)
    st = st[st["STATEFP"].isin(FIPS_TO_USPS)].to_crs(epsg=4326)
    st["geometry"] = st.geometry.simplify(STATE_TOL, preserve_topology=True)
    st["state"] = st["STATEFP"].map(FIPS_TO_USPS)
    st["name"] = st["NAME"].astype(str)
    GEO_STATES.write_text(json.dumps(_features(st, "state", ["name"]), separators=(",", ":")))

    # Legacy CT contiguity from the full-resolution 2021 polygons (queen: any shared boundary point).
    near = c21[c21["STATEFP"].isin(["09", "36", "25", "44"])].to_crs(epsg=5070)
    edges = []
    leg = near[near["GEOID"].isin(LEGACY_CT)]
    for _, r in leg.iterrows():
        hits = near[near.geometry.intersects(r.geometry.buffer(50))]          # 50 m tolerance for slivers
        for f in hits["GEOID"]:
            if f != r["GEOID"]:
                edges.append((r["GEOID"], f))
                edges.append((f, r["GEOID"]))
    pd.DataFrame(edges, columns=["fips", "nbr"]).drop_duplicates().to_parquet(
        DATA_DIR / "geo" / "_ct_legacy_edges.parquet", index=False)
    print(f"geo: {len(info):,} counties ({(info.vintage == 2021).sum()} legacy CT), "
          f"{GEO_COUNTIES.stat().st_size / 1e6:.1f} MB GeoJSON")


def build_adjacency(adj_txt: Path) -> None:
    a = pd.read_csv(adj_txt, sep="|", dtype=str)
    a.columns = [c.strip() for c in a.columns]
    e = pd.DataFrame({"fips": a["County GEOID"].str.zfill(5), "nbr": a["Neighbor GEOID"].str.zfill(5),
                      "length_m": pd.to_numeric(a.get("Length"), errors="coerce")})
    e = e[(e["fips"] != e["nbr"]) & e["fips"].str[:2].isin(FIPS_TO_USPS) & e["nbr"].str[:2].isin(FIPS_TO_USPS)]
    e["source"] = "census_2025"
    ct = pd.read_parquet(DATA_DIR / "geo" / "_ct_legacy_edges.parquet").assign(source="polygon_2021",
                                                                              length_m=np.nan)
    # The 2025 file links NY/MA/RI counties to CT planning regions; legacy CT counties get their own edges.
    out = pd.concat([e, ct], ignore_index=True).drop_duplicates(["fips", "nbr"])
    out.to_parquet(ADJACENCY, index=False)
    (DATA_DIR / "geo" / "_ct_legacy_edges.parquet").unlink()
    deg = out.groupby("fips").size()
    print(f"adjacency: {len(out):,} directed edges, {deg.size:,} counties, median degree {deg.median():.0f}")


def build_ehe(ehe: Path) -> None:
    import openpyxl
    EHE_COUNTIES.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(ehe / "data" / "ehe_counties.parquet", EHE_COUNTIES)
    shutil.copy2(ehe / "data" / "ehe_cbos.parquet", EHE_CBOS)
    wb = openpyxl.load_workbook(ehe / "data" / "ehe_counties_2020census_1.xlsx", data_only=True, read_only=True)
    rows = list(wb["_Tiers"].iter_rows(values_only=True))
    pd.DataFrame(rows[1:], columns=rows[0]).dropna(subset=["state"]).to_parquet(EHE_TIERS, index=False)
    print(f"ehe: {len(pd.read_parquet(EHE_COUNTIES)):,} counties, {len(pd.read_parquet(EHE_CBOS))} CBOs")


def build_default_regions() -> None:
    panel = pd.read_parquet(ATLAS_PANEL, columns=["state", "fips", "county"])
    ca = panel[panel["state"] == "CA"].drop_duplicates("fips")
    by_name = {c.replace(" County", ""): f for c, f in zip(ca["county"], ca["fips"])}
    assign = {}
    for r, names in CA_V2.items():
        for n in names:
            assign[by_name[n]] = r
    if len(assign) != 58:
        raise SystemExit(f"California v2 regions cover {len(assign)} counties, expected 58")
    DEFAULT_REGIONS.parent.mkdir(parents=True, exist_ok=True)
    DEFAULT_REGIONS.write_text(json.dumps({"CA": {
        "source": "Paper STI Index v2 (R/STI_index_v2.r, TDA basins 1-10)",
        "names": CA_V2_NAMES, "assignment": assign}}, indent=1))
    print("default regions: CA v2 (58 counties)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--hw5", type=Path, required=True)
    ap.add_argument("--ehe-dashboard", type=Path, required=True)
    ap.add_argument("--adjacency", type=Path, required=True)
    a = ap.parse_args(argv)
    build_geo(a.hw5, a.ehe_dashboard)
    build_adjacency(a.adjacency)
    build_ehe(a.ehe_dashboard)
    build_default_regions()
    topo = a.ehe_dashboard / "www" / "topojson" / "usa_110m.json"
    if topo.exists():
        (WWW_DIR / "topojson").mkdir(parents=True, exist_ok=True)
        shutil.copy2(topo, WWW_DIR / "topojson" / "usa_110m.json")
    ref = DATA_DIR / "reference"
    ref.mkdir(parents=True, exist_ok=True)
    shutil.copy2(a.adjacency, ref / a.adjacency.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
