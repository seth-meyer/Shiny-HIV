"""Data layer: every file the app reads is opened here, once, and cached for the life of the process.

The app reads only the prebuilt files under data/ (built by scripts/build_*.py), through `STORE`
(stif/data_access.py): the local data/ folder by default, or, with DATA_MODE=remote, the same files from the pinned
public data release (docs/DEPLOYMENT.md); the paths, the bytes and therefore the fingerprints (D-59) are the same.
All loaders are memoised with functools.lru_cache (Shiny keeps one Python process alive).

# R: the equivalent is a set of memoise::memoise()d readers around arrow::read_parquet() and jsonlite::read_json().
"""
from __future__ import annotations

import functools

import numpy as np
import pandas as pd

from . import data_access
from . import suppression as sp
from .config import (ADJACENCY, ATLAS_PANEL, COUNTY_INFO, DATA_DIR, DATA_RELEASE, DEFAULT_REGIONS, EHE_CBOS, EHE_COUNTIES,
                     EHE_TIERS, FIPS_TO_USPS, GEO_COUNTIES, GEO_STATES, MEASURES, POPULATION, STATE_NAMES,
                     STATE_POPULATION)

# Every data file is read through STORE: local data/ or the pinned remote release (stif/data_access.py, D-62).
STORE = data_access.DataStore(DATA_DIR, "shiny-hiv", DATA_RELEASE)


class DataMissingError(FileNotFoundError):
    """A prebuilt data file is absent; the message says which script builds it."""


def _need(path, script: str):
    if not STORE.exists(path):
        if STORE.remote:
            raise DataMissingError(f"{STORE.rel(path)} is not in data release {STORE.dataset} {STORE.release} "
                                   "(DATA_BASE_URL / DATA_RELEASE; see docs/DEPLOYMENT.md)")
        raise DataMissingError(f"{path} is missing. Build it with: uv run python scripts/{script}  (see README.md)")


# ---------------------------------------------------------------------------------------------------------------------
# AtlasPlus panel and denominators
# ---------------------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def population() -> pd.DataFrame:
    """Long county population table: fips, state, year, source, population, method."""
    _need(POPULATION, "build_population.py")
    return STORE.read_parquet(POPULATION)


@functools.lru_cache(maxsize=1)
def state_population() -> pd.DataFrame:
    _need(STATE_POPULATION, "build_population.py")
    return STORE.read_parquet(STATE_POPULATION)


@functools.lru_cache(maxsize=1)
def denominators() -> pd.DataFrame:
    """fips, year, pop_total, pop13 from the AtlasPlus-implied sources (the rates' own denominators)."""
    p = population()
    p = p[p["source"].isin(["atlas_total", "atlas_13plus"])]
    w = p.pivot_table(index=["fips", "year"], columns="source", values="population").reset_index()
    return w.rename(columns={"atlas_total": "pop_total", "atlas_13plus": "pop13"})


@functools.lru_cache(maxsize=1)
def panel() -> pd.DataFrame:
    """The national county panel with denominators attached.

    Columns: state, fips, county, disease, year, cases, rate, cases_flag, rate_flag, obs_status, cases_lo, cases_hi,
    prev_status, status_changed, run_length, pop_total, pop13, population (the measure's own denominator).
    """
    _need(ATLAS_PANEL, "build_atlas_panel.py")
    df = STORE.read_parquet(ATLAS_PANEL)
    for c in ("state", "fips", "county", "disease"):
        df[c] = df[c].astype(str)
    df["year"] = df["year"].astype(int)
    df["cases"] = df["cases"].astype(float)
    df["rate"] = df["rate"].astype(float)
    df = df.merge(denominators(), on=["fips", "year"], how="left")
    denom = df["disease"].map({k: v["denom"] for k, v in MEASURES.items()})
    df["population"] = np.where(denom == "age13", df["pop13"], df["pop_total"])
    return df


@functools.lru_cache(maxsize=64)
def analysis_frame(mode: str) -> pd.DataFrame:
    """The panel with the suppression mode applied: adds rate_used and is_bound (see suppression.apply_mode)."""
    return sp.apply_mode(panel(), mode)


@functools.lru_cache(maxsize=128)
def state_frame(state: str, mode: str = "exclude") -> pd.DataFrame:
    df = analysis_frame(mode)
    return df[df["state"] == state].reset_index(drop=True)


@functools.lru_cache(maxsize=1)
def states_with_data() -> list[str]:
    return sorted(set(panel()["state"]) & set(FIPS_TO_USPS.values()), key=lambda s: STATE_NAMES[s])


def year_bounds(disease: str) -> tuple[int, int]:
    d = panel()
    y = d.loc[(d["disease"] == disease) & d["rate"].notna(), "year"]
    return int(y.min()), int(y.max())


# ---------------------------------------------------------------------------------------------------------------------
# Geography
# ---------------------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def county_info() -> pd.DataFrame:
    _need(COUNTY_INFO, "build_reference.py")
    return STORE.read_parquet(COUNTY_INFO)


@functools.lru_cache(maxsize=1)
def _counties_geojson() -> dict:
    _need(GEO_COUNTIES, "build_reference.py")
    return STORE.read_json(GEO_COUNTIES)


@functools.lru_cache(maxsize=64)
def counties_geojson(states: tuple[str, ...]) -> dict:
    """GeoJSON FeatureCollection of the given states' counties (both CT vintages); feature id = FIPS."""
    keep = set(states)
    feats = [f for f in _counties_geojson()["features"] if f["properties"]["state"] in keep]
    return {"type": "FeatureCollection", "features": feats}


@functools.lru_cache(maxsize=1)
def states_geojson() -> dict:
    _need(GEO_STATES, "build_reference.py")
    return STORE.read_json(GEO_STATES)


@functools.lru_cache(maxsize=1)
def county_rings() -> dict[str, list[tuple[np.ndarray, np.ndarray]]]:
    """{fips: [(lon array, lat array), ...]} exterior rings, for matplotlib maps in the PDF reports."""
    out = {}
    for f in _counties_geojson()["features"]:
        g = f["geometry"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        rings = []
        for poly in polys:
            ring = np.asarray(poly[0], dtype=float)
            if ring.ndim == 2 and len(ring) > 2:
                rings.append((ring[:, 0], ring[:, 1]))
        out[f["id"]] = rings
    return out


@functools.lru_cache(maxsize=1)
def adjacency() -> pd.DataFrame:
    _need(ADJACENCY, "build_reference.py")
    return STORE.read_parquet(ADJACENCY)


def county_names(state: str) -> dict[str, str]:
    """{fips: county name} for every county of the state that appears in the panel or the boundaries."""
    d = panel()
    names = d[d["state"] == state].drop_duplicates("fips").set_index("fips")["county"].to_dict()
    info = county_info()
    for f, c in info.loc[info["state"] == state, ["fips", "county"]].itertuples(index=False):
        names.setdefault(f, c)
    return dict(sorted(names.items(), key=lambda kv: kv[1]))


def map_fips(state: str, disease: str, year: int) -> list[str]:
    """Counties to draw for a state, measure and year. Connecticut has two vintages: the 8 legacy counties carry the
    STI data through 2021 and the 9 planning regions carry 2022+ STIs and all HIV rates; draw whichever vintage has
    more published values that year (DECISIONS D-07)."""
    info = county_info()
    fips = info.loc[info["state"] == state, ["fips", "vintage"]]
    if state != "CT":
        return fips["fips"].tolist()
    d = panel()
    d = d[(d["state"] == "CT") & (d["disease"] == disease) & (d["year"] == year) & d["rate"].notna()]
    legacy = d["fips"].isin([f for f, v in fips.itertuples(index=False) if v == 2021]).sum()
    regions = d["fips"].str.startswith("091").sum()
    vintage = 2021 if legacy > regions else 2023
    return fips.loc[fips["vintage"] == vintage, "fips"].tolist()


# ---------------------------------------------------------------------------------------------------------------------
# EHE / PS21-2102 workbook extracts (public data assembled by Seth; deployable, D-62)
# ---------------------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def ehe_counties() -> pd.DataFrame:
    _need(EHE_COUNTIES, "build_reference.py")
    df = STORE.read_parquet(EHE_COUNTIES)
    df["GEOID"] = df["GEOID"].astype(str).str.zfill(5)
    df["state_abbr"] = df["GEOID"].str[:2].map(FIPS_TO_USPS)
    return df


@functools.lru_cache(maxsize=1)
def ehe_cbos() -> pd.DataFrame:
    _need(EHE_CBOS, "build_reference.py")
    df = STORE.read_parquet(EHE_CBOS)
    df["GEOID"] = df["GEOID"].astype(str).str.zfill(5)
    df["state_abbr"] = df["GEOID"].str[:2].map(FIPS_TO_USPS)
    return df


@functools.lru_cache(maxsize=1)
def ehe_tiers() -> pd.DataFrame:
    _need(EHE_TIERS, "build_reference.py")
    return STORE.read_parquet(EHE_TIERS)


def ehe_fips(state: str) -> list[str]:
    e = ehe_counties()
    return sorted(e.loc[(e["state_abbr"] == state) & (e["ehe"] == 1), "GEOID"])


def cbo_fips(state: str) -> list[str]:
    c = ehe_cbos()
    return sorted(set(c.loc[c["state_abbr"] == state, "GEOID"]))


@functools.lru_cache(maxsize=1)
def default_regions() -> dict:
    if not STORE.exists(DEFAULT_REGIONS):
        return {}
    return STORE.read_json(DEFAULT_REGIONS)


DATA_FILES = (ATLAS_PANEL, POPULATION, STATE_POPULATION, COUNTY_INFO, ADJACENCY, GEO_COUNTIES, EHE_COUNTIES,
              EHE_CBOS, DEFAULT_REGIONS)


def _sha256(path) -> str:
    """SHA-256 of a local file's bytes (or None when it is absent). Not cached: a cache keyed on size and modification time can miss a rewrite within
    the file system's time resolution, and the data files (about 4 MB) hash in milliseconds."""
    import hashlib
    if not path.exists():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def data_versions() -> dict[str, str]:
    """Content fingerprint of every data file, for the configuration record (and hash) of each report (D-59):
    "sha256:<64 hex>" of the file's bytes, or "missing". The same bytes give the same fingerprint on any computer, in
    any time zone, whenever the file was written; a rebuild that changes a single byte changes it.
    # R: paste0("sha256:", digest::digest(file = path, algo = "sha256"))"""
    out = {}
    for p in DATA_FILES:
        digest = _sha256(p) if not STORE.remote else STORE.sha256(p)   # remote: the release manifest's
        out[p.name] = "sha256:" + digest if digest else "missing"
    return out


def data_mtimes() -> dict[str, str]:
    """The stamps records carried before D-59 (modification time in the computer's local time zone), kept only to
    compare an old record with the files now (stif/restore.py); never hashed again."""
    from datetime import datetime
    if STORE.remote:                                       # a release has no modification times
        return {p.name: f"release {STORE.release}" if STORE.exists(p) else "missing" for p in DATA_FILES}
    return {p.name: datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="seconds") if p.exists()
            else "missing" for p in DATA_FILES}
