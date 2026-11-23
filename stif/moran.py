"""Moran's I for the Population Dashboard: global Moran's I by year and local Moran clusters, for the whole state or
within each region of an imported STI Index run (DECISIONS D-47).

Variables: log(1 + published rate) of HIV diagnoses, HIV prevalence, chlamydia, gonorrhea or P&S syphilis (the
Forecasts tab's transform), or log population from a chosen source. Only published values enter: suppressed and
unpublished county-years drop out, 2024 STI forecasts and multiply imputed HIV counts are not data and are not used.

Groups: "the whole state" is one group of all its counties; "within regions" is one group per region R1-R4 of the
imported run, each with its own weights matrix W restricted to pairs inside the region (row-standardised there, so a
county's neighbours across a region line do not count). Within a region the STI index is the rate over a constant (the
region's base), and Moran's I does not change when a variable is rescaled, so the index and the rate give the same I;
the log(1 + rate) used here differs from log(index) only through the 1, which matters only for rates near zero.

Statistics are spatial.morans_i (permutation p, 499 draws, seeded by year; normal z) and spatial.local_morans
(conditional permutation, 499 draws) exactly as in the Forecasts tab; a group-year needs five counties with values.

# R: for each region: sub <- counties[counties$region == r, ]; lw <- nb2listw(poly2nb(sub), style = "W",
#    zero.policy = TRUE); moran.mc(log1p(sub$rate), lw, nsim = 499); localmoran_perm(...)
"""
from __future__ import annotations

import functools

import numpy as np
import pandas as pd

from . import data, spatial, watchdog
from .config import LABEL

MIN_COUNTIES = 5
PERMUTATIONS = 499
VARIABLES = {"hiv_diagnoses": "HIV diagnoses, log(1 + rate)", "hiv_prevalence": "HIV prevalence, log(1 + rate)",
             "chlamydia": "Chlamydia, log(1 + rate)", "gonorrhea": "Gonorrhea, log(1 + rate)",
             "syphilis": "Syphilis (P&S), log(1 + rate)", "population": "Population, log"}

Groups = tuple[tuple[str, tuple[str, ...]], ...]


def state_group(state: str) -> Groups:
    return (("State", tuple(sorted(data.county_names(state)))),)


@functools.lru_cache(maxsize=64)
def values(state: str, variable: str, pop_source: str = "atlas_total") -> pd.DataFrame:
    """fips, year, value for every published county-year of the state (log scale)."""
    if variable == "population":
        p = data.population()
        p = p[(p["state"] == state) & (p["source"] == pop_source) & (p["population"] > 0)]
        return pd.DataFrame({"fips": p["fips"], "year": p["year"].astype(int), "value": np.log(p["population"])})
    d = data.state_frame(state, "exclude")
    d = d[(d["disease"] == variable) & d["rate"].notna()]
    return pd.DataFrame({"fips": d["fips"], "year": d["year"].astype(int), "value": np.log1p(d["rate"].astype(float))})


def _edges(fips: tuple[str, ...], kind: str, k: int, band_km: float) -> pd.DataFrame:
    return spatial.edges(tuple(sorted(fips)), kind, int(k), float(band_km), False)


@functools.lru_cache(maxsize=64)
def by_year(state: str, groups: Groups, variable: str, kind: str = "queen", k: int = 5, band_km: float = 100.0,
            pop_source: str = "atlas_total") -> pd.DataFrame:
    """Global Moran's I per group and year: group, year, I, EI, p_sim, z_norm, n (counties used)."""
    v = values(state, variable, pop_source)
    rows = []
    for g, fips in groups:
        e = _edges(fips, kind, k, band_km)
        sub = v[v["fips"].isin(set(fips))]
        for yr, q in sub.groupby("year"):
            watchdog.beat(f"Moran's I: {g}, {int(yr)}")
            q = q.drop_duplicates("fips")
            if len(q) < MIN_COUNTIES:
                continue
            W = spatial.weight_matrix(list(q["fips"]), e)
            r = spatial.morans_i(q["value"].to_numpy(float), W, PERMUTATIONS, seed=int(yr))
            rows.append({"group": g, "year": int(yr), **r})
    return pd.DataFrame(rows, columns=["group", "year", "I", "EI", "p_sim", "z_norm", "n"])


@functools.lru_cache(maxsize=64)
def lisa(state: str, groups: Groups, variable: str, year: int, kind: str = "queen", k: int = 5,
         band_km: float = 100.0, pop_source: str = "atlas_total") -> pd.DataFrame:
    """Local Moran clusters in one year, computed within each group: fips, group, value, Ii, lag, p_sim, quadrant,
    cluster (HH, LL, HL, LH, n.s., no neighbours)."""
    v = values(state, variable, pop_source)
    v = v[v["year"] == int(year)].drop_duplicates("fips").set_index("fips")["value"]
    parts = []
    for g, fips in groups:
        x = v.reindex([f for f in fips if f in v.index])
        if len(x) < 3:
            continue
        W = spatial.weight_matrix(list(x.index), _edges(fips, kind, k, band_km))
        out = spatial.local_morans(x.to_numpy(float), W, PERMUTATIONS, seed=int(year))
        out.insert(0, "fips", list(x.index))
        out.insert(1, "group", g)
        out.insert(2, "value", x.to_numpy(float))
        parts.append(out)
    cols = ["fips", "group", "value", "Ii", "lag", "p_sim", "quadrant", "cluster"]
    return pd.concat(parts, ignore_index=True)[cols] if parts else pd.DataFrame(columns=cols)


def groups_from_run(run: dict) -> Groups:
    """(region, counties) for each assigned region of an STI Index run, R1 first."""
    cfg = run["cfg"]
    return tuple((r, tuple(v)) for r, v in cfg.regions.items())


def variable_label(variable: str, pop_source_label: str = "") -> str:
    if variable == "population":
        return "Population (log)" + (f", {pop_source_label}" if pop_source_label else "")
    return f"{LABEL[variable]}, log(1 + rate per 100,000)"
