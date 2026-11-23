"""Observation status as a unit-level datapoint, and the include/exclude suppression toggle.

Follows TDA-EHE's DECISIONS G0-8 (read as the style guide, not imported): every county x year x measure carries exactly
one `obs_status`

    positive       a published count > 0   (HIV: this means >= 5)
    zero           a published count of 0
    suppressed     "Data suppressed"       (HIV: interval-censored, 1 <= y <= 4)
    not_available  "Data not available"    (no such unit that year, or not released)

plus `cases_lo` / `cases_hi`, `prev_status`, `status_changed` and `run_length`. Status is data, not a nuisance flag:
it is shown on the maps, in tooltips, in the Data & suppression tab and in every report.

The toggle (`apply_mode`) decides what a suppressed HIV county-year contributes to an analysis:
    impute   multiply imputed in the STI Index (stif/imputation.py, D-44, the default); published values elsewhere
    exclude  nothing (the published-data analysis; HW5 and the STI Index paper)
    lower    1 case / 13+ population x 100,000
    mid      2.5 cases / ...
    upper    4 cases / ...
STI "suppressed" cells are whole-jurisdiction outages with no bound, so they stay missing in every mode (DECISIONS D-04).

# R: dplyr::case_when() for the status; dplyr::lag() within county for prev_status; cumsum() run ids for run_length.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .config import BOUNDED_MEASURES, CENSOR_HI, CENSOR_LO, STATUSES, SUPPRESSION_CASES

SUPPRESSED_LABEL = "Data suppressed"
NOT_AVAILABLE_LABEL = "Data not available"


def obs_status(cases: pd.Series, flag: pd.Series) -> pd.Categorical:
    """One status per row from the published count and the AtlasPlus text flag.
    # R: case_when(cases > 0 ~ "positive", cases == 0 ~ "zero", flag == "Data suppressed" ~ "suppressed", TRUE ~ "not_available")"""
    cases = pd.to_numeric(cases, errors="coerce")
    flag = flag.astype("string")
    out = np.full(len(cases), "not_available", dtype=object)
    out[(cases > 0).fillna(False).to_numpy()] = "positive"
    out[(cases == 0).fillna(False).to_numpy()] = "zero"
    out[(cases.isna() & flag.eq(SUPPRESSED_LABEL).fillna(False)).to_numpy()] = "suppressed"
    return pd.Categorical(out, categories=list(STATUSES))


def censor_bounds(status, cases: pd.Series, disease: pd.Series) -> pd.DataFrame:
    """[cases_lo, cases_hi]: the published count; [1, 4] for a suppressed HIV count; NA otherwise."""
    s = pd.Series(np.asarray(status, dtype=object), index=cases.index)
    pub = s.isin(["positive", "zero"])
    lo = pd.to_numeric(cases, errors="coerce").where(pub)
    hi = lo.copy()
    bounded = (s == "suppressed") & disease.isin(BOUNDED_MEASURES)
    lo[bounded], hi[bounded] = CENSOR_LO, CENSOR_HI
    return pd.DataFrame({"cases_lo": lo.astype("Float64"), "cases_hi": hi.astype("Float64")})


def add_status_dynamics(df: pd.DataFrame) -> pd.DataFrame:
    """prev_status, status_changed and run_length within each (disease, fips) series, ordered by year."""
    df = df.sort_values(["disease", "fips", "year"]).reset_index(drop=True)
    g = df.groupby(["disease", "fips"], sort=False)
    prev = g["obs_status"].shift(1)
    df["prev_status"] = pd.Categorical(prev, categories=list(STATUSES))
    df["status_changed"] = prev.notna() & (prev.astype(str) != df["obs_status"].astype(str))
    run_id = (df["status_changed"] | prev.isna()).groupby([df["disease"], df["fips"]], sort=False).cumsum()
    df["run_length"] = df.groupby([df["disease"], df["fips"], run_id], sort=False).cumcount() + 1
    return df


def county_profile(units: pd.DataFrame) -> pd.DataFrame:
    """One row per (disease, fips): status counts, share suppressed, switches, longest suppressed run, profile label."""
    n = (units.pivot_table(index=["disease", "fips"], columns="obs_status", values="year", aggfunc="size",
                           fill_value=0, observed=False)
         .reindex(columns=list(STATUSES), fill_value=0))
    n.columns = [f"n_{c}" for c in n.columns]
    g = units.groupby(["disease", "fips"])
    n["n_years"] = g["year"].size()
    n["share_suppressed"] = n["n_suppressed"] / n["n_years"]
    n["n_switches"] = g["status_changed"].sum()
    sup = units[units["obs_status"] == "suppressed"]
    n["longest_suppressed_run"] = (sup.groupby(["disease", "fips"])["run_length"].max()
                                   .reindex(n.index).fillna(0).astype(int))
    present = (units[units["obs_status"] != "not_available"].groupby(["disease", "fips"])["obs_status"]
               .agg(lambda s: frozenset(s.astype(str))))

    def label(s):
        if not isinstance(s, frozenset) or not s:
            return "never_available"
        if s == {"suppressed"}:
            return "always_suppressed"
        if s == {"zero"}:
            return "always_zero"
        if s == {"positive"}:
            return "always_positive"
        if "suppressed" not in s:
            return "zero_positive_mix"
        if s == {"zero", "suppressed"}:
            return "zero_suppressed_mix"
        if s == {"positive", "suppressed"}:
            return "suppressed_positive_mix"
        return "all_three"

    n["profile"] = present.reindex(n.index).map(label).fillna("never_available")
    return n.reset_index()


def transition_matrix(units: pd.DataFrame, normalize: bool = True) -> pd.DataFrame:
    """Year-to-year status transitions (rows: status in t-1; columns: status in t)."""
    u = units[units["prev_status"].notna()]
    tab = pd.crosstab(u["prev_status"].astype(str), u["obs_status"].astype(str),
                      normalize="index" if normalize else False)
    return tab.reindex(index=list(STATUSES), columns=list(STATUSES), fill_value=0)


def apply_mode(df: pd.DataFrame, mode: str) -> pd.DataFrame:
    """Add `rate_used` and `is_bound` for the chosen suppression mode.

    `rate_used` is the published rate, or, for a suppressed HIV county-year when `mode` is not "exclude", the chosen
    count (1, 2.5 or 4) over the county's 13+ population (`pop13`, see data.denominators). A row with no denominator
    stays missing. Published values are never changed, and `is_bound` marks every imputed value.
    # R: mutate(rate_used = if_else(obs_status == "suppressed" & hiv, k / pop13 * 1e5, rate))
    """
    out = df.copy()
    out["rate_used"] = out["rate"].astype(float)
    out["is_bound"] = False
    if mode in ("exclude", "impute"):              # "impute": published values here; sti_index imputes (D-44)
        return out
    k = SUPPRESSION_CASES[mode]
    m = ((out["obs_status"].astype(str) == "suppressed") & out["disease"].isin(BOUNDED_MEASURES)
         & out["rate"].isna())
    pop = out.get("pop13", pd.Series(np.nan, index=out.index)).astype(float)
    val = k / pop * 1e5
    ok = m & val.notna() & (pop > 0)
    out.loc[ok, "rate_used"] = val[ok]
    out.loc[ok, "is_bound"] = True
    return out


def status_shares(units: pd.DataFrame) -> pd.DataFrame:
    """Share of county-years in each status, by year (rows) - the first table of the suppression profile."""
    return pd.crosstab(units["year"], units["obs_status"].astype(str), normalize="index").reindex(
        columns=list(STATUSES), fill_value=0)
