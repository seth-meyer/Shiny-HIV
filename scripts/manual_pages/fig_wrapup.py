"""
scripts/manual_pages/fig_wrapup.py -- helpers for pages 11-13 of the manual: the design-by-design checklist grid, the
configuration record as a table, and the sentence builder (the interpretation rules the planned "What does this tell
me?" button would apply to one design).

# R: a tibble of checks per design, plotly::plot_ly(type = "heatmap") for the grid, glue::glue() for the sentences
"""
from __future__ import annotations

import copy

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import sti_index as si
from stif.config import LABEL, STIS
from stif.reports import record_hash

from .common import K_SMALL, low

CHECKS = ["Interval excludes zero (year effects)", "Interval excludes zero with county + year effects",
          "Sign survives dropping any one county", "Beats the naive forecast (index performance, unweighted)"]


def _key(df):
    return df.set_index(["region", "hiv", "sti"])


def design_checks(res, pc) -> pd.DataFrame:
    """One row per design (region x HIV measure x STI) with four yes/no checks and how many are passed.
    # R: results |> left_join(twfe, by = c("region", "hiv", "sti")) |> mutate(pass = ci_l > 0 | ci_u < 0, ...)"""
    m = res["results"]
    m = _key(m[m["sample"] == res["main_sample"]])
    tw = res["results_twfe"]
    tw = _key(tw[tw["sample"] == res["main_sample"]])
    rb = _key(res["robustness"])
    sk = _key(pc[pc["weighting"] == "unweighted"])
    rows = []
    for k, r in m.iterrows():
        t, b = tw.loc[k], rb.loc[k]
        loo_ok = bool(np.isfinite(b.loo_min) and np.isfinite(b.loo_max) and np.sign(b.loo_min) == np.sign(b.loo_max)
                      == np.sign(r.slope))
        rows.append(dict(region=k[0], hiv=k[1], sti=k[2], slope=r.slope, ci_l=r.ci_l, ci_u=r.ci_u,
                         c1=bool(r.ci_l > 0 or r.ci_u < 0), c2=bool(t.ci_l > 0 or t.ci_u < 0), c3=loo_ok,
                         c4=bool(sk.loc[k].skill > 0)))
    d = pd.DataFrame(rows)
    d["passes"] = d[["c1", "c2", "c3", "c4"]].sum(axis=1)
    return d


def checks_grid(d: pd.DataFrame, cfg, base) -> go.Figure:
    """The 24 designs as a grid (rows: region and HIV measure; columns: STI), coloured by how many of four checks each
    passes; hover lists every check.
    # R: plotly::plot_ly(z = ~passes, type = "heatmap", text = ~hover)"""
    rows = [(r, h) for h in ("hiv_diagnoses", "hiv_prevalence") for r in cfg.regions]
    ylab = [f"{cfg.region_label(r)}: {LABEL[h]}" for r, h in rows]
    z, txt, hov = [], [], []
    for r, h in rows:
        zr, tr, hr = [], [], []
        for s in STIS:
            x = d[(d.region == r) & (d.hiv == h) & (d.sti == s)].iloc[0]
            zr.append(int(x.passes))
            tr.append(f"{x.passes}/4")
            lines = [f"<b>{cfg.region_label(r)}, {LABEL[h]} on {low(LABEL[s])}</b>",
                     f"slope {x.slope:.2f}, 95% interval [{x.ci_l:.2f}, {x.ci_u:.2f}] (index base year {base})"]
            lines += [f"{'PASS' if x[c] else 'fail'}: {CHECKS[i]}" for i, c in enumerate(["c1", "c2", "c3", "c4"])]
            hr.append("<br>".join(lines))
        z.append(zr)
        tr_ = tr
        txt.append(tr_)
        hov.append(hr)
    fig = go.Figure(go.Heatmap(z=z, x=[LABEL[s] for s in STIS], y=ylab, text=txt, texttemplate="%{text}",
                               customdata=hov, hovertemplate="%{customdata}<extra></extra>", zmin=0, zmax=4,
                               colorscale=[[0, "#f1f1f1"], [0.25, "#dcebf7"], [0.5, "#9ecae1"], [0.75, "#4a90c2"],
                                           [1, "#08519c"]],
                               colorbar=dict(title="checks passed", tickvals=[0, 1, 2, 3, 4])))
    fig.update_layout(height=470, width=760, margin=dict(l=10, r=10, t=50, b=10), yaxis=dict(autorange="reversed"),
                      title=dict(text="How many of four checks each design passes (hover for the list)", x=0))
    return fig


def record_table(rec: dict) -> pd.DataFrame:
    """The top-level settings of a configuration record as a two-column table (data fingerprints shortened).
    # R: tibble::enframe(rec) |> mutate(value = map_chr(value, summarise))"""
    w, im, ms, ev = rec["weighting"], rec["imputation"], rec["model_specifications"], rec["evaluation_period"]
    ra = rec["regional_assignments"]
    rows = [("report_type", rec["report_type"]), ("state", rec["state"]), ("counties_summary", rec["counties_summary"]),
            ("regional_assignments", "; ".join(f"{k} {v['name']}: {len(v['counties'])} counties" for k, v in ra.items())),
            ("index_base_year", rec["index_base_year"]),
            ("weighting", f"{'on' if w['enabled'] else 'off'}; source {w['source_label']}; population year {w['pop_year']}"),
            ("suppression_mode", rec["suppression_mode"]),
            ("imputation", f"{im['imputations']} imputations; {im['suppressed_county_years_imputed']} county-years imputed"),
            ("model_specifications.summary", ms["summary"]), ("model_specifications.inference", ms["inference"]),
            ("evaluation_period", ev["summary"]), ("app_version", rec["app_version"]),
            ("hash_version", rec["hash_version"]),
            ("data_versions", f"{len(rec['data_versions'])} files, each a SHA-256 of its bytes (first 10 characters "
                              + ", ".join(v.split(':')[-1][:10] for v in rec["data_versions"].values()) + ")"),
            ("data_release (not hashed)", rec["data_release"]["source"]),
            ("generated (not hashed)", rec["generated"]), ("config_hash", rec["config_hash"])]
    return pd.DataFrame(rows, columns=["field", "value"])


def hash_after(rec: dict, change: str) -> tuple[str, str]:
    """The configuration hash the record would have after one change, and a plain description. The same function the app
    uses (stif.reports.record_hash), applied to an edited copy of the record: nothing is run.
    # R: digest::digest(json_py(core), algo = "sha256", serialize = FALSE) on an edited list"""
    r = copy.deepcopy(rec)
    if change == "nothing":
        what = "no change"
    elif change == "base year":
        r["index_base_year"] += 1
        what = f"the index base year set to {r['index_base_year']}"
    elif change == "suppression mode":
        r["suppression_mode"] = "exclude" if r["suppression_mode"] != "exclude" else "impute"
        what = f"the suppression mode set to {r['suppression_mode']}"
    elif change == "weighting":
        r["weighting"]["enabled"] = not r["weighting"]["enabled"]
        what = "population weighting switched " + ("on" if r["weighting"]["enabled"] else "off")
    elif change == "one data file":
        k = next(iter(r["data_versions"]))
        r["data_versions"][k] = "sha256:" + "0" * 64
        what = f"one byte of {k} changed (its fingerprint is different)"
    elif change == "generation time":
        r["generated"] = "2099-01-01T00:00:00"
        what = "the time the report was generated"
    elif change == "data release label":
        r["data_release"] = dict(r["data_release"], source="a remote data release")
        what = "the label of where the data were read from"
    else:
        raise ValueError(change)
    return record_hash(r), what


# ---- the sentence builder: the rule templates, each a function of one design's results ---------------------------------
def design_row(df, region, hiv, sti):
    r = df[(df.region == region) & (df.hiv == hiv) & (df.sti == sti)]
    return r.iloc[0] if len(r) else None


def dominant_county(res, region, hiv, sti) -> tuple[str, float]:
    """The county with the largest share of the region's within-year (year-demeaned) sum of squares of the STI index
    over the main sample: the county whose residuals dominate the CR2 df when one county drives the design (A20).
    # R: d |> group_by(year) |> mutate(xd = x - mean(x)) |> group_by(county) |> summarise(s = sum(xd^2)) |>
    #    mutate(share = s / sum(s)) |> slice_max(share)"""
    last = int(str(res["main_sample"]).split("-")[1])
    d = si.get_panel(res["wide"], region, hiv, sti, last, None)
    if d.empty:
        return "", float("nan")
    xd = d["x"] - d.groupby("year")["x"].transform("mean")
    s = (xd ** 2).groupby(d["county"]).sum()
    return (str(s.idxmax()), float(s.max() / s.sum())) if s.sum() > 0 else ("", float("nan"))


def sentences(res, cfg, region, hiv, sti) -> list[tuple[str, str]]:
    """(rule id, sentence) for every interpretation rule that fires for one design: IDX-REG-01/02/03/05, IDX-RGN-02/03,
    IDX-TWFE-01/02/03 and IDX-ROB-01, with the values filled in. The templates are the ones on pages 5-6 and page 14.
    # R: purrr::keep(rules, \\(r) r$condition(design)) |> purrr::map_chr(\\(r) glue::glue(r$template))"""
    reg, meas, st = cfg.region_label(region), hiv.replace("hiv_", ""), low(LABEL[sti])
    m = res["results"]
    m = m[m["sample"] == res["main_sample"]]
    a = design_row(m, region, hiv, sti)
    t = res["results_twfe"]
    t = design_row(t[t["sample"] == res["main_sample"]], region, hiv, sti)
    b = design_row(res["robustness"], region, hiv, sti)
    out = []
    if a is None or not np.isfinite(a.slope):
        return [("IDX-REG-04", f"No estimate for HIV {meas} on {st} in {reg}.")]
    n_c = len(cfg.regions[region])
    if np.isfinite(a.ci_l):
        if a.ci_l > 0:
            out.append(("IDX-REG-01", f"In {reg}, counties with a higher {st} index than the region's other counties in "
                        f"the same year also had a higher HIV {meas} index, more than chance alone would explain."))
        elif a.ci_u < 0:
            out.append(("IDX-REG-02", f"In {reg}, counties with a higher {st} index than the region's other counties in "
                        f"the same year had a lower HIV {meas} index, more than chance alone would explain."))
        else:
            out.append(("IDX-REG-03", f"In {reg}, the data cannot tell a positive from a negative association between "
                        f"the {st} index and the HIV {meas} index (95% interval {a.ci_l:.2f} to {a.ci_u:.2f})."))
    if a.counties in (1, 2):
        out.append(("IDX-RGN-02", f"{reg} has only {int(a.counties)} counties: its slopes are shown without an interval, "
                    "because cluster-robust inference needs at least three counties."))
    elif 3 <= n_c < K_SMALL:
        out.append(("IDX-RGN-03", f"{reg} has only {n_c} counties, so its intervals rest on very few clusters and can "
                    "change a lot if one county is added or removed."))
    if np.isfinite(a.get("df", np.nan)) and a.df < 4:
        cty, sh = dominant_county(res, region, hiv, sti)
        out.append(("IDX-REG-12", f"In {reg}, the interval for HIV {meas} on {st} has {a.df:.1f} degrees of freedom: it "
                    f"rests on little information."
                    + (f" {cty} holds {sh:.0%} of the region's within-year variation in the {st} index, so the "
                       f"interval mostly reflects that county's residuals." if cty and sh >= 0.4 else
                       " No single county dominates; the region has few counties.")
                    + " Report the df with the interval."))
    if np.isfinite(a.mi_lambda) and a.mi_lambda > 0.5:
        out.append(("IDX-REG-05", f"More than half of the uncertainty in this slope comes from the suppressed counts "
                    f"that were imputed ({a.mi_lambda:.0%})."))
    if t is not None and np.isfinite(t.slope) and np.isfinite(t.ci_l):
        ex_a, ex_t = bool(a.ci_l > 0 or a.ci_u < 0), bool(t.ci_l > 0 or t.ci_u < 0)
        if np.sign(t.slope) != np.sign(a.slope):
            out.append(("IDX-TWFE-01", f"In {reg}, the {st} slope for HIV {meas} changes sign when county fixed effects "
                        f"are added ({a.slope:.2f} to {t.slope:.2f}, 95% interval {t.ci_l:.2f} to {t.ci_u:.2f}). "
                        + ("That interval excludes zero: within counties over time the association runs the other way."
                           if ex_t else "That interval includes zero, so this is not a reversal: there is no clear "
                           "association within counties over time, and the year-effects slope is consistent with "
                           "lasting differences between counties.")))
        if ex_a and not ex_t:
            out.append(("IDX-TWFE-02", f"In {reg}, the {st} association with HIV {meas} excludes zero with year effects but not with county and year effects. That is consistent with lasting differences between counties, but it does not establish that there is no association within counties: the two-way slope uses only change within each county, and its interval can be wider or narrower than the year-effects one. Compare the two intervals and report both."))
        elif ex_t and not ex_a:
            out.append(("IDX-TWFE-03", f"In {reg}, the {st} association with HIV {meas} excludes zero with county and year effects but not with year effects only: change within counties over time goes with change in the STI index, while the comparison between counties in the same year is not clear."))
    if b is not None and np.isfinite(b.loo_min) and b.loo_min < 0 < b.loo_max:
        out.append(("IDX-ROB-01", f"In {reg}, dropping one county ({b.loo_county} is the most influential) can flip the "
                    f"sign of the {st} slope for HIV {meas}; the result rests on few counties."))
    return out
