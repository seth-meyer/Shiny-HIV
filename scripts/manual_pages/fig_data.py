"""
scripts/manual_pages/fig_data.py -- figure and text helpers for page 10, Data & suppression (D-69, D-70).

Four interactive Plotly panes (a dropdown each) and the text of the practice cell:
  bounds_explorer      one county's HIV rate by year if its suppressed counts were 1 case or 4 cases, beside the
                       published values and the mean imputed rate the STI Index uses
  draws_explorer       what the M imputation draws look like for one county (share of draws at 1, 2, 3, 4 cases)
  status_explorer      share of counties in each observation status by year, one measure per dropdown entry
  imputed_explorer     share of each region's county values that are imputed, by year, one HIV measure per entry
  county_history       a county's status history and how much of its index rests on imputation, as text

# R: plotly::plot_ly() with updatemenus (plotly::layout(updatemenus = ...)); the tables are dplyr summaries.
"""
from __future__ import annotations

from .common import menu_header
import numpy as np
import pandas as pd
import plotly.graph_objects as go

from stif import data
from stif import suppression as sp
from stif.config import HIV_MEASURES, LABEL, REGION_COLORS, STATUS_COLOR, STATUS_LABEL

STATE = "CA"
NAMES = data.county_names(STATE)
BAND = "#e87ba4"            # the app's colour for 'suppressed'
PUBLISHED = "#2a78d6"       # the app's colour for 'published'
IMPUTED = "#1f2a44"
DRAW_COLORS = {1: "#cfe3f7", 2: "#8fbdea", 3: "#4f93d9", 4: "#1d4f91"}


def top_suppressed(measure: str = "hiv_diagnoses", mode: str = "impute", n: int = 12) -> pd.DataFrame:
    """The n most suppressed California counties for one measure (sp.county_profile), most suppressed first; ties
    go to the longer suppressed run, then the FIPS code.
    # R: dplyr::arrange(desc(share_suppressed), desc(longest_suppressed_run)) |> head(n)"""
    d = data.state_frame(STATE, mode)
    prof = sp.county_profile(d[d["disease"] == measure])
    prof = prof.sort_values(["share_suppressed", "longest_suppressed_run", "fips"], ascending=[False, False, True])
    return prof.head(n).reset_index(drop=True)


def band_frame(fips: str, measure: str, res: dict) -> pd.DataFrame:
    """One county's yearly table: status, published rate, the rate at 1 and at 4 cases, and the mean imputed rate.
    # R: dplyr::left_join(lower, upper, by = c("fips", "year")) |> left_join(imputed_mean)"""
    lo = data.state_frame(STATE, "lower")
    hi = data.state_frame(STATE, "upper")
    key = ["fips", "disease", "year"]
    lo = lo[(lo["fips"] == fips) & (lo["disease"] == measure)]
    hi = hi[(hi["fips"] == fips) & (hi["disease"] == measure)]
    out = lo[key + ["obs_status", "rate", "cases", "rate_used"]].rename(columns={"rate_used": "at_1"})
    out = out.merge(hi[key + ["rate_used"]].rename(columns={"rate_used": "at_4"}), on=key, how="left")
    ci = res["county_index"]
    ci = ci[(ci["fips"] == fips) & (ci["disease"] == measure) & ci["is_imputed"]]
    out = out.merge(ci[key + ["rate"]].rename(columns={"rate": "imputed_mean"}), on=key, how="left")
    out["obs_status"] = out["obs_status"].astype(str)
    return out.sort_values("year").reset_index(drop=True)


def bounds_explorer(res: dict, measure: str = "hiv_diagnoses", n: int = 12):
    """Dropdown over the n most suppressed counties. For each: a pink bar in every suppressed year from the rate if
    the hidden count were 1 case (bottom) to the rate if it were 4 cases (top); the published rates (blue line, with
    published zeros at zero); the mean imputed rate the STI Index uses (dark diamonds, always inside the bar).
    # R: plotly::plot_ly() |> add_trace(error_y = list(arrayminus = hi - lo)) with a dropdown over counties"""
    prof = top_suppressed(measure, n=n)
    fig = go.Figure()
    per, buttons = 4, []
    for i, f in enumerate(prof["fips"]):
        g = band_frame(f, measure, res)
        name = NAMES.get(f, f)
        sup = g[g["obs_status"] == "suppressed"]
        vis = i == 0
        fig.add_trace(go.Scatter(
            x=sup["year"], y=sup["at_4"], mode="markers", name="If hidden count = 4 cases (top) to 1 case (bottom)",
            legendgroup="band", visible=vis, marker=dict(color=BAND, size=7, symbol="line-ew-open",
                                                         line=dict(width=2.5, color=BAND)),
            error_y=dict(type="data", symmetric=False, array=np.zeros(len(sup)), arrayminus=sup["at_4"] - sup["at_1"],
                         color=BAND, thickness=7, width=0),
            hovertext=[f"<b>{name}, {int(y)}</b><br>suppressed: 1-4 cases<br>rate if 1 case: {a:.1f}<br>rate if 4 cases: "
                       f"{b:.1f}" for y, a, b in zip(sup["year"], sup["at_1"], sup["at_4"])], hoverinfo="text"))
        fig.add_trace(go.Scatter(x=sup["year"], y=sup["at_1"], mode="markers", legendgroup="band", showlegend=False,
                                 visible=vis, marker=dict(color=BAND, size=7, symbol="line-ew-open",
                                                          line=dict(width=2.5, color=BAND)), hoverinfo="skip"))
        fig.add_trace(go.Scatter(
            x=g["year"], y=g["rate"].where(g["obs_status"].isin(["positive", "zero"])), mode="lines+markers",
            name="Published rate (blue; zeros sit at 0)", legendgroup="pub", visible=vis, connectgaps=False,
            line=dict(color=PUBLISHED, width=2), marker=dict(size=6),
            hovertext=[f"<b>{name}, {int(y)}</b><br>published: {int(c) if pd.notna(c) else '-'} cases<br>rate: "
                       f"{r:.1f}" if s in ("positive", "zero") else "" for y, c, r, s in
                       zip(g["year"], g["cases"], g["rate"], g["obs_status"])], hoverinfo="text"))
        fig.add_trace(go.Scatter(
            x=sup["year"], y=sup["imputed_mean"], mode="markers", name="Mean imputed rate (what the STI Index uses)",
            legendgroup="imp", visible=vis, marker=dict(color=IMPUTED, size=9, symbol="diamond"),
            hovertext=[f"<b>{name}, {int(y)}</b><br>mean of the imputed rates: {m:.1f}<br>(between {a:.1f} and {b:.1f})"
                       for y, m, a, b in zip(sup["year"], sup["imputed_mean"], sup["at_1"], sup["at_4"])],
            hoverinfo="text"))
        ns = len(sup)
        buttons.append(dict(label=name.replace(" County", ""), method="update",
                            args=[{"visible": [j // per == i for j in range(per * len(prof))]},
                                  {"title.text": f"{name}: {LABEL[measure]} rate if the {ns} suppressed years were "
                                                 "1 case or 4 cases"}]))
    fig.update_layout(
        title=dict(text=buttons[0]["args"][1]["title.text"], font=dict(size=14)),
        height=470, margin=dict(l=60, r=20, t=110, b=50), hovermode="closest",
        xaxis=dict(title="Year", dtick=2), yaxis=dict(title=f"{LABEL[measure]} per 100,000 people aged 13+",
                                                      rangemode="tozero"),
        legend=dict(orientation="h", y=-0.2, x=0),
        updatemenus=[dict(type="dropdown", buttons=buttons, x=0, y=1.2, xanchor="left", yanchor="top",
                          pad=dict(t=0, b=6))])
    return menu_header(fig)


def draws_explorer(res: dict, measure: str = "hiv_diagnoses", n: int = 12):
    """Dropdown over the n most suppressed counties. For each suppressed year, a stacked bar of the share of the
    M imputation draws that equal 1, 2, 3 and 4 cases. A tall dark segment means the model thinks the county had
    more cases that year.
    # R: draws <- mi$draws; prop.table(table(unlist(draws[i, m_cols]))) per county-year, as stacked bars"""
    d = res["mi"]["draws"]
    d = d[d["disease"] == measure]
    cols = [c for c in d.columns if c.startswith("m") and c[1:].isdigit()]
    M = len(cols)
    prof = top_suppressed(measure, n=n)
    fig, buttons, per = go.Figure(), [], 4
    for i, f in enumerate(prof["fips"]):
        g = d[d["fips"] == f].sort_values("year")
        v = g[cols].to_numpy()
        name = NAMES.get(f, f)
        for k in (1, 2, 3, 4):
            sh = (v == k).mean(axis=1)
            fig.add_trace(go.Bar(
                x=g["year"], y=sh, name=f"{k} case" + ("s" if k > 1 else ""), legendgroup=str(k), visible=i == 0,
                marker_color=DRAW_COLORS[k], showlegend=True,
                hovertext=[f"<b>{name}, {int(y)}</b><br>{int(round(s * M))} of {M} draws say {k} "
                           f"case{'s' if k > 1 else ''}<br>mean over the draws: {m:.2f} cases"
                           for y, s, m in zip(g["year"], sh, v.mean(axis=1))], hoverinfo="text"))
        buttons.append(dict(label=name.replace(" County", ""), method="update",
                            args=[{"visible": [j // per == i for j in range(per * len(prof))]},
                                  {"title.text": f"{name}: the {M} imputed counts, year by year"}]))
    fig.update_layout(
        barmode="stack", title=dict(text=buttons[0]["args"][1]["title.text"], font=dict(size=14)), height=430,
        margin=dict(l=60, r=20, t=110, b=50), xaxis=dict(title="Year (suppressed years only)", dtick=1),
        yaxis=dict(title=f"Share of the {M} draws", tickformat=".0%", range=[0, 1]),
        legend=dict(orientation="h", y=-0.22, x=0, title=dict(text="Imputed count: ")),
        updatemenus=[dict(type="dropdown", buttons=buttons, x=0, y=1.2, xanchor="left", yanchor="top",
                          pad=dict(t=0, b=6))])
    return menu_header(fig)


def status_explorer(mode: str = "impute", measures=None):
    """Dropdown over measures: the share of California counties in each observation status, by year.
    # R: dplyr::count(year, obs_status) |> mutate(share = n / sum(n)) |> plotly::plot_ly(type = "bar")"""
    measures = list(measures or ["hiv_diagnoses", "hiv_prevalence", "chlamydia", "gonorrhea", "syphilis"])
    d = data.state_frame(STATE, mode)
    fig, buttons, per = go.Figure(), [], len(STATUS_LABEL)
    for i, m in enumerate(measures):
        u = d[d["disease"] == m]
        sh = sp.status_shares(u)
        n_county = u.groupby("year")["fips"].nunique()
        for s in STATUS_LABEL:
            fig.add_trace(go.Bar(
                x=sh.index, y=sh[s], name=STATUS_LABEL[s], legendgroup=s, visible=i == 0, marker_color=STATUS_COLOR[s],
                hovertext=[f"<b>{LABEL[m]}, {int(y)}</b><br>{STATUS_LABEL[s]}: {v:.0%} of {int(n_county[y])} counties"
                           for y, v in zip(sh.index, sh[s])], hoverinfo="text"))
        buttons.append(dict(label=LABEL[m], method="update",
                            args=[{"visible": [j // per == i for j in range(per * len(measures))]},
                                  {"title.text": f"{LABEL[m]}: share of counties in each status, by year"}]))
    fig.update_layout(
        barmode="stack", title=dict(text=buttons[0]["args"][1]["title.text"], font=dict(size=14)), height=430,
        margin=dict(l=60, r=20, t=110, b=50), xaxis=dict(title="Year", dtick=2),
        yaxis=dict(title="Share of counties", tickformat=".0%", range=[0, 1]), legend=dict(orientation="h", y=-0.2),
        updatemenus=[dict(type="dropdown", buttons=buttons, x=0, y=1.2, xanchor="left", yanchor="top",
                          pad=dict(t=0, b=6))])
    return menu_header(fig)


def imputed_shares(res: dict) -> pd.DataFrame:
    """Per region, HIV measure and year: counties with an index value, how many of them are imputed, and the share.
    # R: res$region_index |> mutate(n = n_obs + n_imputed, share = n_imputed / n)"""
    ri = res["region_index"]
    ri = ri[ri["disease"].isin(HIV_MEASURES) & (ri["year"] >= 2008)].copy()
    ri["n_imputed"] = ri["n_imputed"].fillna(0)
    ri["n_values"] = ri["n_obs"] + ri["n_imputed"]
    ri["share"] = np.where(ri["n_values"] > 0, ri["n_imputed"] / ri["n_values"].where(ri["n_values"] > 0), np.nan)
    return ri


def imputed_explorer(res: dict):
    """Dropdown over the two HIV measures: for each region, the share of its county values in a year that are imputed
    (mean imputed rates) rather than published. The rest of every regional index is published data.
    # R: ggplot(imputed_shares, aes(year, share, colour = region)) + geom_line() + plotly::ggplotly()"""
    ri = imputed_shares(res)
    cfg = res["cfg"]
    regs = list(cfg.regions)
    fig, buttons, per = go.Figure(), [], len(regs)
    meas = [m for m in HIV_MEASURES if m in set(ri["disease"])]
    for i, m in enumerate(meas):
        for r in regs:
            g = ri[(ri["disease"] == m) & (ri["region"] == r)].sort_values("year")
            fig.add_trace(go.Scatter(
                x=g["year"], y=g["share"], mode="lines+markers", name=cfg.region_label(r), legendgroup=r,
                visible=i == 0, line=dict(color=REGION_COLORS[r], width=2.5), marker=dict(size=6),
                hovertext=[f"<b>{cfg.region_label(r)}, {int(y)}</b><br>{int(a)} of {int(b)} county values imputed"
                           for y, a, b in zip(g["year"], g["n_imputed"], g["n_values"])], hoverinfo="text"))
        buttons.append(dict(label=LABEL[m], method="update",
                            args=[{"visible": [j // per == i for j in range(per * len(meas))]},
                                  {"title.text": f"{LABEL[m]}: share of each region's county values that are imputed"}]))
    fig.update_layout(
        title=dict(text=buttons[0]["args"][1]["title.text"], font=dict(size=14)), height=430,
        margin=dict(l=60, r=20, t=110, b=50), xaxis=dict(title="Year", dtick=2),
        yaxis=dict(title="Share imputed", tickformat=".0%", rangemode="tozero"), legend=dict(orientation="h", y=-0.2),
        updatemenus=[dict(type="dropdown", buttons=buttons, x=0, y=1.2, xanchor="left", yanchor="top",
                          pad=dict(t=0, b=6))])
    return menu_header(fig)


def find_county(name: str) -> str:
    """A county's FIPS code from its name, with or without the word 'County', in any case.
    # R: counties$fips[match(tolower(name), tolower(counties$county))]"""
    key = name.strip().lower().removesuffix(" county")
    for f, n in NAMES.items():
        if n.lower().removesuffix(" county") == key:
            return f
    raise ValueError(f"No California county called {name!r}. Examples: {', '.join(list(NAMES.values())[:4])}.")


def county_history(name: str, measure: str, res: dict, mode: str = "impute") -> str:
    """The practice cell's printout: one line per year, the suppressed years, the longest run, and how much of the
    county's index rests on imputation.
    # R: purrr::walk(years, \\(y) cat(...)) on the county's rows of the status table"""
    f = find_county(name)
    d = data.state_frame(STATE, mode)
    if measure not in set(d["disease"]):
        raise ValueError(f"Measure {measure!r} is not one of {sorted(set(d['disease']))}.")
    u = d[d["disease"] == measure]
    g = u[u["fips"] == f].sort_values("year")
    prof = sp.county_profile(u).set_index("fips").loc[f]
    nm = NAMES[f]
    lines = [f"{nm}, {LABEL[measure]}: status in each year", ""]
    for r in g.itertuples():
        s = str(r.obs_status)
        what = ("suppressed: 1-4 cases hidden" if s == "suppressed" else
                "published zero" if s == "zero" else
                f"published {int(r.cases):,} cases, rate {r.rate:.1f} per 100,000" if s == "positive" else
                "not available")
        lines.append(f"  {int(r.year)}  {what}")
    n_sup, n_y, run = int(prof["n_suppressed"]), int(prof["n_years"]), int(prof["longest_suppressed_run"])
    lines += ["", f"Suppressed in {n_sup} of {n_y} years; longest run of suppressed years in a row: {run}.", ""]
    if measure not in HIV_MEASURES:
        lines.append(f"{LABEL[measure]} is a sexually transmitted infection measure. Its 'suppressed' cells are whole "
                     "jurisdictions that did not report, never small counts, so nothing is bounded or imputed (D-04).")
        return "\n".join(lines)
    ci = res["county_index"]
    ci = ci[(ci["fips"] == f) & (ci["disease"] == measure) & ci["w"].notna()]
    n_in, n_imp = len(ci), int(ci["is_imputed"].sum())
    if n_sup == 0:
        lines.append(f"Every year of {nm}'s {LABEL[measure]} series is published, so its index rests wholly on "
                     "published counts; the suppression setting does not change it.")
        return "\n".join(lines)
    lo = data.state_frame(STATE, "lower")
    hi = data.state_frame(STATE, "upper")
    sel = lambda x: x[(x["fips"] == f) & (x["disease"] == measure) & (x["obs_status"].astype(str) == "suppressed")]  # noqa: E731
    a, b = sel(lo)["rate_used"].mean(), sel(hi)["rate_used"].mean()
    mean_imp = ci.loc[ci["is_imputed"], "rate"].mean()
    share = n_imp / n_in if n_in else float("nan")
    lines.append(f"In its suppressed years the rate would average {a:.1f} per 100,000 if each hidden count were 1 case "
                 f"and {b:.1f} if each were 4 (mean imputed rate: {mean_imp:.1f}).")
    lines.append(f"Of the {n_in} years that enter {nm}'s {LABEL[measure]} index in this run, {n_imp} ({share:.0%}) "
                 "are imputed means; the rest are published values.")
    if share >= 0.5:
        lines.append("More than half of its index rests on imputation: read its individual trend as a model-based "
                     "estimate, and look at the regional index instead.")
    elif share > 0:
        lines.append("Part of its index rests on imputation; the published years carry the rest.")
    return "\n".join(lines)
