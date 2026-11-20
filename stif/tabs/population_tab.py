"""Population & EHE tab: county and state population for every year in the population parquet, plus the EHE /
PS21-2102 views of the EHE dashboard (county typology toggles and the CBO directory).

Population sources (data/population/county_population.parquet): ACS 5-year (the years cached by the EHE dashboard),
the 2020 Census (PS21-2102 workbook), and AtlasPlus-implied county populations (total 2000-2024, 13+ 2008-2024).
The same parquet supplies the STI index's population weights.

# R: a Shiny module; the EHE typology colours are the dashboard's COMBOS table.
"""
from __future__ import annotations

import pandas as pd
from htmltools import TagList
from shiny import module, reactive, render, req, ui

from .. import data, figures
from ..config import POP_SOURCES, STATE_NAMES
from ..plotly_output import CHART_CONFIG, MAP_CONFIG, output_plotly, render_plotly
from ..ui_helpers import caption, html_table, md_caption, metric, swatch, YEAR_PLAY

# EHE dashboard (app.py): (ehe, rural, cbo) -> (label, colour); CVD-safe; the two EHE+Rural cells cannot occur.
COMBOS = {
    (0, 0, 0): ("High population", "#44AA99"), (1, 0, 0): ("+ EHE jurisdiction", "#88CCEE"),
    (0, 1, 0): ("+ Rural burden", "#FDB863"), (0, 0, 1): ("+ CBO present", "#882255"),
    (1, 1, 0): ("+ EHE + Rural", "#BBBBBB"), (1, 0, 1): ("+ EHE + CBO", "#1F4E99"),
    (0, 1, 1): ("+ Rural + CBO", "#B35806"), (1, 1, 1): ("+ EHE + Rural + CBO", "#BBBBBB"),
}
OTHER_LABEL, OTHER_COLOR = "Other county", "#EEEEEE"


@module.ui
def panel_ui():
    return ui.div(
        ui.output_ui("header"),
        ui.layout_columns(
            ui.input_select("source", "Population source", POP_SOURCES, selected="acs5"),
            ui.input_slider("year", "Year", min=2010, max=2024, value=2024, step=1, sep="", animate=YEAR_PLAY),
            ui.input_radio_buttons("scope", "Map", {"state": "Counties of the state", "us": "States (national)"},
                                   inline=True),
            col_widths=(4, 3, 5)),
        ui.output_ui("metrics"),
        ui.navset_card_underline(
            ui.nav_panel("Population map", output_plotly("pop_map"), ui.output_ui("pop_note")),
            ui.nav_panel("Population over time", output_plotly("trend"), ui.output_ui("trend_note")),
            ui.nav_panel("EHE county typology",
                         ui.layout_columns(ui.input_switch("t_hp", "High-population counties", False),
                                           ui.input_switch("t_ehe", "EHE jurisdiction", True),
                                           ui.input_switch("t_rural", "EHE rural burden", False),
                                           ui.input_switch("t_cbo", "PS21-2102 CBOs", True), col_widths=(3, 3, 3, 3)),
                         output_plotly("ehe_map"), ui.output_ui("ehe_legend"), ui.output_ui("ehe_notes")),
            ui.nav_panel("PS21-2102 CBOs", ui.input_switch("all_states", "All states", False),
                         ui.output_ui("cbo_table")),
            ui.nav_panel("County table", ui.output_ui("county_table"),
                         ui.download_button("county_csv", "Download CSV", class_="btn-sm btn-outline-secondary")),
            id="pop_tabs"),
        md_caption("PS21-2102 workbook extracts (EHE typology, CBO directory, 2020 counts) are restricted-derived "
                   "material: local use only, never deploy. Puerto Rico and the Virgin Islands are excluded, as in the "
                   "EHE dashboard."),
    )


@module.server
def panel_server(input, output, session, ctx):
    @reactive.calc
    def state():
        return ctx.state()

    @reactive.effect
    def _years():
        p = data.population()
        yrs = sorted(p.loc[p["source"] == input.source(), "year"].unique())
        with reactive.isolate():
            cur = input.year()
        if not yrs:
            return
        sel = int(cur) if cur and int(cur) in yrs else int(yrs[-1])
        ui.update_slider("year", min=int(yrs[0]), max=int(yrs[-1]), value=sel)

    @reactive.calc
    def pop_year() -> pd.DataFrame:
        req(input.year())
        p = data.population()
        return p[(p["source"] == input.source()) & (p["year"] == int(input.year()))]

    @render.ui
    def header():
        return ui.h4(f"{STATE_NAMES[state()]}: population and EHE / PS21-2102", class_="mt-2")

    @render.ui
    def metrics():
        p = pop_year()
        ps = p[p["state"] == state()]
        e = data.ehe_counties()
        es = e[e["state_abbr"] == state()]
        cb = data.ehe_cbos()
        cbs = cb[cb["state_abbr"] == state()]
        tiers = data.ehe_tiers()
        tier = tiers.loc[tiers["state"] == state(), "ehe_status"]
        ehe_pop = ps[ps["fips"].isin(es.loc[es["ehe"] == 1, "GEOID"])]["population"].sum()
        tot = ps["population"].sum()
        return ui.div(
            metric(f"Population, {input.year()}", f"{tot:,.0f}" if tot else "—",
                   help=POP_SOURCES[input.source()]),
            metric("Counties", f"{ps['fips'].nunique():,}"),
            metric("EHE Phase 1 counties", f"{int(es['ehe'].sum())}"),
            metric("Share living in EHE counties", f"{ehe_pop / tot:.1%}" if tot else "—"),
            metric("PS21-2102 CBOs", f"{len(cbs)}"),
            metric("EHE status (state)", str(tier.iat[0]) if len(tier) else "—"))

    @render_plotly
    def pop_map():
        p = pop_year()
        if input.scope() == "us":
            v = p.groupby("state")["population"].sum()
            hover = pd.Series({s: f"<b>{STATE_NAMES.get(s, s)}</b><br>{x:,.0f}" for s, x in v.items()})
            return figures.states_map(v, "Population", hover), MAP_CONFIG
        st = state()
        ps = p[p["state"] == st].set_index("fips")["population"]
        nm = data.county_names(st)
        info = data.county_info().query("state == @st")
        if st == "CT":
            leg, new = info.loc[info["vintage"] == 2021, "fips"], info.loc[info["vintage"] == 2023, "fips"]
            fips = list(leg) if ps.reindex(leg).notna().sum() > ps.reindex(new).notna().sum() else list(new)
        else:
            fips = list(info["fips"])
        hover = pd.Series({f: f"<b>{nm.get(f, f)}</b> ({f})<br>{ps.get(f, float('nan')):,.0f}" for f in fips})
        return figures.county_map(st, fips, z=ps, hover=hover, colorbar="Population",
                                  uirevision=f"pop-{st}"), MAP_CONFIG

    @render.ui
    def pop_note():
        p = pop_year()
        m = p.loc[p["state"] == state(), "method"].value_counts()
        return caption(f"{POP_SOURCES[input.source()]}, {input.year()}. Values: "
                       + ", ".join(f"{n} {k}" for k, n in m.items()) + ". AtlasPlus-implied populations are the "
                       "rates' own denominators (cases ÷ rate × 100,000); they match the 2020 Census to within 0.1% "
                       "for the median county.")

    @render_plotly
    def trend():
        p = data.population()
        p = p[p["state"] == state()].groupby(["source", "year"])["population"].sum().reset_index()
        return figures.population_trend_fig(p, f"{STATE_NAMES[state()]}: total population by source"), CHART_CONFIG

    @render.ui
    def trend_note():
        p = data.population()
        acs = sorted(p.loc[p["source"] == "acs5", "year"].unique())
        span = f"{acs[0]}-{acs[-1]}" if len(acs) > 1 else (str(acs[0]) if acs else "none")
        return caption(f"ACS 5-year years available: {span}. Each ACS year is a five-year period estimate labelled by "
                       "its last year. Retired codes are recoded (Shannon SD and Wade Hampton AK to their current "
                       "codes; Bedford city VA added into Bedford County before 2013). Newer ACS releases can be added "
                       "on the Mac with scripts/build_population.py --fetch-acs <years> (needs the Census key and "
                       "network).")

    # ---- EHE typology (EHE dashboard tab 2) ---------------------------------------------------------------------------
    @reactive.calc
    def ehe_view():
        e = data.ehe_counties()
        e = e[e["state_abbr"] == state()].copy()
        E, R, C, HP = int(input.t_ehe()), int(input.t_rural()), int(input.t_cbo()), bool(input.t_hp())
        has_cbo = e["cbo_count"] > 0
        member = ((e["high_pop"] if HP else False) | ((e["ehe"] == 1) if E else False) | (has_cbo if C else False))
        bits = zip(e["ehe"] * E, e["rural"] * R, has_cbo.astype(int) * C)
        e["category"] = [COMBOS[b][0] if ok else OTHER_LABEL for b, ok in zip(bits, member)]
        return e, (E, R, C, HP)

    @render_plotly
    def ehe_map():
        e, _ = ehe_view()
        st = state()
        cats = e.set_index("GEOID")["category"]
        colors = {lab: col for lab, col in COMBOS.values()} | {OTHER_LABEL: OTHER_COLOR}
        hover = pd.Series({g: (f"<b>{n}, {st}</b> ({g})<br>2020 population: {p:,.0f}<br>EHE: "
                               f"{'yes' if x else 'no'}<br>Rural burden: {'yes' if r else 'no'}<br>CBOs: {c}")
                           for g, n, p, x, r, c in zip(e["GEOID"], e["county_name"], e["population_2020"], e["ehe"],
                                                       e["rural"], e["cbo_count"])})
        fips = [f for f in data.county_info().query("state == @st")["fips"] if f in cats.index]
        return figures.county_map(st, fips, categories=cats, colors=colors, hover=hover,
                                  uirevision=f"ehe-{st}"), MAP_CONFIG

    @render.ui
    def ehe_legend():
        e, (E, R, C, HP) = ehe_view()
        counts = e["category"].value_counts()
        shown = [c for c in COMBOS if c[0] <= E and c[1] <= R and c[2] <= C and (HP or c != (0, 0, 0))]
        items = [COMBOS[c] for c in shown] + [(OTHER_LABEL, OTHER_COLOR)]
        return ui.div(*[ui.span(swatch(col), lab, " ", ui.tags.b(str(counts.get(lab, 0))), class_="item")
                        for lab, col in items], class_="stif-legend mt-1")

    @render.ui
    def ehe_notes():
        return md_caption("Toggles are additive colour layers, as in the EHE dashboard: high population, EHE "
                          "jurisdiction and CBO presence confer membership; rural burden is a state-level designation "
                          "(AL, AR, KY, MO, MS, OK, SC) that only recolours, so **+ EHE + Rural** is empty by "
                          "construction. Boundaries for Connecticut use the 2020-census counties of the workbook.")

    @render.ui
    def cbo_table():
        cb = data.ehe_cbos()
        if not input.all_states():
            cb = cb[cb["state_abbr"] == state()]
        if cb.empty:
            return caption("No PS21-2102 CBOs in this state.")
        t = cb.sort_values(["state", "cbo_name"])[["cbo_name", "county", "state", "jurisdiction",
                                                    "population_2020"]].rename(columns={
            "cbo_name": "CBO", "county": "County", "state": "State", "jurisdiction": "EHE jurisdiction type",
            "population_2020": "County population (2020)"})
        return TagList(caption(f"{len(t)} CBOs."), ui.div(html_table(t, num_cols=("County population (2020)",),
                                                                     digits=0), class_="stif-scroll"))

    @reactive.calc
    def county_frame() -> pd.DataFrame:
        st = state()
        p = data.population()
        p = p[p["state"] == st]
        latest = p.sort_values("year").groupby(["fips", "source"]).tail(1)
        w = latest.pivot_table(index="fips", columns="source", values="population")
        w.columns = [f"{c} ({int(latest[latest['source'] == c]['year'].max())})" for c in w.columns]
        e = data.ehe_counties().set_index("GEOID")[["ehe", "rural", "cbo_count", "high_pop"]]
        out = w.join(e, how="left").reset_index().rename(columns={"index": "fips"})
        out.insert(1, "county", out["fips"].map(data.county_names(st)))
        return out

    @render.ui
    def county_table():
        t = county_frame()
        return ui.div(html_table(t, digits=0), class_="stif-scroll")

    @render.download_button(filename=lambda: f"stif_population_{state()}.csv")
    def county_csv():
        yield county_frame().to_csv(index=False)
