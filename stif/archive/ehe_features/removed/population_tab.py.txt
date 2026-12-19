"""Population Dashboard tab (renamed from "Population & EHE", Seth 2026-11-23): county and state population for every
year in the population parquet, the EHE / PS21-2102 views of the EHE dashboard (county typology toggles and the CBO
directory), and a Moran's I panel that can import an STI Index run and measure spatial autocorrelation within its
regions (stif/moran.py; DECISIONS D-47).

Population sources (data/population/county_population.parquet): ACS 5-year (the years cached by the EHE dashboard),
the 2020 Census (PS21-2102 workbook), and AtlasPlus-implied county populations (total 2000-2024, 13+ 2008-2024).
The same parquet supplies the STI index's population weights.

# R: a Shiny module; the EHE typology colours are the dashboard's COMBOS table; Moran's I is spdep::moran.mc() and
#    spdep::localmoran_perm() per region.
"""
from __future__ import annotations

import pandas as pd
from htmltools import TagList
from shiny import module, reactive, render, req, ui

from .. import data, figures, watchdog
from .. import moran as mo
from ..config import POP_SOURCES, STATE_NAMES, SUPPRESSION_MODES, WEIGHT_TYPES
from ..plotly_output import CHART_CONFIG, MAP_CONFIG, output_plotly, render_plotly
from ..ui_helpers import alert, caption, html_table, md_caption, metric, swatch, YEAR_PLAY

# EHE dashboard (app.py): (ehe, rural, cbo) -> (label, colour); CVD-safe; the two EHE+Rural cells cannot occur.
COMBOS = {
    (0, 0, 0): ("High population", "#44AA99"), (1, 0, 0): ("+ EHE jurisdiction", "#88CCEE"),
    (0, 1, 0): ("+ Rural burden", "#FDB863"), (0, 0, 1): ("+ CBO present", "#882255"),
    (1, 1, 0): ("+ EHE + Rural", "#BBBBBB"), (1, 0, 1): ("+ EHE + CBO", "#1F4E99"),
    (0, 1, 1): ("+ Rural + CBO", "#B35806"), (1, 1, 1): ("+ EHE + Rural + CBO", "#BBBBBB"),
}
OTHER_LABEL, OTHER_COLOR = "Other county", "#EEEEEE"
LISA_COLORS = {"HH": "#d7301f", "LL": "#2a78d6", "HL": "#f4a582", "LH": "#92c5de", "n.s.": "#eeeeee",
               "no neighbours": "#ffffff", "not in a region": "#b9b8b1"}
LISA_LABEL = {"HH": "HH: high, high neighbours", "LL": "LL: low, low neighbours", "HL": "HL: high among low",
              "LH": "LH: low among high", "n.s.": "not significant", "no neighbours": "no neighbours in the group",
              "not in a region": "not in a region / no value"}
SCOPES = {"state": "The whole state", "regions": "Within each region (imported STI Index run)"}


@module.ui
def panel_ui():
    moran_panel = ui.nav_panel(
        "Moran's I",
        ui.output_ui("mi_import"),
        ui.layout_columns(
            ui.input_select("mi_var", "Variable", mo.VARIABLES, selected="hiv_prevalence"),
            ui.input_radio_buttons("mi_scope", "Moran's I across", SCOPES, selected="state"),
            ui.input_select("mi_weights", "Neighbours", WEIGHT_TYPES, selected="queen"),
            col_widths=(4, 4, 4)),
        ui.layout_columns(
            ui.input_numeric("mi_k", "k nearest", 5, min=2, max=12),
            ui.input_numeric("mi_band", "Band, km", 100, min=20, max=600, step=10),
            ui.input_slider("mi_year", "Year for the cluster map", min=2008, max=2024, value=2023, step=1, sep="",
                            animate=YEAR_PLAY),
            col_widths=(2, 2, 8)),
        ui.div(ui.input_task_button("mi_run", "Compute Moran's I", label_busy="Computing...", class_="btn-primary"),
               ui.download_button("mi_csv", "Download Moran's I (CSV)", class_="btn-sm btn-outline-secondary ms-2"),
               class_="d-flex align-items-center mb-2"),
        ui.output_ui("mi_status"),
        output_plotly("mi_fig"),
        ui.output_ui("mi_table"),
        output_plotly("mi_lisa"),
        ui.output_ui("mi_lisa_note"),
    )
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
            moran_panel,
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
        md_caption("PS21-2102 workbook extracts (EHE typology, CBO directory, 2020 counts): public data assembled for "
                   "this app. Puerto Rico and the Virgin Islands are excluded."),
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
        return ui.h4(f"{STATE_NAMES[state()]}: population dashboard (population, EHE / PS21-2102, Moran's I)",
                     class_="mt-2")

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
        fips = map_fips(st, ps)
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

    # ---- Moran's I (D-47) -------------------------------------------------------------------------------------------
    imported = reactive.value(None)            # the STI Index run brought in with "Import STI Index results"

    def run_label(r) -> str:
        c = r["cfg"]
        regs = ", ".join(f"{c.region_label(x)} ({len(v)})" for x, v in c.regions.items())
        src = c.region_source                                          # D-86
        if src is not None:
            regs += (f", suggested by an algorithm from {src.described}" + (" and modified by hand" if src.modified else "")
                     + (f", minimum lowered to {src.m} counties per region" if src.lowered else "")
                     + " (exploratory)")
        return (f"{STATE_NAMES.get(c.state, c.state)}: {regs}; base year {c.base_year}; "
                f"{'population-weighted' if c.weighted else 'unweighted'}; suppression "
                f"{SUPPRESSION_MODES.get(c.mode, c.mode).lower()}")

    @render.ui
    def mi_import():
        last, imp = ctx.last_index(), imported()
        parts = []
        if imp is not None:
            c = imp["cfg"]
            here = c.state == state()
            parts.append(alert(f"**Imported STI Index run.** {run_label(imp)}."
                               + ("" if here else f" It belongs to {STATE_NAMES.get(c.state, c.state)}: switch back "
                                  "to use its regions."), "success" if here else "warning"))
            if not here:
                parts.append(ui.input_action_button("mi_goto", f"Go to {STATE_NAMES.get(c.state, c.state)}",
                                                    class_="btn-sm btn-outline-primary mb-2"))
        if last is not None and (imp is None or last is not imp):
            parts.append(ui.div(
                ui.input_action_button("mi_import_btn", "Import STI Index results", class_="btn-sm btn-primary me-2"),
                ui.span(f"Last run in this session: {run_label(last)}.", class_="stif-caption"),
                class_="d-flex align-items-center flex-wrap mb-2"))
        elif last is None:
            parts.append(caption("No STI Index run in this session yet. Run the index on the STI Index tab, then "
                                 "import it here to compute Moran's I within its regions."))
        return TagList(*parts)

    @reactive.effect
    @reactive.event(input.mi_import_btn)
    def _import():
        r = ctx.last_index()
        if r is None:
            return
        imported.set(r)
        st = r["cfg"].state
        ui.update_radio_buttons("mi_scope", selected="regions")
        if st != state():
            ctx.set_state(st)                       # take the user straight to the run's state (global selector)
            ui.notification_show(f"Switched to {STATE_NAMES.get(st, st)}, where the STI Index was run.", duration=5)

    @reactive.effect
    @reactive.event(input.mi_goto)
    def _goto():
        r = imported()
        if r is not None:
            ctx.set_state(r["cfg"].state)

    def regions_ok() -> bool:
        r = imported()
        return r is not None and r["cfg"].state == state()

    @reactive.calc
    def mi_key():
        """Everything a Moran's I run depends on (the run is stale when this changes)."""
        scope = input.mi_scope()
        if scope == "regions" and regions_ok():
            groups = mo.groups_from_run(imported())
        else:
            groups = mo.state_group(state())
        return (state(), groups, input.mi_var(), input.mi_weights(), int(input.mi_k() or 5),
                float(input.mi_band() or 100), input.source(), scope if scope != "regions" or regions_ok() else "state")

    @ui.bind_task_button(button_id="mi_run")
    @reactive.extended_task
    async def mi_task(key):
        st, groups, var, kind, k, band, src, scope = key

        def work():
            try:
                return {"key": key, "tab": mo.by_year(st, groups, var, kind, k, band, src)}
            except Exception:
                return {"key": key, "error": watchdog.log_exception("Moran's I")}
        return await watchdog.run_in_job(f"Moran's I ({st})", ctx.session_id, work)

    @reactive.effect
    @reactive.event(input.mi_run)
    def _mi_run():
        if input.mi_scope() == "regions" and not regions_ok():
            ui.notification_show("Import an STI Index run for this state first; computing for the whole state.",
                                 type="warning")
        mi_task(mi_key())

    @reactive.calc
    def mi_result():
        req(mi_task.status() == "success")
        r = mi_task.result()
        req(r["key"][0] == state())
        return r

    def labels(key) -> dict:
        groups, scope = key[1], key[7]
        if scope != "regions":
            return {"State": STATE_NAMES.get(key[0], key[0])}
        c = imported()["cfg"] if imported() is not None else None
        return {g: (c.region_label(g) if c else g) + f" ({len(f)})" for g, f in groups}

    @reactive.effect
    def _mi_years():
        st, var = state(), input.mi_var()
        v = mo.values(st, var, input.source())
        if v.empty:
            return
        lo, hi = int(v["year"].min()), int(v["year"].max())
        with reactive.isolate():
            cur = input.mi_year()
        ui.update_slider("mi_year", min=lo, max=hi, value=min(max(int(cur or hi), lo), hi))

    @render.ui
    def mi_status():
        if mi_task.status() == "running":
            reactive.invalidate_later(1)
            step = watchdog.current_step(ctx.session_id, "Moran's I")
            return caption("Computing global Moran's I for every year (499 permutations each)…"
                           + (f" Now: {step}." if step else ""))
        try:
            r = mi_result()
        except Exception:
            return alert("Choose the variable, the scope and the neighbours, then press **Compute Moran's I**. "
                         + ("Import an STI Index run to compute it within its regions." if not regions_ok() else ""),
                         "info")
        if "error" in r:
            return alert(r["error"], "danger")
        if r["key"] != mi_key():
            return alert("Settings changed since the last computation: press **Compute Moran's I**.", "warning")
        return None

    @render_plotly
    def mi_fig():
        r = mi_result()
        req("error" not in r and len(r["tab"]))
        return figures.moran_groups_fig(r["tab"], labels(r["key"]), int(input.mi_year())), CHART_CONFIG

    @render.ui
    def mi_table():
        r = mi_result()
        if "error" in r:
            return None
        t, key = r["tab"], r["key"]
        lab = labels(key)
        if t.empty:
            return alert(f"No group has {mo.MIN_COUNTIES} or more counties with a published value in any year.",
                         "warning")
        yr = int(input.mi_year())
        q = t[t["year"] == yr]
        missing = [lab.get(g, g) for g, _ in key[1] if g not in set(q["group"])]
        show = pd.DataFrame({"Group": q["group"].map(lambda g: lab.get(g, g)), "Counties": q["n"].astype(int),
                             "Moran's I": q["I"], "E[I]": q["EI"], "z (normal)": q["z_norm"],
                             "p (permutation)": q["p_sim"]})
        w = WEIGHT_TYPES[key[3]] + (f", k = {key[4]}" if key[3] == "knn" else "") + (
            f", band {key[5]:g} km" if key[3] == "distance" else "")
        return TagList(
            ui.h6(f"Global Moran's I, {yr}: {mo.variable_label(key[2], POP_SOURCES.get(key[6], ''))}", class_="mt-3"),
            html_table(show, digits=3) if len(show) else caption("No group has enough counties with values this year."),
            caption(f"Neighbours: {w}; within {'each region, pairs inside the region only' if key[7] == 'regions' else 'the state'}"
                    f"; row-standardised; 499 permutations seeded by year. Published values only (2024 STI forecasts "
                    f"and imputed HIV counts are not data). A group-year needs {mo.MIN_COUNTIES} counties."
                    + (f" Too few counties with values in {yr}: {', '.join(missing)}." if missing else "")
                    + (" Within a region the STI index is the rate divided by the region's base, and Moran's I is "
                       "unchanged by rescaling, so these values hold for the index too." if key[7] == "regions"
                       else "")))

    @render.download_button(filename=lambda: f"stif_moran_{state()}_{input.mi_var()}.csv", media_type="text/csv")
    def mi_csv():
        r = mi_result()
        key = r["key"]
        lab = labels(key)
        t = r["tab"].assign(group_label=lambda d: d["group"].map(lambda g: lab.get(g, g)), state=key[0],
                            variable=key[2], neighbours=key[3], k=key[4], band_km=key[5], pop_source=key[6],
                            scope=key[7], permutations=mo.PERMUTATIONS)
        yield t.to_csv(index=False)

    @reactive.calc
    def mi_lisa_frame():
        r = mi_result()
        req("error" not in r)
        st, groups, var, kind, k, band, src, scope = r["key"]
        return mo.lisa(st, groups, var, int(input.mi_year()), kind, k, band, src)

    @render_plotly
    def mi_lisa():
        r = mi_result()
        req("error" not in r)
        st = r["key"][0]
        li = mi_lisa_frame()
        lab = labels(r["key"])
        nm = data.county_names(st)
        fips = map_fips(st, li.set_index("fips")["value"] if len(li) else pd.Series(dtype=float))
        cats = li.set_index("fips")["cluster"].reindex(fips).fillna("not in a region")
        grp = li.set_index("fips")["group"]
        val = li.set_index("fips")["value"]
        hover = pd.Series({f: f"<b>{nm.get(f, f)}</b> ({f})<br>{lab.get(grp.get(f, ''), grp.get(f, '—'))}<br>"
                              f"value {val.get(f, float('nan')):.2f}<br>{LISA_LABEL.get(cats[f], cats[f])}"
                           for f in fips})
        fig = figures.county_map(st, fips, categories=cats, colors=LISA_COLORS, labels=LISA_LABEL, hover=hover,
                                 uirevision=f"mi-{st}")
        return fig, MAP_CONFIG

    @render.ui
    def mi_lisa_note():
        r = mi_result()
        req("error" not in r)
        li = mi_lisa_frame()
        lab = labels(r["key"])
        if li.empty:
            return caption("No group has three or more counties with values this year.")
        cnt = li.groupby(["group", "cluster"]).size().unstack(fill_value=0)
        cnt.index = [lab.get(g, g) for g in cnt.index]
        hh = li[li["cluster"] == "HH"]
        names = data.county_names(r["key"][0])
        return TagList(
            ui.div(html_table(cnt.reset_index().rename(columns={"index": "Group"}), digits=0), class_="mt-2"),
            caption(f"Local Moran clusters in {int(input.mi_year())}, computed "
                    + ("within each region (a county's neighbours are its region's counties only)"
                       if r["key"][7] == "regions" else "across the state")
                    + "; conditional permutation, 499 draws, p < 0.05. Hot spots (HH): "
                    + (", ".join(f"{names.get(f, f)} ({lab.get(g, g).split(' (')[0]})" for f, g in
                                 zip(hh["fips"], hh["group"])) or "none") + "."))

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
        return md_caption("Toggles are additive colour layers: high population, EHE "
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


def map_fips(st: str, values: pd.Series) -> list[str]:
    """The state's map units; for Connecticut, the vintage (legacy counties or planning regions) holding more values."""
    info = data.county_info().query("state == @st")
    if st == "CT":
        leg, new = info.loc[info["vintage"] == 2021, "fips"], info.loc[info["vintage"] == 2023, "fips"]
        return list(leg) if values.reindex(leg).notna().sum() > values.reindex(new).notna().sum() else list(new)
    return list(info["fips"])
