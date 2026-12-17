"""
scripts/manual_pages/p09_population.py -- page 9 of the manual: the Population Dashboard (D-05, D-27, D-28, D-47, D-62).

Six app panels (Population map, Population over time, Moran's I, EHE county typology, PS21-2102 CBOs, County table), plus
teaching panes that go beyond the app: why population matters when reading a rate, a source-comparison figure (dropdown:
county; slider: year), Moran's I in plain words (a Moran scatterplot with a dropdown, a slider over years for the state
and each region) and a practice cell that recomputes the local Moran (LISA) cluster map for any measure and year within
the STI Index run's regions. Data facts, not a run, except the Moran's I panel, which imports the STI Index run.

# R: an Rmd chapter; the figures are plotly::plot_ly(), the statistics spdep::moran.mc() / spdep::localmoran_perm().
"""
from __future__ import annotations

from .common import and_list

GLOSSARY = [
    ("Denominator", "The population a rate is divided by. HIV rates use people aged 13 and older; chlamydia, "
     "gonorrhea and syphilis rates use the total population."),
    ("Implied population", "A county's population recovered from its published counts and rates "
     "(100,000 x cases / rate), so it is the very denominator CDC used (D-05)."),
    ("Population method", "How a population value was made: implied, interpolated (filled between years), carried "
     "(held flat after the last year), state_share (total x the state's median 13+ share), published (Census, ACS), "
     "recoded or merged (retired ACS county codes, D-28)."),
    ("ACS 5-year estimate", "A survey-based population estimate pooled over five years and labelled by the last one; "
     "it has sampling error, largest in small counties."),
    ("Spatial autocorrelation", "Counties near each other have more similar values than counties far apart. "
     "Moran's I measures it."),
    ("Neighbours (weights)", "Which counties count as near: here, counties that share a border (the default), the k "
     "nearest, or all within a distance band."),
    ("Permutation test", "A p-value found by shuffling the county values among the counties many times (499 here) and "
     "asking how often a shuffle looks as clustered as the real map."),
    ("Moran scatterplot", "Each county's value against the average of its neighbours; its four corners are the "
     "HH, LL, HL and LH cluster types."),
    ("HH / LL / HL / LH", "Local Moran types: HH a high county among high neighbours (hot spot), LL low among low "
     "(cold spot), HL a high county among low ones, LH a low county among high ones (outliers)."),
    ("Multiple testing", "Running many tests: with many counties, about 5% reach p < 0.05 by chance alone."),
    ("Within-region Moran's I", "Moran's I computed with neighbours restricted to the same STI Index region; it asks "
     "whether counties still cluster after the regions have been accounted for."),
    ("EHE Phase I", "The 48 counties (plus Washington DC and San Juan) where more than half of new HIV diagnoses "
     "occurred, named first by Ending the HIV Epidemic."),
    ("Rural burden", "A state-level EHE designation (7 states with many rural diagnoses); the app marks every "
     "county of such a state."),
]


def _facts(c: dict, F: dict) -> dict:
    """Numbers this page quotes that facts() does not hold, computed from the data and the cached Moran's I.
    # R: a named list of summaries of the population table and the spdep results"""
    from stif import data
    cfg = c["run"]["cfg"]
    lab = cfg.region_label
    names = data.county_names("CA")
    p = data.population()
    p = p[p["state"] == "CA"].copy()
    p["population"] = p["population"].astype(float)
    w = p[p["year"] == 2023].pivot_table(index="fips", columns="source", values="population")
    r_acs = (w["acs5"] / w["atlas_total"]).dropna()
    far = (r_acs - 1).abs().sort_values().index[-1]
    r13 = (w["atlas_13plus"] / w["atlas_total"]).dropna()
    m13 = p[(p["source"] == "atlas_13plus") & (p["year"] == 2023)]["method"].value_counts()
    la = next(f for f, n in names.items() if n == "Los Angeles County")
    lav = p[(p["fips"] == la) & (p["year"].isin([2020, 2023]))].set_index(["source", "year"])["population"]
    mo = c["moran"]
    li = mo["lisa"]
    nm = lambda f: names.get(f, f).replace(" County", "")                                # noqa: E731
    clus = {k: [f"{nm(f)} ({lab(g)})" for f, g in zip(s["fips"], s["group"])]
            for k, s in ((k, li[li["cluster"] == k]) for k in ("HH", "LL", "HL", "LH"))}
    tested = int(li["p_sim"].notna().sum())
    st, rg = mo["state"], mo["regions"]
    r23 = rg[rg["year"] == 2023]
    return {"names": names, "r_acs_med": float(r_acs.median()), "r_acs_far": (names[far], float(r_acs[far]),
                                                                              float(w.at[far, "atlas_total"])),
            "r_acs_range": (float(r_acs.min()), float(r_acs.max())), "r13": (float(r13.min()), float(r13.max())),
            "n13_implied": int(m13.get("implied", 0)), "n13": int(m13.sum()),
            "n13_other": and_list(f"{n} {k.replace('_', ' ')}" for k, n in m13.items() if k != "implied") or "none",
            "n_carried24": int(((p["source"] == "atlas_total") & (p["year"] == 2024)
                                & (p["method"] == "carried")).sum()),
            "la": {"acs": float(lav[("acs5", 2023)]), "tot": float(lav[("atlas_total", 2023)]),
                   "p13": float(lav[("atlas_13plus", 2023)]), "census": float(lav[("census2020", 2020)]),
                   "tot20": float(lav[("atlas_total", 2020)])},
            "clus": clus, "tested": tested, "n_clus": sum(len(v) for v in clus.values()),
            "expected": 0.05 * tested, "n_li": len(li),
            "st_range": (float(st["I"].min()), float(st["I"].max())),
            "gy": len(rg), "gy_sig": int((rg["p_sim"] < 0.05).sum()),
            "r_sig": [lab(r.group) for r in r23.itertuples() if r.p_sim < 0.05],
            "r_hi": max(((r.I, lab(r.group)) for r in r23.itertuples()))}


def build(M, F, c):
    """Append page 9. # R: a chapter of an Rmd file."""
    M.section, M.source = "9. Population Dashboard", "Data facts, not a run: no configuration hash."
    pp, mm, ps = F["pop"], F["moran"], F["popsrc"]
    q = _facts(c, F)
    la = q["la"]
    h13 = f"{q['r13'][0]:.0%} to {q['r13'][1]:.0%}"
    M.page(9, "Population Dashboard",
           f"""
The Population Dashboard answers one question that sits under every other page: **how many people is each number
divided by, and where did that number of people come from?** It also shows the Ending the HIV Epidemic (EHE) layers and
asks whether counties that sit next to each other have similar rates (Moran's I). Nothing here is a model result, apart
from the Moran's I panel, which can use the regions of an STI Index run.

**California in one paragraph.** {pp['total']:,.0f} people (ACS 5-year, 2024). EHE tier *{pp['status']}*, with
{pp['n_ehe']} EHE Phase I counties ({pp['ehe_names']}) holding {pp['share_ehe']:.1%} of the population;
{pp['n_cbo']} PS21-2102 community-based organizations (CBOs) in {pp['n_cbo_counties']} counties. These are data facts
(data: {F['release']}).
""", source="Data facts, not a run: no configuration hash.")

    # ================================================================================================================
    M.sub("Why population matters for reading a rate", f"""
A county rate is cases divided by people, times 100,000. Two counties with the same number of cases have very different
rates if one is ten times larger, so **the population is half of every rate in this app**. Three consequences for a
reader:

1. **HIV and STI rates do not share a denominator.** HIV diagnoses and HIV prevalence are per 100,000 people *aged 13 and
   older*; chlamydia, gonorrhea and syphilis are per 100,000 *total population*. The two differ by design: across
   California's counties the 13+ population is {h13} of the total.
2. **There are four population sources, and they disagree a little.** The dashboard's **Population source** menu offers:
   *AtlasPlus-implied total* (2000-2024), *AtlasPlus-implied aged 13+* (2008-2024), the *2020 Census* (one year), and
   *ACS 5-year estimates* (2010-2024; each value is a five-year average labelled by its last year, and it is a survey
   estimate with sampling error). The two AtlasPlus series are *implied*: the app recovers each county's population as
   100,000 x cases / rate from the published numbers, so they are exactly the denominators CDC used (D-05, Methods M1).
   Where a value could not be recovered, the app fills it and records how in the `method` column: *interpolated*
   (between the county's neighbouring years), *carried* (held flat after the last year: this is every county's
   AtlasPlus total in 2024, {q['n_carried24']} of {F['n_counties']}), or *state_share* (the county's total times the
   state's median 13+ share, for a county whose HIV rates are never published). ACS and Census values are *published*
   (a few retired ACS codes are *recoded* or *merged*; D-27, D-28).
3. **Which source the STI Index uses matters less than readers expect.** In the California preset the regions are
   *unweighted*, so the **Population source** and **Population base year** on the STI Index tab touch only two things: the
   population-weighted variant of the Index performance check and the point sizes in the Index OLS figures. They do not
   enter the regressions or the index itself. If you switch **Population-weight the regions** on, the source sets each
   county's weight, and the matching choice for HIV is the 13+ source.

**Worked example, Los Angeles County.** In 2023 the sources give {la['acs']:,.0f} (ACS), {la['tot']:,.0f} (AtlasPlus total)
and {la['p13']:,.0f} (AtlasPlus 13+); the 2020 Census counted {la['census']:,.0f} against {la['tot20']:,.0f}
implied for 2020. Across all of California's counties the ACS-to-AtlasPlus ratio has a median of {q['r_acs_med']:.3f}, but it runs from
{q['r_acs_range'][0]:.2f} to {q['r_acs_range'][1]:.2f}; the widest gap is {q['r_acs_far'][0]} (ratio {q['r_acs_far'][1]:.2f}, about
{q['r_acs_far'][2]:,.0f} people), a small county where a survey estimate is noisy. In the two figures below, pick a county and
slide the year to see where the sources agree and where they do not.
""")
    M.md("**Pane 1: one county, four sources.** Choose a county in the dropdown. Hover for the value and how it was made.")
    M.code('''# Teaching figure: one county's population under each of the four sources (dropdown: county)
# R: plotly::plot_ly(df, x = ~year, y = ~population, color = ~source) with a dropdown over counties
from manual_pages.fig_population import source_compare_fig, source_ratio_fig
p9_pop = data.population()
p9_pop = p9_pop[p9_pop["state"] == "CA"].astype({"population": float})
source_compare_fig(p9_pop, NAMES, "Los Angeles County")''')
    M.md("""
**How to read it.** The lines are close together for large counties and drift apart for small ones. A line that is
flat at its right-hand end is not new information: it is the *carried* value (hover to see). The 2020 Census is a single dot.


**What a researcher may conclude:** for a county of tens of thousands or more, the source choice moves a rate's denominator by a
few per cent at most; for the smallest counties it can move it by tens of per cent, and the rate moves the opposite way.
**What not to conclude:** that one source is "right". The AtlasPlus-implied series are the app's rates' own denominators; the
ACS and Census are independent counts of a slightly different thing.
""")
    M.md("**Pane 2: every county at once.** Slide the year. Each dot is a county; the dotted line at 1 is exact agreement.")
    M.code('''# Teaching figure: every county's ratio of ACS to AtlasPlus total, and of the 13+ to the total (slider: year)
# R: plotly::plot_ly(frame = ~year) of ratio ~ log10(population)
source_ratio_fig(p9_pop, NAMES, list(range(2010, 2025)))''')
    M.md(f"""
**How to read it.** Purple dots (ACS / AtlasPlus total) cluster around 1 and fan out to the left, where counties are small.
Green dots (13+ / total) sit below 1 by construction (the 13+ series leaves out children). In 2023, {q['n13_implied']} of {q['n13']} California counties
have an implied 13+ value; the others are {q['n13_other']}. A county whose 13+ value is *state_share* sits at the state's median share, not at its own. **What this means:** differences between sources are a reason to be careful with small counties, not a
reason to distrust the large ones.
""")

    # ================================================================================================================
    M.panel(
        "Population map",
        "county population for the chosen source and year (or states, nationally), with metric cards above.",
        '''# Population source: ACS 5-year estimates; Year: 2024 (the tab's defaults)
# R: sf::st_read(counties) |> dplyr::left_join(pop) |> ggplot2::geom_sf(aes(fill = population))
p = data.population()
ps = p[(p["state"] == "CA") & (p["source"] == "acs5") & (p["year"] == 2024)].set_index("fips")["population"]
fips = data.map_fips("CA", "hiv_prevalence", 2023)
lock_zoom(figures.county_map("CA", fips, z=ps, colorbar="Population",
                             hover=pd.Series({f: f"<b>{NAMES.get(f, f)}</b><br>{ps.get(f, np.nan):,.0f}"
                                              for f in fips})))''',
        "Darker means more people. The colour scale tops out at the 95th percentile, so Los Angeles does not wash out "
        "the rest. Hover for the exact number. Above the map, the metric cards give the state's population, how many EHE "
        "Phase 1 counties it has, the share of residents living in them, and the number of PS21-2102 CBOs. Under the map "
        "the app names the source and counts how each county's value was made (implied, interpolated, carried, "
        "state_share, published).",
        f"Metric cards for California: population {pp['total']:,.0f}; EHE Phase 1 counties {pp['n_ehe']}; share living "
        f"in EHE counties {pp['share_ehe']:.1%}; PS21-2102 CBOs {pp['n_cbo']}. The population is concentrated: the "
        f"{pp['n_ehe']} EHE counties hold {pp['share_ehe']:.0%} of the state, so a statewide rate is dominated by a handful "
        "of places.",
        ["**Population source** → *ACS 5-year estimates (B01003)* → AtlasPlus-implied total or 13+, 2020 Census "
         "(D-05).", "**Year** → 2024 (the slider's play button animates it); **Map** → *Counties of the state* or "
         "*States (national)*."],
        [("POP-MAP-01", "population.method in {implied, interpolated, carried, state_share}", "{county}'s {year} "
          "population is {method}, not a published count.", "data/population; D-05"),
         ("POP-SRC-01", "population rows for one county-year under 2 or more sources", "{county} in {year}: the sources "
          "give {min} to {max} people. The rate's own denominator is the AtlasPlus-implied {13+ for HIV, total for the "
          "STIs} value; the other sources are for comparison.", "data/population; D-05, D-27"),
         ("POP-SRC-02", "population.source == atlas_13plus and method == state_share", "{county}'s population aged 13+ "
          "was not published; it is the total times the state's median 13+ share, so the HIV rate that uses it is not a "
          "published number for this county.", "data/population; D-05; DATA_DICTIONARY")],
        [("Q-POP-03", "Which population does the STI Index use?", "The index itself uses published rates and no "
          "population. The Population source and base year set the weights only if Population-weight the regions is on; "
          "with it off they change only the population-weighted variant of the Index performance check and the point "
          "sizes in the Index OLS figures.", "POP-SRC-01"),
         ("Q-POP-04", "Why does the ACS total differ from the AtlasPlus total?", "The ACS is a five-year survey "
          "average with sampling error, labelled by its last year; the AtlasPlus total is implied from CDC's own counts "
          "and rates (population method: implied, interpolated or carried). The difference is largest in small counties.",
          "POP-SRC-01, POP-MAP-01")],
        "AtlasPlus-implied populations are the rates' own denominators: 10^5 x cases / rate, the median over the STIs for "
        "totals; HIV prevalence, then diagnoses, for the 13+ population. Methods M1; D-05, D-27, D-28.",
        steps=["Open the **Population Dashboard** tab and look at the cards above the sub-tabs.",
               "Choose **Population source** and **Year**; the map and cards update.",
               "Set **Map** to *States (national)* to compare states; back to *Counties of the state* for counties.",
               "Read the note under the map for how many county values are implied, interpolated, carried or state_share."],
        can=["See where people live and which counties dominate the state total.",
             "Check how a county's population was obtained before using it as a denominator or weight.",
             "Compare sources for the same county and year."],
        cannot=["Say which source is correct: they measure slightly different things.",
                "Read a rate off this map: it shows people, not cases.",
                "Treat a *carried*, *interpolated* or *state_share* value as a count: it is a fill."],
        report=f"California's population was {pp['total']:,.0f} (ACS 5-year estimate, 2024); the {pp['n_ehe']} EHE Phase I "
               f"counties held {pp['share_ehe']:.0%} of residents.",
        check=[("Two counties each reported 10 cases. Why might their rates differ a lot?", "Their rates divide by "
                "different populations; the smaller county's rate is larger. That is why the app shows rates, not counts."),
               ("In the California preset the regions are unweighted. What does the population source change?",
                "Only the population-weighted variant of the Index performance check and the point sizes in the Index OLS "
                "figures; not the index, the regressions or the trend lines."),
               ("A county's 2024 AtlasPlus total looks identical to 2023. Why?", f"It is carried: the total is held flat "
                f"after the last year ({q['n_carried24']} of {F['n_counties']} California counties).")])

    # ----------------------------------------------------------------------------------------------------------------
    M.panel(
        "Population over time",
        "the state's total population by source and year.",
        '''# R: ggplot2::ggplot(pop, aes(year, population, colour = source)) + geom_line() + geom_point()
p = data.population()
p = p[p["state"] == "CA"].groupby(["source", "year"])["population"].sum().reset_index()
figures.population_trend_fig(p, "California: total population by source")''',
        "One line per source. Each ACS year is a five-year period estimate labelled by its last year. The 2020 Census is "
        "one dot. The 13+ line sits below the others because it leaves out children.",
        f"The ACS and AtlasPlus-implied totals differ by at most {ps['gap']:.1%} in any year of {ps['years']}. The 13+ series is smaller by "
        f"design ({ps['s13'][0]:.0%}-{ps['s13'][1]:.0%} of the total): it is the HIV rates' denominator. At the state level the "
        f"sources agree to within {ps['gap']:.1%}; the county-level differences in the panes above are hidden inside a state total.",
        ["**Population source** and **Year** do not change this chart; it always shows every source.",
         "**State** (left panel) → the state whose total is drawn."],
        [("POP-TR-01", "state total by source, same year, gap = |acs5 - atlas_total| / atlas_total", "In {year} the "
          "ACS and AtlasPlus totals for {state} differ by {gap}.", "data/population; D-27")],
        [("Q-POP-05", "Why is there a line that is shorter than the others?", "Each source covers different years: "
          "AtlasPlus total 2000-2024, 13+ 2008-2024, ACS 2010-2024 and the Census 2020 only.", "POP-TR-01")],
        "Population sources and recodes: D-05, D-27, D-28. The state value is the sum of county values.",
        steps=["Open **Population over time**.", "Hover on a point for the year and the value.",
               "Click a legend entry to hide or show a source."],
        can=["See whether the sources tell the same story at the state level.", "See how far each source reaches in time."],
        cannot=["Compare county-level agreement: totals hide offsetting differences (use pane 2 above).",
                "Infer cases: it is population only."],
        report=f"California's population by source agreed to within {ps['gap']:.1%} between the ACS and the AtlasPlus-implied "
               f"total over {ps['years']}.",
        check=[("Why is the 13+ line lower?", f"It leaves out children under 13: {ps['s13'][0]:.0%}-{ps['s13'][1]:.0%} of the "
                "total. It is the denominator of the HIV rates."),
               ("Does close agreement of state totals prove the counties agree?", "No. Over- and under-counts in different "
                "counties can cancel in the state sum; see the county ratio figure.")])

    # ================================================================================================================
    M.sub("Moran's I in plain words", f"""
**The question.** Do counties that sit next to each other have more similar rates than counties far apart? If so, the map is
*spatially autocorrelated*: a county's neighbours tell you something about it. In HIV and STI data this is expected, because
transmission networks, health services and populations do not stop at county lines.

**Global Moran's I** is one number for the whole map in one year. Above 0 means similar values sit together (clustered);
about 0 means no pattern; below 0 means neighbours tend to differ (a checkerboard). The app computes it on
log(1 + rate), counting as neighbours counties that share a border (the default **Neighbours**: contiguity; *k nearest* and *inverse distance
within a band* are the alternatives). Moran's I never says *why* values cluster, and it is not an effect of anything.

**The p-value is a permutation p-value.** The app shuffles the county values among the counties 499 times, keeps the map's
shape and neighbours fixed, and counts how often a shuffled map is as clustered as the real one. A p below 0.05 means
very few shuffles looked as clustered as the real map; it is a statement about this pattern against chance, not about the
size or importance of the clustering.

**Local Moran (LISA)** asks the same question about each county and draws the map. The four cluster types:
**HH** (a high county with high neighbours: a hot spot), **LL** (low among low: a cold spot), **HL** (a high county among low
ones) and **LH** (a low county among high ones); the last two are outliers. A county is coloured only if its own permutation p
is below 0.05; otherwise it is grey (*not significant*). The pane below is the *Moran scatterplot* behind the
map: a county's own value (across) against the average of its neighbours (up); the corners are the cluster types.

**Two traps.** (1) *Many tests.* The cluster map tests every county. With {q['tested']} counties tested, about
{q['expected']:.1f} would reach p < 0.05 even if nothing were clustered, so a handful of coloured counties are leads to
check, not findings. 

(2) *Whole state versus within regions.* The state-wide I is large because the state has high-rate and low-rate parts. The STI Index
regions group neighbouring counties, so much of that clustering can be *between* regions. The regression design is
within regions, so the relevant check is **Within each region (imported STI Index run)**: it keeps only pairs of counties inside the
same region and asks whether counties are still alike *after* the regions are taken into account (D-47, Methods M4).
""")
    M.md("**Pane 3: the Moran scatterplot.** The dropdown picks all counties or one region. Hover for the county; the dotted "
         "lines split the corners.")
    M.code('''# Teaching figure: the Moran scatterplot behind the LISA map, HIV prevalence 2023, within the run's regions (dropdown)
# R: spdep::moran.plot(x, listw)
from manual_pages.fig_population import moran_scatter_fig, moran_years_fig
p9_labels = {g: f"{cfg.region_label(g)} ({len(f)})" for g, f in cache["moran"]["groups"]}
p9_labels["State"] = "The whole state"
moran_scatter_fig(cache["moran"]["lisa"], NAMES, p9_labels, 2023)''')
    M.md(f"""
**How to read it.** Dots in the upper right (red) are hot spots: higher than their region's average, with higher-than-average neighbours.
Lower left (blue) are cold spots. A dot with no colour (grey) falls in a corner too, but not clearly enough: it could easily
be chance. Here {q['n_clus']} of {q['n_li']} California counties are coloured (HH: {', '.join(q['clus']['HH']) or 'none'}; LL: {', '.join(q['clus']['LL']) or 'none'};
HL: {', '.join(q['clus']['HL']) or 'none'}; LH: {', '.join(q['clus']['LH']) or 'none'}); {q['expected']:.1f} would be expected by chance alone.
""")

    # ----------------------------------------------------------------------------------------------------------------
    M.panel(
        "Moran's I",
        "global Moran's I by year for any measure, across the state or within each region of an imported STI Index "
        "run, and a local Moran (LISA) cluster map.",
        ['''# Moran's I across: Within each region (imported STI Index run); Variable: HIV prevalence
# R: spdep::moran.mc() by year and region
mi = cache["moran"]
labels = {g: f"{cfg.region_label(g)} ({len(f)})" for g, f in mi["groups"]}
figures.moran_groups_fig(mi["regions"], labels, 2023)''',
         '''# LISA clusters in 2023, computed within each region
# R: spdep::localmoran_perm() within region, mapped with ggplot2::geom_sf()
category_map(mi["lisa"].set_index("fips")["cluster"], LISA_COLORS, LISA_LABEL)''',
         '''# Teaching figure: the state-wide and within-region Moran's I together, with a year slider (black outline: p < 0.05)
# R: plotly::plot_ly(frame = ~year)
moran_years_fig(mi["state"], mi["regions"], {**labels, "State": "The whole state"})'''],
        "Moran's I above 0: counties near each other have similar values. Outlined points: permutation p < 0.05. In the "
        "third figure, drag the slider: a big marker sits on each line in that year and the line of text above lists every I "
        "and p. On the map, HH (red) is a high county among high neighbours, LL (blue) low among low, HL (light red) a "
        "high county among low ones and LH (light blue) the reverse; grey is not significant and white has no neighbours in its "
        "region. The 2024 STI forecasts and the imputed HIV counts are not data and are never used here; only published rates.",
        f"Across the whole state, HIV prevalence clusters strongly (2023: I = {mm['I']:.3f}, p = {mm['p']:.3f}; p < 0.05 "
        f"in {mm['n_sig_years']} of {mm['n_years']} years). Within the preset regions, 2023: {mm['regions']}. "
        f"Hot spots within regions: {mm['hh'] or 'none'}. "
        + ("No region reaches p < 0.05. That is consistent with most of the clustering being between regions, "
           "which the regions already capture, but it does not establish it: each region has few counties, so its "
           "test has little power. " if mm["region_sig"] == 0 else
           f"Only {and_list(q['r_sig'])} reaches p < 0.05 in 2023, and across all region-years {q['gy_sig']} of {q['gy']} "
           "do. That is consistent with most of the state-wide clustering being between regions, which the regions "
           "already capture; it does not establish it, because a region's test has little power with few counties. ")
        + f"(Imported run: configuration {F['h_ix']}.)",
        ["**Import STI Index results** → switches to the run's state and its regions (D-47).",
         "**Variable** → HIV prevalence; **Moran's I across** → *The whole state* or *Within each region*; "
         "**Neighbours**, **k nearest**, **Band, km**; **Year for the cluster map** → 2023; **Compute Moran's I**; "
         "**Download Moran's I (CSV)**."],
        [("POP-MI-01", "moran.by_year: p_sim < 0.05 and I > 0", "In {group}, counties with similar {variable} sit "
          "near each other in {year} (Moran's I {I}, p {p}).", "stif/moran.py; D-47"),
         ("POP-MI-02", "moran.by_year: group-year missing (n < MIN_COUNTIES = 5)", "{group} has too few counties with "
          "a value in {year} to compute Moran's I.", "stif/moran.py; D-47"),
         ("POP-MI-03", "moran.by_year: p_sim >= 0.05", "In {group} in {year} there is no clear evidence that the "
          "counties' {variable} is more alike among neighbours than chance would give (Moran's I {I}, p {p}). This "
          "does not show the values are unrelated: with few counties the test has little power.",
          "stif/moran.py; D-47"),
         ("POP-MI-04", "moran.by_year state p_sim < 0.05 and I > 0, and every region with a test has p_sim >= 0.05 "
          "in the same year (a region with too few counties has no test, POP-MI-02, and is named as untested)",
          "The state-wide clustering in {year} is consistent with clustering mostly between the regions, which is the "
          "pattern the regional design assumes; it does not establish it. No region's test is clear, but each rests "
          "on few counties and has little power. Name any region with too few counties to be tested (POP-MI-02).",
          "stif/moran.py; D-47; Methods M4"),
         ("POP-MI-05", "moran.lisa: cluster in {HH, LL}", "{county} is a {HH hot spot / LL cold spot} for {variable} in "
          "{year} within {region}. With {n} counties tested about {0.05 n} reach p < 0.05 by chance.",
          "stif/moran.py; D-47"),
         ("POP-MI-06", "moran.lisa: cluster in {HL, LH}", "{county} is {higher / lower} than its neighbours for "
          "{variable} in {year}: an outlier, not a cluster.", "stif/moran.py; D-47")],
        [("Q-POP-01", "Is HIV clustered in my region?", "In {group}, counties with similar {variable} sit near each "
          "other in {year} (Moran's I {I}, p {p}).", "POP-MI-01"),
         ("Q-POP-06", "Is a hot spot an outbreak?", "No. A hot spot is a county with a high rate among high-rate "
          "neighbours in one year. It does not tell you why, whether cases are rising, or whether it is a chance "
          "result among many tests.", "POP-MI-05"),
         ("Q-POP-07", "Why is a county grey or white on the cluster map?", "Grey: no significant cluster (p >= 0.05). "
          "White: no neighbour inside its region has a value that year. Light grey-brown: no value (suppressed, "
          "unpublished, or not assigned to a region).", "POP-MI-02, POP-MI-03"),
         ("Q-POP-08", "Why does the state show clustering but my regions do not?", "The regions group neighbouring "
          "counties, so much of the state's clustering can sit between them. It can also be that a region's test, "
          "with few counties, is too weak to detect clustering within it: no clear clustering is not evidence of "
          "none. Compare the two scopes.", "POP-MI-04")],
        "Published values only; W restricted to pairs inside a region (row-standardised there). Global I with 499 "
        "permutations (seed = year) and the normal z; LISA by conditional permutation (499 draws). Methods M4; D-47.",
        steps=["Run the index on the **STI Index** tab, then open **Population Dashboard** → **Moran's I**.",
               "Click **Import STI Index results**: the state and regions switch to the run's.",
               "Choose **Variable**; set **Moran's I across** to *Within each region (imported STI Index run)*.",
               "Choose **Neighbours** (and **k nearest** or **Band, km** if relevant) and a **Year for the cluster map**.",
               "Click **Compute Moran's I**; read the line chart, the table and the cluster map.",
               "Click **Download Moran's I (CSV)** to keep the numbers; each row carries the configuration."],
        can=["Say whether similar counties sit near each other, and where the local hot and cold spots are.",
             "Check whether the regions chosen for the STI Index are internally similar neighbours.",
             "Compare measures and years, and see how sensitive the result is to the neighbour definition."],
        cannot=["Say why a cluster exists, or that anything caused it.",
                "Call a single flagged county a finding: about 1 in 20 tested counties is flagged by chance.",
                "Compare Moran's I between groups of very different size without noting the number of counties."],
        report=f"HIV prevalence in California counties was spatially clustered in 2023 (global Moran's I = {mm['I']:.2f}, "
               f"permutation p = {mm['p']:.3f}; contiguity weights), but within the study regions only "
               f"{and_list(q['r_sig']) if q['r_sig'] else 'none'} showed clustering at p < 0.05, so the state-wide pattern largely reflects "
               "differences between regions.",
        check=[("The state-wide I is positive and significant; each region's is near 0. What does that suggest?",
                "That most of the clustering is between the regions (high-rate parts and low-rate parts), not among the "
                f"counties inside each region. Here {q['gy_sig']} of {q['gy']} region-years are significant."),
               ("A county is HH with p = 0.03. Is it an outbreak?", f"Not necessarily: about {q['expected']:.1f} of "
                f"{q['tested']} tested counties would reach p < 0.05 by chance; it is a lead, not a finding."),
               ("Why is the permutation p-value never 0?", "It is (draws as extreme + 1) / (499 + 1), so the smallest "
                "possible value is 1/500 = 0.002.")])

    # ----------------------------------------------------------------------------------------------------------------
    M.practice(
        "Pick a measure and a year, and the cell recomputes the LISA cluster map within the STI Index run's regions "
        "(the same function the app uses), draws it, and writes what it shows. Try *chlamydia* in 2015, *population* in 2023, "
        "or *hiv_diagnoses* in 2012. Notice how many counties are flagged against how many you would expect by chance.",
        '''# Practice: recompute the local Moran (LISA) clusters for any measure and year, within the run's regions
# R: spdep::localmoran_perm(log1p(rate), nb2listw(region_nb), nsim = 499) per region, then mapped
P9_VARIABLE = "hiv_prevalence"      # one of: hiv_diagnoses, hiv_prevalence, chlamydia, gonorrhea, syphilis, population
P9_YEAR = 2023                      # HIV 2008-2024; chlamydia, gonorrhea, syphilis 2000-2023; population 2000-2024

from stif import moran as p9_mo
from manual_pages.fig_population import global_i_year, hot_spot_sentence
assert P9_VARIABLE in p9_mo.VARIABLES, f"P9_VARIABLE must be one of {list(p9_mo.VARIABLES)}"
p9_groups = p9_mo.groups_from_run(run)
p9_lisa = p9_mo.lisa("CA", p9_groups, P9_VARIABLE, P9_YEAR)
p9_vlabel = p9_mo.variable_label(P9_VARIABLE)
p9_labels = {g: f"{cfg.region_label(g)} ({len(f)})" for g, f in p9_groups}
if p9_lisa.empty:
    print(f"No county has a value for {p9_vlabel} in {P9_YEAR}; try another year.")
else:
    p9_gi = global_i_year(p9_groups, P9_VARIABLE, P9_YEAR)
    print(hot_spot_sentence(p9_lisa, NAMES, p9_labels, p9_vlabel, P9_YEAR))
    print("Global Moran's I within each region, " + str(P9_YEAR) + ": "
          + "; ".join(f"{p9_labels[r.group]} I = {r.I:.2f} (p = {r.p_sim:.3f})" for r in p9_gi.itertuples()) + ".")
    p9_cat = p9_lisa.set_index("fips")["cluster"].reindex(data.map_fips("CA", "hiv_prevalence", 2023)).fillna("not in a region")
p9_fig = None if p9_lisa.empty else category_map(p9_cat, LISA_COLORS, LISA_LABEL)
p9_fig''')

    # ================================================================================================================
    M.sub("The EHE layers: what they are and what they are not", f"""
**Ending the HIV Epidemic in the U.S. (EHE)** is a federal initiative. **Phase I** named 48 counties, plus Washington DC and San
Juan, where more than half of new HIV diagnoses occurred, and 7 states with a substantial *rural burden* of diagnoses.
**PS21-2102** is the CDC funding announcement for community-based organizations (CBOs) working on EHE; its awardees are listed in the
*PS21-2102 CBOs* panel. The dashboard turns these into three layers on a county map:

- **EHE jurisdiction** marks the Phase I counties (California: {pp['n_ehe']}, holding {pp['share_ehe']:.0%} of the population);
- **EHE rural burden** marks every county of a rural-burden state (a *state*-level designation: California has {pp['rural']} such counties);
- **PS21-2102 CBOs** marks the counties where an awardee is located ({pp['n_cbo_counties']} in California).

**What the layers are for:** locating the counties the programme names, and seeing how they overlap. **What they cannot do:** the app does
not know how much money reached a county, when, or what any funding changed. A county being an EHE county or hosting a CBO is a *label*,
and the label was assigned *because* of high past burden, so comparing EHE with non-EHE counties after the fact mixes the programme with the
reason the county was chosen. The app describes association and change; it never estimates what EHE funding did.
""")
    M.panel(
        "EHE county typology",
        "a map of California's counties by EHE designation, rural burden and PS21-2102 CBO presence, as additive "
        "colour layers.",
        '''# Toggles at the tab's defaults: EHE jurisdiction on, PS21-2102 CBOs on, the other two off
# R: dplyr::case_when() on ehe / rural / cbo_count to form the layer, then ggplot2::geom_sf(aes(fill = layer))
e = data.ehe_counties()
e = e[e["state_abbr"] == "CA"].copy()
E, R, C, HP = 1, 0, 1, False
has_cbo = e["cbo_count"] > 0
member = (e["high_pop"].astype(bool) & HP) | ((e["ehe"] == 1) & bool(E)) | (has_cbo & bool(C))
e["category"] = [COMBOS[b][0] if ok else OTHER_LABEL
                 for b, ok in zip(zip(e["ehe"] * E, e["rural"] * R, has_cbo.astype(int) * C), member)]
category_map(e.set_index("GEOID")["category"], {lab: col for lab, col in COMBOS.values()} | {OTHER_LABEL: OTHER_COLOR})''',
        "Each switch adds a layer: high population, EHE jurisdiction and CBO presence make a county a member; rural "
        "burden only recolours (a state-level designation), so *+ EHE + Rural* is empty by construction. A county in "
        "no switched-on layer is *Other county* (pale grey). Hover for the county and its layer.",
        f"California's {pp['n_ehe']} EHE counties appear in light blue, and dark blue where they also host a CBO "
        f"({pp['cbo_counties']}). California is not a rural-burden state ({pp['rural']} rural counties). The "
        f"largest non-EHE county is {pp['largest_non_ehe']}; the state's EHE tier is *{pp['status']}*.",
        ["**High-population counties** → off; **EHE jurisdiction** → on; **EHE rural burden** → off; **PS21-2102 "
         "CBOs** → on."],
        [("POP-EHE-01", "ehe_counties.ehe == 1", "{county} is an EHE Phase I county.", "data/ehe; D-62"),
         ("POP-EHE-02", "ehe_counties.cbo_count > 0", "{county} hosts {cbo_count} PS21-2102 CBOs; this marks where "
          "awardees are, not how much funding reached the county or what it changed.", "data/ehe; D-62"),
         ("POP-EHE-03", "ehe_counties.rural == 1", "{county} is in a rural-burden state; this is a state-level "
          "designation, not a finding about the county.", "data/ehe; D-62")],
        [("Q-POP-02", "Did EHE funding lower HIV in these counties?", "The app cannot say. {county} is an EHE Phase I "
          "county. The index describes change relative to {base_year}. It does not measure the effect of funding or "
          "policy.", "POP-EHE-01, IDX-TRD-01"),
         ("Q-POP-09", "Are EHE counties doing better or worse than the others?", "The app can show their rates and "
          "indexes side by side, but EHE counties were chosen for a high past burden, so a difference is not the effect of "
          "EHE. It cannot be read as one.", "POP-EHE-01")],
        "Additive colour layers; source: the PS21-2102 workbook extracts in `data/ehe/` (public, D-62).",
        steps=["Open **EHE county typology**.", "Switch **High-population counties**, **EHE jurisdiction**, **EHE rural "
               "burden** and **PS21-2102 CBOs** on or off.", "Read the legend and the note under the map."],
        can=["Locate EHE Phase I counties and CBO-hosting counties and see how they overlap.",
             "See which large counties are not EHE (e.g. the largest non-EHE county)."],
        cannot=["Say how much funding a county received or what it changed.",
                "Treat EHE membership as a comparison group: it was chosen for past burden.",
                "Read the rural layer as a county fact: it is the state's designation."],
        report=f"California has {pp['n_ehe']} EHE Phase I counties ({pp['ehe_names']}), which held {pp['share_ehe']:.0%} of the state's "
               f"population; PS21-2102 CBOs are located in {pp['n_cbo_counties']} counties.",
        check=[("A county has a CBO. Does it follow that it received funding that lowered HIV?", "No: the layer marks where "
                "an awardee is located, not the money or any change."),
               ("Why is *+ EHE + Rural* empty for California?", f"Rural burden is a state designation and California has "
                f"{pp['rural']} rural-burden counties; the combination cannot occur here.")])

    # ----------------------------------------------------------------------------------------------------------------
    M.panel(
        "PS21-2102 CBOs",
        "the PS21-2102 community-based organizations in the state (or all states).",
        '''# R: dplyr::filter(cbos, state_abbr == "CA") |> dplyr::arrange(state, cbo_name)
cb = data.ehe_cbos()
cb = cb[cb["state_abbr"] == "CA"].sort_values(["state", "cbo_name"])
cb[["cbo_name", "county", "state", "jurisdiction", "population_2020"]].rename(columns={
    "cbo_name": "CBO", "county": "County", "state": "State", "jurisdiction": "EHE jurisdiction type",
    "population_2020": "County population (2020)"})''',
        "One row per awardee, with its county and the county's 2020 population.",
        f"{pp['n_cbo']} CBOs in {pp['n_cbo_counties']} counties: {pp['cbo_counties']}. It is a directory, not a result.",
        ["**All states** → off."],
        [("POP-CBO-01", "ehe_cbos rows for a county", "{n} PS21-2102 awardees are listed in {county}.", "data/ehe; D-62")],
        [("Q-POP-10", "Does this list show where EHE money was spent?", "No. It lists awardees by the county of their "
          "listing in the workbook; it has no amounts, dates or service areas.", "POP-CBO-01, POP-EHE-02")],
        "Source: PS21-2102 workbook (`data/ehe/ehe_cbos.parquet`).",
        steps=["Open **PS21-2102 CBOs**.", "Turn **All states** on to see every state's CBOs."],
        can=["Look up which organizations are listed and in which county.", "See the 2020 population of the county each sits in."],
        cannot=["Learn the funding amount, activities or the area an organization serves.",
                "Assume an organization serves only its listed county."],
        report=f"The PS21-2102 workbook lists {pp['n_cbo']} California CBOs in {pp['n_cbo_counties']} counties.",
        check=[("How many California counties host a listed CBO?", f"{pp['n_cbo_counties']}: {pp['cbo_counties']}.")])

    # ----------------------------------------------------------------------------------------------------------------
    M.panel(
        "County table",
        "one row per county with the latest population from each source and the EHE flags; **Download CSV**.",
        '''# R: tidyr::pivot_wider(latest, names_from = source, values_from = population) |> dplyr::left_join(ehe)
p = data.population()
p = p[p["state"] == "CA"]
latest = p.sort_values("year").groupby(["fips", "source"]).tail(1)
w = latest.pivot_table(index="fips", columns="source", values="population")
w.columns = [f"{c} ({int(latest[latest['source'] == c]['year'].max())})" for c in w.columns]
e = data.ehe_counties().set_index("GEOID")[["ehe", "rural", "cbo_count", "high_pop"]]
out = w.join(e, how="left").reset_index().rename(columns={"index": "fips"})
out.insert(1, "county", out["fips"].map(NAMES))
out.head(10)''',
        "Columns are sources with their latest year; ehe, rural, high_pop are 0/1 flags; cbo_count counts CBOs.",
        f"The first ten of California's {F['n_counties']} counties are shown; the app shows all and downloads them as CSV. Read across a row to "
        "see how far the sources differ for that county.",
        ["**Download CSV** → the whole table."],
        [("POP-TAB-01", "any source column differs from atlas_total by more than the gap you accept", "{county}: the "
          "latest {source} value is {x} against {y} for the AtlasPlus total.", "data/population")],
        [],
        "`docs/DATA_DICTIONARY.md`.",
        steps=["Open **County table**.", "Click **Download CSV** to keep the table."],
        can=["Look up a county's population under each source and its EHE flags in one place."],
        cannot=["Compare years: each column is that source's latest year, and they differ."],
        report="County populations were taken from the AtlasPlus-implied total (the rates' own denominator) and checked "
               "against the ACS 5-year estimate.",
        check=[("Why do the columns have different years in brackets?", "Each source's latest year differs; the Census has only 2020, "
                "and the others reach later years.")])
