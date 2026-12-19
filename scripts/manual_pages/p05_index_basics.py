"""
scripts/manual_pages/p05_index_basics.py -- manual page 5, "STI Index I: regions, the index and its trends": what an
index is (a worked example, an explorer and a practice cell), then the app's Regions, 2024 STI forecast, Trends and
Levels & map panels with their interpretation rules and questions.

# R: a section of the Rmd that reads the cached run and calls ggplot2 / plotly for each panel
"""
from __future__ import annotations

from stif.config import DEFAULT_BASE_YEAR

from .common import K_SMALL, and_list

# The rationale of the app's "How should regions be chosen?" help (stif/tabs/index_tab.py SUGGEST_HELP), for the manual. The
# numbers are those of scripts/sim_region_selection.py (500 data sets per state, seed in the script; Methods M12).
CHOOSING = """The tab compares up to four regions, so its results depend on how the regions are drawn.

**Describing and testing are different goals.** Grouping counties by HIV rate is a reasonable way to describe where HIV is
concentrated. If the same regions are then used to estimate how HIV varies with STI rates, the HIV data have both drawn the
regions and supplied the result. Each region holds counties with similar HIV rates, so little HIV variation is left for the
STI rates to explain, and the slope is pulled toward zero. This is called **selecting on the outcome**.

**How large is the problem?** The app's own simulation drew 500 data sets on each of two county maps, Georgia and
Wisconsin, with a true slope of 0.50:

| Regions drawn on | Year-effects slope (GA, WI) | 95% intervals containing 0.50 | Two-way slope |
|---|---|---|---|
| HIV rates | 0.34, 0.34 | 76%, 82% | 0.50, 0.50 |
| HIV rates of earlier years | 0.37, 0.38 | 84%, 89% | 0.49, 0.50 |
| STI rates | 0.52, 0.49 | 94%, 96% | 0.50, 0.49 |
| Fixed geography | 0.50, 0.51 | 93%, 95% | 0.50, 0.50 |

A correct 95% interval contains the true slope 95% of the time. Earlier years of HIV data help little, because county rates
change slowly. Adding county effects (the *two-way* results) removes the bias, because each county is then compared with
itself over time.

**So the app offers three sources of regions.**

1. **Paint my own**: regions defined by your research question, such as service planning areas. Best for inference, if
   chosen before looking at the results.
2. **Suggested from STI rates** (selected by default): the STI rate is the explanatory variable, so this does not select on
   the outcome. The slope is right on average but less precise (see below). Still exploratory.
3. **Suggested from HIV rates**: useful for description. The app, the PDF and every export then carry a warning beside each
   year-effects slope, and the two-way results come first.

**Why are STI-drawn regions less precise?** The slope is learned from differences in STI rates between counties in the same
region. Grouping counties with similar STI rates removes much of that difference, so less is left to learn from. In the
simulation the standard errors were 1.8 times (Georgia) and 1.6 times (Wisconsin) those of geographic regions, and the true
slope was detected in fewer data sets: 68% against 88% in Georgia, and 57% against 68% in Wisconsin. *A non-significant result
from STI-drawn regions may mean too little variation within regions, not that there is no link.*

**How a suggestion is made.** Each county gets one level: its average log rate over the **selection window**, relative to the
state average of each year. Neighbouring counties (or groups) with the most similar levels are joined, one pair at a time
(Ward's method), until every region has the minimum number of counties (5 unless you change it) and at most four are left. A
suppressed HIV count (1 to 4 cases) is counted as 2.5 cases, never as zero. Islands and cut-off counties are linked to the
nearest county, and the app names the link. Neighbours are counties that share a boundary in the Census file; some of those
boundaries run through water, so a region can cross a bay or a lake, as in Maryland across Chesapeake Bay. The selection window is separate from the **index base year**.

**When there is no suggestion.** Connecticut, Delaware, the District of Columbia, Hawaii and Rhode Island have too few counties
for two regions of five. In some other states joining leaves only one region; the app then tries a minimum of 3 counties and
says so. For chlamydia this happens in Arizona, Maryland, Massachusetts and Wyoming. It is done only at the default minimum of
5: a minimum you choose is used as given. In New Hampshire, 3 also leaves one region for chlamydia, so there is no suggestion:
paint the regions, or run the state as one region (choose R1, then press **Clear** and **Fill unassigned**). The app does not
go below 3, because a region with fewer than three counties gets no interval.

The warnings stay if you repaint some counties (the record then says the regions were modified by hand). They go away when
you clear the map or load another starting set. Formulas: Methods M12 (`docs/METHODS.md`)."""

GLOSSARY = [
    ("Selection window", "The years whose rates are used to suggest regions. Not the index base year, which sets the scale "
     "of the index."),
    ("Selecting on the outcome", "Using the variable you want to explain (here HIV) to choose the groups you then analyse. It "
     "pulls slopes toward zero."),
    ("Own-region base", "An index whose divisor is the average county rate of the county's own region in the base "
     "year, so 1 means 'the region's average in the base year'. Colours compare counties inside one region only."),
    ("Statewide base", "An index whose divisor is the average of all the state's county rates in the base year, so "
     "the same value means the same rate in every region."),
    ("Base year", "The year whose regional average rate is set to 1; every index is a multiple of that average. "
     "2010 in this manual's example (the preset's choice); the app's default is 2019."),
    ("Index", "A county's rate in a year divided by its region's base-year average rate. The region's average index "
     "is exactly 1 in the base year; individual counties are not."),
    ("Regional index", "The average of a region's county indexes in a year (the lines on the Trends panel)."),
    ("Log scale", "An axis where equal distances mean equal ratios: from 1 to 2 is the same distance as 2 to 4 or "
     "from 0.5 to 1. The index lines are drawn on it so a doubling and a halving look alike."),
    ("Low-base effect", "A region whose base-year average rate is very small gives very large indexes later, because "
     "the divisor is small. A large index then says the rate is many times a tiny starting value, not that it is high."),
    ("Back-test", "Forecasting each past year with only earlier years of data and comparing the forecast with what was "
     "published; used to choose the 2024 STI forecast model."),
    ("RMSE", "Root mean squared error: the typical size of a forecast miss, on the log(1 + rate) scale in the app. "
     "Lower is better."),
]


def facts(F, c) -> dict:
    """Numbers this page quotes, from the cached run: the Los Angeles worked example, the base-year means and the
    syphilis extreme.
    # R: a named list of numbers computed from the county index table"""
    from stif.config import LABEL
    from .fig_index_basics import hand_index
    res, cfg = c["run"]["res"], c["run"]["cfg"]
    ci, ri = res["county_index"], res["region_index"]
    by = cfg.base_year
    P = {"by": by, "mono_region": dict(cfg.assignment).get("06051")}
    for y in (by, 2023):
        P[f"la{y}"] = hand_index(ci, "06037", "hiv_prevalence", y, by)
    s = ri[(ri["year"] == 2023) & (ri["disease"] == "syphilis")].sort_values("w_bar").iloc[-1]
    reg = s["region"]
    g = ci[(ci["region"] == reg) & (ci["disease"] == "syphilis")]
    gb, g23 = g[g["year"] == by], g[g["year"] == 2023]
    top = g23.sort_values("w").iloc[-1]
    P["syph"] = {"region": cfg.region_label(reg), "w": float(s["w_bar"]), "base": float(s["base"]),
                 "mean23": float(g23["rate"].mean()), "n": len(gb), "zero_base": int((gb["rate"] == 0).sum()),
                 "top_county": top["county"], "top_w": float(top["w"]), "top_rate": float(top["rate"]),
                 "others": float(s["w_bar"])}
    P["highest_other"] = ri[(ri["year"] == 2023) & (ri["disease"] != "syphilis")]["w_bar"].max()
    P["lbl"] = LABEL
    return P


def build(M, F, c):
    P = facts(F, c)
    by = P["by"]
    H = F["h_ix"]
    la0, la1, sy = P["la" + str(by)], P["la2023"], P["syph"]
    t = F["trend"]
    lo_hi = lambda x: f"{x[0]:.2f} to {x[1]:.2f}"                                    # noqa: E731
    reg_rows = ", ".join(F["regions"].split(", "))

    M.page(5, "STI Index I: regions, the index and its trends",
           f"The STI Index tab divides a state into up to four regions you paint on a map and turns every county's "
           f"rate into an **index**: the rate divided by the average rate of the county's region in one chosen "
           f"**base year**. The region's average index is then exactly 1 in the base year and every later value reads "
           f"as 'times the base-year average'. The tab follows each region's average index over time and then asks, "
           f"region by region, whether counties with higher STI indexes also had higher HIV indexes in the same year "
           f"(pages 6 and 7).\n\n"
           f"**The California example ({H})** is the California preset: the four regions ({F['regions']}), "
           f"**base year {by}**, unweighted, suppressed HIV counts multiply imputed ({F['M']} imputations of "
           f"{F['n_imputed']} suppressed county-years), CR2 inference, and 2024 STI values forecast region by region. "
           f"Page 4 lists every click that sets it up in the app. The app starts at base year "
           f"{DEFAULT_BASE_YEAR}; its *Preset regions* button sets the preset regions and base years. Every index on this page is relative to {by}.",
           source=f"Configuration {H}.")

    # ---- concept ---------------------------------------------------------------------------------------------------
    M.sub("What an index is",
          f"An index turns a rate into a ratio so that counties of very different size and very different disease "
          f"burden can be followed on one scale.\n\n"
          f"**In words.** For a measure (say HIV prevalence) and a county, divide the county's rate in a year by the "
          f"plain average of the rates of all counties in its region in the base year ({by}). That average is the "
          f"region's **base**.\n\n"
          f"**In symbols.** For county *i* in region *R*, measure *j*, year *t* and base year *b*:\n\n"
          f"index *w* = *y*(i, t) / *ȳ*(R, b), where *ȳ*(R, b) is the average of *y*(i, b) over the counties *i* of "
          f"region *R*.\n\n"
          f"The **regional index** (the lines on the Trends panel) is the average of the county indexes in region R in "
          f"year t. In the base year it is exactly 1, because the average of rate / average-rate is 1. The "
          f"**statewide-base** index divides by the average over all the state's counties instead: "
          f"*s*(i, t) = *y*(i, t) / *ȳ*(state, b). (Methods M5, `docs/METHODS.md`.)")
    M.callout(f"Base year: {by}",
              f"In this manual every index is relative to {by}. A value of 1 does not mean 'average county' and it "
              f"does not mean 'no change'. It means: *the region's average county rate in {by}*. A county with index 2 "
              f"has a rate twice that average; a regional index of 1.4 in 2023 means the average county's rate is 40% "
              f"above the region's {by} average. Choosing a different base year changes the scale, not the rates "
              f"(see the figure below).")
    M.md(f"""**A worked example: Los Angeles County, HIV prevalence.** Los Angeles County (FIPS 06037) is in region
{la0['region']}. Its HIV prevalence rate was {la0['rate']:,.1f} per 100,000 in {by} and {la1['rate']:,.1f} in 2023. The
{by} base of region {la0['region']} is the average of its {la0['n_base']} county rates in {by}: {la0['base']:,.1f} per
100,000. So:

- own-region index in {by} = {la0['rate']:,.1f} / {la0['base']:,.1f} = **{la0['w']:.2f}**;
- own-region index in 2023 = {la1['rate']:,.1f} / {la0['base']:,.1f} = **{la1['w']:.2f}**;
- statewide index in {by} = {la0['rate']:,.1f} / {la0['base_state']:,.1f} (the average of all {la0['n_state']} counties'
  {by} rates) = **{la0['w_state']:.2f}**; in 2023 it is **{la1['w_state']:.2f}**.

Why is Los Angeles's index about {la0['w']:.0f} even in {by}, the base year? Because the **1 belongs to the region's
average, not to each county**. Los Angeles's rate was far above the average of its region's counties in {by}, so
its index is already well above 1 in the base year, so the other counties' indexes average below 1 (some of them
can still be above 1).
From {by} to 2023 its index rose by a factor of {la1['w'] / la0['w']:.2f} ({la1['w']:.2f} / {la0['w']:.2f}), which is
how much its rate rose.""")
    M.code(f'''# The index explorer: pick a region and measure; bars are each county's {by} rate, the black line is the region's
# {by} mean (= 1 in the index). Hover a bar for the county's rate and its index.
# R: ggplot(d, aes(reorder(county, rate), rate)) + geom_col() + geom_hline(yintercept = base); plotly::ggplotly()
from manual_pages.fig_index_basics import index_explorer
index_explorer(res, NAMES)''')
    M.md(f"**How to use the explorer.** Open the dropdown above the figure and pick a region and measure. A bar above "
         f"the black line is a county whose {by} rate was above its region's average (index above 1); a bar below it is "
         f"below average. Where one tall bar sits far above the rest, it pulls the region's mean up: then most counties "
         f"have indexes below 1 and the tall one has an index well above 1, as with Los Angeles in region "
         f"{la0['region']}.")
    M.practice("Edit the three settings (a county name as in the Data tab, a measure key, a year 2008-2024) and run the "
               "cell. It repeats by hand what the app does and prints the app's own numbers next to it; they should agree.",
               '''# Practice: compute one county's index by hand and compare it with the app's w and w_state
# R: base <- mean(ci$rate[ci$region == r & ci$year == b & ci$disease == m]); rate / base
P5_COUNTY = "Los Angeles County"
P5_MEASURE = "hiv_prevalence"      # hiv_diagnoses, hiv_prevalence, chlamydia, gonorrhea or syphilis
P5_YEAR = 2023
from manual_pages.fig_index_basics import hand_index
p5_fips = {v: k for k, v in NAMES.items()}[P5_COUNTY]
p5 = hand_index(res["county_index"], p5_fips, P5_MEASURE, P5_YEAR, cfg.base_year)
if not p5:
    print(f"{P5_COUNTY} has no index for {P5_MEASURE} in {P5_YEAR} (no rate, or its region's base is 0).")
else:
    bb = cfg.base_year
    print(f"{P5_COUNTY} is in region {p5['region']}. Its {LABEL[P5_MEASURE]} rate in {P5_YEAR} was {p5['rate']:,.1f} per 100,000"
          + (" (a forecast)." if p5["is_estimate"] else "."))
    print(f"Region {p5['region']}'s {bb} average ({p5['n_base']} counties): {p5['base']:,.1f}; the state's: {p5['base_state']:,.1f}.")
    print(f"By hand:  own-region {p5['by_hand']:.3f}   statewide {p5['by_hand_state']:.3f}")
    print(f"The app:  own-region {p5['w']:.3f}   statewide {p5['w_state']:.3f}")
    print(f"So {P5_COUNTY}'s rate in {P5_YEAR} was {p5['w']:.2f} times its region's {bb} average, and {p5['w_state']:.2f} "
          f"times the state's {bb} average.")''')

    # ---- Regions ---------------------------------------------------------------------------------------------------
    M.sub("Choosing regions: describing is not testing", CHOOSING)
    M.panel(
        "Regions",
        "the state map with each county in its region's colour, and a table of counties, latest population and EHE "
        "counties per region. Mono County is outlined.",
        ["region_map(cfg, highlight=['06051'])",
         '''# The table under the map (index_tab.region_info)
# R: dplyr::count(assignments, region)
p = data.population()
p = p[(p["state"] == "CA") & (p["source"] == "atlas_total")]
p = p[p["year"] == p["year"].max()].set_index("fips")["population"]
ehe = set(data.ehe_fips("CA"))
pd.DataFrame([{"Region": cfg.region_label(r), "Counties": len(f), "Population (latest)": f"{p.reindex(f).sum():,.0f}",
               "EHE counties": sum(x in ehe for x in f)} for r, f in cfg.regions.items()])'''],
        "Each colour is a region; grey counties are not assigned and are left out of every regional number. Click a "
        "county in the app to move it to the region chosen above the map. The outline marks Mono County, the one "
        "county the preset places differently from the data release's default regions (R4, not R3).",
        f"California starts from the preset regions: {reg_rows}. " + (f"All {F['n_counties']} counties are assigned. "
        if F['n_assigned'] == F['n_counties'] else f"{F['n_assigned']} of the state's {F['n_counties']} counties are "
        "assigned. ") + f"The smallest region, {F['smallest'][0]}, has {F['smallest'][1]} "
        "counties" + (f", fewer than the manual's small-region line (k = {F['k']}), so rule IDX-RGN-03 applies."
                      if F["smallest"][1] < F["k"] else
                      f": not below the manual's small-region line (k = {F['k']}), but its intervals rest on few "
                      "counties and can move a lot when one is added or removed."),
        ["**Click on the map assigns counties to** → R1 → the region a clicked county joins (or *Unassign*).",
         "**R1 … R4** name boxes → the preset names for California → labels only.",
         "**4 clusters**, **Quadrants**, **Fill unassigned**, **Clear**, and **Preset regions** → redraw the "
         "regions (D-14).",
         "**Source of regions** → *Suggested from STI rates* → previews a suggestion (chlamydia, gonorrhea or syphilis) "
         "on its own map; nothing changes until **Use these regions** is pressed, which replaces the current regions "
         "(D-86).",
         "**Compute index** → runs everything on this tab (2024 STI forecasts first, D-45)."],
        [("IDX-RGN-01", "region_info: Counties == 1", "{region} has a single county: no between-county variation, "
          "no year fixed effects and no clustered interval for it.", "stif/tabs/index_tab.py region_info; D-31"),
         ("IDX-RGN-02", "results.counties in {2} (sti_index.regressions; CR2/WCB return blanks below 3 clusters)",
          "{region} has only {counties} counties: its slopes are shown without an interval, because cluster-robust "
          "inference needs at least three counties.", "stif/inference.py; D-31"),
         ("IDX-RGN-03", f"3 <= len(cfg.regions[region]) < {K_SMALL} (k = {K_SMALL})", "{region} has only {counties} "
          "counties, so its intervals rest on very few clusters and can change a lot if one county is added or "
          "removed.", "IndexConfig.regions; D-31; Methods M8; k from Seth (D-69)"),
         ("IDX-RGN-04", "**needs new field**: cfg.assignment differs from the preset regions "
          "(California only; index_tab.starting_assignment: default_regions.json with PRESET_REGION_CHANGES)", "These regions differ from the pre-specified regions for "
          "{state}; treat the results as exploratory, because with many ways to draw regions some patterns appear "
          "by chance.", "data.default_regions; D-14"),
         ("IDX-RGN-05", "cfg.region_source is not None (region_suggest.exploratory_note)", "These regions were suggested "
          "by an algorithm from {metric}, {years}. They describe where rates are similar and are not evidence that the "
          "regions differ.", "stif/region_suggest.py; D-86; Methods M12"),
         ("IDX-RGN-07", "cfg.region_source.lowered (region_suggest.lowered_note)", "No split with at least 5 counties per "
          "region was found for {state}, so the minimum was lowered to 3. Intervals for a region this small rest on very "
          "few counties and can change a lot if one is added or removed.", "stif/region_suggest.py; D-86; Methods M12"),
         ("IDX-RGN-06", "region_suggest.drawn_on_hiv(cfg)", "The regions were drawn using HIV rates, the outcome in the "
          "regressions. Read the two-way fixed effects slopes; the year-effects slopes are likely biased toward zero.",
          "stif/region_suggest.py hiv_note; D-86; Methods M12")],
        [("Q-IDX-01", "Why does my region have no confidence interval?", "{region} has only {counties} counties: "
          "its slopes are shown without an interval, because cluster-robust inference needs at least three counties.",
          "IDX-RGN-01, IDX-RGN-02"),
         ("Q-IDX-02", "Can I trust results for a small region?", "{region} has only {counties} counties, so its "
          "intervals rest on very few clusters and can change a lot if one county is added or removed.",
          "IDX-RGN-03"),
         ("Q-IDX-66", "Why does an older run put Mono County in R3?",
          "The data release's default regions (reference/default_regions.json) place Mono County in R3; the preset "
          "moves it to R4 (D-71). App versions before D-71 used the file as it is. The *Preset regions* "
          "button now gives R4; a restored older run keeps the regions it was computed with.",
          "IDX-RGN-04")],
        "Regions are fixed groupings of counties; every regional statistic uses the assigned counties only. "
        "Methods M5 (`docs/METHODS.md`).",
        steps=["Open the **STI Index** tab and choose California in the **State** box.",
               "Press **Preset regions** to load the preset regions (Mono County in R4) and their base years "
               f"(index {by}, population aged 13+ for {by}).",
               f"Check the header line under the map: it should read '{F['n_assigned']} of {F['n_counties']} counties assigned'.",
               f"Check that **Index base year** reads {by}, then press **Compute index**."],
        can=["See exactly which counties each regional number averages.",
             "Check that a small region rests on few counties before reading its intervals."],
        cannot=["Say anything about disease from the colours: they only show group membership.",
                "Treat the regions as natural units. They are drawn by hand (here, the preset's), and a different "
                "drawing can change every regional result."],
        report=f"Counties were grouped into four regions ({F['regions']}); " + (f"all {F['n_counties']} California "
               "counties were assigned" if F['n_assigned'] == F['n_counties'] else f"{F['n_assigned']} of California's "
               f"{F['n_counties']} counties were assigned") + ", with Mono County placed in R4.",
        check=[("Mono County: R3 or R4 in the manual's run, and why?",
                f"{P['mono_region']}, as the app's *Preset regions* button sets it (the data release's default "
                "regions have R3). Moving one county changes the region's base and every index in it."),
               ("Why should a region of 3 counties worry you?",
                "Its interval rests on three clusters and can change a lot if one county is added or removed (rule "
                "IDX-RGN-03).")])

    # ---- 2024 forecasts --------------------------------------------------------------------------------------------
    M.panel(
        "2024 STI forecast models that won, by region",
        "a grid above the tabs naming, for each region and STI, the model that gave the 2024 STI values (STI data end "
        "in 2023), and a table of each model's back-test error.",
        ["sf.winners_grid(res)",
         '''# Trends tab, table under the chart: back-test RMSE of each model, the winner's coverage, the 2024 index and band
# R: winners |> dplyr::select(region, sti, starts_with("rmse"), coverage)
sf.table_num(res).display()'''],
        "STI data end in 2023, so every 2024 STI value in the app is a **forecast**, not a published rate. The app "
        "makes the forecast region by region with three models (Ridge, LASSO, elastic net; page 8 explains them). To "
        "choose, it runs a **back-test**: it pretends each past year is the future, forecasts it using only earlier "
        "years, and compares the forecast with the published value. The **RMSE** (root mean squared error) is the "
        "typical size of the miss, measured on the log(1 + rate) scale; lower is better. The **naive forecast** "
        "simply repeats the last published value (2023 for 2024). It is a benchmark, not a candidate: the winner is "
        "the one of the three models with the lowest back-test RMSE (a model within 2% of the lowest that uses fewer "
        "inputs wins a tie), even where it does not beat the naive forecast, and it gives the 2024 values (D-24, "
        "D-45). The RMSE that picked the winner is also the one reported, so the winner's RMSE is a little "
        "optimistic. Those values then enter the "
        "regressions as the 2024 year, with the other years' published rates (D-45).",
        f"Of the {F['n_winners']} region-STI designs, the back-test picked {F['model_counts']}. "
        + (f"The winner does not beat the naive last-value forecast in {and_list(F['naive_wins'])}: there, the "
           "2024 value is no better than repeating 2023." if F["naive_wins"] else
           "Every winner beats the naive last-value forecast."),
        ["**Include forecast 2024 STI values** → on → off drops 2024 from the regressions (sample 2008-2023).",
         "**2024 STI forecast** → *Ridge, LASSO or elastic net, chosen per region by back-test* → or *Pooled OLS on "
         "the prior year* (D-25, D-45)."],
        [("IDX-WIN-01", "sti_forecast winners: rmse <model> >= rmse Naive (last value)", "In {region}, the {model} "
          "forecast of 2024 {sti} did not beat repeating the 2023 value in the back-test.",
          "stif/sti_forecast.py ml_forecasts; D-45"),
         ("IDX-WIN-02", "sti_forecast winners: fallback != ''", "In {region}, {sti} had too few counties or years to "
          "back-test, so its 2024 values come from the pooled OLS ({fallback}).", "stif/sti_forecast.py; D-45"),
         ("IDX-WIN-03", "always (2024 is beyond the data)", "2024 STI values are forecasts: STI data end in 2023. "
          "Results with 2024 differ from results through 2023 only because of these forecasts.",
          "D-45; Methods M5")],
        [("Q-IDX-03", "Are the 2024 STI numbers real data?", "No. STI data end in 2023; the 2024 values are forecasts. "
          "In {region}, the {model} forecast of 2024 {sti} did not beat repeating the 2023 value in the back-test.",
          "IDX-WIN-01"),
         ("Q-IDX-16", "What does RMSE mean here?", "It is the typical size of the forecast's miss in past years, on "
          "the log(1 + rate) scale. Lower is better; the winner has the lowest RMSE among the models.",
          "IDX-WIN-01")],
        "Forecasts use no HIV data (D-45): a 2024 STI value is built from earlier STI rates only. Those rates are "
        "themselves correlated with HIV, so the forecast is not independent of HIV, but no HIV value enters it. Every "
        "2024-inclusive slope, interval and p-value treats the forecast values as if they were data: the regressions' "
        "standard errors ignore forecast error. Each run also fits 2008-2023 (published STI values only); page 6 "
        "reports both. Methods M5, *2024 STI values*.",
        steps=["Leave **Include forecast 2024 STI values** on and **2024 STI forecast** at *Ridge, LASSO or elastic net, "
               "chosen per region by back-test*.", "Press **Compute index**; the grid above the tabs lists the winners.",
               "Open **Trends** and read the table under the chart for each model's RMSE."],
        can=["See which model was chosen for each region and STI, and whether it beat repeating 2023.",
             "Tell which 2024 points rest on a weak forecast."],
        cannot=["Treat 2024 STI values as observed.", "Learn anything about 2024 HIV from them (they carry no HIV term)."],
        report="STI rates for 2024 were forecast region by region with the model that had the lowest rolling-origin "
               "back-test RMSE (Ridge, LASSO or elastic net) and are shown as hollow points with 95% bands.",
        check=[("Why is a forecast with a lower RMSE than the naive forecast useful?",
                "It means that in past years it missed by less than simply repeating the last value."),
               ("Why are 2024 STI values forecasts?", "STI data end in 2023; the forecast is the only way to have 2024.")])

    # ---- Trends ----------------------------------------------------------------------------------------------------
    M.panel(
        "Trends",
        f"each region's index over time for the five measures (log scale), relative to {by}, with the 2024 STI "
        f"forecasts and their 95% bands; Table 1 below gives the {by} base rates.",
        [f'''# Trends: the app's figure with a solid line at the base year ({by}), where every regional line is 1
# R: p + geom_vline(xintercept = base_year) + scale_y_log10()
from manual_pages.fig_index_basics import trends_with_base
trends_with_base(res, figures.trends_fig, sf.bands(res))''',
         '''# Table 1: base-year rates per 100,000 (si.table1)
# R: dplyr::filter(ri, year == base_year) |> dplyr::distinct(region, disease, base)
print(f"Table 1. Regional base: mean county rate per 100,000 in the base year, {cfg.base_year} (= 1 in the index)")
si.table1(res)'''],
        f"Every line is exactly 1 in the base year ({by}, the solid vertical line): it is the region's average county "
        f"rate in {by}. A value of 1.4 means the region's average county rate is 40% above its {by} average; 0.5 means "
        "half of it. **Log scale:** the vertical axis is logarithmic, so equal distances mean equal ratios: from 1 to 2 "
        "is as far as from 2 to 4 or from 0.5 to 1. A doubling and a halving look alike, and a line that is straight "
        "has a constant percentage growth. **Grey band, 2020:** marks 2020, the COVID-19 year, when HIV and STI testing and reporting were "
        "disrupted everywhere (docs/METHODS.md; the PDF figure's caption says the same), so 2020 values can be "
        "unusual. **Line styles:** solid lines join reported years; dashed segments bridge years with no reported "
        "value (D-34, D-42); dotted segments lead to the **hollow 2024 points**, which are forecasts with a 95% band, "
        "not data. Hover a point for the index and how many of the region's counties it averages.",
        f"In 2023, relative to {by}: HIV diagnoses {lo_hi(t['hiv_diagnoses'])} across the four regions, HIV "
        f"prevalence {lo_hi(t['hiv_prevalence'])}, chlamydia {lo_hi(t['chlamydia'])}, gonorrhea "
        f"{lo_hi(t['gonorrhea'])}, P&S syphilis {lo_hi(t['syphilis'])}. "
        + ("With the default imputation every county has an HIV value in every year. " if F["full_coverage"] else "")
        + f"Under *Exclude*, {F['comp']['region']}'s HIV-diagnoses index would rest on "
        f"{F['comp']['pub_2023']} counties in 2023 against {F['comp']['pub_base']} in {by}, so part of its "
        "movement would come from which counties are counted.",
        [f"**Index base year** → {by} → the year every index equals 1 (2008-2023).",
         "**Population-weight the regions** → off → on weights counties by a fixed population (D-13).",
         "**Population source**, **Population base year** → AtlasPlus-implied total, the base year → the weights."],
        [("IDX-TRD-01", "always", "The index describes change relative to {base_year}. It does not measure the effect "
          "of funding or policy.", "Methods M5, M8"),
         ("IDX-TRD-02", "region_index: n_obs + n_imputed in year t != in base_year (same region and measure)",
          "In {region}, {measure} has a value for {n_t} counties in {year} against {n_base} in {base_year}; part of "
          "the change in the index may come from which counties are counted, not only from rates (equal counts can "
          "also hide different counties). Compare the counties present in both years before attributing a change "
          "to either.",
          "stif/sti_index.py region_index; D-03"),
         ("IDX-TRD-03", "**needs new field**: the set of counties with a value differs between base_year and t "
          "(region_index keeps only the count)", "In {region}, {measure} counts different counties in {year} than in "
          "{base_year} ({counties_in}, {counties_out}).", "D-03"),
         ("IDX-TRD-04", "region_index.is_estimate", "The 2024 {sti} point is a forecast, not data; its band is the "
          "forecast model's 95% interval.", "stif/sti_forecast.py bands; D-45"),
         ("IDX-TRD-05", "zero_base_note != '' (base <= 0)", "{measure} has no index in {region}: every county with a "
          "published {base_year} rate had 0.", "sti_index.zero_base_note; D-30"),
         ("IDX-TRD-06", "always (cfg.base_year)", "Every index on this tab is relative to {base_year}: the region's "
          "average county rate in {base_year} = 1.", "Methods M5; sti_index.county_index"),
         ("IDX-TRD-07", "region_index.w_bar >= 10 (threshold proposed here, not in the app), or base < 1 per 100,000",
          "In {region}, {measure}'s index in {year} is {w_bar}, but its {base_year} base is only {base} per 100,000: "
          "a very small base makes any index large (low-base effect). Read the rates, not only the ratio.",
          "Methods M5; threshold proposed in the manual (D-69)"),
         ("IDX-TRD-08", "county_index in the base year: w != 1 for a county", "{county}'s index is {w} in {base_year}: "
          "only the region's average is 1 in the base year, not each county.", "Methods M5")],
        [("Q-IDX-04", "What does an index of 1.4 mean?", "The region's average county rate is 40% above its "
          "{base_year} average. The index describes change relative to {base_year}. It does not measure the effect of "
          "funding or policy.", "IDX-TRD-01, IDX-TRD-06"),
         ("Q-IDX-05", "Why did the index jump in one year?", "In {region}, {measure} has a value for {n_t} counties in "
          "{year} against {n_base} in {base_year}; part of the change in the index may come from which counties are "
          "counted, not only from rates. Compare the counties present in both years before attributing the jump.", "IDX-TRD-02"),
         ("Q-IDX-17", "If the base year is 1, why is Los Angeles's index about 3 in 2010?", "Only the region's "
          "average county is 1 in {base_year}. A county far above its region's average has an index well above 1 "
          "even in the base year.", "IDX-TRD-08"),
         ("Q-IDX-18", "Why is the syphilis index so large in one region?", "Its {base_year} base is very small, so any "
          "index is large (low-base effect). Read the rates, not only the ratio.", "IDX-TRD-07"),
         ("Q-IDX-19", "What is the grey band?", "2020, the COVID-19 year, when HIV and STI testing and reporting were disrupted; values there "
          "may be unusual.", "IDX-TRD-01")],
        "Regional index = mean over counties with a value of rate / regional base-year mean (Methods M5; the "
        "statewide-base version divides by the state's base-year mean). The base-year mean is the plain average "
        "of the region's county rates in the base year, so the regional index is 1 there by construction.",
        steps=["Open **STI Index** > **Trends** after **Compute index**.",
               "Read each panel from the base-year line: above it, the region's average is higher than in the base "
               "year; below it, lower.",
               "Hover a 2024 hollow point for the forecast model and its 95% band.",
               f"Change **Index base year** (for example from {by} to 2019) and press **Compute index** again to see the "
               "same curves on a new scale."],
        can=[f"Say how a region's average county rate in a year compares with its own {by} average.",
             "Compare the timing of rises and falls across regions and measures.",
             "Spot regions where very few counties contribute a value."],
        cannot=["Compare levels across regions (each is relative to its own base; use *Statewide base* on Levels & map).",
                "Say a rise was caused by anything: the index describes change and does not estimate effects.",
                "Read HIV diagnoses as incidence (they move with testing and reporting too).",
                "Treat hollow 2024 points as data."],
        report=f"Relative to the {by} base year (each region's average county rate in {by} = 1), the 2023 regional "
               f"index for HIV prevalence ranged from {t['hiv_prevalence'][0]:.2f} to {t['hiv_prevalence'][1]:.2f} "
               "across regions.",
        check=[(f"What is exactly 1 in {by}?", "Each region's average county index, not each county."),
               ("A line on the log axis rises from 1 to 2, another from 2 to 4. Which rose more?",
                "Neither: both doubled; on a log axis equal distances mean equal ratios."),
               (f"In 2023 the highest regional index among the non-syphilis measures is "
                f"{P['highest_other']:.2f}; syphilis reaches {sy['w']:.1f}. Is syphilis rising faster?",
                "Not necessarily: see the low-base effect below; compare the rates.")])
    # extra figures after the panel: the syphilis extreme and the what-if base-year figure
    M.sub("The syphilis extreme: a low base gives very large ratios",
          f"In 2023 the highest regional index on the page is P&S syphilis in {sy['region']}: **{sy['w']:.1f}**. Its "
          f"{by} base (the average of {sy['n']} county rates) was only **{sy['base']:.2f}** per 100,000, and "
          f"{sy['zero_base']} of its {sy['n']} counties had a rate of 0 in {by}. In 2023 the average rate was "
          f"{sy['mean23']:.2f} per 100,000: {sy['mean23'] / sy['base']:.1f} times the {by} average, which is the "
          f"regional index (the two would differ only if different counties had values in the two years). "
          f"\n\nA tiny base makes any ratio large: the region's syphilis rate rose from a very low starting value, but "
          f"{sy['mean23']:.1f} per 100,000 is still a small number in absolute terms, and one county, "
          f"{sy['top_county']}, has an index of {sy['top_w']:.0f} (a rate of {sy['top_rate']:.1f}). This is the "
          "**low-base effect**: a large index says 'many times a very small starting value', not 'a high rate'. "
          "\n\nThe practical rule (IDX-TRD-07, a threshold proposed here): when an index is 10 or more, or the base is "
          "below 1 per 100,000, quote the rates beside it.")
    M.md(f"""**What if the base year were different?** The next figure recomputes each region's index for any base year
2008-2023. Pick a measure in the dropdown and drag the slider. 

What **changes**: the *level* of every line, and
*which year equals 1* (the vertical line moves). What does **not** change: each county's rate, and the *ratios
between years within a region*: the index in 2023 divided by the index in 2015 is the same for every base year, so on
the log axis moving the slider only shifts each region's line up or down as a whole. At base year {by} the lines are
those of the Trends panel: the cell prints the largest gap (zero for the STI measures; a few hundredths at most for the
HIV measures, because the app averages each county's index over the 50 imputations).""")
    M.code(f'''# What if the base year were different? Dropdown: measure. Slider: base year 2008-2023 (starts at {by}).
# R: purrr::map(2008:2023, \\(b) regional_by_base(ci, b)) then plotly sliders
from manual_pages.fig_index_basics import base_year_whatif, regional_by_base, MEASURES
# Check: base {by} reproduces the app's region_index["w_bar"] (to rounding) for the STI measures exactly. For the two HIV
# measures the app averages each county's index over the 50 imputations (rate / base is computed in every imputed
# dataset), so a county index built here from the averaged rates can differ slightly; the gap is printed.
p5_ri = res["region_index"]
p5_gap = {{"STI measures": 0.0, "HIV measures (multiply imputed)": 0.0}}
for p5_m in MEASURES:
    p5_new = regional_by_base(res["county_index"], list(cfg.regions), p5_m, list(range(2008, 2024)), cfg.base_year)
    p5_k = "HIV measures (multiply imputed)" if p5_m.startswith("hiv") else "STI measures"
    for p5_r, p5_v in p5_new.items():
        p5_old = p5_ri[(p5_ri["disease"] == p5_m) & (p5_ri["region"] == p5_r) & (p5_ri["year"].between(2008, 2023))].sort_values("year")["w_bar"].to_numpy()
        p5_gap[p5_k] = max(p5_gap[p5_k], float(np.nanmax(np.abs(p5_v - p5_old))))
for p5_k, p5_v in p5_gap.items():
    print(f"Largest difference from the app's regional index at base year {{cfg.base_year}}, {{p5_k}}: {{p5_v:.1e}}")
base_year_whatif(res)''')
    M.md("""**Reading the what-if figure.** Move the slider and watch two things. The vertical line moves to the chosen
year and every region's line passes through 1 exactly there: that year's regional average is the new 1. The lines
also shift up or down as wholes: a base year in which a region's average was low makes all its other years' indexes
large, and a high base year makes them small. 

Try *P&S syphilis* with a base year in the 2010s and then 2023 to see
the low-base effect above in action. A base year that is itself unusual (2020, with disrupted testing) rescales
everything by an unusual divisor; that is why the base year is reported with every result (rule IDX-TRD-06).""")

    # ---- Levels & map ----------------------------------------------------------------------------------------------
    M.panel(
        "Levels & map",
        f"a county map of any measure and year, each region in its own colour ramp (HIV prevalence, 2023, own "
        f"region's {by} base shown first), buttons above the map that switch the Index between the two bases, and a "
        f"table of 2023 regional indexes.",
        ["index_map(res, 'hiv_prevalence', 2023, 'w')",
         f'''# Regional index in 2023, own-region base and statewide base, by region and measure (relative to {by})
# R: tidyr::pivot_wider(ri |> filter(year == 2023), names_from = disease, values_from = c(w_bar, w_state_bar))
from manual_pages.fig_index_basics import table_2023
print(f"Table 3. Regional index in 2023, base year {{cfg.base_year}}: own region's base and statewide base")
table_2023(res)'''],
        f"Each region has its own colour ramp, darker = higher index. Two buttons above the map switch the base. "
        f"**Own region's {by} base:** every index is the rate divided by the county's own region's {by} average, so "
        f"colours compare counties inside one region only. Because each region's average is different, the **same "
        f"colour in two regions means different rates**. **Statewide {by} base:** the divisor is the average of all "
        f"the state's counties in {by} (= 1), so the same value means the same rate in every region and levels "
        "compare across regions. Hover for the county, its rate and both indexes.",
        f"Use this map to find the counties behind a regional trend, and the statewide base to compare levels across "
        f"regions. In the example, Los Angeles County's HIV prevalence index in 2023 is {la1['w']:.2f} on its own "
        f"region's base and {la1['w_state']:.2f} on the statewide base; the two differ because region "
        f"{la1['region']}'s {by} average ({la0['base']:,.1f}) differs from the state's ({la0['base_state']:,.1f}). In the "
        "table, a region whose own-base and statewide-base index differ a lot started the base year far from the "
        "state's average.",
        ["**Measure** → HIV prevalence; **Year** → 2023 (play button steps through years); **Index** → *Own region's "
         "base* or *Statewide base*."],
        [("IDX-LVL-01", "input map_base == 'w'", "Colours compare counties within {region} only; each region has its "
          "own base, so the same shade in two regions does not mean the same rate.", "index_tab.index_map; M5"),
         ("IDX-LVL-02", "county_index.is_estimate", "{county}'s {year} {measure} value is a forecast, not data.",
          "D-45"),
         ("IDX-LVL-03", "input map_base == 'w_state'", "Colours compare counties across regions: the same value "
          "means the same rate everywhere, relative to the state's {base_year} average.", "index_tab.index_map; M5")],
        [("Q-IDX-14", "Can I compare colours across regions?", "Colours compare counties within {region} only; each "
          "region has its own base, so the same shade in two regions does not mean the same rate.", "IDX-LVL-01")],
        "Statewide-base index s = y / (state's base-year mean). Methods M5.",
        steps=["Open **STI Index** > **Levels & map**.",
               "Choose **Measure** (for example HIV prevalence) and **Year** (2023).",
               "Set **Index** to *Own region's base* to see counties within each region, or *Statewide base* to "
               "compare regions.", "Hover a county for its rate and both indexes."],
        can=["Find which counties are high within their region (own base).",
             "Compare levels of counties in different regions (statewide base)."],
        cannot=["Compare colours across regions under the own-region base.",
                "Read a dark county as a high rate if the region's average is low: check the rate in the hover."],
        report=f"County indexes in 2023 were shown on the region's own {by} base and on the statewide {by} base; only "
               "the latter was used to compare levels across regions.",
        check=[("Two counties in different regions have the same colour under *Own region's base*. Same rate?",
                "No: each region's index is relative to its own average, so the same index means different rates."),
               ("Which setting compares levels across regions?", "*Statewide base*.")])
