"""
scripts/manual_pages/p10_data.py -- page 10, "Data & suppression" (D-03, D-04, D-44; Methods M2): what an observation
status is, why a suppressed HIV count is neither zero nor missing at random, what each setting of the left panel's
Suppressed HIV county-years does to rates and to the STI Index, and how multiple imputation carries the hidden counts
into the uncertainty of each result. The app's own panels (map, shares, profiles, toggle table) and four interactive teaching panes
(the 1-to-4 band for one county, the imputation draws, the status shares of every measure, the imputed share of each
regional index), then a practice cell.

# R: an Rmd chapter; the figures are plotly::plot_ly() with dropdowns, the tables dplyr summaries.
"""
from __future__ import annotations

from manual_pages.fig_data import top_suppressed
from stif import data
from stif.config import MI_REFRESH
from stif import sti_index as si
from stif import suppression as sp

GLOSSARY = [
    ("Censored (interval-censored)", "A count known only to lie in a range. A suppressed HIV count is censored: it is "
     "1, 2, 3 or 4, and nothing more is published."),
    ("Bound (lower, midpoint, upper)", "A fixed stand-in for a suppressed HIV count: 1, 2.5 or 4 cases over the "
     "county's population aged 13+. The three bound settings bracket what the hidden counts could do."),
    ("Imputation draw", "One plausible value (1-4 cases) for every suppressed HIV count, drawn from a model. The app "
     "makes 50 sets of draws, so 50 completed datasets."),
    ("Completed panel", "The full county-by-year table with every suppressed count replaced by one set of draws. The "
     "analysis is run once on each completed panel."),
    ("Fraction of missing information (lambda)", "The share of the uncertainty in a result that comes from the "
     "hidden counts: 0 means the imputed values did not matter, near 1 means they dominate. Reported by Rubin's "
     "rules."),
    ("Not missing at random", "Counts that are hidden because of their size (here, small) are not a random sample "
     "of all counts, so dropping them biases results."),
    ("Observation status", "Published > 0, published zero, suppressed, or not available (D-03): data, not a flag to "
     "be cleaned away."),
    ("Multiple imputation", "Filling each suppressed HIV count with 50 sets of draws from a model, analysing each "
     "completed dataset, and pooling the results (D-44)."),
]


def p10_facts(c: dict, F: dict) -> dict:
    """The numbers page 10's prose quotes, beyond F['data']: how many HIV county-years are suppressed, which counties
    are most suppressed, an example county's band, the share of draws at each count, and the imputed share of every
    regional index.
    # R: a named list from dplyr summaries of the status table and res$county_index"""
    run = c["run"]
    res, cfg = run["res"], run["cfg"]
    names = data.county_names("CA")
    d = data.state_frame("CA", cfg.mode)
    out = {}
    for m in ("hiv_diagnoses", "hiv_prevalence"):
        u = d[d["disease"] == m]
        s = u["obs_status"].astype(str).value_counts()
        out[m] = {"n": len(u), "sup": int(s.get("suppressed", 0)), "zero": int(s.get("zero", 0)),
                  "pos": int(s.get("positive", 0))}
        prof = sp.county_profile(u)
        out[m]["counties_any"] = int((prof["n_suppressed"] > 0).sum())
        out[m]["counties_never"] = int((prof["n_suppressed"] == 0).sum())
        out[m]["always_sup"] = int((prof["profile"] == "always_suppressed").sum())
    top = top_suppressed("hiv_diagnoses", cfg.mode, 12)
    out["top_names"] = [names[f].replace(" County", "") for f in top["fips"]]
    out["top_share_min"] = float(top["share_suppressed"].min())
    t0 = top.iloc[0]
    ci = res["county_index"]
    lo = data.state_frame("CA", "lower")
    hi = data.state_frame("CA", "upper")
    k = ["fips", "disease", "year"]
    ex = (ci[(ci["fips"] == t0["fips"]) & (ci["disease"] == "hiv_diagnoses") & ci["is_imputed"]]
          [k + ["rate"]].merge(lo[k + ["rate_used"]].rename(columns={"rate_used": "lo"}), on=k)
          .merge(hi[k + ["rate_used"]].rename(columns={"rate_used": "hi"}), on=k).sort_values("year"))
    out["ex"] = {"county": names[t0["fips"]], "n_sup": int(t0["n_suppressed"]), "n_years": int(t0["n_years"]),
                 "run": int(t0["longest_suppressed_run"]), "year": int(ex["year"].iloc[0]),
                 "lo": float(ex["lo"].iloc[0]), "hi": float(ex["hi"].iloc[0]), "imp": float(ex["rate"].iloc[0]),
                 "inside": bool(((ex["rate"] >= ex["lo"] - 1e-9) & (ex["rate"] <= ex["hi"] + 1e-9)).all()),
                 "width_mean": float((ex["hi"] - ex["lo"]).mean())}
    allx = (ci[ci["is_imputed"]][k + ["rate"]].merge(lo[k + ["rate_used"]].rename(columns={"rate_used": "lo"}), on=k)
            .merge(hi[k + ["rate_used"]].rename(columns={"rate_used": "hi"}), on=k))
    out["n_inside"], out["n_imp"] = int(((allx["rate"] >= allx["lo"] - 1e-9) & (allx["rate"] <= allx["hi"] + 1e-9)).sum()), len(allx)
    dr = res["mi"]["draws"]
    dr = dr[dr["disease"] == "hiv_diagnoses"]
    v = dr.filter(regex=r"^m\d+$").to_numpy()
    out["draw_share"] = {k_: float((v == k_).mean()) for k_ in (1, 2, 3, 4)}
    out["draw_mean"] = float(v.mean())
    out["n_draw_cells"] = len(dr)
    # the imputed share of every regional index, 2008-2024, HIV diagnoses
    ri = res["region_index"]
    ri = ri[(ri["disease"] == "hiv_diagnoses") & (ri["year"] >= 2008)].copy()
    ri["n_imputed"] = ri["n_imputed"].fillna(0)
    g = ri.groupby("region")[["n_obs", "n_imputed"]].sum()
    g["share"] = g["n_imputed"] / (g["n_obs"] + g["n_imputed"])
    out["reg_share"] = {cfg.region_label(r): float(s) for r, s in g["share"].items()}
    hi_r, lo_r = g["share"].idxmax(), g["share"].idxmin()
    out["reg_hi"] = (cfg.region_label(hi_r), float(g.loc[hi_r, "share"]))
    out["reg_lo"] = (cfg.region_label(lo_r), float(g.loc[lo_r, "share"]))
    out["n_R1_imputed"] = int(g.loc[hi_r, "n_imputed"])
    # A county that is never suppressed still has an index that moves with the setting: the index divides by the
    # region's base-year mean, and suppressed base-year counties enter that mean (sti_index.county_index; D-44).
    # Los Angeles (published every year) under each setting, from the checkout's own county_index.
    b, la = cfg.base_year, "06037"
    P_w = res["weights"] if cfg.weighted else None

    def la_row(x):
        return x[(x["fips"] == la) & (x["disease"] == "hiv_diagnoses") & (x["year"] == b)].iloc[0]

    r0 = la_row(ci)
    idx = {"impute": float(r0["w"])}
    for mode in ("exclude", "lower", "upper"):
        idx[mode] = float(la_row(si.county_index(cfg, si.index_rates(cfg, mode), P_w))["w"])
    bb = ci[(ci["disease"] == "hiv_diagnoses") & (ci["year"] == b)].groupby("region")["is_imputed"].agg(["sum", "size"])
    out["base_dep"] = {"county": names[la], "region": cfg.region_label(r0["region"]), "rate": float(r0["rate"]),
                       "idx": idx, "n_imp_base": int(bb.loc[r0["region"], "sum"]),
                       "n_base": int(bb.loc[r0["region"], "size"]),
                       "per_region": ", ".join(f"{cfg.region_label(r)} {int(v['sum'])} of {int(v['size'])}"
                                               for r, v in bb.iterrows())}
    return out


def build(M, F, c):
    """Append page 10 to the manual.
    # R: purrr::walk(cells, append_cell)"""
    M.page(10, "Data & suppression", intro="", source="Data facts, not a run: no configuration hash.")
    dd, P = F["data"], p10_facts(c, F)
    dx, pv, ex = P["hiv_diagnoses"], P["hiv_prevalence"], P["ex"]
    bd, by = P["base_dep"], c["run"]["cfg"].base_year
    ds = P["draw_share"]
    M.md(f"""
Every county-year of every measure has one **observation status**: *published, > 0* (for HIV at least 5 cases),
*published zero*, *suppressed* (HIV: 1-4 cases, hidden by CDC) or *not available*. Status is data, not a nuisance flag
(D-03). The left panel's **Suppressed HIV county-years** decides how suppressed HIV counts enter the STI Index; the
default draws them {F['M']} times within 1-4 and pools the results (D-44). STI 'suppression' in these exports is whole
jurisdictions not reporting, so STI cells are never bounded or imputed (D-04).
""")
    M.sub("Why suppression matters for interpretation", f"""
CDC publishes an HIV count only when it is 0 or at least 5. A county with 1, 2, 3 or 4 diagnoses in a year appears as
*Data suppressed*. This is a privacy rule, and it has two consequences for anyone reading a rate.

**A suppressed county-year is not a zero.** The county had between 1 and 4 cases. Treating it as zero understates
its rate; leaving it out is also wrong, for the next reason.

**A suppressed county-year is not missing at random.** It is hidden precisely because the count is small, and small
counts come from small counties. In California in 2023 the {dd['sup']} suppressed counties had a median population of
{dd['med_sup']:,.0f}, against {dd['med_pos']:,.0f} for the counties that published a count above zero. If you drop
the suppressed years, a small county keeps its zero years (published) and loses its years with a few cases: its
published history shows lower diagnosis counts than it had. Over all years, {dx['sup']} of {dx['n']:,} HIV-diagnosis county-years
({dx['sup'] / dx['n']:.0%}) and {pv['sup']} of {pv['n']:,} HIV-prevalence county-years ({pv['sup'] / pv['n']:.0%})
are suppressed. {dx['counties_any']} of California's {F['n_counties']} counties have at least one suppressed
diagnosis year.

**What each setting of the left panel does.** The setting applies to every tab that uses HIV rates:

| Setting (**Suppressed HIV county-years**) | A suppressed HIV county-year becomes | Effect on HIV rates and the STI Index |
|---|---|---|
| *Multiply impute (negative binomial, Rubin's rules)* (**default**, D-44) | {F['M']} sets of plausible counts, 1-4, drawn from a model | The index is computed on each completed dataset and averaged. Rubin's rules add the disagreement between the datasets to each slope's variance (its lambda); a design with no imputed county-year keeps its published-data interval. |
| *Exclude suppressed county-years* | nothing: the county-year is dropped | The published-data analysis. Drops the small counties' years with cases, so it understates them (D-44). |
| *Include at the lower bound (1 case)* | 1 case over the county's population aged 13+ | The lowest rate the hidden count allows. |
| *Include at the midpoint (2.5 cases)* | 2.5 cases | A single middle guess, not a measurement. |
| *Include at the upper bound (4 cases)* | 4 cases | The highest rate the hidden count allows. |

The bound settings are two **scenarios**, not bounds on every result. A county's rate, or a mean of rates over a fixed
set of counties, rises with each hidden count, so for those the 1-case and 4-case settings are the extremes. A slope,
an index or a skill score need not behave that way: different hidden counts can push it in different directions, and
the two settings try only two of the possible combinations (every hidden count at 1, or every one at 4; with 10
suppressed county-years there are 4^10, about a million). A conclusion that holds under both settings is stable in
those two scenarios; it is not proved for every value the hidden counts could take.

**Published rates, moving indexes.** Published values are never changed in any mode, but a published county's
*index* can still move. The index divides the county's rate by its region's base-year average, and suppressed
base-year counties enter that average: as 1 or 4 cases under the bound settings, as {F['M']} draws under imputation, and
not at all under *Exclude*. {bd['county']} publishes its HIV diagnoses every year ({bd['rate']:.1f} per 100,000 in
{by}), yet {bd['n_imp_base']} of the {bd['n_base']} counties in its region, {bd['region']}, are
suppressed in {by}, so its {by} index is {bd['idx']['lower']:.2f} under
*Include at the lower bound (1 case)*, {bd['idx']['impute']:.2f} under multiple imputation, {bd['idx']['exclude']:.2f}
under *Exclude* and {bd['idx']['upper']:.2f} under *Include at the upper bound (4 cases)*. Two things follow. For a
county that is never suppressed, the 4-case setting gives the **lowest** index and the 1-case setting the highest:
the labels describe the hidden counts, not the direction of every result. And a published county's index stays the
same under every setting only when no county in its region is suppressed in the base year (HIV diagnoses, {by},
suppressed counties by region: {bd['per_region']}).

**Multiple imputation in plain words.** Instead of one guess for each hidden count, the app draws a plausible count
(1, 2, 3 or 4) from a statistical model that knows each county's usual level, the year, and the region's chlamydia,
gonorrhea and syphilis indexes. It does this {F['M']} times, giving {F['M']} completed datasets that agree on every
published number and differ only in the hidden counts. 

**What the imputation model assumes.** Three things to know before quoting a result that uses it:

- **Its STI inputs include the 2024 forecasts.** The model's chlamydia, gonorrhea and syphilis indexes for 2024 are the
  forecast values (page 5, D-45), not published rates, so the 2024 HIV draws are built partly on forecasts.
- **Results are conditional on the model.** The draws are what a negative binomial model with county effects, year
  effects and the regional STI indexes implies for a count known to be 1-4. Because the STI indexes help fill the
  hidden HIV counts, the imputed values are not independent evidence that HIV and STI indexes move together: the
  evidence for that comes from the published counts, and the imputation carries what the model learned from them
  into the hidden years. Omitting the STI indexes would not be more neutral; it would pull the imputed values
  towards no association.
- **Two approximations in the sampler.** The overdispersion parameter is drawn from a density refreshed every
  {MI_REFRESH} iterations rather than every iteration, and the coefficients are drawn from a normal approximation
  around the fitted values rather than their exact posterior. Both are standard shortcuts and are documented in
  Methods M2 (D-76).
- **Each model is checked, and fitted so that it can converge (D-81, D-82).** A published zero that only a rate of
  zero can fit (*separation*: with year effects, every zero of a year in which all the region's fitted counties are
  published zeros) is left out of the fit, as counties with only zeros already are; it carries no information about
  the hidden counts. A region with fewer positive or suppressed county-years than model parameters gets a linear
  trend in place of year effects. A fit that does not converge in 100 steps is redone by Newton's method with
  step-halving, which never lets the likelihood fall; it converged in every model of the tests in Methods M2, but
  that is evidence for the region assignments tested, not a guarantee for every one. Separation depends on the region assignment, so custom
  regions with few counties meet it more often (about one model in eight with 4-6 counties, in a test of 480 random
  assignments). The PDF and the app say which models were adjusted, and warn if a fit still fails. In this run all
  {F['mi_models']} models pass unadjusted: {F['mi_unconv']} of {F['mi_fits']:,} final fits unconverged,
  {F['mi_sep']} zeros left out.

The whole analysis is run on each completed dataset, and
**Rubin's rules** combine the {F['M']} answers: the estimate is their average, and the standard error adds the
disagreement between the datasets to the usual sampling error, and lowers the degrees of freedom. So, for a given
design, the interval is wider when the hidden counts matter and barely changes when they do not. That is a statement
about one design: it does not mean that a region with more imputed values has wider intervals than another region, or
than under *Exclude* (in this run the intervals of the designs with the most imputation are not the widest). The share of a result's uncertainty that comes from the hidden counts is its
**fraction of missing information** (lambda, 0 to 1); in this run the largest is {F['max_lambda']}.

**STI suppression is different (D-04).** In these exports a suppressed STI cell is a whole jurisdiction that did not
report (Maryland 2021, Connecticut 2022, Kalawao County, Hawaii), not a small count. There is no 1-4 interval to bound
or impute from, so STI cells stay missing in every mode and the setting does not touch them.
""")
    M.callout("Reading rule for the whole page",
              "A suppressed HIV county-year means 'between 1 and 4 cases', never 'none' and never 'unknown'. "
              "The default setting uses that range; the other settings show how far the range could move a result.")

    # ---- the app's four panels ---------------------------------------------------------------------------------------
    M.panel(
        "Observation status of every county in the year",
        "a county map coloured by status (HIV diagnoses here) with metric cards counting each status; here with a "
        "year slider built in.",
        "status_map_years('hiv_diagnoses')",
        "Blue = published > 0, amber = published zero, pink = suppressed, grey = not available. Drag the slider or "
        "press ▶ to step through the years; hover for the count or the censoring interval (1-4). The colour is the "
        "county's *status*, not its rate: a pink county is not a high or low county, it is a county whose count is "
        "hidden.",
        f"In 2023, {dd['pos']} California counties published HIV diagnoses above zero, {dd['zero']} published zero and "
        f"{dd['sup']} were suppressed ({dd['na']} not available). Suppressed counties are small: median population "
        f"{dd['med_sup']:,.0f}, against {dd['med_pos']:,.0f} for counties that published a count above zero (ACS "
        "2023). Pink counties cluster where the population is small, so the map is also a map of where the "
        "published HIV rates are thinnest.",
        ["**Measure** → HIV diagnoses; **Year** → 2023 (play button)."],
        [("DATA-MAP-01", "obs_status == suppressed and measure is HIV", "{county}'s {year} HIV count is suppressed: "
          "between 1 and 4 cases.", "stif/suppression.py; D-03"),
         ("DATA-MAP-02", "obs_status == not_available", "{county} has no value in {year}: CDC did not release one. "
          "This is not a zero.", "stif/suppression.py; D-03"),
         ("DATA-MAP-03", "obs_status == suppressed and measure in STIS", "{county}'s {year} {measure} is missing "
          "because the whole jurisdiction did not report; it is not a small count and has no bound.",
          "stif/suppression.py; D-04"),
         ("DATA-MAP-04", "obs_status == zero", "{county} published zero HIV diagnoses in {year}: a count of 0, not a "
          "hidden 1-4.", "stif/suppression.py; D-03")],
        [("Q-DATA-01", "Does a pink county mean zero cases?", "No. {county}'s {year} HIV count is suppressed: between "
          "1 and 4 cases.", "DATA-MAP-01"),
         ("Q-DATA-04", "What is the difference between pink and amber?", "Amber is a published zero: no cases. Pink "
          "is a hidden count of 1 to 4 cases. A county moving from amber to pink had a reported count that became "
          "positive (1 to 4) after a zero.",
          "DATA-MAP-01, DATA-MAP-04"),
         ("Q-DATA-05", "Why does my STI map show no pink counties?", "STI cells have no small-count suppression. A "
          "missing STI cell is a whole jurisdiction that did not report, so it is grey (not available) or has no "
          "bound.", "DATA-MAP-03")],
        "Methods M2.",
        steps=["Open the **Data & suppression** tab.",
               "Set **Measure** to HIV diagnoses.",
               "Move the **Year** slider (or press its play button) and watch the pink counties.",
               "Hover a pink county: the tooltip says the count is censored, 1-4."],
        can=["Show which counties' HIV counts are hidden in a given year, and for how long they stay hidden "
             "(hover: years in this status).",
             "Show that suppression is concentrated in small counties."],
        cannot=["Say how many cases a pink county had beyond '1 to 4'.",
                "Rank counties: colour is status, not burden.",
                "Say anything about the cause of suppression other than the publication rule."],
        report=f"In {dd['last_year'] - 1}, {dd['sup']} of California's {dd['sup'] + dd['pos'] + dd['zero'] + dd['na']} "
               f"counties had suppressed HIV diagnosis counts (1-4 cases); their median population was "
               f"{dd['med_sup']:,.0f}, against {dd['med_pos']:,.0f} for counties with a published count above zero.",
        check=[("A county is pink in 2023. What can you say about its 2023 HIV diagnoses?",
                "Only that it had between 1 and 4 cases: more than none, fewer than 5."),
               ("Why is the pink group not a random sample of California counties?",
                f"Hiding depends on the count being small, and small counts come from small counties: the median "
                f"population is {dd['med_sup']:,.0f} for suppressed counties and {dd['med_pos']:,.0f} for counties "
                "with a published positive count.")])

    M.panel(
        "HIV diagnoses: status by year",
        "the share of counties in each status, year by year (the chart's title names the measure), with the "
        "year-to-year transitions table beside it. A second chart, built for this manual, lets you pick any of the "
        "five measures.",
        ['''# The app's panel: share of counties in each status by year, and the year-to-year transitions
# R: dplyr::count(year, obs_status) |> mutate(share = n / sum(n)); table(prev_status, obs_status) |> prop.table(1)
u = data.state_frame("CA", cfg.mode)
u = u[u["disease"] == "hiv_diagnoses"]
figures.status_shares_fig(sp.status_shares(u), "HIV diagnoses: status by year")''',
         '''# Year-to-year transitions (row: status in t-1; share of next year's status)
# R: prop.table(table(prev_status, obs_status), 1)
t = sp.transition_matrix(u)
t.index, t.columns = [STATUS_LABEL[i] for i in t.index], [STATUS_LABEL[c] for c in t.columns]
t.reset_index(names="t-1 \\\\ t")''',
         '''# Interactive: the same shares for any measure. Pick one in the dropdown above the chart; hover for the counts.
# R: plotly::plot_ly(type = "bar") with a dropdown over measures
from manual_pages.fig_data import status_explorer
status_explorer(cfg.mode)'''],
        "Stacked shares sum to 1. In the transition table, each row is last year's status and the columns give the "
        "share in each status this year. In the second chart, switch to an STI measure to see what 'no suppression' "
        "looks like: blue and amber only, apart from the odd missing jurisdiction.",
        f"Statuses are sticky: a suppressed county stays suppressed the next year {dd['s_to_s']:.0%} of the time, and "
        f"a published zero becomes suppressed {dd['z_to_s']:.0%} of the time. A county flipping between zero and "
        f"suppressed is a county with a handful of cases. For HIV diagnoses {dx['sup']} of {dx['n']:,} county-years "
        f"are suppressed and {dx['zero']} are published zeros; for HIV prevalence, which counts everyone living with "
        f"HIV and so is larger, only {pv['sup']} of {pv['n']:,} are suppressed.",
        [],
        [("DATA-TRN-01", "status_changed (obs_status != prev_status)", "{county} changed from {prev_status} in "
          "{year_before} to {obs_status} in {year}.", "suppression.add_status_dynamics; D-03"),
         ("DATA-TRN-02", "transition_matrix: suppressed -> suppressed share >= 0.5", "A suppressed {measure} count "
          "usually stays suppressed the next year: {share:.0%} of the time.", "suppression.transition_matrix; D-03"),
         ("DATA-SHR-01", "status_shares: share suppressed rises with year", "The share of counties with suppressed "
          "{measure} counts was {share_a:.0%} in {year_a} and {share_b:.0%} in {year_b}; a falling share is a change "
          "in publication or in counts, not necessarily in disease.", "suppression.status_shares; D-03")],
        [("Q-DATA-06", "Why do suppressed counties stay suppressed year after year?", "A county that is small stays "
          "small: its counts stay below 5. In this run a suppressed HIV diagnosis county-year is followed by another "
          "{s_to_s:.0%} of the time.", "DATA-TRN-02")],
        "Methods M2.",
        steps=["Open the **Data & suppression** tab.", "Set **Measure** (the chart title follows it).",
               "Read the stacked chart for the share of counties in each status, and the table beside it for "
               "transitions."],
        can=["Show whether suppression is a rare event or a feature of a measure.",
             "Show how persistent suppression is (a suppressed county tends to stay suppressed)."],
        cannot=["Show how many cases a suppressed county had.",
                "Be read as an epidemic curve: a falling suppressed share can mean counts crossed 5 upward, or "
                "downward to zero."],
        report=f"Of {dx['n']:,} county-years of HIV diagnoses in California, {dx['sup']} ({dx['sup'] / dx['n']:.0%}) "
               f"were suppressed (1-4 cases); a suppressed county-year was followed by another suppressed year "
               f"{dd['s_to_s']:.0%} of the time.",
        check=[("A county's HIV count was published as zero last year. Is it more likely to be suppressed or published "
                "next year?", f"The table gives {dd['z_to_s']:.0%} for suppressed next year; most published zeros "
                "stay zero. A move from zero to suppressed means the reported count became positive (1 to 4)."),
               ("Why should the STI chart show almost no suppression?",
                "STI cells are suppressed only when a whole jurisdiction does not report, not when a count is small "
                "(D-04).")])

    M.panel(
        "County profiles over the whole series",
        "counts of counties by status pattern over all years, and the 15 most suppressed counties (*Most suppressed "
        "counties*).",
        ['''# County profile: how many counties have each status pattern, over all years
# R: dplyr::group_by(fips) |> summarise(profile = paste(sort(unique(obs_status)), collapse = "+")) |> count(profile)
prof = sp.county_profile(u)
prof["profile"].value_counts().rename_axis("Profile").reset_index(name="Counties")''',
         '''# Most suppressed counties
# R: dplyr::arrange(prof, desc(share_suppressed)) |> head(15)
worst = prof.sort_values("share_suppressed", ascending=False).head(15)
pd.DataFrame({"County": worst["fips"].map(NAMES), "Years": worst["n_years"], "Suppressed": worst["n_suppressed"],
              "Share": worst["share_suppressed"], "Switches": worst["n_switches"],
              "Longest suppressed run": worst["longest_suppressed_run"]})'''],
        "A profile summarises a county's statuses over the series (always positive, zero-suppressed mix, ...). "
        "*Share* is suppressed years over years in the series; *Switches* counts changes of status; *Longest "
        "suppressed run* is the most years in a row the county was hidden.",
        f"{dd['always_pos']} counties always publish a positive count. {dd['top']} is the most suppressed: "
        f"{dd['top_n']} of {dd['top_years']} years. Counties like it enter the STI Index mostly through imputation. "
        f"{dx['counties_never']} counties are never suppressed for HIV diagnoses: their rates are the same under "
        "every suppression setting, but their index moves with it whenever their region has a suppressed county in "
        "the base year (see *Published rates, moving indexes* above).",
        [],
        [("DATA-PRO-01", "county_profile: share_suppressed >= 0.5", "{county} is suppressed in most years "
          "({n_suppressed} of {n_years}); its HIV index rests mostly on imputed counts.", "suppression.county_profile; "
          "D-44"),
         ("DATA-PRO-02", "county_profile: profile == always_suppressed", "{county}'s {measure} is suppressed in every "
          "year it appears: no published rate exists, and every value in its index is a model-based imputation.",
          "suppression.county_profile; D-44"),
         ("DATA-PRO-03", "county_profile: n_suppressed == 0", "{county}'s {measure} is never suppressed, so its "
          "rates are the same under every suppression setting. Its index is too only if no county in {region} is "
          "suppressed in {base_year}; otherwise the index moves with the setting through the region's base-year "
          "average.", "suppression.county_profile; sti_index.county_index; D-03, D-44")],
        [("Q-DATA-02", "Why is my county's HIV index so uncertain?", "{county} is suppressed in most years "
          "({n_suppressed} of {n_years}); its HIV index rests mostly on imputed counts.", "DATA-PRO-01")],
        "Methods M2.",
        steps=["Open the **Data & suppression** tab and set **Measure**.",
               "Scroll to *County profiles over the whole series* for the counts by pattern.",
               "Read *Most suppressed counties* for the 15 counties with the largest share of hidden years."],
        can=["Identify the counties whose HIV series is mostly hidden, before you interpret their trends.",
             "Tell a county that flickers between zero and suppressed (a few cases) from one that is always positive."],
        cannot=["Tell you the county's true rate in a hidden year.",
                "Say a high *Share* county has a worse epidemic: it has a smaller population."],
        report=f"{dd['top']} was the most suppressed county for HIV diagnoses: {dd['top_n']} of {dd['top_years']} "
               f"years; {dd['always_pos']} counties published a positive count in every year.",
        check=[("A county has Share = 0.9. How should you read its individual HIV index trend?",
                "As mostly model-based: nine years in ten rest on imputed counts. Read it with the band below, and "
                "prefer the regional index."),
               ("What does *Switches* count?", "Changes of status from one year to the next, for example zero to "
                "suppressed or suppressed to published.")])

    M.panel(
        "What the suppression toggle changes for this measure",
        "a table comparing the exclude and bound modes for the measure: county-years with a value, how many enter at "
        "a bound, and the mean and population-weighted rates in the last year.",
        '''# data_tab.toggle_effect (imputation is not a fixed value, so it is not a row)
# R: purrr::map_dfr(c("exclude", "lower", "mid", "upper"), \\(m) summarise(filter(state_frame(m), disease == "hiv_diagnoses"), ...))
rows = []
for mode in [m for m in SUPPRESSION_MODES if m != "impute"]:
    d = data.state_frame("CA", mode)
    d = d[d["disease"] == "hiv_diagnoses"]
    last = d[d["year"] == d["year"].max()]
    ok = last["rate_used"].notna()
    rows.append({"Mode": SUPPRESSION_MODES[mode], "County-years with a value": int(d["rate_used"].notna().sum()),
                 "Entered at a bound": int(d["is_bound"].sum()),
                 "Mean county rate, last year": last["rate_used"].mean(),
                 "Population-weighted rate, last year": np.average(last.loc[ok, "rate_used"],
                                                                   weights=last.loc[ok, "population"].fillna(1))})
pd.DataFrame(rows)''',
        "Each row is one way of treating suppressed HIV county-years. Exclude drops them; the bound modes enter them at "
        "1, 2.5 or 4 cases over the county's 13+ population. Multiple imputation, the default, is not a row: its "
        "values differ in every one of the draws, and lie between the lower and upper rows.",
        f"In {dd['last_year']} the mean county rate of HIV diagnoses is {dd['mean_lower']:.1f} per 100,000 with "
        f"suppressed counts at 1 case and {dd['mean_upper']:.1f} at 4: the most the hidden counts can move it. The "
        "STI Index's default, multiple imputation, draws each count within 1-4, so its rates lie inside that range, "
        "and it carries the uncertainty into the standard errors. A rate of the same size in both bound rows means the "
        "hidden counts are unlikely to change the conclusion you are drawing from it.",
        ["**Suppressed HIV county-years** (left panel) → *Multiply impute* (D-44)."],
        [("DATA-TOG-01", "mode == impute", "Suppressed HIV counts are drawn {M} times from a model, within 1-4 cases, "
          "and every result is pooled by Rubin's rules.", "stif/imputation.py; D-44"),
         ("DATA-TOG-02", "measure in STIS", "STI suppression is whole jurisdictions not reporting, so the toggle does "
          "not change STI cells.", "data_tab.toggle_effect; D-04"),
         ("DATA-TOG-03", "mean_upper / mean_lower - 1 >= 0.1", "Entering suppressed {measure} counts at 4 cases "
          "instead of 1 moves the {year} mean county rate from {lower:.1f} to {upper:.1f}: the hidden counts matter "
          "for this level; compare the bounds before quoting it.", "data_tab.toggle_effect; D-03")],
        [("Q-DATA-03", "Which suppression setting should I use?", "Suppressed HIV counts are drawn {M} times from a "
          "model, within 1-4 cases, and every result is pooled by Rubin's rules.", "DATA-TOG-01"),
         ("Q-DATA-07", "Why not simply exclude the suppressed counties?", "Excluding drops the years with 1-4 cases "
          "and keeps the zero years, so small counties show lower diagnosis counts than they had. The default draws the hidden "
          "counts instead (D-44).", "DATA-TOG-01")],
        "Methods M2, *Multiple imputation of censored counts* and *Exclude and the bound modes*.",
        steps=["Open the **Data & suppression** tab and set **Measure** to HIV diagnoses or HIV prevalence (STI "
               "measures show a note instead of a table).",
               "Scroll to *What the suppression toggle changes for this measure*: the exclude and bound settings "
               "appear side by side, so you can compare them without changing anything.",
               "To see a setting's effect in the other tabs, change **Suppressed HIV county-years** in the left panel "
               "(*Exclude suppressed county-years* or an *Include at ...* setting) and run the tab again. Return it "
               "to *Multiply impute (negative binomial, Rubin's rules)* afterwards."],
        can=["Show how far the hidden counts could move a state-level rate: the lower and upper rows bracket it.",
             "Show which settings change which numbers: the bounds change rates everywhere; imputation acts in the "
             "STI Index."],
        cannot=["Choose the right setting for you: the default is the one the manual's examples use; the bounds are "
                "a sensitivity analysis.",
                "Say what the true rate was. The band is a range, not an estimate."],
        report=f"With suppressed HIV diagnosis counts entered at 1 and at 4 cases, the {dd['last_year']} mean "
               f"California county rate was {dd['mean_lower']:.1f} and {dd['mean_upper']:.1f} per 100,000; the main "
               f"analysis imputed them {F['M']} times and pooled the results by Rubin's rules.",
        check=[("Which setting gives the highest possible rates, and is it a forecast?",
                "*Include at the upper bound (4 cases)*. It is not a forecast or an estimate: it is the ceiling the "
                "publication rule allows."),
               ("If the lower and upper rows give the same conclusion, what do you know?",
                "That the hidden counts are unlikely to change it: setting every hidden count to either extreme leaves the "
                "conclusion standing. (It is a strong check, not a proof for every mix of 1-4 counts.)")])

    # ---- the manual's own teaching panes ----------------------------------------------------------------------------
    M.panel(
        "The 1-to-4 band for one county",
        f"a figure built for this manual. Pick one of the {len(P['top_names'])} most suppressed California counties "
        "from the dropdown. In every suppressed year it shows the rate if the hidden count were 1 case and if it were "
        "4 cases (the pink bar), beside the published rates (blue) and the mean imputed rate the STI Index uses (dark "
        "diamond).",
        '''# Interactive: pick a county in the dropdown. Pink bar = the possible range; blue = published; diamond = imputed mean.
# R: plotly::plot_ly() |> add_trace(error_y = list(arrayminus = rate_hi - rate_lo)) with a dropdown over counties
from manual_pages.fig_data import bounds_explorer
bounds_explorer(res, "hiv_diagnoses")''',
        "The pink bar runs from the rate if the county's hidden count were 1 case (bottom) to the rate if it were 4 "
        "cases (top). Its length is how much the hidden count could matter; it is longer in smaller counties, "
        "because one case is a larger share of a small population. The blue line is what CDC published (a "
        "published zero sits at 0). The dark diamond is the mean of the imputed rates: what the STI Index uses for "
        "that year. The diamond always lies inside the bar, because every draw is between 1 and 4.",
        f"Take {ex['county']}, the most suppressed county ({ex['n_sup']} of {ex['n_years']} years, longest run "
        f"{ex['run']} in a row). In {ex['year']} its hidden count gives a rate of {ex['lo']:.1f} per 100,000 if it "
        f"was 1 case and {ex['hi']:.1f} if it was 4, and the STI Index uses {ex['imp']:.1f}. Across its suppressed "
        f"years the bar is {ex['width_mean']:.1f} per 100,000 wide on average: the published values around it cannot "
        f"tell you where in the bar the truth lies. Every one of the {P['n_imp']} imputed HIV county-years in the run "
        f"(diagnoses and prevalence together) lies inside its bar ({P['n_inside']} of {P['n_imp']}).",
        ["**Suppressed HIV county-years** → *Include at the lower bound (1 case)* and *Include at the upper bound (4 "
         "cases)* draw the bottom and top of each bar in every tab; *Multiply impute* uses the diamonds."],
        [("DATA-BND-01", "state_frame(lower), state_frame(upper), county_index.is_imputed", "{county}'s {year} HIV "
          "rate is between {lo:.1f} and {hi:.1f} per 100,000 if the hidden count is 1 to 4 cases; the STI Index uses "
          "{imp:.1f}.", "stif/suppression.py (apply_mode); stif/sti_index.py (compute_mi); D-44"),
         ("DATA-BND-02", "obs_status == suppressed (HIV): the band from the lower-bound rate (1 case) to the upper-bound rate (4 cases); always a factor of 4",
          "{county}'s hidden count could make its {year} rate anywhere from {lo:.1f} to {hi:.1f}: a factor of 4. "
          "Do not interpret a year-to-year change that is smaller than the band.", "stif/suppression.py; D-03")],
        [("Q-DATA-08", "What does the pink band mean?", "The range of rates the county's hidden count allows: 1 case "
          "at the bottom, 4 at the top. The truth lies inside it, nothing more is published, and the model's "
          "imputed average lies inside too.", "DATA-BND-01"),
         ("Q-DATA-09", "Is the diamond the true value?", "No. It is the average of {M} model-based guesses, each "
          "between 1 and 4 cases. It is the best single summary the model has, not an observation.",
          "DATA-BND-01")],
        "Methods M2. Bands: `data.state_frame('CA', 'lower')` and `('CA', 'upper')` (1 and 4 cases over the "
        "county's AtlasPlus-implied population aged 13+, `suppression.apply_mode`). The diamond is the mean over the "
        f"{F['M']} imputations of the completed rate, as `res['county_index']['rate']` for rows with `is_imputed` "
        "(`sti_index.compute_mi` averages the completed county rates). The band is unrelated to a confidence "
        "interval: it contains every possible value, not 95% of them.",
        steps=["Choose the county in the figure's dropdown.",
               "Hover a pink bar for the rate at 1 and at 4 cases, and the diamond for the imputed mean.",
               "In the app the same bounds enter every tab that uses HIV rates when you pick *Include at the lower "
               "bound (1 case)* or *Include at the upper bound (4 cases)* in the left panel; the bar itself is drawn "
               "only here."],
        can=["Show how much a hidden count could matter for a county's rate in each year.",
             "Show that the STI Index's imputed values stay inside the possible range.",
             "Help decide whether a year-to-year change is larger than the hidden-count uncertainty."],
        cannot=["Tell you the true count: the band is the full range, not a confidence interval.",
                "Show how the *other* counties' hidden counts move a regional average: that depends on how many "
                "counties are hidden in that year (see the regional-share figure below).",
                "Say the pink band is the model's uncertainty: the model's own uncertainty is the spread of the "
                "draws (next figure)."],
        report=f"Where {ex['county']}'s HIV diagnosis count was suppressed, its rate lay between {ex['lo']:.1f} and "
               f"{ex['hi']:.1f} per 100,000 in {ex['year']} if the hidden count was 1 or 4 cases; the "
               f"multiply-imputed mean was {ex['imp']:.1f}.",
        check=[("A county's published rate is 6 per 100,000 one year; the next year its pink bar runs from 2 to 8. "
                "Did its rate fall?", "Unknown. The next-year rate lies somewhere between 2 and 8; the bar overlaps "
                "6, so a fall is not established."),
               ("Why is the bar longer for smaller counties?", "The bar is 1 and 4 cases over the county's "
                "population. The same number of cases divided by a smaller population is a larger rate, and the gap "
                "between 4 and 1 case grows with it."),
               ("Is the diamond ever outside the bar?", f"No: {P['n_inside']} of {P['n_imp']} imputed HIV county-years "
                "(diagnoses and prevalence) lie inside, because each draw is a count from 1 to 4.")])

    M.panel(
        "What the imputation draws look like",
        f"a figure built for this manual: for each suppressed year of one county, the share of the {F['M']} "
        "imputation draws that equal 1, 2, 3 and 4 cases.",
        '''# Interactive: pick a county. Each bar is one suppressed year; its colours show how the draws split across 1-4 cases.
# R: res$mi$draws |> pivot_longer(starts_with("m")) |> count(fips, year, value) |> plotly::plot_ly(type = "bar")
from manual_pages.fig_data import draws_explorer
draws_explorer(res, "hiv_diagnoses")''',
        "Each bar is one suppressed year. The colour segments are the share of the draws that said 1, 2, 3 or 4 cases "
        "(pale to dark). A bar mostly pale means the model thinks the county had very few cases; a bar with dark "
        "segments means it thinks the county was nearer 4. A mix means the data cannot tell them apart, and that "
        "disagreement is exactly what Rubin's rules carry into the interval.",
        f"Across all {P['n_draw_cells']} suppressed HIV-diagnosis county-years, {ds[1]:.0%} of draws are 1 case, "
        f"{ds[2]:.0%} are 2, {ds[3]:.0%} are 3 and {ds[4]:.0%} are 4 (mean {P['draw_mean']:.2f}). The model leans "
        "to small counts because suppressed counties are small and their other years are mostly zero or low. It does "
        "not put everything at one value: that spread across the draws is the uncertainty the intervals carry.",
        ["**Suppressed HIV county-years** → *Multiply impute (negative binomial, Rubin's rules)*; the number of "
         "imputations is set in configuration, 50 by default."],
        [("DATA-IMP-01", "res['mi']['draws']", "{county}'s {year} HIV count was drawn {M} times: {s1:.0%} of draws "
          "gave 1 case, {s2:.0%} gave 2, {s3:.0%} gave 3, {s4:.0%} gave 4.", "stif/imputation.py (impute_frame); D-44"),
         ("DATA-IMP-02", "results.mi_lambda >= 0.5", "More than half of the uncertainty in {design}'s slope comes "
          "from the hidden counts (fraction of missing information {lambda:.0%}); read its interval, not its point estimate.",
          "stif/sti_index.py (pool_results); stif/imputation.py (rubin); D-44")],
        [("Q-DATA-10", "Does imputation make up data?", "It does not add information the data lack. It fills the "
          "gaps with {M} plausible values from a model and adds the disagreement between them to each result's "
          "variance; lambda reports its share. Where the hidden counts matter, lambda is large.", "DATA-IMP-01, DATA-IMP-02"),
         ("Q-DATA-11", "What is lambda in the imputation table?", "The fraction of missing information: the share "
          "of a result's uncertainty that comes from the hidden counts. 0 means they did not matter; near 1 means "
          "they dominate.", "DATA-IMP-02")],
        "Methods M2. Draws: `res['mi']['draws']` (columns `m0`...`m49`), by data augmentation from a negative "
        "binomial truncated to 1-4 (`imputation.impute_frame`); pooled by Rubin's rules with Barnard-Rubin degrees of "
        "freedom (`imputation.rubin`).",
        steps=["In the left panel keep **Suppressed HIV county-years** at *Multiply impute (negative binomial, "
               "Rubin's rules)*.", "Click **Compute index** on the STI Index tab.",
               "The imputation table in the STI Index report lists, for each region and HIV measure, the number of "
               "imputed county-years, their mean count and the largest lambda."],
        can=["Show that imputation is a spread of plausible values, not one guess.",
             "Show where the model is confident (one colour) and where it is not (mixed bars)."],
        cannot=["Validate the model: the draws are what the model thinks, and published counts cannot test them "
                "because they are hidden.",
                "Be quoted as an observed count for a county-year."],
        report=f"Suppressed HIV counts (1-4 cases; {F['n_imputed']} county-years in this run: {F['n_imp_dx']} of HIV "
               f"diagnoses and {F['n_imp_pv']} of HIV prevalence) were multiply "
               f"imputed {F['M']} times from a negative binomial model with county and year effects and the regional "
               "STI indexes (2024 STI values forecast), and results were pooled by Rubin's rules; results are "
               "conditional on that model.",
        check=[("A bar in the draws figure is half pale and half dark. What does that say?",
                "The model cannot tell a low count from a high one for that year: the imputations disagree, and "
                "that disagreement enters the slope's variance (a larger lambda)."),
               ("If all draws for a county-year were identical, what would Rubin's rules add?",
                "Nothing: with no disagreement between the datasets, the interval would equal the one from a single "
                "dataset.")])

    M.panel(
        "How much of each regional index rests on imputed counties",
        "a figure built for this manual: for each region, the share of the county values in its regional HIV index "
        "that are imputed means rather than published values, by year. A dropdown switches between HIV diagnoses and "
        "HIV prevalence.",
        '''# Interactive: choose the HIV measure; one line per region. Hover for the count of imputed county values.
# R: ri |> mutate(share = n_imputed / (n_obs + n_imputed)) |> ggplot(aes(year, share, colour = region)) + geom_line()
from manual_pages.fig_data import imputed_explorer
imputed_explorer(res)''',
        "Each line is a region. At a given year, the height is the fraction of that region's county values that are "
        "imputed (mean imputed rates); the rest are published. The regional index is the average of its county "
        "indexes, so a high line means a large part of the average is model-based. A line near 0 means the "
        "regional trend rests on published rates in that year, but every county index is also divided by the "
        "region's base-year average, which contains the region's imputed base-year counties (if any): the line "
        "counts imputed numerators, not the base.",
        f"For HIV diagnoses, over 2008-2024, {P['reg_hi'][0]} has the largest imputed share, {P['reg_hi'][1]:.0%} of "
        f"its county values ({P['n_R1_imputed']} county-years), and {P['reg_lo'][0]} the smallest, "
        f"{P['reg_lo'][1]:.0%}. In other words {P['reg_hi'][0]}'s regional HIV diagnoses trend leans heavily on "
        "imputation and should be read with its regression results' lambda and degrees of freedom (the regression "
        "pages show them), while "
        f"{P['reg_lo'][0]}'s hardly does. Each imputed rate lies between the 1-case and 4-case rates, so the hidden "
        "counts' effect on a year's average of rates is bounded; their effect on the index also runs through the "
        "base-year average.",
        ["**Suppressed HIV county-years** → *Multiply impute (negative binomial, Rubin's rules)*; with any other "
         "setting nothing is imputed and every line is 0."],
        [("DATA-REG-01", "region_index.n_imputed / (n_obs + n_imputed) >= 0.5", "At least half of the county values "
          "in {region}'s {year} {measure} index are imputed ({n_imputed} of {n}); its trend is mostly model-based.",
          "res['region_index']; stif/sti_index.py (compute_mi); D-44"),
         ("DATA-REG-02", "region_index.n_imputed == 0", "Every county rate in {region}'s {year} {measure} index is "
          "published. The index still depends on imputation if any of {region}'s counties is suppressed in "
          "{base_year}, because every county index is divided by the region's {base_year} average.",
          "res['region_index']; sti_index.county_index; D-44")],
        [("Q-DATA-12", "Is my region's HIV trend reliable?", "Read the imputed share for the region and the measure: "
          "a trend that rests mostly on imputed county values is model-based; its regressions report λ, the "
          "between-imputation share of a slope's variance, which is a different measure: many imputed values give "
          "a small λ when the imputations agree on the slope. A high imputed share does not by itself "
          "mean a wider interval. A trend with no imputed values in a year rests on published rates for that year, and on "
          "imputed values only through the region's base-year average.",
          "DATA-REG-01, DATA-REG-02")],
        "Methods M2. `res['region_index']` carries `n_obs` (county values from published counts) and `n_imputed` "
        "(county values from imputed means) for each region, measure and year.",
        steps=["Click **Compute index** on the STI Index tab with *Multiply impute (negative binomial, Rubin's rules)*.",
               "On **Trends**, read the HIV lines with the shares here in mind: a region with a large imputed share "
               "has the trend most open to the model."],
        can=["Warn you which regional HIV trends depend most on the hidden counts.",
             "Show whether the imputed share is steady or shifts through the series."],
        cannot=["Say the imputed region is wrong: the imputed values are bounded by 1-4 cases and the intervals "
                "reflect them.",
                "Compare HIV diagnoses and HIV prevalence directly: the prevalence series is rarely suppressed."],
        report=f"Under multiple imputation, {P['reg_hi'][1]:.0%} of {P['reg_hi'][0]}'s county-year values of HIV "
               f"diagnoses (2008-2024) were imputed, against {P['reg_lo'][1]:.0%} in {P['reg_lo'][0]}.",
        check=[("The Trends figure shows two regional HIV lines with the same shape. One region has 50% imputed "
                "values, the other none. Do you trust them equally?", "Not equally. The first rests half on a model; "
                "the second on published rates, apart from any imputed counties in its base-year average. Read the "
                "first with its regression λ (between-imputation variance share) and degrees of freedom in mind."),
               ("Can the imputed share exceed what the 1-4 range allows?", "No: each imputed value is a count of 1 "
                "to 4 over the county's population, so its influence on the average is bounded.")])

    # ---- practice ---------------------------------------------------------------------------------------------------
    M.practice(
        f"Change `P10_COUNTY` to any California county and `P10_MEASURE` to `hiv_diagnoses`, `hiv_prevalence`, "
        "`chlamydia`, `gonorrhea` or `syphilis`. The cell prints the county's status in every year, how many years are "
        "suppressed, the longest run of suppressed years in a row, and how much of its index in this run rests on "
        f"imputation. Try {dd['top']} (most suppressed), a large county such as Los Angeles, and an STI measure to see "
        "the difference between HIV suppression (bounded, imputed) and STI missing data (neither).",
        f'''# Practice: one county's status history and how much of its index rests on imputation.
# R: filter(status_table, county == P10_COUNTY, disease == P10_MEASURE) |> arrange(year); cat() the summary lines
P10_COUNTY = "{dd['top']}"
P10_MEASURE = "hiv_diagnoses"

from manual_pages.fig_data import county_history
print(county_history(P10_COUNTY, P10_MEASURE, res, cfg.mode))''')
    M.check([(f"A county's HIV series is suppressed in {ex['n_sup']} of {ex['n_years']} years (as {ex['county']}'s "
              "is). What does its index measure?",
              f"Mostly the model: {ex['n_sup']} of {ex['n_years']} values are imputed means between 1 and 4 cases over "
              "its population. "
              "Its published years anchor the model, so the index is not arbitrary, but it is not an observed trend."),
             ("A conclusion holds under *Include at the lower bound (1 case)* and *Include at the upper bound (4 "
              "cases)*. How strong is it with respect to suppression?",
              "Stable in those two scenarios, and no more. A rate or a mean of rates is bracketed by them, but a "
              "slope or an index need not be: hidden counts set to different values in different county-years can "
              "move it in a direction neither setting shows, and for a published county the 4-case setting gives the "
              "lowest index. Say the conclusion held under both bound settings, not that suppression cannot change "
              "it."),
             ("Why does an STI measure show 'suppressed' counties at all, and does imputation apply?",
              "A suppressed STI cell is a whole jurisdiction that did not report (D-04). It is not a small count, "
              "has no bound, and is never imputed.")])
