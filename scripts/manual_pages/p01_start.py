"""
scripts/manual_pages/p01_start.py -- pages 1 to 4 of the manual: what the app is for, getting started, a primer on
reading county HIV and STI surveillance data (rates, denominators, observation status, small numbers, association versus
causation, intervals and p-values, fixed effects; with a funnel plot and a small-numbers explorer), and the worked
example's click-by-click setup (the California preset run).

# R: four sections of an .Rmd; the funnel plot is ggplot2 + plotly, the settings table is knitr::kable().
"""
from __future__ import annotations

from .common import numbered
from .fig_start import funnel_facts

GLOSSARY = [
    ("Rate per 100,000", "Cases divided by the population at risk, times 100,000, so counties of different sizes "
     "compare."),
    ("Denominator", "The population a rate is divided by: people aged 13 and older for HIV, the whole population for "
     "the STIs."),
    ("AtlasPlus-implied population", "A county's population recovered from CDC's own published rates and counts "
     "(100,000 x cases / rate), so it is the denominator CDC used."),
    ("HIV diagnoses", "New diagnoses of HIV made in a year. A count of diagnoses, not of new infections."),
    ("HIV prevalence", "People living with diagnosed HIV in a year, per 100,000 aged 13+: a stock built up over years."),
    ("Incidence", "New infections in a year, whenever they were diagnosed. Not measured by the app: diagnoses are "
     "not incidence."),
    ("P&S syphilis", "Primary and secondary syphilis, the early, infectious stages; the only syphilis the app uses."),
    ("Funnel plot", "A chart of county rates against county population, with limits that narrow as population grows; "
     "it shows how much a rate scatters by chance alone."),
    ("Ecological fallacy", "Wrongly reading a pattern between counties as true of the people in them."),
    ("Ecological (county-level) data", "Data summarised for groups, here counties, not for individuals."),
    ("Small-number instability", "In a small county, one or two cases change the rate a lot, so its rate is noisy."),
    ("p-value", "How surprising the data would be if there were truly no association (and the model's assumptions held); "
     "it is not the probability that the association is real."),
    ("Multiple comparisons", "Checking many associations: even when none is real, about 1 in 20 interval estimates "
     "will exclude zero by chance."),
    ("Fixed effects", "A way of comparing like with like: year effects compare counties within the same year; county "
     "effects compare each county only with itself over time."),
    ("Configuration hash", "A 12-character label for a run's settings and data files, printed in every report."),
]


def build(M, F, c):
    """Append pages 1 to 4 to M.
    # R: a list of text chunks and code chunks appended to the document, with F's numbers filled in by glue::glue()"""
    base = F["base"]
    ci = c["run"]["res"]["county_index"]
    la = ci[(ci["fips"] == "06037") & (ci["disease"] == "hiv_prevalence") & (ci["year"] == base)]["w"].iloc[0]
    H = F["h_ix"]
    d = F["data"]
    ff = funnel_facts("hiv_diagnoses")
    yr = ff["year"]

    # ================================================================================================================
    # 1. What the app is for
    # ================================================================================================================
    M.page(1, "What the app is for", f"""
Shiny-HIV describes how county HIV and sexually transmitted infection (STI) rates are distributed across a state and
how they move together over time. Its data are CDC AtlasPlus county tables: HIV diagnoses and prevalence 2008-2024;
chlamydia, gonorrhea and primary and secondary syphilis 2000-2023. This manual uses California ({F['n_counties']}
counties) throughout.

The app has four analysis tabs, a **Methods** tab and a **Report log**. Here is what each answers, in terms of questions a
researcher would ask.

| Tab | A question it answers | What you get |
|---|---|---|
| **Forecasts** | "What is each county's HIV rate (or chlamydia, gonorrhea or syphilis rate) likely to be next year, and how well has this kind of forecast done in past years?" | Next-year county forecasts from Ridge, LASSO and elastic net models, each checked against past years, with 95% bands; a county comparison, a map of spatial clustering of the errors, and a comparison of model specifications. |
| **STI Index** | "Dividing a state into regions, how have regional STI and HIV rates changed against a base year, and were counties with higher STI rates also the counties with higher HIV rates?" | Region maps, trend lines relative to a base year, 24 regressions of HIV on STI indexes, an out-of-sample check of how well the index forecasts HIV, and tables for a paper. |
| **Population Dashboard** | "How large are the counties, how does that depend on the source, and are high-rate counties clustered together?" | Population maps and trends, a county table and Moran's I (a measure of spatial clustering). |
| **Data & suppression** | "Which county-years did CDC publish, hide or not release, and what does each way of handling the hidden ones do to the numbers?" | A map and tables of each county-year's observation status, how counties move between statuses, and the effect of the suppression setting. |
| **Methods** | "Exactly what is computed?" | The mathematical report that every PDF carries as its appendix. |
| **Report log** | "Which reports have I built, and with what settings?" | Every PDF built on this computer, with its full configuration record. |

**What the app does not do.**

- **It does not estimate causal effects.** Nothing in it says that a program, a policy, funding or a change in STI rates
  changed HIV rates. It reports that rates moved together, or that one was higher where the other was higher.
- **Diagnoses are not incidence.** The number of HIV diagnoses in a year depends on how much testing was done and how
  quickly cases were reported, as well as on how many people were newly infected.
- **County data say nothing certain about individuals.** A county-level association does not mean that the people with
  the STI are the people with HIV. This mistake has a name, the **ecological fallacy** (page 3).
- **It does not pretend hidden counts are known.** When CDC hides a county's HIV count because it is 1 to 4 cases, the
  app marks it as suppressed and lets you choose how to handle it (page 2 and the **Data & suppression** tab); the
  default carries the uncertainty about the hidden count into every interval.
""", source="Data facts, not a run: no configuration hash.")
    M.check([
        ("A colleague says the STI Index tab shows that raising chlamydia screening lowered HIV rates in California. What is "
         "wrong with that sentence?",
         "The app describes association and change; it never estimates causal effects. The STI Index tab can say that "
         "counties with higher chlamydia indexes also had higher (or lower) HIV indexes in the same year. Whether "
         "screening changed anything is outside what it can show, and screening is not even a variable in it."),
        ("Does a rise in HIV diagnoses between two years mean more people were newly infected?",
         "Not necessarily. Diagnoses are not incidence: they also move with testing, reporting delays and "
         "who comes in for care."),
    ])

    # ================================================================================================================
    # 2. Getting started
    # ================================================================================================================
    M.page(2, "Getting started", """
You can use the app in a browser without installing anything, or run your own copy.

**The live app:** https://01a2296c-ee52-0c0f-8c15-771fedda149a.share.connect.posit.cloud/ (open the link and wait for
the app to load).

**On your own computer (macOS), running locally.** From the project folder, in a terminal:

```bash
uv sync
uv run shiny run shiny-hiv-app.py --launch-browser
```

`uv sync` builds the project's environment once. The second command starts the app and opens it in your browser (at an
address like http://127.0.0.1:8000). A local copy reads the project's `data/` folder by default (no network needed
for the data). A local copy is also the only place that can restore an old run from its configuration hash, because the
archive of past reports (`reports/`) lives on that computer.
""", source="Data facts, not a run: no configuration hash.")
    M.sub("Questions in plain English (your own computer only)", """
A local copy can also take a typed question instead of settings. This is **not in the live app**: it needs a language
model running beside the code, and the live app's host would have to call one running somewhere else.

You need [Ollama](https://ollama.com) running and its `qwen3.5` model (about 7.6 GB). From the project folder:

```bash
ollama pull qwen3.5
uv run python scripts/plan_analysis.py "Which Wisconsin counties had the highest HIV diagnosis rates in 2018?"
uv run python scripts/plan_analysis.py "What is the HIV index OLS coefficient in California, for Region 2?"
```

A question about the published numbers, like the first, is answered at once from the data. A question that needs an
analysis, like the second, gets the settings and a command, and nothing runs until you say so: `y` builds the report and
prints only what you asked for, `n` stops, and `c` goes through the settings first. The model only reads the question.
Every result comes from the data or from the report, but the model can misread you, so check the settings before you answer
`y`. The README has the details.
""")
    M.sub("The left panel", f"""
The left panel is on every tab and sets what applies to all of them.

- **State.** The state to analyse. This manual uses California (CA). Switching state clears the Forecasts and STI Index
  results, because a run belongs to the state it was started in (D-38).
- **Suppressed HIV county-years.** How to treat HIV counts CDC hid because they were 1 to 4 cases. The default is
  *Multiply impute (negative binomial, Rubin's rules)* (D-44): the hidden count is filled in {F['M']} times with plausible
  values and the results are pooled, so the uncertainty about the hidden count is carried into the answer. The other
  choices are *Exclude suppressed county-years* (drop them), and *Include at the lower bound (1 case)*, *Include at the
  midpoint (2.5 cases)* or *Include at the upper bound (4 cases)* (use one fixed value). Page 3 explains why this
  matters.
- **Author on reports.** Blank by default. A name typed here is printed under the title of each PDF report (D-66).
- **Restore a run from its configuration hash**, with the button **Fill in settings**. Paste the 12-character hash from a
  report's footer, a file name or the **Report log**; the app fills in that run's state and settings and moves to the
  tab it belongs to. Nothing is computed until you press the run button there (D-58). Page 4 explains when this works.
""")
    M.sub("The tabs", """
The tabs run across the top: **Forecasts**, **STI Index**, **Population Dashboard**, **Data & suppression**,
**Methods** and **Report log**. Each analysis tab has its own settings in its own sidebar and, where it has a run
button (**Run forecasts**, **Compute index**), nothing is computed until you press it. The STI Index tab has sub-tabs
(**Regions**, **Trends**, **Regressions**, **Index LASSO**, **Levels & map**, **Index performance**, **Report**), and
the Forecasts tab has its own (**Forecasts**, **Model comparison**, **Coefficients**, **Spatial diagnostics**,
**Specification comparison**, **Report**). The manual follows this order.
""")
    M.sub("Long runs and the hang message", """
A California STI Index run with multiple imputation takes about a minute on a laptop and longer on the live server.
Under each run button a status line shows the current step. The app checks that a job is making progress: if nothing
moves for 30 seconds it shows **Error: Check terminal for any error codes** (D-48). A slow run that is still moving
never triggers the message. If you see it on a local copy, the terminal that started the app prints the job, its last
step and the stack of the stuck thread; that is what to paste into a bug report.
""")
    M.check([
        ("You change **State** from California to Texas after computing an index. What happens to the California result?",
         "It is cleared. A run belongs to the state it was launched in (D-38), so the Forecasts and STI Index results "
         "are removed when the state changes."),
        ("The app has been running for three minutes on a multiply imputed index and the status line still changes every "
         "few seconds. Is it hung?",
         "No. The hang message appears only when there is no progress for 30 seconds (D-48); a long run that is "
         "still moving is healthy."),
    ])

    # ================================================================================================================
    # 3. A primer
    # ================================================================================================================
    M.page(3, "A primer: reading county HIV and STI surveillance data", f"""
Before the panels, the ideas every panel uses. If you have worked with surveillance data, skim this page; if not,
it is the most useful page of the manual. Parts with a figure are interactive. Every number here comes from California's
published county data ({ff['n']} counties had a published HIV-diagnosis rate in {yr}), not from a model run.
""", source="Data facts, not a run: no configuration hash.")

    M.sub("3.1 Rates per 100,000 and their denominators", f"""
A **rate per 100,000** is cases divided by the population the cases could have come from, multiplied by 100,000. It lets
a county of 20,000 people and one of 10 million be compared. The population in the division is the **denominator**,
and it differs by measure:

- **HIV rates** (diagnoses and prevalence) use the population **aged 13 and older**.
- **STI rates** (chlamydia, gonorrhea, primary and secondary syphilis) use the **total population**.

Where the denominators come from matters. The app does not use Census populations for rates: it recovers each county's
population from CDC's own published counts and rates (population = 100,000 x cases / rate), the *AtlasPlus-implied*
population, so a rate the app shows is the rate CDC published (docs/METHODS.md, M1). The Census and the American
Community Survey populations are offered in the **Population source** setting for weighting only.

**How a denominator is found when a year cannot supply it.** The formula needs a published count and a published rate,
both above zero, so a zero, a suppressed count or an unpublished year gives no denominator of its own. The data build
(`scripts/build_population.py`; docs/DATA_DICTIONARY.md, column `method`) fills them in this order:

1. **Implied** from the county's own published numbers that year. For the **total** population (STI rates) it is the
   median over chlamydia, gonorrhea and syphilis. For the **13+** population (HIV rates) it comes from HIV
   prevalence first, because prevalence counts and rates are larger, so the rate's one-decimal rounding matters
   less; HIV diagnoses fill the county-years prevalence lacks.
2. **Interpolated** log-linearly between the county's own implied years.
3. **Carried** flat before the county's first and after its last implied year.
4. **State share**, for a county whose HIV is never published: its total population times the state's median 13+
   share (counties with a prevalence rate of at least 50 per 100,000 set the share).

So the 13+ denominator that turns a suppressed count of 1 or 4 into a rate band is usually the county's prevalence
denominator, for that year or interpolated. A published zero is never replaced: its rate is 0 whatever the
denominator. Rates are published to one decimal, so an implied population carries that rounding; with a prevalence
rate of 50 or more the error is at most about 0.1%. Alaska has no 13+ denominator at all (every county HIV value is
suppressed), so its HIV rates cannot be bounded.

**Worked example.** {ff['n_zero']} of California's {ff['n']} counties published a rate of zero for HIV diagnoses in {yr}.
A county with a rate of 0 had zero diagnoses among people aged 13+ that year; it did not have "no HIV".
""")

    M.sub("3.2 Diagnoses, prevalence and incidence", """
Three words that sound alike:

- **HIV diagnoses**: people newly *diagnosed* with HIV in a year. A diagnosis happens when someone is tested and the
  result is reported, which can be years after infection.
- **HIV prevalence**: people *living with diagnosed HIV* in a year, per 100,000 aged 13+. It is a stock: it grows with
  each diagnosis and shrinks with each death or move. It counts only diagnosed infections.
- **HIV incidence**: new *infections* in a year, diagnosed or not. The app does not have it, and diagnoses are not a
  stand-in for it.

So a high prevalence means many people are living with diagnosed HIV (a long history, an older epidemic, good survival),
not that many were newly infected this year. A county can have rising diagnoses and falling infections if it
started testing more.
""")

    M.sub("3.3 The infections and the years available", """
- **Chlamydia** and **gonorrhea**: all reported cases, by county and year. Both are bacterial STIs that are mostly
  found by screening, so a county that screens more finds more.
- **Primary and secondary (P&S) syphilis**: the early, infectious stages of syphilis (the app does not use late or
  congenital syphilis).
- **HIV**: diagnoses and prevalence, as above.

**Years.** HIV: 2008 to 2024. STI: 2000 to 2023. The 2024 STI values are missing from the data; the STI Index tab can
fill them in with a forecast (page 4 and the STI Index pages).
""")

    M.sub("3.4 Observation status: what a county-year can be", f"""
A county-year is one county in one year. For each county-year and measure the app records an **observation status**
(D-03). There are four:

| Status | What it means | In a map or table |
|---|---|---|
| **Published, > 0** | CDC published a count of at least 5 (HIV) or any positive count (STI) and a rate. | A rate. |
| **Published zero** | CDC published a count of zero: a true zero. | A rate of 0. |
| **Suppressed** | CDC hid the count to protect privacy. For HIV, AtlasPlus publishes 0 or 5 or more, so *suppressed* means **1 to 4 cases** (the app knows the interval). For STIs, suppression is a whole-jurisdiction non-report (a state not reporting a year), not small counts, so there is no interval to work from (D-04). | No rate. |
| **Not available** | No data for that county-year at all. | No rate. |

**California in 2023, HIV diagnoses:** {d['pos']} counties published a count above zero, {d['zero']} published zero,
{d['sup']} were suppressed (1 to 4 cases) and {d['na']} were not available. {d['top']} was suppressed in {d['top_n']} of
its {d['top_years']} years.

Why this matters: a suppressed county is not a county with zero cases, and not a county with an average
number. It is one with 1 to 4 cases. If an analysis simply drops suppressed county-years, it keeps the zeros and drops
the 1-to-4s, which leaves the small counties looking as if they had fewer cases than they did. That is why the
default **Suppressed HIV county-years** setting is multiple imputation.
""")

    M.sub("3.5 Small numbers make rates unstable", """
When a county has few people, a handful of cases is enough to move its rate a long way. Below, each dot is a California
county's published HIV-diagnosis rate against its population. The curves are the **funnel**: if every county really had
the same underlying rate (the dashed line, the pooled rate for the year) and cases arose by chance, about 95% of dots
would fall inside the curves. The curves are **approximate 95% limits** built from the Poisson distribution (the usual
model for counts of rare events) with a square-root adjustment, which is accurate enough for reading the picture. Drag
the **Year** slider.
""")
    M.code("""
# Funnel plot: California county HIV-diagnosis rates against population, with approximate 95% limits (slider: year).
# R: ggplot(ca, aes(pop, rate)) + geom_point() + geom_line(aes(y = lower)) + geom_line(aes(y = upper)) + scale_x_log10()
from manual_pages.fig_start import funnel_figure
funnel_figure("hiv_diagnoses")
""")
    M.md(f"""
**How to read it.** Blue dots lie inside the limits: their rates are consistent with chance alone around the pooled
rate. Orange dots lie outside: their rates are further from the pooled rate than chance alone would usually put them. The
funnel is wide on the left (small counties) and narrow on the right (large counties). Counties with a suppressed
count are not on the figure, because a suppressed rate is unknown (the small counties with a published count are the
ones that happened to have 0 or 5 or more cases).

**In {yr}** (the pooled rate was {ff['rate0']:.1f} per 100,000): {ff['n_out']} of {ff['n']} counties lie outside the
limits ({ff['n_above']} above, {ff['n_below']} below). If all counties had the same underlying rate, how many would?
Not simply 1 in 20 ({0.05 * ff['n']:.1f} counties): counts are whole numbers, and CDC shows a count only when it is 0
or at least 5, so the small counties on the figure are the ones whose counts happened to land away from the middle.
Allowing for both, about {ff['exp_shown']:.1f} of these {ff['n']} published counties would lie outside by chance alone
(treating the pooled rate as known and the counts as Poisson). {ff['n_out']} is far more, so California's counties
differ by more than chance alone; the funnel cannot say why. Most of the excess is among the largest counties, which
always publish: {ff['n_large_out']} of the {ff['n_large']} with 500,000 or more people aged 13+ lie outside. With the limits as drawn, a county of {ff['small']:,} people could show a rate as high as {ff['hi_small']:.1f} per
100,000 with nothing unusual going on, while a county of {ff['big']:,} people could not go above {ff['hi_big']:.1f}.

**What this means.** A rate from a small county is imprecise: its place in a ranking or on a map says as much about
how few people live there as about anything else. Comparisons that ignore this are the most common misreading of county
rates. The STI Index tab handles it by averaging counties within regions and, in the regressions, by treating a region's
counties as a group (see the STI Index pages and the **Inference** setting).

**What the funnel does not do.** Dots outside the limits are not "bad" or "good" counties; they are counties whose
rate is more than chance alone explains, for any reason (real differences, testing, reporting, age mix). Dots inside the
limits are not shown to be the same as the state; the data are too few to tell.

A second view of the same idea. The three counties below are the smallest, a middle-sized and the largest county with a
published positive count in {yr}. Press the buttons to see what **one extra case** does to the rate in each.
""")
    M.code("""
# Small-numbers explorer: the rate (or its percent change) after 0 to 10 extra cases in a small, middle and large county.
# R: purrr::map_dfr(0:10, \\(k) tibble(extra = k, rate = (cases + k) / pop * 1e5)) |> plotly::plot_ly(x = ~extra, y = ~rate)
from manual_pages.fig_start import small_number_figure
small_number_figure("hiv_diagnoses")
""")
    from .fig_start import published
    pn = published("hiv_diagnoses")
    pn = pn[(pn["year"] == yr) & (pn["obs_status"].astype(str) == "positive")].sort_values("population")
    sm_r, mid_r, lg_r = pn.iloc[0], pn.iloc[len(pn) // 2], pn.iloc[-1]

    def one_more(r):
        return ((r["cases"] + 1) / r["cases"] - 1) * 100
    M.md(f"""
**Reading it.** In {sm_r['county']} ({sm_r['population']:,.0f} people aged 13+, {int(sm_r['cases'])} cases), one more case
raises the rate by {one_more(sm_r):.0f}%. In {mid_r['county']} ({mid_r['population']:,.0f} people, {int(mid_r['cases'])}
cases) it raises it by {one_more(mid_r):.0f}%. In {lg_r['county']} ({lg_r['population']:,.0f} people, {int(lg_r['cases'])}
cases) it raises it by {one_more(lg_r):.1f}%. A county whose rate swings by tens of percent on one case should not be
read as having a real trend when the rate changes between two years.
""")

    M.sub("3.6 Association is not causation, and the ecological fallacy", """
Two statements the app never makes: "higher chlamydia rates *cause* higher HIV rates", and "people with chlamydia are
the people who get HIV". The first confuses an **association** (the two moved together) with **causation** (one produced
the other). Counties that test more find more of both, and differences in age structure, sexual networks and access to care
can lie behind both. The app measures only that the two moved together.

The second is the **ecological fallacy**: using a pattern across *places* to make a statement about *people*. County
data record that, in counties where chlamydia rates were high, HIV diagnosis rates were also high. They cannot say
whether the individuals diagnosed with HIV were the individuals diagnosed with chlamydia. Everything the app reports is
about counties (or averages of counties), and what it says about people is only that of a county's population as a
whole.
""")

    M.sub("3.7 Intervals, p-values, many comparisons and fixed effects", f"""
**A 95% interval.** The app reports each association as a **slope** (how much the HIV index differs, on average, for
one unit higher STI index) with a 95% interval. In plain words: the interval is the range of slopes that the data and the
model leave plausible. If the interval **excludes zero**, the data are hard to reconcile with no association; if it
**includes zero**, the data cannot tell a small association from none. A wide interval is a statement about how little
information there is, not about there being no association.

**A p-value.** The p-value answers one question: if there were truly no association (and the model's assumptions held),
how often would data look at least this extreme? A small p-value says the data are surprising under "no association".
It does not say the association is large, important or causal, and it is not the probability that the association is
real.

**Many comparisons.** The STI Index tab runs **{F['n_designs']} designs**: four regions, two HIV measures and three STIs
(each pairing is one design). If there were truly no association in any of them and each were judged at the 5% level, about
{0.05 * F['n_designs']:.1f} intervals would exclude zero by chance. In the California example {F['n_sig']} of the
{F['n_designs']} intervals exclude zero. That is not a formal test: the designs overlap (they share counties, years and each region's HIV series), so their tests are not independent, and how many exclude zero by chance depends on how they depend on each other. A correction valid however the
designs overlap (Holm's, over the {F['n_designs']}) leaves {F['holm']}. Read the pattern across designs, not a single interval picked out
of the {F['n_designs']}.  The STI Index pages and the **Methods** tab describe the checks the app adds.

**Fixed effects, in plain words.** A "fixed effect" is a way of comparing like with like. **Year effects** remove anything that
shifted every county in the same way in a given year (a statewide testing campaign, a reporting change), so counties are
compared only with other counties in the same year. **County effects** remove each county's own typical level, so a
county is compared only with itself at other times. 

The app shows both: the first answers "where STI indexes were
higher, were HIV indexes higher too, in the same year?"; the second answers "when a county's STI index was higher than
usual for that county, was its HIV index higher than usual?" These are different questions and can give different answers
(D-60).
""")

    M.sub("3.8 Try it: read one county-year", "")
    M.practice("""Set the county, the year and the measure, then run the cell (Shift+Enter). It prints the county's published count,
population, rate and observation status, and a sentence saying how to read them. Try Alpine County, Mono County and Los
Angeles County; try a year in which a county's HIV count is suppressed (*Modoc County*, 2023, with `hiv_diagnoses`); and
try `chlamydia`.""", '''
# Practice: look up one California county-year and read it in sentences (counts, rate, observation status).
# R: dplyr::filter(ca, county == P3_COUNTY, year == P3_YEAR, disease == P3_MEASURE)
P3_COUNTY = "Mono County"
P3_YEAR = 2023
P3_MEASURE = "hiv_diagnoses"     # hiv_diagnoses, hiv_prevalence, chlamydia, gonorrhea or syphilis

p3 = data.state_frame("CA", "exclude")
p3 = p3[(p3["disease"] == P3_MEASURE)]
p3_row = p3[(p3["county"] == P3_COUNTY) & (p3["year"] == P3_YEAR)]
if p3_row.empty:
    print("No such county-year. Counties:", ", ".join(sorted(p3["county"].unique())[:6]), "...")
    print("Years for this measure:", p3["year"].min(), "to", p3["year"].max())
else:
    r = p3_row.iloc[0]
    status = STATUS_LABEL[str(r["obs_status"])]
    year_all = p3[p3["year"] == P3_YEAR]
    pub = year_all[year_all["obs_status"].astype(str).isin(["positive", "zero"])]
    state_rate = pub["cases"].sum() / pub["population"].sum() * 1e5
    what = LABEL[P3_MEASURE]
    denom = "people aged 13 and older" if P3_MEASURE.startswith("hiv") else "people of all ages"
    print(f"{P3_COUNTY}, {P3_YEAR}, {what}")
    print(f"  observation status : {status}")
    print(f"  population         : {r['population']:,.0f} ({denom})")
    if str(r["obs_status"]) in ("positive", "zero"):
        k = int(r["cases"])
        print(f"  cases              : {k}")
        print(f"  rate per 100,000   : {r['rate_used']:.1f}   (all published counties pooled: {state_rate:.1f})")
        if k > 0:
            print(f"  one more case would change the rate by {100 / k:.0f}%.")
            say = (f"{P3_COUNTY} had {k} {what} case{'s' if k != 1 else ''} among {r['population']:,.0f} {denom}, "
                   f"a rate of {r['rate_used']:.1f} per 100,000 against {state_rate:.1f} for the state's published counties. ")
            say += ("With so few cases this rate is unstable: one more case would change it by "
                    f"{100 / k:.0f}%." if k < 20 else "The count is large enough for the rate to be fairly stable.")
        else:
            say = (f"{P3_COUNTY} published a count of zero for {what} in {P3_YEAR}: a true zero, not a missing value. "
                   "With this population, a rate of zero is not strong evidence of a lower underlying rate.")
        print("  reading            :", say)
    elif str(r["obs_status"]) == "suppressed":
        lo, hi = 1e5 * 1 / r["population"], 1e5 * 4 / r["population"]
        print("  cases              : 1 to 4 (hidden by CDC)")
        print(f"  rate per 100,000   : not published; 1 to 4 cases would be {lo:.1f} to {hi:.1f}")
        print("  reading            :", "CDC hid this count because it was 1 to 4 cases. It is not zero. The default "
              "multiple imputation fills it in; excluding it would treat the county as if it were missing.")
    else:
        print("  reading            : no data were available for this county and year.")
''')
    M.check([
        (f"In {yr}, {ff['n_out']} of {ff['n']} California counties lie outside the funnel's limits. Does that mean those "
         "counties are doing worse?",
         "No. It means their rates are further from the pooled rate than chance alone would usually put them: for any "
         "reason, including real differences, different testing, reporting or population mix. Some would be outside "
         f"even with no differences (about {ff['exp_shown']:.0f} of {ff['n']} here, allowing for suppression). "
         "'Outside' is not 'worse' (or 'better')."),
        ("A county's HIV-diagnosis rate was 0 in one year. Is that evidence that HIV does not occur there?",
         "No. A published zero is a true count of zero diagnoses that year, but with a small population a rate of zero is "
         "what a modest underlying rate often produces. One more case would change it from zero to a positive rate."),
        ("The suppressed HIV count in a county means: (a) zero cases, (b) between 1 and 4 cases, (c) missing at random?",
         "(b) 1 to 4 cases. Not (a): CDC publishes true zeros. Not (c): the count is hidden because it is small, so "
         "dropping it, as if missing at random, keeps the zeros and drops the 1-to-4s (docs/METHODS.md, M2; D-03)."),
        (f"The app finds {F['n_sig']} of {F['n_designs']} intervals excluding zero. Why not simply report the {F['n_sig']}?",
         f"Because with {F['n_designs']} comparisons about {0.05 * F['n_designs']:.1f} would exclude zero by chance alone, "
         "and the designs share counties and years. Report all of them and the pattern across them."),
    ])
    M.qa.extend([(M.section, r) for r in [
        ("START-Q01", "Why is a small county missing from the HIV map?",
         "Its HIV count was probably suppressed (1 to 4 cases, D-03): CDC does not publish the count, so there is no rate "
         "to colour. It is not zero.", "none (fixed text)"),
        ("START-Q02", "What is the difference between HIV diagnoses and HIV incidence?",
         "Diagnoses count people newly diagnosed in a year, whenever they were infected; incidence counts new infections. "
         "The app has diagnoses and prevalence only.", "none (fixed text)"),
        ("START-Q03", "Why do HIV rates and STI rates use different populations?",
         "HIV rates use the population aged 13 and older and STI rates the total population, as CDC AtlasPlus "
         "publishes them (docs/METHODS.md, M1).", "none (fixed text)"),
        ("START-Q04", "Does a county-level association mean that the people with one infection are the people with the "
         "other?", "No. That is the ecological fallacy; county data describe counties.", "none (fixed text)"),
        ("START-Q05", "If an interval excludes zero, is the association real?",
         "It means the data are hard to reconcile with no association under the model's assumptions; it does not show "
         "the association is large, important or causal, and with many designs some will exclude zero by chance.",
         "none (fixed text)"),
    ]])

    # ================================================================================================================
    # 4. The worked example
    # ================================================================================================================
    M.page(4, "The worked example: the California preset run", """
Every STI Index figure in this manual comes from one run: the California preset, which is *not* the app's
default. This page shows how to set that run up in the app, click by click, and why each setting matters for what the
results mean.
""", source=f"Configuration {H}.")
    M.callout(f"Base year: {base}", f"""
Every index in this manual is relative to **{base}**: an index of 1 means "equal to the region's average in {base}". The
app's default base year is 2019, so a run with the defaults gives different numbers.""")
    M.sub("Step by step in the app", "")
    n_assigned = F["n_assigned"]
    M.md(numbered([
        "In the left panel, set **State** to *California (CA)*.",
        "In the left panel, set **Suppressed HIV county-years** to *Multiply impute (negative binomial, Rubin's rules)* "
        "(the default).",
        "Open the **STI Index** tab and its **Regions** sub-tab.",
        f"Press **Preset regions**. This paints all {F['n_counties']} California counties into the preset's four regions, "
        f"{F['regions']}, with Mono County in R4 (the map is shown below), and sets the preset's base years: **Index base "
        f"year** {base}, **Population source** *AtlasPlus-implied population aged 13+ (2008-2024)* and **Population base "
        f"year** {c['run']['cfg'].pop_year_used} (D-71).",
        f"Check those three settings in the left panel: **Index base year** {base}, **Population source** *AtlasPlus-implied "
        f"population aged 13+*, **Population base year** {c['run']['cfg'].pop_year_used}. If one is different, set it by hand.",
        "Check that **Population-weight the regions** is off (unweighted: every county counts equally; the default).",
        "Switch **Include forecast 2024 STI values** on, and set **2024 STI forecast** to *Ridge, LASSO or elastic net, "
        "chosen per region by back-test*.",
        "Set **Inference** to *CR2, Satterthwaite df*.",
        f"Set **Index-performance forecast years** to {c['run']['cfg'].eval_years[0]}-{c['run']['cfg'].eval_years[1]}.",
        "Press **Compute index**.",
    ]))
    M.md(f"""
When the run finishes, the line under the tab's title should read exactly:

> {n_assigned} of {F['n_counties']} counties assigned. Base year {base}; {'population-weighted' if c['run']['cfg'].weighted else 'unweighted'}; suppression: {_mode_label(c)}.

If it does not, a setting is wrong; compare with the table below. The map you should see on the **Regions** sub-tab, with
Mono County outlined in R4:
""")
    M.code("""
# The preset's four regions on the Regions map, with Mono County (FIPS 06051) outlined in R4.
# R: leaflet::leaflet(counties) |> leaflet::addPolygons(fillColor = ~region_colour, weight = ~ifelse(fips == "06051", 3, 0.5))
region_map(cfg, highlight=["06051"])
""")
    M.code("""
# Settings table: this manual's run against the app's defaults, read from the run's configuration and the app's own code.
# R: tibble::tibble(setting = ..., manual = ..., app_default = ...) |> knitr::kable()
from stif import pipeline
from stif.config import STI_FORECAST_METHODS
from stif.tabs.index_tab import INFERENCE
dflt = pipeline.default_index_config("CA")                       # the app's defaults for California, before the button
onoff = lambda v: "on" if v else "off"                           # noqa: E731
pd.DataFrame([
    ("Suppressed HIV county-years", SUPPRESSION_MODES[cfg.mode], SUPPRESSION_MODES[dflt.mode]),
    ("Index base year", cfg.base_year, dflt.base_year),
    ("Population-weight the regions", onoff(cfg.weighted), onoff(dflt.weighted)),
    ("Population source", POP_SOURCES[cfg.pop_source], POP_SOURCES[dflt.pop_source]),
    ("Population base year", cfg.pop_year_used, f"{dflt.pop_year_used} (follows the base year)"),
    ("Include forecast 2024 STI values", onoff(cfg.forecast_2024), onoff(dflt.forecast_2024)),
    ("2024 STI forecast", STI_FORECAST_METHODS[cfg.sti_forecast], STI_FORECAST_METHODS[dflt.sti_forecast]),
    ("Inference", INFERENCE[cfg.inference], INFERENCE[dflt.inference]),
    ("Index-performance forecast years", "-".join(map(str, cfg.eval_years)), "-".join(map(str, dflt.eval_years))),
], columns=["Setting in the app", "This manual's run", "App default (at start)"]).astype(str)
""")
    M.md(f"""
**Why each setting matters for what you read.**

- **Index base year ({base}).** It fixes what "1" means. A county's index is its rate divided by its region's average
  county rate in the base year, and a region's trend line is exactly 1 in {base}. Trend lines for 2008 or 2012 are
  read as "above or below the {base} level". Change the base year and every index, slope and interval changes.
  The index of an individual county is not 1 in {base} (Los Angeles County's HIV prevalence index is {la:.1f} in {base});
  only the region's average is.
- **CR2 inference.** A region has between {min(len(v) for v in c['run']['cfg'].regions.values())} and
  {max(len(v) for v in c['run']['cfg'].regions.values())} counties. Ordinary standard errors are too optimistic with so
  few groups; CR2 (cluster-robust, with Satterthwaite degrees of freedom) corrects that bias and uses a t
  distribution whose degrees of freedom say how much information a design has: here {F['df_min']:.1f} to
  {F['df_max']:.1f}, and below 4 in {F['n_df_lo']} of {F['n_designs']} designs (D-55). It does not guarantee 95%
  coverage. A simulation on this run's own designs (appendix, *Audit findings*, A20) found {F['cov_min']:.1%} to
  {F['cov_max']:.1%}.
- **Multiple imputation.** The alternative, *Exclude suppressed county-years*, drops the counties' 1-to-4-case years
  and keeps their zeros. Imputation keeps them with their uncertainty ({F['M']} filled-in versions, pooled by Rubin's
  rules; {F['n_imputed']} county-years were filled in). It carries the uncertainty about those counts into the intervals.
- **Unweighted.** Each county counts equally in its region's average. A weighted run lets large counties
  dominate, which is a different question.
- **Population source and base year.** With weighting off, the AtlasPlus-implied population aged 13+ in {c['run']['cfg'].pop_year_used}
  changes only the population-weighted variant of the **Index performance** check. It does not enter the regressions.
- **Mono County in R4.** The app's *Preset regions* button puts Mono County in R4 (the South). (The data release's
  default regions file has it in R3; app versions before D-71 used that file as it is.) It is one county of
  {F['n_counties']}, but with only {min(len(v) for v in c['run']['cfg'].regions.values())} counties in R4, the region's
  average moves with each.
""")
    M.md(f"""
**Restoring this run by its hash.** Every report ends with the run's 12-character **configuration hash**: this manual's
STI Index run is **{H}**. In the app, paste the hash into **Restore a run from its configuration hash** (bottom of the
left panel) and press **Fill in settings**: the state and every setting are filled in, ready for **Compute index**
(D-58). Three things to know:

1. It works on a computer that has the run's record in its `reports/` folder: the app reads the local archive only, so
   it works on a local copy, not on the live server, and only for runs built on that computer.
2. The same settings were archived on 2026-11-25 as run **3a9da21e9bdf**; that record is in the author's local
   archive and restores there. Re-running the same settings today gives **{H}**.
3. The hash covers the settings *and* a fingerprint of every data file (SHA-256 of its contents). A new data release
   gives a new hash even for identical settings, and so does a new app version whose record describes more (the
   two-way model added in D-60). The archived run predates both changes (D-59, D-60), which is why its settings give a
   new hash today.
""")
    M.check([
        (f"Why does the manual say 'relative to {base}' whenever an index appears?",
         f"Because the base year sets what an index of 1 means. A region's index is 1 in {base} by construction; the "
         "same data with another base year give different index values and different slopes."),
        ("You press **Compute index** and the header says 'Base year 2019; unweighted ...'. What did you miss?",
         f"The **Index base year** was left at the default 2019 instead of {base}. Set it to {base}, check "
         "**Population base year**, and press **Compute index** again."),
        ("The archived run of these settings is 3a9da21e9bdf but this manual's run is " + H + ". Do they differ in "
         "settings?",
         "No. The record behind the hash changed after the archived run (data fingerprints by content, D-59; the two-way "
         f"model recorded, D-60), so the same settings give {H} today. 3a9da21e9bdf identifies the archived run."),
        ("Why can't you restore a hash on the live app?",
         "Restoring reads the `reports/` archive on the computer running the app. The live server has no copy of "
         "your archive."),
    ])


def _mode_label(c) -> str:
    """The app's header label for the run's suppression mode ('Multiply impute (negative binomial, Rubin's rules)').
    # R: SUPPRESSION_MODES[[cfg$mode]]"""
    from stif.config import SUPPRESSION_MODES
    return SUPPRESSION_MODES[c["run"]["cfg"].mode]
