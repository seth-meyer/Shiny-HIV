"""
scripts/manual_pages/p08_forecasts.py -- page 8 of the manual: Forecasts (the Forecasts tab, D-69, D-70).

Concept part: what a one-year-ahead forecast is, the rolling-origin back-test (with a slider), the naive benchmark,
RMSE and skill, 95% intervals, why small counties are hard, and Ridge, LASSO and elastic net in plain words; a
back-test explorer (dropdown over the selected counties) and a practice cell that scores one county by hand.
Panels: Colour counties by, Forecasts, Model comparison, Coefficients, Spatial diagnostics, Specification comparison,
Forecast report. Everything is drawn from the cached forecast run (c["fctx"], configuration F["h_fc"]).

# R: a knitr child document: glmnet::cv.glmnet() back-test, yardstick::rmse() by county, spdep::moran.mc() on the errors.
"""
from __future__ import annotations

import numpy as np

from stif.config import MIN_TRAIN_YEARS, NAIVE

from .fig_forecasts import county_scores, scored_errors

GLOSSARY = [
    ("One-year-ahead forecast", "A prediction of next year's rate from years up to this one, nothing later."),
    ("Rolling origin", "Checking a forecaster by forecasting each past year using only the years before it, one year "
     "at a time, refitting every time (also: back-test)."),
    ("Back-test (rolling origin)", "Forecasting each past year using only earlier years, then comparing with what was "
     "published (stif/forecast.py, run_backtest)."),
    ("Naive forecast", "Next year equals the last published value (the benchmark every model has to beat)."),
    ("log(1 + rate)", "The scale the models work on: compresses large rates so that an error of 0.1 means (1 + rate) "
     "is about 10% off, whatever the size of the county; that is close to 10% of the rate itself only for rates well "
     "above 1 per 100,000."),
    ("RMSE (log)", "Typical forecast error on the log(1 + rate) scale: square the errors, average, take the square "
     "root; lower is better. exp(RMSE) - 1 restates it as a factor on (1 + rate), e.g. 0.14 -> about 15%; it is a "
     "rough guide, not a measured percentage error."),
    ("Skill", "1 - RMSE(model) / RMSE(naive). Above 0: the model beat last year's value; 0: a tie; below 0: it did "
     "worse."),
    ("Out-of-fold residual", "An error on a county-year that the model did not see when it was fitted (whole "
     "training years are held out in turn, in any order, so a held-out year can sit between training years). The "
     "95% interval is built from them."),
    ("95% forecast interval", "A range built from past out-of-fold errors, wider for smaller counties, designed to "
     "hold the published value in about 19 county-years of 20 (nominal 95%); the back-test reports how often it "
     "did."),
    ("Shrinkage (penalty)", "Pulling coefficients toward zero on purpose so that the model does not chase noise; "
     "the penalty strength is chosen by cross-validation."),
    ("Ridge", "Shrinks every coefficient a little; none becomes exactly zero."),
    ("LASSO", "Shrinks and sets some coefficients to exactly zero, so it picks a subset of inputs."),
    ("Elastic net", "A mix of Ridge and LASSO (the mix is chosen by cross-validation)."),
    ("Standardized coefficient", "A model weight per 1 standard deviation of its input, so that weights of "
     "different inputs can be compared; shrunk, and not an effect."),
    ("Training pool", "The counties the model learns from (all counties of the state, in the example): one model is "
     "fitted to all of them together."),
    ("Moran's I", "A measure of whether nearby counties have similar values: above 0 they do (clustered), near 0 "
     "there is no pattern, below 0 neighbours differ."),
    ("Hot spot (HH)", "A county that is high with high neighbours, and clearly so (permutation p < 0.05); LL is "
     "low with low neighbours; HL and LH are a high county among low ones and the reverse."),
]


def _facts(c: dict) -> dict:
    """Numbers the page's prose quotes, from the cached forecast run (never typed in).
    # R: a named list from the cached back-test"""
    ctx = c["fctx"]
    yt, f0 = ctx["year_t"], ctx["county"]
    models = ctx["models"]
    names = ctx["names"]
    e, sc = scored_errors(ctx), county_scores(ctx)
    pool_rmse = e.groupby("model")["err_log"].apply(lambda s: float(np.sqrt(np.mean(s ** 2))))
    la = e[e["fips"] == f0]
    pick = ctx["pick"] or models[0]
    a = ctx["actual"]
    a = a[(a["year"] >= ctx["bt"]["first_forecast"]) & (a["year"] <= yt) & a["rate"].notna()]
    cases = a.groupby("fips")["cases"].mean().reindex(sc.index).fillna(0)
    order = cases.sort_values().index
    third = len(order) // 3
    small, large = order[:third], order[-third:]
    beat = int((sc[pick] < sc[NAIVE]).sum())
    first = ctx["bt"]["first_forecast"]
    ypub = ctx["actual"][(ctx["actual"]["fips"] == f0)]
    fx = {
        "yt": yt, "nx": yt + 1, "county": names.get(f0, f0), "fips": f0, "pick": pick, "models": models,
        "first": first, "first_target": first - MIN_TRAIN_YEARS, "y0": int(ypub["year"].min()),
        "n_years": int(la[la["model"] == pick]["year"].nunique()),
        "la": {m: float(sc.at[f0, m]) for m in [*models, NAIVE]},
        "la_cover": float(la[la["model"] == pick]["covered"].mean()),
        "pool": {m: float(pool_rmse[m]) for m in [*models, NAIVE] if m in pool_rmse.index},
        "pool_n": len(sc), "beat": beat,
        "cover_pool": float(e[e["model"] == pick]["covered"].mean()),
        "n_scored": int(e[e["model"] == pick].shape[0]),
        "small": {"rmse": float(sc.loc[small, pick].median()), "naive": float(sc.loc[small, NAIVE].median()),
                  "cases_max": float(cases[small].max()), "n": len(small)},
        "large": {"rmse": float(sc.loc[large, pick].median()), "naive": float(sc.loc[large, NAIVE].median()),
                  "cases_min": float(cases[large].min()), "n": len(large)},
        "la_cases": float(cases.get(f0, np.nan)),
        "basket_names": ", ".join(names.get(f, f) for f in sorted(ctx["basket"], key=lambda x: names.get(x, x))),
    }
    fx["la_skill"] = 1 - fx["la"][pick] / fx["la"][NAIVE]
    fx["pool_skill"] = 1 - fx["pool"][pick] / fx["pool"][NAIVE]
    # the scored sample: forecasts the back-test made against those it could score (published targets only)
    p_ = ctx["bt"]["preds"]
    pm = p_[(p_["model"] == pick) & (p_["year"] >= first) & (p_["year"] <= yt) & p_["pred_log"].notna()]
    pc = pm.merge(ctx["actual"][["fips", "year", "rate", "population"]], on=["fips", "year"], how="left")
    fx["n_forecast"], fx["n_skipped"] = len(pc), int(pc["rate"].isna().sum())
    fx["pop_scored_med"] = float(pc.loc[pc["rate"].notna(), "population"].median())
    fx["pop_skipped_med"] = float(pc.loc[pc["rate"].isna(), "population"].median())
    n_m = fx["n_forecast"] - fx["n_skipped"] - fx["n_scored"]
    fx["masked_note"] = (f", and {n_m} because the naive forecast had no value to compare (every model is scored on "
                         "the same county-years)" if n_m > 0 else "")
    fx["la_pct"] = float(np.expm1(fx["la"][pick]))
    fx["la_pct_naive"] = float(np.expm1(fx["la"][NAIVE]))
    return fx


def build(M, F, c):
    """Append page 8, Forecasts: concept part, back-test explorer, practice cell and the seven panels.
    # R: purrr::walk(sections, \\(s) knitr::knit_child(s))"""
    ff, fm, fx = F["fc"], F["fc_moran"], _facts(c)
    nx, yt, cty, pick = fx["nx"], fx["yt"], fx["county"], fx["pick"]
    fcast, naive_f = float(ff["forecast"]), float(ff["naive_forecast"])
    ctxn = fx["la"]
    M.page(8, "Forecasts", f"""
The Forecasts tab predicts next year's county rate of HIV diagnoses, chlamydia, gonorrhea or P&S syphilis from earlier
years, with Ridge, LASSO and elastic net, and checks each model against what actually happened (a *rolling-origin
back-test*). This page first explains how a forecast is made and how it is checked, so that every number in the app
can be read; then it goes through the app's panels one by one.

**The California example ({F['h_fc']})**: target HIV diagnoses, the default covariates (chlamydia, gonorrhea, syphilis
at t-1), all three models ticked (the app ticks Ridge only by default), training pool all {ff['pool']} counties with
data, data through {yt} (so the forecast is for {nx}), the {ff['basket']} EHE counties selected ({fx['basket_names']}),
and {cty} in the comparison table. In the app: tick all three **Models**, press **Run forecasts**.

*A forecast is not a finding about causes.* The app describes how rates moved in the past and projects that pattern
one year ahead; it does not say why a rate will change, and HIV diagnoses are not incidence (they are people
diagnosed in a year, whenever they were infected).
""", source=f"Configuration {F['h_fc']}.")

    # ---- concept part -----------------------------------------------------------------------------------------------
    M.sub("How the forecasts are made and checked", f"""
**A one-year-ahead forecast.** Standing at the end of a year (say {yt}), the model is asked: *what will each county's
rate be next year ({nx})?* It may use only what was known at that time: the county's own rates in the previous five
years, and (in the default set-up) the other infections' rates in the last year. Nothing from {nx} or later goes in.


The models work on the **log(1 + rate)** scale. That scale squeezes large rates together, so that an error of 0.1 means
that (1 + rate) is about "10% off" whether the county has 3 or 30 cases per 100,000; for rates close to 0 that is not
10% of the rate itself. The
forecast is turned back into a rate per 100,000 before it is shown.

**The back-test: checking against the past, honestly.** A forecaster that is only judged on data it has already seen
looks better than it is. So the app plays the past forward. For each past year *T* (the *forecast year*) it fits the
models on years **before *T* only**, forecasts *T*, and then compares the forecast with the rate that was published
for *T*. Then it moves *T* one year later, refits, and repeats. This is called a **rolling origin** because the
"origin" (the last year of data used) rolls forward. 

In the example the first forecast year is {fx['first']}: the
data start in {fx['y0']}, a forecast needs five earlier years as inputs (so the first usable target
year is {fx['first_target']}) and the model needs {MIN_TRAIN_YEARS} target years to learn from ({fx['first_target']}-{fx['first'] - 1}).
Every county in the training pool is fitted **together** in one model; the chart below follows a single county only
to keep the picture readable.
""")
    M.md("""
**Try the slider.** Drag it from year to year. Dark blue dots are the county's years the model learned from; pale
dots are earlier years used only as inputs; grey crosses are later years the model had not seen yet. The orange
diamond is the forecast for the slider's year with its 95% interval; the black ring is the rate that was published for
that year. The title gives the forecast, the interval, the naive forecast (explained next) and the published value.
""")
    M.code('''# Rolling origin for one county: slide over the forecast year to see which years trained the model
# R: plotly::plot_ly() with a slider; each step is one refit on the years before the forecast year
from manual_pages.fig_forecasts import rolling_origin_figure
rolling_origin_figure(cache["fctx"])''')
    M.md(f"""
**What to notice.** In every step the forecast year is **after** all the years that trained the model: no step
"peeks". The model is refitted at every step (that is why the diamond's position moves), so a back-test is {fx['n_years']}
separate forecasts of {cty}, one per year from {fx['first']} to {yt}, each made with less data than the next. Only
years with a *published* rate are scored: a year that CDC suppressed or did not publish is skipped (the line is broken
there), because there is nothing to compare with.

**The naive benchmark: "next year = last year".** Any forecaster has to beat the simplest possible one, which repeats
the last published value (if last year is missing, the most recent year that is not). In the app it is the
dash-dot grey line and the **Naive (last value)** column. For HIV diagnoses, which change slowly in most counties, it
is hard to beat. For {cty} in {nx} it forecasts {naive_f:.1f} per 100,000 and {pick} forecasts {fcast:.1f}.

**RMSE: one number for "how far off".** For each scored county-year take the error (forecast minus published, both on
the log(1 + rate) scale), square it, average the squares and take the square root: the *root mean squared error*,
RMSE. It is a typical size of miss, in log units, and lower is better. Because of the log scale, exp(RMSE) - 1 turns it
into a factor on (1 + rate): for {cty}, {pick}'s RMSE of {ctxn[pick]:.3f} gives about {fx['la_pct']:.0%}, the naive
forecast's {ctxn[NAIVE]:.3f} about {fx['la_pct_naive']:.0%}. Read that as a rough size, not a measured percentage
error: it is on (1 + rate), not the rate; misses above and below the published value do not convert symmetrically;
and squaring gives large misses extra weight. (The app's verdict quotes the same figure.)

**Skill versus naive.** *Skill* = 1 - RMSE(model) / RMSE(naive). A skill above 0 means the model's typical miss is
smaller than the naive forecast's; 0 is a tie; negative means the model did worse than simply repeating last year.
{cty}: skill {fx['la_skill']:+.2f} for {pick}. Over the {fx['pool_n']} of the pool's {ff['pool']} counties that could be scored the skill is
{fx['pool_skill']:+.2f}: {pick} had a pool RMSE of {fx['pool'][pick]:.3f} and the naive forecast {fx['pool'][NAIVE]:.3f}.

**The 95% interval.** A forecast is a single best guess; the interval says how far off it has tended to be. The app
makes each model forecast the county-years it was trained on while holding out whole years in turn (5-fold
cross-validation by year, using only the years before the forecast year). The resulting errors, called
**out-of-fold residuals**, were never seen by the model that produced them. The folds are not in time order,
though: a held-out year can sit between training years, so these errors are closer to filling a gap than to
forecasting ahead, and they tend to be a little smaller than true one-year-ahead errors. The 2.5th and 97.5th percentiles of these errors, taken **within four groups of
counties by population size**, are added to the forecast on the log scale and the result is converted back to a rate
(never below 0). 

So an interval is not "the true rate is in here with 95% probability"; it is a **nominal** 95% range: built to hold
the published value about 95 times in 100 if past errors are a guide. How often it actually did is an empirical
question, and the back-test answers it: the published value fell inside the {pick} interval in
{fx['cover_pool']:.0%} of the {fx['n_scored']} scored county-years of the pool, and in {fx['la_cover']:.0%} of
{cty}'s {fx['n_years']} years. Each back-test interval was built only from years before the year it was scored on,
so that is a held-out check, though not a promise about next year.

**Which county-years are scored, and how the preferred model is chosen.** Only published values can be scored. Of the
{fx['n_forecast']} county-year forecasts {pick} made in the back-test, {fx['n_skipped']} could not be scored because
CDC suppressed or did not publish the value{fx['masked_note']}; the scored county-years are mostly larger counties (median population
aged 13+ {fx['pop_scored_med']:,.0f}, against {fx['pop_skipped_med']:,.0f} for the skipped ones). RMSE, skill and
coverage therefore describe the counties whose values are published; how the models do on the hidden small counts
is not measured. The **preferred model** (★) is the one of the models run with the lowest back-test RMSE for the
county (a model within 2% of the lowest that uses fewer inputs wins a tie; the training pool decides if the county
has fewer than 3 scored years). The naive forecast is a benchmark, never a candidate, so the preferred model can
lose to it. Because the same back-test picks the model and then reports its RMSE, skill and coverage, the preferred
model's numbers are slightly flattering; no separate held-out period checks them.

**Why forecasts of small counties are poor.** A county with few cases has a rate that jumps with chance alone: one more
person diagnosed can change the rate a lot, and last year's value is mostly noise. No model can predict that noise.


The chart below puts every county of the pool on one picture: the counties with fewer cases (left) have larger errors
(higher). Among the {fx['small']['n']} counties with the fewest cases (up to {fx['small']['cases_max']:.1f} diagnoses
a year on average) the median {pick} RMSE is {fx['small']['rmse']:.3f}; among the {fx['large']['n']} with the most
(at least {fx['large']['cases_min']:.1f} a year) it is {fx['large']['rmse']:.3f}. The intervals widen for small counties
for the same reason. Read a small county's interval, not its point forecast.
""")
    M.code('''# Back-test error against county size: every county of the pool, filled = the model, open = naive
# R: ggplot2::ggplot(d, aes(mean_cases, rmse, colour = model)) + geom_point() + scale_x_log10()
from manual_pages.fig_forecasts import small_county_figure
small_county_figure(cache["fctx"])''')
    M.md(f"""
**Hover** over a dot for the county's name, its RMSE and its average cases a year; the naive (open) dots sit close to
the model's (filled) dots for most counties, which is the same message as the skill above: the models add little to
last year's value for this infection. {fx['beat']} of {fx['pool_n']} counties have a lower {pick} RMSE than naive.

**Ridge, LASSO and elastic net, in plain words.** All three fit a weighted sum of the inputs (the county's rates in
the previous five years, the other infections last year, ...) to predict next year's log rate. An ordinary regression
picks the weights that fit the past best, and with many overlapping inputs it chases noise. These three add a
**penalty** that **shrinks** the weights toward zero, so the model trusts the data less and generalises better:

- **Ridge** shrinks all weights a little; none becomes exactly zero. Good when many inputs carry a small amount of
  information each (the five years of a county's own history do).
- **LASSO** shrinks harder and sets some weights to exactly zero: it *selects* a subset of the inputs.
- **Elastic net** is a mix of the two; the mix is chosen by the data.

The penalty's strength is chosen by cross-validation, again holding out whole years. The three models usually forecast
similarly; the rest of this page shows how to see that and how to compare them with the naive forecast.

### Back-test explorer
Choose a selected county from the dropdown. Grey/black: the published rate. Dotted coloured lines: each model's
rolling forecast with its 95% interval (nudged sideways a little so they do not overlap; hover for the real year);
dash-dot grey: the naive forecast; the diamonds are the forecast for {nx}. The title gives each model's back-test RMSE for
that county (years {fx['first']}-{yt}, published values only). The chart uses the cached forecasts; nothing is refitted.
""")
    M.code('''# Back-test explorer: published rates, every model's rolling forecast with its 95% interval, the naive forecast
# R: plotly::plot_ly() with updatemenus over the selected counties
from manual_pages.fig_forecasts import backtest_explorer
backtest_explorer(cache["fctx"])''')
    M.md(f"""
**How to use it.** Pick a large county first ({cty}): the forecasts hug the published line and the intervals are
narrow. Then pick a smaller county: its published line usually jumps more from year to year, and its intervals are wider.
Where the published line leaves the interval, that year was a surprise to the models. Look at *which direction* the
lines miss together: a drop in a year (published rate falls) shows up as every forecast, naive included, sitting above
it. That is the one-year-ahead limitation: no model can know what has not happened.
""")
    M.practice(
        f"Name a county and a model and the cell scores that county's back-test **by hand** from the cached forecasts "
        f"(the same scoring as the app's table): RMSE on the log scale for the model and for the naive forecast, the "
        f"skill, the next year's forecast with its interval, and what each means. Change `P8_COUNTY` to a small county "
        f"(for example Alpine County or Mono County) and watch the RMSE, the skill and the interval change. "
        f"`P8_DATA_THROUGH` moves the origin: leave it `None` for the cached run ({yt}).",
        '''# Practice: score one county's back-test by hand (published years only, as the app scores it)
# R: preds |> dplyr::inner_join(published, by = c("fips", "year")) |> dplyr::summarise(rmse = sqrt(mean(err^2)))
P8_COUNTY = "Los Angeles County"     # any county of the training pool (a name as in the maps)
P8_MODEL = "Ridge"                   # "Ridge", "LASSO" or "Elastic net"
P8_DATA_THROUGH = None               # None = the cached run's data-through year; or a year such as 2020

from stif.config import NAIVE
p8_ctx = cache["fctx"]
p8_fips = {v: k for k, v in NAMES.items()}[P8_COUNTY]
p8_yt = p8_ctx["year_t"] if P8_DATA_THROUGH is None else int(P8_DATA_THROUGH)
p8_pred, p8_act = p8_ctx["bt"]["preds"], p8_ctx["actual"]
p8_models = list(p8_pred["model"].unique())

# 1. the published rates of the county (a year with no published value is not scored)
p8_pub = p8_act.loc[(p8_act["fips"] == p8_fips) & p8_act["rate"].notna(), ["year", "rate"]]
# 2. the forecasts for years up to the data-through year, joined to the published rates
p8_d = p8_pred[(p8_pred["fips"] == p8_fips) & (p8_pred["year"] <= p8_yt)].merge(p8_pub, on="year")
# 3. error on the log(1 + rate) scale; keep the years every model forecast (the app's rule)
p8_d["err"] = p8_d["pred_log"] - np.log1p(p8_d["rate"])
p8_n = p8_d.groupby("year")["model"].nunique()
p8_d = p8_d[p8_d["year"].isin(p8_n[p8_n == len(p8_models)].index)]
p8_years = sorted(p8_d["year"].unique())
p8_all = sorted(p8_pred.loc[(p8_pred["fips"] == p8_fips) & (p8_pred["year"] <= p8_yt), "year"].unique())
p8_skipped = [y for y in p8_all if y not in p8_years]
p8_rmse = p8_d.groupby("model")["err"].apply(lambda e: float(np.sqrt((e ** 2).mean())))

if len(p8_years) == 0:
    print(f"{P8_COUNTY} has no scored back-test year up to {p8_yt}: nothing to compare (try a later data-through year).")
else:
    r_m, r_n = p8_rmse[P8_MODEL], p8_rmse[NAIVE]
    skill = 1 - r_m / r_n
    print(f"Scored years for {P8_COUNTY}: {p8_years[0]}-{p8_years[-1]} ({len(p8_years)} years; the model is refitted for each "
          f"and sees only earlier years)." + (f" Not scored (no published rate): {p8_skipped}." if p8_skipped else ""))
    print(f"{P8_MODEL}: RMSE {r_m:.3f} on the log scale (a factor of about {np.expm1(r_m):.0%} on 1 + rate).")
    print(f"Naive (last value): RMSE {r_n:.3f} (about {np.expm1(r_n):.0%} on 1 + rate).")
    print(f"Skill versus naive: {skill:+.2f}.", "The model beat the naive forecast in this county."
          if skill > 0.02 else "The two are within 2%: a tie." if abs(skill) <= 0.02 else
          "The model did worse than repeating last year. With so few years this can be chance, but it is the "
          "app's verdict: the naive forecast is the better guide for this county.")
    if len(p8_years) < 5:
        print(f"Only {len(p8_years)} scored years: treat this RMSE as rough.")
    # 4. next year's forecast with its interval, and the published value if there is one
    nxt = p8_pred[(p8_pred["fips"] == p8_fips) & (p8_pred["year"] == p8_yt + 1)].set_index("model")
    if len(nxt):
        m = nxt.loc[P8_MODEL]
        pub = p8_act[(p8_act["fips"] == p8_fips) & (p8_act["year"] == p8_yt + 1)]
        txt = f"Forecast for {p8_yt + 1} (data through {p8_yt}): {m['pred']:.1f} per 100,000, 95% interval {m['lo']:.1f} to {m['hi']:.1f}."
        if len(pub) and pd.notna(pub["rate"].iat[0]):
            r = pub["rate"].iat[0]
            txt += (f" The published {p8_yt + 1} rate is {r:.1f}: " + ("inside" if m["lo"] <= r <= m["hi"] else "OUTSIDE")
                    + f" the interval; the naive forecast was {nxt.loc[NAIVE, 'pred']:.1f}.")
        else:
            txt += f" There is no published {p8_yt + 1} rate to compare with."
        print(txt)
        print(f"The interval is {m['hi'] - m['lo']:.1f} per 100,000 wide: "
              + ("wide, so the point forecast is a rough guide only." if (m["hi"] - m["lo"]) > 0.5 * max(m["pred"], 1)
                 else "fairly narrow relative to the forecast."))
    # 5. check against the app's own table when the settings are the cached ones
    if p8_fips == p8_ctx["county"] and p8_yt == p8_ctx["year_t"]:
        t = p8_ctx["table"]
        col = [x for x in t.columns if x.startswith(P8_MODEL)][0]
        app = t.loc[t["Statistic"] == "County RMSE, log scale", col].iat[0]
        print(f"The app's Model comparison table shows {app} for {P8_MODEL}; this cell gives {r_m:.3f}.")''')
    M.check([
        (f"In the rolling-origin slider, what trains the forecast for {nx}?",
         f"Only years before {nx} (and, as inputs, the five years before each of those). The forecast year and later "
         f"years are never used; the model is refitted for every forecast year."),
        (f"{cty}'s {pick} skill is {fx['la_skill']:+.2f}. What does a negative skill say?",
         f"That over the {fx['n_years']} scored years {pick}'s typical error ({ctxn[pick]:.3f}) was larger than the "
         f"naive forecast's ({ctxn[NAIVE]:.3f}): carrying last year forward would have been closer on average."),
        ("Why is the 95% interval of a small county wider than that of a large county?",
         "Because the app builds the interval from past errors within four groups of counties by population, and small "
         "counties had larger errors: their rates jump with chance (a few cases)."),
        ("Is a 95% interval a 95% chance that next year's rate lies inside it?",
         f"No. It is built from past errors: in the back-test the published value was inside "
         f"{fx['cover_pool']:.0%} of the {pick} intervals of the pool. It describes how this method has performed, "
         "not a probability for one county."),
    ])

    # ---- panels -----------------------------------------------------------------------------------------------------
    M.panel(
        "Colour counties by",
        "the county map at the top of the tab, coloured by rate (or observation status, or local Moran cluster after "
        "a run); a click selects a county for the charts.",
        '''# The Forecasts map (forecast_tab.map), HIV diagnoses, in the data-through year, coloured by rate
# R: leaflet map of rates per 100,000
p8_yr = cache["fctx"]["year_t"]
p8_d = data.state_frame("CA", "exclude")
p8_d = p8_d[(p8_d["disease"] == "hiv_diagnoses") & (p8_d["year"] == p8_yr)].set_index("fips")
p8_fips = data.map_fips("CA", "hiv_diagnoses", p8_yr)
p8_hover = pd.Series({f: f"<b>{NAMES.get(f, f)}</b><br>{p8_d.loc[f, 'rate']:,.1f} per 100,000<br>status: "
                         f"{STATUS_LABEL[str(p8_d.loc[f, 'obs_status'])]}" if pd.notna(p8_d.loc[f, 'rate']) else
                         f"<b>{NAMES.get(f, f)}</b><br>status: {STATUS_LABEL[str(p8_d.loc[f, 'obs_status'])]}"
                      for f in p8_fips})
lock_zoom(figures.county_map("CA", p8_fips, z=p8_d["rate_used"], hover=p8_hover, colorbar="Rate per<br>100,000",
                             selected=cache["fctx"]["basket"]))''',
        "Darker blue = higher rate per 100,000 (the map is coloured by the rate used by the models, so a suppressed "
        "county is coloured by its bound only if a bound mode is chosen); grey = no published value that year; thick "
        "outlines = selected counties. The three colourings answer different questions: *Rate per 100,000* shows where "
        "the rate is high; *Observation status* shows where the data are published, zero, suppressed or missing (a "
        "county that is not published has less to forecast from); *Local Moran cluster (after a run)* shows where "
        "high or low rates sit next to similar neighbours (see Spatial diagnostics below). Maps have two zoom levels, "
        "**Base view** and **Zoom in 2×**; hover for values.",
        f"The {ff['basket']} outlined counties are California's EHE counties, the app's starting selection "
        f"({fx['basket_names']}). The selection decides which counties the charts below draw; it does not change how "
        f"the models are fitted (that is the **Training pool**: here all {ff['pool']} counties).",
        ["**Data through (the forecast is for the next year)** → latest year − 1 → the forecast year.",
         "**Colour counties by** → *Rate per 100,000* → *Observation status* or *Local Moran cluster (after a run)*.",
         "**EHE counties**, **PS21-2102 CBO counties**, **10 largest**, **All counties**, **Clear** → the selection."],
        [("FC-MAP-01", "state_frame obs_status == suppressed (HIV)", "{county}'s {year} HIV count was suppressed: "
          "between 1 and 4 cases.", "stif/suppression.py; D-03"),
         ("FC-MAP-02", "state_frame obs_status == not_available for the data-through year (HIV)", "{county} has no "
          "published {year} HIV value, so the map shows it grey; its next-year forecast still runs, from the earlier "
          "years that are published (the missing lag is filled in and flagged: imputed_inputs).",
          "forecast.design_matrix; stif/suppression.py; D-03"),
         ("FC-MAP-03", "selected county not in the training pool (forecast_tab.grid_note)", "{county} is selected "
          "(outlined) but outside the training pool, so the charts do not draw it.", "forecast_tab.grid_note")],
        [("Q-FC-05", "Does selecting counties change the forecasts?", "No. The selection decides which counties are "
          "drawn, tabulated and totalled; the models are fitted on the **Training pool**. Choosing *Selected counties "
          "only* as the pool does change the fit.", "FC-MAP-03")],
        "Methods M1 (data), M2 (status).",
        steps=["Open the **Forecasts** tab. Under **Data through (the forecast is for the next year)** set the year "
               "(the forecast is for the next one).",
               "Set **Colour counties by** to *Rate per 100,000*, *Observation status* or *Local Moran cluster (after "
               "a run)*.",
               "Click a county on the map to add it to the selection (click again to remove it), or press **EHE "
               "counties**, **PS21-2102 CBO counties**, **10 largest**, **All counties** or **Clear**.",
               "Choose the **Training pool** and **Models** at left and press **Run forecasts**; the charts below "
               "follow the selection."],
        can=["Show which counties have high rates, missing or suppressed data, or neighbours with similar rates.",
             "Choose the counties the charts, the basket total and the report show."],
        cannot=["Show a forecast: the map shows published rates for the data-through year, not predictions.",
                "Say that a grey county has a rate of zero: grey is *no published value*."],
        report=f"Forecasts for HIV diagnoses were made for the {ff['basket']} Ending the HIV Epidemic counties of "
               f"California from a model trained on all {ff['pool']} counties with data, using rates through {yt}.",
        check=[("A county is grey on the map. Can you conclude its rate is zero?",
                "No. Grey means no published value that year (suppressed, or not available); a published zero is "
                "drawn with the colour of the lowest rate.")])

    M.panel(
        "Forecasts",
        "the sub-tab of rolling one-year-ahead forecasts for each selected county, and the selection's "
        "population-weighted total.",
        ['''# The Forecasts sub-tab: one small chart per selected county (the model shown is Ridge)
# R: ggplot2 facets by county of published rates, rolling forecasts and the naive line
p8_ctx = cache["fctx"]
figures.forecast_grid(p8_ctx["bt"]["preds"], p8_ctx["actual"], p8_ctx["basket"], NAMES, "Ridge", p8_ctx["year_t"])''',
         '''# The population-weighted total of the selected counties
# R: dplyr::summarise(rate = weighted.mean(rate, pop)) by model and year
p8_ctx = cache["fctx"]
p8_tot = fc.basket_total(p8_ctx["bt"]["preds"], p8_ctx["actual"], p8_ctx["basket"])
figures.basket_fig(p8_tot, p8_ctx["models"], p8_ctx["year_t"], f"{len(p8_ctx['basket'])} selected counties: population-weighted total")'''],
        "Grey solid lines are published years (dashed across suppressed years); coloured dotted lines are each "
        "year's forecast made with earlier years only; the diamond is next year's forecast; dash-dot grey is the "
        "naive last value (D-42). Shaded bars (or whiskers) are 95% intervals. The second chart is the same for the "
        "selection as a whole: its rate is summed cases over summed population, and its forecast is the "
        "population-weighted mean of the county forecasts. A county's chart is a small-multiple of exactly what the "
        "Back-test explorer above draws.",
        f"For {cty} the {ff['pick']} forecast for {nx} was {ff['forecast']} per 100,000 (95% interval "
        f"{ff['interval']}); the published {nx} rate is {ff['actual']}. The naive forecast was {ff['naive_forecast']}. "
        f"The two forecasts are within {abs(float(ff['forecast']) - float(ff['naive_forecast'])):.1f} per 100,000 "
        f"of each other and miss the published value by similar amounts: a one-year-ahead forecast projects the "
        f"past and cannot anticipate a change that has not yet shown up in the data.",
        ["**Infection to forecast** → HIV diagnoses; **Models** → Ridge.",
         "**Infection covariates (t-1)**, **Interaction terms**, **Neighbouring-county covariates**, **Neighbours**, "
         "**Training pool** → the specification (D-06, D-08, D-09, D-10).",
         "**Model shown in the charts** → Ridge."],
        [("FC-FCST-01", "selected county not in the training pool (forecast_tab.grid_note)", "{county} is outside the "
          "training pool or has no data, so it is not forecast.", "forecast_tab.grid_note"),
         ("FC-FCST-02", "backtest_errors: covered == False (published rate outside [lo, hi])", "The published {year} "
          "rate for {county} ({rate}) fell outside the 95% interval ({lo} to {hi}); about 1 county-year in 20 is "
          "expected to, so judge by how often it happens, not by one miss.", "forecast.backtest_errors; M3"),
         ("FC-FCST-03", "county mean cases per year < 10 over the scored years (threshold proposed here)", "{county} "
          "averages {cases} diagnoses a year, so one diagnosis moves its rate a lot; its forecast is dominated by "
          "chance. Read the interval, not the point forecast.", "forecast.size_conditional_quantiles; M3"),
         ("FC-FCST-04", "preds.imputed_inputs == True for the county-year", "{county}'s forecast for {year} used a "
          "filled-in value for at least one missing earlier year (suppressed or not published); treat it with "
          "extra caution.", "forecast.run_backtest (imputed_inputs); M3"),
         ("FC-FCST-05", "preds.bound_inputs == True for the county-year", "{county}'s {year} forecast used last year's "
          "suppressed count at a bound (1 or 4 cases), not a published value (a bound mode only).",
          "forecast.design_matrix (bound_inputs); D-03")],
        [("Q-FC-06", "Why is the interval for my small county so wide?", "{county} averages {cases} diagnoses a year, "
          "so one diagnosis moves its rate a lot; its forecast is dominated by chance. Read the interval, not the "
          "point forecast.", "FC-FCST-03"),
         ("Q-FC-07", "The published value is outside the interval. Is the model wrong?", "The published {year} rate "
          "for {county} ({rate}) fell outside the 95% interval ({lo} to {hi}); about 1 county-year in 20 is expected "
          "to, so judge by how often it happens, not by one miss.", "FC-FCST-02")],
        "Rolling origin, penalised regressions on log(1 + rate), intervals from out-of-fold residuals by county size. "
        "Methods M3.",
        steps=["Run the forecasts (**Run forecasts**), then open the **Forecasts** sub-tab.",
               "Choose **Model shown in the charts** (Ridge, LASSO or Elastic net) to redraw the grid.",
               "Hover over a diamond for the next-year forecast and its interval, and over a dotted point for a "
               "past year's forecast.",
               "Read the lower chart for the selection as a whole."],
        can=[f"Show how a model's one-year-ahead forecasts would have compared with the published rates in each of "
             f"{fx['first']}-{yt}.",
             "Give a range for next year's rate built to hold the published value about 19 times in 20 (nominal 95%), "
             "with the back-test's own coverage beside it."],
        cannot=["Explain why a rate changes: nothing in the forecast models the reason.",
                "Promise next year's value: the interval is built from past errors and small counties' errors are large.",
                "Forecast a county outside the training pool or without data."],
        report=f"Using data through {yt}, the {ff['pick']} model forecast {ff['forecast']} HIV diagnoses per 100,000 for "
               f"{cty} in {nx} (95% interval {ff['interval']}); the published rate was {ff['actual']}.",
        check=[(f"For {cty} the naive forecast ({ff['naive_forecast']}) and the {ff['pick']} forecast ({ff['forecast']}) "
                f"are almost the same. What does that suggest?",
                "That the model, for this county, is essentially repeating last year's value: its inputs (the county's "
                "own recent history) say the same thing. Look at the back-test before preferring either.")])

    M.panel(
        "Model comparison",
        f"a table for one county ({cty} here): each model's forecast, actuals, back-test errors, fit and "
        "coefficients, with the naive benchmark, and a verdict naming the preferred model.",
        ['''# The Model comparison table for one county (forecast_tab.summary); the star marks the preferred model
# R: knitr::kable() of the long table
p8_ctx = cache["fctx"]
p8_ctx["table"]''',
         '''# The verdict the app prints under the table
# R: cat(reason)
print(cache["fctx"]["reason"].replace("**", ""))'''],
        "The preferred model has the lowest back-test RMSE for the county (log scale); ★ marks it. The verdict says "
        "whether it beats the naive last-value forecast. Sections: *Forecast* (the next-year forecast with interval, "
        "the published value if it exists, and last year's forecast and miss); *Back-test* (years scored, RMSE, mean "
        "absolute error per 100,000, interval coverage, and the pool's RMSE); *Fit* (penalty strength, how many "
        "coefficients are not zero, cross-validated RMSE, in-sample R²); *Coefficients*.",
        f"{ff['reason'].replace('**', '')} In other words, for {cty} simply carrying last year forward did better than "
        f"any model over the {fx['n_years']} back-test years: RMSE {ctxn[NAIVE]:.3f} for the naive forecast against "
        f"{ctxn['Ridge']:.3f}, {ctxn['LASSO']:.3f} and {ctxn['Elastic net']:.3f} for Ridge, LASSO and elastic net.",
        ["**County for the comparison table** → the first selected county.",
         "**Data through** → moves the back-test window."],
        [("FC-CMP-01", "forecast.choose_model: scores[pick] >= naive", "For {county}, the preferred model ({model}) "
          "does not beat repeating last year's value (RMSE {rmse} against {naive_rmse}).", "stif/forecast.py "
          "choose_model; D-24"),
         ("FC-CMP-02", "county back-test years < 3 (MIN_COUNTY_BACKTEST)", "{county} has too few back-test years, so "
          "the model was chosen on the training pool's error.", "forecast.choose_model; D-24"),
         ("FC-CMP-03", "summary_table: County 95% interval coverage < 0.90 (threshold proposed here)", "The 95% "
          "intervals covered only {coverage} of {county}'s back-test years; treat them as too narrow.",
          "forecast.summary_table"),
         ("FC-CMP-04", "skill = 1 - RMSE(model)/RMSE(naive) < 0 for the county (summary_table)", "{model}'s skill "
          "against the naive forecast for {county} is {skill}: its typical miss was larger than carrying last year "
          "forward over {n} scored years.", "forecast.summary_table; M3"),
         ("FC-CMP-05", "always (summary_table: Years back-tested)", "{county}'s RMSE averages {n} yearly errors, and "
          "RMSEs within 2% of the best are treated as ties (the model with fewer non-zero coefficients is chosen); "
          "a difference of a few hundredths is not evidence.", "forecast.choose_model; TIE_TOLERANCE; D-24"),
         ("FC-CMP-06", "pool RMSE(model) >= pool RMSE(naive) (summary_table: Pool RMSE)", "Across the whole training "
          "pool the model's typical miss ({rmse}) is not smaller than the naive forecast's ({naive_rmse}).",
          "forecast.summary_table; M3")],
        [("Q-FC-01", "Which model should I use?", "For {county}, the preferred model ({model}) does not beat "
          "repeating last year's value (RMSE {rmse} against {naive_rmse}).", "FC-CMP-01"),
         ("Q-FC-08", "The verdict says the naive forecast beat the model. Is the model broken?", "No. For {county}, the "
          "preferred model ({model}) does not beat repeating last year's value (RMSE {rmse} against {naive_rmse}); "
          "that is a statement about this infection, county and period, not an error in the fit. Rates that change "
          "slowly are hard to beat with last year's value.", "FC-CMP-01, FC-CMP-05"),
         ("Q-FC-09", "What does an RMSE of 0.14 mean?", "{county}'s RMSE averages {n} yearly errors on the log(1 + "
          "rate) scale; exp(RMSE) - 1, about 15%, is a rough factor on (1 + rate), not a measured percentage miss. "
          "Compare with the naive RMSE, not with zero.", "FC-CMP-05")],
        "Model choice: lowest county RMSE, ties within 2% to the sparser model (D-24). Methods M3.",
        after=f"""
**What "the naive forecast beat the models for {cty}" means, and does not mean.**

- It *means*: over the {fx['n_years']} years {fx['first']}-{yt}, a forecast that just repeated each year's value
  from the year before was closer to {cty}'s published rates (RMSE {ctxn[NAIVE]:.3f}) than any of the three models
  (RMSE {min(ctxn[m] for m in fx['models']):.3f} to {max(ctxn[m] for m in fx['models']):.3f}). A likely reason, not
  something the table proves: {cty}'s rate moved slowly enough that last year's value was a very good guess,
  while the models fit one set of weights to all {ff['pool']} counties of the pool and so pull its
  forecast toward a typical county's pattern. For next year the two forecasts are close ({ff['forecast']} against
  {ff['naive_forecast']}), and both missed the published {ff['actual']} by a similar amount.
- It does **not** mean: that the models are useless in general (over the pool {fx['pick']}'s RMSE is
  {fx['pool'][fx['pick']]:.3f} against {fx['pool'][NAIVE]:.3f} for naive, and {fx['beat']} of {fx['pool_n']} counties
  show a lower model RMSE than naive), that the naive forecast will win next year, or that last year's value is a good
  forecast for every county. {fx['n_years']} yearly errors are few: a single surprising year can reverse a ranking, which is why
  the app calls RMSEs within 2% a tie.
- It also does **not** mean the interval is wrong: {cty}'s {fx['la_cover']:.0%} coverage and the pool's
  {fx['cover_pool']:.0%} are what to judge intervals by.

The practical reading: for a stable large county, treat the model forecast and "same as last year" as the same answer,
and put weight on the interval.
""",
        check=[(f"The verdict names {pick} as preferred but also says it does not beat the naive forecast. Is that a contradiction?",
                "No. 'Preferred' means the best of the models run; the naive forecast is a benchmark outside that "
                "choice. The verdict reports both so that you can see whether the best model adds anything."),
               (f"Two models' county RMSEs are {ctxn['Ridge']:.3f} and {ctxn['Elastic net']:.3f}. Is the first clearly better?",
                f"No. The app counts RMSEs within 2% of the best as a tie; with {fx['n_years']} yearly errors, a difference of "
                f"{abs(ctxn['Elastic net'] - ctxn['Ridge']):.3f} is not evidence.")],
        report=f"For {cty}, the {fx['n_years']}-year rolling back-test ({fx['first']}-{yt}) gave a log-scale RMSE of "
               f"{ctxn[pick]:.3f} for {pick} and {ctxn[NAIVE]:.3f} for the naive last-value forecast (skill "
               f"{fx['la_skill']:+.2f}); the naive forecast was the better guide.")

    M.panel(
        "Coefficients",
        "standardized coefficients of each model trained through the data-through year (the ones that make next "
        "year's forecast).",
        ['''# forecast_tab.coefs: one bar chart per model, blue positive, orange negative
# R: ggplot2::geom_col() of the coefficients, one facet per model
from plotly.subplots import make_subplots
p8_ctx = cache["fctx"]
p8_c = p8_ctx["bt"]["coefs"]
p8_c = p8_c[p8_c["year"] == p8_ctx["year_t"] + 1]
p8_order = p8_c.groupby("feature")["coef"].apply(lambda s: s.abs().max()).sort_values().index.tolist()
p8_models = [m for m in p8_ctx["models"] if (p8_c["model"] == m).any()]
p8_fig = make_subplots(rows=1, cols=len(p8_models), subplot_titles=p8_models, shared_yaxes=True)
for i, m in enumerate(p8_models):
    cm = p8_c[p8_c["model"] == m].set_index("feature").reindex(p8_order)
    p8_fig.add_trace(go.Bar(x=cm["coef"], y=p8_order, orientation="h", showlegend=False,
                            marker_color=np.where(cm["coef"] > 0, "#2a78d6", "#eb6834").tolist()), 1, i + 1)
p8_fig.update_layout(height=22 * len(p8_order) + 90, margin=dict(l=10, r=10, t=40, b=10))
p8_fig''',
         '''# Coefficient explorer: pick the forecast year to see how the weights move as the origin rolls forward
# R: ggplot2 facet by forecast year of the same bars
from manual_pages.fig_forecasts import coef_explorer
coef_explorer(cache["fctx"])'''],
        "Longer bars weigh more in the forecast. 'suppressed/missing' terms are indicators for missing lags; × terms "
        "are interactions; W· terms are neighbour lags. Blue is a positive weight (a higher value of that input "
        "goes with a higher forecast), orange a negative one. The second chart has a dropdown over the forecast "
        "year: the same bars for the model fitted on the years before it. A bar that is missing is exactly zero (LASSO "
        "and elastic net set some weights to zero; Ridge does not).",
        (f"In every model the {F['coef_own']} largest coefficients are the county's own past HIV rates and their "
         "missing-value indicators; the STI terms (chlamydia, gonorrhea, syphilis last year) come after, each well "
         "below the largest HIV lag. The forecast is driven by the county's own recent history." if F["coef_own"] >= 3 else
         "An STI term is among the three largest coefficients in at least one model."),
        [],
        [("FC-COEF-01", "always", "These coefficients describe what the forecast uses; they are shrunk and "
          "standardized, not effects.", "Methods M8"),
         ("FC-COEF-02", "n_nonzero < n_features for LASSO or elastic net (fits.n_nonzero)", "{model} set {k} of {n} "
          "coefficients to exactly zero. A zero means the forecast does not use that term, not that the term is "
          "unrelated to HIV.", "forecast.run_backtest (fits); M3"),
         ("FC-COEF-03", "the largest |coef| of each model is an own-lag term", "The forecast rests on the county's "
          "own recent rates; the other infections add little to it.", "forecast.run_backtest (coefs); M3"),
         ("FC-COEF-04", "a feature name ends in 'suppressed/missing'", "This term flags a missing earlier year; its "
          "coefficient adjusts the forecast for the filled-in value and says nothing about HIV itself.",
          "forecast.Prep (missing indicators); M3")],
        [("Q-FC-02", "Does a big chlamydia coefficient mean chlamydia drives HIV?", "No. These coefficients describe "
          "what the forecast uses; they are shrunk and standardized, not effects.", "FC-COEF-01"),
         ("Q-FC-10", "LASSO gave gonorrhea a zero. Does gonorrhea not matter for HIV?", "No. {model} set {k} of {n} "
          "coefficients to exactly zero. A zero means the forecast does not use that term, not that the term is "
          "unrelated to HIV; a neighbouring input carrying the same information may have taken its place.",
          "FC-COEF-02"),
         ("Q-FC-11", "Why are the county's own HIV rates the biggest bars?", "The forecast rests on the county's own "
          "recent rates; the other infections add little to it. A county's HIV rate this year is mostly last year's "
          "rate plus change.", "FC-COEF-03")],
        "Methods M3, *Estimators*.",
        after=f"""
**Reading the bars: shrunk and standardized, not effects.** Two adjustments make these numbers different from the
regression slopes in a paper.

- **Standardized**: every input is rescaled to have mean 0 and standard deviation 1 before fitting, so a coefficient
  is the change in the forecast (log scale) per one standard deviation of that input, which lets you compare an HIV
  lag with a chlamydia rate. It is not "per extra case".
- **Shrunk**: the penalty pulls every coefficient toward zero on purpose. The bars are therefore smaller than an
  ordinary regression would give, and when two inputs say nearly the same thing (the county's HIV rate in t-1 and t-2),
  the model shares the weight between them in an arbitrary-looking way. Do not read one bar in isolation.

**Why the county's own HIV lags dominate.** Counties with a high HIV rate this year nearly always had a high rate last
year, and a low county stays low: a county's own past is the best single predictor of its next value. The STI terms
carry some information about the same persistent county differences, but once the HIV lags are in the model most of
that is already accounted for. In the example, the {F['coef_own']} biggest coefficients in every model are HIV lags
(and the indicators for missing HIV lags); chlamydia and syphilis last year come next. A chlamydia bar of the size
shown says "the forecast leans on it a little", not "chlamydia moves HIV".
""",
        steps=["Run the forecasts, then open the **Coefficients** sub-tab.",
               "The chart shows the models trained through the **Data through (the forecast is for the next year)** "
               "year; move that slider to see other years.",
               "Compare the lengths of the bars between inputs inside one model, and between models for one input."],
        can=["Show which inputs the forecast uses most, in comparable units.",
             "Show whether LASSO or elastic net dropped an input (a missing bar)."],
        cannot=["Estimate the effect of an input on HIV: the weights are shrunk and the inputs are correlated.",
                "Rank the importance of two overlapping inputs reliably (the penalty splits their weight)."],
        report="In all three penalised models the largest standardized coefficients belonged to the county's own "
               "previous HIV rates; the STI terms had smaller weights. (Coefficients are shrunk and standardized and "
               "are not effect estimates.)",
        check=[("A bar for 'HIV t-1 suppressed/missing' is negative. Is a suppressed count linked to lower HIV?",
                "No. That input flags that last year's value was missing and was filled in; its weight just adjusts "
                "the forecast for the filled-in value."),
               ("Ridge shows a small bar for every input; LASSO has some bars missing. Why?",
                "Ridge shrinks but never reaches zero; LASSO sets some coefficients to exactly zero, so the model "
                "uses only a subset of inputs.")])

    li = c["fctx"]["lisa"]
    lc = li["cluster"].value_counts()
    ncl = {k: int(lc.get(k, 0)) for k in ("HH", "LL", "HL", "LH", "n.s.")}
    M.panel(
        "Spatial diagnostics",
        "global Moran's I by year for the log rates and for the forecast errors, and the local Moran cluster map.",
        ['''# Global Moran's I by year: blue = log rates, orange = forecast errors; outlined points have p < 0.05
# R: spdep::moran.mc() by year
figures.moran_fig(*cache["fctx"]["moran"])''',
         '''# Local Moran clusters, data through year (colour the Forecasts map by 'Local Moran cluster' in the app)
# R: spdep::localmoran_perm() quadrants where p < 0.05
category_map(cache["fctx"]["lisa"].set_index("fips")["cluster"], LISA_COLORS, LISA_LABEL)'''],
        "Moran's I above 0 means nearby counties have similar values; outlined points have permutation p < 0.05. "
        "Blue is the rates, orange the forecast errors. On the map, HH (red) is a high county with high neighbours. "
        "Moran's I in plain words: line up every county's value against the average of its neighbours' values. If "
        "high goes with high and low with low, I is above 0 (the values are *clustered*); if there is no "
        "relationship it is near 0 (about −1/(n−1), a little below zero); if neighbours tend to differ (a high county "
        "next to low ones) it is below 0. The **p** value is how often shuffling the counties at random gives an I as "
        "large: below 0.05, the pattern is unlikely to be chance. 'Rates' tell you where HIV is concentrated; "
        "'errors' tell you whether the model misses in the same direction in neighbouring counties.",
        f"In {yt} log HIV-diagnosis rates cluster (I = {fm['I']:.3f}, p = {fm['p']:.3f}), but the forecast errors do "
        f"not (I = {fm['rI']:.3f}, p = {fm['rp']:.3f}); errors cluster in {fm['n_resid_sig']} of "
        f"{fm['n_resid']} years. Hot spots (HH): {F['fc_hh']}. The local map classifies counties as HH "
        f"({ncl['HH']}), LL ({ncl['LL']}), LH ({ncl['LH']}) and HL ({ncl['HL']}); {ncl['n.s.']} counties show no "
        f"clear pattern.",
        ["**Neighbours** → *Contiguity (Census county adjacency)* → or k nearest / inverse distance (**k nearest** 5, "
         "**Band, km** 100); **Neighbours may be in other states** → on (D-09)."],
        [("FC-SPAT-01", "residual Moran: p_sim < 0.05", "Forecast errors are spatially clustered in {year} (Moran's I "
          "{I}, p {p}); adding neighbour lags may help.", "forecast.residual_moran; D-09"),
         ("FC-SPAT-02", "lisa cluster == HH", "{county} is a hot spot: a high value surrounded by high values.",
          "spatial.local_morans; D-09"),
         ("FC-SPAT-03", "moran_by_year: p_sim < 0.05 and I > 0 for the log rates", "In {year} nearby counties have "
          "similar HIV rates (Moran's I {I}, p {p}): the rate is geographically clustered.",
          "forecast.moran_by_year; M4"),
         ("FC-SPAT-04", "lisa cluster in (LL, LH, HL)", "{county} is {a low county among low ones | a low county "
          "among high ones | a high county among low ones}; a spatial outlier is a candidate for a closer look, not a "
          "finding.", "spatial.local_morans; M4"),
         ("FC-SPAT-05", "moran_by_year: n < 10 counties with published values that year", "Few counties have a "
          "published rate in {year}, so Moran's I is unstable.", "spatial.morans_i; M4")],
        [("Q-FC-03", "Should I add neighbouring-county covariates?", "Forecast errors are spatially clustered in "
          "{year} (Moran's I {I}, p {p}); adding neighbour lags may help.", "FC-SPAT-01"),
         ("Q-FC-12", "What does Moran's I of the forecast errors tell me?", "If I is near 0 and p is large, the model's "
          "misses are not geographically patterned; if p < 0.05, neighbouring counties are missed in the same "
          "direction and neighbour lags may help.", "FC-SPAT-01"),
         ("Q-FC-13", "Is a hot spot a county with a problem?", "{county} is a hot spot: a high value surrounded by "
          "high values. That is a description of where rates sit relative to neighbours, not a finding about causes "
          "or quality of care.", "FC-SPAT-02")],
        "Permutation inference (499 draws). Methods M4.",
        after=f"""
**Rates versus forecast errors.** Two different questions are asked of the same statistic. *Rates*: is HIV
concentrated geographically? In {yt}, yes (I = {fm['I']:.2f}, p = {fm['p']:.3f}): counties with high HIV diagnosis rates
tend to have neighbours with high rates. *Forecast errors*: does the model miss in the same direction in neighbouring
counties? Here, no in {yt} (I = {fm['rI']:.2f}, p = {fm['rp']:.2f}), and in {fm['n_resid_sig']} of {fm['n_resid']} years
overall. 

If errors were clustered, a county's miss would tell you something about its neighbours' misses, and the
neighbour-lag covariates (**Neighbouring-county covariates**) would be worth adding. Here the model's own-history inputs
seem already to have absorbed the geographic pattern in the rates.

**The local map (LISA).** For each county the app compares its value with the average of its neighbours'. **HH**: high
county, high neighbours; **LL**: low, low; **LH**: a low county among high ones; **HL**: a high county among low ones.
A county gets a label only if the permutation p-value is below 0.05; otherwise it is *n.s.* (not significantly
different from a random arrangement), and a county with no neighbours in the set is shown as such. With {ff['pool']} counties and
a local test for each, a few labels will be chance. 

Hot spots here: {F['fc_hh']}. Counties are *not* graded:
a hot spot says only that high values sit together.
""",
        steps=["Run the forecasts, then open the **Spatial diagnostics** sub-tab.",
               "Read the blue line (rates) and the orange line (forecast errors); outlined points have p < 0.05.",
               "Set **Colour counties by** to *Local Moran cluster (after a run)* to see the cluster map above the tabs.",
               "Change **Neighbours** (and **k nearest**, **Band, km**, **Neighbours may be in other states**) to test "
               "whether the answer depends on the definition of a neighbour."],
        can=["Say whether high-rate counties sit next to other high-rate counties.",
             "Say whether the model's misses are geographically patterned."],
        cannot=["Say why a cluster exists, or that a county in a cluster has a worse programme.",
                "Replace local knowledge: a LISA label is one test per county, with a pseudo p-value from 499 shuffles."],
        report=f"HIV diagnosis rates were spatially clustered in {yt} (global Moran's I = {fm['I']:.2f}, permutation "
               f"p = {fm['p']:.3f}, contiguity weights); forecast errors were not (I = {fm['rI']:.2f}, "
               f"p = {fm['rp']:.2f}).",
        check=[(f"Moran's I of the forecast errors is {fm['rI']:.2f} with p = {fm['rp']:.2f}. What does that say about neighbour lags?",
                "That the model's misses are not clustered, so there is no sign that adding neighbouring-county "
                "covariates would improve the forecast."),
               ("A county is labelled LH. What is it?",
                "A low-value county whose neighbours are high, with p < 0.05: a spatial outlier. It is not a hot spot.")])

    ab = F["ab"]
    own, sti, nv = ab[0], ab[1], ab[-1]
    M.panel(
        "Specification comparison",
        "**Compare specifications** fits nested specifications with one model on the same county-years: own lags "
        "only, then each added block, then the naive forecast.",
        ['''# The nested specifications on the same county-years: RMSE, error in rates, interval coverage, skill
# R: purrr::map_dfr(specs, \\(s) cv_backtest(s))
cache["fctx"]["ablation"]''',
         '''# The bar chart of RMSE by specification (lower is better)
# R: ggplot2::geom_col()
figures.bars(cache["fctx"]["ablation"], "RMSE (log)", "Specification", "Back-test RMSE by specification (lower is better)")'''],
        "Lower RMSE is better; *Skill vs naive* above 0 beats the last-value forecast. Each row refits the model with "
        "one more block of inputs and scores it on the **same county-years**, so rows are comparable. A block that "
        "lowers the RMSE helps the forecast; one that does not, doesn't.",
        "In this run " + "; ".join(f"{s}: RMSE {r:.3f}, skill {k:+.3f}" for s, r, k in ab) + ". Adding the STI "
        "covariates does not lower the error, and neither specification beats the naive forecast over the pool.",
        ["**Model** → Ridge; the 'full' specification is the one set at left."],
        [("FC-SPEC-01", "compare_specs: Skill vs naive <= 0 for the full specification", "The full specification "
          "does not beat the naive forecast over the training pool.", "forecast.compare_specs"),
         ("FC-SPEC-02", "compare_specs: RMSE(spec with block) >= RMSE(spec without)", "Adding {block} did not improve "
          "the back-test.", "forecast.compare_specs"),
         ("FC-SPEC-03", "compare_specs: RMSE(+ STI covariates) >= RMSE(own lags only) while STI Index slopes are "
          "clear (res results: ci excludes 0)", "The STI covariates add nothing to the forecast although some STI "
          "Index slopes are clear: association (compare counties) and prediction (beat last year's own HIV rate) "
          "answer different questions.", "forecast.compare_specs; sti_index.summary_facts; M6")],
        [("Q-FC-04", "Do STI covariates help the HIV forecast?", "Adding {block} did not improve the back-test.",
          "FC-SPEC-02"),
         ("Q-FC-14", "The STI Index slopes are clear, but STI covariates do not improve the forecast. Which is right?",
          "Both. The STI covariates add nothing to the forecast although some STI Index slopes are clear: association "
          "(compare counties) and prediction (beat last year's own HIV rate) answer different questions.",
          "FC-SPEC-03")],
        "Methods M3, *Intervals, benchmark and model choice*.",
        after=f"""
**Reading the table.** *Own lags only* uses the county's own five previous HIV rates ({own[1]:.3f} RMSE).
*+ STI covariates* adds chlamydia, gonorrhea and syphilis at t-1 ({sti[1]:.3f}). *Naive (last value)* is the
benchmark ({nv[1]:.3f}). A lower RMSE is a better forecast. Adding the STI covariates did **not** lower the error:
{sti[1]:.3f} is slightly higher than {own[1]:.3f}, a difference far inside the noise of the back-test. Neither model
beats naive over the pool (skill {own[2]:+.3f} and {sti[2]:+.3f}).

**Prediction is not association: why this is not a contradiction.** On the STI Index pages, {F['n_sig']} of
{F['n_designs']} designs had a slope whose 95% interval excluded zero: counties with a higher STI index than the region's
other counties in the same year tended to have a higher HIV index. And here adding the same STIs to the forecast adds nothing. Both are true because
the two analyses ask different questions.

- An *association* asks: do counties (or regions) with higher STI indexes also have higher HIV indexes, in the same
  year? The answer can be yes even if the reason is only that the same places are high in both (large urban counties,
  say).
- A *forecast* asks: given what we already know, **does the STI information improve the guess for next year**? The
  county's own HIV rates for the last five years already carry what makes it a high-HIV county; if STI rates are high
  there because of the same persistent difference, they have little *new* to say. They only help if they change
  *before* HIV does, in a way the HIV history cannot show.
- So the finding "STI covariates did not lower the error" says the STIs add no forecasting information beyond the HIV
  history in this data; it does not say that STIs and HIV are unrelated, nor (the other way) that STIs *explain* HIV in
  the regressions. It also does not mean the regressions are wrong.

**What to take from it.** Use the Specification comparison to decide what *inputs a forecast needs*, not to judge
whether two infections go together.
""",
        steps=["Run the forecasts, then open the **Specification comparison** sub-tab.",
               "Choose **Model** (Ridge, LASSO or Elastic net); the 'full' specification is the one set at left.",
               "Press **Compare specifications** and wait for the table and bars (a refit per specification).",
               "Compare RMSE and *Skill vs naive* between rows; add blocks (interactions, neighbour lags) at left to "
               "get more rows."],
        can=["Say whether an added block of inputs lowered the back-test error on the same county-years.",
             "Say whether any specification beat the naive forecast."],
        cannot=["Say whether two infections are associated: that is the STI Index regressions' question.",
                "Say that an input that did not help in California will not help elsewhere or for another infection."],
        report=f"In a rolling back-test over {fx['first']}-{yt}, {own[0].lower()} gave a log-scale RMSE of {own[1]:.3f} "
               f"and adding STI covariates {sti[1]:.3f}, against {nv[1]:.3f} for the naive last-value forecast; the "
               f"STI covariates did not improve the forecast.",
        check=[("Adding STI covariates did not lower the RMSE. Does that show STIs are unrelated to HIV?",
                "No. It shows they add no forecasting information beyond the county's own HIV history. Association "
                "(the STI Index regressions) and prediction (this panel) answer different questions."),
               ("Why compare specifications on 'the same county-years'?",
                "Because a specification that drops hard county-years would look better for free; the comparison keeps "
                "to the county-years every row can forecast.")])

    M.panel(
        "Forecast report",
        "the forecast PDF with selectable sections, Report Assets and reproduction code (Python and R).",
        '''# The sections you can choose for the forecast report
# R: names(reports$ML_SECTION_LABELS)
from stif import reports
pd.DataFrame({"Section": list(reports.ML_SECTION_LABELS.values())})''',
        "The PDF always carries the configuration record; tick the other sections.",
        f"A report of this run is configuration {F['h_fc']}. It also records the STI Index regions of the session "
        "(D-15).",
        ["Section checkboxes; **Include the mathematical appendix**; **Build PDF report**, **Report Assets (.zip)**, "
         "**Download reproduction code (.zip)**, **Download parquet_data.zip**."],
        [("RPT-FC-01", "always (record.config_hash)", "This forecast report is configuration {config_hash}; paste it "
          "into Restore a run from its configuration hash to get the same settings back.", "D-58"),
         ("RPT-FC-02", "record.report_sections != all sections", "This report holds only the ticked sections; its "
          "hash is the same for any choice of sections.", "reports.NOT_HASHED; D-46")],
        [("Q-RPT-06", "How do I get my exact forecast run back?", "This forecast report is configuration "
          "{config_hash}; paste it into Restore a run from its configuration hash to get the same settings back.",
          "RPT-FC-01")],
        "Records: `stif/records.py` ml_record.",
        steps=["Run the forecasts, then open the **Report** sub-tab.",
               "Tick the sections you want (**All sections** / **None** are not here; tick each) and, if wanted, "
               "**Include the mathematical appendix**.",
               "Press **Build PDF report**, or **Report Assets (.zip)** for the Quarto source, figures and numeric tables.",
               "For re-running outside the app, press **Download reproduction code (.zip)** and "
               "**Download parquet_data.zip**."],
        can=["Record the state, counties, model specification, evaluation period and configuration hash with the results.",
             "Let a collaborator re-run the same forecasts: the record in the PDF lists every setting (the hash restores "
             "them only from your own local `reports/` archive, D-58)."],
        cannot=["Say that the settings were sensible: the hash identifies a configuration, it does not validate it.",
                "Restore a run on another computer from the hash alone: share the PDF (its record is inside)."],
        report=f"The forecasts are reproducible from configuration {F['h_fc']} (settings and data fingerprints), "
               "archived with the report.",
        check=[("Two reports differ only in which sections were ticked. Same hash?",
                "Yes. The hash covers the settings and data, not the choice of report sections (D-46).")])
