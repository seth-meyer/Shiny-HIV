"""
scripts/manual_pages/p06_index_association.py -- manual page 6, "STI Index II: do HIV and STI indexes move together?":
the Regressions sub-tab (slopes and intervals, county scatter, pooled OLS), the two-way fixed-effects table and the
robustness table, with a concept section on what a slope means (including its translation into rates per 100,000), two
interactive panes (a design explorer and a year-effects versus county-and-year dumbbell) and a practice cell (D-69, D-70).

# R: source() of an .Rmd child that appends chunks; the regressions are lm(y ~ x + factor(year)) with
#    clubSandwich::coef_test(vcov = "CR2")
"""
from __future__ import annotations

from manual_pages.common import low

GLOSSARY = [
    ("Design", "One combination of region, HIV measure and STI: 24 in all. Each has its own regression."),
    ("Demeaned", "A value minus the region's average for that year. On the scatter plots both indexes are demeaned, so "
     "0 means 'the same as the region's average county that year'."),
    ("Between-county / within-county", "Between: how counties differ from each other (a county with lasting high STI "
     "and high HIV). Within: how one county changes over time. County and year effects use only the within part."),
    ("Leave-one-out (county)", "Re-fitting the slope with one county removed, for each county in turn, to see whether "
     "one county carries the result."),
    ("Multiple comparisons", "With many tests, some intervals exclude zero by chance alone: at 5%, one test in 20 on "
     "average even when nothing is going on."),
    ("Imputation share (mi_lambda)", "The part of a slope's uncertainty that comes from the suppressed HIV counts having "
     "been imputed rather than seen."),
    ("Index point", "One unit of an index: the region's base-year mean rate. Per 100,000 it is that mean."),
    ("Slope (rates)", "Multiply a slope by the HIV base mean and divide by the STI base mean to get cases per 100,000 "
     "of HIV for each extra case per 100,000 of the STI."),
]


def build(M, F, c):
    """Append page 6 to the manual M from the facts F and the cache c.
    # R: build <- function(M, F, c) {...}"""
    from manual_pages.fig_index_association import (PER, clearest, design_name, design_table)

    res, cfg = c["run"]["res"], c["run"]["cfg"]
    b, h = F["base"], F["h_ix"]
    t = design_table(res)
    t = t[t["slope"].notna()]
    r = clearest(res)
    nm = design_name(res, r)
    reg = cfg.region_label(r["region"])
    hl, sl = {"hiv_diagnoses": "HIV diagnoses", "hiv_prevalence": "HIV prevalence"}[r["hiv"]], low(
        {"chlamydia": "Chlamydia", "gonorrhea": "Gonorrhea", "syphilis": "Syphilis"}[r["sti"]])
    lo_r, hi_r = (PER * r[k] * r["base_hiv"] / r["base_sti"] for k in ("ci_l", "ci_u"))
    chance = F["n_designs"] * 0.05
    pc_ = c["pooled_res"]["coefs"]
    pcl = pc_[(pc_["term"] == "slope") & (pc_["hiv"] == r["hiv"]) & (pc_["sti"] == r["sti"])
              & (pc_["region"] == r["region"])]
    pooled = float(pcl["est"].iat[0]) if len(pcl) else float("nan")
    nm_loo = r["loo_county"]
    n_loo_flip = int(((t["loo_min"] < 0) & (t["loo_max"] > 0)).sum())

    M.page(6, "STI Index II: do HIV and STI indexes move together?",
           "Page 5 built the indexes. This page asks one question of them, again and again: in a region, do counties "
           "whose STI index is higher also have a higher HIV index? It covers the **Regressions** sub-tab (slopes and "
           "intervals, county scatter, pooled OLS) and the two tables below it (county-and-year effects, robustness). "
           f"Every number is California, indexes relative to **{b}**. The app describes association. It never "
           "estimates the effect of an STI on HIV.",
           source=f"Configuration {h}.")

    # ---------------------------------------------------------------------------------------------------------------
    M.sub("What the regression asks",
          f"""**A design.** The app runs one small regression for each combination of **region** ({F['n_regions']}),
**HIV measure** (diagnoses, prevalence) and **STI** (chlamydia, gonorrhea, syphilis): {F['n_designs']} **designs**.
Each design uses the county-years of one region, 2008-2024 in the main sample.

**What is compared: counties in the same year.** The regression has *year fixed effects*. In plain words: for each
year, the region's average is subtracted from every county's index, for both HIV and the STI. What is left is "how far
above or below the region's average county this county was that year". The year's shared ups and downs (a statewide
rise in chlamydia, say) are removed before anything is compared. The scatter plots below show exactly these differences.

**The unit is an index point.** Both variables are indexes relative to {b}: one index point is the region's {b} mean
rate. A slope of {r['slope']:.2f} (the clearest design below) therefore means: a county whose STI index is one point
higher than its region's other counties that year tends to have an HIV index {r['slope']:.2f} points higher.

**From index points to rates.** One STI index point is the region's {b} mean STI rate; one HIV index point is the
region's {b} mean HIV rate (per 100,000). So

> HIV rate difference per {PER} extra STI cases per 100,000 = {PER} x slope x (base HIV rate / base STI rate).

*Worked example, the clearest design* ({nm}). The slope is {r['slope']:.2f}. In {reg} in {b} the mean HIV
{hl[4:]} rate was {r['base_hiv']:.1f} per 100,000 and the mean {sl} rate {r['base_sti']:.1f} per 100,000. So {PER}
more {sl} cases per 100,000 goes with an HIV {hl[4:]} rate **{r['rate_diff']:.1f} per 100,000 higher** (interval
{lo_r:.1f} to {hi_r:.1f}). It is a difference between counties, not what would happen to one county if its STI rate
rose.

**Reading the interval, partial R² and the many comparisons.**

- A 95% interval that **excludes zero** means chance alone is an unlikely explanation for a slope this far from zero
  (D-55). It does not say the slope is large or important.
- **Partial R²** is the share of the HIV index's differences between counties (within a year) that the STI index
  accounts for: {r['r2_partial']:.0%} for the clearest design.
- With {F['n_designs']} designs, about {chance:.1f} would exclude zero by chance alone even if there were no association at
  all ({F['n_designs']} x 0.05; that expectation holds however the designs overlap). {F['n_sig']} of {F['n_designs']}
  exclude zero here. That is not a test: the designs overlap (they share counties, years and each region's HIV series), so their tests are not independent, and how many exclude zero by chance depends on how they depend on each other. Without a model of that dependence, the count
  only shows that so many by chance has a probability of at most {F['markov']:.0%}. Holm's correction for the
  {F['n_designs']} designs, valid however they overlap, leaves {F['holm']} of the {F['n_sig']}. Read the pattern across
  designs, not one interval picked out.""")

    # ---------------------------------------------------------------------------------------------------------------
    M.md("**Pane 1: the design explorer.** Pick any of the designs from the dropdown. The points are county-years (HIV "
         "and STI indexes as differences from the region's average that year; ringed points had a suppressed HIV count "
         "that was imputed). The black line is the slope. The title gives the slope, its 95% interval, the number of "
         f"counties, the partial R² and the county-and-year slope (next sections). It opens on the clearest design ({nm}).")
    M.code('''# Design explorer: choose a region, HIV measure and STI from the dropdown; points are county-years, the line is the slope
# R: plotly::plot_ly(...) with updatemenus; the slope is lm(y ~ 0 + x) on the demeaned values
from manual_pages.fig_index_association import design_explorer
design_explorer(res)''')
    M.callout("How to use it",
              "Try a design whose interval includes zero (the app marks these in the slopes chart below) and look at the "
              "cloud: a few far-out points or a wide spread explain the wide interval. Then try the same STI for the "
              "other HIV measure.")

    # ---------------------------------------------------------------------------------------------------------------
    M.panel(
        "Regressions: Slopes and intervals",
        f"for each region, HIV measure and STI ({F['n_designs']} designs), the slope of the county HIV index on the county "
        "STI index with year fixed effects and its 95% interval; Table 2 below.",
        ["figures.coef_fig(res)", '''# Table 2 (si.table2): slope [95% interval] and partial R² per design
# R: lm(y ~ x + factor(year)) per design; clubSandwich::coef_test(fit, vcov = "CR2", cluster = county)
si.table2(res)'''],
        "A dot right of zero is a positive slope; the bar is the 95% interval. Year fixed effects compare each county "
        "with the region's other counties **in the same year**. An interval that does not cross zero is unlikely to "
        "come from chance alone. An empty grey circle marks a design with no estimate. Intervals use CR2: standard "
        "errors that allow each county's own years to be related and are corrected for having few counties (a region "
        f"has as few as {F['smallest'][1]}). Each interval has its own degrees of freedom (in the app and the report, in a "
        "table beside Table 2), from "
        f"{F['df_min']:.1f} to {F['df_max']:.1f} here: the lower they are, the less information the interval rests "
        "on.",
        f"All {F['n_positive']} of {F['n_designs']} slopes are positive, and {F['n_sig']} intervals exclude zero: "
        f"{F['n_sig_hiv_diagnoses']} of {F['n_hiv_diagnoses']} for HIV diagnoses, {F['n_sig_hiv_prevalence']} of "
        f"{F['n_hiv_prevalence']} for prevalence. The clearest is {F['ex_sig']}; in rates, {PER} more {sl} cases per "
        f"100,000 goes with an {hl} rate {r['rate_diff']:.1f} per 100,000 higher. \n\nA large slope can still be "
        f"uncertain: {F['ex_null']}. About {chance:.1f} of {F['n_designs']} intervals would exclude zero by chance alone, but "
        f"the designs overlap, so the {F['n_sig']} is not a test; after Holm's correction for the {F['n_designs']} "
        f"designs, {F['holm']} remain{'s' if F['holm'] == 1 else ''}. \n\nImputation: {F['M']} completed datasets stand in for the "
        f"{F['n_imputed']} suppressed county-years. The share of a slope's uncertainty that comes from imputing "
        f"(*mi_lambda*) is at most {F['max_lambda']}; where it is large, the suppressed counts matter to the answer. "
        f"Relative to {b}, all of this is about differences between counties within a year.",
        ["**Inference** → *CR2, Satterthwaite df* (D-55) → *Wild cluster bootstrap (WCB)* or *Choose by placebo test "
         "(slower)*; these two apply only when suppressed HIV county-years are excluded or entered at a bound.",
         "**Bootstrap draws**, **Placebo shuffles per design** → 9,999, 200 → precision of WCB and the placebo test.",
         "The radio buttons above the chart → *Slopes and intervals* or *County scatter*."],
        [("IDX-REG-01", "results: ci_l > 0 (main sample)", "In {region}, counties with a higher {sti} index than the "
          "region's other counties in the same year also had a higher HIV {measure} index, more than chance alone "
          "would explain.", "stif/sti_index.py regressions; stif/inference.py; D-55"),
         ("IDX-REG-02", "results: ci_u < 0", "In {region}, counties with a higher {sti} index than the region's other "
          "counties in the same year had a lower HIV {measure} index, more than chance alone would explain.",
          "stif/inference.py; D-55"),
         ("IDX-REG-03", "results: ci_l <= 0 <= ci_u", "In {region}, the data cannot tell a positive from a negative "
          "association between the {sti} index and the HIV {measure} index (95% interval {ci_l} to {ci_u}).",
          "stif/inference.py; D-55"),
         ("IDX-REG-04", "res['missing'] row for the design (sti_index.missing_cells)", "No estimate for HIV {measure} "
          "on {sti} in {region}: {reason}.", "sti_index.missing_cells; D-34"),
         ("IDX-REG-05", "results: mi_lambda > 0.5 (threshold proposed here)", "More than half of the uncertainty in "
          "this slope comes from the suppressed counts that were imputed ({mi_lambda}).",
          "sti_index.pool_results; D-44"),
         ("IDX-REG-06", "input inference in {WCB, placebo} and mode == impute", "The wild cluster bootstrap and the "
          "placebo test apply only when suppressed HIV county-years are excluded or entered at a bound (left "
          "sidebar). Under multiple imputation the run uses CR2 with Rubin's rules.", "index_tab.WCB_NOTE; D-55"),
         ("IDX-REG-07", "**needs new field**: the same design's slope under mode exclude (an imputed run does not keep "
          "the exclude-mode regressions); sign differs", "Excluding the suppressed county-years instead of imputing "
          "them flips the sign of this slope; the result depends on how suppression is handled.", "D-44"),
         ("IDX-REG-08", "**needs new field**: the same design's slope with the other weighting (a run fits one "
          "weighting; only the predictive check computes both); sign differs", "Weighting counties by population "
          "flips the sign of this slope; large and small counties tell different stories here.", "D-13"),
         ("IDX-REG-09", "count of designs with ci_l > 0 or ci_u < 0 (summary_facts n_sig) compared with 0.05 x n_designs "
          "(multiple comparisons)", "{n_sig} of {n_designs} intervals exclude zero; about {chance} would by chance "
          "alone, but the designs overlap, and how many exclude zero by chance depends on how they depend on each "
          "other, so the count is not a test ({n_holm} remain after "
          "Holm's correction). Read the pattern across designs, not a single interval.",
          "sti_index.summary_facts; manual page 6"),
         ("IDX-REG-10", f"results: 3 <= counties < {F['k']} (the manual's small-region line, k = {F['k']}; as IDX-RGN-03)", "This slope "
          "comes from only {counties} counties, so its interval is wide and its degrees of freedom small; do not "
          "lean on it.", "stif/inference.py; D-31; D-69"),
         ("IDX-REG-11", "results: slope, base rates of region_index (year = base year)", "In {region}, {per} more "
          "{sti} cases per 100,000 goes with an HIV {measure} rate {rate_diff} per 100,000 higher: {per} x slope x "
          "base HIV rate / base STI rate, rates relative to {base_year}.", "sti_index.region_index; manual page 6"),
         ("IDX-REG-12", "results: df < 4 (CR2 Satterthwaite; threshold from Pustejovsky and Tipton 2018)",
          "In {region}, the interval for HIV {measure} on {sti} has {df} degrees of freedom: it rests on little "
          "information. {county} holds {share} of the region's within-year variation in the {sti} index, so the "
          "interval mostly reflects that county's residuals. Report the df with the interval, and the slope "
          "without {county} beside it (Regressions, leave-one-county-out).",
          "stif/inference.py cr2_inference; table2_df_num; D-80")],
        [("Q-IDX-06", "Is the HIV-STI link in my region significant?", "In {region}, counties with a higher {sti} "
          "index than the region's other counties in the same year also had a higher HIV {measure} index, more than "
          "chance alone would explain. The index describes change relative to {base_year}. It does not measure the "
          "effect of funding or policy.", "IDX-REG-01, IDX-TRD-01"),
         ("Q-IDX-07", "Does this mean STIs cause HIV here?", "No. The index describes change relative to {base_year}. "
          "It does not measure the effect of funding or policy. In {region}, the data cannot tell a positive from a "
          "negative association between the {sti} index and the HIV {measure} index (95% interval {ci_l} to {ci_u}).",
          "IDX-TRD-01, IDX-REG-03"),
         ("Q-IDX-08", "Why can't I pick the wild bootstrap?", "The wild cluster bootstrap and the placebo test apply "
          "only when suppressed HIV county-years are excluded or entered at a bound (left sidebar). Under multiple "
          "imputation the run uses CR2 with Rubin's rules.", "IDX-REG-06"),
         ("Q-IDX-61", "What does the slope mean in cases per 100,000?", "Slopes are in index points, so multiply by the "
          "region's base HIV rate and divide by its base STI rate: {per} more {sti} cases per 100,000 goes with an HIV "
          "{measure} rate {rate_diff} per 100,000 higher, relative to {base_year}. It is a difference between "
          "counties, not an effect. Slopes from different regions are in different units (each region's own base "
          "rates), so compare their sizes only after converting each to rates this way.", "IDX-REG-11"),
         ("Q-IDX-62", "Several of my intervals exclude zero; is that real or luck?", "{n_sig} of {n_designs} intervals "
          "exclude zero; about {chance} would by chance alone, but the designs overlap, and how many exclude zero by "
          "chance depends on how they depend on each other, so the count is not a test ({n_holm} after Holm's correction). Read the pattern across designs, not a single "
          "interval.", "IDX-REG-09"),
         ("Q-IDX-63", "Why is my interval so wide?", "Its degrees of freedom are {df}. They are small when the "
          "region has few counties ({counties} here) or when one county holds most of the variation in the STI index "
          "(rule IDX-REG-12): the t distribution then has heavier tails and the interval widens.",
          "IDX-REG-10"),
         ("Q-IDX-64", "What does the imputation share mean?", "More than half of the uncertainty in a slope comes from "
          "the suppressed counts that were imputed when mi_lambda exceeds 0.5; below that, the suppressed counts "
          "matter less than the sampling variation across counties.", "IDX-REG-05")],
        "OLS (WLS when weighted) of w_HIV on w_STI with year fixed effects, county-clustered CR2 with Satterthwaite "
        "df; under imputation Rubin's rules with Barnard-Rubin df (mi_lambda = between-imputation share of the total "
        "variance). Partial R² = (sum x~y~)^2 / (sum x~^2 sum y~^2). Methods M6 and M2.",
        steps=["Run the index (**Compute index**), then open the **Regressions** sub-tab.",
               "Leave the radio button on *Slopes and intervals*: the chart and Table 2 appear.",
               "Find a design: rows are the HIV measure and STI, colours the regions. Read the dot and its bar.",
               "To change how the interval is built, change **Inference** in the left panel and press **Compute index** again."],
        can=["Say which designs show counties with a higher STI index also having a higher HIV index, within a region and year.",
             "Say how sure the data are of the direction (does the interval exclude zero?).",
             f"Translate a slope into rates per 100,000 using the region's {b} means."],
        cannot=["Say the STI caused or led to the HIV difference, or that lowering one STI would lower HIV.",
                "Say anything about one county's change over time: this compares counties in the same year (see the "
                "county-and-year section for change).",
                f"Treat {F['n_sig']} intervals as {F['n_sig']} independent confirmations: designs in a region share "
                "the same HIV series, and the three STIs move together."],
        report=f"Relative to {b}, in {reg}, county-years with a higher {sl} index than the region's other counties in the "
               f"same year had a higher HIV {hl[4:]} index (slope {r['slope']:.2f}, 95% CR2 interval {r['ci_l']:.2f} to "
               f"{r['ci_u']:.2f}; {int(r['counties'])} counties); {F['n_sig']} of {F['n_designs']} regional designs had "
               "intervals excluding zero"
               + (f" (the 2024 STI values are forecasts; over {F['alt_sample']}, with published STI values only, "
                  f"{F['alt_n_sig']} of {F['n_designs']}, and the slopes change by a median of {F['chg24_med']:.3f}, "
                  f"at most {F['chg24_max']:.3f})" if F.get("alt_sample") else "")
               + ". These are associations, not effects.",
        check=[(f"{nm} has slope {r['slope']:.2f}, 95% interval [{r['ci_l']:.2f}, {r['ci_u']:.2f}]. What does "
                f"{r['slope']:.2f} mean?",
                f"A county whose {sl} index is one point (one {reg} {b} mean {sl} rate) above the region's other "
                f"counties that year tends to have an HIV {hl[4:]} index {r['slope']:.2f} points above theirs. It "
                "describes counties side by side, not what happens when one county's rate rises."),
               ("A design has a large slope but an interval that includes zero. Can you conclude a positive "
                "association?",
                f"No: the data cannot tell a positive from a negative association. California example: {F['ex_null']}."),
               (f"{F['n_sig']} of {F['n_designs']} intervals exclude zero. How many would by chance alone?",
                f"About {chance:.1f} ({F['n_designs']} x 5%) on average, however the designs overlap. But the designs "
                "overlap, and how many exclude zero by chance depends on how they depend on each other, so the "
                "count is not a test: at most it says that so many by "
                f"chance has a probability of no more than {F['markov']:.0%}. Holm's correction, valid under any "
                f"overlap, leaves {F['holm']}. Report all {F['n_designs']}.")])

    # ---------------------------------------------------------------------------------------------------------------
    M.panel(
        "Regressions: County scatter",
        "each county-year as a point, both indexes as differences from the region's mean that year, with the "
        "regression line; rows are the STIs, columns the regions (HIV diagnoses shown).",
        "figures.scatter_fig(res, 'hiv_diagnoses')",
        "Points right of zero had a higher STI index than their region's average that year; points above zero a "
        "higher HIV index. The black line is the slope from the panel above. Dark-ringed points are imputed "
        "county-years; hollow points are 2024 (STI value forecast).",
        f"Points that line up from lower left to upper right are the positive slopes above. Where a few large "
        f"counties sit far from the cloud, they pull the line; the robustness table below names them (most often "
        f"{F['infl']}). The design explorer above shows the same points one design at a time. The points sit on the "
        f"index scale of {b}: a point at +2 on the horizontal axis is a county two region-mean-rates above its region's "
        f"average that year.",
        ["Radio buttons → *HIV prevalence* or *HIV diagnoses*.",
         "**Years shown** → all years → hides years without moving the line, which stays the all-years slope (D-49)."],
        [("IDX-SCT-01", "input scatter_years narrower than the main sample (scatter_span is not None)", "Only "
          "{first_year}-{last_year} are shown; the line is still the slope estimated on all years.",
          "index_tab.scatter_note; D-49"),
         ("IDX-SCT-02", "point (fips, hiv, year) in res['imputed_keys']", "This county-year's HIV count was "
          "suppressed and imputed; the point shows the mean of the imputations.", "figures.scatter_fig; D-44")],
        [("Q-IDX-09", "Why don't the points match the line when I hide years?", "Only {first_year}-{last_year} are "
          "shown; the line is still the slope estimated on all years.", "IDX-SCT-01")],
        "By Frisch-Waugh-Lovell, the slope through the demeaned points equals the regression slope exactly (D-41). "
        "Methods M6.",
        steps=["Open **Regressions** and choose *County scatter*.", "Choose *HIV diagnoses* or *HIV prevalence*.",
               "Move **Years shown** to hide early or late years (the line does not move).",
               "Hover a point for its county and year."],
        can=["See whether the slope comes from the whole cloud or from a few points.",
             "Spot a county that is far from the others in every year (a long horizontal run of points)."],
        cannot=["Read the line as passing through typical levels: both axes are differences from the year's regional "
                "average, so the line goes through the origin by construction.",
                "Compare points across regions: each panel has its own region's average."],
        report=f"Figure X plots, for each region, county-year HIV indexes against STI indexes as differences from the "
               f"region's mean that year (indexes relative to {b}); the line is the year-effects slope.",
        check=[("Why does the line always pass through the middle of the plot?",
                "Both variables are differences from the region's average that year, so the average point is (0, 0)."),
               ("A ringed point sits far above the line. What do you know about it?",
                "Its HIV count was suppressed (1-4 cases) and imputed; the point shows the mean of the imputations.")])

    # ---------------------------------------------------------------------------------------------------------------
    M.panel(
        "Pooled OLS by region",
        "under the scatter, **Run Pooled OLS** fits one line per region, HIV measure and STI on the county-years in "
        "the slider's window, with no year effects; scatter plots and tables.",
        ["figures.pooled_scatter_fig(cache['pooled_res'], 'hiv_diagnoses')",
         '''# Slopes summary, HIV diagnoses (G, C, S order)
# R: lm(y ~ x) per design on county-years; clubSandwich CR2 by county
po.table_num(cache['pooled_res'], 'summary', 'hiv_diagnoses').display()'''],
        "Each panel shows the county-years on the index scale with the fitted line α + βx. Without year effects the "
        "slope also uses how the regional averages moved together over time. In words: the year-effects slope asks "
        "'is a county with a higher STI index than the region's other counties that year also higher in HIV?'. The pooled slope adds "
        "'in years when the whole region's STI index was high, was its HIV index high too?'. That addition is the "
        "change over time in the regional averages.",
        f"Over {F['pool_years']} ({F['h_pool']}), {F['pool_sig']} of {F['pool_n']} pooled slopes have intervals that "
        f"exclude zero, and {F['pool_same']} of {F['pool_n']} share the sign of the year-effects slope. For the clearest "
        f"design ({nm}) the pooled slope is {pooled:.2f} against {r['slope']:.2f} with year effects (relative to {b}).",
        ["**Years shown** (the scatter slider) → the window; move it, then press **Run Pooled OLS**.",
         "**Show the pooled OLS scatter plots** → off → on draws the figure."],
        [("IDX-POOL-01", "pooled coefs (term slope): ci_l > 0", "Pooling {region}'s county-years over "
          "{first_year}-{last_year}, county-years with a higher {sti} index had a higher HIV {measure} index; unlike "
          "the year-effects slope, this one also uses change over time.", "stif/pooled_ols.py; D-53"),
         ("IDX-POOL-02", "sign(pooled slope) != sign(results.slope)", "In {region}, the pooled slope and the "
          "year-effects slope disagree in sign: the regional averages over time move differently from the county "
          "differences within a year.", "Methods M10; D-53")],
        [("Q-IDX-10", "Why is the pooled slope different from Table 2?", "Pooling {region}'s county-years over "
          "{first_year}-{last_year}, county-years with a higher {sti} index had a higher HIV {measure} index; unlike "
          "the year-effects slope, this one also uses change over time.", "IDX-POOL-01")],
        "Pooled slope = exact weighted mix of the within-year and between-year slopes; CR2 by county. Methods M10.",
        steps=["Open **Regressions**, choose *County scatter*, set **Years shown** to the window you want.",
               "Press **Run Pooled OLS**.", "Switch on **Show the pooled OLS scatter plots** for the figure; tables are below it."],
        can=["Say whether regional STI and HIV averages moved together over the window as well as counties differing "
             "within a year.", "See whether the two slopes agree in sign (they usually do when the pattern is steady)."],
        cannot=["Treat the pooled slope as an effect: it mixes between-county and over-time movement.",
                "Compare it directly with Table 2 without remembering the extra over-time part."],
        report=f"Pooling county-years over {F['pool_years']} without year effects, {F['pool_sig']} of {F['pool_n']} slopes "
               f"excluded zero and {F['pool_same']} of {F['pool_n']} agreed in sign with the year-effects slopes.",
        check=[("Pooled and year-effects slopes disagree in sign. What does it suggest?",
                "The regional averages over time move differently from the county differences within a year."),
               ("Which part of the pooled slope is absent from the year-effects slope?",
                "How the regional yearly averages moved together over time.")])

    # ---------------------------------------------------------------------------------------------------------------
    M.md("**Pane 2: year effects or county and year effects?** For every design the dot is the year-effects slope "
         "(counties compared within the same year) and the diamond the county-and-year slope (each county compared "
         "with itself over time, net of the year's shared shifts). Bars are 95% intervals; filled marks exclude zero. "
         "Use the buttons for HIV diagnoses or HIV prevalence.")
    M.code('''# Dumbbell: year-effects slope (dot) against county-and-year slope (diamond) for every design
# R: ggplot2::geom_pointrange(position = position_dodge(0.4)) + facet_wrap(~ hiv)
from manual_pages.fig_index_association import dumbbell
dumbbell(res)''')

    M.panel(
        "Two-way fixed effects: county and year",
        "a second table under Table 2: the same 24 designs with county **and** year fixed effects, shown with every "
        "run (D-60).",
        '''# R: lm(y ~ x + factor(year) + factor(county)); clubSandwich::coef_test(vcov = "CR2")
si.table2(res, "results_twfe")''',
        "County effects remove every lasting difference between counties, so the slope asks only whether a county's "
        "HIV index rose in the years its STI index rose, relative to the region that year. Two kinds of "
        "association are being separated. **Between counties**: some counties have both a high STI index and a high "
        "HIV index year after year (large urban counties, for example). **Within a county**: a county's HIV index "
        "moves up and down with its own STI index. The year-effects slope mixes both; the county-and-year slope keeps "
        "only the second. If the association fades once county effects are added, that is *consistent with* an "
        "association about *which counties* have high rates rather than counties *changing together*; but the "
        "two-way slope rests only on change within counties, which is smaller and noisier, so a fade can also mean "
        "too little within-county change to detect one. Report both slopes and their intervals.",
        f"The picture changes. With county and year effects {F['tw_sig']} of {F['tw_n']} intervals exclude zero "
        f"(year effects only: {F['tw_sig_year']}); {F['tw_same']} keep their sign; the median slope ratio is "
        f"{F['tw_ratio']:.2f}. For example, {F['ex_flip']}."
        + (" In California, the HIV-STI association in this run is consistent with differences between counties "
           "that last; the data do not establish an association within counties over time." if F["tw_sig"] < F["n_sig"] / 2 else "")
        + f" For the clearest design ({nm}) the slope goes from {r['slope']:.2f} to {r['slope_tw']:.2f}. "
        f"Indexes are relative to {b}.",
        ["None of its own: it follows **Inference** and the weighting of the run."],
        [("IDX-TWFE-01", "sign(results_twfe.slope) != sign(results.slope)", "In {region}, the {sti} slope for HIV "
          "{measure} changes sign when county fixed effects are added ({slope} to {slope_twfe}, 95% interval "
          "{twfe_ci_l} to {twfe_ci_u}). If that interval includes zero, this is not a reversal: there is no clear "
          "association within counties over time, and the year-effects slope is consistent with lasting differences "
          "between counties.", "stif/sti_index.py twfe_regressions; D-60"),
         ("IDX-TWFE-02", "results interval excludes 0 and results_twfe interval includes 0", "In {region}, the {sti} "
          "association with HIV {measure} excludes zero with year effects but not with county and year effects. That is consistent with lasting differences between counties, but it does not establish that there is no association within counties: the two-way slope uses only change within each county, and its interval can be wider or narrower than the year-effects one. Compare the two intervals and report both.", "si.twfe_facts; D-60"),
         ("IDX-TWFE-03", "results interval includes 0 and results_twfe interval excludes 0", "In {region}, the {sti} "
          "association with HIV {measure} excludes zero with county and year effects but not with year effects only: change within counties over time goes with change in the STI index, while the comparison between counties in the same year is not clear.", "si.twfe_facts; D-60")],
        [("Q-IDX-11", "Why does the two-way table disagree with Table 2?", "In {region}, the {sti} association with "
          "HIV {measure} excludes zero with year effects but not with county and year effects. That is consistent with lasting differences between counties, but it does not establish that there is no association within counties: the two-way slope uses only change within each county, and its interval can be wider or narrower than the year-effects one. Compare the two intervals and report both.",
          "IDX-TWFE-02, IDX-TWFE-01"),
         ("Q-IDX-65", "The association disappears with county effects. Is it spurious?", "Not necessarily: it is "
          "consistent with a link between counties (places with lasting high STI and high HIV). It does not show "
          "that there is none within a county over time, and the two-way interval can be wider or narrower than the year-effects one (it uses only change "
          "within counties. The app does not say why; it only separates the two.", "IDX-TWFE-02")],
        "Exact weighted two-way residual maker for unbalanced panels; CR2 with Moore-Penrose square roots for the "
        "nested county effects. Methods M6, *Two-way fixed effects*.",
        steps=["Open **Regressions**; the table of county-and-year slopes sits under Table 2 after **Compute index**.",
               "Compare each design's row with its row in Table 2."],
        can=["Say whether the association survives when only change within counties is used.",
             "Say whether the pattern is consistent with mostly between-county differences."],
        cannot=["Say why a slope changed (lasting county traits, reporting, size).",
                "Treat the within-county slope as an effect: counties still differ in what changes alongside the STI."],
        report=f"With county and year fixed effects {F['tw_sig']} of {F['tw_n']} intervals excluded zero, against "
               f"{F['tw_sig_year']} with year effects only (indexes relative to {b}): consistent with an association "
               "mainly between counties; the data do not establish one within counties over time.",
        check=[("Year effects: positive. County and year effects: about zero. What kind of association is it?",
                "Consistent with an association between counties more than within them: counties with persistently "
                "high STI also have high HIV, while a county's HIV shows no clear rise and fall with its own STI. "
                "That is not proof of none: compare the two intervals before saying more."),
               ("What does the county effect remove?", "Every difference between counties that stays fixed over the years.")])

    # ---------------------------------------------------------------------------------------------------------------
    M.panel(
        "Robustness: other specifications and leave-one-county-out",
        "for each design the slope without fixed effects, with county instead of year effects, and the range when "
        "one county at a time is dropped, naming the most influential county.",
        '''# R: for each county g, coef(lm(y ~ x + factor(year), data = subset(d, county != g))); range() of the slopes
res["robustness"].assign(hiv=lambda d: d["hiv"].map(LABEL), sti=lambda d: d["sti"].map(LABEL))''',
        "If *LOO min* and *LOO max* straddle zero, dropping one county can flip the slope's sign. *Leave-one-out* "
        "(LOO) means refitting the regression with one county removed, for each county in turn. A narrow range around "
        "the slope means no single county carries the result; a wide range, or one that crosses zero, means one "
        "county (named in the last column) does.",
        f"The counties whose removal moves a slope most, most often: {F['infl']}. "
        + (f"One design depends on a single county: {F['ex_loo']}." if F["ex_loo"] else
           "No design changes sign when one county is dropped.")
        + f" For the clearest design ({nm}) the slope runs from {r['loo_min']:.2f} to {r['loo_max']:.2f} across the leave-one-out "
        f"fits (most influential: {nm_loo}). Without fixed effects it is {r['slope_no_fe']:.2f}; with county instead "
        f"of year effects {r['slope_county_fe']:.2f}. {n_loo_flip} of {len(t)} designs cross zero.",
        [],
        [("IDX-ROB-01", "robustness: loo_min < 0 < loo_max", "In {region}, dropping one county ({loo_county} is the "
          "most influential) can flip the sign of the {sti} slope for HIV {measure}; the result rests on few "
          "counties.", "sti_index.robustness")],
        [("Q-IDX-12", "Is one county driving my result?", "In {region}, dropping one county ({loo_county} is the most "
          "influential) can flip the sign of the {sti} slope for HIV {measure}; the result rests on few counties.",
          "IDX-ROB-01")],
        "Methods M6, *Choosing the inference method; robustness*.",
        steps=["Open **Regressions** and scroll to the robustness table under the two-way table.",
               "Read *LOO min* and *LOO max* beside the slope; note the named county."],
        can=["Say whether one county carries a slope.", "See how much the slope changes when year effects are dropped "
             "or replaced by county effects."],
        cannot=["Rule out two counties together carrying a result (only one is dropped at a time).",
                "Say the result is correct because it is stable: stable can still be confounded."],
        report=f"Dropping any one county changed the clearest slope ({nm}) only within {r['loo_min']:.2f} to "
               f"{r['loo_max']:.2f}; the most influential county was {nm_loo}.",
        check=[("A design's *LOO min* is below zero and its *LOO max* above zero. What do you conclude?",
                "Dropping one county (the one named) can turn the slope's sign, so the result rests on that county. "
                f"In California this happens in {n_loo_flip} of {len(t)} designs."),
               (f"Why is it worth knowing that {F['infl'].split(' (')[0]} is often the most influential county?",
                f"Because the slopes lean on it more than on any other county ({F['infl']}): a sentence about the "
                "region is partly a sentence about that county.")])

    # ---------------------------------------------------------------------------------------------------------------
    M.md("**Practice: describe a design.** Change the three settings and read the printed summary.")
    M.practice(
        "Set `P6_REGION` to a region code (R1-R4), `P6_HIV` to `hiv_diagnoses` or `hiv_prevalence`, and `P6_STI` to "
        "`chlamydia`, `gonorrhea` or `syphilis`. Look for: whether the interval excludes zero, how the slope reads in rates "
        "per 100,000, whether it survives county effects, and whether one county carries it.",
        '''# Describe one design: slope, interval, rates, county-and-year slope, leave-one-out and a sentence for a paper
# R: cat(sprintf(...)) over the row of results for the chosen design
P6_REGION = "R3"
P6_HIV = "hiv_diagnoses"      # or "hiv_prevalence"
P6_STI = "gonorrhea"          # or "chlamydia", "syphilis"

from manual_pages.fig_index_association import describe
print("\\n".join(describe(res, P6_REGION, P6_HIV, P6_STI)))''')
