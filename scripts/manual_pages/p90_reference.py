"""
scripts/manual_pages/p90_reference.py -- the manual's reference pages: every interpretation rule and every
question-answer pair collected from the pages before (the planned "What does this tell me?" button reads them), and
the glossary. Page modules may add glossary entries with a module-level GLOSSARY list of (term, meaning) pairs.

# R: dplyr::bind_rows(rules) |> knitr::kable()
"""
from __future__ import annotations

import importlib

from .common import _c, qa_table, rule_table

GLOSSARY = [
    ("AtlasPlus", "CDC's online source of county HIV and STI surveillance data, used for every rate in the app."),
    ("Base year", "The year in which each region's average index equals 1: 2010 in this manual's example (the preset's choice); the app's default is 2019."),
    ("Index", "A county's rate divided by its region's base-year average rate (the average of the region's county rates in the base year)."),
    ("Regional index", "The average of a region's county indexes in a year."),
    ("Statewide base", "An index that divides by the whole state's base-year average, so levels compare across "
     "regions."),
    ("Region (R1-R4)", "A group of counties painted on the STI Index map."),
    ("Design", "One combination of region, HIV measure and STI: 24 in all."),
    ("County-year", "One county in one year: the unit of the regressions."),
    ("Observation status", "Published > 0, published zero, suppressed, or not available (D-03)."),
    ("Suppressed", "Hidden by CDC; for HIV it means 1-4 cases."),
    ("Multiple imputation", "Filling each suppressed HIV count with draws from a model (50 times) and pooling the "
     "results (D-44)."),
    ("Rubin's rules", "How results from the imputed datasets are combined into one estimate and interval."),
    ("Year fixed effects", "Comparing counties within the same year, so statewide year-to-year shifts drop out."),
    ("Two-way fixed effects", "Comparing each county with itself over time, net of shared year shifts (D-60)."),
    ("Slope", "How much the HIV index differs, on average, with one unit more of the STI index."),
    ("95% interval", "The range of slopes compatible with the data; one that excludes zero is unlikely by chance."),
    ("CR2", "Cluster-robust standard errors with a small-sample correction for few counties; the Satterthwaite df "
            "reported with each interval says how much information it rests on."),
    ("Wild cluster bootstrap (WCB)", "A resampling test for few clusters; exclude and bound modes only (D-55)."),
    ("Placebo test", "Shuffles county HIV series to see which inference method keeps false positives near 5%."),
    ("Partial R²", "The share of the HIV index's within-year variation the STI index accounts for."),
    ("Pooled OLS", "One regression on all county-years in a window, without year effects (D-53)."),
    ("Index LASSO", "Selects the past years that predict each regional index, then predicts the HIV index from them "
                    "(D-85). It replaced Index OLS."),
    ("LASSO", "A regression with a penalty that shrinks coefficients and sets some of them to exactly 0."),
    ("Regression benchmark", "In Index LASSO, ordinary least squares on every selected lag, with significance tests."),
    ("ACF and PACF", "How strongly a yearly series resembles itself 1, 2, 3, ... years earlier; the PACF removes the "
                     "part that runs through the years between."),
    ("AR(1)", "A model term for last year's value of the same series."),
    ("Back-test (rolling origin)", "Forecasting each past year using only earlier years, then comparing with what "
     "happened."),
    ("Naive forecast", "Next year equals the last published value."),
    ("RMSE (log)", "Typical forecast error on the log(1 + rate) scale; lower is better."),
    ("Skill", "1 − RMSE(model)/RMSE(benchmark); above 0 beats the benchmark."),
    ("Ridge, LASSO, elastic net", "Penalized regressions that shrink coefficients to forecast better."),
    ("Training pool", "The counties a forecasting model learns from (D-10)."),
    ("Moran's I", "A measure of whether nearby counties have similar values (above 0: clustered)."),
    ("LISA (local Moran)", "Moran's I for each county: HH, LL, HL, LH clusters."),
    ("EHE", "Ending the HIV Epidemic in the U.S.; Phase I named 48 counties, Washington DC and San Juan, plus 7 "
     "states with a rural burden."),
    ("PS21-2102", "The CDC funding announcement for EHE community-based organizations; its awardees are the CBOs."),
    ("CBO", "Community-based organization."),
    ("Configuration hash", "12 characters that identify a run's settings and data (D-59)."),
    ("Report Assets", "A report as Quarto source, figures and numeric tables (D-32)."),
    ("parquet_data.zip", "Every data file the app reads, for the reproduction scripts (D-29)."),
]


def glossary(pages: list[str]) -> list[tuple[str, str]]:
    """The base glossary plus each page module's GLOSSARY entries; a later entry for the same term replaces the
    earlier one. Sorted alphabetically."""
    out = {t.lower(): (t, m) for t, m in GLOSSARY}
    for name in pages:
        try:
            mod = importlib.import_module(f"manual_pages.{name}")
        except ModuleNotFoundError:
            continue
        for t, m in getattr(mod, "GLOSSARY", []) if name != "p90_reference" else []:
            out[t.lower()] = (t, m)
    return sorted(out.values(), key=lambda x: x[0].lower())


def build(M, F, c):
    from build_manual import PAGES
    M.page(14, "Reading results correctly: every interpretation rule", source="")
    M.md("Every interpretation rule from the pages above, grouped by page. A rule is a condition the app can check "
         "on its own output (the second column names the computed field or function in `stif/`) and the sentence it "
         "would show. Placeholders in braces name values the app computes; rules marked **needs new field** need a "
         "value the app does not compute yet. These tables are the specification for a planned *What does this tell "
         "me?* button; the plain-language explanations are on each panel.")
    for sec in dict.fromkeys(s for s, _ in M.rules):
        M.md(f"#### {sec}\n\n" + rule_table([r for s, r in M.rules if s == sec]))
    M.page(15, "Common questions", source="")
    M.md("Every question-answer pair from the pages above. Answers are built only from the rules on page 14 and "
         "fixed text, so the app can give them without a person writing each one.")
    for sec in dict.fromkeys(s for s, _ in M.qa):
        M.md(f"#### {sec}\n\n" + qa_table([q for s, q in M.qa if s == sec]))
    M.page(16, "Glossary", source="")
    M.md("| Term | Meaning |\n|---|---|\n" + "\n".join(f"| {_c(a)} | {_c(b)} |" for a, b in glossary(PAGES)))
