"""Build a Shiny-HIV PDF report from the command line (same code path as the app's Report buttons).

    uv run python scripts/make_report.py index --state TX --base-year 2019 --weighted
    uv run python scripts/make_report.py forecast --state WI --target hiv_diagnoses --interactions own_x_cov \
        --spatial own --models Ridge LASSO --county 55079
    uv run python scripts/make_report.py index_ols --state CA --ols-years 2008 2024 --ols-cross gonorrhea \
        --ols-dynamic ar1 syphilis

`index_ols` builds the Index OLS report (regional time-series regressions, D-50) after the index run; the same
--ols-* options set the Index OLS section of an `index` report when `--sections` includes index_ols. --ols-prev-lag
adds the region's HIV prevalence index in t-1 to the primary HIV diagnoses model (D-52). `--sections ... pooled_ols`
adds the pooled OLS by region (D-54) over --pooled-years (default: the main sample's years).

Every PDF is archived under reports/ with its JSON configuration record, exactly as when built in the app.
`--code python r` also writes the reproduction-code bundle (standalone scripts in Python and/or R carrying the
same configuration hash; see stif/codegen.py), and `--code-out DIR` copies it there. Ship it with parquet_data.zip
(scripts/make_data_zip.py). `--assets DIR` writes the Report Assets zip (report.qmd with every figure and table, to
rebuild the report by hand in Quarto); `--no-appendix` leaves the mathematical appendix out of both.

# R: the equivalent of `Rscript -e 'rmarkdown::render("report.Rmd", params = list(state = "TX"))'`.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from stif import index_ols as io                           # noqa: E402
from stif import pipeline, reports                         # noqa: E402
from stif import pooled_ols as po                          # noqa: E402
from stif import forecast as fc                            # noqa: E402
from stif.config import (FORECAST_TARGETS, MODELS, POOLS, POP_SOURCES, STIS, SUPPRESSION_MODES,  # noqa: E402
                         WEIGHT_TYPES)


def _index_args(ix):
    ix.add_argument("--base-year", type=int, default=2019)
    ix.add_argument("--weighted", action="store_true")
    ix.add_argument("--pop-source", default="atlas_total", choices=list(POP_SOURCES))
    ix.add_argument("--pop-year", type=int)
    ix.add_argument("--inference", default="cr2", choices=["cr2", "wcb", "placebo"],
                    help="default cr2 (D-55); wcb and placebo apply with --mode exclude or a bound")
    ix.add_argument("--draws", type=int, default=9999)
    ix.add_argument("--no-forecast-2024", action="store_true")
    ix.add_argument("--sti-forecast", default="ml", choices=["ml", "ols"],
                    help="2024 STI values: forecaster by region (default, D-45) or pooled OLS on the prior year")
    ix.add_argument("--sections", nargs="*", default=list(reports.INDEX_DEFAULT_SECTIONS),
                    choices=list(reports.INDEX_SECTION_LABELS), help="build only these sections (a la carte, D-46)")
    ix.add_argument("--ols-years", nargs=2, type=int, default=list(io.DEFAULT_YEARS), metavar=("FIRST", "LAST"),
                    help="Index OLS window (default 2008 2024)")
    ix.add_argument("--ols-cross", nargs="*", default=[], choices=list(io.STI_ORDER),
                    help="Index OLS ad hoc tests: every region's index of these STIs")
    ix.add_argument("--ols-no-intercept", action="store_true", help="ad hoc tests without an intercept")
    ix.add_argument("--ols-dynamic", nargs="*", default=[], choices=list(io.DYNAMIC_OPTIONS),
                    help="Index OLS supplemental equations: ar1, and AR(1) with a cross interaction")
    ix.add_argument("--ols-prev-lag", action="store_true",
                    help="Index OLS primary HIV diagnoses model: add the region's HIV prevalence index in t-1 (D-52)")
    ix.add_argument("--pooled-years", nargs=2, type=int, metavar=("FIRST", "LAST"),
                    help="pooled OLS by region section (--sections ... pooled_ols): county-years window (default: the "
                         "main sample's years, D-54)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="kind", required=True)
    for name in ("index", "index_ols", "forecast"):
        p = sub.add_parser(name)
        p.add_argument("--state", required=True, help="USPS code, e.g. CA")
        p.add_argument("--mode", default="exclude", choices=list(SUPPRESSION_MODES))
        p.add_argument("--author", default="", help="name under the title (default: none)")
        p.add_argument("--out", type=Path, help="also copy the PDF here")
        p.add_argument("--code", nargs="*", choices=["python", "r"],
                       help="also write the reproduction-code bundle in these languages (no value: both)")
        p.add_argument("--code-out", type=Path, help="directory to copy the code bundle into")
        p.add_argument("--no-appendix", action="store_true", help="leave the mathematical appendix out")
        p.add_argument("--assets", type=Path, metavar="DIR",
                       help="also write the Report Assets zip (report.qmd, figures, tables) into DIR")
    for ix in (sub.choices["index"], sub.choices["index_ols"]):
        _index_args(ix)
    fp = sub.choices["forecast"]
    fp.add_argument("--target", default="hiv_diagnoses", choices=list(FORECAST_TARGETS))
    fp.add_argument("--models", nargs="+", default=["Ridge"], choices=list(MODELS))
    fp.add_argument("--covariates", nargs="*", help="default: the other three infections")
    fp.add_argument("--interactions", nargs="*", default=[], choices=["own_x_cov", "cov_x_cov", "own_x_wown"])
    fp.add_argument("--spatial", nargs="*", default=[], choices=["own", "cov"])
    fp.add_argument("--weights", default="queen", choices=list(WEIGHT_TYPES))
    fp.add_argument("--k", type=int, default=5)
    fp.add_argument("--band-km", type=float, default=100.0)
    fp.add_argument("--within-state", action="store_true", help="neighbours only inside the state")
    fp.add_argument("--pool", default="state", choices=list(POOLS))
    fp.add_argument("--basket", nargs="*", default=[], help="county FIPS for the basket / table")
    fp.add_argument("--county", help="county FIPS for the model-comparison table")
    fp.add_argument("--year", type=int, help="data-through year; the forecast is for the next year "
                    "(default: the latest year with data minus one, as in the app)")
    fp.add_argument("--sections", nargs="*", default=list(reports.ML_SECTION_LABELS),
                    choices=list(reports.ML_SECTION_LABELS))
    a = ap.parse_args(argv)
    st = a.state.upper()

    if a.kind in ("index", "index_ols"):
        ols = io.OLSConfig(years=tuple(a.ols_years), cross=tuple(a.ols_cross), cross_intercept=not a.ols_no_intercept,
                           dynamic=tuple(a.ols_dynamic), diag_prev_lag=a.ols_prev_lag).normalised()
        cfg = pipeline.default_index_config(
            st, base_year=a.base_year, weighted=a.weighted, pop_source=a.pop_source, pop_year=a.pop_year,
            mode=a.mode, forecast_2024=not a.no_forecast_2024, inference=a.inference, wcb_draws=a.draws,
            sti_forecast=a.sti_forecast)
        run = pipeline.run_index(cfg)
        if a.kind == "index_ols":
            pdf, rec = pipeline.index_ols_pdf(run, ols, author=a.author, appendix=not a.no_appendix)
            assets = (lambda: pipeline.index_ols_assets(run, ols, author=a.author, appendix=not a.no_appendix))
            code = (lambda langs: pipeline.index_code(run, langs, ols=ols)) if a.code is not None else None
        else:
            pooled = po.PooledConfig(tuple(a.pooled_years)) if a.pooled_years else None
            pdf, rec = pipeline.index_pdf(run, author=a.author, appendix=not a.no_appendix, sections=a.sections,
                                          ols=ols, pooled=pooled)
            assets = (lambda: pipeline.index_assets(run, author=a.author, appendix=not a.no_appendix,
                                                    sections=a.sections, ols=ols, pooled=pooled))
            secs = set(a.sections)
            code = (lambda langs: pipeline.index_code(
                run, langs, ols=ols if "index_ols" in secs else None,
                pooled=(pooled or po.PooledConfig(po.main_years(run["res"]))) if "pooled_ols" in secs else None,
                report_type="sti_index")) if a.code is not None else None
    else:
        covs = tuple(a.covariates) if a.covariates is not None else tuple(c for c in FORECAST_TARGETS
                                                                         if c != a.target)
        bad = [c for c in covs if c not in FORECAST_TARGETS or c == a.target]
        if bad:
            ap.error(f"covariates must be other infections: {bad}; choose from {list(STIS) + ['hiv_diagnoses']}")
        spec = fc.Spec(target=a.target, covariates=covs, interactions=tuple(a.interactions),
                       spatial=tuple(a.spatial), weights=a.weights, k=a.k, band_km=a.band_km,
                       cross_state=not a.within_state, mode=a.mode)
        run = pipeline.run_forecast(st, spec, tuple(a.models), a.pool, tuple(a.basket))
        act = run["actual"]
        year_t = a.year or int(act.loc[act["rate"].notna(), "year"].max()) - 1   # the app's default slider value
        basket = a.basket or run["pool"][:8]
        ctx = pipeline.ml_context(run, year_t, a.county or basket[0], basket)
        pdf, rec = pipeline.ml_pdf(ctx, a.sections, author=a.author, appendix=not a.no_appendix)
        assets = (lambda: pipeline.ml_assets(ctx, a.sections, author=a.author, appendix=not a.no_appendix))
        code = (lambda langs: pipeline.ml_code(ctx, a.sections, None, langs)) if a.code is not None else None
    print(f"{rec['report_type']} {st}: configuration {rec['config_hash']}, archived under reports/")
    if a.out:
        a.out.write_bytes(pdf)
        print(f"copied to {a.out}")
    if a.assets:
        zbytes, name = assets()
        a.assets.mkdir(parents=True, exist_ok=True)
        (a.assets / name).write_bytes(zbytes)
        print(f"report assets {a.assets / name} (also archived under reports/)")
    if code:
        zbytes, name = code(a.code or ["python", "r"])
        print(f"reproduction code {name} archived under reports/")
        if a.code_out:
            a.code_out.mkdir(parents=True, exist_ok=True)
            (a.code_out / name).write_bytes(zbytes)
            print(f"copied to {a.code_out / name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
