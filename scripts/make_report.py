"""Build a Shiny-HIV PDF report from the command line (same code path as the app's Report buttons).

    uv run python scripts/make_report.py index --state TX --base-year 2019 --weighted
    uv run python scripts/make_report.py forecast --state WI --target hiv_diagnoses --interactions own_x_cov \
        --spatial own --models Ridge LASSO --county 55079
    uv run python scripts/make_report.py index --state CA --sections summary index_lasso \
        --lasso-regions R1 R2 --lasso-series hiv gonorrhea --lasso-section2

`--sections ... index_lasso` adds Index LASSO (D-85). It runs only when --lasso-series is given; without it the section
says that Index LASSO was not run. `--sections ... pooled_ols` adds the pooled OLS by region (D-54) over --pooled-years
(default: the main sample's years). `--suggest chlamydia` uses regions suggested from that measure's rates (D-86).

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

from stif import index_lasso as il                        # noqa: E402
from stif import pipeline, reports                         # noqa: E402
from stif import pooled_ols as po                          # noqa: E402
from stif import region_suggest as rs                      # noqa: E402
from stif import forecast as fc                            # noqa: E402
from stif.config import (FORECAST_TARGETS, MODELS, POOLS, POP_SOURCES, STIS, SUPPRESSION_MODES,  # noqa: E402
                         WEIGHT_TYPES)


def _index_args(ix):
    ix.add_argument("--base-year", type=int, default=2019)
    ix.add_argument("--map-years", nargs="+", type=int, default=[], metavar="YEAR",
                    help="with --assets: also draw this run's index maps for these years, into DIR/maps (D-91); the report "
                         "itself maps only the base year")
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
    ix.add_argument("--lasso-regions", nargs="+", default=list(il.REGIONS), choices=list(il.REGIONS),
                    help="Index LASSO: the regions to run (default: all)")
    ix.add_argument("--lasso-series", nargs="+", default=[], choices=list(il.SERIES),
                    help="Index LASSO, Section 1: the series to run (no default: not run)")
    ix.add_argument("--lasso-section2", action="store_true",
                    help="Index LASSO: also run Section 2 (needs hiv and at least one STI in --lasso-series)")
    ix.add_argument("--pooled-years", nargs=2, type=int, metavar=("FIRST", "LAST"),
                    help="pooled OLS by region section (--sections ... pooled_ols): county-years window (default: the "
                         "main sample's years, D-54)")
    ix.add_argument("--suggest", choices=[*rs.METRICS["sti"], *rs.METRICS["hiv"]], metavar="MEASURE",
                    help="use regions suggested from this measure's rates in place of the starting ones (exploratory, "
                         "D-86): chlamydia, gonorrhea, syphilis, hiv_prevalence or hiv_diagnoses")
    ix.add_argument("--suggest-window", nargs=2, type=int, metavar=("FIRST", "LAST"),
                    help="selection window (default: 2008 to the measure's last published year)")
    ix.add_argument("--suggest-regions", type=int, default=rs.MAX_REGIONS, help="regions, at most (default 4)")
    ix.add_argument("--suggest-min-counties", type=int, default=rs.MIN_COUNTIES,
                    help="counties per region, at least (default 5; if 5 leaves a single region, 3 is tried and the "
                         "report says so; any other value is used as given)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="kind", required=True)
    for name in ("index", "forecast"):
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
        p.add_argument("--assets-only-there", action="store_true",
                       help="with --assets: keep no second copy of that zip under reports/ (scripts/extract_report.py)")
    _index_args(sub.choices["index"])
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
    if getattr(a, "map_years", None) and not a.assets:
        ap.error("--map-years draws maps into the --assets folder; give one")
    st = a.state.upper()

    if a.kind == "index":
        lcfg = il.LassoConfig(tuple(a.lasso_regions), tuple(a.lasso_series), a.lasso_section2)
        if a.lasso_section2 and not il.section2_ready(lcfg):
            ap.error("--lasso-section2 needs hiv and at least one of gonorrhea, chlamydia, syphilis in --lasso-series")
        def config(**kw):
            if not a.suggest:
                return pipeline.default_index_config(st, **kw)
            yrs = [y for y in rs.published_years(st, a.suggest) if y >= 2008]
            if not yrs:
                ap.error(f"{st} has no published {a.suggest} rates to suggest regions from")
            w = tuple(a.suggest_window) if a.suggest_window else (yrs[0], yrs[-1])
            try:
                return pipeline.suggested_index_config(
                    st, rs.RegionSource(a.suggest, w, a.suggest_regions, a.suggest_min_counties), **kw)
            except rs.SuggestError as exc:
                ap.error(str(exc))

        cfg = config(
            base_year=a.base_year, weighted=a.weighted, pop_source=a.pop_source, pop_year=a.pop_year,
            mode=a.mode, forecast_2024=not a.no_forecast_2024, inference=a.inference, wcb_draws=a.draws,
            sti_forecast=a.sti_forecast)
        run = pipeline.run_index(cfg)
        secs = set(a.sections)
        lasso = pipeline.run_index_lasso(run, lcfg) if "index_lasso" in secs and a.lasso_series else None
        pooled = po.PooledConfig(tuple(a.pooled_years)) if a.pooled_years else None
        kw = dict(author=a.author, appendix=not a.no_appendix, sections=a.sections, lasso=lasso, pooled=pooled)
        pdf, rec = pipeline.index_pdf(run, **kw)
        assets = (lambda: pipeline.index_assets(run, **kw, archive=not a.assets_only_there))
        code = (lambda langs: pipeline.index_code(
            run, langs, lasso=lasso["cfg"] if lasso else None,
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
        assets = (lambda: pipeline.ml_assets(ctx, a.sections, author=a.author, appendix=not a.no_appendix,
                                             archive=not a.assets_only_there))
        code = (lambda langs: pipeline.ml_code(ctx, a.sections, None, langs)) if a.code is not None else None
    print(f"{rec['report_type']} {st}: configuration {rec['config_hash']}, archived under reports/")
    if a.out:
        a.out.write_bytes(pdf)
        print(f"copied to {a.out}")
    if a.assets:
        zbytes, name = assets()
        a.assets.mkdir(parents=True, exist_ok=True)
        (a.assets / name).write_bytes(zbytes)
        print(f"report assets {a.assets / name}{'' if a.assets_only_there else ' (also archived under reports/)'}")
        for y in getattr(a, "map_years", []):
            (a.assets / "maps").mkdir(exist_ok=True)
            for what, png in pipeline.year_maps(run, y).items():
                (a.assets / "maps" / f"{what}_{y}.png").write_bytes(png)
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
