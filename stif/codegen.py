"""Reproduction code for any report: standalone Python and R scripts that rebuild its tables, figures and results from
the app's parquet files, plus parquet_data.zip, the data bundle those scripts read.

A script is a fixed template (stif/repro/<kind>_template.py / .R, written once and tested against the app) with the
report's configuration written into its CONFIG block. Nothing in a script imports stif, so it runs anywhere with the
listed packages. Every bundle carries the report's configuration hash, so script, PDF and JSON record match up.

# R: the same idea as rendering a parameterised R Markdown file: one template, params from the app.
"""
from __future__ import annotations

import io
import json
import zipfile
from datetime import datetime
from pathlib import Path

from . import data, region_suggest
from .config import (APP_VERSION, CV_FOLDS, INTERVAL, L1_RATIOS, MI_PREDICTIVE, MIN_BIN_ROWS,
                     MIN_COUNTY_BACKTEST, MIN_TRAIN_YEARS, NAIVE, RIDGE_ALPHAS, SEED,
                     SIZE_BINS, SPARSE_ALPHAS, STATE_NAMES, STI_FORECAST_FIT_START, SUPPRESSION_CASES, TIE_TOLERANCE)

TEMPLATES = Path(__file__).resolve().parent / "repro"
DATA = data.ATLAS_PANEL.parents[1]                       # the app's data/ folder
LANGS = {"python": ".py", "r": ".R"}

# Files in parquet_data.zip, relative to data/. The scripts read the first five; the rest are what the app also
# runs off (population tables, state outlines, the PS21-2102 extracts).
DATA_FILES = ["atlas/atlas_county_panel.parquet", "population/county_population.parquet",
              "geo/county_info.parquet", "geo/adjacency.parquet", "geo/counties.geojson",
              "population/state_population.parquet", "geo/states.geojson", "reference/default_regions.json",
              "ehe/ehe_counties.parquet", "ehe/ehe_cbos.parquet", "ehe/ehe_state_tiers.parquet"]
RESTRICTED = {"ehe/ehe_counties.parquet", "ehe/ehe_cbos.parquet", "ehe/ehe_state_tiers.parquet"}
USES = {"sti_index": ["atlas/atlas_county_panel.parquet", "population/county_population.parquet",
                      "geo/counties.geojson"],
        "ml_forecast": ["atlas/atlas_county_panel.parquet", "population/county_population.parquet",
                        "geo/county_info.parquet", "geo/adjacency.parquet"]}

SUGGEST_FILES = ("geo/county_info.parquet", "geo/adjacency.parquet")       # also read when regions were suggested (D-86)

HEADER = """{c} =====================================================================================================================
{c} Shiny-HIV reproduction script ({lang}): {title}
{c} Configuration {hash} - the same hash is printed in the footer of the matching PDF report and in config.json.
{c} Generated {when} by Shiny-HIV {version}.
{c}
{c} Data: unzip parquet_data.zip into the folder that holds this script's folder, or into this script's folder (it
{c}       creates parquet_data/); or set STIF_DATA_DIR to where parquet_data/ is.
{c} Run : {run}
{c}
{c} NOTE: this script exists natively in Python and in R. To run the analysis in another language or environment,
{c} paste this script into an LLM and ask it to convert it to the program of your choice; then check the converted
{c} script's output files against the CSV files this one writes.
{c} ====================================================================================================================="""


# ---------------------------------------------------------------------------------------------------------------------
# Literals
# ---------------------------------------------------------------------------------------------------------------------
def _wrap(items: list[str], indent: str, width: int = 112) -> str:
    lines, cur = [], ""
    for it in items:
        piece = (", " if cur else "") + it
        if cur and len(indent) + len(cur) + len(piece) > width:
            lines.append(cur + ",")
            cur = it
        else:
            cur += piece
    lines.append(cur)
    return ("\n" + indent).join(lines)


def py_literal(v, level: int = 0) -> str:
    ind = "    " * (level + 1)
    if isinstance(v, dict):
        if not v:
            return "{}"
        body = ",\n".join(f"{ind}{json.dumps(str(k))}: {py_literal(x, level + 1)}" for k, x in v.items())
        return "{\n" + body + ",\n" + "    " * level + "}"
    if isinstance(v, (list, tuple)):
        if not v:
            return "[]"
        return "[" + _wrap([py_literal(x, level + 1) for x in v], ind + " ") + "]"
    if isinstance(v, bool) or v is None:
        return repr(v)
    if isinstance(v, float):
        return repr(float(v))
    if isinstance(v, int):
        return str(int(v))
    return json.dumps(str(v), ensure_ascii=False)


def r_literal(v, level: int = 0) -> str:
    ind = "  " * (level + 1)
    if isinstance(v, dict):
        if not v:
            return "list()"
        body = ",\n".join(f"{ind}`{k}` = {r_literal(x, level + 1)}" for k, x in v.items())
        return "list(\n" + body + "\n" + "  " * level + ")"
    if isinstance(v, (list, tuple)):
        if not v:
            return "character(0)"
        if any(isinstance(x, (dict, list, tuple)) for x in v):
            return "list(" + ", ".join(r_literal(x, level + 1) for x in v) + ")"
        return "c(" + _wrap([r_literal(x, level + 1) for x in v], ind + "  ") + ")"
    if v is None:
        return "NULL"
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, (int, float)):
        return repr(float(v)) if isinstance(v, float) else str(int(v))
    return json.dumps(str(v), ensure_ascii=False)


def md5(path: Path) -> str:
    """MD5 of a data file: computed locally, or the release manifest's in remote mode (same bytes, same MD5).
    # R: digest::digest(file = path, algo = "md5")"""
    return data.STORE.md5(path)


def data_md5(kind: str, also: tuple[str, ...] = ()) -> dict[str, str]:
    return {rel: md5(DATA / rel) for rel in (*USES[kind], *also) if data.STORE.exists(DATA / rel)}


# ---------------------------------------------------------------------------------------------------------------------
# Configurations
# ---------------------------------------------------------------------------------------------------------------------
def region_suggestion(cfg) -> dict | None:
    """The CONFIG entry of a run whose regions were suggested (D-86): what the scripts need to draw the suggestion again
    and compare it with the regions used, and the warnings they print. None for any other run."""
    src = cfg.region_source
    if src is None:
        return None
    return {"metric": src.metric, "years": list(src.years), "max_regions": src.k, "min_counties": src.m,
            "min_counties_first": src.asked_m,                 # the default, tried first, when the app lowered the minimum
            "suppressed_cases": region_suggest.SUPPRESSED_CASES, "min_share": region_suggest.MIN_SHARE,
            "counties": region_suggest.suggest_counties(cfg.state), "modified": src.modified,
            "exploratory": region_suggest.exploratory_note(cfg), "hiv_warning": region_suggest.hiv_note(cfg),
            "hiv_short": region_suggest.hiv_short(cfg), "hiv_pooled": region_suggest.HIV_POOLED}


def index_config(run: dict, rec: dict, lasso=None, pooled=None) -> dict:
    """The CONFIG block of an index script. `lasso` (index_lasso.LassoConfig) adds Index LASSO (D-85); the
    script then also writes index_lasso_*.csv and the ACF and PACF figures. `pooled`
    (pooled_ols.PooledConfig) adds the pooled county-year OLS by region (D-53): pooled_ols_fits.csv,
    pooled_ols_coefs.csv."""
    cfg = run["cfg"]
    return {"report_type": "sti_index", "config_hash": rec["config_hash"], "app_version": APP_VERSION,
            "state": cfg.state, "state_name": STATE_NAMES.get(cfg.state, cfg.state),
            "assignment": {r: list(v) for r, v in cfg.regions.items()},
            "region_names": {r: n for r, n in cfg.names.items() if r in cfg.regions},
            "base_year": cfg.base_year, "weighted": cfg.weighted, "pop_source": cfg.pop_source,
            "pop_year": cfg.pop_year_used, "mode": cfg.mode, "suppression_cases": SUPPRESSION_CASES.get(cfg.mode),
            "forecast_2024": cfg.forecast_2024, "inference": cfg.inference, "eval_years": list(cfg.eval_years),
            "wcb_draws": cfg.wcb_draws, "placebo_reps": cfg.placebo_reps, "placebo_draws": cfg.placebo_draws,
            "seed": SEED, "sti_forecast_fit_start": STI_FORECAST_FIT_START,
            "data_md5": data_md5("sti_index", SUGGEST_FILES if cfg.region_source is not None else ()),
            "mi_imputations": cfg.mi_imputations, "mi_predictive": MI_PREDICTIVE,
            # 2024 STI values: "ml" reads sti_forecasts_2024.csv (the app's forecasts by region, D-45); "ols" refits
            # the pooled OLS of D-25
            "sti_forecast": cfg.sti_forecast,
            "index_lasso": lasso.as_record() if lasso is not None else None,
            "pooled_ols": pooled.as_record() if pooled is not None else None,
            "region_suggestion": region_suggestion(cfg)}


def index_extras(run: dict) -> dict[str, str]:
    """Files a reproduction bundle carries besides the scripts: under multiple imputation the app's imputations
    (imputations.csv: one row per suppressed HIV county-year, a column m0, m1, ... per imputation), an input like the
    data, since R cannot reproduce numpy's random draws (D-29, D-44)."""
    d = (run["res"].get("mi") or {}).get("draws")
    out = {"imputations.csv": d.to_csv(index=False)} if d is not None and len(d) else {}
    cfg = run["cfg"]
    if cfg.forecast_2024 and cfg.sti_forecast == "ml":
        # The 2024 STI values the report used: the forecaster's winner per region and STI (D-45), with its 95%
        # interval. An input, like the imputations: refitting Ridge / LASSO / elastic net is the forecast bundle's job.
        from . import sti_forecast as sf
        ml = sf.ml_forecasts(cfg.state, sf.region_key(cfg))
        fc = ml["forecasts"].merge(ml["counties"], on=["fips", "disease"], how="left")
        out["sti_forecasts_2024.csv"] = fc[["fips", "county", "disease", "year", "rate", "rate_lwr", "rate_upr",
                                            "region", "model"]].to_csv(index=False)
    return out


def forecast_config(ctx: dict, rec: dict) -> dict:
    spec = ctx["spec"]
    return {"report_type": "ml_forecast", "config_hash": rec["config_hash"], "app_version": APP_VERSION,
            "state": ctx["state"], "state_name": STATE_NAMES.get(ctx["state"], ctx["state"]),
            "target": spec.target, "covariates": [c for c in spec.covariates if c != spec.target],
            "lags": spec.lags, "cross_lags": spec.cross_lags, "interactions": list(spec.interactions),
            "spatial": list(spec.spatial), "spatial_lags": spec.spatial_lags, "weights": spec.weights,
            "k": spec.k, "band_km": spec.band_km, "cross_state": spec.cross_state, "mode": spec.mode,
            "suppression_cases": SUPPRESSION_CASES.get(spec.mode), "models": list(ctx["models"]),
            "pool_mode": ctx["pool_mode"], "pool": list(ctx["pool"]), "basket": list(ctx["basket"]),
            "county": ctx.get("county") or "", "year_t": int(ctx["year_t"]),
            "run_ablation": ctx.get("ablation") is not None, "ablation_model": ctx.get("ablation_model") or "",
            "constants": {"min_train_years": MIN_TRAIN_YEARS, "cv_folds": CV_FOLDS, "interval": INTERVAL,
                          "ridge_alphas": [float(a) for a in RIDGE_ALPHAS],
                          "sparse_alphas": [float(a) for a in SPARSE_ALPHAS], "l1_ratios": list(L1_RATIOS),
                          "size_bins": SIZE_BINS, "min_bin_rows": MIN_BIN_ROWS,
                          "min_county_backtest": MIN_COUNTY_BACKTEST, "tie_tolerance": TIE_TOLERANCE,
                          "naive": NAIVE, "moran_permutations": 499, "lisa_permutations": 499},
            "seed": SEED, "data_md5": data_md5("ml_forecast")}


# ---------------------------------------------------------------------------------------------------------------------
# Scripts and bundles
# ---------------------------------------------------------------------------------------------------------------------
def _template_name(kind: str) -> str:
    return {"sti_index": "index_template", "ml_forecast": "forecast_template"}[kind]


def script(config: dict, lang: str) -> str:
    """One standalone script: the template for this report type with CONFIG written in."""
    kind = config["report_type"]
    text = (TEMPLATES / (_template_name(kind) + LANGS[lang])).read_text(encoding="utf-8")
    c = "#"
    fname = script_name(config, lang)
    title = (f"STI Index, {config['state_name']}, base year {config['base_year']}" if kind == "sti_index" else
             f"county forecasts of {config['target'].replace('_', ' ')}, {config['state_name']}")
    run = f"python {fname}" if lang == "python" else f"Rscript {fname}"
    header = HEADER.format(c=c, lang="Python" if lang == "python" else "R", title=title, hash=config["config_hash"],
                           when=datetime.now().strftime("%Y-%m-%d %H:%M"), version=APP_VERSION, run=run)
    block = ("CONFIG = " + py_literal(config)) if lang == "python" else ("CONFIG <- " + r_literal(config))
    return text.replace("#@@HEADER@@", header, 1).replace("#@@CONFIG@@", block, 1)


def script_name(config: dict, lang: str) -> str:
    kind = "index" if config["report_type"] == "sti_index" else "forecast"
    return f"reproduce_{kind}_{config['state']}{LANGS[lang]}"


README = """# Reproduction code: {title}

Configuration **{hash}** (the same hash is in the footer of the PDF report and in `config.json`).

## Run

1. Unzip this bundle and `parquet_data.zip` into the same folder: `parquet_data/` then sits beside this bundle's
   folder, where the scripts look for it (they also look inside their own folder, or set `STIF_DATA_DIR`).
2. Run either script, or both; each writes its tables (CSV) and figures (PNG) to its own folder, `{out}_python/` or
   `{out}_R/`, so the two can be compared file by file.
{runs}

Each script checks the md5 of the data files it reads and warns if they differ from the files the report used.

## What agrees with the report

{agree}

## Packages

- Python: {py_pkgs}
- R: {r_pkgs}

NOTE: to use another language or environment, paste a script into an LLM and ask it to convert it to the program of
your choice, then compare the converted script's CSV outputs with these.
"""

AGREE = {
    "sti_index": (
        "- Python: every number, including the wild-cluster-bootstrap p-values and intervals (same random stream as the "
        "app).\n"
        "- R: county and regional indexes, Tables 1 and 3, slopes, R², CR2 standard errors, Satterthwaite df and "
        "intervals, robustness, cross-sections, the 2024 STI forecast, Table A1 and the index-performance check agree "
        "to rounding. Bootstrap p-values and intervals, and placebo rejection rates, use R's random-number generator, "
        "so they agree in distribution, not digit for digit.\n"
        "- Multiple imputation (the default suppression mode): the imputations are an input (imputations.csv, drawn by "
        "the app); the Python script recomputes every estimate on each completed panel and pools by Rubin's rules, "
        "reproducing the report exactly. The R script does not have that path yet and stops with a message; rebuild "
        "the report in exclude mode for an R reproduction.\n"
        "- 2024 STI values forecast by region (Ridge / LASSO / elastic net, the default since D-45): the forecasts are "
        "an input (sti_forecasts_2024.csv: each county's 2024 value, its 95% interval, its region and the model that "
        "made it); both scripts read them in place of refitting, so everything downstream agrees as above. To check "
        "the forecasts themselves, build the Forecasts tab's reproduction code for that STI with the region's counties "
        "as the pool.\n"
        "- Index LASSO (when the report has that section, D-85): the LASSO path, the lags selected, the OLS fits, the "
        "rolling-origin forecasts and the ACF and PACF agree exactly in Python and to rounding in R, in exclude mode; "
        "under multiple imputation the Python script runs every panel as the app does, the R script stops as above.\n"
        "- Suggested regions (when the app drew them, D-86): both scripts draw the suggestion again from the data and "
        "write region_suggestion.csv, with each county's level, its suggested region and the region used. They print the "
        "report's warnings, and write them to WARNINGS.txt."),
    "ml_forecast": (
        "- Python: every forecast, interval, penalty and coefficient (scikit-learn with the app's settings and the "
        "app's year folds written out explicitly).\n"
        "- R: the design matrix, the naive benchmark, Ridge (closed form) and its intervals, Moran's I and the LISA "
        "statistics agree to rounding. LASSO and elastic net use glmnet with the penalty mapped to scikit-learn's "
        "objective; their forecasts agree to about 1e-4 on the log scale, scikit-learn's default convergence "
        "tolerance. Where two grid penalties tie in cross-validation within that tolerance, the languages can choose "
        "different penalties (a tightly converged scikit-learn makes R's choice), and that year's LASSO or elastic-net "
        "forecasts then differ by more. Permutation p-values use each language's random numbers, so they agree in "
        "distribution, not digit for digit."),
}
PKGS = {"sti_index": ("pandas, numpy, scipy, pyarrow, matplotlib", "arrow (or nanoparquet), ggplot2, jsonlite"),
        "ml_forecast": ("pandas, numpy, scipy, pyarrow, scikit-learn, matplotlib",
                        "arrow (or nanoparquet), glmnet, ggplot2")}


def bundle(config: dict, record: dict, langs: list[str], extras: dict[str, str] | None = None) -> tuple[bytes, str]:
    """A zip with the chosen scripts, config.json (the report's full record) and a README. Returns (bytes, name)."""
    langs = [l for l in ("python", "r") if l in langs] or ["python", "r"]
    kind = config["report_type"]
    out = f"output_{'index' if kind == 'sti_index' else 'forecast'}_{config['state']}"
    title = (f"STI Index, {config['state_name']}" if kind == "sti_index"
             else f"county forecasts, {config['state_name']}")
    runs = "\n".join(f"   - `{'python' if l == 'python' else 'Rscript'} {script_name(config, l)}`" for l in langs)
    readme = README.format(title=title, hash=config["config_hash"], out=out, runs=runs, agree=AGREE[kind],
                           py_pkgs=PKGS[kind][0], r_pkgs=PKGS[kind][1])
    tag = "index" if kind == "sti_index" else "forecast"
    top = f"stif_code_{tag}_{config['state']}_{config['config_hash']}"      # one folder per bundle: no clashes
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for l in langs:
            z.writestr(f"{top}/{script_name(config, l)}", script(config, l))
        z.writestr(f"{top}/config.json", json.dumps(record, indent=2, default=str))
        z.writestr(f"{top}/README.md", readme)
        for name, text in (extras or {}).items():
            z.writestr(f"{top}/{name}", text)
    return buf.getvalue(), f"{top}.zip"


def index_bundle(run: dict, record: dict, langs: list[str], lasso=None, pooled=None) -> tuple[bytes, str]:
    return bundle(index_config(run, record, lasso, pooled), record, langs, index_extras(run))


def forecast_bundle(ctx: dict, record: dict, langs: list[str]) -> tuple[bytes, str]:
    return bundle(forecast_config(ctx, record), record, langs)


# ---------------------------------------------------------------------------------------------------------------------
# parquet_data.zip
# ---------------------------------------------------------------------------------------------------------------------
DATA_README = """# parquet_data

Copies of the data files Shiny-HIV runs off, built {built} (app {version}). Unzip next to a reproduction script so
that this folder is `parquet_data/` beside it.

| File | Bytes | md5 |
| --- | --- | --- |
{rows}

Sources: CDC NCHHSTP AtlasPlus county data (HIV 2008-2024, chlamydia, gonorrhea and primary & secondary syphilis
2000-2023); population denominators implied by AtlasPlus rates, the 2020 Census and ACS 5-year estimates (B01003,
2010-2024); Census cartographic boundary files and the Census county adjacency file (2025).
{restricted}
"""

RESTRICTED_NOTE = """
**PS21-2102 extracts:** the `ehe/` files are extracts of the PS21-2102 workbook used for the EHE and CBO features
(public data assembled by Seth Meyer; published in the app's data release, D-62). The reproduction scripts do not
read them.
"""


def data_zip(include_restricted: bool = True) -> bytes:
    """parquet_data.zip: every data file the app runs off (layout as in data/), a manifest with md5 sums, a README."""
    files = [f for f in DATA_FILES if data.STORE.exists(DATA / f) and (include_restricted or f not in RESTRICTED)]
    buf = io.BytesIO()
    rows = []
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for rel in files:
            p = DATA / rel
            if data.STORE.remote:                          # the release's bytes (SHA-256 checked on read)
                z.writestr(f"parquet_data/{rel}", data.STORE.read_bytes(p))
            else:
                z.write(p, f"parquet_data/{rel}")
            rows.append(f"| `{rel}` | {data.STORE.size(p):,} | `{md5(p)}` |")
        z.writestr("parquet_data/README.md", DATA_README.format(
            built=datetime.now().strftime("%Y-%m-%d"), version=APP_VERSION, rows="\n".join(rows),
            restricted=RESTRICTED_NOTE if any(f in RESTRICTED for f in files) else ""))
    return buf.getvalue()
