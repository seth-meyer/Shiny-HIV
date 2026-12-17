"""
scripts/build_manual.py -- build docs/USER_MANUAL.ipynb, the hands-on user manual of Shiny-HIV.

    uv run python scripts/build_manual.py --refresh     # 1. run the California examples headless (a few minutes)
    uv run python scripts/build_manual.py               # 2. write the notebook from the cached runs (seconds)

    uv run python scripts/build_manual.py --pages p08_forecasts --out /tmp/x.ipynb   # check one page

The manual teaches a medical-research reader how to read every panel of the app, page by page, with one worked
example: the California preset (base year 2010, CR2, multiple imputation, unweighted, AtlasPlus 13+ population
for 2010, Mono County in R4). Each panel shows what you get (drawn by the app's own figure and table
functions, stif/figures.py, stif/sti_index.py, ..., so a map in the manual is the map the app draws) and what it
means, then what it can and cannot tell you, the clicks in the app, a model sentence for a paper, and self-checks;
teaching figures (dropdowns, sliders) and "Try it" cells let the reader practise. The pages are modules in
scripts/manual_pages/ (p00_front ... p95_audit), written with the API in scripts/manual_pages/common.py (D-70).

Step 1 runs the slow parts once, exactly as the app's buttons do (stif/pipeline.py), and caches them in
docs/manual_cache/ (git-ignored, like the notebook for now): the STI Index run, Index OLS and pooled OLS on that run, a
forecast run, the specification comparison and Moran's I. Nothing is written to reports/. Step 2 writes the notebook
with Python's json module: it runs each code cell once, in order, in one namespace, and saves the cell's result as its
output (Plotly figures as interactive figures, tables as HTML), so the notebook opens with every figure drawn and can be
re-run top to bottom in the project environment; nbformat (a dev dependency) validates the result.

Every number in the prose comes from the cached runs and is cited with its configuration hash.

Build provenance (D-77): step 1 stores, with the runs, what they were computed from: a fingerprint of every module of
the app's package (stif/), of uv.lock, of each data file, and the example's settings. Step 2 compares them with this
checkout and refuses a cache built from anything else, naming what changed; `--refresh` is the remedy. So a manual
cannot quote numbers, or a version, that the app it ships with does not produce.

# R: the same pattern is rmarkdown::render() of an .Rmd whose chunks read cached results (saveRDS / readRDS).
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
import pickle
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("SHINY_HIV_REPORT_ARCHIVE", "off")        # the examples are never archived in reports/
sys.path.insert(0, str(ROOT / "scripts"))
from manual_pages.common import K_SMALL, Manual, and_list, low          # noqa: E402  (the page API, D-70)


NOTEBOOK = ROOT / "docs" / "USER_MANUAL.ipynb"
CACHE = ROOT / "docs" / "manual_cache"
STATE = "CA"
FORECAST_COUNTY = "06037"                                        # Los Angeles: the model-comparison county
FORECAST_MODELS = ("Ridge", "LASSO", "Elastic net")
# The STI Index example is the California preset (Seth, 2026-12-03; named so in D-75): the settings of the archived
# run 3a9da21e9bdf. Base year 2010, CR2, multiple imputation, unweighted, AtlasPlus 13+ population for 2010, and
# Mono County in R4: the app's preset regions since D-71 (config.PRESET_REGION_CHANGES).
ARCHIVED_RUN = "3a9da21e9bdf"
PRESET = dict(base_year=2010, weighted=False, pop_source="atlas_13plus", pop_year=2010, inference="CR2")


# =====================================================================================================================
# Build provenance (D-77): a cache is used only with the code, dependencies, data and settings that computed it
# =====================================================================================================================
def _without_docstrings(tree: ast.AST) -> ast.AST:
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) \
                    and isinstance(first.value.value, str):
                node.body = node.body[1:] or [ast.Pass()]
    return tree


def code_fingerprints(root: Path = ROOT) -> dict[str, str]:
    """{"stif/...py": SHA-256 of the module's syntax tree without docstrings} for every module of the app's package,
    the interface included (the forecast example uses the Forecasts tab's default counties). Comments, docstrings
    and layout do not change a fingerprint; any statement, name or other string literal does. ast.dump can differ
    between Python minor versions, which then asks for a refresh.
    # R: sapply(files, \\(f) digest::digest(deparse(parse(f, keep.source = FALSE)), algo = "sha256"))"""
    out = {}
    for f in sorted((root / "stif").rglob("*.py")):
        tree = _without_docstrings(ast.parse(f.read_text(encoding="utf-8")))
        out[f.relative_to(root).as_posix()] = hashlib.sha256(ast.dump(tree).encode()).hexdigest()
    return out


def provenance(root: Path = ROOT) -> dict:
    """What the cached runs depend on: the package's code, the locked dependencies (uv.lock: numpy, scipy, ... and
    the release number), the data files (data.data_versions(), the SHA-256 the records carry, D-59) and the
    example's settings.
    # R: list(code = code_fingerprints(), dependencies = digest::digest(file = "renv.lock", algo = "sha256"), ...)"""
    from stif import data
    lock = root / "uv.lock"
    return {"code": code_fingerprints(root),
            "dependencies": hashlib.sha256(lock.read_bytes()).hexdigest() if lock.exists() else "missing",
            "data": data.data_versions(),
            "settings": {"state": STATE, "preset": dict(PRESET), "forecast_county": FORECAST_COUNTY,
                         "forecast_models": list(FORECAST_MODELS)}}


def stale(built: dict | None, now: dict) -> list[str]:
    """What differs between the provenance a cache was built with and this checkout's, one line per kind (empty:
    the cache is current).
    # R: Filter(Negate(is.null), list(code = setdiff_names(built$code, now$code), ...))"""
    if not built:
        return ["the cache was written before its provenance was recorded (D-77)"]
    out = []

    def changed(a: dict, b: dict) -> list[str]:
        return [k + (" (new)" if k not in a else " (removed)" if k not in b else "")
                for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]

    for kind, label in (("code", "code"), ("data", "data files"), ("settings", "the example's settings")):
        diff = changed(built.get(kind) or {}, now.get(kind) or {})
        if diff:
            out.append(f"{label}: " + ", ".join(diff))
    if built.get("dependencies") != now.get("dependencies"):
        out.append("dependencies: uv.lock")
    return out


# =====================================================================================================================
# Step 1: the California examples, run headless exactly as the app's buttons run them
# =====================================================================================================================
def release_label() -> str:
    """Name the data the examples were computed from (audit A01). Remote mode reads the release itself. A local data
    folder is named as the pinned release only when every data file's SHA-256 matches that release's manifest
    (Data Reconstruction Kit/release_manifest_<release>.json) and no file is missing; otherwise it says it is not.
    # R: all(digest::digest(file = f, algo = "sha256") == manifest$files[[basename(f)]]$sha256)"""
    from stif import data
    from stif.config import DATA_DIR, DATA_RELEASE
    if data.STORE.remote:
        return data.STORE.label()
    mpath = ROOT / "Data Reconstruction Kit" / f"release_manifest_{DATA_RELEASE}.json"
    if not mpath.exists():
        return f"local data folder (no manifest for release {DATA_RELEASE} to compare with)"
    m = json.loads(mpath.read_text())
    root = DATA_DIR if data.STORE.settings.local_root is None else Path(data.STORE.settings.local_root)

    def sha(path: Path) -> str | None:
        return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None
    bad = sorted(k for k, v in m["files"].items() if sha(root / k) != v["sha256"])
    if not bad:
        return (f"data release {m['dataset']} {m['release']} (local copy; all {len(m['files'])} files match its "
                "manifest by SHA-256)")
    return (f"local data folder ({len(bad)} of {len(m['files'])} files differ from release {m['release']}'s "
            "manifest)")


def refresh() -> dict:
    """Run and cache every example the manual shows; return the facts the prose quotes.

    # R: run <- run_index(cfg); saveRDS(run, "docs/manual_cache/index_run.rds")
    """
    from stif import config, data, pipeline, records
    from stif import forecast as fc
    from stif import index_ols as io
    from stif import moran as mo
    from stif import pooled_ols as po
    from stif.tabs import forecast_tab

    CACHE.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    built_from = provenance()                       # before the runs: the code they import is what is on disk now

    def log(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    # ---- STI Index: the California preset (preset regions, D-14, D-71) ----------------------------------------------
    cfg = pipeline.default_index_config(STATE, **PRESET)                # preset regions (Mono in R4, D-71)
    assert dict(cfg.assignment)["06051"] == "R4" and {k: getattr(cfg, k) for k in ("base_year", "pop_source")} == \
        {k: config.PRESET_BASE[STATE][k] for k in ("base_year", "pop_source")}, "the app's preset settings changed"
    log(f"STI Index run: {STATE}, base {cfg.base_year}, {cfg.mode}, {cfg.inference}, 2024 STIs '{cfg.sti_forecast}'")
    run = pipeline.run_index(cfg)
    rec = records.index_record(run["res"], run["pc"])
    log(f"STI Index done: configuration {rec['config_hash']}")

    ols_cfg = io.OLSConfig()                                             # the tab's defaults: primary models, 2008-2024
    ols_res = pipeline.run_index_ols(run, ols_cfg)
    ols_rec = records.index_record(run["res"], run["pc"], ols=ols_cfg, report_type="sti_index_ols")
    pooled_cfg = po.PooledConfig(po.main_years(run["res"]))              # the scatter slider's full range
    pooled_res = pipeline.run_pooled_ols(run, pooled_cfg)
    pooled_rec = records.index_record(run["res"], run["pc"], pooled=pooled_cfg, report_type="sti_index_pooled_ols")
    log(f"Index OLS {ols_rec['config_hash']}, pooled OLS {pooled_rec['config_hash']}")

    # ---- Forecasts: HIV diagnoses, the app's default specification, all three models -------------------------------
    spec = fc.Spec(target="hiv_diagnoses", covariates=("chlamydia", "gonorrhea", "syphilis"), mode="exclude")
    frun = pipeline.run_forecast(STATE, spec, FORECAST_MODELS, "state")
    act = frun["actual"]
    year_t = int(act.loc[act["rate"].notna(), "year"].max()) - 1            # the app's default slider value
    basket = sorted(forecast_tab.default_basket(STATE))                       # the app's default selection: EHE counties
    log(f"forecast run done (data through {year_t})")
    ablation = fc.compare_specs(tuple(frun["pool"]), spec, "Ridge")
    ctx = pipeline.ml_context(frun, year_t, FORECAST_COUNTY, basket, ablation, "Ridge")
    frec = records.ml_record(ctx, ["all"], cfg)
    log(f"specification comparison done; forecast configuration {frec['config_hash']}")

    # ---- Moran's I (Population Dashboard): within the run's regions and across the state ----------------------------
    groups = mo.groups_from_run(run)
    moran = {"regions": mo.by_year(STATE, groups, "hiv_prevalence"),
             "state": mo.by_year(STATE, mo.state_group(STATE), "hiv_prevalence"),
             "lisa": mo.lisa(STATE, groups, "hiv_prevalence", 2023), "groups": groups}
    log("Moran's I done")

    cached = {"run": run, "rec": rec, "ols_cfg": ols_cfg, "ols_res": ols_res, "ols_rec": ols_rec,
              "pooled_cfg": pooled_cfg, "pooled_res": pooled_res, "pooled_rec": pooled_rec,
              "frun": frun, "fctx": ctx, "frec": frec, "moran": moran,
              "built": time.strftime("%Y-%m-%d %H:%M"), "data_release": release_label(),
              "provenance": built_from}
    with open(CACHE / "california.pkl", "wb") as fh:
        pickle.dump(cached, fh, protocol=pickle.HIGHEST_PROTOCOL)
    log(f"cached in {CACHE / 'california.pkl'} ({(CACHE / 'california.pkl').stat().st_size / 1e6:.1f} MB)")
    return cached


def load_cache() -> dict:
    """The cached California examples (step 1), refused unless they were computed from this checkout's code,
    dependencies, data and settings (D-77).
    # R: c <- readRDS("docs/manual_cache/california.rds"); if (length(stale(c$provenance, provenance()))) stop(...)"""
    p = CACHE / "california.pkl"
    if not p.exists():
        raise SystemExit(f"{p} is missing: run `uv run python scripts/build_manual.py --refresh` first.")
    with open(p, "rb") as fh:
        c = pickle.load(fh)
    why = stale(c.get("provenance"), provenance())
    if why:
        raise SystemExit(f"{p} (computed {c.get('built', '?')} by Shiny-HIV {c.get('rec', {}).get('app_version', '?')}) "
                         "does not match this checkout, so the manual would quote numbers this app does not produce:\n"
                         + "".join(f"  - {w}\n" for w in why)
                         + "Run `uv run python scripts/build_manual.py --refresh` (a few minutes), then build again.")
    return c


# =====================================================================================================================
# The numbers the prose quotes, read from the cached runs (so a rebuild after --refresh updates them)
# =====================================================================================================================
def facts(c: dict) -> dict:
    """Every number the manual's prose quotes, from the cached California runs.
    # R: a named list built from the cached results"""
    import numpy as np
    from stif import data
    from stif import suppression as sp
    from stif import sti_index as si
    from stif.config import LABEL, NAIVE, STIS

    run = c["run"]
    res, cfg, pc = run["res"], run["cfg"], run["pc"]
    lab = cfg.region_label
    names = data.county_names(STATE)
    F = {"h_ix": c["rec"]["config_hash"], "h_ols": c["ols_rec"]["config_hash"], "h_pool": c["pooled_rec"]["config_hash"],
         "h_fc": c["frec"]["config_hash"], "built": c["built"], "release": c["data_release"],
         "app_version": c["rec"]["app_version"], "base": cfg.base_year, "mode": cfg.mode,
         "regions": ", ".join(f"{lab(r)} ({len(v)})" for r, v in cfg.regions.items()),
         "n_regions": len(cfg.regions), "n_assigned": sum(len(v) for v in cfg.regions.values()),
         "n_counties": len(names), "k": K_SMALL,
         "smallest": min(((lab(r), len(v)) for r, v in cfg.regions.items()), key=lambda x: x[1])}

    def design(row) -> str:
        return f"{lab(row.region)}, {LABEL[row.hiv]} on {low(LABEL[row.sti])}"

    def iv(row, a="ci_l", b="ci_u") -> str:
        return f"[{getattr(row, a):.2f}, {getattr(row, b):.2f}]"

    # ---- regressions (year effects), two-way, robustness ------------------------------------------------------------
    sm = si.summary_facts(res)
    F.update({k: sm[k] for k in ("n_designs", "n_positive", "n_sig", "n_sig_hiv_diagnoses", "n_sig_hiv_prevalence",
                                 "n_hiv_diagnoses", "n_hiv_prevalence", "fe_n_shrink", "fe_n", "fe_n_negative")})
    F["fe_median_ratio"] = sm["fe_median_ratio"]
    # the observed-STI window beside the main sample: the same 24 designs without the forecast 2024 STI values (A05)
    alt = [s_ for s_ in res["samples"] if s_ != res["main_sample"]]
    if alt:
        a_ = res["results"]
        a_ = a_[(a_["sample"] == alt[0]) & (a_["counties"] > 1)]
        F.update({"alt_sample": alt[0], "alt_n_sig": int(((a_["ci_l"] > 0) | (a_["ci_u"] < 0)).sum()),
                  "chg24_med": sm["slope_change_2024_median"], "chg24_max": sm["slope_change_2024_max"]})
    m = res["results"]
    m = m[m["sample"] == res["main_sample"]].copy()
    # Holm's step-down correction over the main sample's designs: valid however the designs overlap (audit A06)
    pv = np.sort(m.loc[m["counties"] > 1, "p"].dropna().to_numpy())
    holm = 0
    for i_, p_ in enumerate(pv):
        if p_ > 0.05 / (len(pv) - i_):
            break
        holm += 1
    F["holm"], F["markov"] = holm, (0.05 * F["n_designs"] / F["n_sig"]) if F["n_sig"] else float("nan")
    # CR2 degrees of freedom, two-way interval widths and simulated coverage (audit A20, D-80)
    ok = m[m["counties"] > 1]
    F["df_min"], F["df_max"], F["n_df_lo"] = float(ok["df"].min()), float(ok["df"].max()), int((ok["df"] < 4).sum())
    tw_ = res["results_twfe"]
    tw_ = tw_[tw_["sample"] == res["main_sample"]].merge(ok, on=["region", "hiv", "sti"], suffixes=("_tw", ""))
    F["tw_wider"] = int(((tw_["ci_u_tw"] - tw_["ci_l_tw"]) > (tw_["ci_u"] - tw_["ci_l"])).sum())
    F["tw_cmp"] = len(tw_)
    sys.path.insert(0, str(ROOT / "scripts"))
    import audit_cr2_coverage
    cov = audit_cr2_coverage.main(c, write=False)
    F["cov_min"], F["cov_med"], F["cov_n"] = float(cov["coverage"].min()), float(cov["coverage"].median()), len(cov)
    F["cov_max"] = float(cov["coverage"].max())
    F["cov_lo_df_med"] = float(cov.loc[cov["df"] < 4, "coverage"].median())
    sig = (m["ci_l"] > 0) | (m["ci_u"] < 0)
    ex = m[sig].sort_values("p").iloc[0]
    F["ex_sig"] = f"{design(ex)}: slope {ex.slope:.2f}, 95% interval {iv(ex)}"
    ex = m[~sig & m["slope"].notna()].sort_values("slope", ascending=False).iloc[0]
    F["ex_null"] = f"{design(ex)}: slope {ex.slope:.2f}, 95% interval {iv(ex)}, from {int(ex.counties)} counties"
    lam = m.dropna(subset=["mi_lambda"]).sort_values("mi_lambda").iloc[-1]
    F["max_lambda"] = f"{lam.mi_lambda:.0%} ({design(lam)})"
    mi = res.get("mi") or {}
    F["M"] = int(mi.get("M") or 0)
    F["n_imputed"] = int(mi["diagnostics"]["n_suppressed"].sum()) if F["M"] else 0
    dg_ = mi["diagnostics"] if F["M"] else None                    # model checks (audit A04, D-81)
    F["mi_fits"] = int(dg_["fits"].sum()) if dg_ is not None else 0
    F["mi_unconv"] = int(dg_["fits_unconverged"].sum()) if dg_ is not None else 0
    F["mi_sep"] = int(dg_["n_separated"].sum()) if dg_ is not None else 0
    F["mi_models"] = int((dg_["n_suppressed"] > 0).sum()) if dg_ is not None else 0
    # the imputed county-years split by HIV measure: the total counts diagnoses and prevalence together (audit A18)
    by_hiv = mi["diagnostics"].groupby("hiv")["n_suppressed"].sum() if F["M"] else {}
    F["n_imp_dx"], F["n_imp_pv"] = (int(by_hiv.get(h, 0)) for h in ("hiv_diagnoses", "hiv_prevalence"))
    tf = si.twfe_facts(res)
    F.update({"tw_n": tf["n"], "tw_same": tf["same_sign"], "tw_sig": tf["n_sig"], "tw_sig_year": tf["n_sig_year"],
              "tw_ratio": tf["median_ratio"]})
    tw = res["results_twfe"]
    tw = tw[tw["sample"] == res["main_sample"]]
    j = m.merge(tw, on=["sample", "hiv", "sti", "region"], suffixes=("", "_fe"))
    flip = j[np.sign(j["slope"]) != np.sign(j["slope_fe"])].sort_values("slope").iloc[-1]
    F["ex_flip"] = (f"{design(flip)}: {flip.slope:.2f} with year effects, {flip.slope_fe:.2f} with county and year "
                    "effects")
    rb = res["robustness"]
    cross = rb[(rb["loo_min"] < 0) & (rb["loo_max"] > 0)]
    F["ex_loo"] = (f"{design(cross.iloc[0])}: slope {cross.iloc[0].slope:.2f}, but {cross.iloc[0].loo_min:.2f} to "
                   f"{cross.iloc[0].loo_max:.2f} when one county is dropped (most influential: "
                   f"{cross.iloc[0].loo_county})" if len(cross) else "")
    F["infl"] = ", ".join(f"{k} ({v})" for k, v in sm["influential"].items() if k)

    # ---- 2024 STI forecasts by region --------------------------------------------------------------------------------
    w = res["sti_forecast"]["winners"]
    lose = []
    for _, r in w.iterrows():
        if not r["fallback"] and r[f"rmse {r['model']}"] >= r[f"rmse {NAIVE}"]:
            lose.append(f"{lab(r['region'])} {low(LABEL[r['disease']])} (RMSE {r[f'rmse ' + r['model']]:.3f} for "
                        f"{r['model']}, {r[f'rmse {NAIVE}']:.3f} for the naive forecast)")
    F["n_winners"], F["naive_wins"] = len(w), lose
    F["model_counts"] = and_list(f"{k} in {v}" for k, v in w["model"].value_counts().items())

    # ---- trends and composition --------------------------------------------------------------------------------------
    ri = res["region_index"]
    y23 = ri[ri["year"] == 2023]
    F["trend"] = {j_: (y23.loc[y23["disease"] == j_, "w_bar"].min(), y23.loc[y23["disease"] == j_, "w_bar"].max())
                  for j_ in ("hiv_diagnoses", "hiv_prevalence", *STIS)}
    hd = ri[(ri["disease"] == "hiv_diagnoses")].set_index(["region", "year"])
    comp = []
    for r in cfg.regions:
        a, b = hd.loc[(r, cfg.base_year)], hd.loc[(r, 2023)]
        comp.append((abs(int(a.n_obs) - int(b.n_obs)), r, int(a.n_obs), int(b.n_obs),
                     int(a.n_obs + a.get("n_imputed", 0)), int(b.n_obs + b.get("n_imputed", 0))))
    _, r, nb, n23, tb, t23 = max(comp)
    F["comp"] = {"region": lab(r), "pub_base": nb, "pub_2023": n23, "all_base": tb, "all_2023": t23}
    sizes = {r: len(v) for r, v in cfg.regions.items()}
    h = ri[ri["disease"].str.startswith("hiv") & (ri["year"] >= 2008)]
    F["full_coverage"] = bool(((h["n_obs"] + h["n_imputed"]) >= h["region"].map(sizes)).all())

    # ---- pooled OLS, Index OLS, performance --------------------------------------------------------------------------
    pc_ = c["pooled_res"]["coefs"]
    ps = pc_[pc_["term"] == "slope"].merge(m[["hiv", "sti", "region", "slope"]], on=["hiv", "sti", "region"])
    F["pool_sig"] = int(((ps["ci_l"] > 0) | (ps["ci_u"] < 0)).sum())
    F["pool_n"] = len(ps)
    F["pool_same"] = int((np.sign(ps["est"]) == np.sign(ps["slope"])).sum())
    F["pool_years"] = "-".join(str(y) for y in c["pooled_cfg"].years)
    of = c["ols_res"]["fits"]
    pv, dg = of[of["hiv"] == "hiv_prevalence"], of[of["hiv"] == "hiv_diagnoses"]
    F["ols"] = {"df": int(of["df"].iloc[0]), "n": int(of["n"].iloc[0]),
                "prev_r2": (pv["r2"].min(), pv["r2"].max()), "prev_pF": pv["p_F"].max(),
                "diag_pF": (dg["p_F"].min(), dg["p_F"].max()), "vif": (of["vif"].min(), of["vif"].max()),
                "dw_low": [f"{lab(r.region)} {LABEL[r.hiv]} ({r.dw:.2f})" for r in of.itertuples()
                           if abs(r.dw - 2) > 1]}
    sk = pc.groupby("weighting")["skill"].median()
    piv = pc.pivot_table(index=["hiv", "sti", "region"], columns="weighting", values="skill").dropna()
    F["perf"] = {"unw": sk.get("unweighted", np.nan), "wtd": sk.get("population-weighted", np.nan),
                 "better": int((piv["population-weighted"] > piv["unweighted"]).sum()), "n": len(piv),
                 "neg_unw": int((pc[pc["weighting"] == "unweighted"]["skill"] <= 0).sum()),
                 "n_unw": int((pc["weighting"] == "unweighted").sum()), "years": "-".join(map(str, cfg.eval_years))}

    # ---- forecasts ---------------------------------------------------------------------------------------------------
    ctx = c["fctx"]
    t = ctx["table"]
    star = [col for col in t.columns if "★" in col][0]
    yt = ctx["year_t"]

    def cell(stat, col=star):
        return t.loc[t["Statistic"] == stat, col].iat[0]
    F["fc"] = {"year_t": yt, "county": names.get(ctx["county"], ctx["county"]), "pick": ctx["pick"],
               "reason": ctx["reason"], "forecast": cell(f"Forecast {yt + 1}"), "actual": cell(f"Actual {yt + 1}"),
               "interval": cell(f"95% interval {yt + 1}"), "pool": len(ctx["pool"]), "basket": len(ctx["basket"]),
               "first": ctx["bt"]["first_forecast"], "naive_forecast": cell(f"Forecast {yt + 1}", "Naive (last value)")}
    co = ctx["bt"]["coefs"]
    co = co[co["year"] == yt + 1].assign(a=lambda d: d["coef"].abs())
    ranks = {m: next((i for i, f in enumerate(g.sort_values("a", ascending=False)["feature"])
                      if not f.startswith("HIV")), len(g)) for m, g in co.groupby("model")}
    F["coef_own"] = min(ranks.values())       # in every model, this many top coefficients are the county's own HIV terms
    ab = ctx["ablation"]
    F["ab"] = [(r["Specification"], r["RMSE (log)"], r["Skill vs naive"]) for _, r in ab.iterrows()]
    mr, rr = ctx["moran"]
    a, b = mr[mr["year"] == yt].iloc[0], rr[rr["year"] == yt].iloc[0]
    F["fc_moran"] = {"I": a.I, "p": a.p_sim, "rI": b.I, "rp": b.p_sim, "n_resid_sig": int((rr["p_sim"] < 0.05).sum()),
                     "n_resid": len(rr)}
    li = ctx["lisa"]
    F["fc_hh"] = ", ".join(names.get(f, f) for f in li.loc[li["cluster"] == "HH", "fips"]) or "none"

    # ---- Population Dashboard ----------------------------------------------------------------------------------------
    p = data.population()
    ps_ = p[(p["state"] == STATE) & (p["source"] == "acs5") & (p["year"] == 2024)]
    e = data.ehe_counties()
    e = e[e["state_abbr"] == STATE]
    tier = data.ehe_tiers()
    cb = data.ehe_cbos()
    cb = cb[cb["state_abbr"] == STATE]
    F["pop"] = {"total": ps_["population"].sum(), "n_ehe": int(e["ehe"].sum()),
                "ehe_names": ", ".join(sorted(e.loc[e["ehe"] == 1, "county_name"].str.replace(" County", ""))),
                "share_ehe": ps_.loc[ps_["fips"].isin(e.loc[e["ehe"] == 1, "GEOID"]), "population"].sum()
                / ps_["population"].sum(),
                "n_cbo": len(cb), "n_cbo_counties": int((e["cbo_count"] > 0).sum()),
                "cbo_counties": ", ".join(f"{n.replace(' County', '')} ({k})" for n, k in
                                          e.loc[e["cbo_count"] > 0, ["county_name", "cbo_count"]].itertuples(index=False)),
                "status": tier.loc[tier["state"] == STATE, "ehe_status"].iat[0], "rural": int(e["rural"].sum()),
                "largest_non_ehe": tier.loc[tier["state"] == STATE, "largest_non_ehe_county"].iat[0]}
    t_ = p[p["state"] == STATE].groupby(["source", "year"])["population"].sum().unstack(0)
    both = t_[["acs5", "atlas_total"]].dropna()
    s13 = (t_["atlas_13plus"] / t_["atlas_total"]).dropna()
    F["popsrc"] = {"gap": float(((both["acs5"] - both["atlas_total"]).abs() / both["atlas_total"]).max()),
                   "years": f"{both.index.min()}-{both.index.max()}", "s13": (float(s13.min()), float(s13.max()))}
    mo_ = c["moran"]
    st, rg = mo_["state"], mo_["regions"]
    s23 = st[st["year"] == 2023].iloc[0]
    F["moran"] = {"I": s23.I, "p": s23.p_sim, "n_sig_years": int((st["p_sim"] < 0.05).sum()), "n_years": len(st),
                  "regions": "; ".join(f"{lab(r.group)} I = {r.I:.2f} (p = {r.p_sim:.3f})"
                                       for r in rg[rg["year"] == 2023].itertuples()),
                  "region_sig": int((rg[rg["year"] == 2023]["p_sim"] < 0.05).sum()),
                  "hh": ", ".join(names.get(f, f) for f in mo_["lisa"].loc[mo_["lisa"]["cluster"] == "HH", "fips"])}

    # ---- Data & suppression ------------------------------------------------------------------------------------------
    d = data.state_frame(STATE, cfg.mode)
    u = d[d["disease"] == "hiv_diagnoses"]
    s = u[u["year"] == 2023]["obs_status"].astype(str).value_counts()
    prof = sp.county_profile(u)
    top = prof.sort_values("share_suppressed", ascending=False).iloc[0]
    tm = sp.transition_matrix(u)
    F["data"] = {"pos": int(s.get("positive", 0)), "zero": int(s.get("zero", 0)), "sup": int(s.get("suppressed", 0)),
                 "na": int(s.get("not_available", 0)), "top": names.get(top.fips, top.fips),
                 "top_n": int(top.n_suppressed), "top_years": int(top.n_years),
                 "always_pos": int((prof["profile"] == "always_positive").sum()),
                 "z_to_s": tm.loc["zero", "suppressed"], "s_to_s": tm.loc["suppressed", "suppressed"]}
    pa = p[(p["state"] == STATE) & (p["source"] == "acs5") & (p["year"] == 2023)].set_index("fips")["population"]
    y_ = u[u["year"] == 2023]
    med = y_.assign(pop=y_["fips"].map(pa)).groupby(y_["obs_status"].astype(str))["pop"].median()
    F["data"].update(med_sup=float(med.get("suppressed", np.nan)), med_pos=float(med.get("positive", np.nan)))
    for mode in ("lower", "upper"):
        dm = data.state_frame(STATE, mode)
        dm = dm[(dm["disease"] == "hiv_diagnoses")]
        F["data"][f"mean_{mode}"] = float(dm.loc[dm["year"] == dm["year"].max(), "rate_used"].mean())
    F["data"]["last_year"] = int(u["year"].max())
    return F


# =====================================================================================================================
# Notebook machinery: running the code cells once to save their outputs, and writing the JSON
# =====================================================================================================================
def _trim_geojson(fig_json: dict) -> dict:
    """Keep only the geojson features a map trace draws (each trace carries its own copy of the state's counties), so
    the saved notebook stays small. The figure looks and behaves the same."""
    def trim(tr):
        gj, locs = tr.get("geojson"), tr.get("locations")
        if isinstance(gj, dict) and locs is not None:
            keep = set(map(str, locs))
            tr["geojson"] = {**gj, "features": [f for f in gj["features"] if str(f.get("id")) in keep]}
    for tr in fig_json.get("data", []):
        trim(tr)
    return fig_json


def _mime(value) -> dict:
    """The output bundle Jupyter would save for a cell's last value: Plotly figures as interactive figures (the
    plotly_mimetype renderer, which VS Code and JupyterLab draw), tables as HTML."""
    import pandas as pd
    import plotly.graph_objects as go
    import plotly.io as pio
    if isinstance(value, go.Figure):
        bundle = pio.renderers["plotly_mimetype"].to_mimebundle(value.to_dict())
        key = "application/vnd.plotly.v1+json"
        return {key: _trim_geojson(bundle[key]), "text/plain": ["<Figure: run the cell to redraw>"]}
    if isinstance(value, pd.DataFrame):
        return {"text/html": value.to_html(index=False, na_rep="—", escape=True, border=0, classes="dataframe"),
                "text/plain": value.to_string(index=False)}
    return {"text/plain": repr(value)}


def execute(cells: list[dict]) -> None:
    """Run every code cell once, in order, in one namespace (as a kernel would, with the notebook's folder as the
    working directory), and save each cell's printed text and last value as its outputs."""
    import contextlib
    import io as _io
    ns: dict = {"__name__": "__main__"}
    here = Path.cwd()
    os.chdir(NOTEBOOK.parent)
    try:
        n = 0
        for cell in cells:
            if cell["cell_type"] != "code":
                continue
            n += 1
            tree = ast.parse(cell["source"])
            last = tree.body.pop() if tree.body and isinstance(tree.body[-1], ast.Expr) else None
            buf = _io.StringIO()
            with contextlib.redirect_stdout(buf):
                exec(compile(tree, f"<manual cell {n}>", "exec"), ns)
                value = eval(compile(ast.Expression(last.value), f"<manual cell {n}>", "eval"), ns) if last else None
            outs = []
            if buf.getvalue():
                outs.append({"output_type": "stream", "name": "stdout", "text": buf.getvalue()})
            if value is not None:
                outs.append({"output_type": "execute_result", "execution_count": n, "metadata": {},
                             "data": _mime(value)})
            cell["outputs"], cell["execution_count"] = outs, n
    finally:
        os.chdir(here)


def _lines(text: str) -> list[str]:
    parts = text.split("\n")
    return [p + "\n" for p in parts[:-1]] + ([parts[-1]] if parts[-1] else [])


def write_notebook(cells: list[dict], path: Path) -> None:
    """nbformat 4.5 JSON, written with the json module."""
    out = []
    for i, c in enumerate(cells):
        c = {**c, "id": f"manual-{i:03d}", "source": _lines(c["source"])}
        for o in c.get("outputs", []):
            if o.get("output_type") == "stream":
                o["text"] = _lines(o["text"])
            for k, v in (o.get("data") or {}).items():
                if isinstance(v, str):
                    o["data"][k] = _lines(v)
        out.append(c)
    nb = {"cells": out, "nbformat": 4, "nbformat_minor": 5,
          "metadata": {"kernelspec": {"display_name": "Python 3 (Shiny-HIV .venv)", "language": "python",
                                      "name": "python3"},
                       "language_info": {"name": "python", "version": "3.13"},
                       "shiny_hiv_manual": {"built_by": "scripts/build_manual.py"}}}
    path.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")



SETUP = '''
# Setup: find the project, import the app's own modules, and load the cached California runs.
# The cache is this project's own file, written by `uv run python scripts/build_manual.py --refresh`.
# R: root <- here::here(); cache <- readRDS(file.path(root, "docs/manual_cache/california.rds"))
import pickle
import sys
from pathlib import Path

ROOT = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p / "shiny-hiv-app.py").exists())
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]          # the app's package (stif) and the manual's helpers

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio
from stif import data, figures, sti_forecast as sf, sti_index as si, suppression as sp
from stif import forecast as fc, index_ols as io, pooled_ols as po
from stif.config import (LABEL, MODEL_COLORS, POP_SOURCES, REGION_COLORS, REGION_RAMPS, STATUS_COLOR, STATUS_LABEL,
                         SUPPRESSION_MODES, UNASSIGNED_COLOR)
from stif.tabs.population_tab import COMBOS, LISA_COLORS, LISA_LABEL, OTHER_COLOR, OTHER_LABEL
# The manual's maps (scripts/manual_pages/maps.py): the app's maps with two zoom levels, base view and 2x (D-70)
from manual_pages.maps import NAMES, category_map, index_map, lock_zoom, region_map, status_map_years, value_map

pd.set_option("display.float_format", "{:,.3f}".format)
# Printed text wraps at 100 characters (VS Code does not wrap a cell's text output); otherwise print() as usual.
# R: options(width = 100); cat(strwrap(x, 100), sep = "\\n")
from manual_pages.common import wrapped_print as print
# Figures go to Jupyter as Plotly JSON; the mouse wheel scrolls the page, not the maps (map zoom: the buttons, D-70).
pio.renderers.default = "plotly_mimetype"
pio.renderers["plotly_mimetype"].config = {"scrollZoom": False, "displaylogo": False}
with open(ROOT / "docs" / "manual_cache" / "california.pkl", "rb") as fh:
    cache = pickle.load(fh)
run = cache["run"]
res, cfg, pc = run["res"], run["cfg"], run["pc"]
print(f"California examples, built {cache['built']} ({cache['data_release']}). Base year {cfg.base_year}. "
      "Configuration hashes:")
for what, key in [("STI Index run", "rec"), ("Index OLS", "ols_rec"), ("Pooled OLS", "pooled_rec"),
                  ("Forecasts", "frec")]:
    print(f"  {what:14s} {cache[key]['config_hash']}")
'''


# =====================================================================================================================
# The manual: pages in reading order, one module each in scripts/manual_pages/ (D-70)
# =====================================================================================================================
PAGES = ["p00_front", "p01_start", "p05_index_basics", "p06_index_association", "p07_index_models", "p08_forecasts",
         "p09_population", "p10_data", "p11_wrapup", "p90_reference", "p95_audit"]


def build(c: dict, pages: list[str] | None = None) -> Manual:
    """Every page's cells, in order: the title page, the table of contents, the setup cell, then the other pages.
    `pages` builds only those pages (the setup cell first), for checking one page at a time.
    # R: purrr::walk(pages, \\(p) source(p)$value(M, F, c))"""
    import importlib
    F = facts(c)
    M = Manual()
    pages = pages or PAGES
    toc = None
    if "p00_front" not in pages:
        M.code(SETUP)
    for name in pages:
        try:
            mod = importlib.import_module(f"manual_pages.{name}")
        except ModuleNotFoundError as e:
            if e.name != f"manual_pages.{name}":
                raise
            print(f"  (page {name} not written yet: skipped)")
            continue
        mod.build(M, F, c)
        if name == "p00_front":
            toc = len(M.cells)
            M.md("(table of contents)")
            M.code(SETUP)
    if toc is not None:
        M.cells[toc]["source"] = M.toc_markdown()
    return M


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--refresh", action="store_true", help="re-run the California examples and cache them")
    ap.add_argument("--no-run", action="store_true", help="write the notebook without running its cells")
    ap.add_argument("--pages", help="comma-separated page modules to build (default: all), e.g. p08_forecasts")
    ap.add_argument("--out", help="write the notebook here instead of docs/USER_MANUAL.ipynb")
    a = ap.parse_args(argv)
    c = refresh() if a.refresh else load_cache()
    M = build(c, a.pages.split(",") if a.pages else None)
    if not a.no_run:
        execute(M.cells)
    out = Path(a.out).resolve() if a.out else NOTEBOOK
    write_notebook(M.cells, out)
    import nbformat                                   # dev dependency (D-69): the written JSON must be a valid notebook
    nbformat.validate(nbformat.read(out, as_version=4))
    n_code = sum(x["cell_type"] == "code" for x in M.cells)
    print(f"wrote {out}: {len(M.cells)} cells ({n_code} code), {len(M.rules)} rules, {len(M.qa)} questions, "
          f"{out.stat().st_size / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
