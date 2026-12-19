"""Configuration records: what every report records about itself (and the app's report log shows).

Required fields (Seth, 2026-11-18): selected state, counties, regional assignments, index base year, weighting
configuration, model specifications and evaluation period. Both report kinds carry every field; a field a report does
not use is still recorded (the current Index-tab settings) and marked as not used, so any report can be regenerated
from its record alone.

# R: the equivalent is a named list written with jsonlite::write_json(auto_unbox = TRUE).
"""
from __future__ import annotations

from . import data
from .config import (CV_FOLDS, INTERVAL, L1_RATIOS, MIN_TRAIN_YEARS, MODELS, NAIVE, POOLS, POP_SOURCES,
                     RIDGE_ALPHAS, SHORT, SPARSE_ALPHAS, SUPPRESSION_MODES, TIE_TOLERANCE, WEIGHT_TYPES)
from .reports import finalize_record


def _county_list(state: str, fips) -> list[dict]:
    names = data.county_names(state)
    return [{"fips": f, "county": names.get(f, f)} for f in sorted(fips, key=lambda f: names.get(f, f))]


def _any_county_list(fips) -> list[dict]:
    info = data.county_info().drop_duplicates("fips").set_index("fips")
    return [{"fips": f, "county": f"{info.at[f, 'county']}, {info.at[f, 'state']}" if f in info.index else f}
            for f in sorted(fips)]


def regional_block(index_cfg) -> tuple[dict, list[dict]]:
    if index_cfg is None:
        return {}, []
    names = index_cfg.names
    regs = {r: {"name": names.get(r, ""), "counties": _county_list(index_cfg.state, v)}
            for r, v in index_cfg.regions.items()}
    assigned = {f for f, _ in index_cfg.assignment}
    excluded = _county_list(index_cfg.state, [f for f in data.county_names(index_cfg.state) if f not in assigned
                                              and f in set(data.state_frame(index_cfg.state)["fips"])])
    return regs, excluded


def region_selection_block(index_cfg) -> dict:
    """{"region_selection": ...} when the regions were suggested by the app (D-86), else {}: a record without a
    suggestion has no such key, so every hash from before D-86 is unchanged.
    # R: if (!is.null(cfg$region_source)) rec$region_selection <- cfg$region_source"""
    src = getattr(index_cfg, "region_source", None)
    return {"region_selection": src.record()} if src is not None else {}


def weighting_block(index_cfg, notes=()) -> dict:
    if index_cfg is None:
        return {"enabled": False}
    return {"enabled": bool(index_cfg.weighted), "source": index_cfg.pop_source,
            "source_label": POP_SOURCES.get(index_cfg.pop_source, index_cfg.pop_source),
            "pop_year": index_cfg.pop_year_used, "weights": "fixed county populations P_i (Laspeyres-type)",
            "applies_to": "regional base mean, regional mean, regressions (WLS), predictive check",
            "notes": list(notes)}


def index_ols_block(ols_cfg, cfg) -> dict:
    """Index OLS is retired (D-85); kept so that the hash of an archived record can still be checked. What it says about the Index OLS models (D-50, D-52): settings and specifications only, so the block (and
    the hash) depends on the configuration, never on results."""
    from .archive.index_ols.model import DYNAMIC_OPTIONS
    o = ols_cfg.normalised()
    return {"years": list(o.years),
            "unit": "regional index series w_bar(j,R,t), one observation per year",
            "primary": "HIV(R,t) = b0(R) + bG G(R,t) + bC C(R,t) + bS S(R,t) + e, per region and HIV measure; b0(R) is "
                       "the region's intercept (fixed effect)",
            # D-52: recorded (and hashed) only when on, so every Index OLS hash cited before it is unchanged
            **({"primary_diagnoses_prev_lag": "HIV diagnoses(R,t) = b0(R) + bG G(R,t) + bC C(R,t) + bS S(R,t) + "
                                              "d PREV(R,t-1) + e; HIV prevalence index of t-1 read from the full series"}
               if o.diag_prev_lag else {}),
            "cross_stis": list(o.cross),
            "cross": ("HIV(k,t) = " + ("b0 + " if o.cross_intercept else "") + "sum_R bR STI(R,t) + e, per dependent "
                      "region k and STI" if o.cross else "not run"),
            "cross_intercept": o.cross_intercept if o.cross else None,
            "dynamic": [DYNAMIC_OPTIONS[d] for d in o.dynamic],
            "dynamic_interactions": "centred at the sample means; lag read from the full series" if o.dynamic else None,
            "estimator": "OLS; classical SE (s2 (X'X)^-1, df n - p); F of the slopes; Durbin-Watson; largest centred VIF",
            **({"imputation_pooling": "Rubin's rules (Barnard-Rubin df, nu_com = n - p); F by D1 (Li, Raghunathan and "
                                      "Rubin 1991), denominator df capped at n - p"} if cfg.mode == "impute" else {}),
            "point_size": "region population by year (sum of county populations, " +
                          POP_SOURCES.get(cfg.pop_source, cfg.pop_source) + ")"}


def index_lasso_block(lcfg, cfg) -> dict:
    """What the record says about Index LASSO (D-85): settings and specification only, never results."""
    from . import index_lasso as il
    c = lcfg.normalised()
    return {"regions": list(c.regions), "series": list(c.series), "section2": "run" if c.section2 else "not run",
            "unit": "regional index series w_bar(j,R,t), one observation per year; observed years only (no 2024 STI "
                    "forecasts)",
            "section1_model": f"w(j,R,t) on an intercept and its own lags t-1 to t-{max(il.LAGS)}, per region and "
                              "series",
            "selection": "LASSO on standardised lags, exact path, penalty with the smallest AICc; OLS refit on the "
                         "selected lags",
            "evaluation": f"rolling origin, one year ahead: standardisation, penalty, lags and coefficients from the "
                          f"years before the test year; first test year after {il.MIN_ROWS} usable years; benchmark "
                          "the last value observed",
            **({"section2_model": "HIV(R,t) on the lags of HIV and of the STIs selected in Section 1, by LASSO and by "
                                  "OLS (regression benchmark; t-tests, F-test of the STI lags); the rolling origin "
                                  "repeats the Section 1 selection on the years before each test year"}
               if c.section2 else {}),
            **({"imputation_pooling": f"a lag is selected when at least {il.KEEP_SHARE:.0%} of the panels keep it; LASSO "
                                      "coefficients and RMSE averaged; OLS by Rubin's rules, F by D1"}
               if cfg.mode == "impute" else {})}


def pooled_ols_block(pooled_cfg, cfg) -> dict:
    """What the record says about the pooled county-year OLS by region (D-53): settings and specification only."""
    p = pooled_cfg.normalised()
    return {"years": list(p.years),
            "unit": "county-years of the main regression's panel (both indexes observed) within the window",
            "model": "w_HIV(i,t) = a(R) + b(R,j) w_j(i,t) + e, one regression per region, HIV measure and STI j; a(R) "
                     "is the region's intercept (fixed effect); no year effects",
            "estimator": ("WLS, fixed base-year county populations" if cfg.weighted else "OLS, counties unweighted"),
            "inference": "CR2 clustered by county, Satterthwaite df, for both coefficients; none with fewer than 3 "
                         "counties (D-31)",
            **({"imputation_pooling": "Rubin's rules (Barnard-Rubin df, nu_com = the Satterthwaite df); R2 averaged"}
               if cfg.mode == "impute" else {})}


def index_record(res: dict, pc, ols=None, report_type: str = "sti_index", pooled=None, lasso=None) -> dict:
    """The STI Index record. `lasso` (index_lasso.LassoConfig) adds the Index LASSO block, only when the report shows
    its results, so other reports keep their hash (D-85). `ols` is the same for the retired Index OLS (D-50).
    `pooled` (pooled_ols.PooledConfig) adds the pooled county-year OLS block the same way (report type
    "sti_index_pooled_ols": its tables and reproduction code, D-53)."""
    cfg = res["cfg"]
    regs, excluded = regional_block(cfg)
    rec = {
        "report_type": report_type,
        "state": cfg.state,
        "counties_summary": f"{sum(len(v) for v in cfg.regions.values())} counties in {len(cfg.regions)} regions; "
                            f"{len(excluded)} not assigned",
        "counties": {"assigned": sum(len(v) for v in cfg.regions.values()), "not_assigned": len(excluded)},
        "regional_assignments": regs, "excluded_counties": excluded, "regional_assignments_used": True,
        **region_selection_block(cfg),
        "index_base_year": cfg.base_year,
        "weighting": weighting_block(cfg, res.get("weight_notes", [])),
        "suppression_mode": cfg.mode,
        **({"imputation": imputation_block(cfg, res)} if cfg.mode == "impute" else {}),
        "model_specifications": {
            "summary": f"{'WLS' if cfg.weighted else 'OLS'} of HIV index on STI index with year fixed effects, "
                       f"clustered by county; inference {res['method']}"
                       + (f", pooled over {res['mi']['M']} imputations by Rubin's rules"
                          if (res.get("mi") or {}).get("M") else ""),
            "regression": "w_HIV(i,t,R) = a(t,R) + b(R) w_STI(i,t,R) + e; year FE; county clusters",
            # D-60: a default output of every run, beside the year-effects model
            "regression_twfe": "w_HIV(i,t,R) = c(i,R) + a(t,R) + b(R) w_STI(i,t,R) + e; county and year FE; county "
                               "clusters; inference " + ("CR2 (Moore-Penrose square roots, county effects nested in "
                                                         "the clusters), Satterthwaite df"
                                                         if res["method"] == "CR2" else
                                                         "WCB, Webb weights, own random stream")
                               + (", pooled by Rubin's rules" if (res.get("mi") or {}).get("M") else ""),
            "inference": res["method"], "inference_setting": cfg.inference, "wcb_draws": cfg.wcb_draws,
            "wcb_weights": "Webb six-point", "placebo_reps": cfg.placebo_reps if cfg.inference == "placebo" else None,
            "placebo_draws": cfg.placebo_draws if cfg.inference == "placebo" else None,
            "sti_2024_forecast": (("Ridge / LASSO / elastic net per region and STI on log(1 + rate): own lags t-1..t-5 "
                                   "and the other two STIs at t-1 (no HIV), region's counties as the training pool; "
                                   "the model with the lowest rolling back-test RMSE (log scale, published county-"
                                   "years through 2023; ties within 2% to the sparser) gives each county's 2024 value "
                                   "and its 95% interval"
                                   if cfg.sti_forecast == "ml" else
                                   "OLS rate ~ prior-year rate per STI, state counties, 2015-2023, floored at 0")
                                  if cfg.forecast_2024 else "not used"),
            **({"sti_2024_forecast_method": cfg.sti_forecast} if cfg.forecast_2024 else {}),
            **({"sti_2024_forecast_models": sti_forecast_block(res)} if cfg.forecast_2024 and cfg.sti_forecast == "ml"
               else {}),
            "predictive_check": "WLS/OLS of w_HIV(t) on w_HIV(t-1), w_STI(t-1), rolling origin; rate-scale RMSE",
            "measures": "chlamydia, gonorrhea, P&S syphilis (2000-2023); HIV diagnoses, HIV prevalence (2008-2024)",
        },
        "evaluation_period": {
            "summary": f"regressions {', '.join(res['samples'])}; predictive check forecast years "
                       f"{cfg.eval_years[0]}-{cfg.eval_years[1]}",
            "regression_samples": list(res["samples"]), "main_sample": res["main_sample"],
            "predictive_check_years": list(cfg.eval_years),
            "sti_forecast_backtest_years": "last three published STI years",
        },
    }
    if ols is not None:
        rec["index_ols"] = index_ols_block(ols, cfg)
        a, b = ols.normalised().years
        if report_type == "sti_index_ols":
            rec["model_specifications"]["summary"] = (
                "Index OLS: regional HIV index on regional STI indexes, one observation per year"
                + (f", pooled over {res['mi']['M']} imputations by Rubin's rules" if (res.get("mi") or {}).get("M")
                   else "") + "; the index run's own regressions are recorded below")
            rec["evaluation_period"]["summary"] = f"Index OLS years {a}-{b}"
        rec["evaluation_period"]["index_ols_years"] = [a, b]
    if lasso is not None:
        rec["index_lasso"] = index_lasso_block(lasso, cfg)
    if pooled is not None:
        rec["pooled_ols"] = pooled_ols_block(pooled, cfg)
        a, b = pooled.normalised().years
        if report_type == "sti_index_pooled_ols":
            rec["model_specifications"]["summary"] = (
                "Pooled OLS by region: county HIV index on one STI index, county-years pooled, the region's "
                "intercept, CR2 by county" + (f", pooled over {res['mi']['M']} imputations by Rubin's rules"
                                              if (res.get("mi") or {}).get("M") else "")
                + "; the index run's own regressions are recorded below")
            rec["evaluation_period"]["summary"] = f"pooled OLS county-years {a}-{b}"
        rec["evaluation_period"]["pooled_ols_years"] = [a, b]
    return finalize_record(rec)


def sti_forecast_block(res: dict) -> dict:
    """The 2024 STI forecasts by region (D-45): the forecaster's settings and, per region x STI, the model chosen,
    its back-test and the RMSE of every model, so the record says which model made every 2024 value."""
    sf = res.get("sti_forecast") or {}
    w = sf.get("winners")
    chosen, detail = {}, []
    if w is not None and len(w):
        for _, q in w.iterrows():
            chosen.setdefault(q["region"], {})[q["disease"]] = q["model"]
            detail.append({"region": q["region"], "sti": q["disease"], "model": q["model"],
                           "fallback": q["fallback"] or None, "training_counties": int(q["pool"]),
                           "counties_forecast": int(q["counties_forecast"]),
                           "backtest_years": (f"{int(q['backtest_first'])}-{int(q['backtest_last'])}"
                                              if q["backtest_first"] == q["backtest_first"] else None),
                           "backtest_rmse_log": {m: (None if q[f"rmse {m}"] != q[f"rmse {m}"] else
                                                     round(float(q[f"rmse {m}"]), 6))
                                                 for m in (*MODELS, NAIVE)},
                           "interval_coverage": (None if q["coverage"] != q["coverage"] else
                                                 round(float(q["coverage"]), 4))})
    return {"models": list(MODELS), "specification": {j: s.get("description") for j, s in
                                                      (sf.get("specs") or {}).items()},
            "training_pool": "the region's counties with a published rate of the STI",
            "selection": f"lowest rolling-origin back-test RMSE on log(1 + rate); within {TIE_TOLERANCE:.0%} the "
                         "model with fewer non-zero coefficients in the 2024 fit (Forecasts tab rule, D-24)",
            "interval": f"{INTERVAL:.0%} out-of-fold residual quantiles within county-size quartiles",
            "regional_band": "mean of the county bounds over the base (weighted as the index); comonotone",
            "fallback": "pooled OLS (D-25) where a region has fewer than two counties with data or no back-test year",
            "chosen": chosen, "by_region": detail}


def imputation_block(cfg, res: dict) -> dict:
    """What the record says about the multiple imputation of suppressed HIV counts (mode "impute", D-44)."""
    from .config import MI_BURN, MI_PREDICTIVE, MI_REFRESH, MI_THIN
    from .sti_index import MI_SEED
    mi = res.get("mi") or {}
    dg = mi.get("diagnostics")
    n = int(dg["n_suppressed"].sum()) if dg is not None and len(dg) else 0
    return {"imputations": int(mi.get("M", 0)), "suppressed_county_years_imputed": n,
            "model": "NB2 per region x HIV measure: log mu = log pop13 + county + year + chlamydia, gonorrhea and "
                     "P&S syphilis indexes; suppressed counts censored to 1-4",
            "sampler": f"data augmentation, flat priors; log dispersion drawn on a grid over [-12, 3] from its Cox-Reid "
                       f"adjusted profile likelihood, refreshed every {MI_REFRESH}; coefficients from N(beta_hat, "
                       f"(Z'WZ)^-1) by its symmetric square root; burn-in {MI_BURN}, thin {MI_THIN}; seed {MI_SEED}",
            # D-76 (the D-56 rule): the sampler changed every imputed count, so every imputation record's hash moves
            "sampler_version": "D-76: grid dispersion, symmetric square root, finite truncated-NB weights",
            "pooling": "Rubin's rules; Barnard-Rubin df with nu_obs = nu_com (1 - lambda), nu_com = CR2 Satterthwaite df",
            "predictive_check_imputations": min(int(mi.get("M", 0)), MI_PREDICTIVE),
            "note": mi.get("note", ""),
            # D-82 (the D-56 rule): only a run whose numbers the fix changed carries this key, so every other hash stays
            **({"model_adjustments": adj} if (adj := _mi_adjustments(dg)) else {})}


def _mi_adjustments(dg) -> list[str]:
    """D-82's changes, one line per changed model ("R2, HIV diagnoses: ..."); empty for a run they do not touch."""
    from .config import LABEL
    from .imputation import adjustment_phrases
    if dg is None or not len(dg) or "fits_newton" not in dg:
        return []
    return [f"{q['region']}, {LABEL[q['hiv']]}: " + "; ".join(ph)
            for _, q in dg[dg["n_suppressed"] > 0].iterrows() if (ph := adjustment_phrases(q))]


def ml_record(ctx: dict, sections: list[str], index_cfg=None) -> dict:
    spec = ctx["spec"]
    regs, excluded = regional_block(index_cfg)
    bt = ctx["bt"]
    rec = {
        "report_type": "ml_forecast",
        "state": ctx["state"],
        "counties_summary": f"pool {len(ctx['pool'])} ({POOLS[ctx['pool_mode']]}); selected {len(ctx['basket'])}; "
                            f"table county {ctx['names'].get(ctx['county'], ctx['county'])}",
        "counties": {"training_pool_mode": POOLS[ctx["pool_mode"]],
                     "training_pool": _any_county_list(ctx["pool"]),
                     "selected": _county_list(ctx["state"], ctx["basket"]),
                     "comparison_table_county": ctx["county"]},
        "regional_assignments": regs, "excluded_counties": excluded, "regional_assignments_used": False,
        **region_selection_block(index_cfg),
        "index_base_year": index_cfg.base_year if index_cfg else None,
        "weighting": {**weighting_block(index_cfg), "used_by_this_report": False,
                      "forecast_weighting": "pooled least squares, every county-year weighted equally; basket totals "
                                            "population-weighted"},
        "suppression_mode": spec.mode,
        "model_specifications": {
            "summary": f"{', '.join(ctx['models'])} on log(1 + rate); {spec.label()}",
            "models": list(ctx["models"]), "target": spec.target, "own_lags": spec.lags,
            "covariates": [SHORT[c] for c in spec.covariates], "covariate_lags": spec.cross_lags,
            "interactions": list(spec.interactions), "spatial_lags": list(spec.spatial),
            "spatial_lag_order": spec.spatial_lags,
            "spatial_weights": WEIGHT_TYPES[spec.weights] + (f", k = {spec.k}" if spec.weights == "knn" else "")
            + (f", band {spec.band_km:g} km" if spec.weights == "distance" else ""),
            "cross_state_neighbours": spec.cross_state, "n_features": bt.get("n_features"),
            "cv": f"{CV_FOLDS}-fold, whole years held out", "ridge_alphas": f"logspace(-2, 4, {len(RIDGE_ALPHAS)})",
            "sparse_alphas": f"logspace(-5, 0, {len(SPARSE_ALPHAS)})", "l1_ratios": list(L1_RATIOS),
            "interval": f"{INTERVAL:.0%} out-of-fold residual quantiles within county-size quartiles",
            "min_train_years": MIN_TRAIN_YEARS,
            "suppression": SUPPRESSION_MODES[spec.mode],
        },
        "evaluation_period": {
            "summary": f"rolling-origin back-test {bt['first_forecast']}-{ctx['year_t']}; data through "
                       f"{ctx['year_t']}; forecast year {ctx['year_t'] + 1}",
            "first_forecast_year": bt["first_forecast"], "data_through": ctx["year_t"],
            "forecast_year": ctx["year_t"] + 1, "last_available_forecast": bt["last_forecast"],
            "scored_on": "published values only",
        },
        "report_sections": sections,
    }
    return finalize_record(rec)
