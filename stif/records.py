"""Configuration records: what every report records about itself (and the app's report log shows).

Required fields (Seth, 2026-11-18): selected state, counties, regional assignments, index base year, weighting
configuration, model specifications and evaluation period. Both report kinds carry every field; a field a report does
not use is still recorded (the current Index-tab settings) and marked as not used, so any report can be regenerated
from its record alone.

# R: the equivalent is a named list written with jsonlite::write_json(auto_unbox = TRUE).
"""
from __future__ import annotations

from . import data
from .config import (CV_FOLDS, INTERVAL, L1_RATIOS, MIN_TRAIN_YEARS, POOLS, POP_SOURCES, RIDGE_ALPHAS, SHORT,
                     SPARSE_ALPHAS, SUPPRESSION_MODES, WEIGHT_TYPES)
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


def weighting_block(index_cfg, notes=()) -> dict:
    if index_cfg is None:
        return {"enabled": False}
    return {"enabled": bool(index_cfg.weighted), "source": index_cfg.pop_source,
            "source_label": POP_SOURCES.get(index_cfg.pop_source, index_cfg.pop_source),
            "pop_year": index_cfg.pop_year_used, "weights": "fixed county populations P_i (Laspeyres-type)",
            "applies_to": "regional base mean, regional mean, regressions (WLS), predictive check",
            "notes": list(notes)}


def index_record(res: dict, pc) -> dict:
    cfg = res["cfg"]
    regs, excluded = regional_block(cfg)
    rec = {
        "report_type": "sti_index",
        "state": cfg.state,
        "counties_summary": f"{sum(len(v) for v in cfg.regions.values())} counties in {len(cfg.regions)} regions; "
                            f"{len(excluded)} not assigned",
        "counties": {"assigned": sum(len(v) for v in cfg.regions.values()), "not_assigned": len(excluded)},
        "regional_assignments": regs, "excluded_counties": excluded, "regional_assignments_used": True,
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
            "inference": res["method"], "inference_setting": cfg.inference, "wcb_draws": cfg.wcb_draws,
            "wcb_weights": "Webb six-point", "placebo_reps": cfg.placebo_reps if cfg.inference == "placebo" else None,
            "placebo_draws": cfg.placebo_draws if cfg.inference == "placebo" else None,
            "sti_2024_forecast": ("OLS rate ~ prior-year rate per STI, state counties, 2015-2023, floored at 0"
                                  if cfg.forecast_2024 else "not used"),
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
    return finalize_record(rec)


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
            "sampler": f"data augmentation, flat priors, normal-approximation steps; burn-in {MI_BURN}, thin {MI_THIN}, "
                       f"dispersion profile refreshed every {MI_REFRESH}; seed {MI_SEED}",
            "pooling": "Rubin's rules; Barnard-Rubin df with nu_obs = nu_com (1 - lambda), nu_com = CR2 Satterthwaite df",
            "predictive_check_imputations": min(int(mi.get("M", 0)), MI_PREDICTIVE),
            "note": mi.get("note", "")}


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
