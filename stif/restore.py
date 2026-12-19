"""Restore a run from its configuration hash (D-58): find the archived record and turn it back into the values the
app's controls hold, so the same configuration can be computed again at once.

Every report's record (stif/records.py) holds its configuration, and its 12-character hash is printed in every PDF
footer, Report Assets bundle and reproduction-code bundle. This module reads a record back from reports/: the JSON
beside each PDF, reports/report_log.jsonl, or the record inside an archived code bundle (config.json) or Report Assets
bundle (record.json). It only reads files; it never computes and never writes.

What a record cannot give back is said in plain words (`notes`): a setting the app's controls cannot change (the number
of imputations, the placebo's bootstrap draws, the forecaster's lag orders), a hash stamp from before D-56, or data
files that changed since. The app shows those notes beside the field.

# R: rec <- jsonlite::read_json(Sys.glob(file.path("reports", paste0("*_", hash, ".json")))[1])
#    settings <- list(state = rec$state, base_year = rec$index_base_year, weighted = rec$weighting$enabled, ...)
"""
from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path

from . import config
from .config import (CROSS_LAGS, DEFAULT_STI_FORECAST, FORECAST_TARGETS, HASH_VERSION, LAGS, MI_IMPUTATIONS,
                     PLACEBO_DRAWS, PLACEBO_REPS, POOLS, REGIONS, SHORT, WCB_DRAWS, WEIGHT_TYPES)

INDEX_TYPES = ("sti_index", "sti_index_ols", "sti_index_pooled_ols")
FORECAST_TYPES = ("ml_forecast",)
INDEX_OLS_RETIRED = ("The record includes Index OLS, which this version no longer offers (replaced by Index LASSO, D-85). Its "
                     "settings still count in the hash check; release 1.7.6 rebuilds its tables.")
DRAW_CHOICES = (999, 1999, 4999, 9999)                  # the STI Index tab's "Bootstrap draws" menu
_HASH = re.compile(r"(?<![0-9a-f])[0-9a-f]{12}(?![0-9a-f])")


class RestoreError(ValueError):
    """A hash that cannot be read or found, said in plain words for the sidebar."""


def normalise_hash(text) -> str | None:
    """The 12-character hash in what was typed or pasted: the bare hash, a footer line, a file name. None when there is
    none, or more than one different hash.
    # R: regmatches(tolower(x), gregexpr("(?<![0-9a-f])[0-9a-f]{12}(?![0-9a-f])", tolower(x), perl = TRUE))[[1]]
    """
    found = set(_HASH.findall(str(text or "").lower()))
    return found.pop() if len(found) == 1 else None


# ---------------------------------------------------------------------------------------------------------------------
# Finding the record
# ---------------------------------------------------------------------------------------------------------------------
def _records_in(reports_dir: Path, h: str):
    """Every archived record whose config_hash is h, with where it was found."""
    for p in sorted(reports_dir.glob(f"*{h}*.json")):
        try:
            rec = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(rec, dict) and rec.get("config_hash") == h:
            yield rec, f"reports/{p.name}"
    log = reports_dir / "report_log.jsonl"
    if log.exists():
        for line in log.read_text(encoding="utf-8").splitlines():
            if h not in line:
                continue
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            if isinstance(rec, dict) and rec.get("config_hash") == h:
                yield rec, "reports/report_log.jsonl"
    for p in sorted(reports_dir.glob(f"*{h}*.zip")):
        try:
            with zipfile.ZipFile(p) as z:
                for name in z.namelist():
                    if name.endswith(("/record.json", "/config.json")):
                        rec = json.loads(z.read(name))
                        if isinstance(rec, dict) and rec.get("config_hash") == h:
                            yield rec, f"reports/{p.name}"
        except (OSError, ValueError, zipfile.BadZipFile):
            continue


def find_record(text, reports_dir: Path | None = None) -> tuple[dict, str]:
    """(record, where it was found) for the hash in `text`: the newest archived record with that hash. A record that
    no longer hashes to its own config_hash (edited by hand) is refused.
    # R: Filter(function(r) identical(r$config_hash, hash), records)[[1]]
    """
    from .reports import record_hash
    h = normalise_hash(text)
    if h is None:
        raise RestoreError("Paste a configuration hash: 12 characters, 0-9 and a-f (it is in every report's footer).")
    d = Path(reports_dir or config.REPORTS_DIR)
    found = list(_records_in(d, h)) if d.exists() else []
    if not found:
        raise RestoreError(f"No archived report has configuration {h}. The app looks in reports/: the JSON beside "
                           "each PDF, report_log.jsonl, and the code and Report Assets bundles.")
    good = [(r, w) for r, w in found if record_hash(r) == h]
    if not good:
        raise RestoreError(f"The record of {h} ({found[0][1]}) no longer matches its own hash: it was edited after "
                           "it was written, so it is not used.")
    rec, where = max(good, key=lambda rw: (str(rw[0].get("generated", "")), "report_sections" in rw[0]))
    if rec.get("report_type") not in INDEX_TYPES + FORECAST_TYPES:
        raise RestoreError(f"{h} is a {rec.get('report_type')!r} record, which the app cannot restore.")
    return rec, where


# ---------------------------------------------------------------------------------------------------------------------
# Record -> settings
# ---------------------------------------------------------------------------------------------------------------------
# What D-59 / D-60 changed in every record: a record from before them differs from a new run of the same settings in
# these fields only (and the hash with them).
VERSION_FIELDS = ("hash stamp", "data_versions", "model_specifications.regression_twfe")


def by_content(rec: dict) -> bool:
    """Whether the record fingerprints its data files by content (D-59) rather than by modification time."""
    return any(str(v).startswith("sha256:") for v in (rec.get("data_versions") or {}).values())


def data_changed(rec: dict) -> list[str]:
    """The data files that differ from the record's: by content for records since D-59; by modification time (all the
    record has) for older ones."""
    from . import data
    from .archive.ehe_features import FINGERPRINTS
    then = {k: v for k, v in (rec.get("data_versions") or {}).items() if k not in FINGERPRINTS}      # not read since D-87
    now = data.data_versions() if by_content(rec) else data.data_mtimes()
    return sorted(k for k in set(then) | set(now) if then.get(k) != now.get(k))


def _common_notes(rec: dict) -> list[str]:
    notes = []
    stamp = rec.get("hash_version", rec.get("app_version"))
    if stamp != HASH_VERSION:
        notes.append(f"Hashed under Shiny-HIV {rec.get('app_version')} (stamp {stamp}). Hashes carry the stamp "
                     f"{HASH_VERSION} since D-59 (data fingerprinted by content, two-way fixed effects recorded), so a "
                     "run now gets a new hash even with identical settings; the field says when every setting matches.")
    changed = data_changed(rec)
    if changed:
        notes.append("Data files changed since the record (" + ", ".join(changed) + ")"
                     + ("" if by_content(rec) else ", compared by modification time: records before D-59 carry no "
                        "content fingerprint") + ". The run's numbers may differ.")
    return notes


def _regions(rec: dict) -> tuple[dict[str, str], dict[str, str]]:
    regs = rec.get("regional_assignments") or {}
    assignment = {c["fips"]: r for r, v in regs.items() for c in (v or {}).get("counties", [])}
    names = {r: ((regs.get(r) or {}).get("name") or "") for r in REGIONS}
    return assignment, names


def _source(rec: dict):
    """Where the record's regions came from (region_suggest.RegionSource), or None when they were not suggested."""
    from .region_suggest import RegionSource
    return RegionSource.from_record(rec.get("region_selection"))


def _weighting(rec: dict) -> dict:
    w = rec.get("weighting") or {}
    return {"weighted": bool(w.get("enabled")), "pop_source": w.get("source") or "atlas_total",
            "pop_year": int(w["pop_year"]) if w.get("pop_year") not in (None, "") else None}


def index_settings(rec: dict) -> dict:
    """The STI Index tab's controls for an index record (types sti_index, sti_index_ols, sti_index_pooled_ols)."""
    from .archive.index_ols.model import DYNAMIC_OPTIONS
    from .reports import INDEX_DEFAULT_SECTIONS
    ms = rec.get("model_specifications") or {}
    ev = rec.get("evaluation_period") or {}
    assignment, names = _regions(rec)
    forecast_2024 = ms.get("sti_2024_forecast", "") != "not used"
    # records from before D-45 name no method: their 2024 values came from the pooled OLS (paper v2)
    method = ms.get("sti_2024_forecast_method") or ("ols" if forecast_2024 else None)
    inference = ms.get("inference_setting") or ms.get("inference") or "CR2"
    notes = _common_notes(rec)
    draws = int(ms.get("wcb_draws") or WCB_DRAWS)
    if draws not in DRAW_CHOICES:
        notes.append(f"The record used {draws:,} bootstrap draws; the menu offers "
                     + ", ".join(f"{d:,}" for d in DRAW_CHOICES) + f", so {WCB_DRAWS:,} is set.")
        draws = WCB_DRAWS
    if inference == "placebo" and ms.get("placebo_draws") not in (None, PLACEBO_DRAWS):
        notes.append(f"The placebo test used {ms['placebo_draws']} bootstrap draws per shuffle; the app runs "
                     f"{PLACEBO_DRAWS} (not a control).")
    m = (rec.get("imputation") or {}).get("imputations")
    if rec.get("suppression_mode") == "impute" and m not in (None, MI_IMPUTATIONS):
        notes.append(f"The record pooled {m} imputations; the app runs {MI_IMPUTATIONS} (config.MI_IMPUTATIONS, not a "
                     "control).")
    ols = None
    b = rec.get("index_ols")
    if b:
        notes.append(INDEX_OLS_RETIRED)
        keys = {label: k for k, label in DYNAMIC_OPTIONS.items()}
        dyn = [keys.get(x) for x in b.get("dynamic") or ()]
        if None in dyn:
            notes.append("A supplemental Index OLS equation in the record is not one the app offers now; it is left "
                         "out.")
        ols = {"years": tuple(int(y) for y in b["years"]), "cross": tuple(b.get("cross_stis") or ()),
               "cross_intercept": True if b.get("cross_intercept") is None else bool(b["cross_intercept"]),
               "dynamic": tuple(k for k in dyn if k), "diag_prev_lag": "primary_diagnoses_prev_lag" in b}
    pooled = rec.get("pooled_ols")
    return {
        "kind": "index", "report_type": rec["report_type"], "hash": rec["config_hash"], "state": rec["state"],
        "mode": rec["suppression_mode"], "assignment": assignment, "names": names, "region_source": _source(rec),
        "base_year": int(rec["index_base_year"]), **_weighting(rec),
        "forecast_2024": forecast_2024, "sti_forecast": method, "inference": inference, "wcb_draws": draws,
        "placebo_reps": int(ms["placebo_reps"]) if ms.get("placebo_reps") else None,
        "eval_years": tuple(int(y) for y in ev.get("predictive_check_years") or (2017, 2024)),
        "sections": list(rec["report_sections"]) if rec.get("report_sections") is not None
        else list(INDEX_DEFAULT_SECTIONS),
        "appendix": rec.get("math_appendix"),
        "ols": ols, "lasso": _lasso(rec), "pooled_years": tuple(int(y) for y in pooled["years"]) if pooled else None,
        "notes": notes,
    }


def _lasso(rec: dict) -> dict | None:
    b = rec.get("index_lasso")
    return {"regions": tuple(b["regions"]), "series": tuple(b["series"]), "section2": b.get("section2") == "run"} \
        if b else None


def forecast_settings(rec: dict) -> dict:
    """The Forecasts tab's controls for a forecast record (ml_forecast), plus the STI Index tab's regions, base year
    and weighting, which the forecast record also carries (and hashes)."""
    from .forecast import INTERACTION_LABELS
    ms = rec.get("model_specifications") or {}
    cn = rec.get("counties") or {}
    ev = rec.get("evaluation_period") or {}
    notes = _common_notes(rec)
    by_short = {SHORT[c]: c for c in FORECAST_TARGETS}
    covariates = tuple(by_short[c] for c in ms.get("covariates") or () if c in by_short)
    wtext = str(ms.get("spatial_weights") or "")
    weights = next((k for k, label in WEIGHT_TYPES.items() if wtext.startswith(label)), "queen")
    k = re.search(r"k = (\d+)", wtext)
    band = re.search(r"band ([\d.]+) km", wtext)
    pool = next((key for key, label in POOLS.items() if label == cn.get("training_pool_mode")), "state")
    for what, got, app in (("own lags", ms.get("own_lags"), LAGS), ("covariate lags", ms.get("covariate_lags"),
                                                                     CROSS_LAGS),
                           ("neighbour-lag order", ms.get("spatial_lag_order"), 1)):
        if got not in (None, app):
            notes.append(f"The record used {what} {got}; the app's controls fit {app}.")
    assignment, names = _regions(rec)
    has_regions = bool(assignment)
    if not has_regions:
        notes.append("The record has no STI Index regions (the Index tab was empty), so that state's regions are "
                     "cleared to match.")
    return {
        "kind": "forecast", "report_type": rec["report_type"], "hash": rec["config_hash"], "state": rec["state"],
        "mode": rec["suppression_mode"], "target": ms.get("target", "hiv_diagnoses"),
        "models": [x for x in ms.get("models") or () if x in config.MODELS], "covariates": covariates,
        "interactions": tuple(i for i in ms.get("interactions") or () if i in INTERACTION_LABELS),
        "spatial": tuple(ms.get("spatial_lags") or ()), "weights": weights,
        "k": int(k.group(1)) if k else None, "band_km": float(band.group(1)) if band else None,
        "cross_state": bool(ms.get("cross_state_neighbours", True)), "pool": pool,
        "basket": [c["fips"] for c in cn.get("selected") or ()], "county": cn.get("comparison_table_county"),
        "year": int(ev["data_through"]) if ev.get("data_through") else None,
        "sections": list(rec.get("report_sections") or ()), "appendix": rec.get("math_appendix"),
        # the Index tab's part of the record
        "index": {"assignment": assignment, "names": names, "region_source": _source(rec),
                  "base_year": int(rec["index_base_year"]) if rec.get("index_base_year") else None,
                  **(_weighting(rec) if has_regions else {})},
        "notes": notes,
    }


def settings(rec: dict) -> dict:
    kind = rec.get("report_type")
    if kind in INDEX_TYPES:
        return index_settings(rec)
    if kind in FORECAST_TYPES:
        return forecast_settings(rec)
    raise RestoreError(f"A {kind!r} record cannot be restored.")


# ---------------------------------------------------------------------------------------------------------------------
# Settings -> the configuration objects the app builds (what the controls give, for tests and the hash check)
# ---------------------------------------------------------------------------------------------------------------------
def index_config(s: dict, placebo_reps: int = PLACEBO_REPS, sti_forecast: str = DEFAULT_STI_FORECAST):
    """The IndexConfig the STI Index tab builds once the settings are in its controls. `placebo_reps` and
    `sti_forecast` are what the controls hold when the record does not say (they are then not in its hash)."""
    from .sti_index import IndexConfig
    return IndexConfig(
        state=s["state"], assignment=tuple(sorted(s["assignment"].items())),
        region_names=tuple((r, s["names"].get(r, "")) for r in REGIONS), base_year=s["base_year"],
        weighted=s["weighted"], pop_source=s["pop_source"], pop_year=s["pop_year"], mode=s["mode"],
        forecast_2024=s["forecast_2024"], sti_forecast=s["sti_forecast"] or sti_forecast, inference=s["inference"],
        eval_years=tuple(s["eval_years"]), wcb_draws=s["wcb_draws"], placebo_reps=s["placebo_reps"] or placebo_reps,
        region_source=s.get("region_source"))


def ols_config(s: dict):
    from .archive.index_ols.model import OLSConfig
    return OLSConfig(**s["ols"]).normalised() if s.get("ols") else None


def lasso_config(s: dict):
    from .index_lasso import LassoConfig
    return LassoConfig(**s["lasso"]).normalised() if s.get("lasso") else None


def pooled_config(s: dict):
    from .pooled_ols import PooledConfig
    return PooledConfig(tuple(s["pooled_years"])).normalised() if s.get("pooled_years") else None


def forecast_spec(s: dict):
    """The forecast Spec the Forecasts tab builds from the settings (suppression as the tab maps it)."""
    from .forecast import Spec
    return Spec(target=s["target"], covariates=tuple(c for c in FORECAST_TARGETS if c in s["covariates"]),
                interactions=tuple(s["interactions"]), spatial=tuple(s["spatial"]), weights=s["weights"],
                k=s["k"] or 5, band_km=s["band_km"] or 100.0, cross_state=s["cross_state"],
                mode="exclude" if s["mode"] == "impute" else s["mode"])


def index_check_record(run: dict, s: dict) -> dict:
    """The record a report of this run would carry with the restored record's type and opt-in blocks: what the hash
    check compares with the loaded record."""
    from . import records
    return records.index_record(run["res"], run["pc"], ols=ols_config(s), pooled=pooled_config(s),
                                lasso=lasso_config(s),
                                report_type=s["report_type"])


def check(old: dict, new: dict) -> dict:
    """Compare the loaded record with the record of the new run: "same" (identical hash); "settings" (every setting
    matches and the hash differs only by what D-59 / D-60 changed, with the data files unchanged); or "differs", with
    the fields."""
    diff = differences(old, new)
    if new["config_hash"] == old["config_hash"]:
        verdict = "same"
    elif all(d in VERSION_FIELDS for d in diff) and not data_changed(old):
        verdict = "settings"
    else:
        verdict = "differs"
    return {"hash": new["config_hash"], "verdict": verdict, "diff": [d for d in diff if d not in VERSION_FIELDS]
            if verdict == "differs" and not data_changed(old) else diff}


def differences(old: dict, new: dict) -> list[str]:
    """The hashed fields in which two records differ, one level into nested blocks ("weighting.pop_year"). The release
    number is left out (the hash uses the stamp); data_versions are listed as one field.
    # R: setdiff(union(names(a), names(b)), NOT_HASHED) |> Filter(f = function(k) !identical(a[[k]], b[[k]]))
    """
    from .archive.ehe_features import CENSUS_LABEL, FINGERPRINTS
    from .config import POP_SOURCES
    from .reports import NOT_HASHED
    out = []
    for k in sorted(set(old) | set(new)):
        if k in NOT_HASHED or k == "app_version":
            continue
        a, b = old.get(k), new.get(k)
        if k == "data_versions":                                    # two files the app no longer reads (D-87)
            a, b = ({f: v for f, v in (x or {}).items() if f not in FINGERPRINTS} for x in (a, b))
        if k == "weighting":                                        # a source relabelled in the same release
            a, b = ({j: POP_SOURCES["census2020"] if v == CENSUS_LABEL else v for j, v in (x or {}).items()}
                    for x in (a, b))
        if a == b:
            continue
        if isinstance(a, dict) and isinstance(b, dict) and k != "data_versions":
            out += [f"{k}.{j}" for j in sorted(set(a) | set(b)) if a.get(j) != b.get(j)]
        else:
            out.append(k)
    if old.get("hash_version", old.get("app_version")) != new.get("hash_version", new.get("app_version")):
        out.append("hash stamp")
    return out
