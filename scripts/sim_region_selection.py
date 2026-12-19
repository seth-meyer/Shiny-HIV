"""Phase 2 of "Suggest regions" (D-86): what drawing regions on HIV or STI rates does to the HIV-on-STI slope. Script only.

    uv run python scripts/sim_region_selection.py [--reps 500] [--out reports/_claude_checks/region_suggest]

Made-up rates on real county maps, 17 years (2008-2024), in units where a typical rate is 1:
    x_it = h_t exp(0.5 u_i + 0.25 e_it)                       the STI rate
    y_it = a_t + beta x_it + 0.5 exp(0.8 v_i + 0.5 f_it)      the HIV rate, true slope beta in every county
u and v are independent county levels (spatially autocorrelated, unit variance); e and f are independent AR(1) series
with correlation rho (unit variance). So x is exogenous by construction and the only problem a method can meet is the
way its regions were drawn. The spreads are set near those of the Georgia and Wisconsin panels (chlamydia and HIV
prevalence over their means); the between-county spread is stable, as in the data.

Regions are drawn by stif/region_suggest.py from the simulated rates, or are the app's clusters of county locations
("fixed geography", which cannot depend on the rates). Every slope and interval is the app's own: inference.ols_summary and
inference.cr2_inference, with year effects and with county and year effects. The app divides both rates by their
regional base-year means, which multiplies the slope and its interval by one constant per region; `check_index()` shows
that undoing it returns the rate-scale slope, so the truth is beta in every region.
# R: lm(y ~ x + factor(year)); lm(y ~ x + factor(year) + factor(county)); clubSandwich::conf_int(vcov = "CR2")
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")

import argparse                                                          # noqa: E402
import functools                                                         # noqa: E402
import sys                                                               # noqa: E402
from concurrent.futures import ProcessPoolExecutor                       # noqa: E402
from pathlib import Path                                                 # noqa: E402

import numpy as np                                                       # noqa: E402
import pandas as pd                                                      # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from eval_region_suggest import basins                                   # noqa: E402
from stif import inference as inf                                        # noqa: E402
from stif import region_suggest as rs                                    # noqa: E402
from stif import spatial                                                 # noqa: E402
from stif.tabs.index_tab import auto_regions                             # noqa: E402

YEARS = np.arange(2008, 2025)
EARLY = 8                                        # 2008-2015 draw the "earlier years" regions, 2016-2024 estimate
LAMBDA = 0.6                                     # spatial autoregression of the county levels
SOURCES = ("geography", "sti", "hiv", "hiv_early")
BASE = {"state": "GA", "beta": 0.5, "rho": 0.5, "stable": True, "method": "ward"}


@functools.lru_cache(maxsize=None)
def geo(state: str):
    f = rs.suggest_counties(state)
    W = spatial.weight_matrix(f, spatial.edges(tuple(f), "queen", cross_state=False))
    A = np.linalg.inv(np.eye(len(f)) - LAMBDA * W)
    A = A / np.sqrt((A ** 2).sum(axis=1))[:, None]                       # unit variance in every county
    km = auto_regions(state, f, "kmeans")
    return f, rs.county_graph(f)[0], A, np.array([km[c] for c in f])


def ar1(rng, n, rho):
    e = rng.standard_normal((n, len(YEARS)))
    for t in range(1, len(YEARS)):
        e[:, t] = rho * e[:, t - 1] + np.sqrt(1 - rho ** 2) * e[:, t]
    return e


def draw(rng, sc) -> tuple[np.ndarray, np.ndarray]:
    n = len(geo(sc["state"])[0])
    A = geo(sc["state"])[2]
    u, v = (A @ rng.standard_normal(n) for _ in range(2))
    t = np.arange(len(YEARS))
    if sc["stable"]:
        x = np.exp(0.5 * u[:, None] + 0.25 * ar1(rng, n, sc["rho"]))
        z = np.exp(0.8 * v[:, None] + 0.5 * ar1(rng, n, sc["rho"]))
    else:                                        # the same spread, none of it a permanent county difference
        x = np.exp(np.hypot(0.5, 0.25) * ar1(rng, n, sc["rho"]))
        z = np.exp(np.hypot(0.8, 0.5) * ar1(rng, n, sc["rho"]))
    x = x * (1 + 0.02 * t)
    return x, 0.01 * t + sc["beta"] * x + 0.5 * z


def regions(sc, x, y, source) -> np.ndarray:
    f, nbr, _, km = geo(sc["state"])
    if source == "geography":
        return km
    r = {"sti": 400 * x, "hiv": 300 * y, "hiv_early": 300 * y[:, :EARLY]}[source]
    L = rs.levels(pd.DataFrame(r, index=f)).to_numpy()
    return rs.partition(L, nbr, start=basins(L, nbr) if sc["method"] == "basins" else None)


def panel(x, y, idx, years) -> pd.DataFrame:
    return pd.DataFrame({"geography": np.repeat(idx, len(years)), "year": np.tile(YEARS[years], len(idx)),
                         "x": x[np.ix_(idx, years)].ravel(), "y": y[np.ix_(idx, years)].ravel(), "w": 1.0})


def job(a) -> list[dict]:
    i, sc, seeds = a
    rows = []
    for s in seeds:
        x, y = draw(np.random.default_rng([20261219, i, s]), sc)
        for src in SOURCES:
            lab = regions(sc, x, y, src)
            years = np.arange(EARLY, len(YEARS)) if src == "hiv_early" else np.arange(len(YEARS))
            for c in np.unique(lab):
                idx = np.flatnonzero(lab == c)
                d = panel(x, y, idx, years)
                for fe in (False, True):
                    q = inf.cr2_inference(d, county_fe=fe)
                    rows.append({"sc": i, "rep": s, "source": src, "model": "TWFE" if fe else "year effects",
                                 "counties": len(idx), "slope": inf.ols_summary(d, county_fe=fe)["slope"],
                                 "lo": q["ci_l"], "hi": q["ci_u"], "p": q["p"], "se": q["se"]})
    return rows


def check_index():
    """The app's index slope, times ybar/xbar of the region's base year, is the rate-scale slope (one data set)."""
    from stif import sti_index as si
    f = geo("WI")[0]
    sc = {**BASE, "state": "WI"}
    x, y = draw(np.random.default_rng(1), sc)
    lab = regions(sc, x, y, "hiv")
    names = {c: f"R{k + 1}" for k, c in enumerate(np.unique(lab))}
    cfg = si.IndexConfig("WI", tuple((c, names[g]) for c, g in zip(f, lab)), forecast_2024=False, mode="exclude")
    long = [pd.DataFrame({"fips": np.repeat(f, len(YEARS)), "county": np.repeat(f, len(YEARS)), "disease": j,
                          "year": np.tile(YEARS, len(f)), "rate": m.ravel()}) for j, m in
            (("chlamydia", x), ("hiv_prevalence", y))]
    ci = si.county_index(cfg, pd.concat(long, ignore_index=True), None)
    wide = si.index_wide(ci)
    gap = 0.0
    for c, r in names.items():
        for fe in (False, True):
            d = si.get_panel(wide, r, "hiv_prevalence", "chlamydia", 2024, None)
            b = ci[ci["region"] == r].groupby("disease")["base"].first()
            k = b["hiv_prevalence"] / b["chlamydia"]
            raw = panel(x, y, np.flatnonzero(lab == c), np.arange(len(YEARS)))
            gap = max(gap, abs(inf.ols_summary(d, county_fe=fe)["slope"] * k - inf.ols_summary(raw, county_fe=fe)["slope"]),
                      abs(inf.cr2_inference(d, county_fe=fe)["ci_u"] * k - inf.cr2_inference(raw, county_fe=fe)["ci_u"]))
    print(f"Index-scale slopes and intervals, rescaled, equal the rate-scale ones (largest gap {gap:.1e})")
    assert gap < 1e-8


def scenarios() -> list[dict]:
    out = []
    for st in ("GA", "WI"):
        out.append({**BASE, "state": st})
    for st in ("MA", "SC", "TX"):
        out.append({**BASE, "state": st})
    for st in ("GA", "WI"):
        out += [{**BASE, "state": st, "rho": r} for r in (0.0, 0.9)]
        out += [{**BASE, "state": st, "rho": r, "stable": False} for r in (0.5, 0.9)]
        out += [{**BASE, "state": st, "beta": b} for b in (0.0, 0.25, 1.0)]
        out.append({**BASE, "state": st, "method": "basins"})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reps", type=int, default=500)
    ap.add_argument("--out", default="reports/_claude_checks/region_suggest")
    a = ap.parse_args(argv)
    check_index()
    scs = scenarios()
    jobs = [(i, sc, range(s, min(s + 25, a.reps))) for i, sc in enumerate(scs) for s in range(0, a.reps, 25)]
    with ProcessPoolExecutor(9) as ex:
        R = pd.DataFrame([r for rows in ex.map(job, jobs) for r in rows])
    S = pd.DataFrame(scs).rename_axis("sc").reset_index()
    S["n"] = [len(geo(s)[0]) for s in S["state"]]
    R = R.merge(S, on="sc")
    R["cover"] = np.where(R["lo"].notna(), (R["lo"] <= R["beta"]) & (R["beta"] <= R["hi"]), np.nan)
    R["reject"] = np.where(R["p"].notna(), R["p"] < 0.05, np.nan)
    key = ["sc", "state", "n", "beta", "rho", "stable", "method", "source", "model"]
    g = R.groupby(key, sort=False)
    per = R.groupby([*key, "rep"], sort=False)[["slope", "cover"]].mean().groupby(key, sort=False)
    T = g.agg(slope=("slope", "mean"), cover=("cover", "mean"), reject=("reject", "mean"), se=("se", "mean"),
              sd=("slope", "std"), counties=("counties", "mean"), no_ci=("lo", lambda v: v.isna().mean()))
    T["mc_slope"], T["mc_cover"] = (per[c].std() / np.sqrt(a.reps) for c in ("slope", "cover"))
    T["bias"] = T["slope"] - T.index.get_level_values("beta")
    T = T.reset_index()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    T.to_csv(out / "phase2_simulation.csv", index=False)
    print(f"{a.reps} data sets per scenario; largest Monte Carlo SE: slope {T['mc_slope'].max():.3f}, coverage {T['mc_cover'].max():.3f}")
    for val in ("slope", "cover"):
        w = T.pivot_table(index=["sc", "state", "n", "beta", "rho", "stable", "method"], columns=["model", "source"], values=val)
        w = w[["year effects", "TWFE"]].reindex(columns=SOURCES, level=1)
        print("\n" + {"slope": "Average slope", "cover": "Share of 95% intervals that contain the true slope"}[val])
        print(w.round(3).to_string())


if __name__ == "__main__":
    main()
