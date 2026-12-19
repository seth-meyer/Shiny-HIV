"""Phase 1 of "Suggest regions" (D-86): do regions drawn on early rates describe later rates? Script only.

    uv run python scripts/eval_region_suggest.py [--out reports/_claude_checks/region_suggest]

For every state and measure, regions are drawn on 2008-2015 and scored on 2016 to the last published year. Compared:
basins + Ward, Ward from single counties (both contiguous, at least m counties), the app's k-means on county centroids,
and random contiguous regions with the same minimum size. Scores: the share of later between-county variance that lies
between regions, region sizes, and the adjusted Rand index between the regions and those drawn with one year left out.
A first part tests the suppression rule by hiding published counts of 5 to 9 cases and trying to recover the levels.
# R: summary(lm(L_late ~ factor(region)))$r.squared; mclust::adjustedRandIndex()
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stif import data, region_suggest as rs                             # noqa: E402
from stif.config import HIV_MEASURES, STIS                              # noqa: E402
from stif.tabs.index_tab import auto_regions                            # noqa: E402

EARLY, LATE = (2008, 2015), (2016, 2024)
METRICS = (*STIS, *HIV_MEASURES)
K, M = rs.MAX_REGIONS, rs.MIN_COUNTIES


def basins(L: np.ndarray, nbr: list[set[int]]) -> np.ndarray:
    """Steepest ascent: each county points to the highest of itself and its neighbours (ties: the first in FIPS order)
    until it reaches a peak, a county no neighbour exceeds. Returns the peak's position for every county.
    # R: up <- sapply(i, \\(i) { s <- sort(c(i, nb[[i]])); s[which.max(L[s])] }); iterate up[up] to a fixed point"""
    up = np.array([max(sorted(nbr[i] | {i}), key=lambda j: (L[j], -j)) for i in range(len(L))], dtype=int)
    while True:
        nxt = up[up]
        if np.array_equal(nxt, up):
            return up
        up = nxt


def draw(L, nbr, method: str) -> np.ndarray:
    return rs.partition(L, nbr, K, M, start=basins(L, nbr) if method == "basins" else None)


def suppression_test() -> pd.DataFrame:
    """Hide every published HIV count of 1-9 (so "suppressed" means 1 to 9) and compare each rule's level with the
    level from the published counts, over counties whose window is fully published and that lose at least one year.
    Counts of 1-4 are never published, so the hidden counts are 5 to 9 and the rules are scaled to 5-9 as well."""
    rows = []
    p = data.panel()
    p = p[p["disease"].isin(HIV_MEASURES) & p["year"].between(*EARLY) & p["pop13"].gt(0)]
    for (st, j), d in p.groupby(["state", "disease"]):
        cases = d.pivot_table(index="fips", columns="year", values="cases")
        cases = cases.dropna()
        if len(cases) < 10:
            continue
        pop = d.pivot_table(index="fips", columns="year", values="pop13").reindex_like(cases)
        hide = (cases >= 5) & (cases <= 9)
        lost = hide.any(axis=1)
        if not lost.any():
            continue
        truth = rs.levels(cases / pop * 1e5)
        rules = {"leave out": np.nan, "lowest (5)": 5.0, "midpoint (7)": 7.0, "highest (9)": 9.0,
                 "as zero": 0.0}
        for name, v in rules.items():
            est = rs.levels(cases.mask(hide, v) / pop * 1e5)
            e = (est - truth)[lost]
            rows.append({"state": st, "measure": j, "rule": name, "n": int(lost.sum()),
                         "n_level": int(e.notna().sum()), "bias": e.mean(), "sse": (e ** 2).sum()})
    r = pd.DataFrame(rows)
    g = r.groupby(["measure", "rule"], sort=False)
    out = g.agg(counties=("n", "sum"), with_level=("n_level", "sum"), sse=("sse", "sum"))
    out["bias"] = r.assign(b=r["bias"] * r["n_level"]).groupby(["measure", "rule"], sort=False)["b"].sum() / out["with_level"]
    out["rmse"] = np.sqrt(out["sse"] / out["with_level"])
    return out.drop(columns="sse").reset_index()


def one_state(st: str) -> list[dict]:
    rows = []
    fips = rs.suggest_counties(st)
    rng = np.random.default_rng(20261219)
    for j in METRICS:
        base = {"state": st, "metric": j, "n": len(fips)}
        early, late = (rs.window_rates(st, j, w, fips) for w in (EARLY, LATE))
        L0, L1 = rs.levels(early), rs.levels(late)
        use = [f for f in fips if np.isfinite(L0[f]) and np.isfinite(L1[f])]
        if len(use) < 2 * M:
            rows.append({**base, "used": len(use), "method": "none"})
            continue
        nbr, bridges = rs.county_graph(use)
        a, b = L0[use].to_numpy(), L1[use].to_numpy()
        ctx = {**base, "used": len(use), "bridges": len(bridges), "persistence": np.corrcoef(a, b)[0, 1]}
        labs = {"basins": draw(a, nbr, "basins"), "ward": draw(a, nbr, "ward")}
        km = auto_regions(st, use, "kmeans")
        labs["kmeans"] = np.array([km[f] for f in use])
        for name, lab in labs.items():
            size = np.unique(lab, return_counts=True)[1]
            keep = {c: {i for i in range(len(use)) if lab[i] == c} for c in np.unique(lab)}
            r = {**ctx, "method": name, "k": len(size), "min_size": size.min(), "max_size": size.max(),
                 "extra_pieces": sum(max(rs.components(nbr, s)) for s in keep.values()),   # 0: every region is connected
                 "early": rs.between_share(a, lab), "late": rs.between_share(b, lab)}
            if name != "kmeans" and j in HIV_MEASURES:                 # suppressed counts at 1 or 4 cases instead
                for rule in ("lower", "upper"):
                    Lb = rs.levels(rs.window_rates(st, j, EARLY, fips, rule))[use].to_numpy()
                    r[f"ari_{rule}"] = adjusted_rand_score(lab, draw(Lb, nbr, name))
            if name != "kmeans":
                ari = []
                for y in early.columns[early.notna().any()]:
                    La = rs.levels(early.drop(columns=y))[use].to_numpy()
                    if np.isfinite(La).all():
                        ari.append(adjusted_rand_score(lab, draw(La, nbr, name)))
                r["ari"], r["ari_min"] = (np.mean(ari), np.min(ari)) if ari else (np.nan, np.nan)
            else:
                r["ari"] = r["ari_min"] = 1.0                          # county locations do not change with the year
            rows.append(r)
        late_r, early_r, k_r = [], [], []
        for _ in range(100):
            lab = rs.merge(a, nbr, np.arange(len(use)), K, M, cost=lambda x, y: rng.random())
            late_r.append(rs.between_share(b, lab))
            early_r.append(rs.between_share(a, lab))
            k_r.append(len(np.unique(lab)))
        rows.append({**ctx, "method": "random", "k": np.mean(k_r), "early": np.mean(early_r),
                     "late": np.mean(late_r), "late_p95": np.quantile(late_r, .95)})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default="reports/_claude_checks/region_suggest")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    s = suppression_test()
    s.to_csv(out / "phase1_suppression.csv", index=False)
    print("Suppression rules: error of the county level when counts of 5-9 are hidden\n", s.round(3).to_string(index=False))
    with ProcessPoolExecutor(8) as ex:
        res = pd.DataFrame([r for rows in ex.map(one_state, data.states_with_data()) for r in rows])
    res.to_csv(out / "phase1_states.csv", index=False)
    none = res[res["method"] == "none"]
    print("\nToo small (fewer than", 2 * M, "counties with a level in both windows):")
    print(none.groupby("state")["metric"].apply(list).to_string())
    r = res[res["method"] != "none"]
    cols = ["k", "min_size", "max_size", "extra_pieces", "early", "late", "ari", "ari_min"]
    print("\nMean over states\n", r.groupby(["metric", "method"], sort=False)[cols].mean().round(3).to_string())
    print("\nHIV regions redrawn with suppressed counts at 1 or 4 cases, adjusted Rand index with the midpoint's\n",
          r[r["ari_lower"].notna()].groupby(["metric", "method"])[["ari_lower", "ari_upper"]].mean().round(3).to_string())
    print("\nCorrelation of early and late levels\n", r[r["method"] == "ward"].groupby("metric")["persistence"].describe()[
        ["mean", "min", "50%"]].round(3).to_string())
    w = r.pivot_table(index=["state", "metric"], columns="method", values=["late", "ari", "k"])
    d = w["late"]["basins"] - w["late"]["ward"]
    print("\nBasins minus Ward, later variance explained")
    print(pd.DataFrame({"mean": d.groupby("metric").mean(), "median": d.groupby("metric").median(),
                        "basins higher": (d > 1e-9).groupby("metric").sum(), "ward higher": (d < -1e-9).groupby("metric").sum(),
                        "same": (d.abs() <= 1e-9).groupby("metric").sum()}).round(3).to_string())
    print("all:", d.mean().round(4), "| paired SE over states:", (d.groupby("state").mean().std() / np.sqrt(d.groupby("state").ngroups)).round(4))
    same_k = w["k"]["basins"] == w["k"]["ward"]
    print("same k in", int(same_k.sum()), "of", len(w), "; difference there", d[same_k].mean().round(4))
    beat = r[r["method"] == "random"].set_index(["state", "metric"])["late_p95"].reindex(w.index)
    print("Above the 95th percentile of random regions:", {m: f"{(w['late'][m] > beat).mean():.0%}" for m in ("basins", "ward", "kmeans")})


if __name__ == "__main__":
    main()
