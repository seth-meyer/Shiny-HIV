"""Coverage of the app's CR2 + Satterthwaite 95% intervals on California's own designs (audit A20, D-80).

Design-based Monte Carlo: each of the 24 designs of the cached California preset run keeps its real covariate (the
regional STI index), counties and years; only the HIV side is simulated, y = beta x + year effects + error, so the
slope's true value is known. Coverage does not depend on beta (the design is fixed and the estimator linear), so
beta = 0. Three error structures, from friendly to hard:
  A  independent, equal-variance errors;
  B  a county effect (half the variance) plus AR(1) errors within county (rho 0.5);
  C  B with county-specific error scales (log-normal, sd 0.75), the case CR2 is meant for.
Both specifications: year effects (Table 2) and county and year effects (the two-way table, D-60). CR2 is computed
exactly as stif.inference.cr2_inference does (checked against it on the real data before the run); the matrices that
depend only on the design are built once, so each replicate costs one matrix product.

Run:  uv run python scripts/audit_cr2_coverage.py            (about a minute; needs docs/manual_cache/california.pkl)
Writes reports/audit/cr2_coverage.csv (reports/ is never committed) and prints the summary the manual quotes.
# R: for each design, replicate(R, { y <- X %*% b + e; coef_test(lm(y ~ x + factor(year)), vcov = "CR2") }) with
#    clubSandwich, then mean(ci_l <= 0 & 0 <= ci_u).
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from stif import inference as inf          # noqa: E402
from stif import sti_index as si           # noqa: E402

REPS, SEED, LEVEL = 4000, 20261217, 0.95


def design(d: pd.DataFrame, county_fe: bool) -> dict:
    """Everything in CR2 that depends on the design only (cr2_inference, unweighted)."""
    yrs = pd.get_dummies(pd.Categorical(d["year"]), drop_first=True).to_numpy(float)
    if county_fe:
        yrs = np.column_stack([yrs, pd.get_dummies(pd.Categorical(d["geography"]), drop_first=True).to_numpy(float)])
    X = np.column_stack([d["x"].to_numpy(float), np.ones(len(d)), yrs])
    M = np.linalg.pinv(X.T @ X)
    c = np.zeros(X.shape[1]); c[0] = 1.0
    Mc = M @ c
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    P, R, idx = [], np.zeros((X.shape[1], G)), []
    for g in range(G):
        ix = np.nonzero(cl == g)[0]
        Xg = X[ix]
        pg = inf._inv_sqrt_psd(np.eye(len(ix)) - Xg @ M @ Xg.T) @ (Xg @ Mc)
        P.append(pg); R[:, g] = Xg.T @ pg; idx.append(ix)
    Q = -R.T @ M @ R
    Q[np.diag_indices(G)] += np.array([p @ p for p in P])
    df = np.trace(Q) ** 2 / np.sum(Q * Q)
    return {"X": X, "H": M @ X.T, "P": P, "idx": idx, "df": df, "cl": cl, "G": G}


def intervals(D: dict, Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Slope and CR2 standard error for every column of Y."""
    B = D["H"] @ Y
    E = Y - D["X"] @ B
    V = sum((p @ E[ix]) ** 2 for p, ix in zip(D["P"], D["idx"]))
    return B[0], np.sqrt(V)


def errors(d: pd.DataFrame, kind: str, rng: np.random.Generator, R: int) -> np.ndarray:
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    e = rng.standard_normal((len(d), R))
    if kind == "A":
        return e
    order = np.lexsort((d["year"].to_numpy(), cl))            # AR(1) along years within county
    e_ar = np.empty_like(e)
    prev_cl = -1
    for i in order:
        if cl[i] != prev_cl:
            e_ar[i] = e[i]
        else:
            e_ar[i] = 0.5 * e_ar[last] + np.sqrt(1 - 0.25) * e[i]
        prev_cl, last = cl[i], i
    u = rng.standard_normal((G, R))[cl]
    out = np.sqrt(0.5) * u + np.sqrt(0.5) * e_ar
    if kind == "C":
        out *= np.exp(rng.normal(0, 0.75, G))[cl][:, None]
    return out


def main(c: dict | None = None, write: bool = True) -> pd.DataFrame:
    if c is None:
        c = pickle.load(open(ROOT / "docs" / "manual_cache" / "california.pkl", "rb"))
    res = c["run"]["res"]
    wide, ms = res["wide"], res["main_sample"]
    last = int(ms.split("-")[1])
    rows, rng = [], np.random.default_rng(SEED)
    designs = res["results"][(res["results"]["sample"] == ms) & (res["results"]["counties"] > 1)]
    for _, r in designs.iterrows():
        d = si.get_panel(wide, r.region, r.hiv, r.sti, last, None).reset_index(drop=True)
        for fe in (False, True):
            D = design(d, fe)
            # check against the app's own CR2 on the real data (the first imputation-averaged panel)
            ref = inf.cr2_inference(d, LEVEL, county_fe=fe)
            b, se = intervals(D, d[["y"]].to_numpy(float))
            assert np.isclose(se[0], ref["se"], rtol=1e-9) and np.isclose(D["df"], ref["df"], rtol=1e-9), (r.region, fe)
            crit = stats.t.ppf(0.5 + LEVEL / 2, D["df"])
            for kind in "ABC":
                b, se = intervals(D, errors(d, kind, rng, REPS))
                cover = float(np.mean(np.abs(b) <= crit * se))
                rows.append({"region": r.region, "hiv": r.hiv, "sti": r.sti, "spec": "county+year" if fe else "year",
                             "counties": D["G"], "df": D["df"], "errors": kind, "coverage": cover,
                             "mc_se": np.sqrt(cover * (1 - cover) / REPS)})
    out = pd.DataFrame(rows)
    if write:
        (ROOT / "reports" / "audit").mkdir(parents=True, exist_ok=True)
        out.to_csv(ROOT / "reports" / "audit" / "cr2_coverage.csv", index=False)
    return out


if __name__ == "__main__":
    t = main()
    t["df_band"] = pd.cut(t["df"], [0, 2, 4, 100], labels=["df < 2", "2 <= df < 4", "df >= 4"])
    print(t.groupby(["spec", "errors", "df_band"], observed=True)["coverage"].agg(["count", "min", "median", "max"])
          .round(3).to_string())
    print(t.groupby(["region", "errors"])["coverage"].agg(["min", "median"]).round(3).to_string())
    print("overall min", t["coverage"].min().round(3), "share below 0.93:", (t["coverage"] < 0.93).mean().round(3))
