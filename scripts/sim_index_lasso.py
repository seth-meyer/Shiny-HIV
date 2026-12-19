"""What Index LASSO does when there is nothing to find (Methods M11, D-85). No data needed; about a minute.

    uv run python scripts/sim_index_lasso.py [--reps 2000] [--seed 20261218]

1. Section 1 on white noise: how often LASSO with the AICc penalty selects at least one lag.
2. Section 2 on an HIV series and three STI series that are independent of each other: how often the regression
   benchmark's F-test rejects "every STI lag is 0" at 5%, after Section 1 has selected the lags. Persistence rho.

Series lengths are those of the data: 17 years of HIV (2008-2024), 24 of each STI (2000-2023).
# R: mean(replicate(2000, length(select_lags(rnorm(24))) > 0))
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from stif import index_lasso as il                                    # noqa: E402


def ar1(rng, n: int, rho: float) -> np.ndarray:
    """An AR(1) after a 100-year burn-in; a random walk from 0 when rho is 1."""
    e = rng.standard_normal(n + 100)
    x = np.zeros(n + 100)
    for t in range(1, n + 100):
        x[t] = rho * x[t - 1] + e[t]
    return x[100:]


def store(rng, rho: float) -> dict:
    s = {("R1", j): pd.Series(ar1(rng, 24, rho), index=range(2000, 2024)) for j in il.SERIES[1:]}
    s[("R1", "hiv_prevalence")] = pd.Series(ar1(rng, 17, rho), index=range(2008, 2025))
    return s


def main(argv=None) -> dict:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261218)
    a = ap.parse_args(argv)
    rng, out = np.random.default_rng(a.seed), {}
    for rho in (0.0, 0.5, 0.9, 1.0):
        any_hiv = any_sti = runs = rejects = 0
        for _ in range(a.reps):
            s = store(rng, rho)
            own = il.select_lags([s], "R1", "hiv_prevalence")
            stis = [il.select_lags([s], "R1", j) for j in il.SERIES[1:]]
            any_hiv += bool(own)
            any_sti += bool(stis[0])
            terms = own + [t for x in stis for t in x]
            if not any(stis):
                continue
            f = il.lag_frame(s, "R1", "hiv_prevalence", terms)
            o = il._ols_pooled([f], terms, [t for x in stis for t in x])
            if isinstance(o, dict):
                runs += 1
                rejects += o["F_block"][3] < il.ALPHA
        out[rho] = (any_hiv / a.reps, any_sti / a.reps, runs, rejects / runs)
        print(f"rho {rho:.1f}: a lag selected in {out[rho][0]:.1%} (HIV, 17 years) and {out[rho][1]:.1%} (STI, 24 years) "
              f"of series; STI lags jointly 'significant' in {out[rho][3]:.1%} of {runs} Section 2 models")
    return out


if __name__ == "__main__":
    main()
