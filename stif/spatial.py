"""Spatial weights, space-time lags and spatial autocorrelation diagnostics (global Moran's I, local Moran's I).

Weights (row-standardised over the neighbours that are observed, so a suppressed neighbour drops out rather than
counting as zero):
    queen     Census county adjacency (shared boundary), 1 for each neighbour
    knn       the k nearest county centroids (great-circle distance), 1 each
    distance  1/d for every county centroid within `band_km`

`cross_state=True` lets a county's neighbours include counties in other states (the panel is national), which is the
same idea as TDA-EHE's buffer ring (D11): a border county's spatial lag is otherwise computed from half a neighbourhood.

# R: spdep::poly2nb()/knn2nb()/dnearneigh() -> nb2listw(style = "W", zero.policy = TRUE); spdep::moran.mc();
#    spdep::localmoran_perm(); the lag is spdep::lag.listw() with NA neighbours dropped and the row re-normalised.
"""
from __future__ import annotations

import functools

import numpy as np
import pandas as pd

from . import data, watchdog

EARTH_KM = 6371.0088


def _haversine(lon1, lat1, lon2, lat2):
    lon1, lat1, lon2, lat2 = map(np.radians, (lon1, lat1, lon2, lat2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


@functools.lru_cache(maxsize=64)
def edges(focal: tuple[str, ...], kind: str = "queen", k: int = 5, band_km: float = 100.0,
          cross_state: bool = True) -> pd.DataFrame:
    """Directed edge list (fips, nbr, w) for the focal counties, before row-standardisation."""
    focal_set = set(focal)
    info = data.county_info().drop_duplicates("fips").set_index("fips")
    if kind == "queen":
        e = data.adjacency()
        e = e[e["fips"].isin(focal_set)][["fips", "nbr"]].assign(w=1.0)
    else:
        cand = info if cross_state else info[info["state"].isin({info.at[f, "state"] for f in focal if f in info.index})]
        foc = [f for f in focal if f in info.index]
        if not foc:
            return pd.DataFrame(columns=["fips", "nbr", "w"])
        d = _haversine(info.loc[foc, "lon"].to_numpy()[:, None], info.loc[foc, "lat"].to_numpy()[:, None],
                       cand["lon"].to_numpy()[None, :], cand["lat"].to_numpy()[None, :])
        cf = cand.index.to_numpy()
        rows = []
        for i, f in enumerate(foc):
            di = d[i].copy()
            di[cf == f] = np.inf
            if kind == "knn":
                idx = np.argpartition(di, k)[:k]
                rows += [(f, cf[j], 1.0) for j in idx]
            else:
                idx = np.where(di <= band_km)[0]
                rows += [(f, cf[j], 1.0 / max(di[j], 1.0)) for j in idx]
        e = pd.DataFrame(rows, columns=["fips", "nbr", "w"])
    if not cross_state:
        st = info["state"]
        e = e[e["fips"].map(st) == e["nbr"].map(st)]
    return e.reset_index(drop=True)


def spatial_lag(values: pd.DataFrame, e: pd.DataFrame, col: str = "value") -> pd.DataFrame:
    """Space-time lag W x_t for each (fips, year): sum_j w_ij x_jt / sum_j w_ij over neighbours j with x_jt observed.

    `values` holds fips, year, `col` for every county the neighbours may come from (national rows when cross-state).
    Returns fips, year, wlag, n_nbr_obs. A county with no observed neighbour that year gets NaN.
    """
    v = values[["fips", "year", col]].dropna(subset=[col]).rename(columns={"fips": "nbr", col: "x"})
    m = e.merge(v, on="nbr", how="inner")
    m["wx"] = m["w"] * m["x"]
    g = m.groupby(["fips", "year"])
    out = pd.DataFrame({"wlag": g["wx"].sum() / g["w"].sum(), "n_nbr_obs": g["w"].size()}).reset_index()
    return out


def weight_matrix(fips: list[str], e: pd.DataFrame) -> np.ndarray:
    """Row-standardised W restricted to `fips` (rows with no neighbour inside the set stay zero)."""
    idx = {f: i for i, f in enumerate(fips)}
    W = np.zeros((len(fips), len(fips)))
    sub = e[e["fips"].isin(idx) & e["nbr"].isin(idx)]
    if len(sub):          # an empty map() comes back float, which numpy refuses as an index
        W[sub["fips"].map(idx).to_numpy(dtype=int), sub["nbr"].map(idx).to_numpy(dtype=int)] = sub["w"].to_numpy()
    rs = W.sum(axis=1, keepdims=True)
    return np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)


def morans_i(z: np.ndarray, W: np.ndarray, permutations: int = 499, seed: int = 0) -> dict:
    """Global Moran's I with a permutation pseudo p-value (two-sided, folded as in PySAL) and the normal z-score.

    I = (n / S0) * (z' W z) / (z' z), z centred. Units with no neighbour inside the set are dropped first.
    # R: spdep::moran.mc(x, listw, nsim = 499, zero.policy = TRUE)
    """
    z = np.asarray(z, dtype=float)
    keep = (W.sum(axis=1) > 0) & np.isfinite(z)
    z, W = z[keep], W[np.ix_(keep, keep)]
    rs = W.sum(axis=1, keepdims=True)
    W = np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)
    n = len(z)
    if n < 4 or np.allclose(z, z.mean()):
        return {"I": np.nan, "EI": np.nan, "p_sim": np.nan, "z_norm": np.nan, "n": n}
    zc = z - z.mean()
    S0 = W.sum()
    stat = lambda v: (n / S0) * (v @ W @ v) / (v @ v)
    I = stat(zc)
    watchdog.beat()
    rng = np.random.default_rng(seed)
    sims = np.array([stat(rng.permutation(zc)) for _ in range(permutations)])
    larger = int((sims >= I).sum())
    if permutations - larger < larger:
        larger = permutations - larger
    EI = -1.0 / (n - 1)
    # Normality variance (Cliff and Ord): S1 = 1/2 sum (w_ij + w_ji)^2, S2 = sum_i (w_i. + w_.i)^2
    S1 = 0.5 * ((W + W.T) ** 2).sum()
    S2 = ((W.sum(axis=1) + W.sum(axis=0)) ** 2).sum()
    VI = (n * n * S1 - n * S2 + 3 * S0 * S0) / ((n * n - 1) * S0 * S0) - EI ** 2
    return {"I": float(I), "EI": EI, "p_sim": (larger + 1) / (permutations + 1),
            "z_norm": float((I - EI) / np.sqrt(VI)) if VI > 0 else np.nan, "n": n}


def local_morans(z: np.ndarray, W: np.ndarray, permutations: int = 499, seed: int = 0,
                 alpha: float = 0.05) -> pd.DataFrame:
    """Local Moran's I_i = (z_i / m2) sum_j w_ij z_j with conditional-permutation pseudo p-values and quadrants.

    Quadrant: HH (high value, high neighbours), LL, LH, HL; "n.s." where p_sim >= alpha; "no neighbours" if isolated.
    # R: spdep::localmoran_perm(x, listw, nsim = 499) and its "quadr" attribute (mean-centred)
    """
    z = np.asarray(z, dtype=float)
    n = len(z)
    zc = z - np.nanmean(z)
    m2 = np.nansum(zc ** 2) / n
    rs = W.sum(axis=1, keepdims=True)
    Wr = np.divide(W, rs, out=np.zeros_like(W), where=rs > 0)
    lag = Wr @ zc
    Ii = zc * lag / m2
    rng = np.random.default_rng(seed)
    p = np.full(n, np.nan)
    for i in range(n):
        watchdog.beat()
        nb = np.nonzero(Wr[i])[0]
        k = len(nb)
        if k == 0:
            continue
        others = np.delete(np.arange(n), i)
        draws = np.array([rng.choice(others, size=k, replace=False) for _ in range(permutations)])
        sims = zc[i] * (zc[draws] * Wr[i, nb][None, :]).sum(axis=1) / m2
        larger = int((sims >= Ii[i]).sum())
        if permutations - larger < larger:
            larger = permutations - larger
        p[i] = (larger + 1) / (permutations + 1)
    quad = np.where(zc > 0, np.where(lag > 0, "HH", "HL"), np.where(lag > 0, "LH", "LL")).astype(object)
    quad[np.isnan(p)] = "no neighbours"
    sig = np.where(np.isnan(p), "no neighbours", np.where(p < alpha, quad, "n.s."))
    return pd.DataFrame({"Ii": Ii, "lag": lag, "p_sim": p, "quadrant": quad, "cluster": sig})
