#@@HEADER@@
"""
Reproduces the STI Index report: county and regional indexes, Tables 1-3, the 24 HIV-on-STI regressions with CR2
and wild-cluster-bootstrap inference, robustness checks, the 2024 cross-section, the 2024 STI forecast and its
back-test (Table A1), the index-performance check and the report's figures.

Inputs : the parquet files in DATA_DIR (parquet_data/ inside this script's folder or beside it).
Outputs: CSV tables and PNG figures in OUT_DIR.
Needs  : Python >= 3.10, pandas, numpy, scipy, pyarrow, matplotlib.

Every number in the PDF report comes from the functions below; the comments give the formula each one computes.
The wild-cluster-bootstrap draws use numpy's default_rng(SEED) in the same order as the app, so this script
reproduces the app's bootstrap p-values and intervals exactly.
"""
import hashlib
import itertools
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ---------------------------------------------------------------------------------------------------------------------
# 0. Configuration (written by Shiny-HIV from the report's configuration record; edit to explore other choices)
# ---------------------------------------------------------------------------------------------------------------------
#@@CONFIG@@

HERE = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("STIF_DATA_DIR") or next(
    (p for p in (HERE / "parquet_data", HERE.parent / "parquet_data") if p.is_dir()), HERE.parent / "parquet_data"))
OUT_DIR = Path(os.environ.get("STIF_OUT_DIR", HERE / f"output_index_{CONFIG['state']}_python"))
HIV = ["hiv_diagnoses", "hiv_prevalence"]
STIS = ["chlamydia", "gonorrhea", "syphilis"]
MEASURES = ["chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence"]
LABEL = {"chlamydia": "Chlamydia", "gonorrhea": "Gonorrhea", "syphilis": "Syphilis (P&S)",
         "hiv_diagnoses": "HIV diagnoses", "hiv_prevalence": "HIV prevalence"}
R2_LABEL = {"chlamydia": "R² chl.", "gonorrhea": "R² gon.", "syphilis": "R² syph."}
WEBB = np.array([-np.sqrt(1.5), -1.0, -np.sqrt(0.5), np.sqrt(0.5), 1.0, np.sqrt(1.5)])
MIN_CLUSTERS = 3                    # cluster-robust inference needs at least three counties
REGIONS = [r for r in ["R1", "R2", "R3", "R4"] if CONFIG["assignment"].get(r)]
REGION_OF = {f: r for r in REGIONS for f in CONFIG["assignment"][r]}


def region_label(r):
    n = CONFIG["region_names"].get(r, "")
    return f"{r} {n}".strip() if n and n != r else r


# ---------------------------------------------------------------------------------------------------------------------
# 1. Data: the AtlasPlus panel, denominators and the suppression mode
# ---------------------------------------------------------------------------------------------------------------------
def check_inputs():
    for rel, md5 in CONFIG["data_md5"].items():
        p = DATA_DIR / rel
        if not p.exists():
            sys.exit(f"Missing {p}. Unzip parquet_data.zip beside this script's folder or set STIF_DATA_DIR.")
        if hashlib.md5(p.read_bytes()).hexdigest() != md5:
            print(f"WARNING: {rel} differs from the file the report used (md5); results may differ.")


def load_rates():
    """Analysis rates for the state: rate_used = published rate, or k / pop13 x 1e5 for a suppressed HIV cell when the
    suppression mode includes bounds (k = 1, 2.5 or 4). HIV 2008-2024, STIs 2000-2023."""
    panel = pd.read_parquet(DATA_DIR / "atlas" / "atlas_county_panel.parquet")
    pop = pd.read_parquet(DATA_DIR / "population" / "county_population.parquet")
    for c in ("state", "fips", "county", "disease", "obs_status"):
        panel[c] = panel[c].astype(str)
    panel["year"] = panel["year"].astype(int)
    den = (pop[pop["source"].isin(["atlas_total", "atlas_13plus"])]
           .pivot_table(index=["fips", "year"], columns="source", values="population").reset_index()
           .rename(columns={"atlas_total": "pop_total", "atlas_13plus": "pop13"}))
    df = panel[panel["state"] == CONFIG["state"]].merge(den, on=["fips", "year"], how="left")
    df["population"] = np.where(df["disease"].isin(HIV), df["pop13"], df["pop_total"])
    df["rate_used"], df["is_bound"] = df["rate"].astype(float), False
    if CONFIG["mode"] not in ("exclude", "impute"):         # "impute": published values; section 4b imputes
        k = CONFIG["suppression_cases"]
        m = (df["obs_status"] == "suppressed") & df["disease"].isin(HIV) & df["rate"].isna() & (df["pop13"] > 0)
        df.loc[m, "rate_used"] = k / df.loc[m, "pop13"] * 1e5
        df.loc[m, "is_bound"] = True
    df = df[df["disease"].isin(MEASURES)]
    hiv = df["disease"].isin(HIV)
    df = df[(hiv & df["year"].between(2008, 2024)) | (~hiv & df["year"].between(2000, 2023))]
    out = df[["fips", "county", "disease", "year", "rate_used", "cases", "obs_status", "is_bound", "population"]]
    out = out.rename(columns={"rate_used": "rate"}).assign(rate_lwr=np.nan, rate_upr=np.nan, is_estimate=False)
    return out.reset_index(drop=True), pop[pop["state"] == CONFIG["state"]]


# ---------------------------------------------------------------------------------------------------------------------
# 1b. Suggested regions (the app's stif/region_suggest.py; Methods M12; D-86): run when the app suggested the regions
# ---------------------------------------------------------------------------------------------------------------------
def suggestion_rates():
    """County x year rates of the measure in the selection window. A suppressed HIV count (1 to 4 cases) enters at
    `suppressed_cases` over the 13+ population, whatever the report's own suppression mode; never as zero."""
    g = CONFIG["region_suggestion"]
    panel = pd.read_parquet(DATA_DIR / "atlas" / "atlas_county_panel.parquet")
    for c in ("fips", "disease", "obs_status"):
        panel[c] = panel[c].astype(str)
    d = panel[(panel["disease"] == g["metric"]) & panel["year"].astype(int).between(*g["years"])
              & panel["fips"].isin(g["counties"])].copy()
    d["year"] = d["year"].astype(int)
    if g["metric"] in HIV:
        pop = pd.read_parquet(DATA_DIR / "population" / "county_population.parquet")
        pop = pop[pop["source"].astype(str) == "atlas_13plus"].assign(fips=lambda p: p["fips"].astype(str))
        d = d.merge(pop[["fips", "year", "population"]].rename(columns={"population": "pop13"}), on=["fips", "year"],
                    how="left")
        m = (d["obs_status"] == "suppressed") & d["rate"].isna() & (d["pop13"] > 0)
        d.loc[m, "rate"] = g["suppressed_cases"] / d.loc[m, "pop13"] * 1e5
    return d.pivot_table(index="fips", columns="year", values="rate").reindex(index=g["counties"])


def suggestion_graph(fips):
    """Neighbour sets by position (shared border or corner); pieces with no land border between them are joined by the
    shortest centroid distance."""
    idx = {f: i for i, f in enumerate(fips)}
    nbr = [set() for _ in fips]
    adj = pd.read_parquet(DATA_DIR / "geo" / "adjacency.parquet")
    for a, b in zip(adj["fips"], adj["nbr"]):
        if a in idx and b in idx and a != b:
            nbr[idx[a]].add(idx[b])
            nbr[idx[b]].add(idx[a])

    def pieces():
        out, c = [-1] * len(fips), 0
        for s in range(len(fips)):
            if out[s] < 0:
                out[s], stack = c, [s]
                while stack:
                    for v in nbr[stack.pop()]:
                        if out[v] < 0:
                            out[v] = c
                            stack.append(v)
                c += 1
        return np.array(out)

    comp = pieces()
    if comp.max() > 0:
        info = pd.read_parquet(DATA_DIR / "geo" / "county_info.parquet").drop_duplicates("fips").set_index("fips")
        lon, lat = (np.radians(info.reindex(fips)[c].to_numpy(float)) for c in ("lon", "lat"))
        h = (np.sin((lat[None, :] - lat[:, None]) / 2) ** 2
             + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin((lon[None, :] - lon[:, None]) / 2) ** 2)
        D = np.arcsin(np.sqrt(np.clip(h, 0, 1)))
        D = np.where(np.isfinite(D), D, 1e9)
        while comp.max() > 0:
            i, j = np.unravel_index(int(np.argmin(np.where(comp[:, None] != comp[None, :], D, np.inf))), D.shape)
            nbr[i].add(int(j))
            nbr[j].add(int(i))
            comp = pieces()
    return nbr


def suggest_regions():
    """One row per county: level, suggested region, region used. Level: mean over the window of log1p(rate) minus the
    state mean that year. Regions: adjacent groups joined at the lowest Ward cost n_a n_b / (n_a + n_b) (gap of the
    means)^2, first pairs with a group under the minimum, then any pair until `max_regions` are left; R1 has the highest
    mean level. The minimum is `min_counties_first`; when that leaves one region and the app lowered it, `min_counties`."""
    g = CONFIG["region_suggestion"]
    z = np.log1p(suggestion_rates())
    z = z.loc[:, z.notna().any()]
    dev = z - z.mean(axis=0)
    level = dev.mean(axis=1).where(dev.notna().mean(axis=1) >= g["min_share"])
    fips = [f for f in g["counties"] if np.isfinite(level[f])]
    L, nbr = level[fips].to_numpy(), suggestion_graph(fips)
    lab, n = suggestion_merge(L, nbr, g["min_counties_first"], g["max_regions"])
    if len(n) < 2 and g["min_counties"] < g["min_counties_first"]:
        lab, n = suggestion_merge(L, nbr, g["min_counties"], g["max_regions"])
    order = sorted(n, key=lambda c: (-L[lab == c].mean(), c))
    sug = {f: f"R{order.index(c) + 1}" for f, c in zip(fips, lab.tolist())}
    return pd.DataFrame({"fips": g["counties"], "level": level.to_numpy(),
                         "suggested": [sug.get(f, "") for f in g["counties"]],
                         "used": [REGION_OF.get(f, "") for f in g["counties"]]})


def suggestion_merge(L, nbr, min_counties, max_regions):
    """Group of each county and {group: counties} after merging with this minimum size."""
    lab = np.arange(len(L))
    n, s, adj = {i: 1 for i in lab.tolist()}, dict(enumerate(L)), {i: set(v) for i, v in enumerate(nbr)}

    def cost(a, b):
        return n[a] * n[b] / (n[a] + n[b]) * (s[a] / n[a] - s[b] / n[b]) ** 2

    C = {(a, b): cost(a, b) for a in adj for b in adj[a] if a < b}
    while C:
        small = {c for c in n if n[c] < min_counties}
        if not small and len(n) <= max_regions:
            break
        pool = [(v, p) for p, v in C.items() if not small or p[0] in small or p[1] in small]
        if not pool:
            break
        a, b = min(pool)[1]
        lab[lab == b] = a
        n[a] += n.pop(b)
        s[a] += s.pop(b)
        for c in adj.pop(b):
            adj[c].discard(b)
            C.pop((min(b, c), max(b, c)), None)
            if c != a:
                adj[a].add(c)
                adj[c].add(a)
        for c in adj[a]:
            C[(min(a, c), max(a, c))] = cost(a, c)
    return lab, n


def region_warnings():
    """The report's warnings about its regions, or [] when they were not suggested."""
    g = CONFIG.get("region_suggestion") or {}
    return [w for w in (g.get("exploratory"), g.get("hiv_warning")) if w]


def write_region_suggestion():
    t = suggest_regions()
    t.to_csv(OUT_DIR / "region_suggestion.csv", index=False)
    diff = int((t["suggested"] != t["used"]).sum())
    g, w = CONFIG["region_suggestion"], region_warnings()
    if g["hiv_warning"]:
        w.append("This applies to results_cr2.csv, results_wcb.csv, table2_regressions.csv, robustness.csv, "
                 "cross_section.csv and fig_coefficients.png. The two-way results are in results_twfe.csv and "
                 "table2_twfe.csv. " + g["hiv_pooled"] + " (pooled_ols_*.csv, fig_pooled_ols_*.png)")
    (OUT_DIR / "WARNINGS.txt").write_text("\n\n".join(w) + "\n", encoding="utf-8")
    print(f"Suggested regions drawn again from {g['metric']}, {g['years'][0]}-{g['years'][1]}: {diff} counties differ "
          "from the regions used" + (" (they were changed by hand)." if g["modified"] else "."))
    print("\n".join(w))


def forecast_sti_2024(rates):
    """Per STI, pooled over the state's counties: OLS rate_t = a + b rate_{t-1} on 2015-2023, predicted for 2024 from
    2023 with a 95% prediction interval, floored at zero."""
    rows = []
    for j in STIS:
        d = rates[rates["disease"] == j].sort_values(["fips", "year"])
        d = d.assign(lag_rate=d.groupby("fips")["rate"].shift(1))
        fit = d[(d["year"] >= CONFIG["sti_forecast_fit_start"]) & d["rate"].notna() & d["lag_rate"].notna()]
        new = d[d["year"] == 2023]
        if len(fit) < 3 or new.empty:
            continue
        X = np.column_stack([np.ones(len(fit)), fit["lag_rate"]])
        beta, *_ = np.linalg.lstsq(X, fit["rate"].to_numpy(), rcond=None)
        resid = fit["rate"].to_numpy() - X @ beta
        dof = len(fit) - 2
        s2 = resid @ resid / dof
        XtXi = np.linalg.inv(X.T @ X)
        x0 = np.column_stack([np.ones(len(new)), new["rate"]])
        pred = x0 @ beta
        se = np.sqrt(s2 * (1 + np.einsum("ij,jk,ik->i", x0, XtXi, x0)))
        t = stats.t.ppf(0.975, dof)
        rows.append(pd.DataFrame({
            "fips": new["fips"].to_numpy(), "county": new["county"].to_numpy(), "disease": j, "year": 2024,
            "rate": np.maximum(pred, 0), "rate_lwr": np.maximum(pred - t * se, 0),
            "rate_upr": np.maximum(pred + t * se, 0), "cases": np.nan, "obs_status": "estimate",
            "is_bound": False, "population": np.nan, "is_estimate": True}))
    return pd.concat(rows, ignore_index=True) if rows else rates.iloc[:0]


def read_sti_forecasts(rates):
    """The report's 2024 STI values when they were forecast region by region (Ridge / LASSO / elastic net, the model
    with the lowest back-test error per region and STI): read from sti_forecasts_2024.csv, which this bundle carries."""
    p = HERE / "sti_forecasts_2024.csv"
    if not p.exists():
        sys.exit("This report's 2024 STI values were forecast by region; sti_forecasts_2024.csv must sit beside the "
                 "script (it comes in the reproduction bundle).")
    f = pd.read_csv(p, dtype={"fips": str})
    return pd.DataFrame({"fips": f["fips"], "county": f["county"], "disease": f["disease"], "year": 2024,
                         "rate": f["rate"].astype(float), "cases": np.nan, "obs_status": "estimate",
                         "is_bound": False, "population": np.nan, "rate_lwr": f["rate_lwr"].astype(float),
                         "rate_upr": f["rate_upr"].astype(float), "is_estimate": True})[rates.columns]


def pop_weights(pop, source, year):
    """Fixed county weights P_i: the chosen source and year (nearest year if absent); AtlasPlus-implied totals for any
    county the source lacks."""
    src = pop[pop["source"] == source]
    if src.empty:
        src = pop[pop["source"] == "atlas_total"]
    years = np.sort(src["year"].unique())
    use = int(years[np.argmin(np.abs(years - year))])
    w = src[src["year"] == use].set_index("fips")["population"]
    fb = pop[pop["source"] == "atlas_total"]
    fy = np.sort(fb["year"].unique())
    fb = fb[fb["year"] == int(fy[np.argmin(np.abs(fy - year))])].set_index("fips")["population"]
    missing = sorted(set(fb.index) - set(w.index))
    if missing:
        w = pd.concat([w, fb.loc[missing]])
    return w.astype(float)


# ---------------------------------------------------------------------------------------------------------------------
# 2. Indexes: w_ijt = y_ijt / ybar_jR,b (own region's base-year mean), s_ijt = y_ijt / ybar_j,b (statewide base)
# ---------------------------------------------------------------------------------------------------------------------
def wmean(v, w=None):
    ok = v.notna() if w is None else v.notna() & w.notna()
    if not ok.any():
        return np.nan
    return float(v[ok].mean()) if w is None else float(np.average(v[ok], weights=w[ok]))


def county_index(rates, P):
    b = CONFIG["base_year"]
    base_rows = rates[rates["year"] == b]
    pw = None if P is None else base_rows["fips"].map(P)
    state_base = {j: wmean(g["rate"], None if pw is None else pw.loc[g.index]) for j, g in base_rows.groupby("disease")}
    ci = rates[rates["fips"].isin(REGION_OF)].copy()
    ci["region"] = ci["fips"].map(REGION_OF)
    ci["pw"] = ci["fips"].map(P) if P is not None else 1.0
    bb = ci[ci["year"] == b]
    base = {k: wmean(g["rate"], None if P is None else g["pw"]) for k, g in bb.groupby(["region", "disease"])}
    ci["base"] = [base.get((r, j), np.nan) for r, j in zip(ci["region"], ci["disease"])]
    ci["base_state"] = ci["disease"].map(state_base)
    ci["w"] = ci["rate"] / ci["base"].where(ci["base"] > 0)            # a zero base leaves the index undefined
    ci["w_state"] = ci["rate"] / ci["base_state"].where(ci["base_state"] > 0)
    return ci.reset_index(drop=True)


def region_index(ci, P):
    rows = []
    for (r, j, t), g in ci.groupby(["region", "disease", "year"]):
        pw = None if P is None else g["pw"]
        rows.append({"region": r, "disease": j, "year": int(t), "w_bar": wmean(g["w"], pw),
                     "w_state_bar": wmean(g["w_state"], pw), "n_obs": int(g["w"].notna().sum()),
                     "n_counties": len(g), "n_bound": int(g["is_bound"].sum()), "base": g["base"].iat[0],
                     "base_state": g["base_state"].iat[0], "is_estimate": bool(g["is_estimate"].any())})
    return pd.DataFrame(rows)


def index_wide(ci):
    """One row per county-year with a column of w per measure (county-years with no index at all are dropped)."""
    return ci.pivot_table(index=["region", "fips", "county", "year"], columns="disease", values="w").reset_index()


def get_panel(wide, region, hiv, sti, max_year, P):
    if hiv not in wide or sti not in wide:
        return pd.DataFrame(columns=["geography", "county", "year", "y", "x", "w"])
    d = wide[(wide["region"] == region) & (wide["year"] <= max_year)]
    d = pd.DataFrame({"geography": d["fips"], "county": d["county"], "year": d["year"], "y": d[hiv],
                      "x": d[sti]}).dropna()
    d["w"] = 1.0 if P is None else d["geography"].map(P)
    d = d.dropna(subset=["w"])
    if P is not None and len(d):
        d["w"] = d["w"] / d["w"].mean()          # weights normalised to mean 1 within the design
    return d.reset_index(drop=True)


# ---------------------------------------------------------------------------------------------------------------------
# 3. Regression w^HIV_it = a_t + b w^STI_it + e_it (year fixed effects; WLS with weights w when weighted), and the
#    two-way model w^HIV_it = c_i + a_t + b w^STI_it + e_it (county and year fixed effects, D-60), reported with it
# ---------------------------------------------------------------------------------------------------------------------
def demean(m, groups, w):
    """Weighted within-group demeaning, column by column: m - (sum_g w m / sum_g w)[g]."""
    m = np.asarray(m, dtype=float)
    flat = m.ndim == 1
    m2 = m[:, None] if flat else m
    codes, uniq = pd.factorize(groups)
    sw = np.bincount(codes, weights=w)
    num = np.zeros((len(uniq), m2.shape[1]))
    np.add.at(num, codes, w[:, None] * m2)
    out = m2 - (num / sw[:, None])[codes]
    return out[:, 0] if flat else out


def twoway_resid(m, groups, years, w):
    """M_D m: residual of the weighted LS fit of m on county and year dummies, exact for unbalanced panels (FWL):
    demean within county, then remove the fit on the county-demeaned year dummies (first year dropped)."""
    m = np.asarray(m, dtype=float)
    flat = m.ndim == 1
    m2 = demean(m[:, None] if flat else m, groups, w)
    codes = pd.factorize(years, sort=True)[0]
    T = int(codes.max()) + 1 if len(codes) else 0
    if T > 1:
        Z = np.zeros((len(codes), T - 1))
        rows = np.nonzero(codes > 0)[0]
        Z[rows, codes[rows] - 1] = 1.0
        Zt = demean(Z, groups, w)
        m2 = m2 - Zt @ (np.linalg.pinv(Zt.T @ (w[:, None] * Zt)) @ (Zt.T @ (w[:, None] * m2)))
    return m2[:, 0] if flat else m2


def absorb(d, county_fe=False):
    """The model's residual maker: weighted year demeaning, or (county_fe) county and year effects."""
    w, yr = d["w"].to_numpy(float), d["year"].to_numpy()
    if county_fe:
        g = d["geography"].to_numpy()
        return lambda m: twoway_resid(m, g, yr, w)
    return lambda m: demean(m, yr, w)


NA_FIT = {"slope": np.nan, "r2_partial": np.nan, "r2_full": np.nan, "se_ols": np.nan, "p_ols": np.nan}


def ols_summary(d, county_fe=False):
    """Slope b = sum w x~ y~ / sum w x~^2 after absorbing the fixed effects (Frisch-Waugh-Lovell): year effects, or with
    county_fe county and year effects; partial R^2; full R^2; classical SE with n - p degrees of freedom. The two-way
    model has no estimate when it is saturated or x has no within-county variation."""
    w = d["w"].to_numpy(float)
    x, y, yr = d["x"].to_numpy(float), d["y"].to_numpy(float), d["year"].to_numpy()
    G, n = d["geography"].nunique(), len(d)
    if G > 1:
        M = absorb(d, county_fe)
        xt, yt = M(x), M(y)
        p = 1 + len(np.unique(yr)) + (G - 1 if county_fe else 0)
    else:
        xt, yt = x - np.average(x, weights=w), y - np.average(y, weights=w)
        p = 2
    D = np.sum(w * xt * xt)
    if county_fe and (n - p < 1 or not D > 1e-12 * max(np.sum(w * (x - np.average(x, weights=w)) ** 2), 1e-300)):
        return {"n": n, "counties": G, **NA_FIT}
    b = np.sum(w * xt * yt) / D
    e = yt - b * xt
    ssr = np.sum(w * e * e)
    sst = np.sum(w * (y - np.average(y, weights=w)) ** 2)
    se = np.sqrt(ssr / max(n - p, 1) / D)
    pval = 2 * stats.t.sf(abs(b / se), max(n - p, 1)) if se > 0 else np.nan
    r2p = np.sum(w * xt * yt) ** 2 / (D * np.sum(w * yt * yt)) if np.sum(w * yt * yt) > 0 else np.nan
    return {"n": n, "counties": G, "slope": b, "r2_partial": r2p, "r2_full": 1 - ssr / sst if sst > 0 else np.nan,
            "se_ols": se, "p_ols": pval}


def inv_sqrt_psd(A, tol=1e-10):
    vals, vecs = np.linalg.eigh((A + A.T) / 2)
    inv = np.where(vals > tol, 1.0 / np.sqrt(np.clip(vals, tol, None)), 0.0)
    return (vecs * inv) @ vecs.T


def cr2_inference(d, level=0.95, county_fe=False):
    """CR2 (Bell-McCaffrey) variance V = sum_g (p_g' e_g)^2, p_g = A_g X_g M c, A_g = (I - X_g M X_g')^(-1/2);
    Satterthwaite df = (tr Q)^2 / ||Q||_F^2 with Q_gh = 1[g=h] p_g'p_g - r_g' M r_h, r_g = X_g' p_g. With county_fe the
    county dummies join X; nested in the clusters they make I - X_g M X_g' singular, and A_g is the symmetric square
    root of its Moore-Penrose inverse (Pustejovsky and Tipton 2018)."""
    na = {"se": np.nan, "df": np.nan, "p": np.nan, "ci_l": np.nan, "ci_u": np.nan}
    if d["geography"].nunique() < MIN_CLUSTERS:     # two clusters + year effects: variance is identically 0
        return na
    w = d["w"].to_numpy(float)
    sw = np.sqrt(w)
    if county_fe:
        x = d["x"].to_numpy(float)
        xt = absorb(d, True)(x)
        if not np.sum(w * xt * xt) > 1e-12 * max(np.sum(w * (x - np.average(x, weights=w)) ** 2), 1e-300):
            return na
    dummies = pd.get_dummies(pd.Categorical(d["year"]), drop_first=True).to_numpy(dtype=float)
    if county_fe:
        dummies = np.column_stack([dummies, pd.get_dummies(pd.Categorical(d["geography"]),
                                                           drop_first=True).to_numpy(dtype=float)])
    X = np.column_stack([d["x"].to_numpy(float), np.ones(len(d)), dummies]) * sw[:, None]
    y = d["y"].to_numpy(float) * sw
    M = np.linalg.pinv(X.T @ X)
    beta = M @ X.T @ y
    e = y - X @ beta
    c = np.zeros(X.shape[1])
    c[0] = 1.0
    Mc = M @ c
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    P, R, V = [], np.zeros((X.shape[1], G)), 0.0
    for g in range(G):
        idx = np.nonzero(cl == g)[0]
        Xg = X[idx]
        pg = inv_sqrt_psd(np.eye(len(idx)) - Xg @ M @ Xg.T) @ (Xg @ Mc)
        V += float(pg @ e[idx]) ** 2
        P.append(pg)
        R[:, g] = Xg.T @ pg
    Q = -R.T @ M @ R
    Q[np.diag_indices(G)] += np.array([pg @ pg for pg in P])
    df = np.trace(Q) ** 2 / np.sum(Q * Q)
    se = np.sqrt(V)
    if county_fe and not (se > 0 and np.isfinite(df)):
        return na
    crit = stats.t.ppf(0.5 + level / 2, df)
    return {"se": se, "df": df, "p": 2 * stats.t.sf(abs(beta[0] / se), df), "ci_l": beta[0] - crit * se,
            "ci_u": beta[0] + crit * se}


def wcb_setup(d, county_fe=False):
    """Closed form of the restricted wild cluster bootstrap-t: with u_r = y~ - b0 x~ and Webb weights v_g,
    b* - b0 = sum_g v_g a_g / D, a_g = sum_{i in g} w x~ M(u_r 1[cluster g]); scores need A = A_y - b0 A_x. M is the
    model's residual maker (year demeaning, or the two-way residual maker with county_fe)."""
    w = d["w"].to_numpy(float)
    cl = pd.factorize(d["geography"])[0]
    G = cl.max() + 1
    resid = absorb(d, county_fe)
    x_t, y_t = resid(d["x"].to_numpy(float)), resid(d["y"].to_numpy(float))
    D = np.sum(w * x_t * x_t)
    b = np.sum(w * x_t * y_t) / D
    scores = np.bincount(cl, weights=w * x_t * (y_t - b * x_t), minlength=G)

    def a_matrix(z):
        U = np.zeros((len(z), G))
        U[np.arange(len(z)), cl] = z
        A = np.zeros((G, G))
        np.add.at(A, cl, (w * x_t)[:, None] * resid(U))
        return A

    return {"G": G, "D": D, "b": b, "A_y": a_matrix(y_t), "A_x": a_matrix(x_t),
            "cc": np.bincount(cl, weights=w * x_t * x_t, minlength=G), "se0": np.sqrt(np.sum(scores ** 2)) / D}


def wcb_tstats(st, beta0, V):
    A = st["A_y"] - beta0 * st["A_x"]
    beta = (V @ A.sum(axis=0)) / st["D"]
    scores = V @ A.T - np.outer(beta, st["cc"])
    return beta / np.sqrt(np.sum(scores ** 2, axis=1) / st["D"] ** 2)


def wcb_p(st, beta0, V):
    t_obs = (st["b"] - beta0) / st["se0"]
    t = wcb_tstats(st, beta0, V)
    t = t[np.isfinite(t)]
    return float(np.mean(np.abs(t) >= abs(t_obs)))


def wcb_bound(st, V, direction):
    """95% interval endpoint by test inversion: widen until p < 0.05, then solve p(b) = 0.05."""
    inner, step = st["b"], 2 * st["se0"]
    outer = st["b"] + direction * step
    for _ in range(12):
        if wcb_p(st, outer, V) < 0.05:
            break
        inner, step = outer, step * 2
        outer = st["b"] + direction * step
    if wcb_p(st, outer, V) >= 0.05:
        return direction * np.inf
    lo, hi = sorted((inner, outer))
    try:
        return optimize.brentq(lambda bb: wcb_p(st, bb, V) - 0.05, lo, hi, xtol=st["se0"] / 100)
    except ValueError:
        return outer


def wcb_inference(d, B, rng, county_fe=False):
    na = {"p": np.nan, "ci_l": np.nan, "ci_u": np.nan, "se_cluster": np.nan, "draws": np.nan}
    G = d["geography"].nunique()
    if G < 2:
        return na
    if G < MIN_CLUSTERS:                     # undefined; the draws are still taken so the random stream matches
        rng.choice(WEBB, size=(B, G))
        return na
    st = wcb_setup(d, county_fe)
    x, w = d["x"].to_numpy(float), d["w"].to_numpy(float)
    if county_fe and not st["D"] > 1e-12 * max(np.sum(w * (x - np.average(x, weights=w)) ** 2), 1e-300):
        rng.choice(WEBB, size=(B, st["G"]))            # no within variation; draws kept for the stream
        return na
    V = rng.choice(WEBB, size=(B, st["G"]))
    return {"p": wcb_p(st, 0.0, V), "ci_l": wcb_bound(st, V, -1), "ci_u": wcb_bound(st, V, 1),
            "se_cluster": st["se0"], "draws": B}


def placebo(panel, reps, B, rng):
    """Shuffle whole county HIV series within the region; the share of shuffles each method rejects at 5%."""
    Y = panel.pivot(index="geography", columns="year", values="y")
    X = panel.pivot(index="geography", columns="year", values="x").reindex(index=Y.index, columns=Y.columns)
    Wt = panel.pivot(index="geography", columns="year", values="w").reindex(index=Y.index, columns=Y.columns)
    counties, yrs = Y.index.to_numpy(), Y.columns.to_numpy()
    long_x, long_w = X.to_numpy().ravel(order="F"), Wt.to_numpy().ravel(order="F")
    long_g, long_t = np.tile(counties, len(yrs)), np.repeat(yrs, len(counties))
    Ym = Y.to_numpy()
    p_cr2, p_wcb = [], []
    for _ in range(reps):
        long_y = Ym[rng.permutation(len(counties))].ravel(order="F")
        keep = ~np.isnan(long_y) & ~np.isnan(long_x)
        dd = pd.DataFrame({"geography": long_g[keep], "year": long_t[keep], "y": long_y[keep], "x": long_x[keep],
                           "w": long_w[keep]})
        if dd["geography"].nunique() < 2:
            continue
        if dd["geography"].nunique() < MIN_CLUSTERS:
            rng.choice(WEBB, size=(B, dd["geography"].nunique()))
            continue
        p_cr2.append(cr2_inference(dd)["p"])
        st = wcb_setup(dd)
        p_wcb.append(wcb_p(st, 0.0, rng.choice(WEBB, size=(B, st["G"]))))
    return {"placebo_draws": len(p_wcb), "rej_cr2": float(np.nanmean(np.array(p_cr2) < 0.05)),
            "rej_wcb": float(np.nanmean(np.array(p_wcb) < 0.05))}


def regressions(wide, P):
    end = 2024 if CONFIG["forecast_2024"] else 2023
    samples = {f"2008-{end}": end} if end == 2023 else {"2008-2024": 2024, "2008-2023": 2023}
    rng = np.random.default_rng(CONFIG["seed"])
    cr2, wcb = [], []
    for (sample, last), hiv, sti, r in itertools.product(samples.items(), HIV, STIS, REGIONS):
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        key = {"sample": sample, "hiv": hiv, "sti": sti, "region": r}
        o = ols_summary(d)
        cr2.append({**key, **o, **cr2_inference(d), "method": "CR2"})
        wcb.append({**key, **o, **wcb_inference(d, CONFIG["wcb_draws"], rng), "method": "WCB"})
    return pd.DataFrame(cr2), pd.DataFrame(wcb), samples


def twfe_regressions(wide, P, samples, method):
    """The same designs with county and year fixed effects (D-60), with the run's inference method; the bootstrap
    draws come from their own stream (seed + 2), so the year-effects results above are unchanged."""
    rng = np.random.default_rng(CONFIG["seed"] + 2)
    rows = []
    for (sample, last), hiv, sti, r in itertools.product(samples.items(), HIV, STIS, REGIONS):
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        key = {"sample": sample, "hiv": hiv, "sti": sti, "region": r}
        o = ols_summary(d, county_fe=True)
        if method == "WCB":
            rows.append({**key, **o, **wcb_inference(d, CONFIG["wcb_draws"], rng, county_fe=True), "method": "WCB"})
        else:
            rows.append({**key, **o, **cr2_inference(d, county_fe=True), "method": "CR2"})
    return pd.DataFrame(rows)


def run_placebo(wide, P):
    rng = np.random.default_rng(CONFIG["seed"] + 1)
    rows = []
    for hiv, sti, r in itertools.product(HIV, STIS, REGIONS):
        sub = wide[wide["region"] == r]
        if hiv not in sub or sti not in sub:
            continue
        pan = pd.DataFrame({"geography": sub["fips"], "year": sub["year"], "y": sub[hiv], "x": sub[sti]})
        pan["w"] = 1.0 if P is None else pan["geography"].map(P)
        if pan["geography"].nunique() < 3:
            continue
        rows.append({"region": r, "hiv": hiv, "sti": sti,
                     **placebo(pan, CONFIG["placebo_reps"], CONFIG["placebo_draws"], rng)})
    return pd.DataFrame(rows)


def robustness(wide, P, last):
    """Slope without year effects, with county instead of year effects, and the leave-one-county-out range."""
    def slope(d):
        return ols_summary(d)["slope"] if len(d) > 2 else np.nan
    rows = []
    for hiv, sti, r in itertools.product(HIV, STIS, REGIONS):
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        base = {"hiv": hiv, "sti": sti, "region": r, "slope": slope(d),
                "slope_no_fe": ols_summary(d.assign(geography="all"))["slope"]}
        if d["geography"].nunique() < 2:
            rows.append({**base, "slope_county_fe": np.nan, "loo_min": np.nan, "loo_max": np.nan, "loo_county": ""})
            continue
        loo = {g: slope(d[d["geography"] != g]) for g in d["geography"].unique()}
        loo = {g: v for g, v in loo.items() if np.isfinite(v)}
        infl = max(loo, key=lambda g: abs(loo[g] - base["slope"])) if loo else ""
        rows.append({**base, "slope_county_fe": ols_summary(d.assign(year=d["geography"]))["slope"],
                     "loo_min": min(loo.values()) if loo else np.nan, "loo_max": max(loo.values()) if loo else np.nan,
                     "loo_county": d.loc[d["geography"] == infl, "county"].iat[0] if infl else ""})
    return pd.DataFrame(rows)


def cross_section(wide, P):
    years = [2023, 2024] if CONFIG["forecast_2024"] else [2022, 2023]
    rows = []
    for hiv, sti, r, yr in itertools.product(HIV, STIS, REGIONS, years):
        d = get_panel(wide, r, hiv, sti, 2024, P)
        d = d[d["year"] == yr]
        if len(d) < 3:
            continue
        w, x, y = d["w"].to_numpy(), d["x"].to_numpy(), d["y"].to_numpy()
        mx, my = np.average(x, weights=w), np.average(y, weights=w)
        sxy, sxx, syy = np.sum(w * (x - mx) * (y - my)), np.sum(w * (x - mx) ** 2), np.sum(w * (y - my) ** 2)
        rows.append({"hiv": hiv, "sti": sti, "region": r, "year": yr, "counties": len(d),
                     "slope": sxy / sxx if sxx > 0 else np.nan,
                     "r": sxy / np.sqrt(sxx * syy) if sxx > 0 and syy > 0 else np.nan,
                     "sti_estimated": yr == 2024 and CONFIG["forecast_2024"]})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------
# 4. STI forecast back-test (Table A1) and the index-performance check
# ---------------------------------------------------------------------------------------------------------------------
def sti_backtest(rates_no_fc):
    obs = rates_no_fc[rates_no_fc["disease"].isin(STIS) & rates_no_fc["rate"].notna()].sort_values(
        ["disease", "fips", "year"]).copy()
    obs["lag_rate"] = obs.groupby(["disease", "fips"])["rate"].shift(1)
    last = int(obs["year"].max())
    start = CONFIG["sti_forecast_fit_start"]
    rows = []
    for target, j in itertools.product(range(last - 2, last + 1), STIS):
        test = obs[(obs["disease"] == j) & (obs["year"] == target) & obs["lag_rate"].notna()]
        train = obs[(obs["disease"] == j) & obs["year"].between(start, target - 1) & obs["lag_rate"].notna()]
        if len(test) == 0 or len(train) < 3:
            continue
        b = np.polyfit(train["lag_rate"], train["rate"], 1)
        lag_pred = np.maximum(np.polyval(b, test["lag_rate"]), 0)
        trend = []
        for f in test["fips"]:
            t = obs[(obs["disease"] == j) & (obs["fips"] == f) & obs["year"].between(start, target - 1)]
            trend.append(max(np.polyval(np.polyfit(t["year"], t["rate"], 1), target), 0) if len(t) > 1 else np.nan)
        rows.append({"disease": j, "target": target,
                     "Prior-year model (used)": np.mean(np.abs(lag_pred - test["rate"])),
                     "Repeat last year": np.mean(np.abs(test["lag_rate"] - test["rate"])),
                     "County linear trend": np.nanmean(np.abs(np.array(trend) - test["rate"].to_numpy())),
                     "Bias, prior-year model": np.mean(lag_pred - test["rate"]), "Mean rate": test["rate"].mean()})
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out = out.groupby("disease").mean(numeric_only=True).drop(columns="target").reset_index()
    out["Disease"] = out["disease"].map(LABEL)
    return out[["Disease", "Mean rate", "Prior-year model (used)", "Repeat last year", "County linear trend",
                "Bias, prior-year model"]]


def index_performance(rates, P, published=None):
    """For each forecast year t in the evaluation window: (W)LS of w^HIV_s on w^HIV_{s-1} and w^STI_{s-1} over the
    region's county-years s <= t-1, predict w^HIV_t, convert to a rate with the region's HIV base, compare with the
    published rate. Benchmark: persistence. Skill = 1 - RMSE / RMSE_naive; both weighting configurations."""
    t0, t1 = CONFIG["eval_years"]
    rows = []
    for weighted in (False, True):
        ci = county_index(rates, P if weighted else None)
        wide = index_wide(ci)
        base = ci.drop_duplicates(["region", "disease"]).set_index(["region", "disease"])["base"]
        actual = (published if published is not None else ci).set_index(["fips", "disease", "year"])["rate"]
        for hiv, sti, r in itertools.product(HIV, STIS, REGIONS):
            if hiv not in wide or sti not in wide:
                continue
            d = wide[wide["region"] == r][["fips", "year", hiv, sti]].sort_values(["fips", "year"])
            d["y_lag"] = d.groupby("fips")[hiv].shift(1)
            d["x_lag"] = d.groupby("fips")[sti].shift(1)
            d["pw"] = d["fips"].map(P) if weighted else 1.0
            em, en, ww = [], [], []
            for t in range(t0, t1 + 1):
                tr = d[d["year"] <= t - 1].dropna(subset=[hiv, "y_lag", "x_lag", "pw"])
                te = d[d["year"] == t].dropna(subset=["y_lag", "x_lag"])
                if len(tr) < 5 or te.empty:
                    continue
                X = np.column_stack([np.ones(len(tr)), tr["y_lag"], tr["x_lag"]])
                sw = np.sqrt(tr["pw"].to_numpy())
                beta, *_ = np.linalg.lstsq(X * sw[:, None], tr[hiv].to_numpy() * sw, rcond=None)
                pred_w = np.column_stack([np.ones(len(te)), te["y_lag"], te["x_lag"]]) @ beta
                b = base.get((r, hiv), np.nan)
                act = np.array([actual.get((f, hiv, t), np.nan) for f in te["fips"]])
                ok = np.isfinite(act) & np.isfinite(pred_w)
                em += list((np.maximum(pred_w, 0) * b - act)[ok])
                en += list((te["y_lag"].to_numpy() * b - act)[ok])
                ww += list(te["pw"].to_numpy()[ok] if weighted else np.ones(ok.sum()))
            if not em:
                continue
            em, en, wv = np.array(em), np.array(en), np.array(ww)
            rm, rn = np.sqrt(np.average(em ** 2, weights=wv)), np.sqrt(np.average(en ** 2, weights=wv))
            rows.append({"weighting": "population-weighted" if weighted else "unweighted", "region": r, "hiv": hiv,
                         "sti": sti, "n": len(em), "rmse_model": rm, "rmse_naive": rn,
                         "skill": 1 - rm / rn if rn > 0 else np.nan})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------------------------------
# 4b. Multiple imputation of suppressed HIV counts (mode "impute"; the app's stif/imputation.py and Methods M2)
# ---------------------------------------------------------------------------------------------------------------------
# The imputations themselves come with this bundle (imputations.csv: one row per suppressed HIV county-year, one column
# m0, m1, ... per imputation, each a count in 1-4), drawn by the app from a negative binomial with county effects,
# year effects and the three STI indexes (data augmentation). Like the data, they are an input here: every estimate is
# recomputed on each completed panel and pooled by Rubin's rules, which this script reproduces exactly.
def complete(rates, draws, m):
    """Rates with imputation m in place of every suppressed HIV count (rate = count / population aged 13+ x 1e5)."""
    out = rates.copy()
    out["is_imputed"] = False
    key = pd.MultiIndex.from_frame(out[["fips", "disease", "year"]])
    pos = key.get_indexer(pd.MultiIndex.from_frame(draws[["fips", "disease", "year"]]))
    assert (pos >= 0).all(), "imputations.csv does not match the data"
    out.iloc[pos, out.columns.get_loc("rate")] = draws[f"m{m}"].to_numpy(float) / out["population"].to_numpy(float)[pos] * 1e5
    out.iloc[pos, out.columns.get_loc("is_imputed")] = True
    return out


def rubin(Q, U, nu_com, level=0.95):
    """Rubin's rules; df 1 / (1/nu_old + 1/nu_obs), nu_old = (M-1)/lambda^2, nu_obs = nu_com (1 - lambda)."""
    Q, U = np.asarray(Q, float), np.asarray(U, float)
    M = len(Q)
    qbar = float(Q.mean())
    if M < 2 or not np.isfinite(U).all() or not np.isfinite(nu_com):
        return {"est": qbar, "se": np.nan, "df": np.nan, "ci_l": np.nan, "ci_u": np.nan, "p": np.nan,
                "lambda": np.nan, "mc_se": float(Q.std(ddof=1) / np.sqrt(M)) if M > 1 else np.nan}
    ubar, B = float(U.mean()), float(Q.var(ddof=1))
    T = ubar + (1 + 1 / M) * B
    lam = (1 + 1 / M) * B / T if T > 0 else 0.0
    nu_old = np.inf if lam == 0 else (M - 1) / lam ** 2
    nu_obs = nu_com * (1 - lam)
    nu = 1 / (1 / nu_old + 1 / nu_obs) if nu_obs > 0 else np.nan
    se = np.sqrt(T)
    crit = stats.t.ppf(0.5 + level / 2, nu)
    return {"est": qbar, "se": float(se), "df": float(nu), "ci_l": qbar - crit * se, "ci_u": qbar + crit * se,
            "p": float(2 * stats.t.sf(abs(qbar) / se, nu)) if se > 0 else np.nan, "lambda": float(lam),
            "mc_se": float(np.sqrt(B / M))}


def n_imputations(draws):
    return sum(1 for c in draws.columns if c.startswith("m") and c[1:].isdigit())


def robust_parts(wide, P, last):
    rows = []
    for hiv, sti, r in itertools.product(HIV, STIS, REGIONS):
        d = get_panel(wide, r, hiv, sti, last, P)
        if len(d) < 3:
            continue
        key = {"hiv": hiv, "sti": sti, "region": r}
        rows += [{**key, "kind": "slope", "geography": "", "county": "", "value": ols_summary(d)["slope"]},
                 {**key, "kind": "no_fe", "geography": "", "county": "",
                  "value": ols_summary(d.assign(geography="all"))["slope"]}]
        if d["geography"].nunique() < 2:
            continue
        rows.append({**key, "kind": "county_fe", "geography": "", "county": "",
                     "value": ols_summary(d.assign(year=d["geography"]))["slope"]})
        for g in d["geography"].unique():
            dd = d[d["geography"] != g]
            rows.append({**key, "kind": "loo", "geography": g, "county": d.loc[d["geography"] == g, "county"].iat[0],
                         "value": ols_summary(dd)["slope"] if len(dd) > 2 else np.nan})
    return pd.DataFrame(rows, columns=["hiv", "sti", "region", "kind", "geography", "county", "value"])


def pool_robustness(R):
    pooled = R.groupby(["hiv", "sti", "region", "kind", "geography", "county"], sort=False)["value"].mean().reset_index()
    rows = []
    for (hiv, sti, r), g in pooled.groupby(["hiv", "sti", "region"], sort=False):
        val = {k: g.loc[g["kind"] == k, "value"] for k in ("slope", "no_fe", "county_fe")}
        base = {"hiv": hiv, "sti": sti, "region": r, "slope": float(val["slope"].iat[0]),
                "slope_no_fe": float(val["no_fe"].iat[0])}
        loo = g[(g["kind"] == "loo") & np.isfinite(g["value"])]
        if val["county_fe"].empty:
            rows.append({**base, "slope_county_fe": np.nan, "loo_min": np.nan, "loo_max": np.nan, "loo_county": ""})
            continue
        infl = loo.loc[(loo["value"] - base["slope"]).abs().idxmax()] if len(loo) else None
        rows.append({**base, "slope_county_fe": float(val["county_fe"].iat[0]),
                     "loo_min": loo["value"].min() if len(loo) else np.nan,
                     "loo_max": loo["value"].max() if len(loo) else np.nan,
                     "loo_county": infl["county"] if infl is not None else ""})
    return pd.DataFrame(rows)


def pool_fits(F, M):
    """Rubin's rules per design: slope, CR2 SE, Barnard-Rubin df, interval and p; R^2 averaged."""
    rows = []
    for k, g in F.groupby(["sample", "hiv", "sti", "region"], sort=False):
        r = rubin(g["slope"], g["se"] ** 2, g["df"].iat[0])
        ols = rubin(g["slope"], g["se_ols"] ** 2, max(g["n"].iat[0] - 2, 1))
        rows.append({"sample": k[0], "hiv": k[1], "sti": k[2], "region": k[3], "n": int(g["n"].iat[0]),
                     "counties": int(g["counties"].iat[0]), "slope": r["est"], "r2_partial": g["r2_partial"].mean(),
                     "r2_full": g["r2_full"].mean(), "se_ols": ols["se"], "p_ols": ols["p"], "se": r["se"],
                     "df": r["df"], "p": r["p"], "ci_l": r["ci_l"], "ci_u": r["ci_u"], "method": "CR2",
                     "mi_lambda": r["lambda"], "mi_mc_se": r["mc_se"], "mi_imputations": M})
    return pd.DataFrame(rows)


def mi_analysis(rates, P, draws):
    """Every estimate on each completed panel; slopes and CR2 pooled by Rubin's rules, the rest averaged."""
    M = n_imputations(draws)
    end = 2024 if CONFIG["forecast_2024"] else 2023
    samples = {f"2008-{end}": end} if end == 2023 else {"2008-2024": 2024, "2008-2023": 2023}
    main_sample = next(iter(samples))
    fits, fits_fe, robs, xs, stack, hiv_series, county_hiv = [], [], [], [], [], [], []
    ci_m = None
    for m in range(M):
        ci_m = county_index(complete(rates, draws, m), P)
        wide_m = index_wide(ci_m)
        for (sample, last), hiv, sti, r in itertools.product(samples.items(), HIV, STIS, REGIONS):
            d = get_panel(wide_m, r, hiv, sti, last, P)
            if len(d) < 3:
                continue
            fits.append({"m": m, "sample": sample, "hiv": hiv, "sti": sti, "region": r, **ols_summary(d),
                         **cr2_inference(d)})
            fits_fe.append({"m": m, "sample": sample, "hiv": hiv, "sti": sti, "region": r,
                            **ols_summary(d, county_fe=True), **cr2_inference(d, county_fe=True)})
        robs.append(robust_parts(wide_m, P, samples[main_sample]).assign(m=m))
        xs.append(cross_section(wide_m, P).assign(m=m))
        stack.append(ci_m[["rate", "w", "w_state", "base", "base_state"]].to_numpy(float))
        hiv_series.append(region_index(ci_m[ci_m["disease"].isin(HIV)], P)[
            ["region", "disease", "year", "w_bar"]].assign(m=m))          # for Index LASSO (section 4c)
        county_hiv.append(ci_m.loc[ci_m["disease"].isin(HIV) & ci_m["w"].notna(),
                                   ["fips", "disease", "year", "w"]].assign(m=m))   # for section 4d
    res = pool_fits(pd.DataFrame(fits), M)
    res_fe = pool_fits(pd.DataFrame(fits_fe), M)
    ci = ci_m.copy()
    ci[["rate", "w", "w_state", "base", "base_state"]] = np.nanmean(np.stack(stack), axis=0)
    ri = region_index(ci, P)
    pub = ci.assign(pub=ci["w"].notna() & ~ci["is_imputed"], imp=ci["w"].notna() & ci["is_imputed"])
    cnt = pub.groupby(["region", "disease", "year"])[["pub", "imp"]].sum().reset_index()
    ri = ri.drop(columns="n_obs").merge(cnt.rename(columns={"pub": "n_obs", "imp": "n_imputed"}),
                                        on=["region", "disease", "year"], how="left")
    X = pd.concat(xs, ignore_index=True)
    cross = (X.groupby(["hiv", "sti", "region", "year"], sort=False)
             .agg(counties=("counties", "first"), slope=("slope", "mean"), r=("r", "mean"),
                  sti_estimated=("sti_estimated", "first")).reset_index()) if len(X) else X
    return (ci, ri, index_wide(ci), res, samples, pool_robustness(pd.concat(robs, ignore_index=True)), cross,
            pd.concat(hiv_series, ignore_index=True), pd.concat(county_hiv, ignore_index=True), res_fe)


def index_performance_mi(rates, P_all, draws):
    """The predictive check on the first CONFIG['mi_predictive'] completed panels, scored on published rates only."""
    parts = [index_performance(complete(rates, draws, m), P_all, rates).assign(m=m)
             for m in range(min(n_imputations(draws), CONFIG["mi_predictive"]))]
    pc = pd.concat(parts, ignore_index=True)
    return (pc.groupby(["weighting", "region", "hiv", "sti"], sort=False)
            .agg(n=("n", "first"), rmse_model=("rmse_model", "mean"), rmse_naive=("rmse_naive", "mean"),
                 skill=("skill", "mean")).reset_index())


# ---------------------------------------------------------------------------------------------------------------------
# 4c. Index LASSO: lag selection and prediction of the HIV index (the app's stif/index_lasso.py; Methods M11; D-85)
# ---------------------------------------------------------------------------------------------------------------------
# One observation per year: the regional index w_bar of section 2, observed years only (no 2024 STI forecasts).
#   Section 1, per region and series:  w(R,t) = a + f1 w(R,t-1) + f2 w(R,t-2) + f3 w(R,t-3) + e
#       LASSO on the exact path, the penalty with the smallest AICc; OLS refitted on the lags it keeps.
#   Section 2, HIV only:  HIV(R,t) on the HIV and STI lags Section 1 selected, by LASSO and by OLS with all of them.
# Rolling origin: year t is forecast from a model whose lags, penalty and coefficients come from the years before t,
# against the last value observed. Under multiple imputation, on every panel; a lag is selected when half keep it.
SERIES = ("hiv", "gonorrhea", "chlamydia", "syphilis")
LAGS = (1, 2, 3)
MIN_ROWS = 8                  # fewest years a model is fitted on, in full or in a rolling forecast
MIN_FORECASTS = 3             # fewer one-year-ahead forecasts than this give no RMSE
KEEP_SHARE = 0.5              # share of the imputed panels that must keep a lag
ACF_LAGS = 10
_EPS = 1e-10


def il_ols(y: np.ndarray, X: np.ndarray, intercept: bool) -> dict | str:
    """OLS with classical inference, or the reason there is no estimate.

    β = (X'X)⁻¹X'y, V = s²(X'X)⁻¹ with s² = e'e/(n - p); R² centred with an intercept, uncentred without; F of the
    slopes (all coefficients without an intercept) = Wald / k on (k, n - p) df; DW = Σ(e_t - e_{t-1})²/Σe_t²;
    VIF = diag(corr(Z)⁻¹) over the non-constant regressors Z."""
    n, p = X.shape
    df = n - p
    if df < 1:
        return f"{n} years for {p} parameters"
    if np.linalg.matrix_rank(X) < p:
        return "regressors are collinear in this window"
    XtX = X.T @ X
    XtX_inv = np.linalg.inv(XtX)
    beta = np.linalg.solve(XtX, X.T @ y)
    e = y - X @ beta
    ssr = float(e @ e)
    V = ssr / df * XtX_inv
    tss = float(((y - y.mean()) ** 2).sum()) if intercept else float((y ** 2).sum())
    r2 = 1 - ssr / tss if tss > 0 else np.nan
    adj = 1 - (1 - r2) * ((n - 1) if intercept else n) / df
    S = list(range(1, p)) if intercept else list(range(p))
    k = len(S)
    F = float(beta[S] @ np.linalg.solve(V[np.ix_(S, S)], beta[S]) / k) if k and ssr > 0 else np.nan
    Z = X[:, 1:] if intercept else X
    if Z.shape[1] < 2:
        vif = 1.0 if Z.shape[1] == 1 else np.nan
    else:
        C = np.corrcoef(Z, rowvar=False)
        vif = float(np.max(np.diag(np.linalg.inv(C)))) if np.isfinite(C).all() else np.nan
    return {"beta": beta, "V": V, "df": df, "n": n, "p": p, "k": k, "S": S, "r2": r2, "adj_r2": adj, "F": F,
            "dw": float(np.sum(np.diff(e) ** 2) / ssr) if ssr > 0 else np.nan, "vif": vif, "e": e}


def d1_test(Q: np.ndarray, U: np.ndarray, nu_com: float) -> tuple[float, float]:
    """D1 (Li, Raghunathan and Rubin 1991) for H0: Q = 0 over M imputations, and its denominator df.

    Q: M × k estimates, U: M × k × k covariances. r = (1 + 1/M) tr(B Ū⁻¹)/k; D1 = Q̄'Ū⁻¹Q̄ / (k(1 + r));
    df: t = k(M - 1); 4 + (t - 4)[1 + (1 - 2/t)/r]² if t > 4, else t(1 + 1/k)(1 + 1/r)²/2; capped at ν_com (with
    nothing imputed, r = 0 and D1 is the classical F on (k, ν_com) df)."""
    M, k = Q.shape
    qbar, ubar = Q.mean(axis=0), U.mean(axis=0)
    B = np.cov(Q, rowvar=False, ddof=1).reshape(k, k) if M > 1 else np.zeros((k, k))
    r = (1 + 1 / M) * float(np.trace(B @ np.linalg.inv(ubar))) / k
    D = float(qbar @ np.linalg.solve(ubar, qbar)) / (k * (1 + r))
    if r <= 0:
        nu = np.inf
    else:
        t = k * (M - 1)
        nu = 4 + (t - 4) * (1 + (1 - 2 / t) / r) ** 2 if t > 4 else t * (1 + 1 / k) * (1 + 1 / r) ** 2 / 2
    return D, float(min(nu, nu_com))


def il_store(ri: pd.DataFrame) -> dict:
    """{(region, measure): the observed regional index by year, every calendar year present (NaN where missing)}."""
    d = ri[~ri["is_estimate"].astype(bool)] if "is_estimate" in ri else ri
    out = {}
    for (r, j), g in d.groupby(["region", "disease"]):
        s = g.set_index("year")["w_bar"].astype(float).dropna()
        if len(s):
            out[(r, j)] = s.reindex(range(int(s.index.min()), int(s.index.max()) + 1))
    return out


def lag_frame(store: dict, region: str, target: str, terms: list[tuple[str, int]]) -> pd.DataFrame:
    """y = the target's index in year t and one column per (measure, lag) with that measure's index in year t - lag.
    Years with any value missing are dropped, so a gap in the series removes the years whose lags fall in it."""
    y = store.get((region, target))
    if y is None:
        return pd.DataFrame(columns=pd.Index(["y", *terms], tupleize_cols=False), dtype=float)
    yrs = y.index.to_numpy(int)
    D = np.full((len(yrs), 1 + len(terms)), np.nan)
    D[:, 0] = y.to_numpy(float)
    for i, (j, k) in enumerate(terms, start=1):
        s = store.get((region, j))
        if s is not None:                                          # every calendar year is present: position = year - first
            at = yrs - k - int(s.index[0])
            ok = (at >= 0) & (at < len(s))
            D[ok, i] = s.to_numpy(float)[at[ok]]
    ok = np.isfinite(D).all(axis=1)
    return pd.DataFrame(D[ok], index=pd.Index(yrs[ok], name="year"),
                        columns=pd.Index(["y", *terms], tupleize_cols=False))


def lasso_path(G: np.ndarray, c: np.ndarray, max_active: int) -> list[tuple[float, np.ndarray]]:
    """The knots (λ, b) of the LASSO path min_b ½ b'Gb - c'b + λ‖b‖₁ with G = X'X/n and c = X'y/n (X standardised,
    y centred), from λ_max = max|c| (b = 0) down to 0 or until `max_active` coefficients are non-zero.

    Between knots b is linear in λ: with active set A and signs s, b_A moves by (G_AA)⁻¹ s per unit fall of λ. A knot
    is where a coefficient enters (its correlation c - Gb reaches ±λ) or leaves (it reaches 0) (Efron, Hastie,
    Johnstone and Tibshirani 2004)."""
    p = len(c)
    b, r = np.zeros(p), np.asarray(c, float).copy()
    lam = float(np.max(np.abs(r))) if p else 0.0
    knots = [(lam, b.copy())]
    if lam <= _EPS:
        return knots
    active = [int(np.argmax(np.abs(r)))]
    signs = {active[0]: np.sign(r[active[0]])}
    for _ in range(8 * p + 8):
        if len(active) > max_active:
            break
        GA = G[np.ix_(active, active)]
        if np.linalg.matrix_rank(GA) < len(active):
            break
        d = np.linalg.solve(GA, np.array([signs[j] for j in active]))
        a = G[:, active] @ d
        step, event, who = lam, "end", -1
        for j in range(p):
            if j in signs:
                continue
            for num, den, s in ((lam - r[j], 1 - a[j], 1.0), (lam + r[j], 1 + a[j], -1.0)):
                if den > _EPS and _EPS < num / den < step - _EPS:
                    step, event, who = num / den, "in", (j, s)
        for i, j in enumerate(active):
            if abs(d[i]) > _EPS and _EPS < -b[j] / d[i] < step - _EPS:
                step, event, who = -b[j] / d[i], "out", j
        b[active] += step * d
        r -= step * a
        lam -= step
        if event == "out":
            b[who] = 0.0
            active.remove(who)
            del signs[who]
        elif event == "in":
            active.append(who[0])
            signs[who[0]] = who[1]
        knots.append((max(lam, 0.0), b.copy()))
        if event == "end" or not active:
            break
    return knots


def aicc(rss: float, n: int, df: int) -> float:
    """n ln(RSS/n) + 2K + 2K(K + 1)/(n - K - 1), K = df + 2 (the intercept and σ²); infinite when n - K - 1 < 1."""
    K = df + 2
    if n - K - 1 < 1:
        return np.inf
    return n * np.log(rss / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1)


def lasso_aicc(y: np.ndarray, X: np.ndarray) -> dict | str:
    """The LASSO fit with the smallest AICc on its path, or the reason there is none.

    Only the knots need checking: between two knots the number of non-zero coefficients is fixed and RSS falls with λ,
    so AICc is smallest at the knot with the lower λ. Coefficients are returned on the index scale; a tie goes to the
    larger penalty."""
    n, p = X.shape
    if n < MIN_ROWS:
        return f"{n} usable years (at least {MIN_ROWS} needed)"
    mx, sx, my = X.mean(axis=0), X.std(axis=0), y.mean()
    yc = y - my
    tss = float(yc @ yc)
    if tss <= _EPS ** 2 or (sx <= _EPS).any():
        return "the index does not vary"
    Z = (X - mx) / sx
    G, c = Z.T @ Z / n, Z.T @ yc / n
    best = None
    for lam, b in lasso_path(G, c, max_active=min(p, n - 4)):
        df = int((b != 0).sum())
        rss = max(float(tss - 2 * n * (c @ b) + n * (b @ G @ b)), 1e-12 * tss)
        crit = aicc(rss, n, df)
        if best is None or crit < best["aicc"] - 1e-9:
            best = {"lam": float(lam), "b": b, "df": df, "aicc": float(crit), "r2": 1 - rss / tss}
    beta = best.pop("b") / sx
    return {**best, "beta": beta, "const": float(my - mx @ beta), "n": n}


def bg_test(e: np.ndarray, X: np.ndarray, years: np.ndarray) -> float:
    """p-value of the Breusch-Godfrey LM test of first-order serial correlation in the residuals: n R² of e on X and
    e_{t-1} (0 for the first year and after a gap), χ²(1). Durbin-Watson is not valid here: the regressors hold lags
    of the dependent variable."""
    lag = np.zeros_like(e)
    lag[1:] = np.where(np.diff(years) == 1, e[:-1], 0.0)
    W = np.column_stack([X, lag])
    tss = float(e @ e)
    if tss <= 0 or np.linalg.matrix_rank(W) < W.shape[1] or len(e) <= W.shape[1]:
        return np.nan
    b = np.linalg.lstsq(W, e, rcond=None)[0]
    u = e - W @ b
    return float(stats.chi2.sf(len(e) * (1 - float(u @ u) / tss), 1))


def il_ols_pooled(frames: list[pd.DataFrame], terms: list, block: list | None = None) -> dict | str:
    """OLS of y on an intercept and `terms` on every panel, pooled: coefficients, F of all slopes and, when `block`
    names some of the terms, F of those alone."""
    fits = []
    for f in frames:
        X = np.column_stack([np.ones(len(f)), f[terms].to_numpy(float)]) if terms else np.ones((len(f), 1))
        o = il_ols(f["y"].to_numpy(float), X, True)
        if isinstance(o, str):
            return o
        o["bg"] = bg_test(o["e"], X, f.index.to_numpy(int))
        fits.append(o)
    M, df = len(fits), float(fits[0]["df"])
    Q = np.stack([o["beta"] for o in fits])
    V = np.stack([o["V"] for o in fits])
    coefs = {}
    for i, t in enumerate(["const", *terms]):
        if M == 1:
            se = float(np.sqrt(V[0, i, i]))
            p = float(2 * stats.t.sf(abs(Q[0, i]) / se, df)) if se > 0 else np.nan
            coefs[t] = {"est": float(Q[0, i]), "se": se, "df": df, "p": p, "lambda": np.nan}
        else:
            q = rubin(Q[:, i], V[:, i, i], df)
            coefs[t] = {k: q[k] for k in ("est", "se", "df", "p", "lambda")}

    def ftest(idx: list[int]) -> tuple[float, float, float, float]:
        if not idx:
            return np.nan, np.nan, np.nan, np.nan
        k, ix = len(idx), np.ix_(range(M), idx, idx)
        if M == 1:
            F, df2 = float(Q[0, idx] @ np.linalg.solve(V[ix][0], Q[0, idx]) / k), df
        else:
            F, df2 = d1_test(Q[:, idx], V[ix], df)
        return F, float(k), df2, float(stats.f.sf(F, k, df2))

    return {"coefs": coefs, "F": ftest(list(range(1, len(terms) + 1))),
            "F_block": ftest([1 + terms.index(t) for t in block or []]),
            "r2": float(np.mean([o["r2"] for o in fits])) if terms else np.nan,
            "adj_r2": float(np.mean([o["adj_r2"] for o in fits])) if terms else np.nan,
            "bg_p": float(np.median([o["bg"] for o in fits])), "df": df}


def il_arrays(store: dict, region: str, target: str, terms: list) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """lag_frame as arrays: the years, y and the lags (a column per term)."""
    f = lag_frame(store, region, target, terms)
    return f.index.to_numpy(int), f["y"].to_numpy(float), f[terms].to_numpy(float) if terms else np.empty((len(f), 0))


def il_forecast(y: np.ndarray, X: np.ndarray, x0: np.ndarray, how: str) -> float:
    """The forecast of one year, with lags x0, from the training years (y, X): LASSO or OLS; the training mean when no
    lag was selected; NaN when the model cannot be fitted."""
    if not X.shape[1]:
        return float(y.mean())
    if how == "lasso":
        f = lasso_aicc(y, X)
        return np.nan if isinstance(f, str) else f["const"] + float(x0 @ f["beta"])
    o = il_ols(y, np.column_stack([np.ones(len(y)), X]), True)
    return np.nan if isinstance(o, str) else float(o["beta"] @ np.r_[1.0, x0])


def select_lags(stores: list[dict], region: str, measure: str, before: int | None = None) -> list[tuple[str, int]]:
    """The lags Section 1 selects for one region and series: those LASSO keeps in at least half of the panels. With
    `before`, from the years before it only. Empty when the series is missing or too short."""
    terms = [(measure, k) for k in LAGS]
    kept = []
    for s in stores if measure in HIV else stores[:1]:      # the STI series are the same in every panel
        yrs, y, X = il_arrays(s, region, measure, terms)
        m = np.ones(len(yrs), bool) if before is None else yrs < before
        fit = lasso_aicc(y[m], X[m])
        if isinstance(fit, str):
            return []
        kept.append(fit["beta"] != 0)
    return [t for t, k in zip(terms, np.mean(kept, axis=0)) if k >= KEEP_SHARE]


def rolling_origin(stores: list[dict], region: str, target: str, stis: tuple[str, ...] | None) -> list[pd.DataFrame]:
    """Rolling-origin evaluation in calendar order, one frame per panel: for each test year t, everything is learned
    from the years before t (standardisation, penalty, lags, coefficients), then t is forecast from its own lags.

    Section 1 (`stis` None): LASSO on the target's three lags. Section 2: the lags are first selected again for HIV and
    for each STI on the years before t, then LASSO and the regression benchmark (OLS) are fitted on the HIV years
    before t. The first test year is the one after MIN_ROWS usable years. A year any method cannot forecast is left
    out for all of them, so every method is scored on the same years."""
    own = [(target, k) for k in LAGS]
    cols = ["year", "y", "naive", "lasso", *(["ols"] if stis else [])]
    rows = [[] for _ in stores]
    for t in il_arrays(stores[0], region, target, own)[0][MIN_ROWS:]:
        t = int(t)
        terms = own if stis is None else [x for j in (target, *stis) for x in select_lags(stores, region, j, t)]
        for m, s in enumerate(stores):
            yrs, y, X = il_arrays(s, region, target, terms)
            now, past = np.flatnonzero(yrs == t), yrs < t
            if not len(now):
                continue
            i = now[0]
            row = {"year": t, "y": float(y[i]), "naive": float(s[(region, target)].get(t - 1, np.nan)),
                   "lasso": il_forecast(y[past], X[past], X[i], "lasso")}
            if stis:
                row["ols"] = il_forecast(y[past], X[past], X[i], "ols")
            rows[m].append(row)
    out = [pd.DataFrame(r, columns=cols) for r in rows]
    ok = set.intersection(*[set(d.dropna()["year"]) for d in out])
    return [d[d["year"].isin(ok)].reset_index(drop=True) for d in out]


def il_fit(stores: list[dict], region: str, target: str, terms: list[tuple[str, int]],
               stis: tuple[str, ...] | None = None) -> dict | str:
    """LASSO on `terms`, the OLS fit and the rolling-origin comparison, for one region and target. Section 1 (`stis`
    None) refits OLS on the lags LASSO selected; Section 2 fits it on every term (the regression benchmark), and
    `stis` are the STIs whose lags are selected again at every origin."""
    section = 1 if stis is None else 2
    frames = [lag_frame(s, region, target, terms) for s in stores]
    if not len(frames[0]):
        return "no index series" if (region, target) not in stores[0] else "no year with every lag observed"
    if len({tuple(f.index) for f in frames}) > 1:
        return "the sample differs across imputations"
    fits = [lasso_aicc(f["y"].to_numpy(float), f[terms].to_numpy(float)) for f in frames]
    bad = [f for f in fits if isinstance(f, str)]
    if bad:
        return bad[0]
    B = np.stack([f["beta"] for f in fits])
    kept = (B != 0).mean(axis=0)
    selected = [t for t, k in zip(terms, kept) if k >= KEEP_SHARE]
    sti = [t for t in terms if t[0] != target]
    o = il_ols_pooled(frames, selected if section == 1 else list(terms), sti if section == 2 else None)
    notes = []
    if isinstance(o, str):
        notes.append(f"no OLS fit ({o})")
        o = None
    rolls = rolling_origin(stores, region, target, stis)
    n_fc = len(rolls[0])
    yrs = frames[0].index.to_numpy(int)
    rmse = lambda c: float(np.mean([np.sqrt(np.mean((q[c] - q["y"]) ** 2)) for q in rolls]))          # noqa: E731
    enough = n_fc >= MIN_FORECASTS
    nv = rmse("naive") if enough else np.nan
    skill = lambda v: 1 - v / nv if np.isfinite(nv) and nv > 0 else np.nan                           # noqa: E731
    la = rmse("lasso") if enough else np.nan
    fit = {"n": len(yrs), "first_year": int(yrs.min()), "last_year": int(yrs.max()),
           "penalty": float(np.mean([f["lam"] for f in fits])), "r2_lasso": float(np.mean([f["r2"] for f in fits])),
           "r2": o["r2"] if o else np.nan, "adj_r2": o["adj_r2"] if o else np.nan, "bg_p": o["bg_p"] if o else np.nan,
           "n_forecasts": n_fc, "fc_first": int(rolls[0]["year"].min()) if enough else np.nan,
           "fc_last": int(rolls[0]["year"].max()) if enough else np.nan,
           "rmse_naive": nv, "rmse_lasso": la, "skill_lasso": skill(la)}
    if section == 2:
        ov = rmse("ols") if enough else np.nan
        F, Fb = (o["F"], o["F_block"]) if o else ((np.nan,) * 4, (np.nan,) * 4)
        fit.update(rmse_ols=ov, skill_ols=skill(ov), F=F[0], df1=F[1], df2=F[2], p_F=F[3],
                   F_sti=Fb[0], df1_sti=Fb[1], df2_sti=Fb[2], p_F_sti=Fb[3])
    if not enough:
        notes.append(f"{n_fc} test year{'' if n_fc == 1 else 's'}, too few to compare")
    coefs = []
    for i, (t, k) in enumerate(zip(terms, kept)):
        c = (o["coefs"].get(t) if o else None) or {"est": np.nan, "se": np.nan, "df": np.nan, "p": np.nan,
                                                   "lambda": np.nan}
        coefs.append({"term": t[0], "lag": int(t[1]), "lasso": float(B[:, i].mean()), "kept": float(k),
                      "selected": bool(k >= KEEP_SHARE), **c})
    fc = pd.concat(rolls).groupby("year", as_index=False).mean()
    return {"fit": fit, "coefs": coefs, "forecasts": fc, "notes": notes}


def longest_run(s: pd.Series) -> pd.Series:
    """The longest stretch of consecutive observed years (the later one in a tie): ACF and PACF need no gaps."""
    best, cur = [], []
    for y, v in s.items():
        cur = [*cur, y] if np.isfinite(v) else []
        if len(cur) >= len(best) and cur:
            best = cur
    return s.loc[best]


def il_acf(x: np.ndarray, nlag: int) -> np.ndarray:
    """r_k = Σ_{t>k}(x_t - x̄)(x_{t-k} - x̄) / Σ(x_t - x̄)², k = 1..nlag."""
    d = np.asarray(x, float) - np.mean(x)
    return np.array([float(d[k:] @ d[:-k]) for k in range(1, nlag + 1)]) / float(d @ d)


def il_pacf(r: np.ndarray) -> np.ndarray:
    """Partial autocorrelations from r_1..r_K by the Durbin-Levinson recursion."""
    out, phi = [], np.array([])
    for k in range(1, len(r) + 1):
        prev = r[:k - 1]
        a = (r[k - 1] - phi @ prev[::-1]) / (1 - phi @ prev) if k > 1 else r[0]
        phi = np.r_[phi - a * phi[::-1], a]
        out.append(float(a))
    return np.array(out)


def correlograms(store: dict, regions, measures) -> pd.DataFrame:
    """One row per region, measure and lag: ACF, PACF, the series length used and the ±1.96/√n band."""
    rows = []
    for j in measures:
        for r in regions:
            s = store.get((r, j))
            x = longest_run(s) if s is not None else pd.Series(dtype=float)
            K = min(ACF_LAGS, len(x) // 2)
            if len(x) < MIN_ROWS or float(x.std(ddof=0)) <= _EPS:
                continue
            a = il_acf(x.to_numpy(float), K)
            for k, (u, v) in enumerate(zip(a, il_pacf(a)), start=1):
                rows.append({"measure": j, "region": r, "lag": k, "acf": float(u), "pacf": float(v), "n": len(x),
                             "first_year": int(x.index.min()), "last_year": int(x.index.max()),
                             "band": float(1.96 / np.sqrt(len(x)))})
    return pd.DataFrame(rows, columns=["measure", "region", "lag", "acf", "pacf", "n", "first_year", "last_year",
                                       "band"])


def il_collect(items: list[tuple[str, str, dict | str]]) -> dict:
    fits, coefs, fcs, missing, notes = [], [], [], [], []
    for j, r, out in items:
        key = {"measure": j, "region": r}
        if isinstance(out, str):
            missing.append({**key, "reason": out})
            continue
        fits.append({**key, **out["fit"]})
        coefs += [{**key, **c} for c in out["coefs"]]
        fcs.append(out["forecasts"].assign(**key))
        notes += [{**key, "note": n} for n in out["notes"]]
    return {"fits": pd.DataFrame(fits), "coefs": pd.DataFrame(coefs),
            "forecasts": pd.concat(fcs, ignore_index=True) if fcs else pd.DataFrame(),
            "missing": pd.DataFrame(missing, columns=["measure", "region", "reason"]),
            "notes": pd.DataFrame(notes, columns=["measure", "region", "note"])}


def il_selected(s1: dict, region: str, measure: str) -> list[tuple[str, int]]:
    """The lags of one region and series that Section 1 selected, as (measure, lag)."""
    C = s1["coefs"]
    if not len(C):
        return []
    q = C[(C["region"] == region) & (C["measure"] == measure) & C["selected"].astype(bool)]
    return [(measure, int(k)) for k in sorted(q["lag"])]


def index_lasso(ri, hiv_m):
    """Both sections for the regions and series in CONFIG: {"section1": ..., "section2": ... or None}."""
    C = CONFIG["index_lasso"]
    base = il_store(ri)
    stores = [base]
    if hiv_m is not None and len(hiv_m):
        stores = [{**base, **il_store(g)} for _, g in hiv_m.groupby("m", sort=True)]
    measures = [m for s in C["series"] for m in (HIV if s == "hiv" else [s])]
    s1 = il_collect([(j, r, il_fit(stores, r, j, [(j, k) for k in LAGS]) if r in REGIONS else "no county assigned")
                     for j in measures for r in C["regions"]])
    s1["acf"] = correlograms(base, [r for r in C["regions"] if r in REGIONS], measures)
    if not C["section2"]:
        return {"section1": s1, "section2": None}
    stis, items = tuple(s for s in SERIES[1:] if s in C["series"]), []
    for h in HIV:
        for r in C["regions"]:
            own = il_selected(s1, r, h)
            sti = [t for s in stis for t in il_selected(s1, r, s)]
            items.append((h, r, "no county assigned" if r not in REGIONS else "Section 1 selected no STI lag" if not sti
                          else il_fit(stores, r, h, own + sti, stis)))
    return {"section1": s1, "section2": il_collect(items)}


def index_lasso_figures(A):
    """ACF (left) and PACF (right) of each series, a row per region, with the +-1.96/sqrt(n) band."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for j, d in A.groupby("measure", sort=False):
        regions = [r for r in REGIONS if r in set(d["region"])]
        fig, axes = plt.subplots(len(regions), 2, figsize=(6.4, 1.6 * len(regions) + 0.4), squeeze=False, sharey=True)
        for i, r in enumerate(regions):
            g = d[d["region"] == r]
            for ax, col in zip(axes[i], ("acf", "pacf")):
                ax.axhspan(-g["band"].iat[0], g["band"].iat[0], color=COLORS[r], alpha=0.13, lw=0)
                ax.axhline(0, color="#888888", lw=0.6)
                ax.vlines(g["lag"], 0, g[col], color=COLORS[r], lw=2.2)
                ax.set_ylim(-1.08, 1.08)
                ax.set_title(f"{region_label(r)}: {col.upper()}", fontsize=7, loc="left")
        fig.suptitle(f"{LABEL[j]} index", fontsize=9, x=0.02, ha="left")
        fig.tight_layout()
        fig.savefig(OUT_DIR / f"fig_index_lasso_acf_{j}.png", dpi=200)
        plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------------
# 4d. Pooled OLS by region: county-years pooled, one STI at a time (the app's stif/pooled_ols.py; Methods M10; D-53)
# ---------------------------------------------------------------------------------------------------------------------
#   w_HIV(i,t) = a(R) + b(R,j) w_j(i,t) + e     i in region R, t in CONFIG["pooled_ols"]["years"], j one STI
# The main regression's county-years (get_panel) in the window; a(R) the region's intercept; no year effects; WLS with
# the fixed populations when weighted; CR2 by county, Satterthwaite df, for both coefficients; Rubin under imputation.
POOLED_STIS = ["gonorrhea", "chlamydia", "syphilis"]


def cr2_design(X, y, w, clusters, level=0.95):
    """WLS of y on X with CR2 (Satterthwaite df) for every coefficient; NaN with fewer than MIN_CLUSTERS clusters."""
    X, w = np.asarray(X, float), np.asarray(w, float)
    sw = np.sqrt(w)
    Xs, ys = X * sw[:, None], np.asarray(y, float) * sw
    n, K = Xs.shape
    M = np.linalg.pinv(Xs.T @ Xs)
    beta = M @ Xs.T @ ys
    e = ys - Xs @ beta
    ssr = float(e @ e)
    se_ols = np.sqrt(np.diag(ssr / max(n - K, 1) * M))
    out = {"beta": beta, "se_ols": se_ols, "df_ols": float(max(n - K, 1)), "ssr": ssr,
           "se": np.full(K, np.nan), "df": np.full(K, np.nan), "p": np.full(K, np.nan),
           "ci_l": np.full(K, np.nan), "ci_u": np.full(K, np.nan)}
    cl = pd.factorize(pd.Series(clusters).to_numpy())[0]
    G = int(cl.max()) + 1 if len(cl) else 0
    if G < MIN_CLUSTERS:
        return out
    PG, RG = [], []
    for g in range(G):
        idx = np.nonzero(cl == g)[0]
        Xg = Xs[idx]
        Pg = inv_sqrt_psd(np.eye(len(idx)) - Xg @ M @ Xg.T) @ (Xg @ M)
        PG.append((idx, Pg))
        RG.append(Xg.T @ Pg)
    for k in range(K):
        V = sum(float(Pg[:, k] @ e[idx]) ** 2 for idx, Pg in PG)
        R = np.column_stack([r[:, k] for r in RG])
        Q = -R.T @ M @ R
        Q[np.diag_indices(G)] += np.array([Pg[:, k] @ Pg[:, k] for _, Pg in PG])
        df = float(np.trace(Q) ** 2 / np.sum(Q * Q)) if np.sum(Q * Q) > 0 else np.nan
        se = np.sqrt(V)
        out["se"][k], out["df"][k] = se, df
        if se > 0 and np.isfinite(df):
            crit = stats.t.ppf(0.5 + level / 2, df)
            out["p"][k] = 2 * stats.t.sf(abs(beta[k] / se), df)
            out["ci_l"][k], out["ci_u"][k] = beta[k] - crit * se, beta[k] + crit * se
    return out


def pooled_wides(wide, county_hiv):
    """The county-year table per completed panel: HIV columns from each imputation, STI columns as they are."""
    if county_hiv is None or not len(county_hiv):
        return [wide]
    keep = wide.drop(columns=[h for h in HIV if h in wide])
    return [keep.merge(g.pivot_table(index=["fips", "year"], columns="disease", values="w").reset_index(),
                       on=["fips", "year"], how="left") for _, g in county_hiv.groupby("m", sort=True)]


def pooled_fit_one(d):
    if len(d) < 3:
        return f"{len(d)} county-years in the window (fewer than three)"
    x, y, w = d["x"].to_numpy(float), d["y"].to_numpy(float), d["w"].to_numpy(float)
    if np.ptp(x) == 0:
        return "the STI index does not vary in the window"
    f = cr2_design(np.column_stack([np.ones(len(d)), x]), y, w, d["geography"].to_numpy())
    sst = float(np.sum(w * (y - np.average(y, weights=w)) ** 2))
    n = len(d)
    r2 = 1 - f["ssr"] / sst if sst > 0 else np.nan
    return {**f, "n": n, "counties": int(d["geography"].nunique()), "r2": r2,
            "adj_r2": 1 - (1 - r2) * (n - 1) / (n - 2) if n > 2 else np.nan,
            "first_year": int(d["year"].min()), "last_year": int(d["year"].max())}


def pooled_ols(wide, county_hiv, P, main_sample):
    """Every region x HIV measure x STI pooled regression: fits, coefficients (const = a(R), slope = b), misses and the
    county-years behind each estimate (points; the imputation-averaged HIV index under multiple imputation)."""
    a, b = (int(y) for y in CONFIG["pooled_ols"]["years"])
    last = int(str(main_sample)[-4:])
    tables = pooled_wides(wide, county_hiv)
    fits, coefs, missing, points = [], [], [], []
    for hiv, sti, r in itertools.product(HIV, POOLED_STIS, REGIONS):
        key = {"hiv": hiv, "sti": sti, "region": r}
        fs, reason = [], ""
        for wd in tables:
            d = get_panel(wd, r, hiv, sti, last, P)
            f = pooled_fit_one(d[(d["year"] >= a) & (d["year"] <= b)].reset_index(drop=True))
            if isinstance(f, str):
                reason = f
                break
            fs.append(f)
        if reason or len({(f["n"], f["counties"]) for f in fs}) > 1:
            missing.append({**key, "reason": reason or "the sample differs across imputations"})
            continue
        M, f0 = len(fs), fs[0]
        Q = np.stack([f["beta"] for f in fs])
        U = np.stack([f["se"] ** 2 for f in fs])
        lam = []
        for k, t in enumerate(["const", "slope"]):
            if M == 1:
                row = {"est": float(Q[0, k]), "se": float(f0["se"][k]), "df": float(f0["df"][k]),
                       "p": float(f0["p"][k]), "ci_l": float(f0["ci_l"][k]), "ci_u": float(f0["ci_u"][k]),
                       "lambda": np.nan}
            else:
                rr = rubin(Q[:, k], U[:, k], float(f0["df"][k]))
                row = {"est": rr["est"], "se": rr["se"], "df": rr["df"], "p": rr["p"], "ci_l": rr["ci_l"],
                       "ci_u": rr["ci_u"], "lambda": rr["lambda"]}
            if np.isfinite(row["lambda"]):
                lam.append(row["lambda"])
            coefs.append({**key, "term": t, **row, "se_ols": float(np.mean([f["se_ols"][k] for f in fs])),
                          "df_ols": float(f0["df_ols"])})
        d = get_panel(wide, r, hiv, sti, last, P)
        d = d[(d["year"] >= a) & (d["year"] <= b)]
        points.append(pd.DataFrame({**key, "fips": d["geography"], "county": d["county"], "year": d["year"].astype(int),
                                    "x": d["x"], "y": d["y"], "w": d["w"]}))
        fits.append({**key, "n": int(f0["n"]), "counties": int(f0["counties"]), "first_year": f0["first_year"],
                     "last_year": f0["last_year"], "r2": float(np.mean([f["r2"] for f in fs])),
                     "adj_r2": float(np.mean([f["adj_r2"] for f in fs])),
                     "cluster_robust": bool(np.isfinite(f0["se"]).all()),
                     "max_lambda": float(max(lam)) if lam else np.nan, "imputations": M if M > 1 else 0})
    pts = pd.concat(points, ignore_index=True) if points else pd.DataFrame(
        columns=["hiv", "sti", "region", "fips", "county", "year", "x", "y", "w"])
    return (pd.DataFrame(fits), pd.DataFrame(coefs), pd.DataFrame(missing, columns=["hiv", "sti", "region", "reason"]),
            pts)


def pooled_ols_figures(points, coefs):
    """One figure per HIV measure: rows gonorrhea, chlamydia, P&S syphilis, a column per region with an estimate,
    county-years on the index scale and the pooled fit a + b x (the app's pooled OLS scatter, D-54)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for hiv in HIV:
        P = points[points["hiv"] == hiv]
        regions = [r for r in REGIONS if r in set(P["region"])]
        if not regions:
            continue
        fig, axes = plt.subplots(3, len(regions), figsize=(2.5 * len(regions) + 1, 6.6), squeeze=False)
        for k, sti in enumerate(POOLED_STIS):
            for c, r in enumerate(regions):
                ax = axes[k, c]
                d = P[(P["sti"] == sti) & (P["region"] == r)]
                if k == 0:
                    ax.set_title(region_label(r), fontsize=8)
                if c == 0:
                    ax.set_ylabel(LABEL[sti], fontsize=7)
                if d.empty:
                    continue
                ax.scatter(d["x"], d["y"], s=6, alpha=0.5, color=COLORS[r], lw=0)
                cs = coefs[(coefs["hiv"] == hiv) & (coefs["sti"] == sti) & (coefs["region"] == r)].set_index("term")
                xs = np.array([d["x"].min(), d["x"].max()])
                ax.plot(xs, cs.at["const", "est"] + cs.at["slope", "est"] * xs, color="#0b0b0b", lw=0.8)
                ax.text(0.03, 0.95, f"b {cs.at['slope', 'est']:.2f}, n {len(d)}", transform=ax.transAxes,
                        fontsize=6, va="top")
        warn = (CONFIG.get("region_suggestion") or {}).get("hiv_short")
        fig.suptitle(f"{LABEL[hiv]}: pooled OLS by region, county-years {CONFIG['pooled_ols']['years'][0]}-"
                     f"{CONFIG['pooled_ols']['years'][1]}" + (f"\n{warn}" if warn else ""), fontsize=9, x=0.02, ha="left")
        fig.tight_layout()
        fig.savefig(OUT_DIR / f"fig_pooled_ols_{hiv}.png", dpi=200)
        plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------------
# 5. Tables 1-3 as printed in the report
# ---------------------------------------------------------------------------------------------------------------------
def table1(ri):
    t = ri[ri["year"] == CONFIG["base_year"]].copy()
    t["cell"] = [f"{b:.1f} ({o} of {n})" if o < n else f"{b:.1f}" for b, o, n in zip(t["base"], t["n_obs"],
                                                                                    t["n_counties"])]
    out = t.pivot(index="region", columns="disease", values="cell").reindex(columns=MEASURES)
    out.columns = [LABEL[c] for c in out.columns]
    out.index = [region_label(r) + f" ({len(CONFIG['assignment'][r])})" for r in out.index]
    return out.reset_index(names="Region")


def table2(res, main_sample):
    m = res[res["sample"] == main_sample].copy()
    if m.empty:
        return pd.DataFrame()

    def cell(r):
        if pd.isna(r.slope):
            return "no estimate"
        if pd.isna(r.ci_l):
            return f"{r.slope:.2f} (no CI)"
        lo = "-inf" if np.isinf(r.ci_l) else f"{r.ci_l:.2f}"
        hi = "inf" if np.isinf(r.ci_u) else f"{r.ci_u:.2f}"
        return f"{r.slope:.2f} [{lo}, {hi}]"

    m["cell"] = m.apply(cell, axis=1)
    m["r2"] = m["r2_partial"].map(lambda v: f"{v:.2f}")
    rows = []
    for hiv in HIV:
        for r in REGIONS:
            s = m[(m["hiv"] == hiv) & (m["region"] == r)]
            if s.empty:
                continue
            row = {"HIV measure": LABEL[hiv], "Region (counties)": f"{region_label(r)} ({s['counties'].max()})"}
            for sti in STIS:
                q = s[s["sti"] == sti]
                row[LABEL[sti]] = q["cell"].iat[0] if len(q) else ""
                row[R2_LABEL[sti]] = q["r2"].iat[0] if len(q) else ""
            n = s["n"]
            row["County-years"] = str(n.min()) if n.min() == n.max() else f"{n.min()}-{n.max()}"
            rows.append(row)
    return pd.DataFrame(rows)


def table3(ri):
    years = [CONFIG["base_year"], 2023] + ([2024] if CONFIG["forecast_2024"] else [])
    t = ri[ri["year"].isin(years)]
    out = t.pivot_table(index=["year", "region"], columns="disease", values="w_state_bar").reindex(columns=MEASURES)
    out.columns = [LABEL[c] for c in out.columns]
    out = out.reset_index()
    out["Region"] = out["region"].map(region_label)
    return out.drop(columns="region").rename(columns={"year": "Year"})[["Year", "Region",
                                                                       *[LABEL[c] for c in MEASURES]]]


# ---------------------------------------------------------------------------------------------------------------------
# 6. Figures
# ---------------------------------------------------------------------------------------------------------------------
COLORS = {"R1": "#44aa99", "R2": "#eda100", "R3": "#2a78d6", "R4": "#aa3377"}


def figures(ri, res, main_sample, perf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Reported years are dots joined by a solid line. Years with no index, or an index of 0 (log 0 = -inf), are gaps;
    # a dashed segment in the region's colour bridges each one, from the last dot before it to the first after it.
    years = np.arange(2008, int(ri["year"].max()) + 1)
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.5))
    for ax, m in zip(axes.ravel(), MEASURES):
        none = []
        for r in REGIONS:
            g = ri[(ri["region"] == r) & (ri["disease"] == m)].set_index("year")["w_bar"].reindex(years)
            v = g.to_numpy(dtype=float)
            ok = np.isfinite(v) & (v > 0)
            if not ok.any():
                if r in REGION_OF.values():
                    none.append(region_label(r))
                continue
            ax.plot(years, np.where(ok, v, np.nan), marker="o", ms=2.5, lw=1.5, color=COLORS[r],
                    label=region_label(r))
            idx = np.flatnonzero(ok)
            for a, b in zip(idx[:-1], idx[1:]):
                if b - a > 1:
                    ax.plot(years[[a, b]], v[[a, b]], color=COLORS[r], lw=1.0, ls="--")
        if none:
            ax.text(0.02, 0.03, "No index: " + ", ".join(none), transform=ax.transAxes, fontsize=7, color="#77756f")
        ax.axhline(1, color="#999", lw=0.8)
        ax.axvspan(2019.6, 2020.4, color="#e1e0d9", alpha=0.6)
        ax.set_yscale("log")
        ax.set_title(LABEL[m], fontsize=10)
    axes.ravel()[-1].axis("off")
    axes.ravel()[0].legend(fontsize=7)
    fig.suptitle(f"{CONFIG['state_name']}: regional index (base {CONFIG['base_year']} = 1)")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_trends.png", dpi=160)
    plt.close(fig)

    m = res[res["sample"] == main_sample]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6.5), sharey="row")
    for i, hiv in enumerate(HIV):
        for j, sti in enumerate(STIS):
            ax = axes[i, j]
            s = m[(m["hiv"] == hiv) & (m["sti"] == sti)].set_index("region").reindex(REGIONS)
            ypos = np.arange(len(REGIONS))[::-1]
            for k, r in enumerate(REGIONS):
                if pd.isna(s.at[r, "slope"]):                  # no estimate: an empty grey circle at 0
                    ax.plot(0, ypos[k], "o", mfc="none", mec="#9a9890")
                    continue
                lo, hi = s.at[r, "ci_l"], s.at[r, "ci_u"]
                lo, hi = (lo if np.isfinite(lo) else s.at[r, "slope"] - 10), (hi if np.isfinite(hi) else
                                                                                s.at[r, "slope"] + 10)
                ax.plot([lo, hi], [ypos[k]] * 2, color=COLORS[r], lw=1.5)
                ax.plot(s.at[r, "slope"], ypos[k], "o", color=COLORS[r])
            ax.axvline(0, color="#999", lw=0.8)
            ax.set_yticks(ypos, [region_label(r) for r in REGIONS], fontsize=8)
            ax.set_title(f"{LABEL[hiv]} on {LABEL[sti]}", fontsize=9)
    warn = (CONFIG.get("region_suggestion") or {}).get("hiv_short")
    fig.suptitle(f"Slopes with 95% intervals ({main_sample})" + (f"\n{warn}" if warn else ""),
                 fontsize=10 if warn else None)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig_coefficients.png", dpi=160)
    plt.close(fig)

    if len(perf):
        # Read top down: R1 to R4; within a region, HIV diagnoses then prevalence, on chlamydia, gonorrhea, syphilis.
        # The bar joining a design's two skills is in its region's colour; hollow = unweighted, filled = weighted.
        used = [r for r in REGIONS if r in set(REGION_OF.values())]
        p = pd.DataFrame([(r, h, s) for r in used for h in HIV for s in STIS], columns=["region", "hiv", "sti"])
        p = p.merge(perf.pivot_table(index=["region", "hiv", "sti"], columns="weighting", values="skill")
                    .reset_index(), on=["region", "hiv", "sti"], how="left")
        for col in ("unweighted", "population-weighted"):
            if col not in p:
                p[col] = np.nan
        fig, ax = plt.subplots(figsize=(7, 0.22 * len(p) + 1.2))
        y = np.arange(len(p))[::-1]
        u, w = p["unweighted"].to_numpy(float), p["population-weighted"].to_numpy(float)
        cols = np.array([COLORS[r] for r in p["region"]])
        for yy, a, b, c in zip(y, u, w, cols):
            if np.isfinite(a) and np.isfinite(b):
                ax.plot([a, b], [yy, yy], color=c, lw=3, alpha=0.5, zorder=1)
        ok = np.isfinite(u)
        ax.scatter(u[ok], y[ok], s=22, facecolor="white", edgecolor=cols[ok], lw=1.2, zorder=3, label="unweighted")
        ok = np.isfinite(w)
        ax.scatter(w[ok], y[ok], s=22, color=cols[ok], zorder=4, label="population-weighted")
        none = ~np.isfinite(u) & ~np.isfinite(w)
        if none.any():
            ax.scatter(np.zeros(none.sum()), y[none], s=26, facecolor="none", edgecolor="#9a9890", label="no estimate")
        ax.axvline(0, color="#999", lw=0.8)
        ax.set_yticks(y, [f"{region_label(r)}  {LABEL[h]} ~ {LABEL[s]}" for r, h, s in
                          zip(p["region"], p["hiv"], p["sti"])], fontsize=7)
        ax.set_xlabel("Skill vs persistence (1 - RMSE / RMSE naive)")
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(OUT_DIR / "fig_index_performance.png", dpi=160)
        plt.close(fig)

    # Region map, drawn straight from the GeoJSON polygons (no GIS package needed)
    gj = json.loads((DATA_DIR / "geo" / "counties.geojson").read_text())
    from matplotlib.collections import PolyCollection
    polys, cols = [], []
    for f in gj["features"]:
        r = REGION_OF.get(f["id"])
        if r is None:
            continue
        g = f["geometry"]
        parts = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for part in parts:
            polys.append(np.array(part[0]))
            cols.append(COLORS[r])
    if polys:
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors="white", linewidths=0.3))
        allxy = np.vstack(polys)
        ax.set_xlim(allxy[:, 0].min(), allxy[:, 0].max())
        ax.set_ylim(allxy[:, 1].min(), allxy[:, 1].max())
        ax.set_aspect(1 / np.cos(np.radians(allxy[:, 1].mean())))
        ax.set_axis_off()
        for r in REGIONS:
            ax.plot([], [], "s", color=COLORS[r], label=f"{region_label(r)} ({len(CONFIG['assignment'][r])})")
        ax.legend(fontsize=7, loc="lower left")
        ax.set_title(f"{CONFIG['state_name']}: regions")
        fig.savefig(OUT_DIR / "fig_regions_map.png", dpi=160)
        plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------------
# 7. Run everything and write the outputs
# ---------------------------------------------------------------------------------------------------------------------
def main():
    check_inputs()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if CONFIG.get("region_suggestion"):
        write_region_suggestion()
    rates, pop = load_rates()
    rates_no_fc = rates.copy()
    if CONFIG["forecast_2024"] and CONFIG.get("sti_forecast") == "ml":
        rates = pd.concat([rates, read_sti_forecasts(rates)], ignore_index=True)
    elif CONFIG["forecast_2024"]:
        rates = pd.concat([rates, forecast_sti_2024(rates)], ignore_index=True)
    rates = rates.sort_values(["disease", "fips", "year"]).reset_index(drop=True)
    P_all = pop_weights(pop, CONFIG["pop_source"], CONFIG["pop_year"])
    P = P_all if CONFIG["weighted"] else None

    draws = None
    if CONFIG["mode"] == "impute" and (HERE / "imputations.csv").exists():
        draws = pd.read_csv(HERE / "imputations.csv", dtype={"fips": str})
        ci, ri, wide, res_cr2, samples, rob, cross, hiv_m, county_hiv, res_twfe = mi_analysis(rates, P, draws)
        res_wcb = res_cr2.iloc[0:0]
        main_sample = next(iter(samples))
        method = "CR2"
        print(f"Multiple imputation: {len(draws)} suppressed HIV county-years, {n_imputations(draws)} imputations; "
              "slopes and CR2 pooled by Rubin's rules.")
    else:
        hiv_m, county_hiv = None, None
        ci = county_index(rates, P)
        ri = region_index(ci, P)
        wide = index_wide(ci)
        res_cr2, res_wcb, samples = regressions(wide, P)
        main_sample = next(iter(samples))
        rob, cross = robustness(wide, P, samples[main_sample]), cross_section(wide, P)
        method = CONFIG["inference"]
    if method == "placebo":
        pl = run_placebo(wide, P)
        pl.to_csv(OUT_DIR / "placebo.csv", index=False)
        mad_cr2 = (pl["rej_cr2"] - 0.05).abs().mean()
        mad_wcb = (pl["rej_wcb"] - 0.05).abs().mean()
        method = "CR2" if mad_cr2 <= mad_wcb else "WCB"
        print(f"Placebo test: mean |rejection - 5%| CR2 {mad_cr2:.3f}, WCB {mad_wcb:.3f} -> {method}")
    res = res_cr2 if method == "CR2" else res_wcb
    if draws is None:
        res_twfe = twfe_regressions(wide, P, samples, method)       # county and year fixed effects (D-60)

    ci.drop(columns=["pw"]).to_csv(OUT_DIR / "county_index.csv", index=False)
    ri.to_csv(OUT_DIR / "region_index.csv", index=False)
    rates[rates["is_estimate"]].to_csv(OUT_DIR / "sti_2024_forecast.csv", index=False)
    res_cr2.to_csv(OUT_DIR / "results_cr2.csv", index=False)
    res_wcb.to_csv(OUT_DIR / "results_wcb.csv", index=False)
    table1(ri).to_csv(OUT_DIR / "table1_base_rates.csv", index=False)
    table2(res, main_sample).to_csv(OUT_DIR / "table2_regressions.csv", index=False)
    res_twfe.to_csv(OUT_DIR / "results_twfe.csv", index=False)
    table2(res_twfe, main_sample).to_csv(OUT_DIR / "table2_twfe.csv", index=False)
    table3(ri).to_csv(OUT_DIR / "table3_statewide_index.csv", index=False)
    rob.to_csv(OUT_DIR / "robustness.csv", index=False)
    cross.to_csv(OUT_DIR / "cross_section.csv", index=False)
    sti_backtest(rates_no_fc).to_csv(OUT_DIR / "tableA1_sti_backtest.csv", index=False)
    perf = index_performance_mi(rates, P_all, draws) if draws is not None else index_performance(rates, P_all)
    perf.to_csv(OUT_DIR / "index_performance.csv", index=False)
    figures(ri, res, main_sample, perf)
    if CONFIG.get("index_lasso"):
        il = index_lasso(ri, hiv_m)
        for sec in ("section1", "section2"):
            for k, d in (il[sec] or {}).items():               # fits, coefs, forecasts, missing, notes, acf
                d.to_csv(OUT_DIR / f"index_lasso_{sec}_{k}.csv", index=False)
        index_lasso_figures(il["section1"]["acf"])
        print(f"Index LASSO: {len(il['section1']['fits'])} lag checks, "
              f"{len(il['section2']['fits']) if il['section2'] else 0} Section 2 models.")
    if CONFIG.get("pooled_ols"):
        fits, coefs, missing, pts = pooled_ols(wide, county_hiv, P, main_sample)
        fits.to_csv(OUT_DIR / "pooled_ols_fits.csv", index=False)
        coefs.to_csv(OUT_DIR / "pooled_ols_coefs.csv", index=False)
        missing.to_csv(OUT_DIR / "pooled_ols_missing.csv", index=False)
        pts.to_csv(OUT_DIR / "pooled_ols_points.csv", index=False)
        pooled_ols_figures(pts, coefs)
        print(f"Pooled OLS by region: {len(fits)} models, county-years {CONFIG['pooled_ols']['years'][0]}-"
              f"{CONFIG['pooled_ols']['years'][1]}.")
    if (CONFIG.get("region_suggestion") or {}).get("hiv_warning"):         # drawn on HIV: the two-way table first
        print("\nTwo-way fixed effects (county and year):")
        print(table2(res_twfe, main_sample).to_string(index=False))
        print("\nYear effects only. " + CONFIG["region_suggestion"]["hiv_warning"])
        print(table2(res, main_sample).to_string(index=False))
    (OUT_DIR / "config_used.json").write_text(json.dumps(CONFIG, indent=2))
    print(f"Inference shown in Table 2: {method}. Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()
