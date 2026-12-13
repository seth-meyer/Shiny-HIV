"""D-76 diagnostic: why the multiple imputation draws differ between macOS (Apple Accelerate) and Linux (OpenBLAS).

    uv run python scripts/diag_imputation.py                 # print the report (about the length of one CA refresh)
    uv run python scripts/diag_imputation.py --trace t.csv   # also write every iteration of every frame to t.csv

Run the identical script on both machines and compare the output line by line. It prints

1. the platform: OS, machine, Python, numpy and scipy, and the BLAS/LAPACK they were built against and load at run time;
2. an eigen sign test on one fixed matrix: X = default_rng(0) N(0, 1) 20 x 8, A = X'X + I. The eigenvalues of A (10 dp),
   the sign of each eigenvector's largest-|entry| component, and the draw imputation._mvn(0, A, default_rng(1)) to
   12 dp; for comparison, the same draw with sign-normalised eigenvectors and with the symmetric square root
   A^(1/2) = Q diag(sqrt lambda) Q', which does not depend on the eigenvectors' signs (or on the basis chosen within a
   repeated eigenvalue);
3. an instrumented run of the California preset's imputation with exactly the inputs of sti_index.compute_mi (base
   year 2010, unweighted, AtlasPlus 13+ population 2010, CR2, Mono County in R4; seed sti_index.MI_SEED). Per frame
   (region x HIV measure) and iteration (burn 200 + 50 x thin 4 = 400): rows of draw_truncated_nb whose log-weights or
   probabilities are not finite, with max mu and alpha*; eigenvectors from eigh whose largest-|entry| component is
   negative; an 8-character hash of the drawn counts. Per frame it prints n_suppressed, the non-finite rows and the
   iterations they occurred in, the negative-sign eigenvector count, the draw hashes at iterations 0, 1, 2, 5, 10, 50,
   100, 199, 200 and 399, a signature of every 10-iteration block (two hex characters a block, to find the first block
   where two machines part), and a hash of the final M x n draws.

Nothing in stif/ is edited. imputation.draw_truncated_nb and imputation._mvn are wrapped (monkeypatched) to record,
and imputation.log_alpha_density and imputation.impute_frame are wrapped read-only to note the dispersion grid and
which frame is running; every wrapper calls the original with the same arguments and returns its result, so the random
stream and every draw are those of the app. The non-finite check recomputes the log-weights with
imputation.truncated_nb_logweights under np.errstate(all="ignore").

Since D-76 (the sampler this diagnostic led to) the two machines should print the same lines from section 2's
"imputation._mvn draw" on: the same draw hashes at every checkpoint, the same final hashes, and no non-finite rows.
The eigenvector signs in sections 2 and 3 may still differ; the draws no longer depend on them.

# R: sessionInfo(); La_library(); extSoftVersion()["BLAS"]   # the platform and its BLAS/LAPACK
#    e <- eigen(A, symmetric = TRUE); sign(e$vectors[cbind(max.col(t(abs(e$vectors))), 1:8)])
#    trace("draw_truncated_nb", exit = quote(log_call(mu, alpha, returnValue())), where = asNamespace("stif"))
"""
from __future__ import annotations

import argparse
import hashlib
import platform
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from stif import imputation, pipeline, sti_index  # noqa: E402

CHECK_ITERS = (0, 1, 2, 5, 10, 50, 100, 199, 200, 399)


def h8(a) -> str:
    """8-character SHA-256 of an integer array (little-endian int64, so the same on any machine).
    # R: substr(digest::digest(as.integer(a), algo = "sha256"), 1, 8)"""
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a), dtype="<i8").tobytes()).hexdigest()[:8]


def neg_signs(vecs: np.ndarray) -> np.ndarray:
    """True for each eigenvector (column) whose largest-|entry| component is negative.
    # R: e$vectors[cbind(max.col(t(abs(e$vectors)), "first"), seq_len(ncol(e$vectors)))] < 0"""
    idx = np.abs(vecs).argmax(axis=0)
    return vecs[idx, np.arange(vecs.shape[1])] < 0


# =====================================================================================================================
# 1. Platform
# =====================================================================================================================
def section_platform() -> None:
    print("== 1. Platform")
    print(f"OS {platform.platform()} | machine {platform.machine()} | Python {sys.version.split()[0]}")
    print(f"numpy {np.__version__} | scipy {scipy.__version__}")
    for name, mod in (("numpy", np), ("scipy", scipy)):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                bd = mod.show_config(mode="dicts").get("Build Dependencies", {})
            for lib in ("blas", "lapack"):
                d = bd.get(lib, {})
                print(f"  {name} built with {lib}: {d.get('name')} {d.get('version')}"
                      f" (openblas configuration: {d.get('openblas configuration')})")
        except Exception as e:                               # an older numpy/scipy without mode="dicts"
            print(f"  {name} show_config: {e!r}")
    try:
        from threadpoolctl import threadpool_info
        for t in threadpool_info():
            print(f"  loaded at run time: {t.get('internal_api')} {t.get('version')} ({t.get('user_api')}), "
                  f"{t.get('num_threads')} threads, {Path(t.get('filepath', '')).name}")
    except ImportError:
        print("  threadpoolctl not installed: run-time libraries not listed")


# =====================================================================================================================
# 2. Eigen sign test
# =====================================================================================================================
def section_eigen() -> None:
    print("\n== 2. Eigen sign test: A = X'X + I, X = default_rng(0).standard_normal((20, 8))")
    X = np.random.default_rng(0).standard_normal((20, 8))
    A = X.T @ X + np.eye(8)
    vals, vecs = np.linalg.eigh(A)
    print("eigenvalues:          " + " ".join(f"{v:.10f}" for v in vals))
    print("sign of largest |v|:  " + " ".join("-" if n else "+" for n in neg_signs(vecs)))
    d = imputation._mvn(np.zeros(8), A, np.random.default_rng(1))
    print("imputation._mvn draw: " + " ".join(f"{v:.12f}" for v in d))
    # for comparison only (not the app's code): two library-independent factors of the same N(0, A)
    z = np.random.default_rng(1).standard_normal(8)
    s = np.where(neg_signs(vecs), -1.0, 1.0)
    print("(sign-normalised):    " + " ".join(f"{v:.12f}" for v in (vecs * s * np.sqrt(vals)) @ z))
    print("(symmetric sqrt):     " + " ".join(f"{v:.12f}" for v in (vecs * np.sqrt(vals)) @ vecs.T @ z))


# =====================================================================================================================
# 3. Instrumented imputation run
# =====================================================================================================================
FRAMES: dict[str, dict] = {}
CUR: dict = {}


def _new_frame(label: str, n_sup: int) -> dict:
    return {"label": label, "n_sup": n_sup, "it": 0, "hash": [], "neg": [], "nonfinite": [], "astar": [],
            "maxmu": [], "nf_rows": [], "fits": [], "warn": {}, "eig0": None, "maxeig": 0.0, "mingap": np.inf,
            "bnorm": []}


def install_wrappers() -> None:
    orig_draw, orig_mvn = imputation.draw_truncated_nb, imputation._mvn
    orig_grid, orig_frame = imputation.log_alpha_density, imputation.impute_frame

    def impute_frame(d, *args, **kwargs):
        label = str(kwargs.get("label", "frame")).replace("imputation model ", "")
        st = FRAMES[label] = _new_frame(label, int((d["obs_status"] == "suppressed").sum()))
        CUR["f"] = st
        out, diag = orig_frame(d, *args, **kwargs)
        st["final"] = h8(out)
        st["shape"] = out.shape
        st["alpha_median"] = diag.get("alpha")
        return out, diag

    def log_alpha_density(*args, **kwargs):
        g, lg, B = orig_grid(*args, **kwargs)
        st = CUR["f"]
        st["fits"].append((st["it"], float(g[np.argmax(lg)]), float(g[0]), float(g[-1])))  # (it, mode, fine range)
        return g, lg, B

    def _mvn(b, V, rng):
        st = CUR["f"]
        S = (V + V.T) / 2
        vals, vecs = np.linalg.eigh(S)
        st["neg"].append(int(neg_signs(vecs).sum()))
        big = vals[vals > 1e-12 * max(vals.max(), 1e-300)]
        if len(big) > 1:
            st["mingap"] = min(st["mingap"], float(np.min(np.diff(big) / big[1:])))
        st["maxeig"] = max(st["maxeig"], float(vals.max()))
        out = orig_mvn(b, V, rng)
        st["bnorm"].append(float(np.linalg.norm(out)))
        if st["it"] == 0:
            st["eig0"] = {"p": len(b), "max": float(vals.max()), "zero": int((vals <= 1e-12 * vals.max()).sum()),
                          "sum_b": float(np.sum(b)), "trace_V": float(np.trace(S)), "sum_bstar": float(np.sum(out)),
                          "norm_bstar": float(np.linalg.norm(out))}
        return out

    def draw_truncated_nb(mu, alpha, rng):
        st = CUR["f"]
        m = np.asarray(mu, float)[:, None]
        with np.errstate(all="ignore"):                    # the log-weights draw_truncated_nb uses
            lp = imputation.truncated_nb_logweights(mu, alpha)
            p = np.exp(lp - lp.max(axis=1, keepdims=True))
            p /= p.sum(axis=1, keepdims=True)
        bad = ~(np.isfinite(lp).all(axis=1) & np.isfinite(p).all(axis=1))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            out = orig_draw(mu, alpha, rng)
        for w in caught:
            key = str(w.message)
            st["warn"][key] = st["warn"].get(key, 0) + 1
        st["hash"].append(h8(out))
        st["nonfinite"].append(int(bad.sum()))
        st["astar"].append(float(alpha))
        st["maxmu"].append(float(m.max()) if len(m) else np.nan)
        if bad.any():
            st["nf_rows"].append({"it": st["it"], "n": int(bad.sum()), "maxmu_bad": float(m[bad].max()),
                                  "minmu_bad": float(m[bad].min()), "maxmu": float(m.max()), "alpha": float(alpha),
                                  "drawn": sorted(set(int(v) for v in out[bad]))})
        st["it"] += 1
        return out

    imputation.draw_truncated_nb, imputation._mvn = draw_truncated_nb, _mvn
    imputation.log_alpha_density, imputation.impute_frame = log_alpha_density, impute_frame


def section_imputation(trace: Path | None) -> None:
    print("\n== 3. Instrumented imputation: California preset (base 2010, unweighted, AtlasPlus 13+ 2010, CR2)")
    cfg = pipeline.default_index_config("CA", base_year=2010, weighted=False, pop_source="atlas_13plus",
                                        pop_year=2010, inference="CR2")
    assert cfg.mode == "impute" and dict(cfg.assignment)["06051"] == "R4", "not the manual's configuration"
    # sti_index.compute_mi's inputs, line for line
    rates0 = sti_index.index_rates(cfg, "exclude")
    weights, _ = sti_index.pop_weights(cfg.state, cfg.pop_source, cfg.pop_year_used,
                                       tuple(f for f, _ in cfg.assignment))
    P = weights if cfg.weighted else None
    ci0 = sti_index.county_index(cfg, rates0, P)
    M = int(cfg.mi_imputations)
    w = ci0["w"].to_numpy(float)
    print(f"inputs: {len(ci0)} county-index rows; cases hash {h8(ci0['cases'].fillna(-1).to_numpy())}; "
          f"w rounded to 9 dp hash {h8(np.round(np.nan_to_num(w, nan=-1.0) * 1e9))}; sum w {np.nansum(w):.10f}; "
          f"M {M}, burn {imputation.MI_BURN}, thin {imputation.MI_THIN}, seed {sti_index.MI_SEED}")
    install_wrappers()
    t0 = time.time()
    draws, diag = imputation.impute_state(cfg, ci0, M, np.random.default_rng(sti_index.MI_SEED))
    print(f"(imputation ran in {time.time() - t0:.0f} s)")

    first_nf, first_neg = [], []
    for _, row in diag.iterrows():
        label = f"{row['region']}, {imputation.LABEL[row['hiv']]}"
        st = FRAMES.get(label)
        print(f"\n-- {label}: n_suppressed {int(row['n_suppressed'])}")
        if st is None:
            print("   nothing suppressed: not imputed")
            continue
        e = st["eig0"]
        print(f"   it 0 inputs to _mvn: p {e['p']}, sum b {e['sum_b']:.10e}, trace V {e['trace_V']:.10e}; "
              f"V max eigenvalue {e['max']:.4e}, zero eigenvalues {e['zero']}")
        print(f"   it 0 draw b*: sum {e['sum_bstar']:.10e}, norm {e['norm_bstar']:.10e}")
        print(f"   over all iterations: V max eigenvalue {st['maxeig']:.4e}; smallest relative gap between adjacent "
              f"non-zero eigenvalues {st['mingap']:.3e}; |b*| max {max(st['bnorm']):.4e}")
        fits = st["fits"]
        print(f"   dispersion grids (it: mode of log alpha, fine range): "
              + "; ".join(f"{i}: {a:.4f}, {lo:.2f} to {hi:.2f}" for i, a, lo, hi in fits[:4])
              + (f"; ... {len(fits)} grids; mode range {min(f[1] for f in fits):.4f} to "
                 f"{max(f[1] for f in fits):.4f}" if len(fits) > 4 else ""))
        a = np.array(st["astar"])
        print(f"   alpha* per iteration: min {a.min():.4g}, median {np.median(a):.4g}, max {a.max():.4g}; "
              f"max mu over iterations {np.nanmax(st['maxmu']):.4g}")
        nf = st["nf_rows"]
        its = [d["it"] for d in nf]
        print(f"   non-finite rows: total {sum(st['nonfinite'])} in {len(its)} iterations"
              + (f" {its[:20]}{' ...' if len(its) > 20 else ''}" if its else ""))
        for d in nf[:8]:
            print(f"     it {d['it']}: {d['n']} rows, mu of those rows {d['minmu_bad']:.4g} to {d['maxmu_bad']:.4g} "
                  f"(max mu in the frame {d['maxmu']:.4g}), alpha* {d['alpha']:.4g} (r = 1/alpha* "
                  f"{1 / d['alpha'] if d['alpha'] else np.inf:.4g}); drawn {d['drawn']}")
        if nf:
            first_nf.append((nf[0]["it"], label))
        print(f"   warnings caught in draw_truncated_nb: "
              + ("; ".join(f"{k!r} x{v}" for k, v in st["warn"].items()) or "none"))
        neg = st["neg"]
        fneg = next((i for i, v in enumerate(neg) if v > 0), None)
        if fneg is not None:
            first_neg.append((fneg, label))
        print(f"   negative-sign eigenvectors: total {sum(neg)} over {len(neg)} iterations "
              f"({sum(1 for v in neg if v)} iterations with any; first at it {fneg})")
        print("   at it:      " + " ".join(f"{i:>8}" for i in CHECK_ITERS))
        print("   draw hash:  " + " ".join(f"{st['hash'][i]:>8}" if i < len(st['hash']) else f"{'-':>8}"
                                         for i in CHECK_ITERS))
        print("   neg eigvec: " + " ".join(f"{neg[i]:>8}" if i < len(neg) else f"{'-':>8}" for i in CHECK_ITERS))
        blocks = ["".join(st["hash"][b:b + 10]) for b in range(0, len(st["hash"]), 10)]
        sig = [hashlib.sha256(x.encode()).hexdigest()[:2] for x in blocks]
        print("   10-it blocks: " + " ".join("".join(sig[i:i + 10]) for i in range(0, len(sig), 10)))
        print(f"   final draws {st['shape'][0]} x {st['shape'][1]}: hash {st['final']}; median alpha* "
              f"{st['alpha_median']:.6g}")

    order = draws[["fips", "year"]].astype(str).agg("|".join, axis=1).str.cat(draws["disease"].astype(str))
    print(f"\nall draws ({draws.shape[0]} county-years x {M}): hash {h8(draws[[f'm{m}' for m in range(M)]].to_numpy())}"
          f"; row-order hash {hashlib.sha256('/'.join(order).encode()).hexdigest()[:8]}")
    print("first non-finite iteration by frame: " + (", ".join(f"{l} it {i}" for i, l in sorted(first_nf)) or "none"))
    print("first negative-sign eigenvector by frame: "
          + (", ".join(f"{l} it {i}" for i, l in sorted(first_neg)) or "none"))

    if trace is not None:
        import pandas as pd
        rows = [{"frame": st["label"], "it": i, "hash": st["hash"][i], "neg": st["neg"][i],
                 "nonfinite": st["nonfinite"][i], "alpha_star": st["astar"][i], "max_mu": st["maxmu"][i],
                 "bstar_norm": st["bnorm"][i]} for st in FRAMES.values() for i in range(len(st["hash"]))]
        pd.DataFrame(rows).to_csv(trace, index=False, float_format="%.10e")
        print(f"trace: {len(rows)} rows written to {trace}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--trace", type=Path, default=None, help="write every iteration of every frame to this CSV")
    args = ap.parse_args()
    section_platform()
    section_eigen()
    section_imputation(args.trace)


if __name__ == "__main__":
    main()
