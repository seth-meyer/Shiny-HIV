"""Small-sample OLS, the D1 test and the table exports shared by Index LASSO, Pooled OLS and the archived Index OLS.

Moved here unchanged from stif/index_ols.py when Index OLS was retired (D-85).

# R: lm() and summary(); mice::D1(); knitr::kable() and tinytable::save_tt()
"""
from __future__ import annotations

import io
import re

import numpy as np

from .tables import NumTable

STI_ORDER = ("gonorrhea", "chlamydia", "syphilis")          # the request's order: G, C, S
STI_SHORT = {"gonorrhea": "G", "chlamydia": "C", "syphilis": "S"}
# The note uses the asterisk operator (U+2217): the report Builder reads paired ASCII asterisks as bold. Table cells keep
# ASCII stars (a star after a digit is never markup), which the CSV, the R helpers and the exports share.
STARS_NOTE = "∗ p < 0.10, ∗∗ p < 0.05, ∗∗∗ p < 0.01; standard errors in parentheses."


def ols(y: np.ndarray, X: np.ndarray, intercept: bool) -> dict | str:
    """OLS with classical inference, or the reason there is no estimate.

    β = (X'X)⁻¹X'y, V = s²(X'X)⁻¹ with s² = e'e/(n - p); R² centred with an intercept, uncentred without; F of the
    slopes (all coefficients without an intercept) = Wald / k on (k, n - p) df; DW = Σ(e_t - e_{t-1})²/Σe_t²;
    VIF = diag(corr(Z)⁻¹) over the non-constant regressors Z.
    # R: fit <- lm(y ~ X - 1); summary(fit); car::vif(fit)"""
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
    nothing imputed, r = 0 and D1 is the classical F on (k, ν_com) df).
    # R: mice::D1(fit_full, fit_null) (its df rule differs: it does not cap at the complete-data df)"""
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


def export_markdown(nt: NumTable, title: str, notes: list[str]) -> str:
    """A pipe table with its title and notes; asterisks are escaped so the stars print as stars."""
    df = nt.display()
    esc = lambda s: str(s).replace("|", r"\|").replace("*", r"\*")          # noqa: E731
    lines = [f"**{title}**", "", "| " + " | ".join(esc(c) for c in df.columns) + " |",
             "|" + "|".join(":---" if i == 0 else "---:" for i in range(df.shape[1])) + "|"]
    lines += ["| " + " | ".join(esc(v) for v in row) + " |" for row in df.itertuples(index=False)]
    lines += [""] + [esc(n) for n in notes]
    return "\n".join(lines) + "\n"


_TEX = [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("_", r"\_"), ("$", r"\$"),
        ("β₀", r"$\beta_0$"), ("β", r"$\beta$"), ("ρ", r"$\rho$"), ("δ", r"$\delta$"), ("α", r"$\alpha$"),
        ("λ", r"$\lambda$"), ("R²", r"$R^2$"), ("²", r"$^2$"), ("×", r"$\times$"), ("−", "-"), ("—", "---"),
        ("≤", r"$\leq$"), ("·", r"$\cdot$"), ("∗", "*")]


def _tex(s: str) -> str:
    s = str(s)
    for a, b in _TEX:
        s = s.replace(a, b)
    s = re.sub(r"(\d)(\*{1,3})", lambda m: m.group(1) + r"$^{" + m.group(2) + "}$", s)
    return re.sub(r"(?<![\w$^{])(\*{1,3})(?= p <)", lambda m: r"$^{" + m.group(1) + "}$", s)


def export_latex(nt: NumTable, title: str, notes: list[str], label: str = "tab:index") -> str:
    """A booktabs table (needs \\usepackage{booktabs}); stars as superscripts, unicode symbols as math."""
    df = nt.display()
    spec = "l" + "r" * (df.shape[1] - 1)
    body = [" & ".join(_tex(v) for v in row) + r" \\" for row in df.itertuples(index=False)]
    return "\n".join([r"\begin{table}[htbp]", r"\centering", r"\footnotesize", rf"\caption{{{_tex(title)}}}",
                      rf"\label{{{label}}}", rf"\begin{{tabular}}{{{spec}}}", r"\toprule",
                      " & ".join(_tex(c) for c in df.columns) + r" \\", r"\midrule", *body, r"\bottomrule",
                      r"\end{tabular}", r"\par\smallskip", r"\begin{minipage}{0.95\linewidth}\scriptsize",
                      *[_tex(n) + r"\par" for n in notes], r"\end{minipage}", r"\end{table}"]) + "\n"


def export_png(nt: NumTable, title: str, notes: list[str]) -> bytes:
    """The printed table as a PNG (matplotlib), for pasting into slides or a document."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import textwrap
    from .config import INK, INK_SOFT
    df = nt.display()
    widths = np.array([max(len(str(c)), *(len(str(v)) for v in df.iloc[:, i])) for i, c in enumerate(df.columns)],
                      float) + 2
    W = max(6.0, min(16.0, widths.sum() * 0.075))
    wrapped = [textwrap.fill(n, int(W * 15)) for n in notes]
    note_lines = sum(w.count("\n") + 1 for w in wrapped)
    H = 0.55 + 0.26 * (len(df) + 1) + 0.15 * note_lines
    fig = plt.figure(figsize=(W, H), dpi=200)
    fig.patch.set_facecolor("white")
    top = 1 - 0.42 / H
    tab_h = 0.26 * (len(df) + 1) / H
    fig.text(0.01, 1 - 0.12 / H, title, ha="left", va="top", fontsize=9, fontweight="bold", color=INK)
    ax = fig.add_axes([0.01, top - tab_h, 0.98, tab_h])
    ax.axis("off")
    t = ax.table(cellText=df.values.tolist(), colLabels=list(df.columns), loc="upper left", cellLoc="right",
                 colLoc="right", colWidths=list(widths / widths.sum()), edges="horizontal")
    t.auto_set_font_size(False)
    t.set_fontsize(7.5)
    t.scale(1, 1.25)
    for (i, j), c in t.get_celld().items():
        c.set_edgecolor("#9a9992")
        c.set_linewidth(0.4 if i else 0.8)
        if j == 0:
            c.set_text_props(ha="left")
            c._loc = "left"
        if i == 0:
            c.set_text_props(fontweight="bold")
    fig.text(0.01, top - tab_h - 0.08 / H, "\n".join(wrapped), ha="left", va="top", fontsize=6.5, color=INK_SOFT)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return buf.getvalue()
