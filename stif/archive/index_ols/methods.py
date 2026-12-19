"""Methods M9 as it stood when Index OLS was retired (D-85): the full mathematics."""
from __future__ import annotations

from ... import methods as _live

INDEX_OLS_SECTIONS = ("data", "suppression", "index", "index_ols", "assumptions")


def sections() -> dict[str, dict]:
    S = _live.sections()
    S["index_ols"] = {"title": "M9. Index OLS: regional time-series regressions", "blocks": [
        ("p", "The Index OLS tab (and the report section of that name) regresses a region's HIV index on regional STI "
              "indexes with one observation per year: the regional index $\\bar w_{jRt}$ of M5 (the region's "
              "unweighted or population-weighted mean of its county indexes), over a chosen window of years "
              "$t=a,\\ldots,b$ (default every HIV year, 2008-2024; 2024 STI values are forecasts). The models are computed on demand, after the index run. "
              "Primary model, one per region R and HIV measure, with G, C and S the gonorrhea, chlamydia and P&S "
              "syphilis indexes:"),
        ("eq", r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
               r"\beta_{S}\,\bar{w}^{S}_{R,t}+\varepsilon_{R,t}$"),
        ("p", "$\\beta_{0,R}$ is the region's fixed effect: each region has its own regression, so it is that "
              "regression's intercept. An option, off by default, adds the region's HIV prevalence index a year "
              "earlier to the HIV diagnoses model (D the diagnoses index, P the prevalence index), read from the full "
              "series, so only a window starting in 2008 (the first HIV year) loses its first year; the prevalence "
              "model is unchanged:"),
        ("eq", r"$\bar{w}^{D}_{R,t}=\beta_{0,R}+\beta_{G}\,\bar{w}^{G}_{R,t}+\beta_{C}\,\bar{w}^{C}_{R,t}+"
               r"\beta_{S}\,\bar{w}^{S}_{R,t}+\delta\,\bar{w}^{P}_{R,t-1}+\varepsilon_{R,t}$"),
        ("p", "The lag runs one way only. In counts the stock of people living with diagnosed HIV obeys "
              "$P_{t}=P_{t-1}+D_{t}-X_{t}$, with $X_{t}$ deaths and net out-migration, so "
              "$P_{t}=P_{t_0}+\\sum_{s=t_0+1}^{t}(D_{s}-X_{s})$. Prevalence in *t* contains every diagnosis "
              "through *t*, $D_{t-1}$ included, so its association with $D_{t-1}$ is built in by the accounting "
              "rather than found in the data, and that regression is not offered. $P_{t-1}$ contains no diagnosis of year *t*, so "
              "$\\delta$ is the association of year-*t* diagnoses with the stock already diagnosed, given that "
              "year's STI indexes. The identity is exact for counts only: the indexes divide rates by base-year "
              "means (M5) and average over the counties published each year, so for them it holds approximately."),
        ("p", "Ad hoc cross-region tests take one STI *j* at a time and put every assigned "
              "region's index of it on the right-hand side, one regression per dependent region *k* (an intercept by "
              "default; without one, R² is uncentred and F tests every coefficient):"),
        ("eq", r"$\bar{w}^{HIV}_{k,t}=\beta_{0}+\sum_{R}\beta_{R}\,\bar{w}^{j}_{R,t}+\varepsilon_{k,t},\qquad "
               r"j\in\{G,C,S\}$"),
        ("p", "Supplemental equations add the region's HIV index a year earlier (its AR(1) behaviour), alone or "
              "with one cross interaction: the lagged HIV index times one STI index *j*. Both factors are centred at "
              "their sample means (as M3 centres interactions), so $\\rho$ is the persistence at the mean STI index "
              "and $\\beta_j$ the STI effect at the mean lagged HIV index; the fitted values, $\\gamma$ and F do not "
              "depend on the centring. The lag comes from the full series, so only a window starting in 2008 (the "
              "first HIV year) loses its first year:"),
        ("eq", r"$\bar{w}^{HIV}_{R,t}=\beta_{0,R}+\sum_{j}\beta_{j}\,\bar{w}^{j}_{R,t}+\rho\,\bar{w}^{HIV}_{R,t-1}+"
               r"\gamma\,(\bar{w}^{HIV}_{R,t-1}-\bar{h})(\bar{w}^{j}_{R,t}-\bar{z}_{j})+\varepsilon_{R,t}$"),
        ("p", "Estimation and inference are classical. A year with any missing index is dropped; a regressor with "
              "no index in the window (an undefined base, M5) is left out with a note. With *n* years, *p* "
              "coefficients and *S* the *k* slopes (every coefficient without an intercept):"),
        ("eq", r"$\hat{\beta}=(X'X)^{-1}X'y,\quad \hat{V}=s^{2}(X'X)^{-1},\quad s^{2}=\frac{e'e}{n-p},\quad "
               r"F=\frac{\hat{\beta}_{S}'\hat{V}_{SS}^{-1}\hat{\beta}_{S}}{k}\sim F_{k,\,n-p}$"),
        ("eq", r"$DW=\frac{\sum_{t}(e_{t}-e_{t-1})^{2}}{\sum_{t}e_{t}^{2}},\qquad "
               r"\mathrm{VIF}_{j}=\left[\mathrm{corr}(Z)^{-1}\right]_{jj}$"),
        ("p", "Coefficients carry stars at p < 0.10, 0.05 and 0.01. Under multiple imputation (M2) each model is "
              "fitted to the regional HIV index of every completed panel (the STI indexes are not imputed, but "
              "the lagged HIV index of the supplemental models and the lagged prevalence index of the diagnoses "
              "option are); coefficients are pooled by Rubin's rules with "
              "the Barnard-Rubin df of M2 ($\\nu_{com}=n-p$), and the F-test by the D1 statistic of Li, "
              "Raghunathan and Rubin (1991):"),
        ("eq", r"$D_{1}=\frac{\bar{Q}'\bar{U}^{-1}\bar{Q}}{k\,(1+r)},\quad r=\frac{(1+1/M)\,\mathrm{tr}"
               r"(B\bar{U}^{-1})}{k},\quad \nu=\min\left(\nu_{LRR},\ n-p\right)$"),
        ("p", "$\\nu_{LRR}$ is $4+(t-4)[1+(1-2/t)/r]^{2}$ with $t=k(M-1)>4$ (else $t(1+1/k)(1+1/r)^{2}/2$). "
              "The cap at the complete-data df keeps a model with nothing imputed (*r* = 0) on its classical "
              "$F_{k,\\,n-p}$ exactly. R², Durbin-Watson and VIF are averaged over imputations; the figures plot "
              "the mean observed index against $\\bar{X}\\bar{\\beta}$."),
        ("p", "**Reading the results.** These are associations between regional series over a handful of years. "
              "Over 2008-2024 (17 years) the primary model has 13 residual df (11 for diagnoses with the "
              "prevalence lag, which also starts in 2009), the ad hoc tests 12 with four regions, the supplemental "
              "models 10-11; a short window leaves few (8 years: 4, 3 and 1-2); the "
              "regional STI indexes trend together, so "
              "large VIFs make individual coefficients imprecise even when F is large; a Durbin-Watson far from 2 "
              "means serially correlated residuals, under which classical standard errors are too small. 2024 STI "
              "values are forecasts (M5)."),
    ]}
    return S
