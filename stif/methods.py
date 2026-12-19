"""The mathematical report: models, assumptions, weightings and formulas, written once and used twice.

`sections()` returns the content as data (paragraphs, display equations, bullet lists). The Methods tab renders it as
HTML with the equations as inline SVG; every PDF report renders the sections relevant to it as its mathematical
appendix. Equations are matplotlib mathtext (a TeX subset), rendered locally, so nothing needs LaTeX or a network.

Each block is a tuple: ("p", markdown text) | ("eq", mathtext) | ("ul", [items]) | ("h", subheading).

# R: the equivalent is one methods.Rmd child document knitted into both the Shiny app (withMathJax) and each report.
"""
from __future__ import annotations

import functools
import io

from .config import CENSOR_HI, CENSOR_LO, CV_FOLDS, INTERVAL, LAGS, MIN_TRAIN_YEARS, SIZE_BINS, TIE_TOLERANCE

KEYS = ("data", "suppression", "forecast", "spatial", "index", "regression", "predictive", "assumptions",
        "index_ols", "pooled_ols", "index_lasso")


def sections() -> dict[str, dict]:
    S = {}
    S["data"] = {"title": "M1. Data, notation and denominators", "blocks": [
        ("p", "Source: CDC AtlasPlus county exports (50 states + DC; HIV 2008-2024, chlamydia, gonorrhea and primary "
              "and secondary syphilis 2000-2023). For county *i*, measure *j* and year *t*, *y* is the published rate "
              "per 100,000 and *C* the published count. HIV rates use the population aged 13 and older; STI rates use "
              "the total population."),
        ("eq", r"$y_{ijt}=10^{5}\,C_{ijt}/P^{(j)}_{it},\qquad \hat{P}^{(j)}_{it}=10^{5}\,C_{ijt}/y_{ijt}\quad(C_{ijt}>0,\ y_{ijt}>0)$"),
        ("p", "Denominators are recovered from the rates themselves (AtlasPlus-implied): the median of "
              "$\\hat P$ over the three STIs gives the total population, HIV prevalence (then diagnoses) gives the "
              "13+ population. Missing years are filled within the county by log-linear interpolation, held flat "
              "outside the observed span; a county whose HIV rates are never published gets its total population "
              "times the state's median 13+ share. The implied 2020 totals equal the 2020 Census counts to within "
              "0.1% for the median county, which confirms the source."),
        ("p", "**No demographic detail.** AtlasPlus county data stratified by sex, race and ethnicity, or age group "
              "(the ranked age bands), and above all their interactions, are suppressed in "
              "most counties: the cells are small, and an HIV count of 1-4 is never published. Every measure here "
              "is therefore the all-ages, both-sexes, all-races county total, and the app does not distinguish by "
              "sex, race or age. Stratified analyses are planned for a later version."),
    ]}
    S["suppression"] = {"title": "M2. Observation status, censored counts and multiple imputation", "blocks": [
        ("p", "Every county-year-measure carries one observation status (a unit-level variable):"),
        ("ul", ["**positive**: published count > 0 (for HIV this means at least 5)",
                "**zero**: published count of 0",
                f"**suppressed**: 'Data suppressed'; for HIV the count is interval-censored, "
                f"{CENSOR_LO} ≤ C ≤ {CENSOR_HI}, because published HIV counts are 0 or ≥ 5",
                "**not available**: 'Data not available' (no unit that year, or not released)"]),
        ("eq", r"$C_{ijt}\in[\,\underline{C}_{ijt},\ \overline{C}_{ijt}\,]=\{1,\ldots,4\}\ \mathrm{if\ suppressed};"
               r"\qquad \tilde{y}_{ijt}(k)=10^{5}\,k\,/\,\hat{P}^{(13+)}_{it},\quad k\in\{1,\ 2.5,\ 4\}$"),
        ("h", "Multiple imputation of censored counts (default)"),
        ("p", "A suppressed HIV count is not missing at random if it is treated as missing: it is hidden exactly "
              "when it is 1-4, so dropping it removes the county-years with a few cases and keeps the zeros, and a "
              "small county enters a regression only in its zero years. Treated as interval-censored, it is "
              "coarsened at random (Heitjan and Rubin 1991): the rule depends on the count only through the "
              "interval, so it is ignorable once the model conditions on the interval. By default every suppressed "
              "HIV count of an assigned county is therefore multiply imputed. One negative binomial is fitted per "
              "region and HIV measure to all the region's county-years 2008-2024, with the 13+ population as "
              "offset, county effects (each county's level), year effects and the region's chlamydia, gonorrhea and "
              "P&S syphilis indexes. The year effects and the STI indexes are the variables of the regressions in "
              "M6: the imputation model is built to keep the variables those analyses use, so imputing does not "
              "erase the counts' relation to them. That is not congeniality in Meng's (1994) sense, which needs the imputation and each "
              "analysis to agree on their models and targets: the normalised, weighted, fixed-effects and CR2 "
              "analyses are not derived from this negative binomial, so no analysis is claimed to be congenial with "
              "it (Xie and Meng 2017). The county effects keep each county's own level."),
        ("eq", r"$C_{it}\sim\mathrm{NB2}(\mu_{it},\alpha),\quad \log\mu_{it}=\log P^{(13+)}_{it}+a_i+d_t+"
               r"\sum_{s}g_s\,w^{s}_{itR},\qquad C_{it}\in\{1,\ldots,4\}\ \mathrm{if\ suppressed}$"),
        ("p", "Negative binomial (variance $\\mu+\\alpha\\mu^2$) rather than Poisson, because with these terms the "
              "large counties are overdispersed; for the small means of suppressed cells the two nearly coincide. "
              "Draws are by data augmentation (Tanner and Wong 1987) with flat priors on the coefficients and on "
              "$\\log\\alpha$ over $[-12, 3]$. Given the completed counts, $\\log\\alpha$ is drawn on a grid (Ritter "
              "and Tanner 1992) from its Cox-Reid adjusted profile likelihood: Laplace's approximation, with the expected "
              "information, to the likelihood with the coefficients integrated out, so up to a constant the "
              "approximate posterior of $\\log\\alpha$:"),
        ("eq", r"$p(\log\alpha\mid C)\ \propto\ \exp\{\ell(\hat\beta_\alpha,\alpha)-\frac{1}{2}\log\det"
               r"(Z^{\top}W_\alpha Z)\},\qquad W_\alpha=\mathrm{diag}\{\mu_{it}/(1+\alpha\mu_{it})\}$"),
        ("p", "Then the coefficients from $N(\\hat\\beta_{\\alpha^*},(Z^{\\top}W_{\\alpha^*}Z)^{-1})$, drawn with the "
              "symmetric square root of that covariance, and each suppressed count from the negative binomial "
              "truncated to 1-4; the grid is refreshed every 10 draws, and after a burn-in every fourth draw is "
              "kept, 50 imputations by default. Where a region's counts are close to Poisson the likelihood is flat "
              "towards $\\alpha=0$, and the grid follows it there; a normal approximation at the boundary estimate "
              "would not. The symmetric square root is unique, so the same seed gives the same imputations on any "
              "computer. Counties with only published zeros carry no information for the others and are left out "
              "of the fit. The same holds for any published zero that only a rate of zero can fit (*separation*, "
              "Santos Silva and Tenreyro 2010): if some direction $b$ has $z_i^{\\top}b=0$ on every positive or "
              "suppressed row and $z_k^{\\top}b\\leq 0$ on every zero, the likelihood rises along $b$ towards a "
              "finite supremum that no finite $\\beta$ attains (a separated zero contributes "
              "$-\\alpha^{-1}\\log(1+\\alpha\\mu)$, which rises to 0 as $\\mu\\to 0$), the maximum likelihood "
              "estimate does not exist and the flat-prior posterior is improper. A "
              "linear programme finds such zeros (Correia, Guimarães and Zylkin 2026), and they are left out before "
              "the fit; with year effects they are exactly the years in which every fitted county is a published "
              "zero. Leaving them out changes no estimate the data identify, and an imputed count never depends on "
              "the direction $b$. Year effects are used only when the region has at least as many positive or "
              "suppressed county-years as the model has parameters, otherwise a linear trend; this is a rule "
              "against too little information, not a condition that guarantees the year effects are identified. The coefficients are "
              "fitted by Fisher scoring; a fit that has not converged after 100 iterations restarts by Newton's "
              "method with step-halving (Marschner 2011), since at a large $\\alpha$ the expected information "
              "understates the observed one by up to $(1+\\alpha y)/(1+\\alpha\\mu)$ and Fisher scoring can cycle. "
              "The log-likelihood is concave in $\\beta$, strictly so only when the design has full column rank, "
              "and step-halving never lets it fall; Newton's method converged in every model of the tests in D-82 "
              "(every state's default regions and 59 random assignments that had separated), which is evidence "
              "for those designs, not a proof for every region assignment. The coarse pass of the dispersion grid "
              "stays capped at 25 iterations by design, and the convergence checks count the fine pass and the "
              "final fits, so they do not show that each coarse-pass fit converged; the app and the PDF name any "
              "counted fit that still fails (D-81, D-84). Convergence is a numerical property: it says nothing about "
              "the model's adequacy or the sampler's mixing. Every estimate (indexes, bases, regressions, robustness, cross-sections, the predictive "
              "check) is computed on each completed panel and pooled by Rubin's rules:"),
        ("eq", r"$\bar{Q}=\frac{1}{M}\sum_{m}\hat{Q}_m,\quad T=\bar{U}+(1+1/M)\,B,\quad "
               r"\lambda=\frac{(1+1/M)B}{T},\quad \frac{1}{\nu}=\frac{\lambda^{2}}{M-1}+"
               r"\frac{1}{\nu_{com}(1-\lambda)}$"),
        ("p", "$\\bar U$ is the mean CR2 variance, *B* the variance of the slopes across imputations and "
              "$\\nu_{com}$ the CR2 Satterthwaite df, which are the same in every imputation. These are Barnard and "
              "Rubin's degrees of freedom without their small-sample factor $(\\nu_{com}+1)/(\\nu_{com}+3)$, "
              "which was derived for residual df and would cut Satterthwaite df of 2-10 by 15 to 40 percent (the factor "
              "is 0.60 at 2 and 0.85 at 10) even where nothing is imputed; without it a design with no imputed county-year keeps its published-data "
              "interval exactly. $\\lambda$ is the between-imputation share of the total variance (Barnard and Rubin "
              "1999), not the share of county-years imputed: many imputed county-years give a small $\\lambda$ "
              "when the imputations agree on the slope. Indexes, regional means, R² and robustness slopes are "
              "computed on each completed panel and then averaged over imputations. They are not linear in the "
              "counts: every HIV index is divided by its region's base-year average, which is imputed when a county "
              "is suppressed in the base year, and a mean of ratios is not the ratio of means (denominators 10 and "
              "20 under a numerator of 20 give completed-data indexes 2 and 1, mean 1.5, while the mean denominator "
              "gives 4/3). An OLS slope is linear in its completed, normalised outcome for a fixed design, not in "
              "the counts; so the order, analysis first and pooling second, matters and is the one used. The "
              "imputation acts mainly in small counties, where counts are suppressed; there it removes the bias of "
              "dropping the years with cases and lets the standard errors carry the uncertainty about the hidden "
              "counts instead of ignoring those county-years. The wild bootstrap and the placebo test have no "
              "standard pooling rule and are used in exclude mode."),
        ("h", "Exclude and the bound modes"),
        ("p", "**Exclude** drops suppressed county-years from every estimate (the published-data analysis). "
              "**Include** replaces each suppressed HIV rate by the bound value "
              "$\\tilde y(k)$ at the lower bound (k = 1), midpoint (2.5) or upper bound (4) and flags it. These are "
              "scenarios, not bounds: they bracket a rate or a mean of rates, which rise with every suppressed "
              "value, but not a slope or an index, which can move either way (audit A03). The Forecasts tab uses published values under multiple imputation. Published "
              "values never change. STI "
              "'suppression' in these exports is whole-jurisdiction non-reporting (Maryland 2021, Connecticut 2022, "
              "Kalawao HI), not small counts, so STI suppressed cells have no bound and stay missing in every mode. "
              "Forecast back-tests and the predictive check always score against published values only."),
    ]}
    S["forecast"] = {"title": "M3. Forecasting models", "blocks": [
        ("h", "Target and features"),
        ("eq", r"$z_{it}=\log(1+y_{it}),\qquad \hat{z}_{iT}=x_{iT}^{\prime}\hat{\beta}^{(T)}$"),
        ("p", f"The row for forecast year *T* uses only information dated *T*-1 or earlier: the target's own lags "
              f"$z_{{i,T-k}}$, k = 1..{LAGS}; each selected covariate infection $z^{{(c)}}_{{i,T-k}}$; interactions; "
              "and space-time (neighbour) lags. Interactions are products of centred, imputed regressors (centred at "
              "their training means *m*), so each main effect is the effect at the other variable's mean:"),
        ("eq", r"$x^{(a\times b)}_{it}=(x^{(a)}_{it}-m_a)(x^{(b)}_{it}-m_b)$"),
        ("p", "Available interactions: own *t*-1 × each covariate *t*-1 (for an HIV target: HIV × chlamydia, "
              "HIV × gonorrhea, HIV × syphilis), each pair of covariates at *t*-1 (STI × STI), and own *t*-1 × the "
              "neighbours' own *t*-1."),
        ("eq", r"$(Wz)_{i,t-k}=\frac{\sum_{j} w_{ij}\,\mathbf{1}[z_{j,t-k}\ \mathrm{obs}]\,z_{j,t-k}}"
               r"{\sum_{j} w_{ij}\,\mathbf{1}[z_{j,t-k}\ \mathrm{obs}]}$"),
        ("p", "The neighbour lag is row-standardised over the neighbours observed that year, so a suppressed "
              "neighbour drops out rather than counting as zero; a county with no observed neighbour gets a missing "
              "value (imputed, with an indicator). Only lagged neighbour values enter, so every regressor is known "
              "at forecast time; a contemporaneous $\\rho\\,(Wz)_t$ term (spatial autoregression) would be "
              "simultaneous with the target and is not used. The model is a penalised space-time (STARX/SLX) "
              "regression."),
        ("h", "Estimators"),
        ("eq", r"$\mathrm{Ridge}:\ \min_{\beta}\ \|z-X\beta\|_2^2+\alpha\|\beta\|_2^2$"),
        ("eq", r"$\mathrm{LASSO}:\ \min_{\beta}\ \frac{1}{2n}\|z-X\beta\|_2^2+\alpha\|\beta\|_1$"),
        ("eq", r"$\mathrm{Elastic\ net}:\ \min_{\beta}\ \frac{1}{2n}\|z-X\beta\|_2^2+\alpha\left(\rho\|\beta\|_1+"
               r"\frac{1-\rho}{2}\|\beta\|_2^2\right)$"),
        ("p", f"Regressors are median-imputed (a missing-value indicator is added for each regressor with missing "
              f"training values), then standardised. Each model is pooled across the training-pool counties and "
              f"refit for every forecast year *T* on target years before *T* (rolling origin); the first forecast "
              f"needs {LAGS} lag years and {MIN_TRAIN_YEARS} training years. The penalty α (and the elastic-net mix ρ ∈ "
              f"{{0.2, 0.5, 0.8}}) is chosen by {CV_FOLDS}-fold cross-validation over the years before *T*, with whole years "
              "held out (the folds are not in time order). For Ridge "
              "the whole α path comes from one SVD per fold, $X_c=UDV^{\\prime}$:"),
        ("eq", r"$\hat{\beta}(\alpha)=V\,\mathrm{diag}\left(\frac{d_k}{d_k^{2}+\alpha}\right)U^{\prime}(z-\bar{z})$"),
        ("h", "Intervals, benchmark and model choice"),
        ("eq", r"$\left[\ \exp(\hat{z}_{iT}+q^{(b)}_{0.025})-1,\ \exp(\hat{z}_{iT}+q^{(b)}_{0.975})-1\ \right]$"),
        ("p", f"The {INTERVAL:.0%} interval adds quantiles *q* of out-of-fold residuals taken within {SIZE_BINS} "
              "county-population bins *b* (small counties are noisier), floored at zero. The naive benchmark repeats "
              "the latest observed year. Back-test metrics on published actuals: RMSE of $\\hat z - z$, MAE per "
              "100,000 and interval coverage; skill = 1 - RMSE / RMSE(naive). The preferred model has the lowest "
              f"county RMSE (the pool's when the county has under 3 back-test years); RMSEs within "
              f"{TIE_TOLERANCE:.0%} tie, and ties go to the model with fewer non-zero coefficients. The same back-test "
              "chooses the model and reports its metrics, so the preferred model's RMSE, skill and coverage are "
              "selected, not held out; and because the folds are not in time order, the out-of-fold residuals are "
              "errors at held-out years between training years, typically somewhat smaller than one-year-ahead "
              "errors. The point forecast is $\\exp(\\hat z)-1$ with no retransformation correction, so it "
              "estimates a median-type value of *y*, not its mean."),
        ("eq", r"$\hat{y}^{\mathrm{basket}}_{T}=\sum_{i\in B}\pi_{i}\,\hat{y}_{iT},\qquad "
               r"\pi_{i}=P_{iT}\,/\sum_{l\in B}P_{lT}$"),
        ("p", "A basket of counties is summarised by the population-weighted mean of its county forecasts; its band "
              "adds the county bands with the same weights (exact only if all county errors move together, so it is "
              "conservative). Training pools: all counties of the state; the state plus its out-of-state neighbours "
              "(buffer ring); or the hand-picked basket."),
    ]}
    S["spatial"] = {"title": "M4. Spatial weights and spatial autocorrelation", "blocks": [
        ("p", "Weights: **contiguity** uses the Census county adjacency file (shared boundary; the legacy Connecticut "
              "counties use polygon contiguity), $w_{ij}=1$; **k nearest** uses great-circle distance between county "
              "centroids, $w_{ij}=1$ for the *k* nearest; **inverse distance** uses $w_{ij}=1/d_{ij}$ for "
              "$d_{ij}\\leq$ the band. Neighbours may lie in other states (cross-state option)."),
        ("eq", r"$I=\frac{n}{S_0}\,\frac{\sum_i\sum_j w_{ij}(z_i-\bar{z})(z_j-\bar{z})}{\sum_i (z_i-\bar{z})^{2}},"
               r"\qquad S_0=\sum_i\sum_j w_{ij},\qquad E[I]=-\frac{1}{n-1}$"),
        ("p", "Global Moran's I is reported for log rates by year and for out-of-sample forecast errors by forecast "
              "year (residual autocorrelation that neighbour lags should remove). Inference: a permutation pseudo "
              "p-value (499 draws, folded two-sided) and the normal-approximation z-score."),
        ("eq", r"$I_i=\frac{z_i-\bar{z}}{m_2}\sum_j w_{ij}(z_j-\bar{z}),\qquad m_2=\frac{1}{n}\sum_i(z_i-\bar{z})^{2}$"),
        ("p", "Local Moran's I gives the cluster map: HH (high county, high neighbours), LL, HL and LH, shown where "
              "the conditional-permutation pseudo p-value is below 0.05."),
    ]}
    S["index"] = {"title": "M5. The STI and HIV indexes", "blocks": [
        ("p", "Regions $R_1..R_4$ are drawn by hand or suggested by the app (M12), from any subset of the state's counties; "
              "unassigned counties are left out. $O_{jtR}$ is the set of counties in *R* with an observed rate for measure *j* in year *t*; *b* "
              "is the base year (default 2019, the EHE announcement year and pre-COVID)."),
        ("eq", r"$\bar{y}_{jR,b}=\frac{1}{|O_{jbR}|}\sum_{i\in O_{jbR}}y_{ijb},\qquad "
               r"w_{ijtR}=\frac{y_{ijt}}{\bar{y}_{jR,b}},\qquad \bar{w}_{jtR}=\frac{1}{|O_{jtR}|}\sum_{i\in O_{jtR}}w_{ijtR}$"),
        ("p", "If $\\bar{y}_{jR,b}=0$ (every county with a published base-year rate had 0) the index is undefined and "
              "left missing for that region and measure, never infinite (D-30)."),
        ("p", "Statewide-base index (comparable across regions): the base is the mean over all of the state's counties."),
        ("eq", r"$s_{ijt}=\frac{y_{ijt}}{\bar{y}_{j,b}},\qquad \bar{s}_{jtR}=\frac{1}{|O_{jtR}|}\sum_{i\in O_{jtR}}s_{ijt}$"),
        ("h", "Population weighting (toggle)"),
        ("eq", r"$\bar{y}^{(P)}_{jR,b}=\frac{\sum_{i\in O_{jbR}}P_{i,p}\,y_{ijb}}{\sum_{i\in O_{jbR}}P_{i,p}},\qquad"
               r"\bar{w}^{(P)}_{jtR}=\frac{\sum_{i\in O_{jtR}}P_{i,p}\,w^{(P)}_{ijtR}}{\sum_{i\in O_{jtR}}P_{i,p}}$"),
        ("p", "Weights are fixed county populations $P_{i,p}$ from one population base year *p* (default: the index "
              "base year) and one source of the population parquet (AtlasPlus-implied, 2020 Census or ACS 5-year), "
              "a Laspeyres-type fixed base, so the index moves with rates and not with population shifts. The weighted "
              "base is approximately the region's pooled rate (cases over population); the unweighted base is the "
              "average county. The same weights become analytic weights in the regressions (WLS) and in the "
              "predictive check. A year missing from the chosen source uses its nearest year; a county missing from "
              "it uses its AtlasPlus-implied total (both recorded in the report)."),
        ("h", "2024 STI values"),
        ("eq", r"$y_{ij,2024}=\max\left(0,\ \hat{a}_j+\hat{b}_j\,y_{ij,2023}\right),\qquad "
               r"\hat{y}\pm t_{n-2,0.975}\,\hat{\sigma}\sqrt{1+x_0^{\prime}(X^{\prime}X)^{-1}x_0}$"),
        ("p", "STI data end in 2023, so 2024 STI rates are forecast and flagged as estimates; the regressions are also "
              "reported without them. Default (D-45): before the index is computed, the county forecaster (section "
              "F) is run for each region and STI with the region's counties as the training pool, on log(1 + rate) "
              "with own lags t-1..t-5 and the other two STIs at t-1 (no HIV term, so a forecast STI value carries no "
              "HIV information into the regressions). Ridge, LASSO and elastic net are back-tested by rolling origin "
              "on published county-years through 2023; the model with the lowest RMSE (within 2%, the one with "
              "fewer non-zero coefficients) gives each county's 2024 value and its 95% interval (out-of-fold residual "
              "quantiles within county-size quartiles). A region with fewer than two counties with data keeps the "
              "pooled OLS below. The regional band averages the county bounds over the base with the index's "
              "weights, $[\\sum_i \\pi_i \\ell_i, \\sum_i \\pi_i u_i] / (\\bar{y}_{jR,b}\\sum_i \\pi_i)$, "
              "which puts every county at its bound at once (conservative)."),
        ("p", "Alternative (the setting \"Pooled OLS on the prior year\"): one OLS per STI of the rate on "
              "the prior-year rate, pooled over the state's counties, fitted on 2015-2023, with the 95% prediction "
              "interval above, floored at zero."),
    ]}
    S["regression"] = {"title": "M6. Regressions of the HIV index on the STI index", "blocks": [
        ("eq", r"$w^{HIV}_{itR}=\alpha_{tR}+\beta_R\,w^{STI}_{itR}+\varepsilon_{itR}$"),
        ("p", "One regression per region × HIV measure (diagnoses, prevalence) × STI, with year fixed effects, so each "
              "county is compared with the region's other counties in the same year. By Frisch-Waugh-Lovell, with "
              "(weighted) within-year demeaning $\\tilde x = x - \\bar x_t$ and weights $\\pi_i$ (1 if unweighted):"),
        ("eq", r"$\hat{\beta}_R=\frac{\sum_{i,t}\pi_i\,\tilde{x}_{it}\tilde{y}_{it}}{\sum_{i,t}\pi_i\,\tilde{x}_{it}^{2}},"
               r"\qquad R^{2}_{\mathrm{partial}}=\frac{\left(\sum\pi\,\tilde{x}\tilde{y}\right)^{2}}"
               r"{\sum\pi\,\tilde{x}^{2}\ \sum\pi\,\tilde{y}^{2}}$"),
        ("h", "CR2 with Satterthwaite degrees of freedom"),
        ("eq", r"$\hat{V}^{CR2}=\sum_g\left(p_g^{\prime}e_g\right)^{2},\quad p_g=A_gX_gMc,\quad "
               r"A_g=(I-X_gMX_g^{\prime})^{-1/2},\quad M=(X^{\prime}X)^{-1}$"),
        ("eq", r"$\nu=\frac{(\mathrm{tr}\,Q)^{2}}{\|Q\|_F^{2}},\qquad Q_{gh}=\mathbf{1}[g=h]\,p_g^{\prime}p_g-"
               r"r_g^{\prime}Mr_h,\qquad r_g=X_g^{\prime}p_g$"),
        ("p", "X is the full design (slope, intercept, year dummies) after $\\sqrt{\\pi}$ scaling, *c* selects the "
              "slope, and clusters *g* are counties. The test uses $t_\\nu$; this is clubSandwich's CR2 with "
              "Satterthwaite df and reproduces it to 1e-13 on the California results. It needs $G\\geq 3$: with two "
              "counties and year effects one county's demeaned data mirror the other's, so $X_1^{\\prime}e_1=X_2^{\\prime}e_2$, "
              "while the normal equations give $X_1^{\\prime}e_1+X_2^{\\prime}e_2=0$; both are zero and "
              "$\\hat V\\equiv 0$; "
              "CR2 and the wild bootstrap are left blank there (D-31). CR2 removes the small-sample bias of the "
              "cluster-robust variance under a working model of independent, equal-variance errors; the t test is an "
              "approximation whose accuracy falls with $\\nu$, which is reported with each interval. $\\nu$ is small "
              "when there are few counties or when one county holds most of the within-year variation of $x$ "
              "(its leverage dominates *Q*). Pustejovsky and Tipton (2018) find the test close to nominal or "
              "conservative from about 4-5 df but simulate no fewer than 15 clusters; a design-based simulation on "
              "the California designs (scripts/audit_cr2_coverage.py, D-80) found coverage of 93-100% including "
              "designs with $\\nu<4$, for complete data and unweighted runs."),
        ("h", "Wild cluster restricted bootstrap-t (Webb weights)"),
        ("eq", r"$y^{*}=\hat{\alpha}_t+\beta_0x+v_{g}\,\hat{u}^{r},\qquad v_g\in\{\pm\sqrt{3/2},\ \pm1,\ \pm\sqrt{1/2}\}"
               r"\ \mathrm{each\ w.p.}\ 1/6$"),
        ("eq", r"$\beta^{*}-\beta_0=\frac{\sum_g v_g\,a_g}{D},\quad a_g=\sum_{i\in g}\pi_i\tilde{x}_i\hat{u}^{r}_i,\quad"
               r" D=\sum\pi\tilde{x}^{2},\quad t^{*}=\frac{\beta^{*}-\beta_0}{\mathrm{se}_{CR0}(\beta^{*})}$"),
        ("p", "Restricted residuals impose $H_0:\\beta=\\beta_0$; the closed form gives all draws (9,999 by default) "
              "without refitting. p = share of $|t^*|\\geq|t|$; the 95% interval inverts the test (the β₀ not "
              "rejected at 5%). With few clusters Webb's six-point weights give more distinct draws than Rademacher."),
        ("h", "Two-way fixed effects: county and year (D-60)"),
        ("eq", r"$w^{HIV}_{itR}=\gamma_{iR}+\alpha_{tR}+\beta^{FE}_R\,w^{STI}_{itR}+\varepsilon_{itR}$"),
        ("p", "Reported with every run beside the year-effects model, same designs, weights, clusters and inference. "
              "A county effect $\\gamma_{iR}$ absorbs everything about a county that does not change over the years, "
              "so $\\beta^{FE}_R$ uses only how a county's two indexes move together over time, net of the region's "
              "common year shocks; the year-effects $\\beta_R$ also uses persistent differences between counties. "
              "With D = [C, T] the county and year dummies, Π = diag(π) and the weighted residual maker "
              "$M_D=I-D(D^{\\prime}\\Pi D)^{+}D^{\\prime}\\Pi$, Frisch-Waugh-Lovell gives"),
        ("eq", r"$\hat{\beta}^{FE}_R=\frac{\sum_{i,t}\pi_i\,\ddot{x}_{it}\ddot{y}_{it}}{\sum_{i,t}\pi_i\,"
               r"\ddot{x}_{it}^{2}},\qquad \ddot{x}=M_Dx,\quad \ddot{y}=M_Dy$"),
        ("p", "The panels are unbalanced (suppressed and unpublished county-years), so $\\ddot x$ is not "
              "$x_{it}-\\bar x_{i}-\\bar x_{t}+\\bar x$ (that holds only for a balanced, unweighted panel). It is "
              "computed exactly by partitioning D: with $M_C$ the weighted within-county demeaning, the residual of "
              "m on [C, T] is the residual of $M_Cm$ on $M_CT$ (FWL applied to the partition), so"),
        ("eq", r"$M_Dm=M_Cm-M_CT\,\left(T^{\prime}M_C^{\prime}\Pi M_CT\right)^{+}T^{\prime}M_C^{\prime}\Pi\,"
               r"M_Cm$"),
        ("p", "with T the year dummies less the first: one small solve per design, no iteration (tested against the "
              "explicit dummy regression to 1e-10). Within R² is $(\\sum\\pi\\ddot x\\ddot y)^2/"
              "(\\sum\\pi\\ddot x^2\\sum\\pi\\ddot y^2)$. The model has G + T coefficients (slope, intercept, T − 1 "
              "year and G − 1 county effects), so it needs $n-G-T\\geq1$ county-years and STI variation within "
              "counties ($\\sum\\pi\\ddot x^2>0$); otherwise the design has no two-way estimate. A county observed "
              "in a single year is fitted exactly by its own effect and adds nothing to $\\hat\\beta^{FE}$."),
        ("p", "**CR2.** X becomes [slope, intercept, year dummies, county dummies] after $\\sqrt{\\pi}$ scaling, "
              "$M=(X^{\\prime}X)^{+}$, and V, ν and Q are as above. The county dummies are nested in the county "
              "clusters: cluster g's own dummy restricted to g is $\\mathbf{1}_g$, a column of $X_g$, so "
              "$(I-X_gMX_g^{\\prime})\\mathbf{1}_g=0$ and the matrix is singular. $A_g$ is then the symmetric square "
              "root of its Moore-Penrose inverse (eigenvalues below 1e-10 set to 0), the generalised CR2 of "
              "Pustejovsky and Tipton (2018, JBES), who show it equals CR2 computed with the fixed effects absorbed. "
              "It matches clubSandwich's coef_test on lm(y ~ x + factor(year) + factor(county)) to 1e-10 on eight "
              "California designs; with population weights, as for the year-effects model, the match is with the "
              "weights as the working covariance: vcovCR(fit, cluster, type = \"CR2\", target = 1/w, inverse_var = "
              "FALSE) (clubSandwich's default treats lm weights differently). $G\\geq3$ is still needed (D-31's "
              "argument holds with county effects)."),
        ("p", "**Wild cluster bootstrap.** The closed form above with $\\tilde x$ replaced by $\\ddot x$ and the "
              "re-absorption made explicit: the bootstrap outcome $\\beta_0x+v_g\\hat u^r$ is passed through $M_D$ "
              "before the slope is refitted, so $a_g$ and the scores use $M_D(\\hat u^{r}\\mathbf{1}[g])$. With year "
              "effects only, $M_D$ is within-year demeaning; with county effects $M_D(v\\odot\\hat u^r)\\neq "
              "v\\odot\\hat u^r$, because $v_g$ is constant within a county (county sums stay zero) but varies "
              "across counties within a year (year sums do not). Draws come from their own stream (seed + 2), so "
              "every year-effects bootstrap result is unchanged. Under multiple imputation: CR2 on each completed "
              "panel, Rubin's rules with $\\nu_{com}$ the Satterthwaite df, as in M2."),
        ("h", "Choosing the inference method; robustness"),
        ("p", "Placebo test (optional): whole county HIV series are shuffled across counties within the region, "
              "keeping year effects, serial correlation and outliers but destroying any true link; the method whose "
              "5% rejection rate is closer to 5% (mean absolute deviation over designs) is chosen. Robustness: the "
              "slope without fixed effects, with county instead of year fixed effects (between vs within), the "
              "leave-one-county-out range and the most influential county, and single-year cross-sections."),
    ]}
    S["predictive"] = {"title": "M7. Index performance: the predictive check", "blocks": [
        ("eq", r"$\hat{w}^{HIV}_{it}=\hat{a}+\hat{\rho}\,w^{HIV}_{i,t-1}+\hat{\gamma}\,w^{STI}_{i,t-1},\qquad"
               r"\hat{y}^{HIV}_{it}=\bar{y}^{HIV}_{R,b}\,\max(0,\hat{w}^{HIV}_{it})$"),
        ("p", "For each forecast year *t* in the evaluation period the coefficients are fitted (by WLS when weighted) "
              "on the region's county-years up to *t*-1 and the county's HIV rate in *t* is predicted through its "
              "index. The benchmark is the naive $\\bar y_{R,b}\\,w_{i,t-1}$. Errors are on the rate scale, so the "
              "unweighted and population-weighted configurations (which have different bases) are compared on the "
              "same footing:"),
        ("eq", r"$\mathrm{RMSE}=\sqrt{\frac{\sum_{i,t}\pi_i(\hat{y}_{it}-y_{it})^{2}}{\sum_{i,t}\pi_i}},\qquad"
               r"\mathrm{skill}=1-\frac{\mathrm{RMSE}_{\mathrm{model}}}{\mathrm{RMSE}_{\mathrm{naive}}}$"),
        ("p", "Positive skill means the lagged STI index improves on persistence; the weighted-minus-unweighted "
              "difference in skill is the improvement attributable to population weighting."),
    ]}
    S["assumptions"] = {"title": "M8. Assumptions and limitations", "blocks": [
        ("ul", ["Associations, not causal effects: no controls for testing intensity, population structure or "
                "program exposure.",
                "Diagnoses are not incidence: they move with testing and reporting as well as transmission; 2020 "
                "(COVID-19) disrupted testing everywhere.",
                "Suppressed HIV counts lie in 1-4 (AtlasPlus publishes 0 or ≥ 5). Multiple imputation (default) "
                "assumes, within a region, a level for each county that is fixed over time, common year effects and a common association with "
                "the STI indexes; the bound modes impute a fixed point; the 13+ denominator is AtlasPlus-implied.",
                "Few clusters: regions with few counties give imprecise and unstable intervals (the bootstrap is "
                "discrete with under about 10 clusters).",
                "Unweighted indexes weight every county equally; population weighting fixes weights at one base "
                "year from the chosen source.",
                "2024 STI values are forecasts (by region with the back-test winner among Ridge, LASSO and elastic "
                "net, or pooled OLS on the prior year) and add no independent information; standard errors do not account "
                "for forecast error.",
                "Penalised coefficients are shrunk and standardised; they describe the forecast, not structural "
                "effects. Interactions are on centred log rates.",
                "Space-time lags use neighbours' published (or bounded) values; Alaska's retired census areas and "
                "island counties have no contiguity neighbours (k-nearest weights avoid this).",
                "Connecticut changed geography in 2022: legacy counties carry STIs through 2021, planning regions "
                "carry 2022+ STIs and all published HIV rates."]),
    ]}
    S["index_ols"] = {"title": "M9. Index OLS (retired)", "blocks": [
        ("p", "The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to "
              "be useful. It has been replaced by Index LASSO."),
        ("p", "Index OLS regressed a region's yearly HIV index on its yearly gonorrhea, chlamydia and syphilis indexes "
              "in the same year. It was part of releases 1.5.0 to 1.7.6 and was retired on 2026-12-18 (decision D-85). "
              "Its code and its full mathematics are kept in stif/archive/index_ols; the hash of a report that "
              "included it can still be checked. Index LASSO is M11."),
    ]}
    S["pooled_ols"] = {"title": "M10. Pooled OLS by region: county-years, one STI index at a time", "blocks": [
        ("p", "Under the county scatter (Regressions tab), each region's county HIV index is regressed on one STI "
              "index *j* with the region's county-years pooled over the window $t=a,\\ldots,b$ the scatter's "
              "slider keeps. The sample is the main regression's (M6): every county-year of region R with both "
              "indexes, imputed where M2 imputes, in the main sample's years, kept to the window. One regression "
              "per region, HIV measure and STI:"),
        ("eq", r"$w^{HIV}_{i,t}=\alpha_{R}+\beta_{R,j}\,w^{j}_{i,t}+\varepsilon_{i,t},\qquad i\in R,\ "
               r"t\in[a,b],\ j\in\{G,C,S\}$"),
        ("p", "$\\alpha_{R}$ is the region's fixed effect: each region has its own regression, so it is that "
              "regression's intercept. There are no year effects. With the year effects of M6, "
              "Frisch-Waugh-Lovell makes the slope a within-year comparison of counties, which is what the "
              "scatter plots (each index as a difference from the region's mean that year). Without them the slope "
              "also uses the movement of the regional means over time. With $\\tilde{x}_{it}=x_{it}-\\bar{x}_{t}$ "
              "(the year means of the region, weighted when the run is), the pooled slope decomposes into a "
              "within-year and a between-year part:"),
        ("eq", r"$\hat{\beta}^{pool}=\frac{\sum_{i,t}\pi_{i}\tilde{x}_{it}^{2}}{S_{xx}}\,\hat{\beta}^{within}+"
               r"\frac{\sum_{t}\Pi_{t}(\bar{x}_{t}-\bar{x})^{2}}{S_{xx}}\,\hat{\beta}^{between},\qquad "
               r"S_{xx}=\sum_{i,t}\pi_{i}(x_{it}-\bar{x})^{2}$"),
        ("p", "Here $\\pi_i$ are the county weights (1 when unweighted), $\\Pi_t=\\sum_i\\pi_i$ over the "
              "counties in year *t*, $\\hat\\beta^{within}$ is the year-effects slope of M6 on the same "
              "county-years and $\\hat\\beta^{between}$ the slope of the year means $\\bar y_t$ on "
              "$\\bar x_t$ with weights $\\Pi_t$. The decomposition is exact because the within and between parts of x "
              "are orthogonal under the weights. Over the main sample's years the pooled slope is the robustness "
              "table's \"No FE\" slope. Estimation is OLS, or WLS with the fixed base-year populations of M5 when "
              "the run is weighted. Both coefficients carry CR2 standard errors clustered by county with "
              "Satterthwaite df (M6's estimator, written for any design: for coefficient *k*, "
              "$p_{gk}=A_{g}X_{g}Mc_{k}$, $V_{k}=\\sum_{g}(p_{gk}'e_{g})^{2}$, "
              "$\\nu_{k}=(\\mathrm{tr}\\,Q_{k})^{2}/\\Vert Q_{k}\\Vert_{F}^{2}$); with fewer than three "
              "counties there is none (D-31). Under multiple imputation each completed panel's county HIV index is "
              "used and the coefficients are pooled by Rubin's rules with the Barnard-Rubin df, $\\nu_{com}$ the "
              "Satterthwaite df; R² is averaged."),
        ("p", "**Reading the results.** $\\beta_{R,j}$ is a marginal association: one STI at a time, not holding "
              "the other two. County-years are serially correlated within a county, so classical "
              "standard errors would be too small; CR2 allows any correlation within a county. 2024 STI values are "
              "forecasts (M5). The pooled scatter (the county-scatter toggle and the report section) plots each "
              "panel's county-years on the index scale with the line $\\hat\\alpha_{R}+\\hat\\beta_{R,j}x$; "
              "under multiple imputation the points are the imputation-averaged HIV indexes and the line the "
              "Rubin means, which are the OLS fit to those points because OLS is linear in *y* and the rows and *x* "
              "are the same in every imputation."),
    ]}
    S["index_lasso"] = {"title": "M11. Index LASSO: lag selection and prediction of the HIV index", "blocks": [
        ("p", "Index LASSO asks two questions of the regional indexes $\\bar w_{jRt}$ of M5: which of its own past values "
              "predict an index (Section 1), and whether the past values of the STI indexes help to predict the HIV index "
              "(Section 2). There is one observation per region, measure and year. County values are not used: the "
              "regional index already averages them, and mixing the two would put two units of observation in one "
              "regression. Only observed years enter, 2000-2023 for the STIs and 2008-2024 for HIV; the 2024 STI "
              "forecasts of M5 are left out."),
        ("h", "Section 1: selecting the lags"),
        ("p", "For region *R* and series *j* (HIV diagnoses, HIV prevalence, gonorrhea, chlamydia, P&S syphilis), over the "
              "*n* years in which the index and its three lags are all observed:"),
        ("eq", r"$\bar{w}_{R,t}=\alpha_{R}+\phi_{1}\,\bar{w}_{R,t-1}+\phi_{2}\,\bar{w}_{R,t-2}+\phi_{3}\,\bar{w}_{R,t-3}"
               r"+\varepsilon_{R,t}$"),
        ("p", "Write *y* for the centred outcome, *X* for the *p* lags standardised to mean 0 and variance 1, "
              "$G=X^{\\prime}X/n$ and $c=X^{\\prime}y/n$. LASSO minimises"),
        ("eq", r"$\frac{1}{2n}\,\Vert y-Xb\Vert_{2}^{2}+\lambda\,\Vert b\Vert_{1}$"),
        ("p", "and a coefficient vector *b* is the minimiser exactly when"),
        ("eq", r"$(c-Gb)_{k}=\lambda\,\mathrm{sign}(b_{k})\ \ (b_{k}\neq 0),\qquad |(c-Gb)_{k}|\leq\lambda\ \ (b_{k}=0)$"),
        ("p", "**The path.** At $\\lambda_{max}=\\max_k|c_k|$ every coefficient is 0. Below it, with *A* the lags in the "
              "model and *s* their signs, the first condition gives a solution that is linear in λ:"),
        ("eq", r"$b_{A}(\lambda)=G_{AA}^{-1}\,(c_{A}-\lambda\,s_{A})$"),
        ("p", "It holds until a lag outside *A* reaches $|(c-Gb)_k|=\\lambda$ and enters, or a coefficient in *A* reaches "
              "0 and leaves. These values of λ are the knots. The app computes every knot exactly (Efron, Hastie, "
              "Johnstone and Tibshirani 2004), so there is no grid of penalties and no convergence tolerance. The path "
              "equals scikit-learn's lars_path to 1e-7 in the tests."),
        ("p", "**The penalty.** With *d* non-zero coefficients, an unbiased estimate of LASSO's degrees of freedom (Zou, "
              "Hastie and Tibshirani 2007), and $K=d+2$ for the intercept and the error variance, the penalty minimises "
              "the small-sample AIC (Hurvich and Tsai 1989):"),
        ("eq", r"$\mathrm{AICc}(\lambda)=n\ln\frac{RSS(\lambda)}{n}+2K+\frac{2K(K+1)}{n-K-1}$"),
        ("p", "Only the knots need checking. Between two knots *A* is fixed, so *K* is fixed, and with "
              "$u=G_{AA}^{-1}s_{A}$"),
        ("eq", r"$\frac{RSS(\lambda)}{n}=\frac{RSS_{OLS(A)}}{n}+\lambda^{2}\,s_{A}^{\prime}G_{AA}^{-1}s_{A},\qquad "
               r"\frac{d}{d\lambda}\,\frac{RSS}{n}=2\lambda\,s_{A}^{\prime}u\geq 0$"),
        ("p", "so AICc falls as λ falls and is smallest at the lower knot. Cross-validation is not used: with 14 to 21 "
              "usable years its folds would hold two or three years each, and they would fit on later years to predict "
              "earlier ones. The choice does not depend on the base year, because dividing a series by a constant leaves the "
              "standardised lags unchanged and shifts AICc by a constant. A model needs at least 8 usable years."),
        ("p", "**Selected lags.** The lags with a non-zero coefficient are selected, and they are the ones available to "
              "Section 2. The table shows LASSO's coefficients, on the index scale, and OLS refitted on the selected lags, "
              "which removes the shrinkage. The refit has standard errors but no significance test: the years that chose "
              "the lags cannot also test them (Berk, Brown, Buja, Zhang and Zhao 2013). The column *BG p* is the "
              "Breusch-Godfrey test for first-order serial correlation in the refit's residuals. Durbin-Watson is not "
              "valid when the regressors are lags of the outcome."),
        ("h", "Rolling-origin evaluation"),
        ("p", "The comparison follows the calendar. For each test year *t*, everything is learned from the years before "
              "*t*: the means and variances that standardise the lags, the penalty, the lags and the coefficients. Year "
              "*t* is then forecast from its own lags, which are also earlier than *t*. The first test year comes after 8 "
              "usable years. The naive forecast is the last value observed, $\\bar w_{R,t-1}$. All methods are scored on "
              "the same test years *T*:"),
        ("eq", r"$\mathrm{RMSE}_{m}=\sqrt{\frac{1}{|T|}\sum_{t\in T}\left(\hat{w}^{(m)}_{R,t}-\bar{w}_{R,t}\right)^{2}},\qquad "
               r"\mathrm{skill}_{m}=1-\frac{\mathrm{RMSE}_{m}}{\mathrm{RMSE}_{naive}}$"),
        ("p", "Skill above 0 beats the naive forecast. The naive forecast is the same equation with "
              "$\\alpha_R=0$, $\\phi_1=1$ and $\\phi_2=\\phi_3=0$. Shrinkage pulls the coefficients towards 0, so it pulls "
              "the forecast towards the series mean; for an index that trends, as most of these do, the last value is hard "
              "to beat. The coefficients, estimated from 8 to 20 years, add error of their own; the last value has none to "
              "estimate."),
        ("h", "ACF and PACF"),
        ("p", "The autocorrelation at lag *k* and the partial autocorrelation, the last coefficient of the "
              "Yule-Walker equations of order *k* (computed by the Durbin-Levinson recursion), on the longest run of "
              "consecutive observed years, up to lag 10 or half the run:"),
        ("eq", r"$r_{k}=\frac{\sum_{t>k}(\bar{w}_{t}-\bar{w})(\bar{w}_{t-k}-\bar{w})}{\sum_{t}(\bar{w}_{t}-\bar{w})^{2}},\qquad "
               r"\hat{\phi}_{kk}=\frac{r_{k}-\sum_{i<k}\hat{\phi}_{k-1,i}\,r_{k-i}}{1-\sum_{i<k}\hat{\phi}_{k-1,i}\,r_{i}}$"),
        ("p", "The shaded band is $\\pm1.96/\\sqrt{n}$. If a series had no autocorrelation, about 95% of the bars would "
              "fall inside it. Bars that fall slowly with the lag are the mark of a trend."),
        ("h", "Section 2: predicting the HIV index"),
        ("p", "Section 2 is for HIV only and needs a Section 1 check of HIV and of at least one STI. With $S_{HIV}$ and "
              "$S_{j}$ the lags Section 1 selected in region *R*:"),
        ("eq", r"$\bar{w}^{HIV}_{R,t}=\alpha_{R}+\sum_{k\in S_{HIV}}\phi_{k}\,\bar{w}^{HIV}_{R,t-k}+"
               r"\sum_{j\in\{G,C,S\}}\ \sum_{k\in S_{j}}\beta_{j,k}\,\bar{w}^{j}_{R,t-k}+\varepsilon_{R,t}$"),
        ("p", "LASSO, as above, is compared with two references: the naive forecast, the last HIV index observed, and the "
              "**regression benchmark**, OLS on all of those lags whatever LASSO keeps. The benchmark carries a t-test on "
              "each lag and an F-test that every STI lag is 0 given the HIV lags, a Granger-type test:"),
        ("eq", r"$F=\frac{1}{q}\,\hat{\beta}_{S}^{\prime}\,\hat{V}_{SS}^{-1}\,\hat{\beta}_{S}\ \sim\ F(q,\ n-p-1),\qquad "
               r"\hat{V}=\hat{\sigma}^{2}(Z^{\prime}Z)^{-1}$"),
        ("p", "with *q* the number of STI lags, *p* the number of lags and *Z* the lags and a constant. The rolling origin "
              "repeats Section 1's selection for HIV and for each STI at every test year, on the years before it. Lags "
              "selected once on the full series would have seen the test years."),
        ("h", "Multiple imputation"),
        ("p", "The HIV series differs between the *M* completed panels of M2; the STI series does not. LASSO is run on "
              "every panel. A lag is selected when at least half of the panels keep it (Wood, White and Royston 2008), and "
              "the LASSO coefficients shown are averages over the panels, so a lag that is not selected can have a small "
              "non-zero average. OLS uses the one selected set on every panel and is pooled by Rubin's rules, with the F-tests by "
              "the D1 statistic (Li, Raghunathan and Rubin 1991). RMSE is averaged over the panels. The imputation model "
              "itself uses all years, so under imputation a test year is not wholly unseen; the *exclude* suppression mode "
              "has no such link."),
        ("h", "Limitations"),
        ("ul", ["**Few years.** An HIV model has at most 14 usable years in Section 1 and 6 test years. One unusual year, "
                "such as 2020, can change the lags selected and the sign of the skill.",
                "**Selection is noisy.** On simulated series with no link between any two years (2,000 replications, "
                "scripts/sim_index_lasso.py), LASSO still selects at least one lag in 14% of 17-year series and 18% of "
                "24-year series.",
                "**Section 2's p-values are optimistic.** The same years select the lags and test them, and the indexes "
                "trend. For simulated HIV and STI series that are unrelated, the F-test of the STI lags rejects at the 5% "
                "level in 4% of models when the series have no persistence, 11% at an autocorrelation of 0.5 and 17% at "
                "0.9 or 1. Read a p-value just below 0.05 as weak evidence, and give more weight to the rolling-origin error.",
                "**Trends.** Two series that both rise can look related without being so (Granger and Newbold 1974). The "
                "risk is largest when Section 1 selects no HIV lag, because then nothing in the model carries HIV's own "
                "trend; the tables flag this.",
                "**Many tests.** Two HIV measures and up to four regions give eight F-tests, with no adjustment.",
                "Association only, not causation. Section 2 is a first version and is planned for development in Spring "
                "2027."]),
    ]}
    S["region_suggest"] = {"title": "M12. Suggested regions", "blocks": [
        ("p", "The Regions tab can suggest regions: at most *k* groups of neighbouring counties with similar rates, each "
              "with at least *m* counties (defaults 4 and 5). The suggestion is a starting point for description. It "
              "uses one measure and one range of years, the selection window *W*, which is separate from the index base year."),
        ("h", "County level"),
        ("eq", r"$L_{i}=\frac{1}{|W_{i}|}\sum_{t\in W_{i}}\left[\log(1+y_{it})-\frac{1}{n_{t}}\sum_{j}\log(1+y_{jt})\right]$"),
        ("p", "$W_i$ is the years of *W* in which county *i* has a rate and $n_t$ the number of counties with a rate in year "
              "*t*. The state mean is taken out year by year, so a county with a missing year does not look high or low "
              "because of the state's trend. A county needs a rate in at least half of the window's years; otherwise it has no "
              "level and is left unassigned. One level is used, not the yearly path, because county fixed effects "
              "protect against selection on stable levels and not against selection on trends."),
        ("p", "**Missing rates.** A suppressed HIV count is 1 to 4 cases, never zero, and enters the level at 2.5 cases "
              "over the 13+ population. On published HIV counts of 5 to 9, hidden and then filled in by each rule, the "
              "midpoint recovered the county level best (RMSE 0.033 for diagnoses and 0.064 for prevalence, against "
              "0.868 and 1.794 when the rate is set to zero). This matters only for regions suggested from HIV rates: "
              "missing STI rates are whole state-years that were not published, and those years drop out of $W_i$."),
        ("h", "Merging"),
        ("p", "Counties are the vertices of a graph, joined when they share a border or a corner (queen adjacency, "
              "M4). Every county starts as its own group. Joining groups *a* and *b*, with $n_a$ and $n_b$ counties and mean "
              "levels $\\bar L_a$ and $\\bar L_b$, raises the within-group sum of squares by Ward's cost:"),
        ("eq", r"$\Delta(a,b)=\sum_{i\in a\cup b}(L_{i}-\bar{L}_{ab})^{2}-\sum_{i\in a}(L_{i}-\bar{L}_{a})^{2}-"
               r"\sum_{i\in b}(L_{i}-\bar{L}_{b})^{2}=\frac{n_{a}n_{b}}{n_{a}+n_{b}}\,(\bar{L}_{a}-\bar{L}_{b})^{2}$"),
        ("p", "The second equality follows from $\\sum_{i\\in a}(L_i-\\bar L_{ab})^2=\\sum_{i\\in a}(L_i-\\bar L_a)^2+"
              "n_a(\\bar L_a-\\bar L_{ab})^2$, the same for *b*, and $\\bar L_{ab}=(n_a\\bar L_a+n_b\\bar L_b)/(n_a+n_b)$, which gives "
              "$\\bar L_a-\\bar L_{ab}=n_b(\\bar L_a-\\bar L_b)/(n_a+n_b)$ and $\\bar L_b-\\bar L_{ab}=-n_a(\\bar L_a-\\bar L_b)/(n_a+n_b)$."),
        ("p", "Only groups that share a border can be joined, always the pair with the lowest $\\Delta$, in two passes: "
              "first pairs with at least one group smaller than *m*, until no such group is left; then any pair, until at "
              "most *k* groups are left. Two connected groups joined by a border are connected, so every region is "
              "contiguous. Each step removes one group, so the procedure ends. It is greedy: it does not search every "
              "partition, and in a few states the first pass leaves a single region. If that happens at the default $m=5$, the "
              "two passes are run again with $m=3$, and the app, the report and the exports say so. A minimum the user chose "
              "is not changed, and *m* never goes below 3, because a region with fewer than three counties has no "
              "cluster-robust interval (M6). If $m=3$ also leaves one region, nothing is suggested. Regions are "
              "numbered by mean level, R1 the highest. Counties that share no boundary with the rest of the state "
              "(islands, or counties cut off by one without data) are linked to the nearest county by centroid distance, and the "
              "app names each link it adds."),
        ("p", "**Water.** Contiguous here means contiguous in the Census county adjacency file, whose boundaries can run "
              "through water. Counties that meet only in a bay or a lake are therefore neighbours, and a region can cross "
              "it: in Maryland, Talbot County and Anne Arundel County are neighbours across Chesapeake Bay. These "
              "links are in the file, not added by the app, so they are not named one by one."),
        ("h", "Why Ward merging"),
        ("p", "Four ways to draw regions on 2008-2015 rates were compared by how much of the between-county variance of the "
              "2016 and later levels lay between their regions, over 228 state and measure pairs. For chlamydia, Ward "
              "merging of single counties explained 33%, the app's clusters of county locations 17%, groups built around "
              "local peaks (basins) 15% and random contiguous regions 8%. The order was the same for the other measures. Ward "
              "regions explained more than basins in 191 of the 228 pairs (scripts/eval_region_suggest.py)."),
        ("h", "What drawing regions on a variable does to the slope"),
        ("p", "Take one year in one state, with $y_i=\\beta x_i+e_i$, *x* the STI rate, *y* the HIV rate and *e* independent of *x*, "
              "all normal and centred. Let $R^2=\\beta^2\\sigma_x^2/\\sigma_y^2$ be the share of the variance of *y* that *x* explains. The "
              "year-effects slope of a region uses the variation within the region only."),
        ("p", "**Regions drawn on the outcome, *y*.** Write $x_i=\\delta y_i+u_i$ with $\\delta=\\beta\\sigma_x^2/\\sigma_y^2$; *u* is independent "
              "of *y*, so it is independent of the regions. If a share *s* of the variance of *y* lies between regions, "
              "the regions take $\\delta s\\sigma_y^2$ out of the covariance and $\\delta^2 s\\sigma_y^2$ out of the variance of *x*:"),
        ("eq", r"$\beta_{within}=\frac{\beta\sigma_{x}^{2}-\delta s\sigma_{y}^{2}}{\sigma_{x}^{2}-\delta^{2}s\sigma_{y}^{2}}="
               r"\beta\,\frac{1-s}{1-sR^{2}}$"),
        ("p", "Because $R^2<1$, the slope is pulled toward zero whenever $s>0$, and more so the better the regions separate HIV "
              "rates. This is selecting on the outcome. It does not create a slope where there is none: $\\beta=0$ stays 0. The "
              "formula pools the within-region variation of all regions; a single region's slope varies around it."),
        ("p", "**Regions drawn on the regressor, *x*.** The regions are then independent of *e*, so "
              "$\\beta_{within}=\\beta$. The cost is precision. The slope is learned from differences in STI rates between "
              "counties of the same region, and grouping counties with similar STI rates removes much of that difference: with a share $s_x$ of the variance of *x* between regions, the standard "
              "error grows by about"),
        ("eq", r"$\frac{1}{\sqrt{1-s_{x}}}$"),
        ("p", "**County fixed effects.** In $y_{it}=\\gamma_i+\\alpha_t+\\beta x_{it}+e_{it}$ the regions depend on the data almost entirely "
              "through the stable part of each county's level, and $\\gamma_i$ removes it. That is why the two-way results "
              "(M6) are the ones to read when the regions were drawn on HIV rates."),
        ("h", "Simulation"),
        ("p", "500 data sets per setting on the Georgia and Wisconsin county maps, true slope 0.50, 17 years, the app's own "
              "estimator and intervals (scripts/sim_region_selection.py):"),
        ("ul", ["**Year effects, regions drawn on HIV rates:** average slope 0.34 in both states; the 95% intervals "
                "contained the true slope 76% (Georgia) and 82% (Wisconsin) of the time. Regions drawn on 2008-2015 HIV rates "
                "and used for 2016-2024 did little better: 0.37 and 0.38, 84% and 89%.",
                "**Year effects, regions drawn on STI rates:** 0.52 and 0.49, 94% and 96%. Fixed geography: 0.50 and 0.51, "
                "93% and 95%.",
                "**County and year effects:** 0.49 to 0.50 for every way of drawing the regions, 97% to 98%.",
                "**The price of STI-based regions:** year-effects standard errors were 1.8 and 1.6 times those of "
                "geographic regions, and the true slope was detected less often (68% against 88% in Georgia, 57% against "
                "68% in Wisconsin). A non-significant result from STI-drawn regions may mean too little variation within "
                "regions, not that there is no link."]),
        ("p", "The simulation assumes that STI rates are not affected by unmeasured causes of HIV and that no rate is "
              "suppressed. Pooled OLS (M10) has no county effects either, and its slopes are pulled toward zero in the same "
              "way. Suggested regions, from any measure, are not evidence that the regions differ: the algorithm "
              "looked for differences, so a test of the same rates would find them."),
    ]}
    return S


ML_SECTIONS = ("data", "suppression", "forecast", "spatial", "assumptions")
INDEX_SECTIONS = ("data", "suppression", "index", "regression", "predictive", "assumptions")


# ---------------------------------------------------------------------------------------------------------------------
# Equation rendering (matplotlib mathtext; no LaTeX installation needed)
# ---------------------------------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=256)
def render_equation(tex: str, fmt: str = "svg", fontsize: int = 13, dpi: int = 300) -> bytes:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams["mathtext.fontset"] = "cm"
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, tex, fontsize=fontsize, color="#0b0b0b")
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, dpi=dpi, bbox_inches="tight", pad_inches=0.04, transparent=True)
    plt.close(fig)
    return buf.getvalue()


@functools.lru_cache(maxsize=512)
def render_inline(tex: str, fontsize: int = 15, pad_inches: float = 0.02) -> tuple[bytes, float]:
    """An inline equation as SVG at its natural size, and the distance in points from the image's bottom edge up to
    the text baseline (the CSS vertical-align offset), so inline math sits on the line of text at the same type size
    as the display equations. The bounding box is measured first and passed to savefig, so the baseline is known
    exactly rather than guessed from a tight crop.
    # R: katex::katex_html(tex, displayMode = FALSE), or MathJax's \\( \\) inline math under withMathJax()"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams["mathtext.fontset"] = "cm"
    fig = plt.figure(figsize=(0.01, 0.01), dpi=720)             # high dpi: text metrics to about 0.1 pt
    fig.text(0, 0, tex, fontsize=fontsize, color="#0b0b0b")      # baseline at y = 0 (inches)
    bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(pad_inches)
    buf = io.BytesIO()
    fig.savefig(buf, format="svg", bbox_inches=bb, transparent=True)
    plt.close(fig)
    return buf.getvalue(), float(-bb.y0 * 72)


def equation_size(tex: str, fontsize: int = 13) -> tuple[float, float]:
    """(width, height) in points of the rendered equation, for placing the PNG in a PDF."""
    from PIL import Image
    png = render_equation(tex, "png", fontsize, 300)
    with Image.open(io.BytesIO(png)) as im:
        w, h = im.size
    return w / 300 * 72, h / 300 * 72
