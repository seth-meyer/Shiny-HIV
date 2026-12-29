# R ↔ Python Rosetta for Shiny-HIV

Each row: what the Python in this project does, and the R you would write for the same step.

## Data

| Step | Python (this project) | R |
|---|---|---|
| Read a parquet | `pd.read_parquet(path)` | `arrow::read_parquet(path)` |
| Cache a loader | `@functools.lru_cache` | `memoise::memoise(f)` |
| Read local or remote data with one switch | `data.STORE.read_parquet(path)` (`stif/data_access.py`; `DATA_MODE=remote` reads the R2 release through DuckDB) | `if (Sys.getenv("DATA_MODE") == "remote") DBI::dbGetQuery(con, "SELECT * FROM read_parquet(?)", params = list(url)) else arrow::read_parquet(path)` |
| One database connection per Shiny session | `data_access.DataStore._connection()`, closed by `session.on_ended(...)` | `con <- duckdb::dbConnect(duckdb::duckdb()); session$onSessionEnded(function() DBI::dbDisconnect(con))` |
| Lag within county | `g.groupby("fips")["z"].shift(k)` | `dplyr::group_by(fips) \|> mutate(z_k = dplyr::lag(z, k))` |
| Complete grid | `pd.MultiIndex.from_product([fips, years])` + `reindex` | `tidyr::complete(fips, year)` |
| Implied denominator | `1e5 * cases / rate` then `groupby(...).median()` | `mutate(pop = 1e5 * cases / rate) \|> summarise(median(pop))` |
| Log-linear interpolation | `np.interp(years, obs_years, np.log(pop))` then `np.exp` | `exp(approx(obs_years, log(pop), xout = years, rule = 2)$y)` |
| Status category | `pd.Categorical(..., categories=STATUSES)` | `factor(x, levels = STATUSES)` |
| Status runs | `(s != s.shift()).cumsum()` then `groupby(...).cumcount() + 1` | `data.table::rleid(s)` then `seq_along` by run |

## Forecasting

| Step | Python | R |
|---|---|---|
| Ridge / LASSO / elastic net | `sklearn.linear_model.Ridge`, `LassoCV`, `ElasticNetCV` | `glmnet::glmnet(alpha = 0 / 1 / a)`, `cv.glmnet` |
| Year-blocked CV folds | `GroupKFold` / fold ids by year | `cv.glmnet(..., foldid = year_group)` |
| Median imputation + indicator | `SimpleImputer(strategy="median", add_indicator=True)` | `recipes::step_impute_median()` + `step_indicate_na()` |
| Centred interactions | `Prep` transformer: centre, multiply | `recipes::step_center()` + `step_interact(~ a:b)` |
| Standardise | `StandardScaler` | `recipes::step_normalize()` |
| Ridge path by SVD | `U, s, Vt = np.linalg.svd(X)`; coefficients for every alpha at once | `svd(X)`; `V %*% diag(s / (s^2 + lambda)) %*% t(U) %*% y` |
| Quantile intervals by size bin | `np.quantile(resid[bin == q], [.025, .975])` | `quantile(resid[bin == q], c(.025, .975))` |

## Spatial

| Step | Python | R |
|---|---|---|
| Contiguity neighbours | `adjacency.parquet` edges | `spdep::poly2nb(queen = TRUE)` |
| k-nearest / distance band | haversine distance matrix between centroids (`spatial._haversine`), then the k smallest or those within the band | `spdep::knn2nb(knearneigh(coords, k, longlat = TRUE))` |
| Row-standardised W | `W / W.sum(axis=1)` over observed neighbours | `spdep::nb2listw(nb, style = "W", zero.policy = TRUE)` |
| Spatial lag | `spatial.spatial_lag(values, edges)` | `spdep::lag.listw(lw, x)` |
| Global Moran's I | `spatial.morans_i(z, W, permutations)` | `spdep::moran.mc(x, lw, nsim)` |
| Local Moran (LISA) | `spatial.local_morans(...)` (conditional permutation) | `spdep::localmoran_perm(x, lw, nsim)` |

## Index and inference

| Step | Python | R |
|---|---|---|
| Regional base and index | `groupby(["region","disease"])`, `w = rate / base` | `group_by(region, disease) \|> mutate(w = rate / mean(rate[year == b]))` |
| Weighted mean | `np.average(x, weights=P)` | `weighted.mean(x, P)` |
| Year FE by FWL | `inference.demean(m, year, w)` | `fixest::feols(y ~ x \| year, weights = ~w)` |
| CR2 + Satterthwaite | `inference.cr2_inference(d)` | `clubSandwich::coef_test(fit, vcov = "CR2", cluster = county)` |
| Wild cluster bootstrap (Webb) | `inference.wcb_inference(d, B, rng)` (closed form) | `fwildclusterboot::boottest(fit, param = "x", B = 9999, type = "webb")` |
| Test-inversion CI | `scipy.optimize.brentq` on the p-value | `boottest(...)$conf_int` |
| OLS forecast of 2024 STI | `np.linalg.lstsq` of rate on lag rate + prediction interval | `predict(lm(rate ~ lag), interval = "prediction")` |
| NB2 imputation model | `imputation.nb_fit(y, Z, log pop)` (IRLS + profile alpha) | `MASS::glm.nb(cases ~ factor(county) + factor(year) + w_chl + w_gon + w_syph + offset(log(pop13)))` |
| Draw a suppressed count | `imputation.draw_truncated_nb(mu, alpha, rng)` | `k <- 1:4; sample(k, 1, prob = dnbinom(k, size = 1/alpha, mu = mu))` |
| Posterior of log dispersion (D-76) | `imputation.nb_log_marginal(y, Z, off, a)`: loglik at beta_hat(a) minus half log det Z'WZ | `f <- glm(y ~ Z - 1 + offset(off), family = MASS::negative.binomial(1/exp(a))); as.numeric(logLik(f)) - 0.5 * determinant(crossprod(Z * sqrt(f$weights)))$modulus` |
| Grid draw of log dispersion | `g, l, B = imputation.log_alpha_density(...)`; `imputation.draw_on_grid(g, l, rng)` (piecewise-exponential inverse CDF) | `h <- diff(g); x <- diff(l); m <- exp(head(l, -1)) * h * ifelse(abs(x) < 1e-8, 1, expm1(x)/x); k <- findInterval(runif(1) * sum(m), cumsum(m)) + 1; g[k] + h[k] * log1p(runif(1) * expm1(x[k])) / x[k]` |
| Symmetric square-root draw | `imputation._mvn(b, V, rng)`: `b + Q diag(sqrt(lam)) Q' z` | `e <- eigen(V, symmetric = TRUE); b + e$vectors %*% (sqrt(pmax(e$values, 0)) * crossprod(e$vectors, rnorm(length(b))))` |
| Rubin's rules | `imputation.rubin(Q, U, nu_com)` | `mice::pool.scalar(Q, U)` (df as in Methods M2) |

## App and reports

| Step | Python | R |
|---|---|---|
| App | Shiny for Python Core: `ui.page_navbar`, `@module.ui/@module.server` | `shiny::navbarPage`, `moduleServer` |
| Reactive value / calc / effect | `reactive.value`, `@reactive.calc`, `@reactive.effect` | `reactiveVal`, `reactive()`, `observe()` |
| Event-only effect | `@reactive.event(input.x)` | `observeEvent(input$x, ...)` / `bindEvent` |
| Long task off the main loop | `@ui.bind_task_button` + `@reactive.extended_task` | `ExtendedTask$new()` + `bslib::bind_task_button` |
| Download | `@render.download_button` | `downloadHandler()` |
| Map | plotly `choroplethmap` (`white-bg`) | `plotly::plot_ly(type = "choroplethmapbox")` or `leaflet` |
| PDF | reportlab + matplotlib figures | `rmarkdown::render(output_format = "pdf_document")` |
| Equation images | matplotlib mathtext | `latex2exp::TeX()` / LaTeX |
| Inline math on the text baseline, display size (D-68) | `methods.render_inline(tex, 15)` -> SVG + baseline offset; `<img style="vertical-align:-{base}pt">` | `katex::katex_html(tex, displayMode = FALSE)` or `\\( \\)` under `withMathJax()` |
| Environment | `uv sync` from `uv.lock` | `renv::restore()` from `renv.lock` |
| Tests | `pytest` | `testthat::test_dir("tests")` |

## Reproduction scripts (stif/repro/: the pairs written side by side)

| Step | Python template | R template |
|---|---|---|
| Read parquet | `pd.read_parquet(p)` | `arrow::read_parquet(p)` (or `nanoparquet`; hook `stif_read_parquet`) |
| Lag within county | `df.groupby("fips")["rate"].shift(1)` | `ave(rate, fips, FUN = function(v) c(NA, head(v, -1)))` |
| Median impute + missing indicators | `SimpleImputer(strategy="median", add_indicator=True)` | column medians, `1 * is.na(X)`; an all-missing column is dropped, its indicator kept |
| Standardise (population sd) | `StandardScaler()` | `sweep(Z, 2, colMeans(Z)) / sqrt(colMeans(Zc^2))`, sd 0 → 1 |
| Ridge | `Ridge(alpha)` | `solve(crossprod(Xc) + alpha * diag(p), crossprod(Xc, y - mean(y)))` |
| Ridge CV by SVD | `RidgeCV`-style loop over folds | `svd()` per fold, `d / (d^2 + alpha)` |
| LASSO / elastic net | `LassoCV`, `ElasticNetCV(l1_ratio, alphas)` | `glmnet(X, (y - m)/s, alpha = (r/s)/(r/s + 1 - r), lambda = a (r/s + 1 - r), standardize = FALSE)`, `beta = s * gamma` |
| Year-blocked folds | `GroupKFold` order written out (`year_folds`) | same greedy rule: largest year first, to the lightest fold |
| Quantile (type 7) | `np.quantile(v, q)` | `quantile(v, q, type = 7)` |
| Seeded draws | `np.random.default_rng(seed)` | `set.seed(seed)` (different stream: same distribution) |
| Root of a p-value curve | `scipy.optimize.brentq` | `uniroot()` |
| Write a config literal | `py_literal(v)` (`{...}`) | `r_literal(v)` (`list(...)`, `c(...)`) |

## Report Assets and figure rules (v1.2)

| Step | Python | R |
|---|---|---|
| Break a line at missing / zero years | `np.where(ok, y, np.nan)` then `plt.plot` | `v[!ok] <- NA`; `geom_line(na.rm = TRUE)` keeps interior gaps |
| Dashed bridge over a gap (D-42) | `ax.plot([x0, x1], [y0, y1], ls="--")` | `geom_segment(..., linetype = "dashed")` |
| Solid line only within runs of reported years | `ax.plot(years, np.where(ok, v, np.nan))` (NaN breaks the line) | `geom_line(aes(group = run))`, `run <- cumsum(c(TRUE, diff(year) != 1))` |
| Empty grey circle at 0 | `ax.plot(0, y, "o", mfc="none", mec="#9a9890")` | `geom_point(shape = 1, colour = "#9a9890")` |
| Dumbbell (two dots joined) | `ax.plot([a, b], [y, y])` under `ax.scatter` | `geom_line(aes(group = design))` under `geom_point()` |
| Table as numbers + display rule | `tables.NumTable(data, cols).display()` | `stif_ci()`, `stif_count()`, ... in `tables/_stif_tables.R`, then `tinytable::tt(out)` |
| Table to Markdown | `assets.md_table(df)` | `knitr::kable(df, "pipe")` |
| Render the report source (Typst) | `quarto render report.qmd` | `quarto::quarto_render("report.qmd")` |
| Slider play button | `ui.input_slider(..., animate=ui.AnimationOptions(interval=5000, loop=True))` | `sliderInput(..., animate = animationOptions(5000, loop = TRUE))` |

## v1.4 (2026-11-23): forecasts by region, Moran's I by region, a-la-carte reports, hang watchdog

| Step | Python (this project) | R |
|---|---|---|
| 2024 STI value per region (D-45) | `sti_forecast.ml_forecasts(state, regions)`: `forecast.rolling_forecast(pool, spec, m)` for Ridge, LASSO, elastic net; `forecast.choose_model` | `purrr::map(models, ~ rolling_forecast(pool, spec, .x))`; `which.min(rmse)` with the 2% tie rule |
| Winner's interval on the rate scale | `np.expm1(pred_log + q)`, q the size-bin residual quantiles | `expm1(pred + quantile(resid[bin == q], c(.025, .975)))` |
| Regional band (comonotone) | `np.average(rate_lwr / base, weights=pw)` | `weighted.mean(rate_lwr / base, pw)` |
| Error bar on a log axis | plotly `error_y=dict(array=hi - w, arrayminus=w - lo)`; matplotlib `ax.vlines(x, lo, hi)` | `geom_linerange(aes(ymin = lo, ymax = hi)) + scale_y_log10()` |
| Moran's I within a region (D-47) | `spatial.weight_matrix(region_fips, edges)` then `spatial.morans_i(z, W, 499)` | `nb2listw(subset(nb, region == r), style = "W", zero.policy = TRUE)`; `moran.mc(z, lw, 499)` |
| Local Moran within regions | `spatial.local_morans` per region, rows bound | `purrr::map_dfr(regions, ~ localmoran_perm(...))` |
| Report sections a la carte (D-46) | `reports.index_report(..., sections=[...])`: `if "trends" in sections:` | Quarto `params$sections`; chunks with `#| eval: !expr "trends" %in% params$sections` |
| Work off the event loop | `await asyncio.to_thread(fn)` inside an `async def` download | `promises::future_promise(fn())` in `downloadHandler` |
| Progress heartbeat / hang check (D-48) | `watchdog.beat(step)`; `watchdog.stalled(session, 30)`; `sys._current_frames()` for the stack | write a heartbeat file from the future; `later::later()` polls its mtime; `sys.calls()` |
| Context carried into a thread | `contextvars.ContextVar` (copied by `asyncio.to_thread`) | `future::future(globals = list(job = job))` |

## v1.5 (2026-11-24): Index OLS (D-50; archived in `stif/archive/index_ols`, D-85)

| Step | Python (this project) | R |
|---|---|---|
| Regional series as a lookup | `index_ols.series_store(ri)`: `{(region, measure): Series by year}` | `split(ri$w_bar, list(ri$region, ri$disease))` or `tidyr::pivot_wider` |
| Model frame for a window | `design_frame(...)`: `reindex(years)`, drop empty regressors, `dropna()` | `subset(df, year %in% a:b)`; `na.omit()` |
| Lag from the full series | `series.reindex(years - 1)` | `dplyr::lag(hiv)` before filtering the window |
| Centred interaction | `(h - h.mean()) * (z - z.mean())` | `I((h - mean(h)) * (z - mean(z)))` in the formula |
| OLS, SE, t, p | `np.linalg.solve(X'X, X'y)`, `s2 * inv(X'X)`, `stats.t.sf` | `summary(lm(y ~ g + c + s))$coefficients` |
| F of the slopes | `b_S' inv(V_SS) b_S / k`, `stats.f.sf(F, k, n - p)` | `summary(fit)$fstatistic`; `car::linearHypothesis` |
| Durbin-Watson | `sum(diff(e)**2) / sum(e**2)` | `lmtest::dwtest(fit)$statistic` |
| Max VIF | `max(diag(inv(np.corrcoef(Z, rowvar=False))))` | `max(car::vif(fit))` |
| Pool over imputations | `imputation.rubin(Q, U, n - p)`; `ols_tools.d1_test(Q, U, n - p)` | `mice::pool(fits)`; `mice::D1(fit, null_fit)` (no df cap) |
| Stars in a table cell | `tables.fmt_coefse(est, se, p)` | `stif_coefse(est, se, p)` in `tables/_stif_tables.R`; or `modelsummary(stars = c("*" = .1, "**" = .05, "***" = .01))` |
| Table to LaTeX / Markdown / PNG | `ols_tools.export_latex / export_markdown / export_png` | `tinytable::save_tt(tt(out), "t.tex")`; `knitr::kable(out, "pipe")`; `save_tt(..., "t.png")` |
| Point diameter ∝ population | plotly `marker.sizemode="diameter"`; matplotlib `s = d**2` | `scale_radius(limits = c(0, max(pop)))` |

## v1.5 (2026-11-25): Index OLS, prevalence lag in the diagnoses model (D-52)

| Step | Python (this project) | R |
|---|---|---|
| Switch on a frozen config | `OLSConfig(..., diag_prev_lag=True)`; `dataclasses.replace(o, diag_prev_lag=False)` | `modifyList(o, list(diag_prev_lag = TRUE))` |
| Which designs take the lag | `index_ols.has_prev_lag(o, family, hiv)` | `isTRUE(o$diag_prev_lag) && family == "own" && hiv == "hiv_diagnoses"` |
| Another series' lag, full series | `store[(region, "hiv_prevalence")].reindex(years - 1)` | `series_get(ri, region, "hiv_prevalence", yrs - 1)`; or `dplyr::lag(prev)` before the window filter |
| The model | `ols(y, [1, G, C, S, P(t-1)])` | `lm(diag ~ gonorrhea + chlamydia + syphilis + prev_lag, data = fr)` |
| Record key only when on (hash-stable) | `{**({"k": v} if on else {})}` | `c(block, if (on) list(k = v))` |

## v1.5 (2026-11-25): Pooled OLS by region (D-53)

| Step | Python (this project) | R |
|---|---|---|
| The main regression's county-years in a window | `pooled_ols.panel(res, wide, hiv, sti, region, (a, b))` | `subset(get_panel(...), year >= a & year <= b)` |
| WLS with an intercept, CR2 for every coefficient | `inference.cr2_design(np.column_stack([1, x]), y, w, fips)` | `clubSandwich::coef_test(lm(y ~ x, weights = w), vcov = "CR2", cluster = fips, test = "Satterthwaite")` |
| Within / between decomposition of a pooled slope | `inference.demean(x, year, w)`; year means by `groupby("year")` | `plm::plm(y ~ x, model = "within", effect = "time")` vs `model = "between", effect = "time"` (weights aside) |
| Swap in one imputation's columns | `wide.drop(columns=HIV).merge(county_hiv_m.pivot_table(...), on=["fips", "year"])` | `merge(wide[, !names(wide) %in% HIV], tidyr::pivot_wider(ch_m, names_from = disease, values_from = w))` |
| Pooled scatter with each fit (D-54) | `figures.pooled_scatter_fig(pres, hiv)`; `pdf_figures.pooled_scatter(pres, hiv, fmt="svg")` | `ggplot(pts, aes(x, y)) + geom_point() + geom_abline(aes(intercept = a, slope = b)) + facet_grid(sti ~ region, scales = "free")`; `ggsave(..., device = "svg")` |
| A figure as PNG / SVG / PDF bytes | `fig.savefig(buf, format="svg")` | `ggsave(file, plot, device = "svg")` |

## v1.5 (2026-11-25): CR2 default and the bootstrap bubble (D-55)

| Step | Python (this project) | R |
|---|---|---|
| Note shown while an option is selected | `ui.panel_conditional("input.inference !== 'CR2'", ui.div(note, class_="stif-bubble"))` | `conditionalPanel("input.inference !== 'CR2'", div(class = "stif-bubble", note))` |
| One spelling per option, others refused | `IndexConfig.__post_init__`: `{m.lower(): m for m in INFERENCE_METHODS}.get(x.lower())` | `match.arg(toupper(x), c("WCB", "CR2", "PLACEBO"))` |

## v1.5 (2026-11-26): the release number and the hash stamp (D-56)

| Step | Python (this project) | R |
|---|---|---|
| Hash a record with a frozen version stamp | `reports.record_hash(rec)`: drop `NOT_HASHED`, `core["app_version"] = rec.get("hash_version", rec["app_version"])`, `hashlib.sha256(json.dumps(core, sort_keys=True, default=str).encode()).hexdigest()[:12]` | `core <- rec[setdiff(names(rec), NOT_HASHED)]`; `core$app_version <- rec$hash_version %\|\|% rec$app_version`; `substr(digest::digest(json_py, algo = "sha256", serialize = FALSE), 1, 12)` (`json_py`: Python's sorted-key JSON bytes; jsonlite does not reproduce them exactly) |
| Read the project's version | `tomllib.loads(Path("pyproject.toml").read_text())["project"]["version"]` | `desc::desc_get_version()` (DESCRIPTION file) |

## v1.5.5 (2026-11-27): base-year index maps in the report (D-57)

| Step | Python (this project) | R |
|---|---|---|
| One static map per measure, all in the base year, one row of panels | `pdf_figures.index_map(res, [(j, cfg.base_year, title) for j in measures])`: `plt.subplots(1, len(panels))`, `PolyCollection` per county, colour from `LinearSegmentedColormap.from_list(region, REGION_RAMPS[region])` scaled to the region's min and 95th percentile | `purrr::map(measures, ~ ggplot(polys) + geom_polygon(aes(fill = shade)) + coord_quickmap() + theme_void())` with `colorRampPalette(REGION_RAMPS[[r]])`, then `patchwork::wrap_plots(nrow = 1)` |
| Drop a phrase from a note unless a panel needs it | `any(j in HIV_MEASURES for j, _, _ in panels)` | `any(purrr::map_chr(panels, "disease") %in% HIV_MEASURES)` |

## v1.5.6 (2026-11-27): restore a run from its configuration hash (D-58)

| Step | Python (this project) | R |
|---|---|---|
| Find the hash in pasted text | `re.findall(r"(?<![0-9a-f])[0-9a-f]{12}(?![0-9a-f])", text.lower())` | `regmatches(x, gregexpr("(?<![0-9a-f])[0-9a-f]{12}(?![0-9a-f])", tolower(x), perl = TRUE))` |
| Read every archived record with that hash | `restore.find_record(h)`: `reports/*{h}*.json`, `report_log.jsonl`, `zipfile.ZipFile(z).read(".../config.json")` | `jsonlite::read_json()`, `jsonlite::stream_in(file("reports/report_log.jsonl"))`, `jsonlite::fromJSON(unz(z, ".../config.json"))` |
| Record back to settings | `restore.index_settings(rec)`: `{c["fips"]: r for r, v in rec["regional_assignments"].items() for c in v["counties"]}` | `stack(lapply(rec$regional_assignments, \(v) purrr::map_chr(v$counties, "fips")))` |
| Fill in a control from the server | `ui.update_numeric("base_year", value=2010)` (inside the tab's module) | `updateNumericInput(session, "base_year", value = 2010)` |
| Use a restored value once, when the state arrives | `pending.set((state, value))`; in the effect that re-derives the control: `if pending()[0] == state(): value = ...; pending.set(None)` | `pending <- reactiveVal(NULL)`; `observeEvent(input$state, { p <- isolate(pending()); if (identical(p$state, input$state)) {...; pending(NULL)} })` |
| Which hashed fields differ | `restore.differences(old, new)` | `names(Filter(Negate(identity), purrr::map2_lgl(old[k], new[k], identical)))` |

## v1.6.0 (2026-11-27): data fingerprinted by content (D-59); two-way fixed effects (D-60)

| Step | Python (this project) | R |
|---|---|---|
| Fingerprint a data file | `"sha256:" + hashlib.sha256(Path(p).read_bytes()).hexdigest()` (`data.data_versions`) | `paste0("sha256:", digest::digest(file = p, algo = "sha256"))` |
| Two-way residual maker, unbalanced and weighted | `inference.twoway_resid(m, county, year, w)`: county-demean, then remove the fit on the county-demeaned year dummies | `resid(lm(m ~ factor(county) + factor(year), weights = w))` |
| Two-way slope and CR2 | `inference.ols_summary(d, county_fe=True)`, `inference.cr2_inference(d, county_fe=True)` | `fit <- lm(y ~ x + factor(year) + factor(county), weights = w)`; `clubSandwich::coef_test(fit, vcov = vcovCR(fit, cluster = county, type = "CR2", target = 1 / w, inverse_var = FALSE), test = "Satterthwaite", coefs = "x")` (unweighted: `vcov = "CR2"`) |
| Two-way wild cluster bootstrap | `inference.wcb_inference(d, B, rng, county_fe=True)`: the closed form with the two-way residual maker | `fwildclusterboot::boottest(fixest::feols(y ~ x | county + year, weights = ~w), param = "x", clustid = "county", type = "webb")` (its own random stream) |
| The two-way table | `sti_index.table2_num(res, "results_twfe")` | `table2(results_twfe, main_sample)` in the R reproduction script |

## v1.7.0 (2026-12-13): the user manual's build provenance (D-77)

| Step | Python (this project) | R |
|---|---|---|
| Fingerprint a module's code | `build_manual.code_fingerprints()`: SHA-256 of `ast.dump` of the syntax tree without docstrings | `digest::digest(deparse(parse(f, keep.source = FALSE)), algo = "sha256")` (comments and layout dropped) |
| What a cache was built from | `build_manual.provenance()`: code, uv.lock, data files, settings | `list(code = ..., dependencies = digest::digest(file = "renv.lock", algo = "sha256"), data = ..., settings = ...)` |
| Refuse a stale cache | `build_manual.load_cache()` with `build_manual.stale(built, now)` | `if (length(stale(c$provenance, provenance()))) stop(...)`; the `targets` package does this for a whole pipeline |

## v1.7.1 (2026-12-17): manual wording after the methodological audit (D-78)

| Step | Python (this project) | R |
|---|---|---|
| Holm count over the designs | `build_manual.facts`: step-down loop over sorted p, `p_(i) <= 0.05 / (m - i)` | `sum(p.adjust(p, method = "holm") < 0.05)` |
| Funnel outliers expected by chance, given publication | `fig_start.chance_outside(rate0, pop)` | `sum(sapply(mu, \(m) { k <- 0:qpois(1 - 1e-12, m); p <- dpois(k, m); sum(p * out * shown) / sum(p * shown) }))` |

## v1.7.2 (2026-12-17): the manual names its data release (D-79)

| Step | Python (this project) | R |
|---|---|---|
| Is the local data the published release? | `build_manual.release_label()`: SHA-256 of every file in the release manifest | `all(mapply(\(f, h) digest::digest(file = file.path("data", f), algo = "sha256") == h, names(m$files), sapply(m$files, `[[`, "sha256")))` |

## v1.7.3 (2026-12-17): df beside every interval; CR2 coverage on the real designs (D-80)

| Step | Python (this project) | R |
|---|---|---|
| df and lambda beside Table 2 | `sti_index.table2_df_num(res)` | `tidyr::pivot_wider(res, id_cols = c(hiv, region), names_from = sti, values_from = c(df, mi_lambda))` |
| The county that dominates a design | `fig_wrapup.dominant_county(res, region, hiv, sti)` | `d |> group_by(year) |> mutate(xd = x - mean(x)) |> group_by(county) |> summarise(s = sum(xd^2)) |> mutate(share = s / sum(s))` |
| CR2 coverage by simulation | `scripts/audit_cr2_coverage.py` (design fixed, one matrix product per replicate) | `replicate(R, clubSandwich::coef_test(lm(y_sim ~ x + factor(year)), vcov = "CR2", test = "Satterthwaite"))` |

## v1.7.5 (2026-12-17): residual audit notes (D-83)

| Step | Python (this project) | R |
|---|---|---|
| Pool indexes: analysis first, then average | `compute_mi`: `county_index` per completed panel, `np.nanmean` over the stack | `purrr::map_dfr(1:M, ~ county_index(complete(rates, draws, .x))) \|> dplyr::summarise(w = mean(w), .by = c(fips, disease, year))` |
| Between-imputation variance share | `rubin()`: `lam = (1 + 1/M) * B / T` | `mice::pool(fit)$pooled$lambda` |

## v1.7.4 (2026-12-17): imputation model checks and fix (D-81, D-82)

| Step | Python (this project) | R |
|---|---|---|
| Did the IRLS converge? | `imputation.nb_irls(..., info=d)`; `d["converged"]`, `d["iterations"]` | `f <- glm(...); f$converged; f$iter` |
| Separated published zeros | `imputation.separated_rows(Z, pos)` (an LP, repeated) | `lpSolve::lp("max", ...)` on the same LP with `b = b_plus - b_minus`; for year effects alone: `names(which(tapply(y > 0, year, sum) == 0))` |
| Warnings for flagged models | `sti_index.mi_warnings(res)` | `subset(diagnostics, fits_unconverged > 0 \| v_indefinite > 0)` |
| Leave separated zeros out (D-82) | `impute_frame`: `separated_rows`, then `_design` again | `d <- d[!separated, ]` before `glm` |
| Newton fallback (D-82) | `nb_irls` -> `_nb_newton` when Fisher scoring fails | `glm2::glm2(..., family = MASS::negative.binomial(1 / alpha))` |
| Year effects need positives (D-82) | `_design`: `n_pos >= p` | `if (sum(status != "zero") >= p) factor(year) else scale(year)` |

## v1.7.6 (2026-12-17): convergence wording (D-84)

| Step | Python (this project) | R |
|---|---|---|
| Description claims no more than was tested | `test_convergence_wording_claims_no_more_than_was_tested`: joins split string literals, then `assert phrase not in text` | `testthat::expect_false(grepl("without bound", gsub('"\\s*\\n\\s*"', "", txt), fixed = FALSE))` |
| Is the design full rank? (the condition for strict concavity) | `np.linalg.matrix_rank(Z) == Z.shape[1]` | `qr(Z)$rank == ncol(Z)` |

## v1.8.0 (2026-12-18): Index LASSO (D-85)

| Step | Python (this project) | R |
|---|---|---|
| Lags of a yearly series | `index_lasso.lag_frame(store, r, target, terms)` (by calendar year, so gaps stay gaps) | `embed(w, 4)`, or `w[as.character(yrs - k)]` on a vector named by year |
| Exact LASSO path | `index_lasso.lasso_path(G, c, max_active)` | `lars::lars(X, y, type = "lasso", normalize = FALSE)` |
| Penalty by AICc | `index_lasso.lasso_aicc(y, X)` | no standard function; `lasso_aicc()` in the generated script |
| OLS on the selected lags | `ols_tools.ols(y, X, True)` | `summary(lm(y ~ X[, keep]))` |
| STI lags jointly zero | `fit_target(...)["fit"]["F_sti"]` | `anova(lm(y ~ hiv_lags), lm(y ~ hiv_lags + sti_lags))` |
| Serial correlation in the residuals | `index_lasso.bg_test(e, X, years)` | `lmtest::bgtest(fit, order = 1)` |
| Rolling origin | `index_lasso.rolling_origin(stores, r, target, stis)` | `for (t in test_years) { past <- subset(d, year < t); ... }` |
| ACF and PACF | `index_lasso.acf(x, K)`, `index_lasso.pacf(r)` | `acf(x, K)`, `pacf(x, K)` |
| Lags kept across imputations | `select_lags`: share of panels with a non-zero coefficient >= 0.5 | `rowMeans(sapply(panels, keep)) >= 0.5` |

## v1.9.0 (2026-12-19): suggested regions (D-86)

| Step | Python (this project) | R |
|---|---|---|
| Which counties touch | `region_suggest.county_graph(fips)` (queen adjacency from `geo/adjacency.parquet`; cut-off parts linked to the nearest county) | `spdep::poly2nb(shp, queen = TRUE)`; `spdep::n.comp.nb(nb)$nc` counts the separate parts |
| A county's level | `region_suggest.levels(rates)`: mean of `log1p(rate)` minus the state mean of that year | `rowMeans(sweep(log1p(Y), 2, colMeans(log1p(Y), na.rm = TRUE)), na.rm = TRUE)` |
| Cost of joining two groups | `ward_cost(na, sa, nb, sb)`: `na * nb / (na + nb) * (mean_a - mean_b)^2` | the same line; `hclust(d, "ward.D2")` uses it without the map |
| Contiguous regions | `region_suggest.partition(L, nbr, k, m)` | `rgeoda::schc(k, queen_w, L, "ward")` (no minimum size); `suggest_regions()` in the generated script |
| Lower the minimum when 5 leaves one region | `region_suggest.suggest()`: `partition(v, nbr, k, 5)`, then `partition(v, nbr, k, 3)` | `lab <- suggestion_merge(L, N, 5, 4); if (length(unique(lab)) < 2) lab <- suggestion_merge(L, N, 3, 4)` |
| Share of variance between regions | `region_suggest.between_share(L, lab)` | `summary(lm(L ~ factor(region)))$r.squared` |
| Suggest, then compute | `pipeline.suggested_index_config(state, RegionSource("chlamydia", (2008, 2023)))` | `suggest_regions()` then `assignment <- split(fips, region)` |

## Planner (2026-12-28, D-88)

| Step | Python (this project) | R |
|---|---|---|
| Ask a local model for settings in a fixed shape | `planner.ask(question)`: two or three POSTs to Ollama's `/api/chat` with a JSON schema in `format` | `ellmer::chat_ollama(model = "qwen3.5")$chat_structured(question, type = settings_type)` |
| Drop what the question does not say | `planner.grounded(question, reply)`: each value needs its own words in it (`planner.NAMED`) | `purrr::keep(reply, \(v) stringr::str_detect(question, cue))` |
| Settings over the app's defaults | `planner.build(question, reply)`; `reply.get("base_year", DEFAULT_BASE_YEAR)` | `modifyList(default_config, reply)` |
| Ask DuckDB about the published numbers (D-89) | `query.run(Query("hiv_diagnoses", (2018,), states=("WI",)))`; `query.sql(q)` is the statement | `DBI::dbGetQuery(DBI::dbConnect(duckdb::duckdb()), sql)` |
| Rank with withheld counts (D-89) | `rank_best = 1 + (SELECT count(*) FROM m x WHERE x.id <> m.id AND x.lo > m.hi)`; `rank_worst` with `x.hi > m.lo` | `sapply(seq_along(lo), \(i) 1 + sum(lo[-i] > hi[i], na.rm = TRUE))`; `1 + sum(hi[-i] > lo[i], na.rm = TRUE)` |
| Run a report and read figures from it (D-90) | `extract.answer([command], Target("slope", ("R2",)))`: `subprocess` with a list, then `pd.read_csv` on the report's tables | `system2("Rscript", args)`; `readr::read_csv("tables/tab03-....csv")` |
| Build several reports at once (D-91) | `asyncio.gather` over `asyncio.create_subprocess_exec`, with `asyncio.Semaphore(4)` | `future::plan(multisession, workers = 4)`; `future.apply::future_lapply(jobs, build_report)` |
| Join map images (D-91) | `PIL.Image.new(...)`, `page.paste(map, (x, y))` | `magick::image_append(magick::image_read(files), stack = TRUE)` |
| Score a model on the question set | `scripts/eval_planner.py`: same configuration as the correct settings give | `mean(purrr::map2_lgl(plans, truth, identical))` |
