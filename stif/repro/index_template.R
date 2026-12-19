#@@HEADER@@
#
# Reproduces the STI Index report: county and regional indexes, Tables 1-3, the 24 HIV-on-STI regressions with CR2
# and wild-cluster-bootstrap inference, robustness checks, the 2024 cross-section, the 2024 STI forecast and its
# back-test (Table A1), the index-performance check and the report's figures.
#
# Inputs : the parquet files in DATA_DIR (parquet_data/ inside this script's folder or beside it).
# Outputs: CSV tables and PNG figures in OUT_DIR.
# Needs  : R >= 4.1, arrow (or nanoparquet) to read parquet, ggplot2 and jsonlite for the figures.
#
# Written in base R so every step is visible; the comments give the formula each function computes. Bootstrap and
# placebo draws use R's random numbers (set.seed(CONFIG$seed)), so those p-values match the app in distribution only.

options(stringsAsFactors = FALSE, warn = 1)

# ---------------------------------------------------------------------------------------------------------------------
# 0. Configuration (written by Shiny-HIV from the report's configuration record; edit to explore other choices)
# ---------------------------------------------------------------------------------------------------------------------
#@@CONFIG@@

script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}
HERE <- script_dir()
DATA_DIR <- Sys.getenv("STIF_DATA_DIR", "")
if (!nzchar(DATA_DIR)) {                  # parquet_data/ inside this script's folder, else beside it
  cand <- file.path(c(HERE, dirname(HERE)), "parquet_data")
  DATA_DIR <- if (any(dir.exists(cand))) cand[dir.exists(cand)][1] else cand[1]
}
OUT_DIR <- Sys.getenv("STIF_OUT_DIR", file.path(HERE, paste0("output_index_", CONFIG$state, "_R")))
HIV <- c("hiv_diagnoses", "hiv_prevalence")
STIS <- c("chlamydia", "gonorrhea", "syphilis")
MEASURES <- c("chlamydia", "gonorrhea", "syphilis", "hiv_diagnoses", "hiv_prevalence")
LABEL <- c(chlamydia = "Chlamydia", gonorrhea = "Gonorrhea", syphilis = "Syphilis (P&S)",
           hiv_diagnoses = "HIV diagnoses", hiv_prevalence = "HIV prevalence")
R2_LABEL <- c(chlamydia = "R² chl.", gonorrhea = "R² gon.", syphilis = "R² syph.")
WEBB <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
MIN_CLUSTERS <- 3                   # cluster-robust inference needs at least three counties
REGIONS <- Filter(function(r) length(CONFIG$assignment[[r]]) > 0, c("R1", "R2", "R3", "R4"))
REGION_OF <- unlist(lapply(REGIONS, function(r) setNames(rep(r, length(CONFIG$assignment[[r]])),
                                                         CONFIG$assignment[[r]])))
COLORS <- c(R1 = "#44aa99", R2 = "#eda100", R3 = "#2a78d6", R4 = "#aa3377")

region_label <- function(r) {
  n <- CONFIG$region_names[[r]]
  if (!is.null(n) && nzchar(n) && n != r) paste(r, n) else r
}

# ---------------------------------------------------------------------------------------------------------------------
# 1. Data: the AtlasPlus panel, denominators and the suppression mode
# ---------------------------------------------------------------------------------------------------------------------
read_pq <- function(path) {
  d <- if (exists("stif_read_parquet", mode = "function")) stif_read_parquet(path)
       else if (requireNamespace("arrow", quietly = TRUE)) arrow::read_parquet(path)
       else if (requireNamespace("nanoparquet", quietly = TRUE)) nanoparquet::read_parquet(path)
       else stop("Install the 'arrow' package (install.packages('arrow')) to read the parquet files.")
  d <- as.data.frame(d)
  for (c in names(d)) if (is.factor(d[[c]])) d[[c]] <- as.character(d[[c]])
  d
}

check_inputs <- function() {
  for (rel in names(CONFIG$data_md5)) {
    p <- file.path(DATA_DIR, rel)
    if (!file.exists(p)) stop("Missing ", p, ". Unzip parquet_data.zip beside this script's folder or set STIF_DATA_DIR.")
    if (unname(tools::md5sum(p)) != CONFIG$data_md5[[rel]])
      message("WARNING: ", rel, " differs from the file the report used (md5); results may differ.")
  }
}

lag_prev <- function(x, g) ave(x, g, FUN = function(v) c(NA, head(v, -1)))   # previous row within group

load_rates <- function() {
  panel <- read_pq(file.path(DATA_DIR, "atlas", "atlas_county_panel.parquet"))
  pop <- read_pq(file.path(DATA_DIR, "population", "county_population.parquet"))
  panel$year <- as.integer(panel$year)
  pop$year <- as.integer(pop$year)
  tot <- setNames(pop[pop$source == "atlas_total", c("fips", "year", "population")], c("fips", "year", "pop_total"))
  p13 <- setNames(pop[pop$source == "atlas_13plus", c("fips", "year", "population")], c("fips", "year", "pop13"))
  den <- merge(tot, p13, by = c("fips", "year"), all = TRUE)
  df <- merge(panel[panel$state == CONFIG$state, ], den, by = c("fips", "year"), all.x = TRUE)
  df$population <- ifelse(df$disease %in% HIV, df$pop13, df$pop_total)
  df$rate_used <- as.numeric(df$rate)
  df$is_bound <- FALSE
  if (CONFIG$mode != "exclude") {
    k <- CONFIG$suppression_cases
    m <- df$obs_status == "suppressed" & df$disease %in% HIV & is.na(df$rate) & !is.na(df$pop13) & df$pop13 > 0
    df$rate_used[m] <- k / df$pop13[m] * 1e5
    df$is_bound[m] <- TRUE
  }
  df <- df[df$disease %in% MEASURES, ]
  hiv <- df$disease %in% HIV
  df <- df[(hiv & df$year >= 2008 & df$year <= 2024) | (!hiv & df$year >= 2000 & df$year <= 2023), ]
  out <- data.frame(fips = df$fips, county = df$county, disease = df$disease, year = df$year, rate = df$rate_used,
                    cases = df$cases, obs_status = df$obs_status, is_bound = df$is_bound,
                    population = df$population, rate_lwr = NA_real_, rate_upr = NA_real_, is_estimate = FALSE)
  list(rates = out, pop = pop[pop$state == CONFIG$state, ])
}

# ---------------------------------------------------------------------------------------------------------------------
# 1b. Suggested regions (the app's stif/region_suggest.py; Methods M12; D-86): run when the app suggested the regions
# ---------------------------------------------------------------------------------------------------------------------
suggestion_rates <- function() {
  # County x year rates of the measure in the selection window. A suppressed HIV count (1 to 4 cases) enters at
  # suppressed_cases over the 13+ population, whatever the report's own suppression mode; never as zero.
  g <- CONFIG$region_suggestion
  d <- read_pq(file.path(DATA_DIR, "atlas", "atlas_county_panel.parquet"))
  d$year <- as.integer(d$year)
  d <- d[d$disease == g$metric & d$year >= g$years[1] & d$year <= g$years[2] & d$fips %in% g$counties, ]
  d$rate <- as.numeric(d$rate)
  if (g$metric %in% HIV) {
    pop <- read_pq(file.path(DATA_DIR, "population", "county_population.parquet"))
    pop <- pop[pop$source == "atlas_13plus", ]
    p13 <- pop$population[match(paste(d$fips, d$year), paste(pop$fips, as.integer(pop$year)))]
    m <- d$obs_status == "suppressed" & is.na(d$rate) & !is.na(p13) & p13 > 0
    d$rate[m] <- g$suppressed_cases / p13[m] * 1e5
  }
  yrs <- sort(unique(d$year[!is.na(d$rate)]))
  Y <- matrix(NA_real_, length(g$counties), length(yrs), dimnames = list(g$counties, yrs))
  d <- d[!is.na(d$rate), ]
  Y[cbind(match(d$fips, g$counties), match(d$year, yrs))] <- d$rate
  Y
}

suggestion_graph <- function(fips) {
  # Neighbours by position (shared border or corner); pieces with no land border between them are joined by the
  # shortest centroid distance.
  adj <- read_pq(file.path(DATA_DIR, "geo", "adjacency.parquet"))
  a <- match(adj$fips, fips); b <- match(adj$nbr, fips)
  ok <- !is.na(a) & !is.na(b) & a != b
  N <- matrix(FALSE, length(fips), length(fips))
  N[cbind(a[ok], b[ok])] <- TRUE
  N <- N | t(N)
  pieces <- function() {
    out <- integer(length(fips)); c <- 0L
    for (s in seq_along(fips)) if (out[s] == 0L) {
      c <- c + 1L; out[s] <- c; stack <- s
      while (length(stack)) {
        v <- which(N[stack[1], ] & out == 0L); stack <- c(stack[-1], v); out[v] <- c
      }
    }
    out
  }
  comp <- pieces()
  if (max(comp) > 1L) {
    info <- read_pq(file.path(DATA_DIR, "geo", "county_info.parquet"))
    i <- match(fips, info$fips)
    lon <- info$lon[i] * pi / 180; lat <- info$lat[i] * pi / 180
    h <- sin(outer(lat, lat, "-") / 2)^2 + outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
    D <- asin(sqrt(pmin(pmax(h, 0), 1)))
    D[!is.finite(D)] <- 1e9
    while (max(comp) > 1L) {
      E <- ifelse(outer(comp, comp, "!="), D, Inf)
      w <- which(E == min(E), arr.ind = TRUE)
      w <- w[order(w[, 1], w[, 2]), , drop = FALSE][1, ]
      N[w[1], w[2]] <- N[w[2], w[1]] <- TRUE
      comp <- pieces()
    }
  }
  N
}

suggest_regions <- function() {
  # One row per county: level, suggested region, region used. Level: mean over the window of log1p(rate) minus the
  # state mean that year. Regions: adjacent groups joined at the lowest Ward cost n_a n_b / (n_a + n_b) (gap of the
  # means)^2, first pairs with a group under the minimum, then any pair until max_regions are left; R1 has the highest
  # mean level. The minimum is min_counties_first; when that leaves one region and the app lowered it, min_counties.
  g <- CONFIG$region_suggestion
  z <- log1p(suggestion_rates())
  dev <- sweep(z, 2, colMeans(z, na.rm = TRUE))
  level <- rowMeans(dev, na.rm = TRUE)
  level[rowMeans(!is.na(dev)) < g$min_share] <- NA
  level[!is.finite(level)] <- NA
  use <- which(!is.na(level))
  L <- unname(level[use]); N <- suggestion_graph(g$counties[use])
  lab <- suggestion_merge(L, N, g$min_counties_first, g$max_regions)
  if (length(unique(lab)) < 2 && g$min_counties < g$min_counties_first)
    lab <- suggestion_merge(L, N, g$min_counties, g$max_regions)
  ids <- sort(unique(lab))
  ids <- ids[order(-sapply(ids, function(c) mean(L[lab == c])), ids)]
  sug <- rep("", length(g$counties))
  sug[use] <- paste0("R", match(lab, ids))
  used <- unname(REGION_OF[g$counties]); used[is.na(used)] <- ""
  data.frame(fips = g$counties, level = unname(level), suggested = sug, used = used)
}

suggestion_merge <- function(L, N, min_counties, max_regions) {
  # The group of each county after merging with this minimum size
  lab <- seq_along(L); n <- rep(1, length(L)); s <- L; alive <- rep(TRUE, length(L))
  cost <- function(a, b) n[a] * n[b] / (n[a] + n[b]) * (s[a] / n[a] - s[b] / n[b])^2
  e <- which(N & upper.tri(N), arr.ind = TRUE)
  C <- matrix(Inf, length(L), length(L))                     # cost of each adjacent pair, a < b
  for (i in seq_len(nrow(e))) C[e[i, 1], e[i, 2]] <- cost(e[i, 1], e[i, 2])
  while (any(is.finite(C))) {
    small <- alive & n < min_counties
    if (!any(small) && sum(alive) <= max_regions) break
    P <- C
    if (any(small)) P[!outer(small, small, "|")] <- Inf
    if (!any(is.finite(P))) break
    w <- which(P == min(P), arr.ind = TRUE)
    w <- w[order(w[, 1], w[, 2]), , drop = FALSE][1, ]         # ties: the lowest positions
    a <- w[1]; b <- w[2]
    lab[lab == b] <- a
    n[a] <- n[a] + n[b]; s[a] <- s[a] + s[b]; alive[b] <- FALSE
    N[a, ] <- N[a, ] | N[b, ]; N[, a] <- N[a, ]
    N[b, ] <- FALSE; N[, b] <- FALSE; N[a, a] <- FALSE
    C[b, ] <- Inf; C[, b] <- Inf
    for (c in which(N[a, ])) C[min(a, c), max(a, c)] <- cost(min(a, c), max(a, c))
  }
  lab
}

write_region_suggestion <- function() {
  g <- CONFIG$region_suggestion
  t <- suggest_regions()
  write.csv(t, file.path(OUT_DIR, "region_suggestion.csv"), row.names = FALSE, na = "")
  w <- c(g$exploratory, if (nzchar(g$hiv_warning)) c(g$hiv_warning, paste(
    "This applies to results_cr2.csv, results_wcb.csv, table2_regressions.csv, robustness.csv, cross_section.csv and",
    "fig_coefficients.png. The two-way results are in results_twfe.csv and table2_twfe.csv.", g$hiv_pooled,
    "(pooled_ols_*.csv, fig_pooled_ols_*.png)")))
  writeLines(paste(w, collapse = "\n\n"), file.path(OUT_DIR, "WARNINGS.txt"))
  message(sprintf("Suggested regions drawn again from %s, %d-%d: %d counties differ from the regions used%s", g$metric,
                  as.integer(g$years[1]), as.integer(g$years[2]), sum(t$suggested != t$used),
                  if (isTRUE(g$modified)) " (they were changed by hand)." else "."))
  message(paste(w, collapse = "\n"))
}

# The one-line caution printed on the year-effects and pooled OLS figures when the regions were drawn on HIV rates
hiv_subtitle <- function() {
  x <- CONFIG$region_suggestion$hiv_short
  if (is.null(x) || !nzchar(x)) NULL else x
}

forecast_sti_2024 <- function(rates) {
  # Per STI, pooled over the state's counties: OLS rate_t = a + b rate_{t-1} on 2015-2023, predicted for 2024 from
  # 2023 with a 95% prediction interval, floored at zero.
  rows <- list()
  for (j in STIS) {
    d <- rates[rates$disease == j, ]
    d <- d[order(d$fips, d$year), ]
    d$lag_rate <- lag_prev(d$rate, d$fips)
    fit <- d[d$year >= CONFIG$sti_forecast_fit_start & !is.na(d$rate) & !is.na(d$lag_rate), ]
    new <- d[d$year == 2023, ]
    if (nrow(fit) < 3 || nrow(new) == 0) next
    m <- lm(rate ~ lag_rate, data = fit)
    pr <- predict(m, newdata = data.frame(lag_rate = new$rate), interval = "prediction", level = 0.95)
    rows[[j]] <- data.frame(fips = new$fips, county = new$county, disease = j, year = 2024L,
                            rate = pmax(pr[, "fit"], 0), cases = NA_real_, obs_status = "estimate",
                            is_bound = FALSE, population = NA_real_, rate_lwr = pmax(pr[, "lwr"], 0),
                            rate_upr = pmax(pr[, "upr"], 0), is_estimate = TRUE)
  }
  do.call(rbind, rows)
}

read_sti_forecasts <- function(rates) {
  # The report's 2024 STI values when they were forecast region by region (Ridge / LASSO / elastic net, the model
  # with the lowest back-test error per region and STI): read from sti_forecasts_2024.csv, carried by this bundle.
  p <- file.path(HERE, "sti_forecasts_2024.csv")
  if (!file.exists(p)) stop("This report's 2024 STI values were forecast by region; sti_forecasts_2024.csv must sit ",
                            "beside the script (it comes in the reproduction bundle).", call. = FALSE)
  f <- read.csv(p, colClasses = c(fips = "character"))
  out <- data.frame(fips = f$fips, county = f$county, disease = f$disease, year = 2024L, rate = as.numeric(f$rate),
                    cases = NA_real_, obs_status = "estimate", is_bound = FALSE, population = NA_real_,
                    rate_lwr = as.numeric(f$rate_lwr), rate_upr = as.numeric(f$rate_upr), is_estimate = TRUE)
  out[, names(rates)]
}

pop_weights <- function(pop, source, year) {
  # Fixed county weights P_i: the chosen source and year (nearest year if absent); AtlasPlus-implied totals for any
  # county the source lacks.
  src <- pop[pop$source == source, ]
  if (!nrow(src)) src <- pop[pop$source == "atlas_total", ]
  yrs <- sort(unique(src$year))
  use <- yrs[which.min(abs(yrs - year))]
  w <- setNames(src$population[src$year == use], src$fips[src$year == use])
  fb <- pop[pop$source == "atlas_total", ]
  fy <- sort(unique(fb$year))
  fb <- fb[fb$year == fy[which.min(abs(fy - year))], ]
  fbw <- setNames(fb$population, fb$fips)
  miss <- sort(setdiff(names(fbw), names(w)))
  if (length(miss)) w <- c(w, fbw[miss])
  w
}

# ---------------------------------------------------------------------------------------------------------------------
# 2. Indexes: w_ijt = y_ijt / ybar_jR,b (own region's base-year mean), s_ijt = y_ijt / ybar_j,b (statewide base)
# ---------------------------------------------------------------------------------------------------------------------
wmean <- function(v, w = NULL) {
  ok <- !is.na(v) & (if (is.null(w)) TRUE else !is.na(w))
  if (!any(ok)) return(NA_real_)
  if (is.null(w)) mean(v[ok]) else sum(w[ok] * v[ok]) / sum(w[ok])
}

county_index <- function(rates, P) {
  b <- CONFIG$base_year
  br <- rates[rates$year == b, ]
  state_base <- sapply(split(seq_len(nrow(br)), br$disease), function(i)
    wmean(br$rate[i], if (is.null(P)) NULL else unname(P[br$fips[i]])))
  ci <- rates[rates$fips %in% names(REGION_OF), ]
  ci$region <- unname(REGION_OF[ci$fips])
  ci$pw <- if (is.null(P)) 1 else unname(P[ci$fips])
  bb <- ci[ci$year == b, ]
  key <- paste(bb$region, bb$disease)
  base <- sapply(split(seq_len(nrow(bb)), key), function(i)
    wmean(bb$rate[i], if (is.null(P)) NULL else bb$pw[i]))
  ci$base <- unname(base[paste(ci$region, ci$disease)])
  ci$base_state <- unname(state_base[ci$disease])
  ci$w <- ci$rate / ifelse(ci$base > 0, ci$base, NA)                  # a zero base leaves the index undefined
  ci$w_state <- ci$rate / ifelse(ci$base_state > 0, ci$base_state, NA)
  ci[order(ci$disease, ci$fips, ci$year), ]
}

region_index <- function(ci, P) {
  g <- split(seq_len(nrow(ci)), list(ci$region, ci$disease, ci$year), drop = TRUE)
  rows <- lapply(g, function(i) {
    pw <- if (is.null(P)) NULL else ci$pw[i]
    data.frame(region = ci$region[i[1]], disease = ci$disease[i[1]], year = ci$year[i[1]],
               w_bar = wmean(ci$w[i], pw), w_state_bar = wmean(ci$w_state[i], pw), n_obs = sum(!is.na(ci$w[i])),
               n_counties = length(i), n_bound = sum(ci$is_bound[i]), base = ci$base[i[1]],
               base_state = ci$base_state[i[1]], is_estimate = any(ci$is_estimate[i]))
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$region, out$disease, out$year), ]
  rownames(out) <- NULL
  out
}

index_wide <- function(ci) {
  # One row per county-year with a column of w per measure; county-years with no index at all are dropped.
  d <- ci[!is.na(ci$w), c("region", "fips", "county", "year", "disease", "w")]
  key <- paste(d$region, d$fips, d$county, d$year, sep = "\r")
  ids <- unique(d[, c("region", "fips", "county", "year")])
  ids <- ids[order(ids$region, ids$fips, ids$county, ids$year), ]
  ik <- paste(ids$region, ids$fips, ids$county, ids$year, sep = "\r")
  for (j in MEASURES[MEASURES %in% d$disease]) {
    s <- d[d$disease == j, ]
    ids[[j]] <- s$w[match(ik, paste(s$region, s$fips, s$county, s$year, sep = "\r"))]
  }
  rownames(ids) <- NULL
  ids
}

get_panel <- function(wide, region, hiv, sti, max_year, P) {
  if (!(hiv %in% names(wide)) || !(sti %in% names(wide))) return(data.frame())
  d <- wide[wide$region == region & wide$year <= max_year, ]
  d <- data.frame(geography = d$fips, county = d$county, year = d$year, y = d[[hiv]], x = d[[sti]])
  d <- d[complete.cases(d), ]
  d$w <- if (is.null(P)) rep(1, nrow(d)) else unname(P[d$geography])
  d <- d[!is.na(d$w), ]
  if (!is.null(P) && nrow(d)) d$w <- d$w / mean(d$w)      # weights normalised to mean 1 within the design
  rownames(d) <- NULL
  d
}

# ---------------------------------------------------------------------------------------------------------------------
# 3. Regression w^HIV_it = a_t + b w^STI_it + e_it (year fixed effects; WLS with weights w when weighted), and the
#    two-way model w^HIV_it = c_i + a_t + b w^STI_it + e_it (county and year fixed effects, D-60), reported with it
# ---------------------------------------------------------------------------------------------------------------------
demean <- function(m, g, w) {
  # Weighted within-group demeaning, column by column: m - (sum_g w m / sum_g w)[g]
  if (is.matrix(m)) return(apply(m, 2, demean, g = g, w = w))
  key <- as.character(g)
  mu <- tapply(w * m, key, sum) / tapply(w, key, sum)
  as.numeric(m) - as.numeric(mu[key])
}

twoway_resid <- function(m, g, years, w) {
  # M_D m: residual of the weighted LS fit of m on county and year dummies, exact for unbalanced panels (FWL): demean
  # within county, then remove the fit on the county-demeaned year dummies (first year dropped).
  # (Same as resid(lm(m ~ factor(g) + factor(years), weights = w)).)
  if (is.matrix(m)) return(apply(m, 2, twoway_resid, g = g, years = years, w = w))
  mc <- demean(m, g, w)
  yrs <- sort(unique(years))
  if (length(yrs) > 1) {
    Z <- matrix(sapply(yrs[-1], function(t) as.numeric(years == t)), ncol = length(yrs) - 1)
    Zt <- demean(Z, g, w)
    mc <- as.numeric(mc - Zt %*% (pinv(crossprod(Zt, w * Zt)) %*% crossprod(Zt, w * mc)))
  }
  mc
}

absorb <- function(d, county_fe = FALSE) {
  # The model's residual maker: weighted year demeaning, or (county_fe) county and year effects.
  if (county_fe) function(m) twoway_resid(m, d$geography, d$year, d$w) else function(m) demean(m, d$year, d$w)
}

ols_summary <- function(d, county_fe = FALSE) {
  # Slope b = sum w x~ y~ / sum w x~^2 after absorbing the fixed effects (Frisch-Waugh-Lovell): year effects, or with
  # county_fe county and year effects; partial and full R^2; classical SE with n - p degrees of freedom. The two-way
  # model has no estimate when it is saturated or x has no within-county variation.
  w <- d$w; x <- d$x; y <- d$y
  G <- length(unique(d$geography)); n <- nrow(d)
  if (G > 1) {
    M <- absorb(d, county_fe)
    xt <- M(x); yt <- M(y); p <- 1 + length(unique(d$year)) + (if (county_fe) G - 1 else 0)
  } else {
    xt <- x - sum(w * x) / sum(w); yt <- y - sum(w * y) / sum(w); p <- 2
  }
  D <- sum(w * xt * xt)
  if (county_fe && (n - p < 1 || !(D > 1e-12 * max(sum(w * (x - sum(w * x) / sum(w))^2), 1e-300))))
    return(list(n = n, counties = G, slope = NA_real_, r2_partial = NA_real_, r2_full = NA_real_, se_ols = NA_real_,
                p_ols = NA_real_))
  b <- sum(w * xt * yt) / D
  e <- yt - b * xt
  ssr <- sum(w * e * e)
  sst <- sum(w * (y - sum(w * y) / sum(w))^2)
  se <- sqrt(ssr / max(n - p, 1) / D)
  list(n = n, counties = G, slope = b,
       r2_partial = if (sum(w * yt * yt) > 0) sum(w * xt * yt)^2 / (D * sum(w * yt * yt)) else NA_real_,
       r2_full = if (sst > 0) 1 - ssr / sst else NA_real_, se_ols = se,
       p_ols = if (se > 0) 2 * pt(abs(b / se), max(n - p, 1), lower.tail = FALSE) else NA_real_)
}

pinv <- function(A) {
  s <- svd(A)
  d <- ifelse(s$d > 1e-15 * max(s$d), 1 / s$d, 0)
  s$v %*% (d * t(s$u))
}

inv_sqrt_psd <- function(A, tol = 1e-10) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  inv <- ifelse(e$values > tol, 1 / sqrt(pmax(e$values, tol)), 0)
  e$vectors %*% (inv * t(e$vectors))
}

cr2_inference <- function(d, level = 0.95, county_fe = FALSE) {
  # CR2 (Bell-McCaffrey): V = sum_g (p_g' e_g)^2, p_g = A_g X_g M c, A_g = (I - X_g M X_g')^(-1/2); Satterthwaite
  # df = (tr Q)^2 / ||Q||_F^2 with Q_gh = 1[g=h] p_g'p_g - r_g' M r_h, r_g = X_g' p_g.
  # With county_fe the county dummies join X; nested in the clusters they make I - X_g M X_g' singular, and A_g is the
  # symmetric square root of its Moore-Penrose inverse (Pustejovsky and Tipton 2018).
  # (Cross-check when clubSandwich is installed: coef_test(lm(y ~ x + factor(year), weights = w), vcov = "CR2",
  #  cluster = geography, test = "Satterthwaite"); two-way: lm(y ~ x + factor(year) + factor(geography), ...). With
  #  population weights the match is with vcov = vcovCR(fit, cluster = geography, type = "CR2", target = 1 / w,
  #  inverse_var = FALSE): the weights as the working covariance; clubSandwich's default treats lm weights otherwise.)
  na <- list(se = NA_real_, df = NA_real_, p = NA_real_, ci_l = NA_real_, ci_u = NA_real_)
  if (length(unique(d$geography)) < MIN_CLUSTERS) return(na)     # two clusters + year effects: variance = 0
  sw <- sqrt(d$w)
  if (county_fe) {
    xt <- absorb(d, TRUE)(d$x)
    if (!(sum(d$w * xt * xt) > 1e-12 * max(sum(d$w * (d$x - sum(d$w * d$x) / sum(d$w))^2), 1e-300))) return(na)
  }
  X <- cbind(d$x, if (county_fe) model.matrix(~ factor(d$year) + factor(d$geography)) else
    model.matrix(~ factor(d$year))) * sw
  y <- d$y * sw
  M <- pinv(crossprod(X))
  beta <- M %*% crossprod(X, y)
  e <- as.vector(y - X %*% beta)
  cvec <- c(1, rep(0, ncol(X) - 1))
  Mc <- M %*% cvec
  cl <- match(d$geography, unique(d$geography))
  G <- max(cl)
  P <- vector("list", G); R <- matrix(0, ncol(X), G); V <- 0
  for (g in seq_len(G)) {
    idx <- which(cl == g)
    Xg <- X[idx, , drop = FALSE]
    pg <- inv_sqrt_psd(diag(length(idx)) - Xg %*% M %*% t(Xg)) %*% (Xg %*% Mc)
    V <- V + sum(pg * e[idx])^2
    P[[g]] <- pg
    R[, g] <- crossprod(Xg, pg)
  }
  Q <- -t(R) %*% M %*% R
  diag(Q) <- diag(Q) + sapply(P, function(p) sum(p * p))
  df <- sum(diag(Q))^2 / sum(Q * Q)
  se <- sqrt(V)
  if (county_fe && !(se > 0 && is.finite(df))) return(na)
  b <- beta[1]
  crit <- qt(0.5 + level / 2, df)
  list(se = se, df = df, p = 2 * pt(abs(b / se), df, lower.tail = FALSE), ci_l = b - crit * se, ci_u = b + crit * se)
}

wcb_setup <- function(d, county_fe = FALSE) {
  # Closed form of the restricted wild cluster bootstrap-t: with u_r = y~ - b0 x~ and Webb weights v_g,
  # b* - b0 = sum_g v_g a_g / D, a_g = sum_{i in g} w x~ demean(u_r 1[cluster g]); A = A_y - b0 A_x.
  w <- d$w
  cl <- match(d$geography, unique(d$geography))
  G <- max(cl)
  resid <- absorb(d, county_fe)                 # year demeaning, or the two-way residual maker (D-60)
  x_t <- resid(d$x); y_t <- resid(d$y)
  D <- sum(w * x_t * x_t)
  b <- sum(w * x_t * y_t) / D
  scores <- tapply(w * x_t * (y_t - b * x_t), factor(cl, levels = seq_len(G)), sum)
  a_matrix <- function(z) {
    U <- matrix(0, length(z), G)
    U[cbind(seq_along(z), cl)] <- z
    Ud <- resid(U)
    rowsum((w * x_t) * Ud, cl, reorder = TRUE)
  }
  list(G = G, D = D, b = b, A_y = a_matrix(y_t), A_x = a_matrix(x_t),
       cc = as.vector(tapply(w * x_t * x_t, factor(cl, levels = seq_len(G)), sum)),
       se0 = sqrt(sum(scores^2)) / D)
}

wcb_tstats <- function(st, beta0, V) {
  A <- st$A_y - beta0 * st$A_x
  beta <- as.vector(V %*% colSums(A)) / st$D
  scores <- V %*% t(A) - outer(beta, st$cc)
  beta / sqrt(rowSums(scores^2) / st$D^2)
}

wcb_p <- function(st, beta0, V) {
  t_obs <- (st$b - beta0) / st$se0
  t <- wcb_tstats(st, beta0, V)
  t <- t[is.finite(t)]
  mean(abs(t) >= abs(t_obs))
}

wcb_bound <- function(st, V, direction) {
  # 95% interval endpoint by test inversion: widen until p < 0.05, then solve p(b) = 0.05.
  inner <- st$b; step <- 2 * st$se0
  outer <- st$b + direction * step
  for (i in 1:12) {
    if (wcb_p(st, outer, V) < 0.05) break
    inner <- outer; step <- step * 2
    outer <- st$b + direction * step
  }
  if (wcb_p(st, outer, V) >= 0.05) return(direction * Inf)
  r <- try(uniroot(function(bb) wcb_p(st, bb, V) - 0.05, sort(c(inner, outer)), tol = st$se0 / 100)$root,
           silent = TRUE)
  if (inherits(r, "try-error")) outer else r
}

webb_draws <- function(B, G) matrix(sample(WEBB, B * G, replace = TRUE), B, G)

wcb_inference <- function(d, B, county_fe = FALSE) {
  na <- list(p = NA_real_, ci_l = NA_real_, ci_u = NA_real_, se_cluster = NA_real_, draws = NA_real_)
  G <- length(unique(d$geography))
  if (G < 2) return(na)
  if (G < MIN_CLUSTERS) { webb_draws(B, G); return(na) }       # undefined; draws taken to keep the stream
  st <- wcb_setup(d, county_fe)
  if (county_fe && !(st$D > 1e-12 * max(sum(d$w * (d$x - sum(d$w * d$x) / sum(d$w))^2), 1e-300))) {
    webb_draws(B, st$G); return(na)                # no within variation; draws kept for the stream
  }
  V <- webb_draws(B, st$G)
  list(p = wcb_p(st, 0, V), ci_l = wcb_bound(st, V, -1), ci_u = wcb_bound(st, V, 1), se_cluster = st$se0, draws = B)
}

placebo <- function(pan, reps, B) {
  # Shuffle whole county HIV series within the region; the share of shuffles each method rejects at 5%.
  counties <- unique(pan$geography); yrs <- sort(unique(pan$year))
  mk <- function(v) { m <- matrix(NA_real_, length(counties), length(yrs))
    m[cbind(match(pan$geography, counties), match(pan$year, yrs))] <- v; m }
  Ym <- mk(pan$y); Xm <- mk(pan$x); Wm <- mk(pan$w)
  p_cr2 <- c(); p_wcb <- c()
  for (r in seq_len(reps)) {
    Ys <- Ym[sample(length(counties)), , drop = FALSE]
    dd <- data.frame(geography = rep(counties, length(yrs)), year = rep(yrs, each = length(counties)),
                     y = as.vector(Ys), x = as.vector(Xm), w = as.vector(Wm))
    dd <- dd[!is.na(dd$y) & !is.na(dd$x), ]
    if (length(unique(dd$geography)) < 2) next
    if (length(unique(dd$geography)) < MIN_CLUSTERS) { webb_draws(B, length(unique(dd$geography))); next }
    p_cr2 <- c(p_cr2, cr2_inference(dd)$p)
    st <- wcb_setup(dd)
    p_wcb <- c(p_wcb, wcb_p(st, 0, webb_draws(B, st$G)))
  }
  list(placebo_draws = length(p_wcb), rej_cr2 = mean(p_cr2 < 0.05, na.rm = TRUE),
       rej_wcb = mean(p_wcb < 0.05, na.rm = TRUE))
}

designs <- function() expand.grid(region = REGIONS, sti = STIS, hiv = HIV, stringsAsFactors = FALSE)[, 3:1]

regressions <- function(wide, P) {
  end <- if (CONFIG$forecast_2024) 2024 else 2023
  samples <- if (end == 2023) c(`2008-2023` = 2023) else c(`2008-2024` = 2024, `2008-2023` = 2023)
  set.seed(CONFIG$seed)
  cr2 <- list(); wcb <- list()
  for (s in names(samples)) for (hiv in HIV) for (sti in STIS) for (r in REGIONS) {
    d <- get_panel(wide, r, hiv, sti, samples[[s]], P)
    if (nrow(d) < 3) next
    key <- data.frame(sample = s, hiv = hiv, sti = sti, region = r)
    o <- as.data.frame(ols_summary(d))
    cr2[[length(cr2) + 1]] <- cbind(key, o, as.data.frame(cr2_inference(d)), method = "CR2")
    wcb[[length(wcb) + 1]] <- cbind(key, o, as.data.frame(wcb_inference(d, CONFIG$wcb_draws)), method = "WCB")
  }
  list(cr2 = do.call(rbind, cr2), wcb = do.call(rbind, wcb), samples = samples)
}

twfe_regressions <- function(wide, P, samples, method) {
  # The same designs with county and year fixed effects (D-60), with the run's inference method; the bootstrap draws
  # come from their own stream (seed + 2), so the year-effects results are unchanged.
  set.seed(CONFIG$seed + 2)
  out <- list()
  for (s in names(samples)) for (hiv in HIV) for (sti in STIS) for (r in REGIONS) {
    d <- get_panel(wide, r, hiv, sti, samples[[s]], P)
    if (nrow(d) < 3) next
    key <- data.frame(sample = s, hiv = hiv, sti = sti, region = r)
    o <- as.data.frame(ols_summary(d, county_fe = TRUE))
    ic <- if (method == "WCB") wcb_inference(d, CONFIG$wcb_draws, county_fe = TRUE) else
      cr2_inference(d, county_fe = TRUE)
    out[[length(out) + 1]] <- cbind(key, o, as.data.frame(ic), method = method)
  }
  do.call(rbind, out)
}

run_placebo <- function(wide, P) {
  set.seed(CONFIG$seed + 1)
  rows <- list()
  for (hiv in HIV) for (sti in STIS) for (r in REGIONS) {
    sub <- wide[wide$region == r, ]
    if (!(hiv %in% names(sub)) || !(sti %in% names(sub))) next
    pan <- data.frame(geography = sub$fips, year = sub$year, y = sub[[hiv]], x = sub[[sti]])
    pan$w <- if (is.null(P)) 1 else unname(P[pan$geography])
    if (length(unique(pan$geography)) < 3) next
    rows[[length(rows) + 1]] <- cbind(data.frame(region = r, hiv = hiv, sti = sti),
                                      as.data.frame(placebo(pan, CONFIG$placebo_reps, CONFIG$placebo_draws)))
  }
  do.call(rbind, rows)
}

robustness <- function(wide, P, last) {
  # Slope without year effects, with county instead of year effects, and the leave-one-county-out range.
  slope <- function(d) if (nrow(d) > 2) ols_summary(d)$slope else NA_real_
  rows <- list()
  for (hiv in HIV) for (sti in STIS) for (r in REGIONS) {
    d <- get_panel(wide, r, hiv, sti, last, P)
    if (nrow(d) < 3) next
    b0 <- slope(d)
    d1 <- d; d1$geography <- "all"
    row <- data.frame(hiv = hiv, sti = sti, region = r, slope = b0, slope_no_fe = ols_summary(d1)$slope)
    if (length(unique(d$geography)) < 2) {
      rows[[length(rows) + 1]] <- cbind(row, slope_county_fe = NA_real_, loo_min = NA_real_, loo_max = NA_real_,
                                        loo_county = "")
      next
    }
    gs <- unique(d$geography)
    loo <- sapply(gs, function(g) slope(d[d$geography != g, ]))
    loo <- loo[is.finite(loo)]
    infl <- if (length(loo)) names(loo)[which.max(abs(loo - b0))] else ""
    fe <- d; fe$year <- fe$geography
    rows[[length(rows) + 1]] <- cbind(row, slope_county_fe = ols_summary(fe)$slope,
                                      loo_min = if (length(loo)) min(loo) else NA_real_,
                                      loo_max = if (length(loo)) max(loo) else NA_real_,
                                      loo_county = if (nzchar(infl)) d$county[d$geography == infl][1] else "")
  }
  do.call(rbind, rows)
}

cross_section <- function(wide, P) {
  years <- if (CONFIG$forecast_2024) c(2023, 2024) else c(2022, 2023)
  rows <- list()
  for (hiv in HIV) for (sti in STIS) for (r in REGIONS) for (yr in years) {
    d <- get_panel(wide, r, hiv, sti, 2024, P)
    d <- d[d$year == yr, ]
    if (nrow(d) < 3) next
    w <- d$w; x <- d$x; y <- d$y
    mx <- sum(w * x) / sum(w); my <- sum(w * y) / sum(w)
    sxy <- sum(w * (x - mx) * (y - my)); sxx <- sum(w * (x - mx)^2); syy <- sum(w * (y - my)^2)
    rows[[length(rows) + 1]] <- data.frame(hiv = hiv, sti = sti, region = r, year = yr, counties = nrow(d),
      slope = if (sxx > 0) sxy / sxx else NA_real_,
      r = if (sxx > 0 && syy > 0) sxy / sqrt(sxx * syy) else NA_real_,
      sti_estimated = yr == 2024 && CONFIG$forecast_2024)
  }
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------------------------------------------------
# 4. STI forecast back-test (Table A1) and the index-performance check
# ---------------------------------------------------------------------------------------------------------------------
sti_backtest <- function(rates_no_fc) {
  obs <- rates_no_fc[rates_no_fc$disease %in% STIS & !is.na(rates_no_fc$rate), ]
  obs <- obs[order(obs$disease, obs$fips, obs$year), ]
  obs$lag_rate <- lag_prev(obs$rate, paste(obs$disease, obs$fips))
  last <- max(obs$year); start <- CONFIG$sti_forecast_fit_start
  rows <- list()
  for (target in (last - 2):last) for (j in STIS) {
    test <- obs[obs$disease == j & obs$year == target & !is.na(obs$lag_rate), ]
    train <- obs[obs$disease == j & obs$year >= start & obs$year <= target - 1 & !is.na(obs$lag_rate), ]
    if (!nrow(test) || nrow(train) < 3) next
    b <- coef(lm(rate ~ lag_rate, data = train))
    lag_pred <- pmax(b[1] + b[2] * test$lag_rate, 0)
    trend <- sapply(test$fips, function(f) {
      t <- obs[obs$disease == j & obs$fips == f & obs$year >= start & obs$year <= target - 1, ]
      if (nrow(t) > 1) { c2 <- coef(lm(rate ~ year, data = t)); max(c2[1] + c2[2] * target, 0) } else NA_real_
    })
    rows[[length(rows) + 1]] <- data.frame(disease = j, target = target,
      prior = mean(abs(lag_pred - test$rate)), repeat_last = mean(abs(test$lag_rate - test$rate)),
      trend = mean(abs(trend - test$rate), na.rm = TRUE), bias = mean(lag_pred - test$rate),
      mean_rate = mean(test$rate))
  }
  if (!length(rows)) return(data.frame())
  a <- do.call(rbind, rows)
  out <- aggregate(cbind(mean_rate, prior, repeat_last, trend, bias) ~ disease, data = a, FUN = mean)
  data.frame(Disease = LABEL[out$disease], `Mean rate` = out$mean_rate, `Prior-year model (used)` = out$prior,
             `Repeat last year` = out$repeat_last, `County linear trend` = out$trend,
             `Bias, prior-year model` = out$bias, check.names = FALSE)
}

index_performance <- function(rates, P) {
  # For each forecast year t in the evaluation window: (W)LS of w^HIV_s on w^HIV_{s-1} and w^STI_{s-1} over the
  # region's county-years s <= t-1, predict w^HIV_t, convert to a rate with the region's HIV base and compare with the
  # published rate. Benchmark: persistence. Skill = 1 - RMSE / RMSE_naive. Both weighting configurations.
  t0 <- CONFIG$eval_years[1]; t1 <- CONFIG$eval_years[2]
  rows <- list()
  for (weighted in c(FALSE, TRUE)) {
    ci <- county_index(rates, if (weighted) P else NULL)
    wide <- index_wide(ci)
    first <- !duplicated(ci[, c("region", "disease")])
    base <- setNames(ci$base[first], paste(ci$region[first], ci$disease[first]))
    actual <- setNames(ci$rate, paste(ci$fips, ci$disease, ci$year))
    for (hiv in HIV) for (sti in STIS) for (r in REGIONS) {
      if (!(hiv %in% names(wide)) || !(sti %in% names(wide))) next
      d <- wide[wide$region == r, ]
      d <- data.frame(fips = d$fips, year = d$year, y = d[[hiv]], x = d[[sti]])
      d <- d[order(d$fips, d$year), ]
      d$y_lag <- lag_prev(d$y, d$fips); d$x_lag <- lag_prev(d$x, d$fips)
      d$pw <- if (weighted) unname(P[d$fips]) else 1
      em <- c(); en <- c(); ww <- c()
      for (t in t0:t1) {
        tr <- d[d$year <= t - 1 & !is.na(d$y) & !is.na(d$y_lag) & !is.na(d$x_lag) & !is.na(d$pw), ]
        te <- d[d$year == t & !is.na(d$y_lag) & !is.na(d$x_lag), ]
        if (nrow(tr) < 5 || !nrow(te)) next
        sw <- sqrt(tr$pw)
        beta <- pinv(cbind(1, tr$y_lag, tr$x_lag) * sw) %*% (tr$y * sw)
        pred_w <- as.vector(cbind(1, te$y_lag, te$x_lag) %*% beta)
        b <- base[[paste(r, hiv)]]
        act <- unname(actual[paste(te$fips, hiv, t)])
        ok <- is.finite(act) & is.finite(pred_w)
        em <- c(em, (pmax(pred_w, 0) * b - act)[ok])
        en <- c(en, (te$y_lag * b - act)[ok])
        ww <- c(ww, if (weighted) te$pw[ok] else rep(1, sum(ok)))
      }
      if (!length(em)) next
      rm <- sqrt(sum(ww * em^2) / sum(ww)); rn <- sqrt(sum(ww * en^2) / sum(ww))
      rows[[length(rows) + 1]] <- data.frame(weighting = if (weighted) "population-weighted" else "unweighted",
        region = r, hiv = hiv, sti = sti, n = length(em), rmse_model = rm, rmse_naive = rn,
        skill = if (rn > 0) 1 - rm / rn else NA_real_)
    }
  }
  do.call(rbind, rows)
}

# ---------------------------------------------------------------------------------------------------------------------
# 4c. Index LASSO: lag selection and prediction of the HIV index (the app's stif/index_lasso.py; Methods M11; D-85)
# ---------------------------------------------------------------------------------------------------------------------
# One observation per year: the regional index w_bar of section 2, observed years only (no 2024 STI forecasts).
#   Section 1, per region and series:  w(R,t) = a + f1 w(R,t-1) + f2 w(R,t-2) + f3 w(R,t-3) + e
#       LASSO on the exact path (as lars::lars would give), the penalty with the smallest AICc; OLS on the lags kept.
#   Section 2, HIV only:  HIV(R,t) on the HIV and STI lags Section 1 selected, by LASSO and by lm() with all of them.
# Rolling origin: year t is forecast from a model whose lags, penalty and coefficients come from the years before t,
# against the last value observed.
IL_SERIES <- c("hiv", "gonorrhea", "chlamydia", "syphilis")
IL_LAGS <- 1:3; IL_MIN_ROWS <- 8; IL_MIN_FC <- 3; IL_ACF_LAGS <- 10; IL_EPS <- 1e-10

il_series <- function(ri, r, j) {
  # the observed index by year, every calendar year present (NA where missing); NULL without a series
  g <- ri[ri$region == r & ri$disease == j & !(ri$is_estimate %in% TRUE) & is.finite(ri$w_bar), ]
  if (!nrow(g)) return(NULL)
  yrs <- seq(min(g$year), max(g$year))
  setNames(as.numeric(g$w_bar[match(yrs, g$year)]), yrs)
}

il_lags <- function(ri, r, target, terms) {
  # terms: data.frame(term, lag). Years with y and every lag observed
  y <- il_series(ri, r, target)
  if (is.null(y)) return(NULL)
  yrs <- as.integer(names(y))
  X <- matrix(NA_real_, length(yrs), nrow(terms))
  for (i in seq_len(nrow(terms))) {
    s <- il_series(ri, r, terms$term[i])
    if (!is.null(s)) X[, i] <- unname(s[match(yrs - terms$lag[i], as.integer(names(s)))])
  }
  ok <- is.finite(y) & rowSums(!is.finite(X)) == 0
  list(year = yrs[ok], y = unname(y[ok]), X = X[ok, , drop = FALSE])
}

lasso_path <- function(G, c, max_active) {
  # knots (lambda, b) of min 1/2 b'Gb - c'b + lambda |b|_1, from max|c| to 0: between knots b moves by solve(G_AA, s)
  p <- length(c); b <- numeric(p); r <- c; lam <- max(abs(r)); s <- numeric(p)
  knots <- list(list(lam = lam, b = b))
  if (lam <= IL_EPS) return(knots)
  active <- which.max(abs(r)); s[active] <- sign(r[active])
  for (it in seq_len(8 * p + 8)) {
    if (length(active) > max_active) break
    GA <- G[active, active, drop = FALSE]
    if (qr(GA)$rank < length(active)) break
    d <- solve(GA, s[active]); a <- drop(G[, active, drop = FALSE] %*% d)
    step <- lam; event <- "end"; who <- 0; sg <- 0
    for (j in setdiff(seq_len(p), active)) for (sj in c(1, -1)) {
      den <- 1 - sj * a[j]; num <- lam - sj * r[j]
      if (den > IL_EPS && num / den > IL_EPS && num / den < step - IL_EPS) {
        step <- num / den; event <- "in"; who <- j; sg <- sj
      }
    }
    for (i in seq_along(active)) if (abs(d[i]) > IL_EPS) {
      q <- -b[active[i]] / d[i]
      if (q > IL_EPS && q < step - IL_EPS) { step <- q; event <- "out"; who <- active[i] }
    }
    b[active] <- b[active] + step * d; r <- r - step * a; lam <- lam - step
    if (event == "out") { b[who] <- 0; s[who] <- 0; active <- setdiff(active, who) }
    if (event == "in") { active <- c(active, who); s[who] <- sg }
    knots[[length(knots) + 1]] <- list(lam = max(lam, 0), b = b)
    if (event == "end" || !length(active)) break
  }
  knots
}

aicc <- function(rss, n, df) {
  K <- df + 2
  if (n - K - 1 < 1) Inf else n * log(rss / n) + 2 * K + 2 * K * (K + 1) / (n - K - 1)
}

lasso_aicc <- function(y, X) {
  # the fit with the smallest AICc over the knots, coefficients on the index scale; a tie goes to the larger penalty
  n <- nrow(X); p <- ncol(X)
  if (n < IL_MIN_ROWS) return(sprintf("%d usable years (at least %d needed)", n, IL_MIN_ROWS))
  mx <- colMeans(X); sx <- sqrt(colMeans(sweep(X, 2, mx)^2)); yc <- y - mean(y); tss <- sum(yc^2)
  if (tss <= IL_EPS^2 || any(sx <= IL_EPS)) return("the index does not vary")
  Z <- sweep(sweep(X, 2, mx), 2, sx, "/"); G <- crossprod(Z) / n; c <- drop(crossprod(Z, yc)) / n
  best <- NULL
  for (k in lasso_path(G, c, min(p, n - 4))) {
    rss <- max(tss - 2 * n * sum(c * k$b) + n * drop(k$b %*% G %*% k$b), 1e-12 * tss)
    crit <- aicc(rss, n, sum(k$b != 0))
    if (is.null(best) || crit < best$aicc - 1e-9) best <- list(lam = k$lam, b = k$b, aicc = crit, r2 = 1 - rss / tss)
  }
  best$beta <- best$b / sx; best$const <- mean(y) - sum(mx * best$beta)
  best
}

il_ols <- function(y, X) {
  # classical OLS with an intercept, as lm(y ~ X); NULL when it cannot be fitted
  X <- cbind(1, X); n <- nrow(X); p <- ncol(X); df <- n - p
  if (df < 1 || qr(X)$rank < p) return(NULL)
  beta <- drop(solve(crossprod(X), crossprod(X, y))); e <- drop(y - X %*% beta); ssr <- sum(e^2)
  r2 <- 1 - ssr / sum((y - mean(y))^2)
  list(beta = beta, V = ssr / df * solve(crossprod(X)), df = df, e = e, X = X, r2 = r2,
       adj_r2 = 1 - (1 - r2) * (n - 1) / df)
}

il_ftest <- function(o, idx) {
  if (!length(idx)) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  k <- length(idx); b <- o$beta[idx]
  f <- drop(b %*% solve(o$V[idx, idx, drop = FALSE], b)) / k
  c(f, k, o$df, pf(f, k, o$df, lower.tail = FALSE))
}

il_bg <- function(o, years) {
  # Breusch-Godfrey LM test of first-order serial correlation: lmtest::bgtest(fit, order = 1), 0 after a gap
  e <- o$e; n <- length(e)
  W <- cbind(o$X, c(0, ifelse(diff(years) == 1, e[-n], 0)))
  if (sum(e^2) <= 0 || n <= ncol(W) || qr(W)$rank < ncol(W)) return(NA_real_)
  u <- qr.resid(qr(W), e)
  pchisq(n * (1 - sum(u^2) / sum(e^2)), 1, lower.tail = FALSE)
}

il_terms <- function(j, lags = IL_LAGS) data.frame(term = rep(j, length(lags)), lag = lags)

il_select <- function(ri, r, j, before = Inf) {
  # the lags LASSO keeps, from the years before `before` only
  d <- il_lags(ri, r, j, il_terms(j))
  if (is.null(d)) return(il_terms(j, integer(0)))
  m <- d$year < before
  f <- lasso_aicc(d$y[m], d$X[m, , drop = FALSE])
  il_terms(j, if (is.character(f)) integer(0) else IL_LAGS[f$beta != 0])
}

il_forecast <- function(y, X, x0, how) {
  if (!ncol(X)) return(mean(y))
  if (how == "lasso") {
    f <- lasso_aicc(y, X)
    return(if (is.character(f)) NA_real_ else f$const + sum(x0 * f$beta))
  }
  o <- il_ols(y, X)
  if (is.null(o)) NA_real_ else sum(o$beta * c(1, x0))
}

il_rolling <- function(ri, r, target, stis = NULL) {
  # every test year forecast from earlier years only; Section 2 (stis) selects the lags again at every origin
  yrs <- il_lags(ri, r, target, il_terms(target))$year
  s <- il_series(ri, r, target)
  rows <- list()
  for (t in yrs[seq_along(yrs) > IL_MIN_ROWS]) {
    terms <- if (is.null(stis)) il_terms(target) else
      do.call(rbind, lapply(c(target, stis), function(j) il_select(ri, r, j, before = t)))
    d <- il_lags(ri, r, target, terms)
    i <- which(d$year == t); past <- d$year < t
    if (!length(i)) next
    y <- d$y[past]; X <- d$X[past, , drop = FALSE]
    row <- data.frame(year = t, y = d$y[i], naive = unname(s[as.character(t - 1)]),
                      lasso = il_forecast(y, X, d$X[i, ], "lasso"))
    if (!is.null(stis)) row$ols <- il_forecast(y, X, d$X[i, ], "ols")
    rows[[length(rows) + 1]] <- row
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) out else out[stats::complete.cases(out), , drop = FALSE]
}

il_fit <- function(ri, r, target, terms, stis = NULL) {
  d <- il_lags(ri, r, target, terms)
  if (is.null(d)) return("no index series")
  if (!length(d$y)) return("no year with every lag observed")
  f <- lasso_aicc(d$y, d$X)
  if (is.character(f)) return(f)
  keep <- f$beta != 0
  use <- if (is.null(stis)) which(keep) else seq_len(nrow(terms))
  o <- il_ols(d$y, d$X[, use, drop = FALSE])
  fc <- il_rolling(ri, r, target, stis); nfc <- NROW(fc); enough <- nfc >= IL_MIN_FC
  rmse <- function(v) if (enough) sqrt(mean((fc[[v]] - fc$y)^2)) else NA_real_
  skill <- function(v) if (enough && rmse("naive") > 0) 1 - rmse(v) / rmse("naive") else NA_real_
  has <- !is.null(o) && length(use) > 0
  fit <- data.frame(n = length(d$y), first_year = min(d$year), last_year = max(d$year), penalty = f$lam,
                    r2_lasso = f$r2, r2 = if (has) o$r2 else NA_real_, adj_r2 = if (has) o$adj_r2 else NA_real_,
                    bg_p = if (is.null(o)) NA_real_ else il_bg(o, d$year), n_forecasts = nfc,
                    fc_first = if (enough) min(fc$year) else NA_real_, fc_last = if (enough) max(fc$year) else NA_real_,
                    rmse_naive = rmse("naive"), rmse_lasso = rmse("lasso"), skill_lasso = skill("lasso"))
  if (!is.null(stis)) {
    all_f <- if (has) il_ftest(o, 1 + use) else rep(NA_real_, 4)
    sti_f <- if (has) il_ftest(o, 1 + which(terms$term != target)) else rep(NA_real_, 4)
    fit <- cbind(fit, rmse_ols = rmse("ols"), skill_ols = skill("ols"), F = all_f[1], df1 = all_f[2], df2 = all_f[3],
                 p_F = all_f[4], F_sti = sti_f[1], df1_sti = sti_f[2], df2_sti = sti_f[3], p_F_sti = sti_f[4])
  }
  cf <- data.frame(terms, lasso = f$beta, kept = as.numeric(keep), selected = keep, est = NA_real_, se = NA_real_,
                   df = NA_real_, p = NA_real_, lambda = NA_real_)
  if (has) {
    cf$est[use] <- o$beta[-1]; cf$se[use] <- sqrt(diag(o$V))[-1]; cf$df[use] <- o$df
    cf$p[use] <- 2 * pt(abs(cf$est[use] / cf$se[use]), o$df, lower.tail = FALSE)
  }
  list(fit = fit, coefs = cf, forecasts = fc)
}

il_correlogram <- function(ri, r, j) {
  # stats::acf and stats::pacf on the longest run of consecutive observed years (the later one in a tie)
  s <- il_series(ri, r, j)
  if (is.null(s)) return(NULL)
  q <- rle(is.finite(s)); last <- cumsum(q$lengths)
  len <- ifelse(q$values, q$lengths, 0); i <- max(which(len == max(len)))
  x <- s[(last[i] - q$lengths[i] + 1):last[i]]; n <- length(x); K <- min(IL_ACF_LAGS, n %/% 2)
  if (n < IL_MIN_ROWS || sd(x) <= IL_EPS) return(NULL)
  data.frame(measure = j, region = r, lag = seq_len(K), acf = drop(stats::acf(x, K, plot = FALSE)$acf)[-1],
             pacf = drop(stats::pacf(x, K, plot = FALSE)$acf), n = n, first_year = as.integer(names(x)[1]),
             last_year = as.integer(names(x)[n]), band = 1.96 / sqrt(n))
}

il_collect <- function(items) {
  ok <- !vapply(items, function(z) is.character(z$out), logical(1))
  part <- function(k) do.call(rbind, lapply(items[ok], function(z)
    if (NROW(z$out[[k]])) cbind(measure = z$measure, region = z$region, z$out[[k]], row.names = NULL)))
  miss <- do.call(rbind, lapply(items[!ok], function(z)
    data.frame(measure = z$measure, region = z$region, reason = z$out)))
  list(fits = part("fit"), coefs = part("coefs"), forecasts = part("forecasts"),
       missing = if (is.null(miss)) data.frame(measure = character(0), region = character(0), reason = character(0))
                 else miss)
}

index_lasso <- function(ri) {
  C <- CONFIG$index_lasso; series <- unlist(C$series); regions <- unlist(C$regions)
  measures <- unlist(lapply(series, function(s) if (s == "hiv") HIV else s))
  items <- list(); ac <- list()
  for (j in measures) for (r in regions) {
    out <- if (r %in% REGIONS) il_fit(ri, r, j, il_terms(j)) else "no county assigned"
    items[[length(items) + 1]] <- list(measure = j, region = r, out = out)
    if (r %in% REGIONS) ac[[length(ac) + 1]] <- il_correlogram(ri, r, j)
  }
  s1 <- c(il_collect(items), list(acf = do.call(rbind, ac)))
  if (!isTRUE(C$section2)) return(list(section1 = s1, section2 = NULL))
  stis <- intersect(IL_SERIES[-1], series)
  items <- list()
  for (h in HIV) for (r in regions) {
    out <- "no county assigned"
    if (r %in% REGIONS) {
      own <- il_select(ri, r, h); sti <- do.call(rbind, lapply(stis, function(s) il_select(ri, r, s)))
      out <- if (!nrow(sti)) "Section 1 selected no STI lag" else il_fit(ri, r, h, rbind(own, sti), stis)
    }
    items[[length(items) + 1]] <- list(measure = h, region = r, out = out)
  }
  list(section1 = s1, section2 = il_collect(items))
}

index_lasso_figures <- function(A) {
  # ACF and PACF of each series, a row per region, with the +-1.96/sqrt(n) band
  if (!requireNamespace("ggplot2", quietly = TRUE) || is.null(A)) return(invisible())
  library(ggplot2)
  for (j in unique(A$measure)) {
    d <- A[A$measure == j, ]
    d <- rbind(data.frame(d[c("region", "lag", "band")], what = "ACF", value = d$acf),
               data.frame(d[c("region", "lag", "band")], what = "PACF", value = d$pacf))
    g <- ggplot(d, aes(lag, value, fill = region)) +
      geom_rect(data = d[d$lag == 1, ], aes(xmin = -Inf, xmax = Inf, ymin = -band, ymax = band), alpha = 0.13) +
      geom_col(width = 0.3) + geom_hline(yintercept = 0, linewidth = 0.3) + facet_grid(region ~ what) +
      scale_fill_manual(values = COLORS, guide = "none") + coord_cartesian(ylim = c(-1, 1)) +
      labs(x = "Lag (years)", y = NULL, title = paste(LABEL[[j]], "index")) + theme_minimal(base_size = 8)
    ggsave(file.path(OUT_DIR, paste0("fig_index_lasso_acf_", j, ".png")), g, width = 6.4, height = 6, dpi = 200)
  }
}

# ---------------------------------------------------------------------------------------------------------------------
# 4d. Pooled OLS by region: county-years pooled, one STI at a time (the app's stif/pooled_ols.py; Methods M10; D-53)
# ---------------------------------------------------------------------------------------------------------------------
#   w_HIV(i,t) = a(R) + b(R,j) w_j(i,t) + e     i in region R, t in CONFIG$pooled_ols$years, j one STI
# The main regression's county-years (get_panel) in the window; a(R) the region's intercept; no year effects; WLS with
# the fixed populations when weighted; CR2 by county, Satterthwaite df, for both coefficients. As lm() and clubSandwich
# would give: coef_test(lm(y ~ x, weights = w), vcov = "CR2", cluster = geography, test = "Satterthwaite").
POOLED_STIS <- c("gonorrhea", "chlamydia", "syphilis")

cr2_design <- function(X, y, w, clusters, level = 0.95) {
  # CR2 for every coefficient: V_k = sum_g (p_gk' e_g)^2, p_gk = A_g X_g M c_k; Satterthwaite df per coefficient
  sw <- sqrt(w); Xs <- X * sw; ys <- y * sw
  n <- nrow(Xs); K <- ncol(Xs)
  M <- pinv(crossprod(Xs))
  beta <- drop(M %*% crossprod(Xs, ys))
  e <- drop(ys - Xs %*% beta)
  ssr <- sum(e^2)
  out <- list(beta = beta, se_ols = sqrt(diag(ssr / max(n - K, 1) * M)), df_ols = max(n - K, 1), ssr = ssr,
              se = rep(NA_real_, K), df = rep(NA_real_, K), p = rep(NA_real_, K), ci_l = rep(NA_real_, K),
              ci_u = rep(NA_real_, K))
  cl <- match(clusters, unique(clusters)); G <- if (length(cl)) max(cl) else 0
  if (G < MIN_CLUSTERS) return(out)
  PG <- vector("list", G); RG <- vector("list", G); IDX <- vector("list", G)
  for (g in seq_len(G)) {
    idx <- which(cl == g); Xg <- Xs[idx, , drop = FALSE]
    PG[[g]] <- inv_sqrt_psd(diag(length(idx)) - Xg %*% M %*% t(Xg)) %*% (Xg %*% M)
    RG[[g]] <- crossprod(Xg, PG[[g]]); IDX[[g]] <- idx
  }
  for (k in seq_len(K)) {
    V <- sum(vapply(seq_len(G), function(g) sum(PG[[g]][, k] * e[IDX[[g]]])^2, numeric(1)))
    R <- sapply(RG, function(r) r[, k])
    Q <- -t(R) %*% M %*% R
    diag(Q) <- diag(Q) + vapply(PG, function(P) sum(P[, k]^2), numeric(1))
    df <- if (sum(Q * Q) > 0) sum(diag(Q))^2 / sum(Q * Q) else NA_real_
    se <- sqrt(V)
    out$se[k] <- se; out$df[k] <- df
    if (se > 0 && is.finite(df)) {
      crit <- qt(0.5 + level / 2, df)
      out$p[k] <- 2 * pt(abs(beta[k] / se), df, lower.tail = FALSE)
      out$ci_l[k] <- beta[k] - crit * se; out$ci_u[k] <- beta[k] + crit * se
    }
  }
  out
}

pooled_ols <- function(wide, P, last) {
  # last: the main sample's last year (the main regression's panel), then the window CONFIG$pooled_ols$years
  yrs <- as.integer(CONFIG$pooled_ols$years)
  fits <- list(); coefs <- list(); miss <- list(); pts <- list()
  for (hiv in HIV) for (sti in POOLED_STIS) for (r in REGIONS) {
    key <- data.frame(hiv = hiv, sti = sti, region = r)
    d <- get_panel(wide, r, hiv, sti, last, P)
    if (nrow(d)) d <- d[d$year >= yrs[1] & d$year <= yrs[2], , drop = FALSE]
    if (nrow(d) < 3) {
      miss[[length(miss) + 1]] <- cbind(key, reason = sprintf("%d county-years in the window (fewer than three)",
                                                              nrow(d)))
      next
    }
    if (diff(range(d$x)) == 0) {
      miss[[length(miss) + 1]] <- cbind(key, reason = "the STI index does not vary in the window"); next
    }
    f <- cr2_design(cbind(1, d$x), d$y, d$w, d$geography)
    sst <- sum(d$w * (d$y - weighted.mean(d$y, d$w))^2); n <- nrow(d)
    r2 <- if (sst > 0) 1 - f$ssr / sst else NA_real_
    coefs[[length(coefs) + 1]] <- cbind(key[c(1, 1), ], term = c("const", "slope"), est = f$beta, se = f$se, df = f$df,
                                        p = f$p, ci_l = f$ci_l, ci_u = f$ci_u, lambda = NA_real_, se_ols = f$se_ols,
                                        df_ols = f$df_ols)
    pts[[length(pts) + 1]] <- cbind(key[rep(1, nrow(d)), ], fips = d$geography, county = d$county, year = d$year,
                                    x = d$x, y = d$y, w = d$w)
    fits[[length(fits) + 1]] <- cbind(key, n = n, counties = length(unique(d$geography)), first_year = min(d$year),
                                      last_year = max(d$year), r2 = r2, adj_r2 = 1 - (1 - r2) * (n - 1) / (n - 2),
                                      cluster_robust = all(is.finite(f$se)), max_lambda = NA_real_, imputations = 0)
  }
  list(fits = if (length(fits)) do.call(rbind, fits) else NULL,
       coefs = if (length(coefs)) do.call(rbind, coefs) else NULL,
       points = if (length(pts)) do.call(rbind, pts) else NULL,
       missing = if (length(miss)) do.call(rbind, miss) else
         data.frame(hiv = character(0), sti = character(0), region = character(0), reason = character(0)))
}

pooled_ols_figures <- function(po) {
  # One figure per HIV measure: STI rows, region columns, county-years and the pooled fit a + b x (D-54)
  if (!requireNamespace("ggplot2", quietly = TRUE) || is.null(po$points)) return(invisible())
  library(ggplot2)
  cf <- po$coefs
  for (hiv in HIV) {
    p <- po$points[po$points$hiv == hiv, ]
    if (!nrow(p)) next
    ab <- merge(cf[cf$hiv == hiv & cf$term == "const", c("sti", "region", "est")],
                cf[cf$hiv == hiv & cf$term == "slope", c("sti", "region", "est")], by = c("sti", "region"),
                suffixes = c("_a", "_b"))
    p$sti <- factor(p$sti, levels = POOLED_STIS); ab$sti <- factor(ab$sti, levels = POOLED_STIS)
    g <- ggplot(p, aes(x, y)) + geom_point(aes(colour = region), size = 0.8, alpha = 0.5, show.legend = FALSE) +
      geom_abline(data = ab, aes(intercept = est_a, slope = est_b), linewidth = 0.4) +
      facet_grid(sti ~ region, scales = "free") +
      labs(x = "STI index (region base = 1)", y = paste(hiv, "index (region base = 1)"),
           title = sprintf("%s: pooled OLS by region, county-years %d-%d", hiv,
                           as.integer(CONFIG$pooled_ols$years[1]), as.integer(CONFIG$pooled_ols$years[2])),
           subtitle = hiv_subtitle()) +
      theme_minimal(base_size = 8)
    ggsave(file.path(OUT_DIR, paste0("fig_pooled_ols_", hiv, ".png")), g, width = 9, height = 6.6, dpi = 200)
  }
}

# ---------------------------------------------------------------------------------------------------------------------
# 5. Tables 1-3 as printed in the report
# ---------------------------------------------------------------------------------------------------------------------
table1 <- function(ri) {
  t <- ri[ri$year == CONFIG$base_year, ]
  t$cell <- ifelse(t$n_obs < t$n_counties, sprintf("%.1f (%d of %d)", t$base, t$n_obs, t$n_counties),
                   sprintf("%.1f", t$base))
  regs <- sort(unique(t$region))
  out <- data.frame(Region = sapply(regs, function(r)
    sprintf("%s (%d)", region_label(r), length(CONFIG$assignment[[r]]))), check.names = FALSE)
  for (j in MEASURES) out[[LABEL[[j]]]] <- sapply(regs, function(r) {
    v <- t$cell[t$region == r & t$disease == j]; if (length(v)) v else NA })
  rownames(out) <- NULL
  out
}

fmt_ci <- function(v, inf_text) if (is.infinite(v)) inf_text else sprintf("%.2f", v)

table2 <- function(res, main_sample) {
  m <- res[res$sample == main_sample, ]
  if (!nrow(m)) return(data.frame())
  m$cell <- mapply(function(b, l, u) if (is.na(b)) "no estimate" else if (is.na(l)) sprintf("%.2f (no CI)", b) else
    sprintf("%.2f [%s, %s]", b, fmt_ci(l, "-inf"), fmt_ci(u, "inf")), m$slope, m$ci_l, m$ci_u)
  m$r2 <- sprintf("%.2f", m$r2_partial)
  rows <- list()
  for (hiv in HIV) for (r in REGIONS) {
    s <- m[m$hiv == hiv & m$region == r, ]
    if (!nrow(s)) next
    row <- list(`HIV measure` = LABEL[[hiv]], `Region (counties)` = sprintf("%s (%d)", region_label(r),
                                                                             max(s$counties)))
    for (sti in STIS) {
      q <- s[s$sti == sti, ]
      row[[LABEL[[sti]]]] <- if (nrow(q)) q$cell[1] else ""
      row[[R2_LABEL[[sti]]]] <- if (nrow(q)) q$r2[1] else ""
    }
    row[["County-years"]] <- if (min(s$n) == max(s$n)) as.character(min(s$n)) else sprintf("%d-%d", min(s$n), max(s$n))
    rows[[length(rows) + 1]] <- as.data.frame(row, check.names = FALSE)
  }
  do.call(rbind, rows)
}

table3 <- function(ri) {
  years <- c(CONFIG$base_year, 2023, if (CONFIG$forecast_2024) 2024)
  t <- ri[ri$year %in% years, ]
  keys <- unique(t[, c("year", "region")])
  keys <- keys[order(keys$year, keys$region), ]
  out <- data.frame(Year = keys$year, Region = sapply(keys$region, region_label), check.names = FALSE)
  for (j in MEASURES) out[[LABEL[[j]]]] <- mapply(function(y, r) {
    v <- t$w_state_bar[t$year == y & t$region == r & t$disease == j]; if (length(v)) v else NA }, keys$year,
    keys$region)
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------------------------------------------------
# 6. Figures (ggplot2; the region map is drawn from the GeoJSON with jsonlite, no GIS package needed)
# ---------------------------------------------------------------------------------------------------------------------
figures <- function(ri, res, main_sample, perf) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) { message("(figures skipped: install ggplot2)"); return() }
  library(ggplot2)
  lab <- setNames(sapply(REGIONS, region_label), REGIONS)
  # Reported years are dots joined by a solid line. Years with no index, or an index of 0 (log 0 = -inf), are gaps;
  # a dashed segment in the region's colour bridges each one, from the last dot before it to the first after it.
  yrs <- 2008:max(ri$year)
  d <- do.call(rbind, lapply(MEASURES, function(m) do.call(rbind, lapply(REGIONS, function(r) {
    g <- ri[ri$disease == m & ri$region == r, ]
    v <- g$w_bar[match(yrs, g$year)]
    v[!is.finite(v) | v <= 0] <- NA
    if (all(is.na(v))) return(NULL)
    data.frame(disease = m, region = r, year = yrs, w_bar = v)
  }))))
  br <- do.call(rbind, lapply(split(d, list(d$disease, d$region), drop = TRUE), function(g) {
    i <- which(!is.na(g$w_bar)); k <- which(diff(i) > 1)
    if (!length(k)) return(NULL)
    data.frame(disease = g$disease[1], region = g$region[1], x = g$year[i[k]], xend = g$year[i[k + 1]],
               y = g$w_bar[i[k]], yend = g$w_bar[i[k + 1]])
  }))
  d$measure <- factor(LABEL[d$disease], levels = LABEL[MEASURES])
  p <- ggplot(d, aes(year, w_bar, colour = region)) + geom_hline(yintercept = 1, colour = "grey60") +
    geom_vline(xintercept = 2020, colour = "#e1e0d9", linewidth = 3, alpha = 0.6) +
    geom_line(na.rm = TRUE) + geom_point(size = 0.8, na.rm = TRUE)
  if (!is.null(br) && nrow(br)) {
    br$measure <- factor(LABEL[br$disease], levels = LABEL[MEASURES])
    p <- p + geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = yend, colour = region),
                          linetype = "dashed", inherit.aes = FALSE)
  }
  p <- p + scale_y_log10() + facet_wrap(~measure, scales = "free_y") +
    scale_colour_manual(values = COLORS, labels = lab) + theme_minimal(base_size = 9) +
    labs(x = NULL, y = sprintf("Index (base %d = 1)", CONFIG$base_year), colour = NULL,
         title = sprintf("%s: regional index", CONFIG$state_name))
  ggsave(file.path(OUT_DIR, "fig_trends.png"), p, width = 11, height = 6.5, dpi = 160)

  m <- res[res$sample == main_sample & !is.na(res$slope), ]
  m$lo <- ifelse(is.finite(m$ci_l), m$ci_l, m$slope - 10); m$hi <- ifelse(is.finite(m$ci_u), m$ci_u, m$slope + 10)
  m$panel <- paste(LABEL[m$hiv], "on", LABEL[m$sti])
  used <- REGIONS[REGIONS %in% unique(REGION_OF)]
  grid <- expand.grid(hiv = HIV, sti = STIS, region = used, stringsAsFactors = FALSE)
  none <- grid[!paste(grid$hiv, grid$sti, grid$region) %in% paste(m$hiv, m$sti, m$region), ]
  none$panel <- sprintf("%s on %s", LABEL[none$hiv], LABEL[none$sti])     # sprintf, not paste: none may have no rows
  none$slope <- rep(0, nrow(none))
  none$region <- factor(none$region, levels = rev(REGIONS))
  m$region <- factor(m$region, levels = rev(REGIONS))
  p <- ggplot(m, aes(slope, region, colour = region)) + geom_vline(xintercept = 0, colour = "grey60") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) + geom_point()
  if (nrow(none)) p <- p + geom_point(data = none, aes(slope, region), shape = 1, size = 2.5, colour = "#9a9890",
                                      inherit.aes = FALSE)              # no estimate: an empty grey circle at 0
  p <- p + facet_wrap(~panel, scales = "free_x") + scale_y_discrete(drop = FALSE, labels = lab) +
    scale_colour_manual(values = COLORS, guide = "none") +
    theme_minimal(base_size = 9) +
    labs(x = "Slope with 95% interval", y = NULL, title = main_sample, subtitle = hiv_subtitle())
  ggsave(file.path(OUT_DIR, "fig_coefficients.png"), p, width = 11, height = 6.5, dpi = 160)

  if (!is.null(perf) && nrow(perf)) {
    # Read top down: R1 to R4; within a region, HIV diagnoses then prevalence, on chlamydia, gonorrhea, syphilis.
    # The bar joining a design's two skills is in its region's colour; hollow = unweighted, filled = weighted.
    used <- REGIONS[REGIONS %in% unique(REGION_OF)]
    grid <- expand.grid(sti = STIS, hiv = HIV, region = used, stringsAsFactors = FALSE)[, c("region", "hiv", "sti")]
    grid$design <- paste0(sapply(grid$region, region_label), "  ", LABEL[grid$hiv], " ~ ", LABEL[grid$sti])
    lev <- rev(grid$design)                                     # first design at the top
    perf$design <- grid$design[match(paste(perf$region, perf$hiv, perf$sti), paste(grid$region, grid$hiv, grid$sti))]
    perf$design <- factor(perf$design, levels = lev)
    none <- grid[!paste(grid$region, grid$hiv, grid$sti) %in% paste(perf$region, perf$hiv, perf$sti), ]
    none$design <- factor(none$design, levels = lev)
    p <- ggplot(perf, aes(skill, design)) + geom_vline(xintercept = 0, colour = "grey60") +
      geom_line(aes(group = design, colour = region), linewidth = 1.6, alpha = 0.5) +
      geom_point(aes(colour = region, shape = weighting), fill = "white", size = 2) +
      scale_shape_manual(values = c(unweighted = 21, `population-weighted` = 16)) +
      scale_colour_manual(values = COLORS, guide = "none") + scale_y_discrete(drop = FALSE) +
      theme_minimal(base_size = 8) + labs(x = "Skill vs persistence (1 - RMSE / RMSE naive)", y = NULL, shape = NULL)
    if (nrow(none)) p <- p + geom_point(data = none, aes(x = 0, y = design), shape = 1, size = 2.3, colour = "#9a9890")
    ggsave(file.path(OUT_DIR, "fig_index_performance.png"), p, width = 7, height = 0.13 * nrow(grid) + 1.5,
           dpi = 160)
  }

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    gj <- jsonlite::fromJSON(file.path(DATA_DIR, "geo", "counties.geojson"), simplifyVector = FALSE)
    polys <- list(); k <- 0
    for (f in gj$features) {
      r <- REGION_OF[f$id]
      if (is.na(r)) next
      parts <- if (f$geometry$type == "MultiPolygon") f$geometry$coordinates else list(f$geometry$coordinates)
      for (part in parts) {
        ring <- do.call(rbind, lapply(part[[1]], function(pt) c(pt[[1]], pt[[2]])))
        k <- k + 1
        polys[[k]] <- data.frame(lon = ring[, 1], lat = ring[, 2], id = k, region = unname(r))
      }
    }
    if (k) {
      pd <- do.call(rbind, polys)
      p <- ggplot(pd, aes(lon, lat, group = id, fill = region)) + geom_polygon(colour = "white", linewidth = 0.2) +
        coord_quickmap() + scale_fill_manual(values = COLORS, labels = lab) + theme_void() +
        labs(fill = NULL, title = sprintf("%s: regions", CONFIG$state_name))
      ggsave(file.path(OUT_DIR, "fig_regions_map.png"), p, width = 6, height = 6, dpi = 160)
    }
  }
}

# ---------------------------------------------------------------------------------------------------------------------
# 7. Run everything and write the outputs
# ---------------------------------------------------------------------------------------------------------------------
write_out <- function(d, name) write.csv(d, file.path(OUT_DIR, name), row.names = FALSE, na = "")

main <- function() {
  if (identical(CONFIG$mode, "impute")) {
    stop(paste("This report pools multiply imputed suppressed HIV counts (suppression mode 'impute').",
               "The R version of that path is not written yet: run the Python script, which reproduces the report",
               "exactly from imputations.csv, or rebuild the report in exclude mode for an R reproduction."),
         call. = FALSE)
  }
  check_inputs()
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  if (!is.null(CONFIG$region_suggestion)) write_region_suggestion()
  L <- load_rates()
  rates <- L$rates
  rates_no_fc <- rates
  if (isTRUE(CONFIG$forecast_2024) && identical(CONFIG$sti_forecast, "ml")) {
    rates <- rbind(rates, read_sti_forecasts(rates))
  } else if (isTRUE(CONFIG$forecast_2024)) {
    rates <- rbind(rates, forecast_sti_2024(rates))
  }
  rates <- rates[order(rates$disease, rates$fips, rates$year), ]
  P_all <- pop_weights(L$pop, CONFIG$pop_source, CONFIG$pop_year)
  P <- if (isTRUE(CONFIG$weighted)) P_all else NULL

  ci <- county_index(rates, P)
  ri <- region_index(ci, P)
  wide <- index_wide(ci)
  rg <- regressions(wide, P)
  main_sample <- names(rg$samples)[1]
  method <- CONFIG$inference
  if (method == "placebo") {
    pl <- run_placebo(wide, P)
    write_out(pl, "placebo.csv")
    mad_cr2 <- mean(abs(pl$rej_cr2 - 0.05)); mad_wcb <- mean(abs(pl$rej_wcb - 0.05))
    method <- if (mad_cr2 <= mad_wcb) "CR2" else "WCB"
    message(sprintf("Placebo test: mean |rejection - 5%%| CR2 %.3f, WCB %.3f -> %s", mad_cr2, mad_wcb, method))
  }
  res <- if (method == "CR2") rg$cr2 else rg$wcb

  write_out(ci[, setdiff(names(ci), "pw")], "county_index.csv")
  write_out(ri, "region_index.csv")
  write_out(rates[rates$is_estimate, ], "sti_2024_forecast.csv")
  write_out(rg$cr2, "results_cr2.csv")
  write_out(rg$wcb, "results_wcb.csv")
  write_out(table1(ri), "table1_base_rates.csv")
  write_out(table2(res, main_sample), "table2_regressions.csv")
  rt <- twfe_regressions(wide, P, rg$samples, method)        # county and year fixed effects (D-60)
  write_out(rt, "results_twfe.csv")
  write_out(table2(rt, main_sample), "table2_twfe.csv")
  write_out(table3(ri), "table3_statewide_index.csv")
  write_out(robustness(wide, P, rg$samples[[main_sample]]), "robustness.csv")
  write_out(cross_section(wide, P), "cross_section.csv")
  write_out(sti_backtest(rates_no_fc), "tableA1_sti_backtest.csv")
  perf <- index_performance(rates, P_all)
  write_out(perf, "index_performance.csv")
  figures(ri, res, main_sample, perf)
  if (!is.null(CONFIG$index_lasso)) {
    il <- index_lasso(ri)
    for (sec in c("section1", "section2")) for (k in names(il[[sec]]))
      if (!is.null(il[[sec]][[k]])) write_out(il[[sec]][[k]], paste0("index_lasso_", sec, "_", k, ".csv"))
    index_lasso_figures(il$section1$acf)
    message(sprintf("Index LASSO: %d lag checks, %d Section 2 models.", NROW(il$section1$fits), NROW(il$section2$fits)))
  }
  if (!is.null(CONFIG$pooled_ols)) {
    po <- pooled_ols(wide, P, rg$samples[[main_sample]])
    write_out(po$fits, "pooled_ols_fits.csv")
    write_out(po$coefs, "pooled_ols_coefs.csv")
    write_out(po$missing, "pooled_ols_missing.csv")
    write_out(po$points, "pooled_ols_points.csv")
    pooled_ols_figures(po)
    message(sprintf("Pooled OLS by region: %d models, county-years %d-%d.", NROW(po$fits),
                    as.integer(CONFIG$pooled_ols$years[1]), as.integer(CONFIG$pooled_ols$years[2])))
  }
  if (!is.null(hiv_subtitle())) {                               # drawn on HIV rates: the two-way table first
    message("\nTwo-way fixed effects (county and year):")
    print(table2(rt, main_sample), row.names = FALSE)
    message("\nYear effects only. ", CONFIG$region_suggestion$hiv_warning)
    print(table2(res, main_sample), row.names = FALSE)
  }
  if (requireNamespace("jsonlite", quietly = TRUE))
    writeLines(jsonlite::toJSON(CONFIG, auto_unbox = TRUE, pretty = TRUE), file.path(OUT_DIR, "config_used.json"))
  message("Inference shown in Table 2: ", method, ". Outputs written to ", OUT_DIR)
}

main()
