#@@HEADER@@
#
# Reproduces the county forecast report: the design matrix (own lags, STI covariates, centred interactions, lagged
# neighbouring-county rates), the rolling-origin back-test of Ridge, LASSO and elastic net against the naive
# last-value forecast, the size-conditional prediction intervals, the model comparison for the selected county with
# the preferred model, the basket totals, the coefficients, Moran's I and local Moran clusters, the specification
# comparison (when the report included it) and the report's figures.
#
# Inputs : the parquet files in DATA_DIR (parquet_data/ inside this script's folder or beside it).
# Outputs: CSV tables and PNG figures in OUT_DIR.
# Needs  : R >= 4.1, arrow (or nanoparquet), glmnet; ggplot2 for the figures.
#
# Ridge is solved in closed form, exactly as in the app. LASSO and elastic net use glmnet with y standardised and the
# penalty mapped to scikit-learn's objective (1/2n)||y - Xb||^2 + a[r||b||_1 + (1 - r)/2 ||b||^2]:
#   glmnet lambda = a (r / sd_y + 1 - r), glmnet alpha = (r / sd_y) / (r / sd_y + 1 - r), b = sd_y * gamma.
# They agree with the app to the solvers' tolerance. Permutation p-values use R's random numbers.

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
OUT_DIR <- Sys.getenv("STIF_OUT_DIR", file.path(HERE, paste0("output_forecast_", CONFIG$state, "_R")))
K <- CONFIG$constants
HIV <- c("hiv_diagnoses", "hiv_prevalence")
SHORT <- c(hiv_diagnoses = "HIV", hiv_prevalence = "HIV prevalence", chlamydia = "Chlamydia",
           gonorrhea = "Gonorrhea", syphilis = "Syphilis")
MODEL_ORDER <- c("Ridge", "LASSO", "Elastic net")
NAIVE <- K$naive
EARTH_KM <- 6371.0088
EPS <- .Machine$double.eps
if (!requireNamespace("glmnet", quietly = TRUE) && any(CONFIG$models %in% c("LASSO", "Elastic net")))
  stop("Install glmnet (install.packages('glmnet')) for the LASSO and elastic-net models.")

feature_name <- function(d, lag) paste0(SHORT[[d]], " t-", lag)
wfeature_name <- function(d, lag) paste0("W·", SHORT[[d]], " t-", lag)

# ---------------------------------------------------------------------------------------------------------------------
# 1. Data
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

load_data <- function() {
  # National panel with denominators and the suppression mode (rate_used = published rate, or k / pop13 x 1e5 for a
  # suppressed HIV cell when the mode includes bounds).
  panel <- read_pq(file.path(DATA_DIR, "atlas", "atlas_county_panel.parquet"))
  pop <- read_pq(file.path(DATA_DIR, "population", "county_population.parquet"))
  panel$year <- as.integer(panel$year); pop$year <- as.integer(pop$year)
  tot <- setNames(pop[pop$source == "atlas_total", c("fips", "year", "population")], c("fips", "year", "pop_total"))
  p13 <- setNames(pop[pop$source == "atlas_13plus", c("fips", "year", "population")], c("fips", "year", "pop13"))
  den <- merge(tot, p13, by = c("fips", "year"), all = TRUE)
  key <- paste(panel$fips, panel$year); dk <- paste(den$fips, den$year)
  panel$pop_total <- den$pop_total[match(key, dk)]
  panel$pop13 <- den$pop13[match(key, dk)]                  # keeps the panel's row order (as a left join does)
  panel$population <- ifelse(panel$disease %in% HIV, panel$pop13, panel$pop_total)
  panel$rate_used <- as.numeric(panel$rate); panel$is_bound <- FALSE
  if (CONFIG$mode != "exclude") {
    val <- CONFIG$suppression_cases / panel$pop13 * 1e5
    ok <- panel$obs_status == "suppressed" & panel$disease %in% HIV & is.na(panel$rate) & !is.na(val) &
          !is.na(panel$pop13) & panel$pop13 > 0
    panel$rate_used[ok] <- val[ok]; panel$is_bound[ok] <- TRUE
  }
  info <- read_pq(file.path(DATA_DIR, "geo", "county_info.parquet"))
  info <- info[!duplicated(info$fips), ]
  adj <- read_pq(file.path(DATA_DIR, "geo", "adjacency.parquet"))
  list(df = panel, info = info, adj = adj)
}

# ---------------------------------------------------------------------------------------------------------------------
# 2. Neighbours, spatial lags, Moran's I
# ---------------------------------------------------------------------------------------------------------------------
haversine <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * EARTH_KM * asin(sqrt(pmin(pmax(a, 0), 1)))
}

edges <- function(focal, info, adj, spec) {
  # Directed edges (fips, nbr, w): contiguity (w = 1), k nearest centroids (w = 1) or every centroid within the band
  # (w = 1 / distance); neighbours in other states allowed when cross_state.
  st <- setNames(info$state, info$fips)
  if (spec$weights == "queen") {
    e <- adj[adj$fips %in% focal, c("fips", "nbr")]
    e$w <- rep(1, nrow(e))
  } else {
    cand <- if (spec$cross_state) info else info[info$state %in% unique(st[intersect(focal, info$fips)]), ]
    foc <- intersect(focal, info$fips)
    fi <- info[match(foc, info$fips), ]
    rows <- list()
    for (i in seq_along(foc)) {
      di <- haversine(fi$lon[i], fi$lat[i], cand$lon, cand$lat)
      di[cand$fips == foc[i]] <- Inf
      if (spec$weights == "knn") {
        j <- order(di)[seq_len(spec$k)]
        rows[[i]] <- data.frame(fips = foc[i], nbr = cand$fips[j], w = 1)
      } else {
        j <- which(di <= spec$band_km)
        rows[[i]] <- data.frame(fips = rep(foc[i], length(j)), nbr = cand$fips[j], w = 1 / pmax(di[j], 1))
      }
    }
    e <- do.call(rbind, rows)
  }
  if (!spec$cross_state) e <- e[unname(st[e$fips]) == unname(st[e$nbr]), ]
  rownames(e) <- NULL
  e
}

spatial_lag <- function(values, e) {
  # W x_t = sum_j w_ij x_jt / sum_j w_ij over the neighbours j observed that year.
  v <- values[!is.na(values$value), c("fips", "year", "value")]
  names(v) <- c("nbr", "year", "x")
  m <- merge(e, v, by = "nbr")
  if (!nrow(m)) return(data.frame(fips = character(0), year = integer(0), wlag = numeric(0)))
  k <- paste(m$fips, m$year, sep = "|")
  num <- tapply(m$w * m$x, k, sum); den <- tapply(m$w, k, sum)
  parts <- do.call(rbind, strsplit(names(num), "|", fixed = TRUE))
  data.frame(fips = parts[, 1], year = as.integer(parts[, 2]), wlag = as.vector(num / den[names(num)]))
}

weight_matrix <- function(fips, e) {
  W <- matrix(0, length(fips), length(fips))
  sub <- e[e$fips %in% fips & e$nbr %in% fips, ]
  if (nrow(sub)) W[cbind(match(sub$fips, fips), match(sub$nbr, fips))] <- sub$w
  rs <- rowSums(W)
  W[rs > 0, ] <- W[rs > 0, ] / rs[rs > 0]
  W
}

morans_i <- function(z, W, permutations, seed) {
  # I = (n / S0) z'Wz / z'z (z centred, isolated units dropped), permutation pseudo p-value, normal z-score.
  keep <- rowSums(W) > 0 & is.finite(z)
  z <- z[keep]; W <- W[keep, keep, drop = FALSE]
  rs <- rowSums(W); W[rs > 0, ] <- W[rs > 0, ] / rs[rs > 0]
  n <- length(z)
  if (n < 4 || isTRUE(all.equal(z, rep(mean(z), n))))
    return(data.frame(I = NA_real_, EI = NA_real_, p_sim = NA_real_, z_norm = NA_real_, n = n))
  zc <- z - mean(z); S0 <- sum(W)
  stat <- function(v) (n / S0) * sum(v * (W %*% v)) / sum(v * v)
  I <- stat(zc)
  set.seed(seed)
  sims <- replicate(permutations, stat(sample(zc)))
  larger <- sum(sims >= I); larger <- min(larger, permutations - larger)
  EI <- -1 / (n - 1)
  S1 <- 0.5 * sum((W + t(W))^2); S2 <- sum((rowSums(W) + colSums(W))^2)
  VI <- (n * n * S1 - n * S2 + 3 * S0 * S0) / ((n * n - 1) * S0 * S0) - EI^2
  data.frame(I = I, EI = EI, p_sim = (larger + 1) / (permutations + 1),
             z_norm = if (VI > 0) (I - EI) / sqrt(VI) else NA_real_, n = n)
}

local_morans <- function(z, W, permutations, seed = 0, alpha = 0.05) {
  # I_i = (z_i / m2) sum_j w_ij z_j with conditional-permutation pseudo p-values; quadrants HH, LL, LH, HL.
  n <- length(z); zc <- z - mean(z); m2 <- sum(zc^2) / n
  rs <- rowSums(W); Wr <- W; Wr[rs > 0, ] <- W[rs > 0, ] / rs[rs > 0]
  lag <- as.vector(Wr %*% zc); Ii <- zc * lag / m2
  set.seed(seed)
  p <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    nb <- which(Wr[i, ] > 0)
    if (!length(nb)) next
    others <- setdiff(seq_len(n), i)
    sims <- replicate(permutations, zc[i] * sum(zc[sample(others, length(nb))] * Wr[i, nb]) / m2)
    larger <- sum(sims >= Ii[i]); larger <- min(larger, permutations - larger)
    p[i] <- (larger + 1) / (permutations + 1)
  }
  quad <- ifelse(zc > 0, ifelse(lag > 0, "HH", "HL"), ifelse(lag > 0, "LH", "LL"))
  quad[is.na(p)] <- "no neighbours"
  data.frame(Ii = Ii, lag = lag, p_sim = p, quadrant = quad,
             cluster = ifelse(is.na(p), "no neighbours", ifelse(p < alpha, quad, "n.s.")))
}

# ---------------------------------------------------------------------------------------------------------------------
# 3. Design matrix: one row per county x year (sorted by county, then year); y = log(1 + rate)
# ---------------------------------------------------------------------------------------------------------------------
shift_in <- function(v, g, k) {                  # value k rows earlier within the same county
  i <- seq_along(v) - k
  ok <- i >= 1
  ok[ok] <- g[i[ok]] == g[ok]
  out <- rep(NA_real_, length(v)); out[ok] <- v[i[ok]]
  out
}

fill_in <- function(v, g) {                      # forward fill, then backward fill, within county
  ave(v, g, FUN = function(x) {
    if (all(is.na(x))) return(x)
    i <- cummax(ifelse(is.na(x), 0, seq_along(x))); x <- ifelse(i > 0, x[pmax(i, 1)], NA)
    r <- rev(x); j <- cummax(ifelse(is.na(r), 0, seq_along(r))); rev(ifelse(j > 0, r[pmax(j, 1)], NA))
  })
}

county_size <- function(df, fips, target, grid) {
  # Median over the measures sharing the target's denominator of cases / rate x 1e5, carried within the county.
  group <- if (startsWith(target, "hiv")) HIV else c("chlamydia", "gonorrhea", "syphilis")
  d <- df[df$fips %in% fips & df$disease %in% group, ]
  imp <- ifelse(!is.na(d$rate) & d$rate > 0 & !is.na(d$cases), d$cases / d$rate * 1e5, NA)
  k <- paste(d$fips, d$year, sep = "|")
  med <- tapply(imp, k, function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  parts <- do.call(rbind, strsplit(names(med), "|", fixed = TRUE))
  s <- data.frame(fips = parts[, 1], year = as.integer(parts[, 2]), v = as.vector(med))
  s <- s[order(s$fips, s$year), ]
  s$v <- fill_in(s$v, s$fips)
  v <- s$v[match(paste(grid$fips, grid$year), paste(s$fips, s$year))]
  v <- fill_in(v, grid$fips)
  log(shift_in(v, grid$fips, 1))
}

design_matrix <- function(D, fips, spec) {
  df <- D$df
  keys <- unique(c(spec$target, setdiff(spec$covariates, spec$target)))
  d <- df[df$disease %in% keys & df$fips %in% fips, ]
  fl <- sort(unique(d$fips)); yrs <- min(d$year):(max(d$year) + 1)
  grid <- data.frame(fips = rep(fl, each = length(yrs)), year = rep(yrs, length(fl)))
  gk <- paste(grid$fips, grid$year)
  col_of <- function(dis, col) { s <- d[d$disease == dis, ]; v <- rep(NA, nrow(grid))
    v[match(paste(s$fips, s$year), gk)] <- s[[col]]; v }
  logr <- lapply(setNames(keys, keys), function(j) log1p(as.numeric(col_of(j, "rate_used"))))
  X <- list()
  for (k in seq_len(spec$lags)) X[[feature_name(spec$target, k)]] <- shift_in(logr[[spec$target]], grid$fips, k)
  for (c in spec$covariates) if (c %in% d$disease && c != spec$target)
    for (k in seq_len(spec$cross_lags)) X[[feature_name(c, k)]] <- shift_in(logr[[c]], grid$fips, k)
  if (length(spec$spatial)) {
    e <- edges(fl, D$info, D$adj, spec)
    nat <- df[df$disease %in% keys, c("fips", "year", "disease", "rate_used")]
    nat$value <- log1p(nat$rate_used)
    dis <- c(if ("own" %in% spec$spatial) spec$target,
             if ("cov" %in% spec$spatial) setdiff(spec$covariates, spec$target))
    for (j in dis) {
      wl <- spatial_lag(nat[nat$disease == j, ], e)
      v <- wl$wlag[match(gk, paste(wl$fips, wl$year))]
      for (k in seq_len(if (j == spec$target) spec$spatial_lags else 1)) X[[wfeature_name(j, k)]] <- shift_in(v, grid$fips, k)
    }
  }
  if (spec$mode != "exclude") {
    b <- col_of(spec$target, "is_bound"); b[is.na(b)] <- FALSE
    sb <- shift_in(as.numeric(b), grid$fips, 1); sb[is.na(sb)] <- 0
    X[[paste0(SHORT[[spec$target]], " t-1 is a bound")]] <- sb
  }
  list(X = as.data.frame(X, check.names = FALSE), y = logr[[spec$target]], grid = grid,
       size = county_size(df, fips, spec$target, grid))
}

interaction_pairs <- function(spec, cols) {
  own1 <- feature_name(spec$target, 1)
  covs <- sapply(setdiff(spec$covariates, spec$target), feature_name, lag = 1)
  pairs <- list()
  if ("own_x_cov" %in% spec$interactions) pairs <- c(pairs, lapply(covs, function(c) c(own1, c)))
  if ("cov_x_cov" %in% spec$interactions && length(covs) > 1) pairs <- c(pairs, combn(covs, 2, simplify = FALSE))
  if ("own_x_wown" %in% spec$interactions) pairs <- c(pairs, list(c(own1, wfeature_name(spec$target, 1))))
  Filter(function(p) all(p %in% cols), pairs)
}

# ---------------------------------------------------------------------------------------------------------------------
# 4. Pipeline: median imputation + missing indicators -> centred interactions -> standardisation -> penalised model
# ---------------------------------------------------------------------------------------------------------------------
prep_fit <- function(X, pairs) {
  med <- sapply(X, function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE))
  keep <- names(X)[!is.na(med)]                       # columns with no observed value are dropped
  ind <- names(X)[colSums(is.na(X)) > 0]              # an indicator for every column with a missing value
  st <- list(med = med, keep = keep, ind = ind, pairs = list(), means = numeric(0))
  Z <- prep_apply(st, X)
  st$pairs <- Filter(function(p) all(p %in% colnames(Z)), pairs)
  pc <- unique(unlist(st$pairs))
  st$means <- if (length(pc)) colMeans(Z[, pc, drop = FALSE]) else numeric(0)
  st
}

prep_apply <- function(st, X) {
  Z <- as.matrix(X[, st$keep, drop = FALSE])
  for (c in st$keep) { v <- Z[, c]; v[is.na(v)] <- st$med[[c]]; Z[, c] <- v }
  if (length(st$ind)) {
    I <- 1 * is.na(as.matrix(X[, st$ind, drop = FALSE]))
    colnames(I) <- paste0("missingindicator_", st$ind)
    Z <- cbind(Z, I)
  }
  if (length(st$pairs)) {
    P <- sapply(st$pairs, function(p) (Z[, p[1]] - st$means[[p[1]]]) * (Z[, p[2]] - st$means[[p[2]]]))
    P <- matrix(P, nrow = nrow(Z))
    colnames(P) <- sapply(st$pairs, function(p) paste(p[1], "×", p[2]))
    Z <- cbind(Z, P)
  }
  Z
}

scaler_fit <- function(Z) {
  n <- nrow(Z); mu <- colMeans(Z); v <- colMeans(sweep(Z, 2, mu)^2)
  s <- sqrt(v); s[v <= n * EPS * v + (n * mu * EPS)^2] <- 1          # constant columns are left unscaled
  list(mu = mu, s = s)
}
scaler_apply <- function(sc, Z) sweep(sweep(Z, 2, sc$mu), 2, sc$s, "/")

transform_fit <- function(X, pairs) {
  st <- prep_fit(X, pairs); Z <- prep_apply(st, X); sc <- scaler_fit(Z)
  list(st = st, sc = sc, Xs = scaler_apply(sc, Z))
}
transform_apply <- function(tf, X) scaler_apply(tf$sc, prep_apply(tf$st, X))

ridge_fit <- function(Xs, y, alpha) {                # sklearn Ridge: min ||y - b0 - Xb||^2 + alpha ||b||^2
  xm <- colMeans(Xs); ym <- mean(y); Xc <- sweep(Xs, 2, xm)
  b <- solve(crossprod(Xc) + alpha * diag(ncol(Xs)), crossprod(Xc, y - ym))
  list(coef = as.vector(b), intercept = ym - sum(xm * b))
}

enet_fit <- function(Xs, y, alphas, l1) {
  # sklearn's (1/2n)||y - b0 - Xb||^2 + a[l1 ||b||_1 + (1 - l1)/2 ||b||^2] through glmnet on standardised y.
  my <- mean(y); sy <- sqrt(mean((y - my)^2))
  if (sy == 0) return(lapply(alphas, function(a) list(coef = rep(0, ncol(Xs)), intercept = my)))
  ys <- (y - my) / sy
  s1 <- l1 / sy + 1 - l1
  a_glm <- if (l1 >= 1) 1 else min((l1 / sy) / s1, 1)
  fit <- glmnet::glmnet(Xs, ys, family = "gaussian", alpha = a_glm, lambda = alphas * s1,
                        standardize = FALSE, intercept = TRUE, thresh = 1e-14, maxit = 1e7)
  B <- as.matrix(fit$beta); a0 <- fit$a0
  lapply(seq_along(alphas), function(k) list(coef = sy * B[, k], intercept = my + sy * a0[k]))
}

predict_lin <- function(m, Xs) as.vector(Xs %*% m$coef + m$intercept)

year_folds <- function(years) {
  # Year-blocked folds, as scikit-learn's GroupKFold assigns them: years sorted by row count (largest first, ties to
  # the later year), each placed in the fold with the fewest rows so far.
  n_splits <- min(K$cv_folds, length(unique(years)))
  uniq <- sort(unique(years)); gidx <- match(years, uniq); counts <- tabulate(gidx, length(uniq))
  rows <- rep(0, n_splits); g2f <- integer(length(uniq))
  for (gi in rev(order(counts))) { f <- which.min(rows); rows[f] <- rows[f] + counts[gi]; g2f[gi] <- f }
  fold <- g2f[gidx]
  lapply(seq_len(n_splits), function(f) list(tr = which(fold != f), te = which(fold == f)))
}

ridge_alpha_by_cv <- function(Xs, y, folds, alphas) {
  score <- rep(0, length(alphas))
  use_sse <- any(sapply(folds, function(f) length(f$te) < 2))
  for (f in folds) {
    xm <- colMeans(Xs[f$tr, , drop = FALSE]); ym <- mean(y[f$tr])
    s <- svd(sweep(Xs[f$tr, , drop = FALSE], 2, xm))
    uty <- as.vector(crossprod(s$u, y[f$tr] - ym))
    Xte <- sweep(Xs[f$te, , drop = FALSE], 2, xm)
    for (a in seq_along(alphas)) {
      coef <- s$v %*% ((s$d / (s$d^2 + alphas[a])) * uty)
      sse <- sum((as.vector(Xte %*% coef) + ym - y[f$te])^2)
      score[a] <- score[a] + if (use_sse) -sse else 1 - sse / sum((y[f$te] - mean(y[f$te]))^2)
    }
  }
  alphas[which.max(score)]
}

enet_cv <- function(Xs, y, folds, alphas, l1s) {
  # LassoCV / ElasticNetCV: mean held-out MSE over the folds; alphas in descending order; first minimum wins.
  alphas <- sort(alphas, decreasing = TRUE)
  best <- c(Inf, NA, NA)
  for (l1 in l1s) {
    mse <- rep(0, length(alphas))
    for (f in folds) {
      ms <- enet_fit(Xs[f$tr, , drop = FALSE], y[f$tr], alphas, l1)
      mse <- mse + sapply(ms, function(m) mean((predict_lin(m, Xs[f$te, , drop = FALSE]) - y[f$te])^2))
    }
    mse <- mse / length(folds)
    if (min(mse) < best[1]) best <- c(min(mse), alphas[which.min(mse)], l1)
  }
  list(alpha = best[2], l1 = best[3])
}

size_quantiles <- function(res, size_tr, size_te) {
  q <- c((1 - K$interval) / 2, 1 - (1 - K$interval) / 2)
  pooled <- quantile(res, q, names = FALSE, type = 7)
  lo <- rep(pooled[1], length(size_te)); hi <- rep(pooled[2], length(size_te))
  ok <- !is.na(size_tr)
  if (sum(ok) < K$size_bins * K$min_bin_rows) return(list(lo = lo, hi = hi))
  br <- quantile(size_tr[ok], seq(0, 1, length.out = K$size_bins + 1)[2:K$size_bins], names = FALSE, type = 7)
  bin_tr <- ifelse(ok, findInterval(size_tr, br), -1)
  bin_te <- ifelse(is.na(size_te), -1, findInterval(ifelse(is.na(size_te), 0, size_te), br))
  for (b in 0:(K$size_bins - 1)) {
    r <- res[bin_tr == b]
    if (length(r) >= K$min_bin_rows) {
      qq <- quantile(r, q, names = FALSE, type = 7)
      lo[bin_te == b] <- qq[1]; hi[bin_te == b] <- qq[2]
    }
  }
  list(lo = lo, hi = hi)
}

clean_feature <- function(n) ifelse(startsWith(n, "missingindicator_"),
                                    paste(sub("^missingindicator_", "", n), "suppressed/missing"), n)

fit_model <- function(name, Xtr, ytr, pairs, alpha, l1) {
  tf <- transform_fit(Xtr, pairs)
  m <- if (name == "Ridge") ridge_fit(tf$Xs, ytr, alpha) else enet_fit(tf$Xs, ytr, alpha, l1)[[1]]
  list(tf = tf, m = m)
}

# ---------------------------------------------------------------------------------------------------------------------
# 5. Rolling-origin back-test: refit for every forecast year T on years before T
# ---------------------------------------------------------------------------------------------------------------------
run_backtest <- function(D, fips, spec, models) {
  models <- intersect(MODEL_ORDER, models)
  dm <- design_matrix(D, fips, spec)
  X <- dm$X; y <- dm$y; years <- dm$grid$year
  pairs <- interaction_pairs(spec, names(X))
  df <- D$df
  ty <- df$year[df$disease == spec$target & df$fips %in% fips & !is.na(df$rate_used)]
  first_target <- min(ty) + spec$lags; last_year <- max(ty)
  own <- sapply(seq_len(spec$lags), function(k) feature_name(spec$target, k))
  obs <- !is.na(y)
  preds <- list(); fits <- list(); coefs <- list()
  for (T in (first_target + K$min_train_years):(last_year + 1)) {
    train <- years >= first_target & years < T & obs
    if (length(unique(years[train])) < 2) next
    Xtr <- X[train, , drop = FALSE]; ytr <- y[train]; Xte <- X[years == T, , drop = FALSE]
    fte <- dm$grid$fips[years == T]
    size_tr <- dm$size[train]; size_te <- dm$size[years == T]
    folds <- year_folds(years[train])
    record <- function(model, pl, q) preds[[length(preds) + 1]] <<- data.frame(model = model, fips = fte, year = T,
      pred_log = pl, lo_log = pl + q$lo, hi_log = pl + q$hi)
    first_obs <- function(M) apply(as.matrix(M), 1, function(r) { r <- r[!is.na(r)]; if (length(r)) r[1] else NA })
    last_tr <- first_obs(Xtr[, own]); last_te <- first_obs(Xte[, own])
    resid <- ytr - last_tr; has <- !is.na(resid)
    record(NAIVE, last_te, size_quantiles(resid[has], size_tr[has], size_te))
    fits[[length(fits) + 1]] <- data.frame(model = NAIVE, year = T, alpha = NA, l1_ratio = NA, n_train = sum(has),
      n_nonzero = 1, cv_rmse = sqrt(mean(resid[has]^2)), r2 = NA)
    for (name in models) {
      tf <- transform_fit(Xtr, pairs)
      if (name == "Ridge") {
        alpha <- ridge_alpha_by_cv(tf$Xs, ytr, folds, unlist(K$ridge_alphas)); l1 <- 0
      } else {
        cv <- enet_cv(tf$Xs, ytr, folds, unlist(K$sparse_alphas), if (name == "LASSO") 1 else unlist(K$l1_ratios))
        alpha <- cv$alpha; l1 <- cv$l1
      }
      m <- if (name == "Ridge") ridge_fit(tf$Xs, ytr, alpha) else enet_fit(tf$Xs, ytr, alpha, l1)[[1]]
      oof <- rep(NA_real_, length(ytr))
      for (f in folds) {
        fm <- fit_model(name, Xtr[f$tr, , drop = FALSE], ytr[f$tr], pairs, alpha, l1)
        oof[f$te] <- predict_lin(fm$m, transform_apply(fm$tf, Xtr[f$te, , drop = FALSE]))
      }
      res <- ytr - oof
      record(name, predict_lin(m, transform_apply(tf, Xte)), size_quantiles(res, size_tr, size_te))
      fitted <- predict_lin(m, tf$Xs)
      fits[[length(fits) + 1]] <- data.frame(model = name, year = T, alpha = alpha, l1_ratio = l1,
        n_train = length(ytr), n_nonzero = sum(abs(m$coef) > 1e-10), cv_rmse = sqrt(mean(res^2)),
        r2 = 1 - sum((ytr - fitted)^2) / sum((ytr - mean(ytr))^2))
      coefs[[length(coefs) + 1]] <- data.frame(model = name, year = T, feature = clean_feature(colnames(tf$Xs)),
                                               coef = m$coef, check.names = FALSE)
    }
  }
  p <- do.call(rbind, preds)
  for (c in c("pred", "lo", "hi")) p[[c]] <- pmax(expm1(p[[paste0(c, "_log")]]), 0)
  list(preds = p, fits = do.call(rbind, fits), coefs = if (length(coefs)) do.call(rbind, coefs) else data.frame(),
       n_features = ncol(X) + length(pairs))
}

# ---------------------------------------------------------------------------------------------------------------------
# 6. Scoring, model choice, basket totals, specification comparison
# ---------------------------------------------------------------------------------------------------------------------
actuals <- function(df, fips, target) df[df$disease == target & df$fips %in% fips,
  c("fips", "county", "year", "rate", "rate_used", "is_bound", "cases", "population", "obs_status")]

backtest_errors <- function(preds, actual) {
  a <- actual[!is.na(actual$rate), c("fips", "year", "rate")]
  out <- merge(preds[!is.na(preds$pred_log), ], a, by = c("fips", "year"))
  nm <- length(unique(preds$model))
  k <- paste(out$fips, out$year)
  out <- out[ave(match(out$model, unique(out$model)), k, FUN = function(v) length(unique(v))) == nm, ]
  out$err_log <- out$pred_log - log1p(out$rate)
  out$abs_err <- abs(out$pred - out$rate)
  out$covered <- out$rate >= out$lo & out$rate <= out$hi
  out
}

rmse_by <- function(e) tapply(e$err_log, e$model, function(s) sqrt(mean(s^2)))

model_comparison <- function(bt, actual, county, year_t, models) {
  # Preferred model: lowest county back-test RMSE (pool if fewer than 3 county years); ties within 2% go to the model
  # with fewer non-zero coefficients.
  models <- intersect(MODEL_ORDER, models)
  ea <- backtest_errors(bt$preds[bt$preds$year <= year_t, ], actual)
  ce <- ea[ea$fips == county, ]
  fn <- bt$fits[bt$fits$year == year_t + 1, ]
  basis <- rmse_by(if (length(unique(ce$year)) >= K$min_county_backtest) ce else ea)
  sc <- basis[models]
  pick <- ""
  if (!all(is.na(sc))) {
    tied <- names(sc)[!is.na(sc) & sc <= min(sc, na.rm = TRUE) * (1 + K$tie_tolerance)]
    nz <- sapply(tied, function(m) { v <- fn$n_nonzero[fn$model == m]; if (length(v)) v else Inf })
    pick <- tied[order(nz, sc[tied])][1]
  }
  pc <- bt$preds[bt$preds$fips == county, ]
  ca <- actual[actual$fips == county, ]
  g <- function(m, y, col) { v <- pc[[col]][pc$model == m & pc$year == y]; if (length(v)) v else NA }
  act <- function(y) { v <- ca$rate[ca$year == y]; if (length(v)) v else NA }
  rows <- lapply(c(models, NAIVE), function(m) {
    e <- ce[ce$model == m, ]; a <- ea[ea$model == m, ]; f <- fn[fn$model == m, ]
    fv <- function(k) if (nrow(f)) f[[k]] else NA
    r <- data.frame(model = m, preferred = m == pick, f1 = g(m, year_t + 1, "pred"), lo1 = g(m, year_t + 1, "lo"),
      hi1 = g(m, year_t + 1, "hi"), a1 = act(year_t + 1), f0 = g(m, year_t, "pred"), a0 = act(year_t),
      county_years = nrow(e), county_rmse_log = if (nrow(e)) sqrt(mean(e$err_log^2)) else NA,
      county_mae = if (nrow(e)) mean(e$abs_err) else NA, county_coverage = if (nrow(e)) mean(e$covered) else NA,
      pool_rmse_log = if (nrow(a)) sqrt(mean(a$err_log^2)) else NA, alpha = fv("alpha"), l1_ratio = fv("l1_ratio"),
      n_nonzero = fv("n_nonzero"), cv_rmse = fv("cv_rmse"), r2 = fv("r2"), n_train = fv("n_train"))
    names(r)[3:8] <- c(paste0("forecast_", year_t + 1), paste0("lo_", year_t + 1), paste0("hi_", year_t + 1),
                       paste0("actual_", year_t + 1), paste0("forecast_", year_t), paste0("actual_", year_t))
    r
  })
  list(table = do.call(rbind, rows), pick = pick)
}

basket_total <- function(preds, actual, basket) {
  p <- preds[preds$fips %in% basket & !is.na(preds$pred), ]
  ak <- paste(actual$fips, actual$year); pk <- paste(p$fips, p$year)
  p$pop <- actual$population[match(pk, ak)]; p$rate <- actual$rate[match(pk, ak)]
  p <- p[!is.na(p$pop), ]
  rows <- lapply(split(p, list(p$model, p$year), drop = TRUE), function(g) {
    obs <- g[!is.na(g$rate), ]; use <- if (nrow(obs)) obs else g; w <- use$pop / sum(use$pop)
    data.frame(model = g$model[1], year = g$year[1], pred = sum(use$pred * w), lo = sum(use$lo * w),
               hi = sum(use$hi * w), actual = if (nrow(obs)) sum(use$rate * w) else NA, n = nrow(use))
  })
  out <- do.call(rbind, rows); out[order(out$model, out$year), ]
}

ablation_specs <- function(spec) {
  out <- list(`Own lags only` = modifyList(spec, list(covariates = character(0), interactions = character(0),
                                                      spatial = character(0))))
  if (length(spec$covariates)) {
    out[["+ STI covariates"]] <- modifyList(spec, list(interactions = character(0), spatial = character(0)))
    if (length(spec$interactions)) out[["+ interactions"]] <- modifyList(spec, list(spatial = character(0)))
  }
  if (length(spec$spatial))
    out[["+ neighbour lags"]] <- if (length(spec$interactions)) modifyList(spec, list(interactions = character(0))) else spec
  out[["Full specification"]] <- spec
  out[!duplicated(lapply(out, function(s) paste(capture.output(dput(s)), collapse = "")))]
}

compare_specs <- function(D, fips, spec, model) {
  specs <- ablation_specs(spec)
  errs <- list(); nfeat <- list(); first <- NULL
  for (lab in names(specs)) {
    bt <- run_backtest(D, fips, specs[[lab]], model)
    if (is.null(first)) first <- bt
    errs[[lab]] <- backtest_errors(bt$preds[bt$preds$model == model, ], actuals(D$df, fips, spec$target))
    nfeat[[lab]] <- bt$n_features
  }
  errs[["Naive (last value)"]] <- backtest_errors(first$preds[first$preds$model == NAIVE, ],
                                                  actuals(D$df, fips, spec$target))
  keys <- Reduce(intersect, lapply(errs, function(e) paste(e$fips, e$year)))
  rows <- lapply(names(errs), function(lab) {
    e <- errs[[lab]]; e <- e[paste(e$fips, e$year) %in% keys, ]
    data.frame(Specification = lab, `RMSE (log)` = sqrt(mean(e$err_log^2)), `MAE per 100k` = mean(e$abs_err),
               `95% coverage` = mean(e$covered), `County-years` = nrow(e),
               Features = if (is.null(nfeat[[lab]])) 1 else nfeat[[lab]], check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  out$`Skill vs naive` <- 1 - out$`RMSE (log)` / out$`RMSE (log)`[out$Specification == "Naive (last value)"]
  out
}

# ---------------------------------------------------------------------------------------------------------------------
# 7. Figures (ggplot2)
# ---------------------------------------------------------------------------------------------------------------------
figures <- function(bt, actual, basket, names_of, totals, moran) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) { message("(figures skipped: install ggplot2)"); return() }
  library(ggplot2)
  cols <- c(Ridge = "#2a78d6", LASSO = "#eb6834", `Elastic net` = "#1baf7a", setNames("#77756f", NAIVE))
  show <- head(basket, 12)
  if (length(show)) {
    p <- bt$preds[bt$preds$fips %in% show, ]; p$county <- names_of[p$fips]
    p$lt <- ifelse(p$model == NAIVE, "dotdash", "dotted")
    # Published years: dots joined by a solid line (one group per run of consecutive years). Suppressed or
    # unpublished years are gaps, bridged by a dashed segment from the last published value before the gap to the
    # first after it.
    a <- actual[actual$fips %in% show & !is.na(actual$rate), ]
    a <- a[order(a$fips, a$year), ]; a$county <- names_of[a$fips]
    brk <- if (nrow(a)) c(TRUE, diff(a$year) != 1 | a$fips[-1] != a$fips[-nrow(a)]) else logical(0)
    a$run <- cumsum(brk)                                   # one id per run of consecutive published years
    nx <- c(a$fips[-1], NA) == a$fips & c(a$year[-1], NA) - a$year > 1
    br <- data.frame(county = a$county[which(nx)], x = a$year[which(nx)], xend = a$year[which(nx) + 1],
                     y = a$rate[which(nx)], yend = a$rate[which(nx) + 1])
    m1 <- p[p$model == CONFIG$models[[1]], ]
    g <- ggplot() + geom_ribbon(data = m1, aes(year, ymin = lo, ymax = hi), fill = cols[[CONFIG$models[[1]]]], alpha = 0.15) +
      geom_line(data = p, aes(year, pred, colour = model, linetype = lt)) + scale_linetype_identity() +
      geom_point(data = a, aes(year, rate), size = 0.8) + geom_line(data = a, aes(year, rate, group = run))
    if (nrow(br)) g <- g + geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = yend), linetype = "dashed")
    g <- g +
      facet_wrap(~county, scales = "free_y", ncol = 3) + scale_colour_manual(values = cols) +
      theme_minimal(base_size = 8) + labs(x = NULL, y = "Rate per 100,000", colour = NULL)
    ggsave(file.path(OUT_DIR, "fig_forecasts.png"), g, width = 11, height = 3 * ceiling(length(show) / 3), dpi = 150)
  }
  if (!is.null(totals) && nrow(totals)) {
    totals$lt <- ifelse(totals$model == NAIVE, "dotdash", "dotted")
    g <- ggplot(totals, aes(year)) + geom_line(aes(y = pred, colour = model, linetype = lt)) +
      scale_linetype_identity() +
      geom_point(data = totals[!is.na(totals$actual), ], aes(y = actual)) + scale_colour_manual(values = cols) + theme_minimal(base_size = 9) +
      labs(x = NULL, y = "Rate per 100,000", colour = NULL, title = "Selected counties: population-weighted rate")
    ggsave(file.path(OUT_DIR, "fig_basket_total.png"), g, width = 7, height = 4, dpi = 150)
  }
  if (!is.null(moran) && nrow(moran)) {
    g <- ggplot(moran, aes(year, I)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line() + geom_point() +
      theme_minimal(base_size = 9) + labs(x = NULL, title = "Global Moran's I of log(1 + rate)")
    ggsave(file.path(OUT_DIR, "fig_moran.png"), g, width = 7, height = 3.5, dpi = 150)
  }
}

# ---------------------------------------------------------------------------------------------------------------------
# 8. Run everything and write the outputs
# ---------------------------------------------------------------------------------------------------------------------
write_out <- function(d, name) write.csv(d, file.path(OUT_DIR, name), row.names = FALSE, na = "")

main <- function() {
  check_inputs()
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  D <- load_data()
  spec <- CONFIG[c("target", "covariates", "lags", "cross_lags", "interactions", "spatial", "spatial_lags",
                   "weights", "k", "band_km", "cross_state", "mode")]
  for (s in c("covariates", "interactions", "spatial")) spec[[s]] <- as.character(unlist(spec[[s]]))
  pool <- unlist(CONFIG$pool); models <- unlist(CONFIG$models); year_t <- CONFIG$year_t
  parts <- lapply(models, function(m) run_backtest(D, pool, spec, m))
  preds <- do.call(rbind, lapply(parts, `[[`, "preds"))
  preds <- preds[!duplicated(preds[, c("model", "fips", "year")]), ]
  fits <- do.call(rbind, lapply(parts, `[[`, "fits")); fits <- fits[!duplicated(fits[, c("model", "year")]), ]
  coefs <- do.call(rbind, lapply(parts, `[[`, "coefs"))
  bt <- list(preds = preds, fits = fits, coefs = coefs)
  actual <- actuals(D$df, pool, spec$target)
  names_of <- setNames(actual$county, actual$fips)[!duplicated(actual$fips)]
  write_out(preds, "predictions.csv"); write_out(fits, "fits.csv"); write_out(coefs, "coefficients.csv")
  e0 <- backtest_errors(preds[preds$year <= year_t, ], actual)
  summ <- do.call(rbind, lapply(split(e0, e0$model), function(g) data.frame(model = g$model[1],
    rmse_log = sqrt(mean(g$err_log^2)), mae = mean(g$abs_err), coverage = mean(g$covered), county_years = nrow(g))))
  write_out(summ, "backtest_summary.csv")
  if (nzchar(CONFIG$county)) {
    mc <- model_comparison(bt, actual, CONFIG$county, year_t, models)
    write_out(mc$table, "model_comparison.csv")
    message("Preferred model for ", names_of[[CONFIG$county]], ": ", mc$pick)
  }
  totals <- basket_total(preds, actual, unlist(CONFIG$basket))
  write_out(totals, "basket_total.csv")

  e <- edges(pool, D$info, D$adj, spec)
  mor <- list()
  for (yr in sort(unique(actual$year))) {
    g <- actual[actual$year == yr & !is.na(actual$rate), ]
    if (nrow(g) >= 5) mor[[length(mor) + 1]] <- cbind(year = yr, morans_i(log1p(g$rate), weight_matrix(g$fips, e),
                                                                         K$moran_permutations, yr))
  }
  moran <- do.call(rbind, mor)
  write_out(moran, "moran_by_year.csv")
  err <- backtest_errors(preds[preds$model == models[1], ], actual)
  rr <- list()
  for (yr in sort(unique(err$year))) {
    g <- err[err$year == yr, ]
    if (nrow(g) >= 5) rr[[length(rr) + 1]] <- cbind(year = yr, morans_i(g$err_log, weight_matrix(g$fips, e),
                                                                       K$moran_permutations, yr))
  }
  if (length(rr)) write_out(do.call(rbind, rr), "residual_moran.csv")
  v <- actual[actual$year == year_t & !is.na(actual$rate) & actual$fips %in% pool, ]
  if (nrow(v) >= 3) {
    li <- local_morans(log1p(v$rate), weight_matrix(v$fips, e), K$lisa_permutations)
    write_out(cbind(fips = v$fips, value = log1p(v$rate), li), "lisa.csv")
  }
  if (isTRUE(CONFIG$run_ablation))
    write_out(compare_specs(D, pool, spec, if (nzchar(CONFIG$ablation_model)) CONFIG$ablation_model else models[1]),
              "spec_comparison.csv")
  figures(bt, actual, unlist(CONFIG$basket), names_of, totals, moran)
  if (requireNamespace("jsonlite", quietly = TRUE))
    writeLines(jsonlite::toJSON(CONFIG, auto_unbox = TRUE, pretty = TRUE, digits = NA),
               file.path(OUT_DIR, "config_used.json"))
  message("Outputs written to ", OUT_DIR)
}

main()
