# ASEAN Climate & MLE Workbench: global.R (Refactored from groupRcompstats.R)
# Needs: shiny (uses zero external UI/plotting packages; pure base R graphics + custom CSS)
library(shiny)

# 1. DATA LOADING AND CLEANING ----
# Cleaning: skip 12 metadata rows, recode -999 to NA, parse YEAR + DOY, classify ASEAN monsoon seasons
load_and_clean_climate <- function(
    csv_path = "data/POWER_Point_Daily_19810101_20261209_021d96N_096d09E_LST.csv"
) {
  climate_vars <- c("T2M", "RH2M", "WS10M", "PRECTOTCORR")
  
  # Search common relative locations before falling back to simulated dataset
  candidates <- c(
    csv_path,
    "POWER_Point_Daily_19810101_20261209_021d96N_096d09E_LST.csv",
    "/Users/manashmr/Downloads/POWER_Point_Daily_19810101_20261209_021d96N_096d09E_LST.csv"
  )
  found <- candidates[file.exists(candidates)]
  
  if (length(found) > 0L) {
    raw_df <- read.csv(found[1], skip = 12, stringsAsFactors = FALSE)
    for (col in climate_vars) {
      raw_df[[col]][raw_df[[col]] == -999 | raw_df[[col]] == -999.0] <- NA_real_
    }
    raw_df$date <- as.Date(sprintf("%04d-%03d", raw_df$YEAR, raw_df$DOY), format = "%Y-%j")
    raw_df <- raw_df[order(raw_df$date), ]
    raw_df$month <- as.integer(format(raw_df$date, "%m"))
    raw_df$season <- factor(
      ifelse(
        raw_df$month %in% c(6, 7, 8, 9), "SW_Monsoon",
        ifelse(raw_df$month %in% c(11, 12, 1, 2), "NE_Cool_Dry", "Hot_PreMonsoon")
      ),
      levels = c("Hot_PreMonsoon", "SW_Monsoon", "NE_Cool_Dry")
    )
    return(raw_df)
  }
  
  # Fallback simulated dataset if CSV is not present (n = 18,250 days)
  set.seed(3409)
  n_sim <- 18250L
  dates <- seq.Date(from = as.Date("1976-01-01"), by = "day", length.out = n_sim)
  months <- as.integer(format(dates, "%m"))
  seasons <- factor(
    ifelse(
      months %in% c(6, 7, 8, 9), "SW_Monsoon",
      ifelse(months %in% c(11, 12, 1, 2), "NE_Cool_Dry", "Hot_PreMonsoon")
    ),
    levels = c("Hot_PreMonsoon", "SW_Monsoon", "NE_Cool_Dry")
  )
  data.frame(
    date = dates,
    month = months,
    season = seasons,
    T2M = rnorm(n_sim, mean = 28, sd = 3),
    RH2M = pmin(pmax(rnorm(n_sim, mean = 72, sd = 10), 5), 100),
    WS10M = rgamma(n_sim, shape = 3.0, rate = 1.0),
    PRECTOTCORR = ifelse(runif(n_sim) < 0.35, 0, rgamma(n_sim, shape = 2.5, rate = 0.5)),
    stringsAsFactors = FALSE
  )
}

CLIMATE_DATA <- load_and_clean_climate()

VARS <- c(
  "Air Temperature (T2M)"    = "T2M",
  "Relative Humidity (RH2M)" = "RH2M",
  "Wind Speed (WS10M)"       = "WS10M",
  "Precipitation (PRECTOT)"  = "PRECTOTCORR"
)

VAR_META <- list(
  T2M         = list(name = "Air Temperature (2m)",   short = "Temperature", unit = "°C",     color = "#c44d34", soft = "#f9ebe7"),
  RH2M        = list(name = "Relative Humidity (2m)", short = "Humidity",    unit = "%",      color = "#216e8c", soft = "#e6f2f6"),
  WS10M       = list(name = "Wind Speed (10m)",       short = "Wind Speed",  unit = "m/s",    color = "#247659", soft = "#e7f4ef"),
  PRECTOTCORR = list(name = "Daily Precipitation",    short = "Rainfall",    unit = "mm/day", color = "#544c8f", soft = "#eeedf7")
)

SEASON_LABELS <- c(
  "All"            = "Full Annual Cycle",
  "Hot_PreMonsoon" = "Hot / Pre-Monsoon (Mar–May, Oct)",
  "SW_Monsoon"     = "Southwest Monsoon (Jun–Sep)",
  "NE_Cool_Dry"    = "Northeast Cool & Dry (Nov–Feb)"
)

SEASON_SHORT <- c(
  "Hot_PreMonsoon" = "Hot / Pre",
  "SW_Monsoon"     = "SW Monsoon",
  "NE_Cool_Dry"    = "NE Cool-Dry"
)

get_sample <- function(var_col, season_choice, dist_choice, positive_only = FALSE) {
  df <- CLIMATE_DATA
  if (season_choice != "All") {
    df <- df[df$season == season_choice, , drop = FALSE]
  }
  df <- df[!is.na(df[[var_col]]), , drop = FALSE]
  n_before <- nrow(df)
  needs_pos <- isTRUE(positive_only) || (dist_choice %in% c("gamma", "weibull"))
  auto_filtered <- FALSE
  if (needs_pos) {
    df <- df[df[[var_col]] > 0, , drop = FALSE]
    if (!isTRUE(positive_only) && nrow(df) < n_before) auto_filtered <- TRUE
  }
  list(date = df$date, x = df[[var_col]], auto_filtered = auto_filtered, dropped_zeros = n_before - nrow(df))
}

# 2. DISTRIBUTIONS & ANALYTICAL LOG-LIKELIHOOD / SCORE FUNCTIONS ----
loglik_normal <- function(par, x) {
  mu <- par[1]; sigma <- par[2]
  if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0 || length(x) == 0) return(-Inf)
  sum(dnorm(x, mean = mu, sd = sigma, log = TRUE))
}
nll_normal <- function(par, x) -loglik_normal(par, x)
score_normal <- function(par, x) {
  mu <- par[1]; sigma <- par[2]; n <- length(x)
  c(d_mu = sum(x - mu) / (sigma^2), d_sigma = -n / sigma + sum((x - mu)^2) / (sigma^3))
}

loglik_gamma <- function(par, x) {
  alpha <- par[1]; beta <- par[2]
  if (!is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0 || length(x) == 0 || any(x <= 0)) return(-Inf)
  n <- length(x)
  n * alpha * log(beta) - n * lgamma(alpha) + (alpha - 1) * sum(log(x)) - beta * sum(x)
}
nll_gamma <- function(par, x) -loglik_gamma(par, x)
score_gamma <- function(par, x) {
  alpha <- par[1]; beta <- par[2]; n <- length(x)
  c(d_alpha = n * log(beta) - n * digamma(alpha) + sum(log(x)), d_beta = (n * alpha) / beta - sum(x))
}

loglik_weibull <- function(par, x) {
  k <- par[1]; lambda <- par[2]
  if (!is.finite(k) || !is.finite(lambda) || k <= 0 || lambda <= 0 || length(x) == 0 || any(x <= 0)) return(-Inf)
  sum(dweibull(x, shape = k, scale = lambda, log = TRUE))
}
nll_weibull <- function(par, x) -loglik_weibull(par, x)
score_weibull <- function(par, x) {
  k <- par[1]; lambda <- par[2]; n <- length(x); z <- x / lambda
  c(d_k = n / k - n * log(lambda) + sum(log(x)) - sum((z^k) * log(z)), d_lambda = -(n * k) / lambda + (k / lambda) * sum(z^k))
}

DIST <- list(
  normal = list(
    label = "Normal", par = c("mu", "sigma"), bounds_lo = c(-Inf, 0), bounds_hi = c(Inf, Inf),
    ll = loglik_normal, nll = nll_normal, score = score_normal,
    pdf = function(x, p) dnorm(x, p[1], p[2]), cdf = function(x, p) pnorm(x, p[1], p[2]), q = function(u, p) qnorm(u, p[1], p[2]),
    start = function(x) c(mean(x), sd(x)),
    why = "Symmetric Gaussian model: captures daily thermal variations within a single monsoon regime."
  ),
  gamma = list(
    label = "Gamma", par = c("shape", "rate"), bounds_lo = c(0, 0), bounds_hi = c(Inf, Inf),
    ll = loglik_gamma, nll = nll_gamma, score = score_gamma,
    pdf = function(x, p) dgamma(x, p[1], rate = p[2]), cdf = function(x, p) pgamma(x, p[1], rate = p[2]), q = function(u, p) qgamma(u, p[1], rate = p[2]),
    start = function(x) { m <- mean(x); v <- var(x); c(max(0.05, m^2 / v), max(0.05, m / v)) },
    why = "Strictly positive right-skewed model: standard parametric specification for wet-day convective precipitation."
  ),
  weibull = list(
    label = "Weibull", par = c("shape_k", "scale_lambda"), bounds_lo = c(0, 0), bounds_hi = c(Inf, Inf),
    ll = loglik_weibull, nll = nll_weibull, score = score_weibull,
    pdf = function(x, p) dweibull(x, p[1], p[2]), cdf = function(x, p) pweibull(x, p[1], p[2]), q = function(u, p) qweibull(u, p[1], p[2]),
    start = function(x) c(2.0, max(0.1, mean(x))),
    why = "Flexible tail model: standard benchmark for boundary-layer wind speeds and skewed positive extremes."
  )
)

# 3. LIKELIHOOD SURFACES, PROFILE CI & BFGS MLE ENGINE ----
compute_ll_surface <- function(dist, x, g1, g2) {
  n <- length(x)
  z <- matrix(NA_real_, nrow = length(g1), ncol = length(g2))
  if (dist == "normal") {
    s1 <- sum(x); s2 <- sum(x^2); c0 <- -0.5 * n * log(2 * pi)
    for (i in seq_along(g1)) {
      mu <- g1[i]; sse <- s2 - 2 * mu * s1 + n * mu^2
      z[i, ] <- c0 - n * log(g2) - sse / (2 * g2^2)
    }
  } else if (dist == "gamma") {
    s1 <- sum(x); slog <- sum(log(x))
    for (i in seq_along(g1)) {
      a <- g1[i]; z[i, ] <- n * a * log(g2) - n * lgamma(a) + (a - 1) * slog - g2 * s1
    }
  } else {
    slog <- sum(log(x))
    for (i in seq_along(g1)) {
      k <- g1[i]; sxk <- sum(x^k)
      z[i, ] <- n * log(k) - n * k * log(g2) + (k - 1) * slog - (g2^(-k)) * sxk
    }
  }
  z
}

eval_true_profile <- function(dist, x, mle_par, grid, idx) {
  n <- length(x); s1 <- sum(x); mean_x <- s1 / n
  if (dist == "normal") {
    s2 <- sum(x^2); c0 <- -0.5 * n * log(2 * pi)
    if (idx == 1L) {
      sapply(grid, function(mu) { sig_hat <- sqrt(max(1e-12, (s2 - 2 * mu * s1 + n * mu^2) / n)); c0 - n * log(sig_hat) - 0.5 * n })
    } else {
      sse_min <- sum((x - mean_x)^2); c0 - n * log(grid) - sse_min / (2 * grid^2)
    }
  } else if (dist == "gamma") {
    slog <- sum(log(x))
    if (idx == 1L) {
      sapply(grid, function(a) { b_hat <- a / mean_x; n * a * log(b_hat) - n * lgamma(a) + (a - 1) * slog - b_hat * s1 })
    } else {
      lo_a <- max(1e-4, mle_par[1] * 0.15); hi_a <- mle_par[1] * 6.0
      sapply(grid, function(b) {
        opt <- tryCatch(optimize(function(a) -(n * a * log(b) - n * lgamma(a) + (a - 1) * slog - b * s1), c(lo_a, hi_a)), error = function(e) NULL)
        if (is.null(opt)) NA_real_ else -opt$objective
      })
    }
  } else {
    slog <- sum(log(x))
    if (idx == 1L) {
      sapply(grid, function(k) { sxk <- sum(x^k); lam_hat <- (sxk / n)^(1 / k); n * log(k) - n * k * log(lam_hat) + (k - 1) * slog - n })
    } else {
      lo_k <- max(1e-4, mle_par[1] * 0.2); hi_k <- mle_par[1] * 5.0
      sapply(grid, function(lam) {
        opt <- tryCatch(optimize(function(k) -(n * log(k) - n * k * log(lam) + (k - 1) * slog - (lam^(-k)) * sum(x^k)), c(lo_k, hi_k)), error = function(e) NULL)
        if (is.null(opt)) NA_real_ else -opt$objective
      })
    }
  }
}

profile_ci_1d <- function(loglik_fn, mle_par, max_ll, x, idx = 1L, lower_bound = -Inf, upper_bound = Inf, conf_level = 0.95) {
  other_idx <- if (idx == 1L) 2L else 1L
  est <- mle_par[idx]
  cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  
  prof_ll_at <- function(val) {
    if (!is.finite(val) || val <= lower_bound || val >= upper_bound) return(-Inf)
    nuisance_obj <- function(nuis) { p <- numeric(2); p[idx] <- val; p[other_idx] <- nuis; -loglik_fn(p, x) }
    opt_nuis <- tryCatch(optim(par = mle_par[other_idx], fn = nuisance_obj, method = "BFGS"), error = function(e) NULL)
    if (is.null(opt_nuis) || opt_nuis$convergence != 0L || !is.finite(opt_nuis$value)) return(-Inf)
    -opt_nuis$value
  }
  
  step_lo <- 0.05 * max(abs(est), 0.5); lo <- max(lower_bound + 1e-6, est - step_lo); iter <- 0L
  while (lo > lower_bound + 1e-6 && prof_ll_at(lo) > cutoff && iter < 40L) { step_lo <- step_lo * 1.5; lo <- max(lower_bound + 1e-6, est - step_lo); iter <- iter + 1L }
  step_hi <- 0.05 * max(abs(est), 0.5); hi <- min(upper_bound - 1e-6, est + step_hi); iter <- 0L
  while (hi < upper_bound - 1e-6 && prof_ll_at(hi) > cutoff && iter < 40L) { step_hi <- step_hi * 1.5; hi <- min(upper_bound - 1e-6, est + step_hi); iter <- iter + 1L }
  
  ci_lo <- if (is.finite(prof_ll_at(lo)) && prof_ll_at(lo) <= cutoff) tryCatch(uniroot(function(v) prof_ll_at(v) - cutoff, c(lo, est))$root, error = function(e) NA_real_) else NA_real_
  ci_hi <- if (is.finite(prof_ll_at(hi)) && prof_ll_at(hi) <= cutoff) tryCatch(uniroot(function(v) prof_ll_at(v) - cutoff, c(est, hi))$root, error = function(e) NA_real_) else NA_real_
  c(lower = ci_lo, upper = ci_hi)
}

run_mle_engine <- function(x, dist = c("normal", "gamma", "weibull"), conf_level = 0.95, compute_profile = TRUE) {
  dist <- match.arg(dist)
  D <- DIST[[dist]]
  x <- x[!is.na(x)]
  if (length(x) < 10L) stop("Need at least 10 non-missing observations.")
  if (dist %in% c("gamma", "weibull") && any(x <= 0)) stop(sprintf("%s requires strictly positive values (x > 0).", D$label))
  
  start_par <- D$start(x)
  if (any(!is.finite(start_par))) stop("Invalid starting moments.")
  
  opt <- optim(par = start_par, fn = D$nll, x = x, method = "BFGS", hessian = TRUE)
  if (opt$convergence != 0L) stop(sprintf("Optimization did not converge (code = %d).", opt$convergence))
  if (any(!is.finite(opt$par)) || any(opt$par <= D$bounds_lo) || any(opt$par >= D$bounds_hi)) {
    stop("Parameter estimates violated valid support constraints.")
  }
  
  fisher_obs <- opt$hessian
  dimnames(fisher_obs) <- list(D$par, D$par)
  eig_vals <- if (all(is.finite(fisher_obs))) eigen(fisher_obs, symmetric = TRUE, only.values = TRUE)$values else numeric(0)
  if (length(eig_vals) != 2L || any(eig_vals <= 1e-10)) stop("Observed Fisher Information matrix is not positive definite.")
  
  vcov_hat <- solve(fisher_obs)
  dimnames(vcov_hat) <- list(D$par, D$par)
  se_hat <- sqrt(diag(vcov_hat))
  z_crit <- qnorm(1 - (1 - conf_level) / 2)
  max_ll <- -opt$value
  score_vec <- D$score(opt$par, x)
  
  prof1 <- if (compute_profile) profile_ci_1d(D$ll, opt$par, max_ll, x, 1L, D$bounds_lo[1], D$bounds_hi[1], conf_level) else c(lower = NA_real_, upper = NA_real_)
  prof2 <- if (compute_profile) profile_ci_1d(D$ll, opt$par, max_ll, x, 2L, D$bounds_lo[2], D$bounds_hi[2], conf_level) else c(lower = NA_real_, upper = NA_real_)
  
  n <- length(x)
  tbl <- data.frame(
    parameter     = D$par,
    mle           = opt$par,
    score_at_mle  = score_vec,
    std_error     = se_hat,
    wald_lower    = opt$par - z_crit * se_hat,
    wald_upper    = opt$par + z_crit * se_hat,
    profile_lower = c(prof1["lower"], prof2["lower"]),
    profile_upper = c(prof1["upper"], prof2["upper"]),
    row.names     = NULL
  )
  
  list(
    dist = dist, n = n, par = opt$par, max_loglik = max_ll,
    aic = 4 - 2 * max_ll, bic = log(n) * 2 - 2 * max_ll,
    convergence = opt$convergence, fisher_info = fisher_obs, vcov = vcov_hat,
    table = tbl, x = x
  )
}

# 4. PLOT THEME, UI HELPERS AND OBSERVATORY STYLING ----
plot_theme <- function(mar = c(3.8, 4.1, 2.5, 1.0), mfrow = c(1, 1)) {
  par(
    mfrow = mfrow, mar = mar, bg = "#ffffff", fg = "#475569",
    col.axis = "#64748b", col.lab = "#334155", col.main = "#0f172a",
    cex.axis = 0.80, cex.lab = 0.86, cex.main = 0.96, font.main = 2,
    las = 1, tck = -0.015, mgp = c(2.4, 0.58, 0)
  )
}

viz_card <- function(title, caption, ...) {
  div(
    class = "viz-card",
    div(class = "viz-header", h3(class = "viz-title", title), span(class = "viz-caption", caption)),
    ...
  )
}

kpi_box <- function(label, value, sub, accent = "#121e27") {
  div(
    class = "kpi-card", style = paste0("--kpi-accent:", accent),
    div(class = "kpi-label", label),
    div(class = "kpi-value", value),
    div(class = "kpi-sub", sub)
  )
}

observatory_css <- "
:root{--rail-bg:#121e27;--rail-surface:#1a2a36;--rail-border:#263947;--rail-text:#e2e8f0;--rail-muted:#8ca0b0;--canvas:#f4f5f3;--card:#ffffff;--line:#e4e6e3;--ink:#111827;--ink-2:#4b5563;--ink-3:#6b7280;--accent:#c44d34}
*{box-sizing:border-box}
html,body{margin:0;padding:0;background:var(--canvas);color:var(--ink);font-family:'DM Sans',-apple-system,BlinkMacSystemFont,'Helvetica Neue',sans-serif;-webkit-font-smoothing:antialiased}
.container-fluid{padding:0!important;margin:0!important;max-width:100%!important}
.app-shell{display:grid;grid-template-columns:300px 1fr;min-height:100vh}
.control-rail{background:var(--rail-bg);color:var(--rail-text);padding:26px 22px 28px;border-right:1px solid var(--rail-border);display:flex;flex-direction:column;gap:20px}
.brand-block{padding-bottom:18px;border-bottom:1px solid var(--rail-border)}
.brand-tag{font-family:'JetBrains Mono',monospace;font-size:10.5px;letter-spacing:1.4px;text-transform:uppercase;color:#7fb3c8;margin-bottom:6px}
.brand-title{font-family:'Newsreader',Georgia,serif;font-size:22px;font-weight:700;line-height:1.2;color:#fff;margin:0 0 6px}
.brand-coords{font-family:'JetBrains Mono',monospace;font-size:11px;color:var(--rail-muted)}
.rail-section-label{font-size:10.5px;font-weight:700;text-transform:uppercase;letter-spacing:1.2px;color:var(--rail-muted);margin:0 0 8px}
.control-rail .form-group{margin-bottom:0}.control-rail .control-label{display:none}
.card-radio .shiny-options-group{display:flex;flex-direction:column;gap:6px}.card-radio .radio{margin:0}
.card-radio .radio label{display:flex;align-items:center;justify-content:space-between;width:100%;padding:9px 12px;background:var(--rail-surface);border:1px solid var(--rail-border);border-radius:7px;color:#cbd5e1;font-size:13px;font-weight:500;cursor:pointer;transition:all .14s ease}
.card-radio .radio label:hover{border-color:#4b6578;color:#fff}
.card-radio .radio input[type='radio'],.dist-pills .radio input[type='radio']{position:absolute;opacity:0;pointer-events:none}
.card-radio .radio label.is-checked,.card-radio .radio label:has(input:checked){background:#233847;border-color:#7fb3c8;color:#fff;font-weight:600;box-shadow:inset 3px 0 0 #7fb3c8}
.dist-pills .shiny-options-group{display:grid;grid-template-columns:repeat(3,1fr);gap:6px}.dist-pills .radio{margin:0}
.dist-pills .radio label{display:flex;align-items:center;justify-content:center;padding:8px 6px;background:var(--rail-surface);border:1px solid var(--rail-border);border-radius:7px;color:#cbd5e1;font-size:12.5px;font-weight:500;cursor:pointer;transition:all .14s ease}
.dist-pills .radio label:hover{border-color:#4b6578;color:#fff}
.dist-pills .radio label.is-checked,.dist-pills .radio label:has(input:checked){background:#e2e8f0;border-color:#e2e8f0;color:#0f172a;font-weight:700}
.control-rail .selectize-input{background:var(--rail-surface)!important;border:1px solid var(--rail-border)!important;border-radius:7px!important;color:#f1f5f9!important;font-size:13px!important;padding:9px 12px!important;box-shadow:none!important}
.control-rail .selectize-input input{color:#f1f5f9!important}
.control-rail .selectize-dropdown{background:#1a2a36!important;border:1px solid #354c5d!important;color:#e2e8f0!important;border-radius:7px!important}
.control-rail .selectize-dropdown .option{padding:8px 12px;font-size:12.5px}
.control-rail .selectize-dropdown .active{background:#283f50!important;color:#fff!important}
.rail-check .checkbox{margin:0}.rail-check .checkbox label{font-size:12.5px;color:#cbd5e1;display:flex;align-items:center;gap:8px;padding-left:0;cursor:pointer}
.rail-check input[type='checkbox']{position:static;margin:0;accent-color:#7fb3c8;width:15px;height:15px}
.btn-estimate{width:100%;background:#c44d34!important;border:none!important;color:#fff!important;font-weight:600;font-size:13.5px;padding:11px 16px;border-radius:7px;letter-spacing:.2px;transition:background .15s ease,transform .1s ease;cursor:pointer}
.btn-estimate:hover,.btn-estimate:focus{background:#ad3f28!important;color:#fff!important}.btn-estimate:active{transform:translateY(1px)}
.rail-footnote{margin-top:auto;padding-top:16px;border-top:1px solid var(--rail-border);font-size:11.5px;line-height:1.5;color:var(--rail-muted)}
.workspace{padding:24px 32px 40px;max-width:1320px;width:100%}
.workspace-topbar{display:flex;justify-content:space-between;align-items:flex-end;flex-wrap:wrap;gap:12px;margin-bottom:20px}
.workspace-title{font-family:'Newsreader',Georgia,serif;font-size:28px;font-weight:700;color:var(--ink);margin:0;line-height:1.15}
.workspace-sub{font-size:13px;color:var(--ink-2);margin-top:4px}
.context-pill{display:inline-flex;align-items:center;gap:8px;background:var(--card);border:1px solid var(--line);border-radius:999px;padding:6px 14px;font-size:12px;font-weight:600;color:var(--ink-2);box-shadow:0 1px 2px rgba(15,23,42,.04)}
.context-dot{width:8px;height:8px;border-radius:50%;display:inline-block}
.kpi-grid{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-bottom:18px}
.kpi-card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:15px 18px;box-shadow:0 1px 2px rgba(16,24,40,.04);position:relative;overflow:hidden}
.kpi-card::before{content:'';position:absolute;top:0;left:0;right:0;height:3px;background:var(--kpi-accent,#121e27)}
.kpi-label{font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:.7px;color:var(--ink-3)}
.kpi-value{font-family:'JetBrains Mono',monospace;font-size:21px;font-weight:600;color:var(--ink);margin:4px 0 2px;letter-spacing:-.5px}
.kpi-sub{font-size:11.5px;color:var(--ink-3)}
.support-banner{background:#fef9ec;border:1px solid #f0dfb4;border-left:3px solid #c27803;color:#7c4a03;padding:9px 14px;border-radius:7px;font-size:12.5px;margin-bottom:16px}
.nav-tabs{border-bottom:1px solid #d9ddd9;margin-bottom:18px;display:flex;gap:4px}
.nav-tabs>li>a{border:none!important;border-bottom:2.5px solid transparent!important;background:transparent!important;color:var(--ink-3);font-size:13.5px;font-weight:600;padding:10px 16px;margin-bottom:-1px;transition:color .15s ease}
.nav-tabs>li>a:hover{color:var(--ink)}.nav-tabs>li.active>a{color:var(--ink)!important;border-bottom:2.5px solid var(--ink)!important}
.viz-card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:18px 20px;margin-bottom:16px;box-shadow:0 1px 3px rgba(16,24,40,.04)}
.viz-header{display:flex;justify-content:space-between;align-items:baseline;margin-bottom:10px}
.viz-title{font-family:'Newsreader',Georgia,serif;font-size:17px;font-weight:700;color:var(--ink);margin:0}
.viz-caption{font-size:12px;color:var(--ink-3)}
.takeaway-box{background:#f8f9fa;border:1px solid var(--line);border-left:3.5px solid #121e27;border-radius:6px;padding:12px 16px;font-size:13.5px;color:var(--ink-2);margin-bottom:16px;line-height:1.5}
.takeaway-box strong{color:var(--ink)}
table.table{width:100%;border-collapse:collapse;font-size:13px;margin-bottom:0}
table.table thead th{border-top:1.5px solid #1f2937!important;border-bottom:1px solid #cbd5e1!important;background:#fafaf9;color:var(--ink-2);font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:.6px;padding:10px 12px}
table.table tbody td{border-top:1px solid #eceee9!important;padding:10px 12px;font-family:'JetBrains Mono',monospace;font-size:12.5px;color:var(--ink)}
table.table tbody td:first-child{font-family:'DM Sans',sans-serif;font-weight:600;font-size:13px}
table.table tbody tr:last-child td{border-bottom:1.5px solid #1f2937!important}
table.table tbody tr:hover td{background:#f9faf8}
pre{background:#f7f8f7;border:1px solid var(--line);border-radius:6px;font-family:'JetBrains Mono',monospace;font-size:11.5px;color:#1e293b;padding:12px 14px;margin:0}
.split-2{display:grid;grid-template-columns:1.55fr 1fr;gap:16px}
.split-even{display:grid;grid-template-columns:1fr 1fr;gap:16px}
.split-3{display:grid;grid-template-columns:repeat(3,1fr);gap:14px}
@media (max-width:1050px){.app-shell{grid-template-columns:1fr}.kpi-grid{grid-template-columns:repeat(2,1fr)}.split-2,.split-even,.split-3{grid-template-columns:1fr}}
"

observatory_js <- "
$(document).on('shiny:connected change', 'input[type=radio]', function() {
  $('.card-radio .radio label, .dist-pills .radio label').each(function() {
    var checked = $(this).find('input[type=radio]').is(':checked');
    $(this).toggleClass('is-checked', checked);
  });
});
"
