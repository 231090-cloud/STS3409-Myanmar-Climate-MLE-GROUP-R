library(shiny)

# ------------------------------------------------------------------------------
# 1. Data Loading & Cleaning Helper
# ------------------------------------------------------------------------------
load_and_clean_climate <- function(
    csv_path = "/Users/manashmr/Downloads/POWER_Point_Daily_19810101_20261209_021d96N_096d09E_LST.csv"
) {
  climate_vars <- c("T2M", "RH2M", "WS10M", "PRECTOTCORR")
  
  if (file.exists(csv_path)) {
    raw_df <- read.csv(csv_path, skip = 12, stringsAsFactors = FALSE)
    for (col in climate_vars) {
      raw_df[[col]][raw_df[[col]] == -999 | raw_df[[col]] == -999.0] <- NA_real_
    }
    raw_df$date <- as.Date(
      sprintf("%04d-%03d", raw_df$YEAR, raw_df$DOY),
      format = "%Y-%j"
    )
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
  
  # Fallback simulated dataset if CSV is not present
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

VAR_META <- list(
  T2M         = list(name = "Air Temperature (2m)", short = "Temperature", unit = "°C",     color = "#c44d34", soft = "#f9ebe7"),
  RH2M        = list(name = "Relative Humidity (2m)", short = "Humidity",   unit = "%",      color = "#216e8c", soft = "#e6f2f6"),
  WS10M       = list(name = "Wind Speed (10m)",       short = "Wind Speed", unit = "m/s",    color = "#247659", soft = "#e7f4ef"),
  PRECTOTCORR = list(name = "Daily Precipitation",    short = "Rainfall",   unit = "mm/day", color = "#544c8f", soft = "#eeedf7")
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

# ------------------------------------------------------------------------------
# 2. Log-Likelihood, NLL, Score & Fast Surface Evaluators
# ------------------------------------------------------------------------------
loglik_normal <- function(par, x) {
  mu <- par[1]; sigma <- par[2]
  if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0 || length(x) == 0) return(-Inf)
  sum(dnorm(x, mean = mu, sd = sigma, log = TRUE))
}

nll_normal <- function(par, x) -loglik_normal(par, x)

score_normal <- function(par, x) {
  mu <- par[1]; sigma <- par[2]; n <- length(x)
  c(
    d_mu    = sum(x - mu) / (sigma^2),
    d_sigma = -n / sigma + sum((x - mu)^2) / (sigma^3)
  )
}

loglik_gamma <- function(par, x) {
  alpha <- par[1]; beta <- par[2]
  if (!is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0 ||
      length(x) == 0 || any(x <= 0)) return(-Inf)
  n <- length(x)
  n * alpha * log(beta) - n * lgamma(alpha) + (alpha - 1) * sum(log(x)) - beta * sum(x)
}

nll_gamma <- function(par, x) -loglik_gamma(par, x)

score_gamma <- function(par, x) {
  alpha <- par[1]; beta <- par[2]; n <- length(x)
  c(
    d_alpha = n * log(beta) - n * digamma(alpha) + sum(log(x)),
    d_beta  = (n * alpha) / beta - sum(x)
  )
}

loglik_weibull <- function(par, x) {
  k <- par[1]; lambda <- par[2]
  if (!is.finite(k) || !is.finite(lambda) || k <= 0 || lambda <= 0 ||
      length(x) == 0 || any(x <= 0)) return(-Inf)
  sum(dweibull(x, shape = k, scale = lambda, log = TRUE))
}

nll_weibull <- function(par, x) -loglik_weibull(par, x)

score_weibull <- function(par, x) {
  k <- par[1]; lambda <- par[2]; n <- length(x); z <- x / lambda
  c(
    d_k      = n / k - n * log(lambda) + sum(log(x)) - sum((z^k) * log(z)),
    d_lambda = -(n * k) / lambda + (k / lambda) * sum(z^k)
  )
}

# Exact, fast 2D log-likelihood surface matrix using sufficient statistics
compute_ll_surface <- function(dist, x, g1, g2) {
  n <- length(x)
  z <- matrix(NA_real_, nrow = length(g1), ncol = length(g2))
  
  if (dist == "normal") {
    s1 <- sum(x); s2 <- sum(x^2); c0 <- -0.5 * n * log(2 * pi)
    for (i in seq_along(g1)) {
      mu <- g1[i]
      sse <- s2 - 2 * mu * s1 + n * mu^2
      z[i, ] <- c0 - n * log(g2) - sse / (2 * g2^2)
    }
  } else if (dist == "gamma") {
    s1 <- sum(x); slog <- sum(log(x))
    for (i in seq_along(g1)) {
      a <- g1[i]
      z[i, ] <- n * a * log(g2) - n * lgamma(a) + (a - 1) * slog - g2 * s1
    }
  } else {
    slog <- sum(log(x))
    for (i in seq_along(g1)) {
      k <- g1[i]
      sxk <- sum(x^k)
      z[i, ] <- n * log(k) - n * k * log(g2) + (k - 1) * slog - (g2^(-k)) * sxk
    }
  }
  z
}

# True 1D profile log-likelihood evaluator along a grid
eval_true_profile <- function(dist, x, mle_par, grid, idx) {
  n <- length(x)
  s1 <- sum(x); mean_x <- s1 / n
  
  if (dist == "normal") {
    s2 <- sum(x^2); c0 <- -0.5 * n * log(2 * pi)
    if (idx == 1L) {
      sapply(grid, function(mu) {
        sig_hat <- sqrt(max(1e-12, (s2 - 2 * mu * s1 + n * mu^2) / n))
        c0 - n * log(sig_hat) - 0.5 * n
      })
    } else {
      sse_min <- sum((x - mean_x)^2)
      c0 - n * log(grid) - sse_min / (2 * grid^2)
    }
  } else if (dist == "gamma") {
    slog <- sum(log(x))
    if (idx == 1L) {
      sapply(grid, function(a) {
        b_hat <- a / mean_x
        n * a * log(b_hat) - n * lgamma(a) + (a - 1) * slog - b_hat * s1
      })
    } else {
      lo_a <- max(1e-4, mle_par[1] * 0.15)
      hi_a <- mle_par[1] * 6.0
      sapply(grid, function(b) {
        obj <- function(a) -(n * a * log(b) - n * lgamma(a) + (a - 1) * slog - b * s1)
        opt <- tryCatch(optimize(obj, interval = c(lo_a, hi_a)), error = function(e) NULL)
        if (is.null(opt)) NA_real_ else -opt$objective
      })
    }
  } else {
    slog <- sum(log(x))
    if (idx == 1L) {
      sapply(grid, function(k) {
        sxk <- sum(x^k)
        lam_hat <- (sxk / n)^(1 / k)
        n * log(k) - n * k * log(lam_hat) + (k - 1) * slog - n
      })
    } else {
      lo_k <- max(1e-4, mle_par[1] * 0.2)
      hi_k <- mle_par[1] * 5.0
      sapply(grid, function(lam) {
        obj <- function(k) -(n * log(k) - n * k * log(lam) + (k - 1) * slog - (lam^(-k)) * sum(x^k))
        opt <- tryCatch(optimize(obj, interval = c(lo_k, hi_k)), error = function(e) NULL)
        if (is.null(opt)) NA_real_ else -opt$objective
      })
    }
  }
}

# ------------------------------------------------------------------------------
# 3. Profile Likelihood CI & Unified MLE Engine
# ------------------------------------------------------------------------------
profile_ci_1d <- function(loglik_fn, mle_par, max_ll, x, idx = 1L,
                          lower_bound = -Inf, upper_bound = Inf,
                          conf_level = 0.95) {
  other_idx <- if (idx == 1L) 2L else 1L
  est <- mle_par[idx]
  cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  
  prof_ll_at <- function(val) {
    if (!is.finite(val) || val <= lower_bound || val >= upper_bound) return(-Inf)
    nuisance_obj <- function(nuis) {
      p <- numeric(2)
      p[idx] <- val
      p[other_idx] <- nuis
      -loglik_fn(p, x)
    }
    opt_nuis <- tryCatch(
      optim(par = mle_par[other_idx], fn = nuisance_obj, method = "BFGS"),
      error = function(e) NULL
    )
    if (is.null(opt_nuis) || opt_nuis$convergence != 0L || !is.finite(opt_nuis$value)) {
      return(-Inf)
    }
    -opt_nuis$value
  }
  
  step_lo <- 0.05 * max(abs(est), 0.5)
  lo <- max(lower_bound + 1e-6, est - step_lo)
  iter <- 0L
  while (lo > lower_bound + 1e-6 && prof_ll_at(lo) > cutoff && iter < 40L) {
    step_lo <- step_lo * 1.5
    lo <- max(lower_bound + 1e-6, est - step_lo)
    iter <- iter + 1L
  }
  
  step_hi <- 0.05 * max(abs(est), 0.5)
  hi <- min(upper_bound - 1e-6, est + step_hi)
  iter <- 0L
  while (hi < upper_bound - 1e-6 && prof_ll_at(hi) > cutoff && iter < 40L) {
    step_hi <- step_hi * 1.5
    hi <- min(upper_bound - 1e-6, est + step_hi)
    iter <- iter + 1L
  }
  
  ci_lo <- if (is.finite(prof_ll_at(lo)) && prof_ll_at(lo) <= cutoff) {
    tryCatch(uniroot(function(v) prof_ll_at(v) - cutoff, interval = c(lo, est))$root,
             error = function(e) NA_real_)
  } else NA_real_
  
  ci_hi <- if (is.finite(prof_ll_at(hi)) && prof_ll_at(hi) <= cutoff) {
    tryCatch(uniroot(function(v) prof_ll_at(v) - cutoff, interval = c(est, hi))$root,
             error = function(e) NA_real_)
  } else NA_real_
  
  c(lower = ci_lo, upper = ci_hi)
}

run_mle_engine <- function(x, dist = c("normal", "gamma", "weibull"),
                           conf_level = 0.95, compute_profile = TRUE) {
  dist <- match.arg(dist)
  x <- x[!is.na(x)]
  if (length(x) < 10L) stop("Need at least 10 non-missing observations.")
  
  if (dist == "normal") {
    s2_init <- stats::var(x)
    if (!is.finite(s2_init) || s2_init <= 0) stop("Invalid sample variance.")
    start_par <- c(mean(x), sqrt(s2_init))
    nll_fn <- nll_normal; ll_fn <- loglik_normal; sc_fn <- score_normal
    par_names <- c("mu", "sigma")
    bounds_lo <- c(-Inf, 0); bounds_hi <- c(Inf, Inf)
  } else if (dist == "gamma") {
    if (any(x <= 0)) stop("Gamma requires strictly positive values (x > 0).")
    m <- mean(x); v <- stats::var(x)
    if (!is.finite(m) || m <= 0 || !is.finite(v) || v <= 0) stop("Invalid sample moments for Gamma.")
    start_par <- c(max(0.05, m^2 / v), max(0.05, m / v))
    nll_fn <- nll_gamma; ll_fn <- loglik_gamma; sc_fn <- score_gamma
    par_names <- c("shape", "rate")
    bounds_lo <- c(0, 0); bounds_hi <- c(Inf, Inf)
  } else {
    if (any(x <= 0)) stop("Weibull requires strictly positive values (x > 0).")
    start_par <- c(2.0, max(0.1, mean(x)))
    nll_fn <- nll_weibull; ll_fn <- loglik_weibull; sc_fn <- score_weibull
    par_names <- c("shape_k", "scale_lambda")
    bounds_lo <- c(0, 0); bounds_hi <- c(Inf, Inf)
  }
  
  opt <- optim(par = start_par, fn = nll_fn, x = x, method = "BFGS", hessian = TRUE)
  if (opt$convergence != 0L) stop(sprintf("Optimization did not converge (code = %d).", opt$convergence))
  if (any(!is.finite(opt$par)) || any(opt$par <= bounds_lo) || any(opt$par >= bounds_hi)) {
    stop("Parameter estimates violated valid support constraints.")
  }
  
  fisher_obs <- opt$hessian
  dimnames(fisher_obs) <- list(par_names, par_names)
  eig_vals <- if (all(is.finite(fisher_obs))) {
    eigen(fisher_obs, symmetric = TRUE, only.values = TRUE)$values
  } else numeric(0)
  if (length(eig_vals) != 2L || any(eig_vals <= 1e-10)) {
    stop("Observed Fisher Information matrix is not positive definite.")
  }
  
  vcov_hat <- solve(fisher_obs)
  dimnames(vcov_hat) <- list(par_names, par_names)
  se_hat <- sqrt(diag(vcov_hat))
  z_crit <- qnorm(1 - (1 - conf_level) / 2)
  max_ll <- -opt$value
  score_vec <- sc_fn(opt$par, x)
  
  prof1 <- if (compute_profile) {
    profile_ci_1d(ll_fn, opt$par, max_ll, x, 1L, bounds_lo[1], bounds_hi[1], conf_level)
  } else c(lower = NA_real_, upper = NA_real_)
  prof2 <- if (compute_profile) {
    profile_ci_1d(ll_fn, opt$par, max_ll, x, 2L, bounds_lo[2], bounds_hi[2], conf_level)
  } else c(lower = NA_real_, upper = NA_real_)
  
  n <- length(x)
  aic <- 2 * 2 - 2 * max_ll
  bic <- log(n) * 2 - 2 * max_ll
  
  tbl <- data.frame(
    parameter     = par_names,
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
    dist        = dist,
    n           = n,
    par         = opt$par,
    max_loglik  = max_ll,
    aic         = aic,
    bic         = bic,
    convergence = opt$convergence,
    fisher_info = fisher_obs,
    vcov        = vcov_hat,
    table       = tbl,
    x           = x
  )
}

# Clean plot theme helper
plot_theme <- function(mar = c(3.8, 4.1, 2.5, 1.0), mfrow = c(1, 1)) {
  par(
    mfrow     = mfrow,
    mar       = mar,
    bg        = "#ffffff",
    fg        = "#475569",
    col.axis  = "#64748b",
    col.lab   = "#334155",
    col.main  = "#0f172a",
    cex.axis  = 0.80,
    cex.lab   = 0.86,
    cex.main  = 0.96,
    font.main = 2,
    las       = 1,
    tck       = -0.015,
    mgp       = c(2.4, 0.58, 0)
  )
}

# ------------------------------------------------------------------------------
# 4. Custom Observatory Dashboard UI
# ------------------------------------------------------------------------------
ui <- fluidPage(
  title = "ASEAN Climate Dynamics & MLE Workbench",
  tags$head(
    tags$link(
      rel = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=DM+Sans:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500;600&family=Newsreader:opsz,wght@6..72,600;6..72,700&display=swap"
    ),
    tags$style(HTML("
      :root {
        --rail-bg: #121e27;
        --rail-surface: #1a2a36;
        --rail-border: #263947;
        --rail-text: #e2e8f0;
        --rail-muted: #8ca0b0;
        --canvas: #f4f5f3;
        --card: #ffffff;
        --line: #e4e6e3;
        --ink: #111827;
        --ink-2: #4b5563;
        --ink-3: #6b7280;
        --accent: #c44d34;
      }
      * { box-sizing: border-box; }
      html, body {
        margin: 0;
        padding: 0;
        background: var(--canvas);
        color: var(--ink);
        font-family: 'DM Sans', -apple-system, BlinkMacSystemFont, 'Helvetica Neue', sans-serif;
        -webkit-font-smoothing: antialiased;
      }
      .container-fluid {
        padding: 0 !important;
        margin: 0 !important;
        max-width: 100% !important;
      }
      /* Two-pane workspace shell */
      .app-shell {
        display: grid;
        grid-template-columns: 300px 1fr;
        min-height: 100vh;
      }
      /* Left Observatory Rail */
      .control-rail {
        background: var(--rail-bg);
        color: var(--rail-text);
        padding: 26px 22px 28px 22px;
        border-right: 1px solid var(--rail-border);
        display: flex;
        flex-direction: column;
        gap: 20px;
      }
      .brand-block {
        padding-bottom: 18px;
        border-bottom: 1px solid var(--rail-border);
      }
      .brand-tag {
        font-family: 'JetBrains Mono', monospace;
        font-size: 10.5px;
        letter-spacing: 1.4px;
        text-transform: uppercase;
        color: #7fb3c8;
        margin-bottom: 6px;
      }
      .brand-title {
        font-family: 'Newsreader', Georgia, serif;
        font-size: 22px;
        font-weight: 700;
        line-height: 1.2;
        color: #ffffff;
        margin: 0 0 6px 0;
      }
      .brand-coords {
        font-family: 'JetBrains Mono', monospace;
        font-size: 11px;
        color: var(--rail-muted);
      }
      .rail-section-label {
        font-size: 10.5px;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 1.2px;
        color: var(--rail-muted);
        margin: 0 0 8px 0;
      }
      .control-rail .form-group {
        margin-bottom: 0;
      }
      .control-rail .control-label {
        display: none;
      }
      /* Tactile Radio Cards inside Sidebar */
      .card-radio .shiny-options-group {
        display: flex;
        flex-direction: column;
        gap: 6px;
      }
      .card-radio .radio {
        margin: 0;
      }
      .card-radio .radio label {
        display: flex;
        align-items: center;
        justify-content: space-between;
        width: 100%;
        padding: 9px 12px;
        background: var(--rail-surface);
        border: 1px solid var(--rail-border);
        border-radius: 7px;
        color: #cbd5e1;
        font-size: 13px;
        font-weight: 500;
        cursor: pointer;
        transition: all 0.14s ease;
        padding-left: 12px;
      }
      .card-radio .radio label:hover {
        border-color: #4b6578;
        color: #ffffff;
      }
      .card-radio .radio input[type='radio'] {
        position: absolute;
        opacity: 0;
        pointer-events: none;
      }
      .card-radio .radio label.is-checked,
      .card-radio .radio label:has(input:checked) {
        background: #233847;
        border-color: #7fb3c8;
        color: #ffffff;
        font-weight: 600;
        box-shadow: inset 3px 0 0 #7fb3c8;
      }
      /* Segmented 3-way pill for Distribution */
      .dist-pills .shiny-options-group {
        display: grid;
        grid-template-columns: repeat(3, 1fr);
        gap: 6px;
      }
      .dist-pills .radio { margin: 0; }
      .dist-pills .radio label {
        display: flex;
        align-items: center;
        justify-content: center;
        padding: 8px 6px;
        background: var(--rail-surface);
        border: 1px solid var(--rail-border);
        border-radius: 7px;
        color: #cbd5e1;
        font-size: 12.5px;
        font-weight: 500;
        cursor: pointer;
        transition: all 0.14s ease;
      }
      .dist-pills .radio label:hover {
        border-color: #4b6578;
        color: #ffffff;
      }
      .dist-pills .radio input[type='radio'] {
        position: absolute;
        opacity: 0;
        pointer-events: none;
      }
      .dist-pills .radio label.is-checked,
      .dist-pills .radio label:has(input:checked) {
        background: #e2e8f0;
        border-color: #e2e8f0;
        color: #0f172a;
        font-weight: 700;
      }
      /* Dark select dropdown */
      .control-rail .selectize-input {
        background: var(--rail-surface) !important;
        border: 1px solid var(--rail-border) !important;
        border-radius: 7px !important;
        color: #f1f5f9 !important;
        font-size: 13px !important;
        padding: 9px 12px !important;
        box-shadow: none !important;
      }
      .control-rail .selectize-input input {
        color: #f1f5f9 !important;
      }
      .control-rail .selectize-dropdown {
        background: #1a2a36 !important;
        border: 1px solid #354c5d !important;
        color: #e2e8f0 !important;
        border-radius: 7px !important;
      }
      .control-rail .selectize-dropdown .option {
        padding: 8px 12px;
        font-size: 12.5px;
      }
      .control-rail .selectize-dropdown .active {
        background: #283f50 !important;
        color: #ffffff !important;
      }
      /* Checkbox in rail */
      .rail-check .checkbox {
        margin: 0;
      }
      .rail-check .checkbox label {
        font-size: 12.5px;
        color: #cbd5e1;
        display: flex;
        align-items: center;
        gap: 8px;
        padding-left: 0;
        cursor: pointer;
      }
      .rail-check input[type='checkbox'] {
        position: static;
        margin: 0;
        accent-color: #7fb3c8;
        width: 15px;
        height: 15px;
      }
      /* Primary Action Button */
      .btn-estimate {
        width: 100%;
        background: #c44d34 !important;
        border: none !important;
        color: #ffffff !important;
        font-weight: 600;
        font-size: 13.5px;
        padding: 11px 16px;
        border-radius: 7px;
        letter-spacing: 0.2px;
        transition: background 0.15s ease, transform 0.1s ease;
        cursor: pointer;
      }
      .btn-estimate:hover, .btn-estimate:focus {
        background: #ad3f28 !important;
        color: #ffffff !important;
      }
      .btn-estimate:active {
        transform: translateY(1px);
      }
      .rail-footnote {
        margin-top: auto;
        padding-top: 16px;
        border-top: 1px solid var(--rail-border);
        font-size: 11.5px;
        line-height: 1.5;
        color: var(--rail-muted);
      }
      /* Main Workspace */
      .workspace {
        padding: 24px 32px 40px 32px;
        max-width: 1320px;
        width: 100%;
      }
      .workspace-topbar {
        display: flex;
        justify-content: space-between;
        align-items: flex-end;
        flex-wrap: wrap;
        gap: 12px;
        margin-bottom: 20px;
      }
      .workspace-title {
        font-family: 'Newsreader', Georgia, serif;
        font-size: 28px;
        font-weight: 700;
        color: var(--ink);
        margin: 0;
        line-height: 1.15;
      }
      .workspace-sub {
        font-size: 13px;
        color: var(--ink-2);
        margin-top: 4px;
      }
      .context-pill {
        display: inline-flex;
        align-items: center;
        gap: 8px;
        background: var(--card);
        border: 1px solid var(--line);
        border-radius: 999px;
        padding: 6px 14px;
        font-size: 12px;
        font-weight: 600;
        color: var(--ink-2);
        box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
      }
      .context-dot {
        width: 8px;
        height: 8px;
        border-radius: 50%;
        display: inline-block;
      }
      /* KPI Grid */
      .kpi-grid {
        display: grid;
        grid-template-columns: repeat(4, 1fr);
        gap: 14px;
        margin-bottom: 18px;
      }
      .kpi-card {
        background: var(--card);
        border: 1px solid var(--line);
        border-radius: 10px;
        padding: 15px 18px;
        box-shadow: 0 1px 2px rgba(16, 24, 40, 0.04);
        position: relative;
        overflow: hidden;
      }
      .kpi-card::before {
        content: '';
        position: absolute;
        top: 0; left: 0; right: 0;
        height: 3px;
        background: var(--kpi-accent, #121e27);
      }
      .kpi-label {
        font-size: 11px;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 0.7px;
        color: var(--ink-3);
      }
      .kpi-value {
        font-family: 'JetBrains Mono', monospace;
        font-size: 21px;
        font-weight: 600;
        color: var(--ink);
        margin: 4px 0 2px 0;
        letter-spacing: -0.5px;
      }
      .kpi-sub {
        font-size: 11.5px;
        color: var(--ink-3);
      }
      /* Smart filter banner */
      .support-banner {
        background: #fef9ec;
        border: 1px solid #f0dfb4;
        border-left: 3px solid #c27803;
        color: #7c4a03;
        padding: 9px 14px;
        border-radius: 7px;
        font-size: 12.5px;
        margin-bottom: 16px;
      }
      /* Navigation Tabs */
      .nav-tabs {
        border-bottom: 1px solid #d9ddd9;
        margin-bottom: 18px;
        display: flex;
        gap: 4px;
      }
      .nav-tabs > li > a {
        border: none !important;
        border-bottom: 2.5px solid transparent !important;
        background: transparent !important;
        color: var(--ink-3);
        font-size: 13.5px;
        font-weight: 600;
        padding: 10px 16px;
        margin-bottom: -1px;
        transition: color 0.15s ease;
      }
      .nav-tabs > li > a:hover {
        color: var(--ink);
      }
      .nav-tabs > li.active > a {
        color: var(--ink) !important;
        border-bottom: 2.5px solid var(--ink) !important;
      }
      /* Content Cards */
      .viz-card {
        background: var(--card);
        border: 1px solid var(--line);
        border-radius: 10px;
        padding: 18px 20px;
        margin-bottom: 16px;
        box-shadow: 0 1px 3px rgba(16, 24, 40, 0.04);
      }
      .viz-header {
        display: flex;
        justify-content: space-between;
        align-items: baseline;
        margin-bottom: 10px;
      }
      .viz-title {
        font-family: 'Newsreader', Georgia, serif;
        font-size: 17px;
        font-weight: 700;
        color: var(--ink);
        margin: 0;
      }
      .viz-caption {
        font-size: 12px;
        color: var(--ink-3);
      }
      .takeaway-box {
        background: #f8f9fa;
        border: 1px solid var(--line);
        border-left: 3.5px solid #121e27;
        border-radius: 6px;
        padding: 12px 16px;
        font-size: 13.5px;
        color: var(--ink-2);
        margin-bottom: 16px;
        line-height: 1.5;
      }
      .takeaway-box strong {
        color: var(--ink);
      }
      /* Clean Academic Tables */
      table.table {
        width: 100%;
        border-collapse: collapse;
        font-size: 13px;
        margin-bottom: 0;
      }
      table.table thead th {
        border-top: 1.5px solid #1f2937 !important;
        border-bottom: 1px solid #cbd5e1 !important;
        background: #fafaf9;
        color: var(--ink-2);
        font-size: 11px;
        font-weight: 700;
        text-transform: uppercase;
        letter-spacing: 0.6px;
        padding: 10px 12px;
      }
      table.table tbody td {
        border-top: 1px solid #eceee9 !important;
        padding: 10px 12px;
        font-family: 'JetBrains Mono', monospace;
        font-size: 12.5px;
        color: var(--ink);
      }
      table.table tbody td:first-child {
        font-family: 'DM Sans', sans-serif;
        font-weight: 600;
        font-size: 13px;
      }
      table.table tbody tr:last-child td {
        border-bottom: 1.5px solid #1f2937 !important;
      }
      table.table tbody tr:hover td {
        background: #f9faf8;
      }
      pre {
        background: #f7f8f7;
        border: 1px solid var(--line);
        border-radius: 6px;
        font-family: 'JetBrains Mono', monospace;
        font-size: 11.5px;
        color: #1e293b;
        padding: 12px 14px;
        margin: 0;
      }
      .split-2 {
        display: grid;
        grid-template-columns: 1.55fr 1fr;
        gap: 16px;
      }
      .split-even {
        display: grid;
        grid-template-columns: 1fr 1fr;
        gap: 16px;
      }
      .split-3 {
        display: grid;
        grid-template-columns: repeat(3, 1fr);
        gap: 14px;
      }
      @media (max-width: 1050px) {
        .app-shell { grid-template-columns: 1fr; }
        .kpi-grid { grid-template-columns: repeat(2, 1fr); }
        .split-2, .split-even, .split-3 { grid-template-columns: 1fr; }
      }
    ")),
    # Tiny fallback script so active radio pills work in every RStudio Viewer version
    tags$script(HTML("
      $(document).on('shiny:connected change', 'input[type=radio]', function() {
        $('.card-radio .radio label, .dist-pills .radio label').each(function() {
          var checked = $(this).find('input[type=radio]').is(':checked');
          $(this).toggleClass('is-checked', checked);
        });
      });
    "))
  ),
  
  div(
    class = "app-shell",
    
    # LEFT OBSERVATORY CONTROL RAIL
    tags$aside(
      class = "control-rail",
      div(
        class = "brand-block",
        div(class = "brand-tag", "STS3409 · Climate Lab"),
        h2(class = "brand-title", "ASEAN Climate & MLE Workbench"),
        div(class = "brand-coords", "NASA POWER · 21.96°N, 96.09°E")
      ),
      
      div(
        div(class = "rail-section-label", "1. Climate Variable"),
        div(
          class = "card-radio",
          radioButtons(
            inputId = "var_col",
            label = NULL,
            choices = c(
              "Air Temperature (T2M)"     = "T2M",
              "Relative Humidity (RH2M)"  = "RH2M",
              "Wind Speed (WS10M)"        = "WS10M",
              "Precipitation (PRECTOT)"   = "PRECTOTCORR"
            ),
            selected = "T2M"
          )
        )
      ),
      
      div(
        div(class = "rail-section-label", "2. Monsoon Regime"),
        selectInput(
          inputId = "season_choice",
          label = NULL,
          choices = c(
            "Full Annual Cycle"               = "All",
            "Hot / Pre-Monsoon (Mar–May, Oct)" = "Hot_PreMonsoon",
            "Southwest Monsoon (Jun–Sep)"     = "SW_Monsoon",
            "Northeast Cool & Dry (Nov–Feb)"  = "NE_Cool_Dry"
          ),
          selected = "All"
        )
      ),
      
      div(
        div(class = "rail-section-label", "3. Parametric Family"),
        div(
          class = "dist-pills",
          radioButtons(
            inputId = "dist_choice",
            label = NULL,
            choices = c(
              "Normal"  = "normal",
              "Gamma"   = "gamma",
              "Weibull" = "weibull"
            ),
            selected = "normal"
          )
        )
      ),
      
      div(
        class = "rail-check",
        checkboxInput(
          inputId = "positive_only",
          label = "Exclude zero-value days (x > 0)",
          value = FALSE
        )
      ),
      
      actionButton("run_fit", "Estimate MLE Model", class = "btn-estimate"),
      
      div(
        class = "rail-footnote",
        "Exact BFGS optimization with analytical score verification, 2D likelihood contours, and true 1D profile confidence intervals."
      )
    ),
    
    # RIGHT WORKSPACE
    tags$main(
      class = "workspace",
      uiOutput("workspace_header"),
      uiOutput("kpi_cards"),
      uiOutput("auto_filter_notice"),
      
      tabsetPanel(
        id = "main_tabs",
        
        tabPanel(
          "Series & Regimes",
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "Daily Time Series & Long-Term Trend"),
              span(class = "viz-caption", "LOWESS smoother (f = 0.08) overlaid on daily observations")
            ),
            plotOutput("ts_plot", height = "270px")
          ),
          div(
            class = "split-2",
            div(
              class = "viz-card",
              div(
                class = "viz-header",
                h3(class = "viz-title", "Empirical Distribution"),
                span(class = "viz-caption", "Histogram, KDE, mean & median")
              ),
              plotOutput("eda_hist", height = "270px")
            ),
            div(
              class = "viz-card",
              div(
                class = "viz-header",
                h3(class = "viz-title", "Seasonal Regimes"),
                span(class = "viz-caption", "Active regime highlighted")
              ),
              plotOutput("season_box", height = "270px")
            )
          )
        ),
        
        tabPanel(
          "Parameter Estimates",
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "Maximum Likelihood Parameter Estimates"),
              span(class = "viz-caption", "95% Wald & Profile Likelihood Intervals")
            ),
            uiOutput("plain_english_summary"),
            tableOutput("mle_table_pretty"),
            tags$details(
              style = "margin-top:14px; cursor:pointer;",
              tags$summary(style = "font-size:12px; font-weight:600; color:#6b7280;", "Inspect Raw Optimizer Output"),
              br(),
              verbatimTextOutput("mle_out")
            )
          ),
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "Candidate Family Comparison (AIC / BIC)"),
              span(class = "viz-caption", "Evaluated on the identical filtered sample; lower AIC indicates better fit")
            ),
            tableOutput("model_comp_table")
          )
        ),
        
        tabPanel(
          "Likelihood Surface",
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "Joint 2D Log-Likelihood Contours"),
              span(class = "viz-caption", "Confidence regions via 2-df chi-square likelihood ratio")
            ),
            plotOutput("surface_2d", height = "340px")
          ),
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "1D Profile Log-Likelihood Curves"),
              span(class = "viz-caption", "Nuisance parameter re-optimized at every point; dashed line at −1.92 (95% CI)")
            ),
            plotOutput("contour_out", height = "310px")
          )
        ),
        
        tabPanel(
          "Fit Diagnostics",
          div(
            class = "viz-card",
            div(
              class = "viz-header",
              h3(class = "viz-title", "Goodness-of-Fit Diagnostics"),
              span(class = "viz-caption", "Density overlay, Q-Q plot with 95% pointwise envelope, and ECDF alignment")
            ),
            div(
              class = "split-3",
              plotOutput("gof_hist", height = "300px"),
              plotOutput("gof_qq", height = "300px"),
              plotOutput("gof_cdf", height = "300px")
            )
          ),
          div(
            class = "split-even",
            div(
              class = "viz-card",
              div(
                class = "viz-header",
                h3(class = "viz-title", "Observed Fisher Information  I(θ̂)"),
                span(class = "viz-caption", "Negative Hessian at MLE")
              ),
              verbatimTextOutput("fisher_out")
            ),
            div(
              class = "viz-card",
              div(
                class = "viz-header",
                h3(class = "viz-title", "Asymptotic Covariance  I(θ̂)⁻¹"),
                span(class = "viz-caption", "Inverse Fisher Information")
              ),
              verbatimTextOutput("vcov_out")
            )
          )
        )
      )
    )
  )
)

# ------------------------------------------------------------------------------
# 5. Server Logic
# ------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  filtered_data <- reactive({
    df <- CLIMATE_DATA
    if (input$season_choice != "All") {
      df <- df[df$season == input$season_choice, , drop = FALSE]
    }
    df <- df[!is.na(df[[input$var_col]]), , drop = FALSE]
    
    n_before <- nrow(df)
    needs_pos <- isTRUE(input$positive_only) || (input$dist_choice %in% c("gamma", "weibull"))
    auto_filtered <- FALSE
    
    if (needs_pos) {
      df <- df[df[[input$var_col]] > 0, , drop = FALSE]
      if (!isTRUE(input$positive_only) && nrow(df) < n_before) {
        auto_filtered <- TRUE
      }
    }
    
    list(
      date          = df$date,
      x             = df[[input$var_col]],
      auto_filtered = auto_filtered,
      dropped_zeros = n_before - nrow(df)
    )
  })
  
  # Fits smoothly when inputs change or when button is pressed
  mle_fit <- eventReactive(
    list(input$run_fit, input$var_col, input$season_choice, input$dist_choice, input$positive_only),
    {
      dat <- filtered_data()
      x <- dat$x
      validate(need(length(x) >= 10, "Need at least 10 valid observations to fit MLE."))
      tryCatch(
        run_mle_engine(x, dist = input$dist_choice, conf_level = 0.95, compute_profile = TRUE),
        error = function(e) validate(need(FALSE, conditionMessage(e)))
      )
    },
    ignoreNULL = FALSE
  )
  
  output$workspace_header <- renderUI({
    meta <- VAR_META[[input$var_col]]
    div(
      class = "workspace-topbar",
      div(
        h1(class = "workspace-title", meta$name),
        div(class = "workspace-sub", SEASON_LABELS[[input$season_choice]])
      ),
      div(
        class = "context-pill",
        span(class = "context-dot", style = paste0("background:", meta$color)),
        sprintf("%s · %s Family", input$var_col, tools::toTitleCase(input$dist_choice))
      )
    )
  })
  
  output$auto_filter_notice <- renderUI({
    dat <- filtered_data()
    if (isTRUE(dat$auto_filtered)) {
      div(
        class = "support-banner",
        strong("Positive support enforced: "),
        sprintf(
          "%s is defined on x > 0. Excluded %s zero-value days so estimation remains valid.",
          tools::toTitleCase(input$dist_choice), format(dat$dropped_zeros, big.mark = ",")
        )
      )
    }
  })
  
  output$kpi_cards <- renderUI({
    dat <- filtered_data()
    meta <- VAR_META[[input$var_col]]
    x <- dat$x
    req(length(x) > 0)
    
    fit_info <- tryCatch({
      res <- mle_fit()
      list(ll = sprintf("%.1f", res$max_loglik), aic = sprintf("AIC %.1f", res$aic))
    }, error = function(e) list(ll = "—", aic = "Awaiting fit"))
    
    div(
      class = "kpi-grid",
      div(
        class = "kpi-card", style = paste0("--kpi-accent:", meta$color),
        div(class = "kpi-label", "Sample Size"),
        div(class = "kpi-value", format(length(x), big.mark = ",")),
        div(class = "kpi-sub", sprintf("%s to %s", format(min(dat$date), "%Y"), format(max(dat$date), "%Y")))
      ),
      div(
        class = "kpi-card", style = paste0("--kpi-accent:", meta$color),
        div(class = "kpi-label", "Sample Mean"),
        div(class = "kpi-value", sprintf("%.2f %s", mean(x), meta$unit)),
        div(class = "kpi-sub", sprintf("Median %.2f %s", median(x), meta$unit))
      ),
      div(
        class = "kpi-card", style = paste0("--kpi-accent:", meta$color),
        div(class = "kpi-label", "Dispersion (SD)"),
        div(class = "kpi-value", sprintf("%.2f %s", sd(x), meta$unit)),
        div(class = "kpi-sub", sprintf("IQR %.2f %s", IQR(x), meta$unit))
      ),
      div(
        class = "kpi-card", style = "--kpi-accent:#121e27",
        div(class = "kpi-label", "Max Log-Likelihood"),
        div(class = "kpi-value", fit_info$ll),
        div(class = "kpi-sub", fit_info$aic)
      )
    )
  })
  
  # Tab 1a: Time Series
  output$ts_plot <- renderPlot({
    dat <- filtered_data()
    meta <- VAR_META[[input$var_col]]
    validate(need(length(dat$x) > 0, "No valid observations for this filter."))
    
    plot_theme(mar = c(3.1, 4.2, 0.8, 1.0))
    yr <- range(dat$x, na.rm = TRUE)
    pad <- diff(yr) * 0.08
    ylim_use <- c(yr[1] - pad * 0.4, yr[2] + pad)
    
    plot(
      dat$date, dat$x, type = "n", ylim = ylim_use,
      xlab = "", ylab = sprintf("%s (%s)", input$var_col, meta$unit),
      axes = FALSE
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    lines(dat$date, dat$x, col = adjustcolor(meta$color, alpha.f = 0.34), lwd = 0.75)
    abline(h = mean(dat$x), col = "#94a3b8", lty = 2, lwd = 1.2)
    
    if (length(dat$x) > 30) {
      sm <- lowess(as.numeric(dat$date), dat$x, f = 0.08)
      lines(as.Date(sm$x, origin = "1970-01-01"), sm$y, col = "#111827", lwd = 2.1)
      legend(
        "topright", horiz = TRUE,
        legend = c("Daily", "LOWESS trend", sprintf("Mean (%.1f)", mean(dat$x))),
        col = c(adjustcolor(meta$color, alpha.f = 0.7), "#111827", "#94a3b8"),
        lty = c(1, 1, 2), lwd = c(1.2, 2.1, 1.2), bty = "n", cex = 0.8
      )
    }
    axis.Date(1, at = pretty(dat$date, n = 8), col = "#cbd5e1")
    axis(2, col = "#cbd5e1")
    box(bty = "l", col = "#cbd5e1")
  }, res = 120)
  
  # Tab 1b: Empirical Histogram
  output$eda_hist <- renderPlot({
    dat <- filtered_data()
    meta <- VAR_META[[input$var_col]]
    validate(need(length(dat$x) > 0, "No valid observations for this filter."))
    
    plot_theme(mar = c(3.8, 4.1, 0.8, 0.8))
    h <- hist(dat$x, breaks = 36, plot = FALSE)
    dens <- density(dat$x)
    ylim_max <- max(c(h$density, dens$y)) * 1.15
    
    plot(
      h, freq = FALSE, ylim = c(0, ylim_max),
      col = adjustcolor(meta$color, alpha.f = 0.20), border = "#ffffff",
      main = "", xlab = sprintf("%s (%s)", input$var_col, meta$unit),
      ylab = "Density", axes = FALSE
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    plot(h, freq = FALSE, col = adjustcolor(meta$color, alpha.f = 0.20), border = "#ffffff", add = TRUE)
    polygon(
      c(dens$x, rev(dens$x)), c(dens$y, rep(0, length(dens$y))),
      col = adjustcolor(meta$color, alpha.f = 0.08), border = NA
    )
    lines(dens, col = meta$color, lwd = 2.2)
    abline(v = mean(dat$x), col = "#111827", lwd = 1.5, lty = 2)
    abline(v = median(dat$x), col = "#c27803", lwd = 1.5, lty = 3)
    
    legend(
      "topright",
      legend = c(
        "Kernel density",
        sprintf("Mean = %.2f", mean(dat$x)),
        sprintf("Median = %.2f", median(dat$x))
      ),
      col = c(meta$color, "#111827", "#c27803"),
      lty = c(1, 2, 3), lwd = c(2.2, 1.5, 1.5), bty = "n", cex = 0.78
    )
    axis(1, col = "#cbd5e1")
    axis(2, col = "#cbd5e1")
    box(bty = "l", col = "#cbd5e1")
  }, res = 120)
  
  # Tab 1c: Seasonal Regime Boxplot Comparison
  output$season_box <- renderPlot({
    meta <- VAR_META[[input$var_col]]
    df <- CLIMATE_DATA[!is.na(CLIMATE_DATA[[input$var_col]]), , drop = FALSE]
    if (isTRUE(input$positive_only) || (input$dist_choice %in% c("gamma", "weibull"))) {
      df <- df[df[[input$var_col]] > 0, , drop = FALSE]
    }
    validate(need(nrow(df) > 10, "Insufficient observations."))
    
    plot_theme(mar = c(3.8, 3.9, 0.8, 0.8))
    lvls <- levels(df$season)
    fill_cols <- sapply(lvls, function(s) {
      if (input$season_choice == "All" || input$season_choice == s) {
        adjustcolor(meta$color, alpha.f = 0.35)
      } else "#eceee9"
    })
    bord_cols <- sapply(lvls, function(s) {
      if (input$season_choice == "All" || input$season_choice == s) meta$color else "#9ca3af"
    })
    
    boxplot(
      df[[input$var_col]] ~ df$season,
      names = unname(SEASON_SHORT[lvls]),
      col = fill_cols, border = bord_cols,
      outline = FALSE, boxwex = 0.52,
      ylab = sprintf("%s (%s)", input$var_col, meta$unit),
      xlab = "", frame = FALSE, axes = FALSE,
      staplewex = 0.35, medlwd = 2
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    boxplot(
      df[[input$var_col]] ~ df$season,
      names = unname(SEASON_SHORT[lvls]),
      col = fill_cols, border = bord_cols,
      outline = FALSE, boxwex = 0.52,
      staplewex = 0.35, medlwd = 2, add = TRUE, axes = FALSE
    )
    axis(1, at = seq_along(lvls), labels = unname(SEASON_SHORT[lvls]), col = "#cbd5e1", tick = FALSE)
    axis(2, col = "#cbd5e1")
    box(bty = "l", col = "#cbd5e1")
  }, res = 120)
  
  # Tab 2: Summary & Tables
  output$plain_english_summary <- renderUI({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    p1 <- res$par[1]; p2 <- res$par[2]
    
    msg <- if (res$dist == "normal") {
      sprintf(
        "The fitted Normal distribution centers at μ̂ = %.2f %s with daily spread σ̂ = %.2f %s across %s observations.",
        p1, meta$unit, p2, meta$unit, format(res$n, big.mark = ",")
      )
    } else if (res$dist == "gamma") {
      sprintf(
        "The fitted Gamma distribution estimates shape α̂ = %.3f and rate β̂ = %.3f, implying an expected mean of %.2f %s.",
        p1, p2, p1 / p2, meta$unit
      )
    } else {
      sprintf(
        "The fitted Weibull distribution estimates shape k̂ = %.3f (%s) and characteristic scale λ̂ = %.2f %s.",
        p1, ifelse(p1 < 1, "heavy-tailed decay", "unimodal skewed"), p2, meta$unit
      )
    }
    
    div(class = "takeaway-box", style = paste0("border-left-color:", meta$color),
        strong("Interpretation: "), msg)
  })
  
  output$mle_table_pretty <- renderTable({
    res <- mle_fit()
    tbl <- res$table
    data.frame(
      Parameter       = tbl$parameter,
      `MLE`           = sprintf("%.5f", tbl$mle),
      `Std. Error`    = sprintf("%.5f", tbl$std_error),
      `95% Wald CI`   = sprintf("[%.4f, %.4f]", tbl$wald_lower, tbl$wald_upper),
      `95% Profile CI` = sprintf("[%.4f, %.4f]", tbl$profile_lower, tbl$profile_upper),
      `Score ∇ℓ(θ̂)`   = sprintf("%.2e", tbl$score_at_mle),
      check.names = FALSE
    )
  }, striped = FALSE, hover = TRUE, bordered = FALSE, width = "100%")
  
  output$mle_out <- renderPrint({
    res <- mle_fit()
    cat(sprintf(
      "Variable: %s | Regime: %s | Family: %s | n = %d | Max LogLik = %.4f | AIC = %.2f | Conv = %d\n\n",
      input$var_col, input$season_choice, res$dist, res$n, res$max_loglik, res$aic, res$convergence
    ))
    print(res$table, digits = 5, row.names = FALSE)
  })
  
  output$model_comp_table <- renderTable({
    dat <- filtered_data()
    x <- dat$x
    req(length(x) >= 10)
    
    fams <- c("normal", "gamma", "weibull")
    fits <- lapply(fams, function(d) {
      tryCatch(run_mle_engine(x, dist = d, compute_profile = FALSE), error = function(e) NULL)
    })
    
    aics <- sapply(fits, function(f) if (is.null(f)) NA_real_ else f$aic)
    best_aic <- if (any(is.finite(aics))) min(aics, na.rm = TRUE) else NA_real_
    
    rows <- lapply(seq_along(fams), function(i) {
      f <- fits[[i]]
      lbl <- tools::toTitleCase(fams[i])
      if (fams[i] == input$dist_choice) lbl <- paste0(lbl, " (Active)")
      if (is.null(f)) {
        data.frame(
          Family = lbl, `Log-Likelihood` = "—", AIC = "—", BIC = "—",
          `ΔAIC` = "Requires x > 0", Status = "Ineligible", check.names = FALSE
        )
      } else {
        daic <- f$aic - best_aic
        data.frame(
          Family           = lbl,
          `Log-Likelihood` = sprintf("%.2f", f$max_loglik),
          AIC              = sprintf("%.2f", f$aic),
          BIC              = sprintf("%.2f", f$bic),
          `ΔAIC`           = sprintf("%.2f", daic),
          Status           = if (abs(daic) < 1e-6) "Best Fit" else "",
          check.names      = FALSE
        )
      }
    })
    out <- do.call(rbind, rows)
    ord <- order(ifelse(is.na(aics), Inf, aics))
    out[ord, , drop = FALSE]
  }, striped = FALSE, hover = TRUE, bordered = FALSE, width = "100%")
  
  # Tab 3a: 2D Joint Log-Likelihood Contour Surface
  output$surface_2d <- renderPlot({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    p1 <- res$par[1]; p2 <- res$par[2]
    se1 <- res$table$std_error[1]; se2 <- res$table$std_error[2]
    lbl1 <- res$table$parameter[1]; lbl2 <- res$table$parameter[2]
    
    span1 <- max(3.8 * se1, abs(p1) * 0.002)
    span2 <- max(3.8 * se2, abs(p2) * 0.002)
    lo1 <- if (res$dist == "normal") p1 - span1 else max(1e-5, p1 - span1)
    lo2 <- max(1e-5, p2 - span2)
    
    g1 <- seq(lo1, p1 + span1, length.out = 55)
    g2 <- seq(lo2, p2 + span2, length.out = 55)
    z_rel <- compute_ll_surface(res$dist, res$x, g1, g2) - res$max_loglik
    z_plot <- pmax(z_rel, -12)
    
    pal <- colorRampPalette(c("#f4f5f3", "#dbe6ec", "#96bdd0", "#3a7ca0", "#14374d"))(60)
    
    plot_theme(mar = c(4.0, 4.6, 1.0, 1.2))
    image(
      g1, g2, z_plot, col = pal, zlim = c(-12, 0),
      xlab = lbl1, ylab = lbl2, axes = FALSE
    )
    
    lvls_2d <- -0.5 * qchisq(c(0.50, 0.90, 0.95, 0.99), df = 2)
    contour(
      g1, g2, z_rel, levels = lvls_2d,
      labels = c("50%", "90%", "95%", "99%"),
      col = c("#ffffff", "#ffffff", "#f59e0b", "#cbd5e1"),
      lwd = c(1.1, 1.1, 2.2, 1.1),
      lty = c(1, 1, 1, 2),
      labcex = 0.78, add = TRUE
    )
    abline(v = p1, h = p2, col = adjustcolor("#ffffff", alpha.f = 0.45), lty = 3, lwd = 1)
    points(p1, p2, pch = 21, bg = meta$color, col = "#ffffff", cex = 1.5, lwd = 1.8)
    
    legend(
      "topright",
      legend = c(sprintf("MLE (%.4f, %.4f)", p1, p2), "95% Joint CR"),
      pch = c(21, NA), pt.bg = c(meta$color, NA),
      col = c("#ffffff", "#f59e0b"), lty = c(NA, 1), lwd = c(1.5, 2.2),
      bg = adjustcolor("#121e27", alpha.f = 0.82), text.col = "#ffffff",
      box.col = NA, cex = 0.8
    )
    axis(1, col = "#cbd5e1")
    axis(2, col = "#cbd5e1")
    box(col = "#cbd5e1")
  }, res = 120)
  
  # Tab 3b: True 1D Profile Likelihood Curves
  output$contour_out <- renderPlot({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    cutoff_95 <- -0.5 * qchisq(0.95, df = 1)
    
    plot_prof <- function(idx) {
      est   <- res$par[idx]
      se    <- res$table$std_error[idx]
      lbl   <- res$table$parameter[idx]
      ci_lo <- res$table$profile_lower[idx]
      ci_hi <- res$table$profile_upper[idx]
      
      half_w <- max(3.6 * se,
                    if (is.finite(ci_lo)) 1.5 * (est - ci_lo) else 0,
                    if (is.finite(ci_hi)) 1.5 * (ci_hi - est) else 0)
      lo <- if (res$dist == "normal" && idx == 1L) est - half_w else max(1e-5, est - half_w)
      hi <- est + half_w
      grid <- seq(lo, hi, length.out = 65)
      
      rel_ll <- eval_true_profile(res$dist, res$x, res$par, grid, idx) - res$max_loglik
      
      plot(
        grid, rel_ll, type = "n", ylim = c(-5.2, 0.5),
        xlab = sprintf("Candidate %s", lbl),
        ylab = "Relative profile log-likelihood",
        main = sprintf("%s  (MLE = %.4f)", lbl, est),
        axes = FALSE
      )
      abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
      
      in_ci <- which(is.finite(rel_ll) & rel_ll >= cutoff_95)
      if (length(in_ci) > 1) {
        polygon(
          c(grid[in_ci[1]], grid[in_ci], grid[in_ci[length(in_ci)]]),
          c(-5.2, rel_ll[in_ci], -5.2),
          col = adjustcolor(meta$color, alpha.f = 0.14), border = NA
        )
      }
      lines(grid, rel_ll, col = "#111827", lwd = 2.2)
      abline(h = cutoff_95, col = "#c44d34", lty = 2, lwd = 1.4)
      segments(est, -5.2, est, 0, col = meta$color, lwd = 1.5, lty = 1)
      points(est, 0, pch = 21, bg = meta$color, col = "#ffffff", cex = 1.35, lwd = 1.5)
      
      if (is.finite(ci_lo) && is.finite(ci_hi)) {
        segments(c(ci_lo, ci_hi), -5.2, c(ci_lo, ci_hi), cutoff_95,
                 col = "#c44d34", lty = 3, lwd = 1.4)
      }
      
      legend(
        "bottomleft",
        legend = c(
          sprintf("95%% Profile CI: [%.4f, %.4f]", ci_lo, ci_hi),
          "95% threshold (−1.92)"
        ),
        col = c(adjustcolor(meta$color, alpha.f = 0.55), "#c44d34"),
        pch = c(15, NA), lty = c(NA, 2), lwd = c(NA, 1.4),
        pt.cex = c(1.5, NA), bty = "n", cex = 0.78
      )
      axis(1, col = "#cbd5e1")
      axis(2, col = "#cbd5e1")
      box(bty = "l", col = "#cbd5e1")
    }
    
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    plot_theme(mar = c(4.0, 4.2, 2.2, 1.2), mfrow = c(1, 2))
    plot_prof(1L)
    plot_prof(2L)
  }, res = 120)
  
  # Tab 4: Goodness-of-Fit Diagnostics
  output$fisher_out <- renderPrint({
    print(mle_fit()$fisher_info, digits = 5)
  })
  
  output$vcov_out <- renderPrint({
    print(mle_fit()$vcov, digits = 5)
  })
  
  output$gof_hist <- renderPlot({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    x <- res$x
    xg <- seq(min(x), max(x), length.out = 400)
    
    pdf_vals <- switch(
      res$dist,
      normal  = dnorm(xg, mean = res$par[1], sd = res$par[2]),
      gamma   = dgamma(xg, shape = res$par[1], rate = res$par[2]),
      weibull = dweibull(xg, shape = res$par[1], scale = res$par[2])
    )
    
    plot_theme(mar = c(3.8, 4.0, 2.2, 0.8))
    h <- hist(x, breaks = 30, plot = FALSE)
    ylim_max <- max(c(h$density, pdf_vals), na.rm = TRUE) * 1.14
    
    plot(
      h, freq = FALSE, ylim = c(0, ylim_max),
      col = "#e5e7e4", border = "#ffffff",
      main = sprintf("Density Fit (%s)", tools::toTitleCase(res$dist)),
      xlab = input$var_col, ylab = "Density", axes = FALSE
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    plot(h, freq = FALSE, col = "#e5e7e4", border = "#ffffff", add = TRUE)
    lines(xg, pdf_vals, col = meta$color, lwd = 2.3)
    legend(
      "topright", legend = c("Observed", "Fitted PDF"),
      col = c("#d4d8d2", meta$color), pch = c(15, NA), lty = c(NA, 1),
      pt.cex = 1.3, lwd = 2.2, bty = "n", cex = 0.78
    )
    axis(1, col = "#cbd5e1"); axis(2, col = "#cbd5e1"); box(bty = "l", col = "#cbd5e1")
  }, res = 120)
  
  output$gof_qq <- renderPlot({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    x_sorted <- sort(res$x)
    n <- length(x_sorted)
    
    # Keep full tails + evenly thinned interior for crisp rendering on large n
    idx <- if (n > 800) {
      sort(unique(c(1:40, round(seq(41, n - 40, length.out = 500)), (n - 39):n)))
    } else seq_len(n)
    
    probs <- ppoints(n)[idx]
    q_samp <- x_sorted[idx]
    
    q_theo <- switch(
      res$dist,
      normal  = qnorm(probs, mean = res$par[1], sd = res$par[2]),
      gamma   = qgamma(probs, shape = res$par[1], rate = res$par[2]),
      weibull = qweibull(probs, shape = res$par[1], scale = res$par[2])
    )
    d_theo <- switch(
      res$dist,
      normal  = dnorm(q_theo, mean = res$par[1], sd = res$par[2]),
      gamma   = dgamma(q_theo, shape = res$par[1], rate = res$par[2]),
      weibull = dweibull(q_theo, shape = res$par[1], scale = res$par[2])
    )
    
    se_q <- 1.96 * sqrt(probs * (1 - probs) / n) / pmax(d_theo, 1e-8)
    lims <- range(c(q_theo, q_samp), na.rm = TRUE)
    band_lo <- pmax(lims[1] - diff(lims) * 0.1, q_theo - se_q)
    band_hi <- pmin(lims[2] + diff(lims) * 0.1, q_theo + se_q)
    
    plot_theme(mar = c(3.8, 4.0, 2.2, 0.8))
    plot(
      q_theo, q_samp, xlim = lims, ylim = lims, type = "n",
      main = sprintf("Q-Q Alignment (%s)", tools::toTitleCase(res$dist)),
      xlab = "Theoretical quantiles", ylab = "Sample quantiles", axes = FALSE
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    abline(v = axTicks(1), col = "#eff1ee", lwd = 1)
    polygon(
      c(q_theo, rev(q_theo)), c(band_lo, rev(band_hi)),
      col = adjustcolor("#94a3b8", alpha.f = 0.22), border = NA
    )
    abline(a = 0, b = 1, col = "#111827", lty = 2, lwd = 1.6)
    points(q_theo, q_samp, pch = 16, cex = 0.55, col = adjustcolor(meta$color, alpha.f = 0.65))
    axis(1, col = "#cbd5e1"); axis(2, col = "#cbd5e1"); box(bty = "l", col = "#cbd5e1")
  }, res = 120)
  
  output$gof_cdf <- renderPlot({
    res <- mle_fit()
    meta <- VAR_META[[input$var_col]]
    x_sorted <- sort(res$x)
    n <- length(x_sorted)
    xg <- seq(min(x_sorted), max(x_sorted), length.out = 400)
    
    cdf_fn <- switch(
      res$dist,
      normal  = function(v) pnorm(v, mean = res$par[1], sd = res$par[2]),
      gamma   = function(v) pgamma(v, shape = res$par[1], rate = res$par[2]),
      weibull = function(v) pweibull(v, shape = res$par[1], scale = res$par[2])
    )
    cdf_vals <- cdf_fn(xg)
    f_sorted <- cdf_fn(x_sorted)
    ks_d <- max(pmax(abs(seq_len(n) / n - f_sorted), abs((seq_len(n) - 1) / n - f_sorted)))
    
    plot_theme(mar = c(3.8, 4.0, 2.2, 0.8))
    plot(
      ecdf(x_sorted), verticals = TRUE, do.points = FALSE, col = "#111827", lwd = 1.8,
      main = sprintf("Cumulative Fit  (KS D = %.3f)", ks_d),
      xlab = input$var_col, ylab = "Cumulative probability", axes = FALSE
    )
    abline(h = axTicks(2), col = "#eff1ee", lwd = 1)
    plot(ecdf(x_sorted), verticals = TRUE, do.points = FALSE, col = "#111827", lwd = 1.8, add = TRUE)
    lines(xg, cdf_vals, col = meta$color, lwd = 2.2)
    legend(
      "bottomright", legend = c("Empirical CDF", "Fitted CDF"),
      col = c("#111827", meta$color), lty = 1, lwd = c(1.8, 2.2), bty = "n", cex = 0.78
    )
    axis(1, col = "#cbd5e1"); axis(2, col = "#cbd5e1"); box(bty = "l", col = "#cbd5e1")
  }, res = 120)
}

shinyApp(ui = ui, server = server)
