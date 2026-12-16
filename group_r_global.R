library(shiny)
source("group_r_data_cleaning.R")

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
    if (is.null(opt_nuis) || opt_nuis$convergence != 0L \vert{}\vert{} !is.finite(opt_nuis$value)) {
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
  if (any(!is.finite(opt$par)) || any(opt$par <= bounds_lo) \vert{}\vert{} any(opt$par >= bounds_hi)) {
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
