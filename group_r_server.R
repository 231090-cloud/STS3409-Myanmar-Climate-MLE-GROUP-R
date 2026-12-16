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
