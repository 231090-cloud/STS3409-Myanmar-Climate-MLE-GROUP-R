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
