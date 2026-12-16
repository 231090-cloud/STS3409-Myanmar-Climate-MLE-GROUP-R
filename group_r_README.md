# STS3409-ASEAN-Climate-MLE-GROUP-R
Interactive R Shiny MLE Explorer for ASEAN Climate Indicators

**Group R** | Bachelor of Science in Statistics with Honours  
Department of Mathematics and Statistics, Faculty of Science, Universiti Putra Malaysia (UPM)  
**Course Lecturer:** Dr. Ahmad Hakiim Jamaluddin  
**Repository:** [sts3409-group-r/Assignment-one](https://github.com/231090-cloud/STS3409-ASEAN-Climate-MLE-GROUP-R)

---

## 1. Executive Summary

The **ASEAN Climate & MLE Workbench** is an interactive computational statistics environment built in **R Shiny** (`groupRcompstats.R`) for parametric Maximum Likelihood Estimation (MLE), joint likelihood surface mapping, profile likelihood interval estimation, and multi-model selection across Southeast Asian meteorological regimes.

Designed with a zero-dependency base R graphics and custom CSS observatory interface, the platform eliminates black-box statistical abstractions by pairing exact analytical derivations (score vectors $\nabla \ell(\theta)$, Observed Fisher Information $I(\hat{\theta})$, and sufficient-statistic likelihood surfaces) with real-time visual goodness-of-fit diagnostics.

---

## 2. Research Team & Role Allocation

| Member Name | Matric ID | Core Responsibilities |
| :--- | :--- | :--- |
| **Siti Syazwani Binti Mohammad Shaiful** | `230093` | Data Wrangling & Mathematical Derivation: NASA POWER ingestion pipeline, sentinel {-999} handling, ITCZ seasonal regime stratification, and analytical log-likelihood/score derivations (Normal, Gamma, Weibull). |
| **Muhammad Amir Hakim Bin Mohd Fauzan** | `231090` | MLE Engine & ShinyR UI/Server Architecture: BFGS optimization, Observed Fisher Information inversion, Brent's root-finding profile likelihood curves, native Shiny dashboard layout, and 3-panel fit diagnostics. |
| **Manashwinn Rao A/L Krishnasamy** | `229328` | Climatological Analysis & Report Writing: Goodness-of-fit synthesis across ASEAN monsoon regimes, LaTeX typesetting, final manuscript editing, and GitHub repository documentation. |

---

## 3. Repository Architecture

| Directory / File | Module Role | Key Functions & Technical Scope |
| :--- | :--- | :--- |
| `groupRcompstats.R` | Complete Standalone App | Self-contained single-file Shiny application (`ui` + `server` + analytical engine). |
| `app.R` | Modular Entry Point | Launches the Shiny application cleanly via `shiny::runApp()`. |
| `R/01_data_pipeline.R` | Data Engineering | `load_and_clean_climate()` — parses NASA POWER CSV (skipping 12 header lines), recodes `-999` to `NA`, maps `YEAR` + `DOY` to `Date`, stratifies monsoon seasons, and provides an $n = 18,250$ simulated fallback. |
| `R/02_likelihood_engines.R` | Analytical Likelihoods | Exact `loglik_*`, `nll_*`, and `score_*` functions for Normal, Gamma, and Weibull; `compute_ll_surface()` (sufficient-statistic 2D matrix); `eval_true_profile()` (analytical/Brent 1D profile evaluator). |
| `R/03_mle_optimizer.R` | Numerical Inference | `run_mle_engine()` and `profile_ci_1d()` — Method-of-Moments initialization, `BFGS` quasi-Newton optimization, symmetric eigenvalue positive-definiteness check ($\lambda_{\min} > 10^{-10}$), `uniroot` profile CIs, `AIC`, and `BIC`. |
| `R/04_ui_observatory.R` | Observatory Interface | Custom CSS two-pane layout with dark control rail, tactile variable cards, monsoon selector, 3-way distribution pills, and automated positive-support filtering ($x > 0$). |
| `R/05_server_diagnostics.R` | Visual Analytics | Reactive server outputs for LOWESS trends, seasonal boxplots, 2D $\chi^2$ contours, 1D profile curves, density overlays, thinned Q–Q plots with 95% asymptotic envelopes, and ECDF with Kolmogorov–Smirnov $D$. |
| `data/raw/` | Meteorological Archive | Raw NASA POWER daily point observations (`21.96°N, 96.09°E`, Local Solar Time). |
| `docs/` | Scientific Deliverables | Formal 5-page A4 scientific manuscript (`.docx` / `.pdf`) and peer evaluation matrix. |
| `tests/` | Verification Suite | Automated checks confirming $\|\nabla \ell(\hat{\theta})\|_\infty < 10^{-5}$ and positive-definite Hessians across all candidate models. |
---

## 4. Data Dictionary
Source: **NASA POWER Point Daily Archive** (`21.96°N, 96.09°E`, Local Solar Time), 1 January 1981 – 9 December 2026 (with built-in simulated fallback of $n = 18,250$ daily observations from 1976–2025 when the CSV is not present locally).

| Variable Name | Raw NASA Column | Data Type | Unit | Conversion / Formula | Description |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `date` | `YEAR`, `DOY` | `Date` | `YYYY-MM-DD` | `as.Date(sprintf("%04d-%03d", YEAR, DOY), "%Y-%j")` | Chronologically sorted calendar date of daily observation |
| `T2M` | `T2M` | `numeric` | `°C` | Recode `-999` $\rightarrow$ `NA` | Daily mean air temperature at 2 meters |
| `RH2M` | `RH2M` | `numeric` | `%` | Recode `-999` $\rightarrow$ `NA` | Daily relative humidity at 2 meters |
| `WS10M` | `WS10M` | `numeric` | `m/s` | Recode `-999` $\rightarrow$ `NA` | Daily wind speed at 10 meters |
| `PRECTOTCORR` | `PRECTOTCORR` | `numeric` | `mm/day` | Recode `-999` $\rightarrow$ `NA` | Daily bias-corrected total precipitation |
| `month` | Derived | `integer` | `1–12` | `as.integer(format(date, "%m"))` | Calendar month index used for seasonal classification |
| `season` | Derived | `factor` | Category | `Hot_PreMonsoon` (Mar–May, Oct), `SW_Monsoon` (Jun–Sep), `NE_Cool_Dry` (Nov–Feb) | ASEAN monsoon regime stratification |

---

## 5. How to Run Locally in R / RStudio
1. Ensure R ($\ge 4.0$) and the `shiny` package are installed:
   ```r
   install.packages("shiny")
