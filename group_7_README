# STS3409-ASEAN-Climate-MLE-GROUP-R
Interactive R Shiny MLE Explorer for ASEAN Climate Indicators

**Group S** | Bachelor of Science in Statistics with Honours  
Faculty of Science, Universiti Putra Malaysia (UPM)  
**Lecturer:** Dr. Ahmad Hakiim Jamaluddin  

---

## Team Members
1. **Siti Syazwani Binti Mohammad Shaiful** (``)
2. **Muhammad Amir Hakim Bin Mohd Fauzan** (`231090`)
3. **Manashwinn Rao A/L Krishnasamy** (``)

---

## Repository Structure
* `groupRcompstats.R` — Complete single-file R Shiny application (`app.R` equivalent) built with base `shiny` and base R `graphics` (zero external UI/plotting dependencies). Includes:
  * **Data Loading & Preprocessing (`load_and_clean_climate`):** NASA POWER CSV ingestion (skipping the 12-line metadata header), `-999` sentinel replacement with `NA`, ISO date reconstruction from `YEAR` and `DOY`, seasonal monsoon stratification (`Hot_PreMonsoon`, `SW_Monsoon`, `NE_Cool_Dry`), and an automatic $n = 18,250$ simulated fallback generator if the CSV file is absent.
  * **Analytical Likelihood & Optimization Engine (`run_mle_engine`):** Exact log-likelihood, negative log-likelihood, and analytical score functions ($\nabla \ell(\theta)$) for **Normal**, **Gamma**, and **Weibull** distributions; BFGS quasi-Newton optimization (`optim(..., method = "BFGS", hessian = TRUE)`); Observed Fisher Information $I(\hat{\theta})$ eigenvalue positive-definiteness checks; asymptotic covariance $I(\hat{\theta})^{-1}$; 95% Wald and true 1D Profile Likelihood confidence intervals (`profile_ci_1d`, `eval_true_profile`); sufficient-statistic 2D joint log-likelihood surface matrices (`compute_ll_surface`); and multi-model `AIC`/`BIC` comparison.
  * **Observatory Dashboard UI & Server:** Two-pane workspace featuring a dark observatory control rail (tactile variable radio cards, monsoon regime selector, 3-way distribution pills, and automatic zero-day filtering $x > 0$ for Gamma/Weibull) and four analytical tabs:
    1. **Series & Regimes** — Daily time series with LOWESS trend smoother ($f = 0.08$), empirical kernel density overlay with mean/median markers, and seasonal regime boxplots.
    2. **Parameter Estimates** — Plain-English model takeaway, 95% Wald and Profile Likelihood CI table with gradient verification, raw optimizer output, and live Normal vs. Gamma vs. Weibull `AIC`/`BIC` ranking.
    3. **Likelihood Surface** — Joint 2D log-likelihood contour heatmap (`50%`, `90%`, `95%`, `99%` chi-square confidence regions) and true 1D profile log-likelihood peak curves with shaded 95% confidence intervals (cutoff $= -1.92$).
    4. **Fit Diagnostics** — Fitted PDF density overlay, Q–Q alignment plot with 95% pointwise asymptotic envelope, ECDF alignment annotated with the Kolmogorov–Smirnov $D$ statistic, Observed Fisher Information $I(\hat{\theta})$, and asymptotic covariance $I(\hat{\theta})^{-1}$.
* `POWER_Point_Daily_19810101_20261209_021d96N_096d09E_LST.csv` — Daily meteorological dataset retrieved from the NASA POWER point archive.

---

## Data Dictionary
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

## How to Run Locally in R / RStudio
1. Ensure R ($\ge 4.0$) and the `shiny` package are installed:
   ```r
   install.packages("shiny")
