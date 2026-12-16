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
