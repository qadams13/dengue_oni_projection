#script to pull forecasted Nino3.4 from the IRI ENSO plume forecasts

library(tidyverse)
library(lubridate)
library(zoo)
library(janitor)
library(rvest)

# ------------------------------------------------------------
# Historical observed Niño3.4 from NOAA PSL/CPC
# ------------------------------------------------------------

download_historical_nino34 <- function() {
  
  url <- "https://psl.noaa.gov/data/correlation/nina34.data"
  
  raw <- readr::read_lines(url)
  
  #take avergae of dynamical models
  
  # NOAA standard PSL format:
  # first row: start_year end_year
  # rows: year Jan Feb ... Dec
  # final rows contain missing value / metadata
  
  data_lines <- raw[
    stringr::str_detect(raw, "^\\s*\\d{4}\\s+")
  ]
  
  nino <- readr::read_table(
    paste(data_lines, collapse = "\n"),
    col_names = c("year", month.abb),
    show_col_types = FALSE
  ) |>
    pivot_longer(
      cols = all_of(month.abb),
      names_to = "month",
      values_to = "nino34_obs"
    ) |>
    mutate(
      month_num = match(month, month.abb),
      date = ymd(paste(year, month_num, "15", sep = "-")),
      nino34_obs = na_if(nino34_obs, -99.99)
    ) |>
    select(date, year, month_num, nino34_obs)
  
  nino
}

hist_nino34 <- download_historical_nino34()

# ------------------------------------------------------------
# Forecast Niño3.4 input format
# ------------------------------------------------------------
# structure:
# issue_date = date forecast was issued/initialized
# target_date = month or midpoint of 3-month season being forecast
# nino34_fcst = forecast Niño3.4 anomaly
# model = model name or "multimodel_mean"
# forecast_type = "dynamical", "statistical", "ensemble_mean", etc.

nino34_fcst <- tibble(
  issue_date = as.Date("2026-05-19"),
  target_season = c("MJJ", "JJA", "JAS", "ASO", "SON", "OND", "NDJ", "DJF", "JFM"),
  nino34_fcst = c(0.8, 1.0, 1.2, 1.4, 1.5, 1.6, 1.5, 1.4, 1.2),
  model = "multimodel_mean"
)

# ------------------------------------------------------------
# Convert 3-month seasons to target dates
# ------------------------------------------------------------

season_lookup <- tibble(
  target_season = c("DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ",
                    "JJA", "JAS", "ASO", "SON", "OND", "NDJ"),
  target_month = 1:12
)

process_nino34_forecasts <- function(fcst_df) {
  
  fcst_df |>
    left_join(season_lookup, by = "target_season") |>
    mutate(
      issue_year = year(issue_date),
      issue_month = month(issue_date),
      
      target_year = case_when(
        target_season %in% c("DJF", "JFM") & issue_month >= 7 ~ issue_year + 1L,
        TRUE ~ issue_year
      ),
      
      target_date = ymd(paste(target_year, target_month, "15", sep = "-")),
      lead_months = interval(issue_date, target_date) %/% months(1)
    ) |>
    select(
      issue_date, target_date, target_season, lead_months,
      model, nino34_fcst
    )
}

nino34_fcst_clean <- process_nino34_forecasts(nino34_fcst)


# ------------------------------------------------------------
# Create observed lagged Niño3.4 predictors
# ------------------------------------------------------------

add_observed_nino34_lags <- function(disease_df, hist_nino34, lags = 0:12) {
  
  out <- disease_df |>
    mutate(date = floor_date(date, "month") + days(14))
  
  for (L in lags) {
    tmp <- hist_nino34 |>
      transmute(
        date = date %m+% months(L),
        !!paste0("nino34_obs_lag", L) := nino34_obs
      )
    
    out <- out |>
      left_join(tmp, by = "date")
  }
  
  out
}

# ------------------------------------------------------------
# Add forecast Niño3.4 predictors by lead
# ------------------------------------------------------------

add_forecast_nino34_leads <- function(disease_df, fcst_df, leads = c(1, 3, 6, 9)) {
  
  out <- disease_df |>
    mutate(date = floor_date(date, "month") + days(14))
  
  for (L in leads) {
    
    tmp <- fcst_df |>
      filter(lead_months == L) |>
      group_by(target_date) |>
      summarise(
        !!paste0("nino34_fcst_lead", L) := mean(nino34_fcst, na.rm = TRUE),
        !!paste0("nino34_fcst_sd_lead", L) := sd(nino34_fcst, na.rm = TRUE),
        .groups = "drop"
      ) |>
      rename(date = target_date)
    
    out <- out |>
      left_join(tmp, by = "date")
  }
  
  out
}

# ------------------------------------------------------------
# Combine into disease forecasting dataset
# ------------------------------------------------------------

disease_model_df <- dengue |>
  add_observed_nino34_lags(
    hist_nino34 = hist_nino34,
    lags = 0:12
  ) |>
  add_forecast_nino34_leads(
    fcst_df = nino34_fcst_clean,
    leads = c(1, 3, 6, 9)
  )
