library(tidyverse)
library(lubridate)
library(zoo)
library(dlnm)
library(patchwork)

# =============================================================================
# SETTINGS
# =============================================================================
rm(list = ls())

max_oni_lag <- 12L
oni_lag_df <- 3L
minimum_years <- 8L
future_baseline_years <- 10L

#these define the seasonal normal: lower is 80% of climatology and higher is 120%
# lower_multiplier <- 0.80
# upper_multiplier <- 1.20

lower_multiplier <- 0.90
upper_multiplier <- 1.10

projection_start <- as.Date("2026-08-01")
projection_end <- as.Date("2027-04-01")

# =============================================================================
# 1. READ PROCESSED DENGUE DATA
# =============================================================================

dengue_subnational <- read_csv("dengue_subnational.csv", show_col_types = FALSE) %>%
  select(-any_of(c("X", "adm_2_name"))) %>%
  mutate(month_date = as.Date(month_date)) 

dengue_country <- read_csv("dengue_country.csv", show_col_types = FALSE) %>%
  select(-any_of("X")) %>%
  mutate(month_date = as.Date(month_date))%>%
  filter(adm_0_name != "BERMUDA", adm_0_name != "TAIWAN", adm_0_name != "HONG KONG",
         adm_0_name != "VIRGIN ISLANDS (US)", adm_0_name != "SAINT KITTS AND NEVIS")

# =============================================================================
# LONG-TERM COUNTRY DENGUE TRENDS
# =============================================================================

country_annual_cases <- dengue_country %>%
  group_by(adm_0_name, year) %>%
  summarise(cases = sum(cases, na.rm = TRUE), .groups = "drop")

p_country_longterm <- country_annual_cases %>%
  ggplot(aes(year, cases)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1) +
  facet_wrap(~adm_0_name, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
  scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
  labs(
    x = NULL,
    y = "Annual dengue cases",
    title = "Long-term dengue incidence by country"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_country_longterm

country_annual_cases <- country_annual_cases %>%
  group_by(adm_0_name) %>%
  mutate(
    outbreak_threshold = quantile(cases, 0.90, na.rm = TRUE),
    major_outbreak = cases >= outbreak_threshold
  ) %>%
  ungroup()

p_country_outbreak_years <- country_annual_cases %>%
  ggplot(aes(year, cases)) +
  geom_line(linewidth = 0.6) +
  geom_point(aes(shape = major_outbreak), size = 1.7) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
  facet_wrap(~adm_0_name, scales = "free_y", ncol = 4) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
  scale_y_continuous(labels = scales::label_number(big.mark = ",")) +
  labs(
    x = NULL,
    y = "Annual dengue cases",
    title = "Long-term dengue trends and major outbreak years",
    subtitle = "Triangles indicate years in the highest 10% of annual case totals within each country"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_country_outbreak_years

# =============================================================================
# 2. HISTORICAL ENSO
# =============================================================================
make_month_date <- function(year, month) {
  ymd(sprintf("%04d-%02d-01", as.integer(year), as.integer(month)))
}

download_historical_nino34 <- function() {
  url <- "https://psl.noaa.gov/data/correlation/nina34.anom.data"
  raw <- read_lines(url)
  data_lines <- raw[str_detect(raw, "^\\s*\\d{4}(\\s+-?\\d+\\.\\d+){12}\\s*$")]
  
  read_table(paste(data_lines, collapse = "\n"), col_names = c("year", month.abb), show_col_types = FALSE) %>%
    pivot_longer(all_of(month.abb), names_to = "month_name", values_to = "nino34_monthly") %>%
    mutate(month_num = match(month_name, month.abb), nino34_monthly = na_if(nino34_monthly, -99.99)) %>%
    arrange(year, month_num) %>%
    mutate(oni = rollapply(nino34_monthly, width = 3, FUN = mean, align = "center", fill = NA_real_, na.rm = FALSE),
           date = make_month_date(year, month_num)) %>%
    select(date, year, month_num, nino34_monthly, oni) %>%
    filter(!is.na(oni)) %>%
    arrange(date)
}

historical_oni <- download_historical_nino34()

# =============================================================================
# 3. BUILD PRESPECIFIED ONI DISTRIBUTED-LAG BASIS
# =============================================================================
# Linear ONI exposure-response + natural spline across lags 0-12.
# The basis is constructed on the continuous ENSO series, not separately
# within dengue series, so gaps in dengue surveillance do not break lag history.

make_oni_basis <- function(oni_data, max_lag = 12, lag_df = 2) {
  oni_data <- oni_data %>% arrange(date)
  
  expected_dates <- seq(min(oni_data$date), max(oni_data$date), by = "month")
  if (!identical(oni_data$date, expected_dates)) {
    stop("ONI series is not continuous monthly data.")
  }
  
  cb <- dlnm::crossbasis(
    oni_data$oni,
    lag = c(0, max_lag),
    argvar = list(fun = "lin"),#list(fun = "ns", df = 3), 
    arglag = list(fun = "ns", df = lag_df)
  )
  
  basis_df <- as_tibble(unclass(cb), .name_repair = "minimal")
  names(basis_df) <- paste0("oni_cb", seq_len(ncol(basis_df)))
  
  bind_cols(oni_data, basis_df)
}

historical_oni_basis <- make_oni_basis(historical_oni, max_oni_lag, oni_lag_df)
oni_basis_cols <- names(historical_oni_basis)[str_detect(names(historical_oni_basis), "^oni_cb")]

subnational_model_data <- dengue_subnational %>%
  left_join(historical_oni_basis %>% select(date, all_of(oni_basis_cols)), by = c("month_date" = "date")) %>%
  mutate(across(all_of(oni_basis_cols), as.numeric))

country_model_data <- dengue_country %>%
  left_join(historical_oni_basis %>% select(date, all_of(oni_basis_cols)), by = c("month_date" = "date")) %>%
  mutate(across(all_of(oni_basis_cols), as.numeric))

# =============================================================================
# 4. SEASONAL + LONG-TERM DENGUE BASELINE
# =============================================================================
# Removes:
# 1. calendar-month seasonality
# 2. smooth long-term temporal trend
#
# Within LOYO, the baseline is estimated using training years only.
# A low-dimensional natural spline (df = 3) is used to avoid fitting away
# short-term outbreak variability.

fit_dengue_baseline <- function(data, outcome) {
  d <- data %>%
    filter(!is.na(.data[[outcome]]), !is.na(year), !is.na(month_num))
  
  if (nrow(d) < 36 || n_distinct(d$year) < 5) return(NULL)
  
  lm(
    reformulate(
      c("factor(month_num)", "splines::ns(year, df = 3)"),
      response = paste0("log(", outcome, " + 0.5)")
    ),
    data = d
  )
}

add_anomaly <- function(data, baseline_fit, outcome) {
  if (is.null(baseline_fit)) return(NULL)
  
  baseline_log <- as.numeric(predict(baseline_fit, newdata = data))
  
  data %>%
    mutate(
      baseline_log = baseline_log,
      baseline_sd = sigma(baseline_fit),
      log_relative = log(.data[[outcome]] + 0.5) - baseline_log
    )
}

# =============================================================================
# 5. METRIC FUNCTIONS
# =============================================================================

crps_normal <- function(y, mu, sigma) {
  bad <- is.na(y) | is.na(mu) | is.na(sigma) | sigma <= 0
  z <- (y - mu) / sigma
  out <- sigma * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi))
  out[bad] <- NA_real_
  out
}

safe_cor <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 2 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

# =============================================================================
# 6. OUTER LOYO WITH PRESPECIFIED DLM
# =============================================================================
# For each held-out year:
# 1. remove that year completely
# 2. fit training-only season + long-term trend baseline
# 3. express dengue as deviation from that expected baseline
# 4. fit the same 0-12 month ENSO DLM
# 5. predict the held-out year
# 6. compare ENSO model against season + trend baseline

loyo_location <- function(location_data, test_year, outcome) {
  train_raw <- location_data %>% filter(year != test_year)
  test_raw <- location_data %>% filter(year == test_year)
  
  if (n_distinct(train_raw$year) < minimum_years || nrow(test_raw) == 0) return(NULL)
  
  baseline_fit <- fit_dengue_baseline(train_raw, outcome)
  if (is.null(baseline_fit)) return(NULL)
  
  train <- add_anomaly(train_raw, baseline_fit, outcome)
  test <- add_anomaly(test_raw, baseline_fit, outcome)
  
  train_fit <- train %>%
    filter(!is.na(log_relative), if_all(all_of(oni_basis_cols), ~ !is.na(.x)))
  
  if (nrow(train_fit) < 36) return(NULL)
  
  fit <- lm(reformulate(oni_basis_cols, response = "log_relative"), data = train_fit)
  
  test <- test %>%
    mutate(pred_mean = NA_real_, pred_sd = NA_real_)
  
  valid <- which(
    !is.na(test$log_relative) &
      complete.cases(test[, oni_basis_cols, drop = FALSE])
  )
  
  if (length(valid) > 0) {
    newdata <- test[valid, , drop = FALSE]
    X <- model.matrix(delete.response(terms(fit)), newdata)
    mu <- as.numeric(X %*% coef(fit))
    var_mean <- diag(X %*% vcov(fit) %*% t(X))
    
    test$pred_mean[valid] <- mu
    test$pred_sd[valid] <- sqrt(var_mean + sigma(fit)^2)
  }
  
  test %>%
    mutate(
      pred_enso = pred_mean,
      pred_multiplier = exp(pred_mean),
      
      # Baseline model predicts expected dengue for that month/year
      climatology_mean = 0,
      climatology_sd = baseline_sd,
      
      crps_enso = crps_normal(log_relative, pred_mean, pred_sd),
      crps_climatology = crps_normal(log_relative, 0, baseline_sd)
    ) %>%
    select(-all_of(oni_basis_cols))
}

# =============================================================================
# 7. RUN LOYO
# =============================================================================

run_loyo <- function(model_data, outcome) {
  model_data %>%
    group_split(location_id) %>%
    map_dfr(function(d) {
      observed_years <- sort(unique(d$year))
      if (length(observed_years) < minimum_years + 1) return(NULL)
      map_dfr(observed_years, ~ loyo_location(d, .x, outcome))
    })
}

subnational_hindcasts <- run_loyo(subnational_model_data, "dengue_total")
country_hindcasts <- run_loyo(country_model_data, "cases")

# =============================================================================
# 8. SKILL SUMMARIES
# =============================================================================

summarize_skill <- function(hindcasts, grouping_vars) {
  hindcasts %>%
    group_by(across(all_of(grouping_vars))) %>%
    summarise(
      n_forecasts = sum(complete.cases(log_relative, pred_enso)),
      n_test_years = n_distinct(year[complete.cases(log_relative, pred_enso)]),
      
      rmse_enso = sqrt(mean((log_relative - pred_enso)^2, na.rm = TRUE)),
      rmse_climatology = sqrt(mean(log_relative^2, na.rm = TRUE)),
      
      mae_enso = mean(abs(log_relative - pred_enso), na.rm = TRUE),
      mae_climatology = mean(abs(log_relative), na.rm = TRUE),
      
      mean_crps_enso = mean(crps_enso, na.rm = TRUE),
      mean_crps_climatology = mean(crps_climatology, na.rm = TRUE),
      
      correlation_enso = safe_cor(log_relative, pred_enso),
      .groups = "drop"
    ) %>%
    mutate(
      rmse_skill = 1 - rmse_enso / rmse_climatology,
      mae_skill = 1 - mae_enso / mae_climatology,
      crps_skill = 1 - mean_crps_enso / mean_crps_climatology
    )
}

subnational_grouping <- c("adm_0_name", "location_id", "location_name", "S_res")

subnational_results <- summarize_skill(subnational_hindcasts, subnational_grouping)
country_results <- summarize_skill(country_hindcasts, "adm_0_name")

# =============================================================================
# 9. COUNTRY SUMMARY OF SUBNATIONAL SKILL
# =============================================================================

country_crps_summary <- subnational_results %>%
  filter(is.finite(crps_skill)) %>%
  group_by(adm_0_name) %>%
  summarise(
    n_locations = n(),
    median_crps_skill = median(crps_skill, na.rm = TRUE),
    mean_crps_skill = mean(crps_skill, na.rm = TRUE),
    prop_positive = mean(crps_skill > 0, na.rm = TRUE),
    prop_gt05 = mean(crps_skill > 0.05, na.rm = TRUE),
    prop_gt10 = mean(crps_skill > 0.10, na.rm = TRUE),
    .groups = "drop"
  )

subnational_results %>%
  summarise(
    n_locations = n(),
    median_crps_skill = median(crps_skill, na.rm = TRUE),
    prop_positive = mean(crps_skill > 0, na.rm = TRUE),
    prop_gt10 = mean(crps_skill > 0.10, na.rm = TRUE)
  )

# =============================================================================
# 10. REFIT FINAL COUNTRY DLMs USING ALL HISTORICAL DATA
# =============================================================================
# Store both:
# 1. baseline_model = season + long-term trend
# 2. model          = ENSO DLM fit to residual anomaly

final_country_models <- country_model_data %>%
  group_by(adm_0_name) %>%
  group_modify(~ {
    baseline_fit <- fit_dengue_baseline(.x, "cases")
    
    if (is.null(baseline_fit)) {
      return(tibble(
        baseline_model = list(NULL),
        model = list(NULL)
      ))
    }
    
    d <- add_anomaly(.x, baseline_fit, "cases") %>%
      filter(!is.na(log_relative), if_all(all_of(oni_basis_cols), ~ !is.na(.x)))
    
    if (nrow(d) < 36) {
      return(tibble(
        baseline_model = list(baseline_fit),
        model = list(NULL)
      ))
    }
    
    enso_fit <- lm(reformulate(oni_basis_cols, response = "log_relative"), data = d)
    
    tibble(
      baseline_model = list(baseline_fit),
      model = list(enso_fit)
    )
  }) %>%
  ungroup()

# =============================================================================
# 11. FUTURE ENSO PATH: MIN / AVERAGE / MAX PLUME SCENARIOS
# =============================================================================

parse_month_number <- function(x) {
  x_chr <- str_to_lower(str_trim(as.character(x)))
  numeric_month <- suppressWarnings(as.integer(x_chr))
  named_month <- match(str_sub(x_chr, 1, 3), str_to_lower(month.abb))
  ifelse(is.na(numeric_month), named_month, numeric_month)
}

oni_future <- read_csv("data/ONI_Predictions.csv", show_col_types = FALSE) %>%
  transmute(
    year = as.integer(Year),
    month_num = parse_month_number(Month),
    date = make_month_date(year, month_num),
    oni = as.numeric(oni),
    type = str_to_title(type)
  ) %>%
  filter(!is.na(date), !is.na(oni), type %in% c("Min", "Average", "Max")) %>%
  arrange(type, date)

historical_scenarios <- crossing(
  historical_oni %>% select(date, oni_observed = oni),
  type = c("Min", "Average", "Max")
)

oni_projection_path <- historical_scenarios %>%
  full_join(
    oni_future %>% transmute(date, type, oni_projected = oni),
    by = c("date", "type")
  ) %>%
  mutate(oni = coalesce(oni_observed, oni_projected)) %>%
  select(type, date, oni) %>%
  filter(date >= min(historical_oni$date), date <= projection_end) %>%
  arrange(type, date)


oni_projection_check <- crossing(
  type = c("Min", "Average", "Max"),
  date = seq(min(historical_oni$date), projection_end, by = "month")
) %>%
  left_join(oni_projection_path, by = c("type", "date"))

if (any(is.na(oni_projection_check$oni))) {
  missing_dates <- oni_projection_check %>%
    filter(is.na(oni)) %>%
    transmute(missing = paste(type, format(date, "%Y-%m"))) %>%
    pull(missing)
  
  stop(
    paste(
      "Missing ENSO values:",
      paste(missing_dates, collapse = ", ")
    )
  )
}

oni_projection_basis <- oni_projection_check %>%
  group_split(type) %>%
  map_dfr(function(d) {
    scenario <- first(d$type)
    
    basis <- make_oni_basis(
      d %>% select(date, oni),
      max_lag = max_oni_lag,
      lag_df = oni_lag_df
    )
    
    basis %>%
      mutate(type = scenario)
  }) %>%
  arrange(type, date)

# =============================================================================
# 12. RECENT SEASONAL BASELINES FOR FUTURE ABSOLUTE CASE PROJECTIONS
# =============================================================================
# Historical season + trend models are still used for detrending.
# Future absolute cases instead use the geometric mean for each calendar month
# over the most recent N observed years.

make_recent_seasonal_baseline <- function(data, outcome, n_years = 10) {
  recent_years <- sort(unique(data$year[!is.na(data[[outcome]])]), decreasing = TRUE) %>%
    head(n_years)
  
  data %>%
    filter(year %in% recent_years) %>%
    group_by(month_num) %>%
    summarise(
      baseline_log = mean(log(.data[[outcome]] + 0.5), na.rm = TRUE),
      baseline_cases = pmax(exp(baseline_log) - 0.5, 0),
      n_baseline_years = n_distinct(year),
      .groups = "drop"
    )
}

#this one is a trimmed mean on the log scale to try to reduce the effect of the 2024
#outbreak on the baseline calculation.
# make_recent_seasonal_baseline <- function(data, outcome, n_years = 10) {
#   recent_years <- sort(unique(data$year[!is.na(data[[outcome]])]), decreasing = TRUE) %>%
#     head(n_years)
#   
#   data %>%
#     filter(year %in% recent_years) %>%
#     group_by(month_num) %>%
#     summarise(
#       baseline_log = mean(
#         log(.data[[outcome]] + 0.5),
#         trim = 0.10,
#         na.rm = TRUE
#       ),
#       baseline_cases = pmax(exp(baseline_log) - 0.5, 0),
#       n_baseline_years = n_distinct(year),
#       .groups = "drop"
#     )
# }

country_recent_baseline <- dengue_country %>%
  group_by(adm_0_name) %>%
  group_modify(~ make_recent_seasonal_baseline(.x, "cases", future_baseline_years)) %>%
  ungroup()

subnational_recent_baseline <- dengue_subnational %>%
  filter(S_res == "Admin1") %>%
  group_by(adm_0_name, location_id, location_name, S_res) %>%
  group_modify(~ make_recent_seasonal_baseline(.x, "dengue_total", future_baseline_years)) %>%
  ungroup()

# =============================================================================
# 13. DLM FUTURE PROJECTION FUNCTION
# =============================================================================
# baseline_log / baseline_cases:
#   recent calendar-month seasonal expectation
#
# pred_mean / predicted_multiplier:
#   ENSO-informed multiplier estimated from historically detrended dengue
#
# projected_cases:
#   recent seasonal baseline x ENSO-informed multiplier

get_projection <- function(fit, target_month, enso_basis_data, baseline_data) {
  
  empty <- tibble(
    baseline_log = NA_real_, baseline_cases = NA_real_,
    pred_mean = NA_real_, pred_sd = NA_real_, predicted_multiplier = NA_real_, projected_cases = NA_real_,
    neutral_mean = NA_real_, neutral_cases = NA_real_,
    enso_effect = NA_real_, enso_multiplier = NA_real_, enso_effect_sd = NA_real_,
    prob_below_normal = NA_real_, prob_near_normal = NA_real_, prob_above_normal = NA_real_,
    prob_enso_decrease = NA_real_, prob_enso_neutral = NA_real_, prob_enso_increase = NA_real_
  )
  
  if (is.null(fit)) return(empty)
  
  actual <- enso_basis_data %>% filter(date == target_month)
  baseline <- baseline_data %>% filter(month_num == month(target_month))
  
  if (nrow(actual) == 0 || nrow(baseline) == 0 ||
      !complete.cases(actual[, oni_basis_cols, drop = FALSE])) return(empty)
  
  baseline_log <- baseline$baseline_log[1]
  baseline_cases <- baseline$baseline_cases[1]
  
  # ENSO-informed prediction
  X_actual <- model.matrix(delete.response(terms(fit)), actual)
  pred_mean <- as.numeric(X_actual %*% coef(fit))
  var_mean <- as.numeric(X_actual %*% vcov(fit) %*% t(X_actual))
  pred_sd <- sqrt(var_mean + sigma(fit)^2)
  
  projected_cases <- pmax(exp(baseline_log + pred_mean) - 0.5, 0)
  
  # Neutral ENSO counterfactual
  neutral <- actual
  neutral[oni_basis_cols] <- 0
  X_neutral <- model.matrix(delete.response(terms(fit)), neutral)
  
  neutral_mean <- as.numeric(X_neutral %*% coef(fit))
  neutral_cases <- pmax(exp(baseline_log + neutral_mean) - 0.5, 0)
  
  # ENSO-attributable contrast
  X_diff <- X_actual - X_neutral
  enso_effect <- as.numeric(X_diff %*% coef(fit))
  enso_effect_sd <- sqrt(as.numeric(X_diff %*% vcov(fit) %*% t(X_diff)))
  
  lower_cut <- log(lower_multiplier)
  upper_cut <- log(upper_multiplier)
  
  prob_below_normal <- pnorm(lower_cut, pred_mean, pred_sd)
  prob_above_normal <- 1 - pnorm(upper_cut, pred_mean, pred_sd)
  prob_near_normal <- 1 - prob_below_normal - prob_above_normal
  
  prob_enso_decrease <- pnorm(lower_cut, enso_effect, enso_effect_sd)
  prob_enso_increase <- 1 - pnorm(upper_cut, enso_effect, enso_effect_sd)
  prob_enso_neutral <- 1 - prob_enso_decrease - prob_enso_increase
  
  tibble(
    baseline_log = baseline_log,
    baseline_cases = baseline_cases,
    pred_mean = pred_mean,
    pred_sd = pred_sd,
    predicted_multiplier = exp(pred_mean),
    projected_cases = projected_cases,
    neutral_mean = neutral_mean,
    neutral_cases = neutral_cases,
    enso_effect = enso_effect,
    enso_multiplier = exp(enso_effect),
    enso_effect_sd = enso_effect_sd,
    prob_below_normal = prob_below_normal,
    prob_near_normal = prob_near_normal,
    prob_above_normal = prob_above_normal,
    prob_enso_decrease = prob_enso_decrease,
    prob_enso_neutral = prob_enso_neutral,
    prob_enso_increase = prob_enso_increase
  )
}

# =============================================================================
# 14. PROJECT EACH COUNTRY UNDER MIN / AVERAGE / MAX ENSO
# =============================================================================
get_country_projection <- function(fit, baseline_fit, target_month, enso_basis_data) {
  
  empty <- tibble(
    baseline_log = NA_real_,
    baseline_cases = NA_real_,
    pred_mean = NA_real_,
    pred_sd = NA_real_,
    predicted_multiplier = NA_real_,
    projected_cases = NA_real_,
    neutral_mean = NA_real_,
    neutral_cases = NA_real_,
    enso_effect = NA_real_,
    enso_multiplier = NA_real_,
    enso_effect_sd = NA_real_,
    prob_below_normal = NA_real_,
    prob_near_normal = NA_real_,
    prob_above_normal = NA_real_,
    prob_enso_decrease = NA_real_,
    prob_enso_neutral = NA_real_,
    prob_enso_increase = NA_real_
  )
  
  if (is.null(fit) || is.null(baseline_fit)) return(empty)
  
  actual <- enso_basis_data %>% filter(date == target_month)
  
  if (nrow(actual) == 0 || !complete.cases(actual[, oni_basis_cols, drop = FALSE])) return(empty)
  
  baseline_newdata <- tibble(
    year = year(target_month),
    month_num = month(target_month)
  )
  
  baseline_log <- as.numeric(
    predict(baseline_fit, newdata = baseline_newdata)
  )
  
  baseline_cases <- pmax(exp(baseline_log) - 0.5, 0)
  
  X_actual <- model.matrix(
    delete.response(terms(fit)),
    actual
  )
  
  pred_mean <- as.numeric(X_actual %*% coef(fit))
  var_mean <- as.numeric(X_actual %*% vcov(fit) %*% t(X_actual))
  pred_sd <- sqrt(var_mean + sigma(fit)^2)
  
  projected_cases <- pmax(
    exp(baseline_log + pred_mean) - 0.5,
    0
  )
  
  neutral <- actual
  neutral[oni_basis_cols] <- 0
  
  X_neutral <- model.matrix(
    delete.response(terms(fit)),
    neutral
  )
  
  neutral_mean <- as.numeric(X_neutral %*% coef(fit))
  
  neutral_cases <- pmax(
    exp(baseline_log + neutral_mean) - 0.5,
    0
  )
  
  X_diff <- X_actual - X_neutral
  
  enso_effect <- as.numeric(X_diff %*% coef(fit))
  
  enso_effect_sd <- sqrt(
    as.numeric(X_diff %*% vcov(fit) %*% t(X_diff))
  )
  
  lower_cut <- log(lower_multiplier)
  upper_cut <- log(upper_multiplier)
  
  prob_below_normal <- pnorm(lower_cut, pred_mean, pred_sd)
  prob_above_normal <- 1 - pnorm(upper_cut, pred_mean, pred_sd)
  prob_near_normal <- 1 - prob_below_normal - prob_above_normal
  
  prob_enso_decrease <- pnorm(lower_cut, enso_effect, enso_effect_sd)
  prob_enso_increase <- 1 - pnorm(upper_cut, enso_effect, enso_effect_sd)
  prob_enso_neutral <- 1 - prob_enso_decrease - prob_enso_increase
  
  tibble(
    baseline_log = baseline_log,
    baseline_cases = baseline_cases,
    pred_mean = pred_mean,
    pred_sd = pred_sd,
    predicted_multiplier = exp(pred_mean),
    projected_cases = projected_cases,
    neutral_mean = neutral_mean,
    neutral_cases = neutral_cases,
    enso_effect = enso_effect,
    enso_multiplier = exp(enso_effect),
    enso_effect_sd = enso_effect_sd,
    prob_below_normal = prob_below_normal,
    prob_near_normal = prob_near_normal,
    prob_above_normal = prob_above_normal,
    prob_enso_decrease = prob_enso_decrease,
    prob_enso_neutral = prob_enso_neutral,
    prob_enso_increase = prob_enso_increase
  )
}
projection_dates <- seq(projection_start, projection_end, by = "month")

country_projection_scenarios <- crossing(
  adm_0_name = country_results$adm_0_name,
  date = projection_dates,
  type = c("Min", "Average", "Max")
) %>%
  left_join(final_country_models %>% select(adm_0_name, model), by = "adm_0_name") %>%
  mutate(
    projection = pmap(
      list(adm_0_name, model, date, type),
      ~ get_projection(
        fit = ..2,
        target_month = ..3,
        enso_basis_data = oni_projection_basis %>% filter(type == ..4),
        baseline_data = country_recent_baseline %>% filter(adm_0_name == ..1)
      )
    )
  ) %>%
  unnest(projection) %>%
  mutate(
    seasonal_category = case_when(
      is.na(prob_below_normal) ~ NA_character_,
      prob_below_normal >= prob_near_normal & prob_below_normal >= prob_above_normal ~ "Below normal",
      prob_near_normal >= prob_below_normal & prob_near_normal >= prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence = pmax(prob_below_normal, prob_near_normal, prob_above_normal, na.rm = TRUE),
    enso_category = case_when(
      is.na(prob_enso_decrease) ~ NA_character_,
      prob_enso_decrease >= prob_enso_neutral & prob_enso_decrease >= prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral >= prob_enso_decrease & prob_enso_neutral >= prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence = pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase, na.rm = TRUE),
    month_label = factor(format(date, "%b %Y"), levels = format(projection_dates, "%b %Y"))
  )

country_projection <- country_projection_scenarios %>%
  filter(type == "Average")

# =============================================================================
# 15. ENSO PLUME SENSITIVITY RANGE
# =============================================================================

country_projection_range <- country_projection_scenarios %>%
  group_by(adm_0_name, date) %>%
  summarise(
    baseline_cases = first(baseline_cases),
    
    projected_cases_average = projected_cases[type == "Average"][1],
    projected_cases_min_enso = min(projected_cases, na.rm = TRUE),
    projected_cases_max_enso = max(projected_cases, na.rm = TRUE),
    
    predicted_multiplier_average = predicted_multiplier[type == "Average"][1],
    predicted_multiplier_min_enso = min(predicted_multiplier, na.rm = TRUE),
    predicted_multiplier_max_enso = max(predicted_multiplier, na.rm = TRUE),
    
    enso_multiplier_average = enso_multiplier[type == "Average"][1],
    enso_multiplier_min_enso = min(enso_multiplier, na.rm = TRUE),
    enso_multiplier_max_enso = max(enso_multiplier, na.rm = TRUE),
    .groups = "drop"
  )


# =============================================================================
# 15A. COUNTRY DENGUE CASE PROJECTIONS ACROSS ENSO PLUME
# =============================================================================

country_case_projection <- country_projection_scenarios %>%
  group_by(adm_0_name, date) %>%
  summarise(
    baseline_cases = first(baseline_cases),
    projected_cases_average = projected_cases[type == "Average"][1],
    projected_cases_low = min(projected_cases, na.rm = TRUE),
    projected_cases_high = max(projected_cases, na.rm = TRUE),
    .groups = "drop"
  )

country_case_lines <- bind_rows(
  country_case_projection %>%
    transmute(adm_0_name, date, series = "Average ENSO projection", cases = projected_cases_average),
  country_case_projection %>%
    transmute(adm_0_name, date, series = paste0("Recent ", future_baseline_years, "-year seasonal baseline"), cases = baseline_cases)
)

baseline_label <- paste0("Recent ", future_baseline_years, "-year seasonal baseline")

p_country_case_projection <- ggplot() +
  geom_errorbar(
    data = country_case_projection,
    aes(x = date, ymin = projected_cases_low, ymax = projected_cases_high, linetype = "ENSO plume range"),
    width = 8, linewidth = 0.5, show.legend = TRUE
  ) +
  geom_point(
    data = country_case_projection,
    aes(x = date, y = projected_cases_average),
    size = 1.8, show.legend = FALSE
  ) +
  geom_line(
    data = country_case_lines,
    aes(x = date, y = cases, linetype = series, group = series),
    linewidth = 0.8
  ) +
  scale_linetype_manual(
    values = setNames(
      c("solid", "dashed", "solid"),
      c("Average ENSO projection", baseline_label, "ENSO plume range")
    ),
    breaks = c("Average ENSO projection", baseline_label, "ENSO plume range"),
    name = NULL
  ) +
  facet_wrap(~adm_0_name, scales = "free_y", ncol = 4) +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y") +
  labs(x = NULL, y = "Projected dengue cases", title = "ENSO-Informed Dengue Projections") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 8),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )

p_country_case_projection

enso_effect <-country_projection %>%
  select(adm_0_name, date, baseline_cases, predicted_multiplier, projected_cases) %>%
  arrange(adm_0_name, date)

# =============================================================================
# 15. OUTLOOK HEATMAPS — COUNTRIES WITH POSITIVE ENSO SKILL ONLY
# =============================================================================
country_results %>%
  summarise(
    n_total = n(),
    n_positive_skill = sum(crps_skill > 0, na.rm = TRUE),
    prop_positive_skill = mean(crps_skill > 0, na.rm = TRUE)
  )
country_projection <- country_projection_scenarios %>%
  filter(type == "Average") %>%
  left_join(
    country_results %>% select(adm_0_name, crps_skill),
    by = "adm_0_name"
  ) %>%
  filter(is.finite(crps_skill), crps_skill > 0) %>%
  mutate(
    seasonal_category = case_when(
      is.na(prob_below_normal) ~ NA_character_,
      prob_below_normal >= prob_near_normal & prob_below_normal >= prob_above_normal ~ "Below normal",
      prob_near_normal >= prob_below_normal & prob_near_normal >= prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence = pmax(prob_below_normal, prob_near_normal, prob_above_normal, na.rm = TRUE),
    enso_category = case_when(
      is.na(prob_enso_decrease) ~ NA_character_,
      prob_enso_decrease >= prob_enso_neutral & prob_enso_decrease >= prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral >= prob_enso_decrease & prob_enso_neutral >= prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence = pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase, na.rm = TRUE),
    month_label = factor(format(date, "%b %Y"), levels = format(projection_dates, "%b %Y"))
  )

# A) ENSO-informed outlook relative to season + long-term trend
p_seasonal_outlook <- country_projection %>%
  mutate(
    prob_label = scales::percent(seasonal_confidence, accuracy = 1),
    signed_confidence = case_when(
      seasonal_category == "Below normal" ~ -seasonal_confidence,
      seasonal_category == "Above normal" ~ seasonal_confidence,
      seasonal_category == "Near normal" ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  ggplot(aes(month_label, fct_rev(factor(adm_0_name)), fill = signed_confidence)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = prob_label, color = seasonal_category == "Near normal"), size = 2.8) +
  scale_fill_gradient2(
    low = "#08519c",
    mid = "grey85",
    high = "#b2182b",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.6, 0, 0.6, 1),
    labels = c("Below\n100%", "Below\n60%", "Near\nnormal", "Above\n60%", "Above\n100%"),
    name = "Most likely category and confidence",
    na.value = "white",
    guide = guide_colorbar(
      barwidth = grid::unit(12, "cm"),
      barheight = grid::unit(0.5, "cm"),
      title.position = "top",
      label.position = "bottom"
    )
  ) +
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  labs(
    x = NULL,
    y = NULL,
    title = "A) ENSO-informed dengue outlook"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

# B) ENSO-attributable shift relative to neutral ENSO
p_enso_effect <- country_projection %>%
  mutate(
    prob_label = scales::percent(enso_confidence, accuracy = 1),
    signed_enso_confidence = case_when(
      enso_category == "ENSO decrease" ~ -enso_confidence,
      enso_category == "ENSO increase" ~ enso_confidence,
      enso_category == "Near-neutral ENSO effect" ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  ggplot(aes(month_label, fct_rev(factor(adm_0_name)), fill = signed_enso_confidence)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = prob_label, color = enso_category == "Near-neutral ENSO effect"), size = 2.8) +
  scale_fill_gradient2(
    low = "#08519c",
    mid = "grey85",
    high = "#b2182b",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.6, 0, 0.6, 1),
    labels = c("Decrease\n100%", "Decrease\n60%", "Near\nneutral", "Increase\n60%", "Increase\n100%"),
    name = "ENSO-attributable shift and confidence",
    na.value = "white",
    guide = guide_colorbar(
      barwidth = grid::unit(12, "cm"),
      barheight = grid::unit(0.5, "cm"),
      title.position = "top",
      label.position = "bottom"
    )
  ) +
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  labs(
    x = NULL,
    y = NULL,
    title = "B) ENSO-attributable dengue shift (countries with positive LOYO CRPS skill)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

p_outlook_combined <- p_seasonal_outlook | p_enso_effect
p_outlook_combined
# =============================================================================
# 16. LOYO CRPS SKILL FIGURE
# =============================================================================

skill_plot_data <- subnational_results %>%
  filter(is.finite(crps_skill), !is.na(adm_0_name))

country_order <- country_crps_summary %>%
  arrange(median_crps_skill) %>%
  pull(adm_0_name)

skill_plot_data <- skill_plot_data %>%
  mutate(adm_0_name = factor(adm_0_name, levels = country_order))

country_crps_plot <- country_crps_summary %>%
  mutate(adm_0_name = factor(adm_0_name, levels = country_order))

# A) Distribution of subnational CRPS skill + country median
p_crps_skill <- ggplot() +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
  geom_vline(xintercept = 0.10, linetype = 3, linewidth = 0.5) +
  geom_point(
    data = skill_plot_data,
    aes(crps_skill, adm_0_name),
    alpha = 0.30, size = 1.7,
    position = position_jitter(height = 0.12, width = 0)
  ) +
  geom_point(
    data = country_crps_plot,
    aes(median_crps_skill, adm_0_name),
    shape = 18, size = 4
  ) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(xlim = c(-0.30, 0.30)) +
  labs(
    x = "CRPS skill relative to seasonal climatology",
    y = NULL,
    title = "A)"  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# B) Geographic prevalence of positive ENSO skill
p_crps_prevalence <- country_crps_summary %>%
  filter(n_locations >= 5) %>%
  arrange(prop_positive) %>%
  mutate(adm_0_name = factor(adm_0_name, levels = adm_0_name)) %>%
  ggplot(aes(prop_positive, adm_0_name)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = scales::percent(prop_positive, accuracy = 1)),
    hjust = -0.15, size = 3
  ) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1.08)) +
  labs(
    x = "Subnational locations with CRPS skill > 0",
    y = NULL,
    title = "B)"  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

p_crps_combined <- p_crps_skill | p_crps_prevalence
p_crps_combined


# =============================================================================
# 17. NATIONAL VS SUBNATIONAL ENSO SKILL
# =============================================================================

national_vs_subnational <- country_results %>%
  select(adm_0_name, national_crps_skill = crps_skill) %>%
  left_join(
    country_crps_summary %>% select(adm_0_name, n_locations, median_crps_skill, prop_positive),
    by = "adm_0_name"
  ) %>%
  filter(n_locations >= 5)

p_scale_skill <- ggplot(national_vs_subnational, aes(national_crps_skill, prop_positive)) +
  geom_hline(yintercept = 0.5, linetype = 3, linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
  geom_point(size = 2.5) +
  geom_text(aes(label = adm_0_name), nudge_y = 0.025, size = 3, check_overlap = TRUE) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(
    x = "National CRPS skill",
    y = "Subnational locations with positive CRPS skill",
    title = "ENSO predictability differs across spatial scales"
  ) +
  theme_minimal(base_size = 12)

p_scale_skill

# =============================================================================
# COUNTRY-SPECIFIC ENSO EXPOSURE-RESPONSE FUNCTIONS
# =============================================================================

# Recreate the SAME crossbasis specification used to fit the current models
cb_template <- dlnm::crossbasis(
  historical_oni$oni,
  lag = c(0, max_oni_lag),
  argvar = list(fun = "lin"),   # use CURRENT nonlinear specification
  arglag = list(fun = "ns", df = oni_lag_df)
)

# Important: basis dimensions must match the models
ncol(cb_template)
length(oni_basis_cols)
enso_grid <- seq(
  min(historical_oni$oni, na.rm = TRUE),
  max(historical_oni$oni, na.rm = TRUE),
  by = 0.05
)

get_exposure_response <- function(fit, country, cb, at = enso_grid, cen = 0) {
  if (is.null(fit)) return(NULL)
  
  b <- coef(fit)[oni_basis_cols]
  V <- vcov(fit)[oni_basis_cols, oni_basis_cols, drop = FALSE]
  
  if (any(is.na(b)) || length(b) != ncol(cb)) return(NULL)
  
  cp <- dlnm::crosspred(
    cb,
    coef = b,
    vcov = V,
    model.link = "identity",
    at = at,
    cen = cen,
    cumul = TRUE
  )
  
  tibble(
    adm_0_name = country,
    oni = at,
    log_effect = as.numeric(cp$allfit),
    log_low = as.numeric(cp$alllow),
    log_high = as.numeric(cp$allhigh),
    multiplier = exp(log_effect),
    lower = exp(log_low),
    upper = exp(log_high)
  )
}

country_exposure_response <- purrr::map2_dfr(
  final_country_models$model,
  final_country_models$adm_0_name,
  ~get_exposure_response(.x, .y, cb_template)
)

enso_lo <- quantile(historical_oni$oni, 0.05, na.rm = TRUE)
enso_hi <- quantile(historical_oni$oni, 0.95, na.rm = TRUE)

country_exposure_plot <- country_exposure_response %>%
  filter(oni >= enso_lo, oni <= enso_hi)

ggplot(country_exposure_plot, aes(oni, multiplier)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, linewidth = 0) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~adm_0_name, scales = "free_y", ncol = 5) +
  labs(
    x = "Niño3.4 anomaly (°C)",
    y = "Cumulative dengue multiplier",
    title = "Country-specific ENSO exposure-response functions",
    subtitle = "Cumulative effect across lags 0–12 months; central 90% of historical ENSO conditions"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8)
  )

enso_value <- 1  # +1 C Niño3.4 anomaly relative to neutral ENSO

get_lag_response <- function(fit, country, cb, at = 1, cen = 0) {
  if (is.null(fit)) return(NULL)
  
  b <- coef(fit)[oni_basis_cols]
  V <- vcov(fit)[oni_basis_cols, oni_basis_cols, drop = FALSE]
  
  if (any(is.na(b)) || length(b) != ncol(cb)) return(NULL)
  
  cp <- dlnm::crosspred(
    cb,
    coef = b,
    vcov = V,
    model.link = "identity",
    at = at,
    cen = cen
  )
  
  tibble(
    adm_0_name = country,
    lag = as.numeric(stringr::str_remove(colnames(cp$matfit), "^lag")),
    log_effect = as.numeric(cp$matfit[1, ]),
    log_low = as.numeric(cp$matlow[1, ]),
    log_high = as.numeric(cp$mathigh[1, ]),
    multiplier = exp(log_effect),
    lower = exp(log_low),
    upper = exp(log_high)
  )
}

country_lag_response <- purrr::map2_dfr(
  final_country_models$model,
  final_country_models$adm_0_name,
  ~get_lag_response(.x, .y, cb_template, at = enso_value, cen = 0)
)

country_lag_response %>%
  select(adm_0_name, lag, multiplier) %>%
  head(20)

p_country_lags <- ggplot(
  country_lag_response,
  aes(x = lag, y = multiplier)
) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.2,
    linewidth = 0
  ) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~adm_0_name, scales = "free_y", ncol = 5) +
  scale_x_continuous(breaks = seq(0, max_oni_lag, 3)) +
  labs(
    x = "Lag (months)",
    y = "Dengue incidence multiplier",
    title = "Lagged dengue response to a +1°C Niño3.4 anomaly",
    subtitle = "Relative to neutral ENSO (Niño3.4 = 0°C)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    plot.title = element_text(face = "bold")
  )

p_country_lags

country_peak_lag <- country_lag_response %>%
  group_by(adm_0_name) %>%
  slice_max(multiplier, n = 1, with_ties = FALSE) %>%
  transmute(
    adm_0_name,
    peak_lag = lag,
    peak_multiplier = multiplier
  )

country_peak_lag
country_peak_lag <- country_lag_response %>%
  group_by(adm_0_name) %>%
  slice_max(multiplier, n = 1, with_ties = FALSE) %>%
  transmute(
    adm_0_name,
    peak_lag = lag,
    peak_multiplier = multiplier
  )

country_peak_lag

country_peak_lag %>%
  summarise(
    median_peak_lag = median(peak_lag),
    q25 = quantile(peak_lag, 0.25),
    q75 = quantile(peak_lag, 0.75)
  )
# =============================================================================
# SUBNATIONAL ADMIN1 OUTLOOK MAPS
# =============================================================================

# -----------------------------------------------------------------------------
# REFIT FINAL SUBNATIONAL MODELS USING ALL HISTORICAL DATA
# -----------------------------------------------------------------------------

final_subnational_models <- subnational_model_data %>%
  filter(S_res == "Admin1") %>%
  group_by(adm_0_name, location_id, location_name, S_res) %>%
  group_modify(~ {
    baseline_fit <- fit_dengue_baseline(.x, "dengue_total")
    
    if (is.null(baseline_fit)) {
      return(tibble(baseline_model = list(NULL), model = list(NULL)))
    }
    
    d <- add_anomaly(.x, baseline_fit, "dengue_total") %>%
      filter(!is.na(log_relative), if_all(all_of(oni_basis_cols), ~ !is.na(.x)))
    
    if (nrow(d) < 36) {
      return(tibble(baseline_model = list(baseline_fit), model = list(NULL)))
    }
    
    enso_fit <- lm(reformulate(oni_basis_cols, response = "log_relative"), data = d)
    
    tibble(
      baseline_model = list(baseline_fit),
      model = list(enso_fit)
    )
  }) %>%
  ungroup()

# -----------------------------------------------------------------------------
# SUBNATIONAL FUTURE PROJECTIONS
# -----------------------------------------------------------------------------

subnational_projection_scenarios <- crossing(
  final_subnational_models %>%
    select(adm_0_name, location_id, location_name, S_res),
  date = projection_dates,
  type = c("Min", "Average", "Max")
) %>%
  left_join(
    final_subnational_models %>% select(adm_0_name, location_id, location_name, S_res, model),
    by = c("adm_0_name", "location_id", "location_name", "S_res")
  ) %>%
  mutate(
    projection = pmap(
      list(adm_0_name, location_id, model, date, type),
      ~ get_projection(
        fit = ..3,
        target_month = ..4,
        enso_basis_data = oni_projection_basis %>% filter(type == ..5),
        baseline_data = subnational_recent_baseline %>%
          filter(adm_0_name == ..1, location_id == ..2)
      )
    )
  ) %>%
  unnest(projection) %>%
  mutate(
    seasonal_category = case_when(
      is.na(prob_below_normal) ~ NA_character_,
      prob_below_normal >= prob_near_normal & prob_below_normal >= prob_above_normal ~ "Below normal",
      prob_near_normal >= prob_below_normal & prob_near_normal >= prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence = pmax(prob_below_normal, prob_near_normal, prob_above_normal, na.rm = TRUE),
    enso_category = case_when(
      is.na(prob_enso_decrease) ~ NA_character_,
      prob_enso_decrease >= prob_enso_neutral & prob_enso_decrease >= prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral >= prob_enso_decrease & prob_enso_neutral >= prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence = pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase, na.rm = TRUE),
    month_label = factor(format(date, "%b %Y"), levels = format(projection_dates, "%b %Y"))
  )
# -----------------------------------------------------------------------------
# CENTRAL OUTLOOK = AVERAGE ENSO PLUME
# -----------------------------------------------------------------------------
clean_join_name <- function(x) {
  x %>%
    as.character() %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    str_to_upper() %>%
    str_replace_all("[^A-Z0-9]", " ") %>%
    str_squish()
}
australia_crosswalk <- tribble(
  ~location_name, ~adm_1_name,
  "ACT", "Australian Capital Territory",
  "NSW", "New South Wales",
  "NT",  "Northern Territory",
  "QLD", "Queensland",
  "SA",  "South Australia",
  "TAS", "Tasmania",
  "VIC", "Victoria",
  "WA",  "Western Australia"
)

subnational_projection <- subnational_projection_scenarios %>%
  filter(type == "Average", S_res == "Admin1") %>%
  mutate(
    most_likely_category = case_when(
      is.na(prob_below_normal) ~ NA_character_,
      prob_below_normal >= prob_near_normal & prob_below_normal >= prob_above_normal ~ "Lower than expected",
      prob_near_normal >= prob_below_normal & prob_near_normal >= prob_above_normal ~ "Near normal",
      TRUE ~ "Higher than expected"
    ),
    confidence = pmax(prob_below_normal, prob_near_normal, prob_above_normal, na.rm = TRUE),
    confidence = if_else(is.infinite(confidence), NA_real_, confidence),
    location_name_map = location_name
  ) %>%
  left_join(australia_crosswalk, by = "location_name") %>%
  mutate(
    location_name_map = if_else(adm_0_name == "AUSTRALIA" & !is.na(adm_1_name), adm_1_name, location_name_map),
    adm_0_join = clean_join_name(adm_0_name),
    adm_1_join = clean_join_name(location_name_map)
  ) %>%
  select(-adm_1_name)

# -----------------------------------------------------------------------------
# ADMIN1 SHAPE PREPARATION
# -----------------------------------------------------------------------------
prep_country_shape <- function(shape_sf, country_name) {
  d <- shape_sf %>%
    filter(clean_join_name(adm_0_name) == clean_join_name(country_name)) %>%
    mutate(
      adm_0_join = clean_join_name(adm_0_name),
      adm_1_join = clean_join_name(adm_1_name)
    )
  
  if (nrow(d) == 0) stop("No Admin1 shapes found for ", country_name)
  d
}

# -----------------------------------------------------------------------------
# COUNTRY MAP FUNCTION
# -----------------------------------------------------------------------------

make_country_projection_map <- function(country_name, projection_data, shape_sf, projection_dates) {
  
  month_levels <- format(projection_dates, "%b %Y")
  top_months <- month_levels[1:4]
  bottom_months <- month_levels[5:length(month_levels)]
  
  map_levels <- c(
    "Lower than expected | <60%",
    "Lower than expected | 60–80%",
    "Lower than expected | >80%",
    "Near normal",
    "Higher than expected | <60%",
    "Higher than expected | 60–80%",
    "Higher than expected | >80%"
  )
  
  fill_values <- c(
    "Lower than expected | <60%" = "#dbe9f6",
    "Lower than expected | 60–80%" = "#4292c6",
    "Lower than expected | >80%" = "#08519c",
    "Near normal" = "lightyellow",
    "Higher than expected | <60%" = "#fddbc7",
    "Higher than expected | 60–80%" = "#d6604d",
    "Higher than expected | >80%" = "#b2182b"
  )
  
  country_proj <- projection_data %>%
    filter(adm_0_name == country_name) %>%
    mutate(facet_date = format(date, "%b %Y"))
  
  country_shape <- prep_country_shape(shape_sf, country_name)
  
  # Repeat every Admin1 polygon for every projection month
  shape_months <- map_dfr(projection_dates, function(d) {
    country_shape %>% mutate(date = d)
  }) %>%
    mutate(facet_date = format(date, "%b %Y"))
  
  # Join the forecasts onto the complete polygon x month grid
  projection_map <- shape_months %>%
    left_join(
      country_proj %>%
        select(adm_0_join, adm_1_join, date, most_likely_category, confidence),
      by = c("adm_0_join", "adm_1_join", "date")
    ) %>%
    mutate(
      facet_date = factor(facet_date, levels = month_levels),
      confidence_bin = cut(
        confidence,
        breaks = c(0, 0.60, 0.80, 1.000001),
        labels = c("<60%", "60–80%", ">80%"),
        include.lowest = TRUE,
        right = FALSE
      ),
      confidence_bin = as.character(confidence_bin),
      map_category = case_when(
        most_likely_category == "Lower than expected" ~ paste("Lower than expected", confidence_bin, sep = " | "),
        most_likely_category == "Higher than expected" ~ paste("Higher than expected", confidence_bin, sep = " | "),
        most_likely_category == "Near normal" ~ "Near normal",
        TRUE ~ NA_character_
      ),
      map_category = factor(map_category, levels = map_levels)
    )
  
  # Warn if none of the Admin1 names matched
  n_matched <- projection_map %>%
    st_drop_geometry() %>%
    filter(!is.na(most_likely_category)) %>%
    nrow()
  
  if (n_matched == 0) {
    stop("No Admin1 projection names matched Natural Earth shapes for ", country_name)
  }
  
  fill_scale <- scale_fill_manual(
    values = fill_values,
    breaks = map_levels,
    limits = map_levels,
    drop = FALSE,
    na.value = "white",
    name = NULL
  )
  
  p_top <- projection_map %>%
    filter(facet_date %in% top_months) %>%
    mutate(facet_date = droplevels(facet_date)) %>%
    ggplot() +
    geom_sf(aes(fill = map_category), color = "white", linewidth = 0.2) +
    facet_wrap(~facet_date, nrow = 1) +
    fill_scale +
    labs(title = paste("", str_to_title(country_name))) +
    theme_void(base_size = 15) +
    theme(
      strip.text = element_text(face = "bold", size = 14),
      plot.title = element_text(face = "bold", size = 18),
      legend.position = "none",
      plot.margin = margin(2, 2, 2, 2)
    )
  
  p_bottom <- projection_map %>%
    filter(facet_date %in% bottom_months) %>%
    mutate(facet_date = droplevels(facet_date)) %>%
    ggplot() +
    geom_sf(aes(fill = map_category), color = "white", linewidth = 0.2) +
    facet_wrap(~facet_date, nrow = 1) +
    fill_scale +
    theme_void(base_size = 15) +
    theme(
      strip.text = element_text(face = "bold", size = 14),
      legend.position = "none",
      plot.margin = margin(2, 2, 2, 2)
    )
  
  # Separate dummy legend guarantees all seven colors appear
  legend_df <- tibble(
    map_category = factor(map_levels, levels = map_levels),
    x = seq_along(map_levels),
    y = 1
  )
  
  legend_plot <- ggplot(legend_df, aes(x, y, fill = map_category)) +
    geom_tile() +
    scale_fill_manual(
      values = fill_values,
      breaks = map_levels,
      limits = map_levels,
      drop = FALSE,
      name = "Most likely category and probability"
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_void(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10)
    )
  
  legend_grob <- cowplot::get_legend(legend_plot)
  
  maps_only <- p_top / p_bottom +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(
      caption = "Lower: <90% of seasonal expectation | Near normal: 90–110% | Higher: >110%"
    ) &
    theme(plot.caption = element_text(size = 11, hjust = 0.5))
  
  cowplot::plot_grid(
    maps_only,
    legend_grob,
    ncol = 1,
    rel_heights = c(1, 0.14)
  )
}
# -----------------------------------------------------------------------------
# BUILD MAPS FOR EVERY COUNTRY WITH ADMIN1 PROJECTIONS
# -----------------------------------------------------------------------------

library(rnaturalearth)
library(sf)

subnational_shapes <- ne_states(returnclass = "sf")
names(subnational_shapes)

subnational_shapes <- subnational_shapes %>%
  transmute(
    adm_0_name = str_to_upper(admin),
    adm_1_name = name,
    iso_3166_2 = iso_3166_2,
    geometry
  )


countries_with_subnational <- subnational_projection %>%
  filter(S_res == "Admin1") %>%
  group_by(adm_0_name) %>%
  summarise(n_admin1 = n_distinct(location_name), .groups = "drop") %>%
  filter(n_admin1 > 1) %>%
  inner_join(
    subnational_shapes %>%
      st_drop_geometry() %>%
      distinct(adm_0_name),
    by = "adm_0_name"
  ) %>%
  pull(adm_0_name) %>%
  sort()

country_maps <- set_names(
  map(
    countries_with_subnational,
    make_country_projection_map,
    projection_data = subnational_projection,
    shape_sf = subnational_shapes,
    projection_dates = projection_dates
  ),
  countries_with_subnational
)

country_maps[["THAILAND"]]


#---------------------------------------
#BRAZIL SENSITIVITY
#---------------------------------------

brazil_full <- country_model_data %>%
  filter(adm_0_name == "BRAZIL")

brazil_no2024 <- brazil_full %>%
  filter(year != 2024)

baseline_full <- fit_dengue_baseline(brazil_full, "cases")
baseline_no2024 <- fit_dengue_baseline(brazil_no2024, "cases")

brazil_baseline_compare <- brazil_full %>%
  mutate(
    baseline_full = predict(baseline_full, newdata = brazil_full),
    baseline_no2024 = predict(baseline_no2024, newdata = brazil_full),
    cases_log = log(cases + 0.5)
  )

ggplot(brazil_baseline_compare, aes(month_date)) +
  geom_line(aes(y = cases_log), alpha = 0.5) +
  geom_line(aes(y = baseline_full, linetype = "All years"), linewidth = 0.8) +
  geom_line(aes(y = baseline_no2024, linetype = "Exclude 2024"), linewidth = 0.8) +
  scale_linetype_manual(values = c("All years" = "solid", "Exclude 2024" = "dashed"), name = NULL) +
  labs(x = NULL, y = "log(cases + 0.5)", title = "Effect of 2024 on Brazil's season + trend baseline") +
  theme_minimal()

fit_brazil_enso <- function(d) {
  baseline <- fit_dengue_baseline(d, "cases")
  
  d2 <- add_anomaly(d, baseline, "cases") %>%
    filter(!is.na(log_relative), if_all(all_of(oni_basis_cols), ~ !is.na(.x)))
  
  lm(reformulate(oni_basis_cols, response = "log_relative"), data = d2)
}

enso_full <- fit_brazil_enso(brazil_full)
enso_no2024 <- fit_brazil_enso(brazil_no2024)

coef(enso_full)
coef(enso_no2024)

proj_full <- map_dfr(projection_dates, function(d) {
  get_country_projection(
    fit = enso_full,
    baseline_fit = baseline_full,
    target_month = d,
    enso_basis_data = oni_projection_basis %>% filter(type == "Average")
  ) %>%
    mutate(date = d, model = "All years")
})

proj_no2024 <- map_dfr(projection_dates, function(d) {
  get_country_projection(
    fit = enso_no2024,
    baseline_fit = baseline_no2024,
    target_month = d,
    enso_basis_data = oni_projection_basis %>% filter(type == "Average")
  ) %>%
    mutate(date = d, model = "Exclude 2024")
})

brazil_projection_sensitivity <- bind_rows(proj_full, proj_no2024)

ggplot(brazil_projection_sensitivity, aes(date, projected_cases, linetype = model)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_linetype_manual(values = c("All years" = "solid", "Exclude 2024" = "dashed"), name = NULL) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b\n%Y") +
  labs(
    x = NULL,
    y = "Projected dengue cases",
    title = "Brazil 2026–27 dengue outlook sensitivity to excluding 2024"
  ) +
  theme_minimal()


brazil_projection_sensitivity %>%
  select(date, model, predicted_multiplier, enso_multiplier, projected_cases) %>%
  arrange(date, model)

brazil_projection_sensitivity %>%
  select(date, model, baseline_cases, predicted_multiplier, projected_cases) %>%
  arrange(date, model)

ggplot(brazil_projection_sensitivity, aes(date, baseline_cases, linetype = model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_linetype_manual(
    values = c("All years" = "solid", "Exclude 2024" = "dashed"),
    name = NULL
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    x = NULL,
    y = "Expected cases before ENSO effect",
    title = "Brazil season + trend baseline"
  ) +
  theme_minimal()

brazil_recent_full <- brazil_full %>%
  filter(year >= max(year) - 9) %>%
  group_by(month_num) %>%
  summarise(
    baseline_cases = exp(mean(log(cases + 0.5), na.rm = TRUE)) - 0.5,
    .groups = "drop"
  )

brazil_recent_no2024 <- brazil_full %>%
  filter(year != 2024) %>%
  filter(year >= max(year) - 9) %>%
  group_by(month_num) %>%
  summarise(
    baseline_cases = exp(mean(log(cases + 0.5), na.rm = TRUE)) - 0.5,
    .groups = "drop"
  )

brazil_recent_median <- brazil_full %>%
  filter(year >= max(year) - 9) %>%
  group_by(month_num) %>%
  summarise(
    baseline_cases = median(cases, na.rm = TRUE),
    .groups = "drop"
  )

brazil_baseline_compare <- brazil_recent_full %>%
  rename(geometric_mean = baseline_cases) %>%
  left_join(
    brazil_recent_median %>% rename(median = baseline_cases),
    by = "month_num"
  ) %>%
  left_join(
    brazil_recent_no2024 %>% rename(geometric_mean_no2024 = baseline_cases),
    by = "month_num"
  )

brazil_baseline_compare

# ordinary 10-year geometric mean
baseline_regular <- make_recent_seasonal_baseline_regular(brazil_full, "cases", 10)

# 10-year trimmed geometric mean
baseline_trimmed <- make_recent_seasonal_baseline(brazil_full, "cases", 10)

# ordinary geometric mean excluding 2024, sensitivity only
baseline_no2024 <- make_recent_seasonal_baseline_regular(brazil_no2024, "cases", 10)


historical_oni %>%
  summarise(
    hist_min = min(oni, na.rm = TRUE),
    hist_max = max(oni, na.rm = TRUE),
    hist_p05 = quantile(oni, 0.05, na.rm = TRUE),
    hist_p95 = quantile(oni, 0.95, na.rm = TRUE)
  )

oni_projection_basis %>%
  filter(type == "Average", date %in% projection_dates) %>%
  select(date, oni)

bind_rows(
  historical_oni_basis %>%
    summarise(across(all_of(oni_basis_cols),
                     list(min = ~min(.x, na.rm=TRUE),
                          max = ~max(.x, na.rm=TRUE)))) %>%
    mutate(source = "Historical"),
  
  oni_projection_basis %>%
    filter(type == "Average") %>%
    summarise(across(all_of(oni_basis_cols),
                     list(min = ~min(.x, na.rm=TRUE),
                          max = ~max(.x, na.rm=TRUE)))) %>%
    mutate(source = "Forecast")
)


hist_min <- min(historical_oni$oni, na.rm = TRUE)
hist_max <- max(historical_oni$oni, na.rm = TRUE)

oni_projection_basis %>%
  filter(type == "Average", date %in% projection_dates) %>%
  mutate(
    within_historical_range = between(oni, hist_min, hist_max),
    extrapolated = !within_historical_range
  ) %>%
  select(date, oni, within_historical_range)
