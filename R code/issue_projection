########################################################
#R code accompanying "Global Predictability
#of Dengue from the El Niño–Southern Oscillation:
#Historical Validation and Prospective 2026-27 Outlook"
########################################################

#Prediction for ENSO plume issued December 10, 2026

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
oni_lag_df <- 2L
minimum_years <- 8L
future_baseline_years <- 10L

#define the seasonal normal: lower is 75% of climatology and higher is 125%
lower_multiplier <- 0.75
upper_multiplier <- 1.25

projection_start <- as.Date("2026-11-01")
projection_end <- as.Date("2027-07-01") 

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
         adm_0_name != "VIRGIN ISLANDS (US)", adm_0_name != "SAINT KITTS AND NEVIS",
         adm_0_name != "SAINT LUCIA")

# =============================================================================
# VISUALIZE LONG-TERM COUNTRY DENGUE TRENDS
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
# 2. PROCESS HISTORICAL ENSO DATA (NOAA)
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
# 3. BUILD ONI DISTRIBUTED-LAG BASIS
# =============================================================================
# Linear ONI exposure-response + natural spline across lags 0-12.
# The basis is constructed on the continuous ENSO series not separately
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
# Remove calendar-month seasonality & smooth long-term temporal trend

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
# 5. PREDICTION SKILL METRIC FUNCTIONS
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
# DEFINE COUNTRY-SPECIFIC DENGUE YEARS
# =============================================================================
country_seasonality <- country_model_data %>%
  group_by(adm_0_name, year) %>%
  mutate(
    annual_cases=sum(cases, na.rm=TRUE),
    monthly_share=if_else(annual_cases>0, cases/annual_cases, NA_real_)
  ) %>%
  ungroup() %>%
  group_by(adm_0_name, month_num) %>%
  summarise(mean_monthly_share=mean(monthly_share, na.rm=TRUE), .groups="drop")


country_dengue_year_start <- country_seasonality %>%
  group_by(adm_0_name) %>%
  arrange(month_num) %>%
  mutate(
    prev_share=lag(mean_monthly_share, default=last(mean_monthly_share)),
    next_share=lead(mean_monthly_share, default=first(mean_monthly_share)),
    smoothed_share=(prev_share + mean_monthly_share + next_share)/3
  ) %>%
  slice_min(smoothed_share, n=1, with_ties=FALSE) %>%
  transmute(adm_0_name, dengue_year_start_month=month_num)


country_model_data <- country_model_data %>%
  select(-any_of(c("dengue_year_start_month","dengue_year"))) %>%
  left_join(country_dengue_year_start, by="adm_0_name") %>%
  mutate(
    dengue_year=if_else(
      month_num >= dengue_year_start_month,
      year,
      year - 1L
    )
  )

head(country_model_data)
subnational_model_data <- subnational_model_data %>%
  select(-any_of(c("dengue_year_start_month","dengue_year"))) %>%
  left_join(country_dengue_year_start, by="adm_0_name") %>%
  mutate(
    dengue_year=if_else(
      month_num >= dengue_year_start_month,
      year,
      year - 1L
    )
  )

# =============================================================================
# 6. OUTER LOYO WITH DLM
# =============================================================================
# For each held-out year:
# 1. remove that year completely
# 2. fit training-only season + long-term trend baseline
# 3. express dengue as deviation from that expected baseline
# 4. fit the same 0-12 month ENSO DLM
# 5. predict the held-out year
# 6. compare ENSO model against season + trend baseline

loyo_location <- function(location_data, test_year, outcome) {
  train_raw <- location_data %>% filter(dengue_year != test_year)
  test_raw <- location_data %>% filter(dengue_year == test_year)
  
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
      observed_years <- sort(unique(d$dengue_year))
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
# 9.SUMMARY OF SUBNATIONAL SKILL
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
# 1. baseline_model = season + long-term trend
# 2. model = ENSO DLM fit to residual anomaly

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
# 11. FUTURE ENSO: IRI DYNAMICAL MODEL PLUME
# =============================================================================

season_dates <- tribble(
  ~season, ~date,
  "ASO", as.Date("2026-09-01"), "SON", as.Date("2026-10-01"),
  "OND", as.Date("2026-11-01"), "NDJ", as.Date("2026-12-01"),
  "DJF", as.Date("2027-01-01"), "JFM", as.Date("2027-02-01"),
  "FMA", as.Date("2027-03-01"), "MAM", as.Date("2027-04-01"),
  "AMJ", as.Date("2027-05-01"), "MJJ", as.Date("2027-06-01"),
  "JJA", as.Date("2027-07-01")
)

oni_future <- read_csv("data/iri_enso_plume_2026_11_dynamical_long.csv", show_col_types=FALSE) %>%
  transmute(model=as.character(model), season=as.character(season), oni=as.numeric(nino34_anomaly_C)) %>%
  left_join(season_dates, by="season") %>%
  filter(!is.na(date), !is.na(oni)) %>%
  arrange(model, date)

oni_models <- sort(unique(oni_future$model))

# Number of dynamical models available at each horizon
oni_future %>% count(date, name="n_models")

# =============================================================================
# 12. CONTINUOUS HISTORICAL + FUTURE ENSO PATH FOR EACH MODEL
# =============================================================================

oni_projection_path <- map_dfr(oni_models, function(m){
  future_m <- oni_future %>% filter(model==m) %>% select(date, oni_future=oni)
  
  d <- historical_oni %>%
    select(date, oni_historical=oni) %>%
    full_join(future_m, by="date") %>%
    mutate(oni=coalesce(oni_historical, oni_future), model=m) %>%
    select(model, date, oni) %>%
    filter(date>=min(historical_oni$date), date<=projection_end) %>%
    arrange(date)
  
  d %>%
    complete(date=seq(min(date), max(date), by="month")) %>%
    mutate(model=m) %>%
    arrange(date) %>%
    mutate(oni=if_else(
      date==as.Date("2026-08-01") & is.na(oni),
      mean(c(oni[date==as.Date("2026-07-01")], oni[date==as.Date("2026-09-01")]), na.rm=TRUE),
      oni
    ))
})

# Check that there are no internal gaps
oni_projection_path %>%
  group_by(model) %>%
  summarise(n_missing=sum(is.na(oni)),
            missing_dates=paste(date[is.na(oni)], collapse=", "),
            .groups="drop")


# =============================================================================
# 13. MODEL-SPECIFIC DLM BASES
# =============================================================================

oni_projection_basis <- oni_projection_path %>%
  group_split(model) %>%
  map_dfr(function(d){
    model_name <- first(d$model)
    d_complete <- d %>% arrange(date) %>% select(date, oni)
    expected_dates <- seq(min(d_complete$date), max(d_complete$date), by="month")
    
    if(nrow(d_complete)!=length(expected_dates) || any(d_complete$date!=expected_dates) || any(is.na(d_complete$oni))){
      warning("Incomplete ENSO path for ", model_name)
      return(NULL)
    }
    
    make_oni_basis(d_complete, max_lag=max_oni_lag, lag_df=oni_lag_df) %>%
      mutate(model=model_name)
  }) %>%
  arrange(model, date)


# =============================================================================
# 14. RECENT SEASONAL BASELINES FOR FUTURE PROJECTIONS
# =============================================================================

make_recent_seasonal_baseline <- function(data, outcome, n_years=10){
  recent_years <- sort(unique(data$year[!is.na(data[[outcome]])]), decreasing=TRUE) %>% head(n_years)
  
  data %>%
    filter(year %in% recent_years) %>%
    group_by(month_num) %>%
    summarise(baseline_log=mean(log(.data[[outcome]]+0.5), na.rm=TRUE),
              baseline_cases=pmax(exp(baseline_log)-0.5,0),
              n_baseline_years=n_distinct(year), .groups="drop")
}

country_recent_baseline <- dengue_country %>%
  group_by(adm_0_name) %>%
  group_modify(~make_recent_seasonal_baseline(.x, "cases", future_baseline_years)) %>%
  ungroup()

subnational_recent_baseline <- dengue_subnational %>%
  filter(S_res=="Admin1") %>%
  group_by(adm_0_name, location_id, location_name, S_res) %>%
  group_modify(~make_recent_seasonal_baseline(.x, "dengue_total", future_baseline_years)) %>%
  ungroup()


# =============================================================================
# 15. DENGUE PROJECTION FUNCTION
# =============================================================================

get_projection <- function(fit, target_month, enso_basis_data, baseline_data){
  
  empty <- tibble(
    baseline_log=NA_real_, baseline_cases=NA_real_, pred_mean=NA_real_, pred_sd=NA_real_,
    pred_sd_mean=NA_real_,
    predicted_multiplier=NA_real_, projected_cases=NA_real_, neutral_mean=NA_real_,
    neutral_cases=NA_real_, enso_effect=NA_real_, enso_multiplier=NA_real_,
    enso_effect_sd=NA_real_, prob_below_normal=NA_real_, prob_near_normal=NA_real_,
    prob_above_normal=NA_real_, prob_enso_decrease=NA_real_, prob_enso_neutral=NA_real_,
    prob_enso_increase=NA_real_
  )
  
  if(is.null(fit)) return(empty)
  
  actual <- enso_basis_data %>% filter(date==target_month)
  baseline <- baseline_data %>% filter(month_num==month(target_month))
  
  if(nrow(actual)==0 || nrow(baseline)==0 || !complete.cases(actual[,oni_basis_cols,drop=FALSE])) return(empty)
  
  baseline_log <- baseline$baseline_log[1]
  baseline_cases <- baseline$baseline_cases[1]
  
  X_actual <- model.matrix(delete.response(terms(fit)), actual)
  pred_mean <- as.numeric(X_actual %*% coef(fit))
  var_mean <- as.numeric(X_actual %*% vcov(fit) %*% t(X_actual))
  pred_sd <- sqrt(var_mean + sigma(fit)^2)
  pred_sd_mean <- sqrt(var_mean)
  pred_sd_predictive <- sqrt(var_mean + sigma(fit)^2)
  predicted_multiplier <- exp(pred_mean)
  projected_cases <- pmax(exp(baseline_log + pred_mean)-0.5,0)
  
  neutral <- actual
  neutral[oni_basis_cols] <- 0
  X_neutral <- model.matrix(delete.response(terms(fit)), neutral)
  neutral_mean <- as.numeric(X_neutral %*% coef(fit))
  neutral_cases <- pmax(exp(baseline_log + neutral_mean)-0.5,0)
  
  X_diff <- X_actual-X_neutral
  enso_effect <- as.numeric(X_diff %*% coef(fit))
  enso_effect_sd <- sqrt(as.numeric(X_diff %*% vcov(fit) %*% t(X_diff)))
  enso_multiplier <- exp(enso_effect)
  
  lower_cut <- log(lower_multiplier)
  upper_cut <- log(upper_multiplier)
  
  prob_below_normal <- pnorm(lower_cut, pred_mean, pred_sd)
  prob_above_normal <- 1-pnorm(upper_cut, pred_mean, pred_sd)
  prob_near_normal <- 1-prob_below_normal-prob_above_normal
  
  prob_enso_decrease <- pnorm(lower_cut, enso_effect, enso_effect_sd)
  prob_enso_increase <- 1-pnorm(upper_cut, enso_effect, enso_effect_sd)
  prob_enso_neutral <- 1-prob_enso_decrease-prob_enso_increase
  
  tibble(
    baseline_log=baseline_log, baseline_cases=baseline_cases,
    pred_mean=pred_mean,
    pred_sd_mean=pred_sd_mean,
    pred_sd_predictive=pred_sd_predictive,
    predicted_multiplier=predicted_multiplier,
    projected_cases=projected_cases,
    neutral_mean=neutral_mean, neutral_cases=neutral_cases, enso_effect=enso_effect,
    enso_multiplier=enso_multiplier, enso_effect_sd=enso_effect_sd,
    prob_below_normal=prob_below_normal, prob_near_normal=prob_near_normal,
    prob_above_normal=prob_above_normal, prob_enso_decrease=prob_enso_decrease,
    prob_enso_neutral=prob_enso_neutral, prob_enso_increase=prob_enso_increase
  )
}

# =============================================================================
# 16. PROJECT EACH COUNTRY THROUGH EACH DYNAMICAL ENSO MODEL
# =============================================================================

projection_dates <- seq(projection_start, projection_end, by="month")

country_projection_members <- crossing(
  adm_0_name=country_results$adm_0_name,
  date=projection_dates,
  enso_model=oni_models
) %>%
  left_join(final_country_models %>% select(adm_0_name, fit=model), by="adm_0_name") %>%
  mutate(projection=pmap(
    list(adm_0_name, fit, date, enso_model),
    ~get_projection(
      fit=..2, target_month=..3,
      enso_basis_data=oni_projection_basis %>% filter(model==..4),
      baseline_data=country_recent_baseline %>% filter(adm_0_name==..1)
    )
  )) %>%
  unnest(projection)


# =============================================================================
# 17. INTEGRATE ACROSS THE ENSO MODEL PLUME
# =============================================================================
# Probabilities averaged across available dynamical models treating 
# IRI dynamical models as an equally weighted ensemble. 
# Quantiles calculated below describe
# spread across ENSO model trajectories, not a full predictive interval.

country_projection <- country_projection_members %>%
  filter(!is.na(pred_mean)) %>%
  group_by(adm_0_name, date) %>%
  summarise(
    n_enso_models=n(),
    baseline_cases=first(baseline_cases),
    
    prob_below_normal=mean(prob_below_normal, na.rm=TRUE),
    prob_near_normal=mean(prob_near_normal, na.rm=TRUE),
    prob_above_normal=mean(prob_above_normal, na.rm=TRUE),
    
    prob_enso_decrease=mean(prob_enso_decrease, na.rm=TRUE),
    prob_enso_neutral=mean(prob_enso_neutral, na.rm=TRUE),
    prob_enso_increase=mean(prob_enso_increase, na.rm=TRUE),
    
    predicted_multiplier=median(predicted_multiplier, na.rm=TRUE),
    predicted_multiplier_p05=quantile(predicted_multiplier,.05,na.rm=TRUE),
    predicted_multiplier_p95=quantile(predicted_multiplier,.95,na.rm=TRUE),
    
    enso_multiplier=median(enso_multiplier, na.rm=TRUE),
    enso_multiplier_p05=quantile(enso_multiplier,.05,na.rm=TRUE),
    enso_multiplier_p95=quantile(enso_multiplier,.95,na.rm=TRUE),
    
    projected_cases=median(projected_cases, na.rm=TRUE),
    projected_cases_p05=quantile(projected_cases,.05,na.rm=TRUE),
    projected_cases_p95=quantile(projected_cases,.95,na.rm=TRUE),
    .groups="drop"
  ) %>%
  mutate(
    seasonal_category=case_when(
      prob_below_normal>=prob_near_normal & prob_below_normal>=prob_above_normal ~ "Below normal",
      prob_near_normal>=prob_below_normal & prob_near_normal>=prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence=pmax(prob_below_normal, prob_near_normal, prob_above_normal),
    enso_category=case_when(
      prob_enso_decrease>=prob_enso_neutral & prob_enso_decrease>=prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral>=prob_enso_decrease & prob_enso_neutral>=prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence=pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase),
    month_label=factor(format(date,"%b %Y"), levels=format(projection_dates,"%b %Y"))
  )

# =============================================================================
# FULL PREDICTIVE UNCERTAINTY: DENGUE MODEL + ENSO PLUME
# =============================================================================
set.seed(123)
n_draws <- 2000

country_projection_uncertainty <- country_projection_members %>%
  filter(!is.na(pred_mean), !is.na(pred_sd_mean)) %>%
  group_by(adm_0_name, date) %>%
  group_modify(~{
    draws <- map2(.x$pred_mean, .x$pred_sd_mean,
                  ~rnorm(n_draws, mean=.x, sd=.y)) %>% unlist()
    
    cases <- pmax(exp(first(.x$baseline_log) + draws) - 0.5, 0)
    
    tibble(
      projected_cases_median=median(cases),
      projected_cases_low=quantile(cases, .025),
      projected_cases_high=quantile(cases, .975),
      n_enso_models=nrow(.x)
    )
  }) %>%
  ungroup()


# =============================================================================
# SUBNATIONAL FUTURE PROJECTIONS ACROSS FULL DYNAMICAL ENSO PLUME
# =============================================================================

subnational_projection_members <- crossing(
  final_subnational_models %>%
    select(adm_0_name, location_id, location_name, S_res),
  date=projection_dates,
  enso_model=oni_models
) %>%
  left_join(
    final_subnational_models %>%
      select(adm_0_name, location_id, location_name, S_res, model),
    by=c("adm_0_name","location_id","location_name","S_res")
  ) %>%
  mutate(
    projection=pmap(
      list(adm_0_name, location_id, model, date, enso_model),
      ~get_projection(
        fit=..3,
        target_month=..4,
        enso_basis_data=oni_projection_basis %>% filter(model==..5),
        baseline_data=subnational_recent_baseline %>%
          filter(adm_0_name==..1, location_id==..2)
      )
    )
  ) %>%
  unnest(projection)

# =============================================================================
# INTEGRATE SUBNATIONAL PROJECTIONS ACROSS ENSO MODELS
# =============================================================================

subnational_projection <- subnational_projection_members %>%
  filter(!is.na(pred_mean)) %>%
  group_by(adm_0_name, location_id, location_name, S_res, date) %>%
  summarise(
    n_enso_models=n(),
    baseline_cases=first(baseline_cases),
    
    prob_below_normal=mean(prob_below_normal, na.rm=TRUE),
    prob_near_normal=mean(prob_near_normal, na.rm=TRUE),
    prob_above_normal=mean(prob_above_normal, na.rm=TRUE),
    
    prob_enso_decrease=mean(prob_enso_decrease, na.rm=TRUE),
    prob_enso_neutral=mean(prob_enso_neutral, na.rm=TRUE),
    prob_enso_increase=mean(prob_enso_increase, na.rm=TRUE),
    
    predicted_multiplier=median(predicted_multiplier, na.rm=TRUE),
    predicted_multiplier_p05=quantile(predicted_multiplier,.05,na.rm=TRUE),
    predicted_multiplier_p95=quantile(predicted_multiplier,.95,na.rm=TRUE),
    
    enso_multiplier=median(enso_multiplier, na.rm=TRUE),
    enso_multiplier_p05=quantile(enso_multiplier,.05,na.rm=TRUE),
    enso_multiplier_p95=quantile(enso_multiplier,.95,na.rm=TRUE),
    
    projected_cases=median(projected_cases, na.rm=TRUE),
    projected_cases_p05=quantile(projected_cases,.05,na.rm=TRUE),
    projected_cases_p95=quantile(projected_cases,.95,na.rm=TRUE),
    .groups="drop"
  ) %>%
  mutate(
    seasonal_category=case_when(
      prob_below_normal>=prob_near_normal & prob_below_normal>=prob_above_normal ~ "Below normal",
      prob_near_normal>=prob_below_normal & prob_near_normal>=prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence=pmax(prob_below_normal, prob_near_normal, prob_above_normal),
    
    enso_category=case_when(
      prob_enso_decrease>=prob_enso_neutral & prob_enso_decrease>=prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral>=prob_enso_decrease & prob_enso_neutral>=prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence=pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase),
    
    month_label=factor(format(date,"%b %Y"), levels=format(projection_dates,"%b %Y"))
  )


subnational_projection_plot <- subnational_projection %>%
  left_join(
    subnational_results %>%
      select(adm_0_name, location_id, crps_skill),
    by=c("adm_0_name","location_id")
  ) %>%
  filter(is.finite(crps_skill), crps_skill>0)


