# ──────────────────────────────────────────────────────────────────────────────
#Author: Quinn Adams
#Date: May 22, 2026
#DLNM methods for dengue forecasting using ONI
# ──────────────────────────────────────────────────────────────────────────────
dir <- "/Users/quad1089/Library/Mobile Documents/com~apple~CloudDocs/Desktop/CU-PostDoc/ONI_forecast/oni_forecast/data"

library(dplyr)
library(lubridate)
library(dlnm)
library(tidyr)
library(MASS)
library(splines)
library(ggplot2)
library(purrr)
library(scoringRules)

MAX_LAG <- 6

# ── Data loading ───────────────────────────────────────────────────────────────

dengue <- read.csv("Monthly_Dengue_Brazil_States.csv")%>%
  select(!X)
oni <- read.csv("ONI.csv")%>%
  select(!X)

dengue_oni <- left_join(dengue, oni, by = c("year", "month"))

month_map <- c(
  jan = "01", feb = "02", mar = "03", apr = "04",
  may = "05", jun = "06", jul = "07", aug = "08",
  sept = "09", oct = "10", nov = "11", dec = "12"
)
dengue_oni$month <- month_map[dengue_oni$month]



dengue_oni <- na.omit(dengue_oni)

dengue_oni <- dengue_oni %>%
  dplyr::mutate(date = my(paste(month, year)))

dengue_oni <- dengue_oni %>%
  arrange(state_code, date) %>%
  group_by(state_code) %>%
  mutate(
    month_num      = month(date),
    year           = year(date),
    time           = as.numeric(date - min(date)) / 30.4,
    log_cases_lag1 = log1p(lag(cases, 1)),
    log_cases_lag2 = log1p(lag(cases, 2)),
    log_cases_lag3 = log1p(lag(cases, 3)),
    sin12          = sin(2 * pi * month_num / 12),
    cos12          = cos(2 * pi * month_num / 12)
  ) %>%
  ungroup()


# ── State lookup ───────────────────────────────────────────────────────────────

state_lookup <- tibble::tribble(
  ~state_code, ~state_abbrev, ~state_name,
  11, "RO", "Rondônia",
  12, "AC", "Acre",
  13, "AM", "Amazonas",
  14, "RR", "Roraima",
  15, "PA", "Pará",
  16, "AP", "Amapá",
  17, "TO", "Tocantins",
  21, "MA", "Maranhão",
  22, "PI", "Piauí",
  23, "CE", "Ceará",
  24, "RN", "Rio Grande do Norte",
  25, "PB", "Paraíba",
  26, "PE", "Pernambuco",
  27, "AL", "Alagoas",
  28, "SE", "Sergipe",
  29, "BA", "Bahia",
  31, "MG", "Minas Gerais",
  32, "ES", "Espírito Santo",
  33, "RJ", "Rio de Janeiro",
  35, "SP", "São Paulo",
  41, "PR", "Paraná",
  42, "SC", "Santa Catarina",
  43, "RS", "Rio Grande do Sul",
  50, "MS", "Mato Grosso do Sul",
  51, "MT", "Mato Grosso",
  52, "GO", "Goiás",
  53, "DF", "Distrito Federal"
)
state_lookup$state <- as.character(state_lookup$state_code)


# ── DLNM association analysis ──────────────────────────────────────────────────

fit_state_dlnm <- function(dat, max_lag = MAX_LAG) {

  dat <- dat %>% arrange(date)

  cb_oni <- crossbasis(
    dat$oni,
    lag    = max_lag,
    argvar = list(fun = "ns", df = 2),
    arglag = list(fun = "ns", df = 3)
  )

  n_complete <- sum(complete.cases(cb_oni, dat[c("cases", "sin12", "cos12")]))
  if (n_complete < max_lag + 20) stop("too few complete rows: ", n_complete)

  model <- glm.nb(
    cases ~ cb_oni + ns(time, df = 4) + sin12 + cos12,
    data    = dat,
    control = glm.control(maxit = 100)
  )

  pred <- crosspred(cb_oni, model, cen = 0, by = 0.1)

  list(model = model, cb = cb_oni, pred = pred, data = dat)
}

# group_split orders by state_code; sort() ensures setNames aligns correctly
state_models <- dengue_oni %>%
  group_split(state_code) %>%
  setNames(sort(unique(dengue_oni$state_code))) %>%
  lapply(function(dat) {
    sc <- unique(dat$state_code)
    tryCatch(
      fit_state_dlnm(dat),
      error = function(e) {
        message("State ", sc, " DLNM failed: ", conditionMessage(e))
        NULL
      }
    )
  })

failed_dlnm <- names(Filter(is.null, state_models))
if (length(failed_dlnm)) message("Failed states: ", paste(failed_dlnm, collapse = ", "))

if (!is.null(state_models[["12"]])) {
  plot(
    state_models[["12"]]$pred,
    "overall",
    xlab = "ONI",
    ylab = "Relative risk of dengue",
    main = "Cumulative ONI-dengue association (Acre)"
  )
}

# Lag-specific slice plot
if (!is.null(state_models[["12"]])) {
  plot(
    state_models[["19"]]$pred, "slices", var = 1.5,
    xlab = "Lag in months", ylab = "Relative risk",
    main = "Lag-response for ONI = 1.5"
  )
}

# Extract state-specific exposure-response functions
extract_rr <- function(x, state_code) {
  pred <- x$pred
  data.frame(
    state    = state_code,
    oni      = as.numeric(names(pred$allRRfit)),
    rr       = pred$allRRfit,
    rr_low   = pred$allRRlow,
    rr_high  = pred$allRRhigh
  )
}

rr_curves <- bind_rows(
  Map(extract_rr,
      Filter(Negate(is.null), state_models),
      names(Filter(Negate(is.null), state_models)))
) %>%
  left_join(state_lookup, by = "state")

p_facets <- rr_curves %>%
  filter(!is.na(oni), !is.na(rr), !is.na(rr_low), !is.na(rr_high)) %>%
  ggplot(aes(x = oni, y = rr)) +
  geom_ribbon(aes(ymin = rr_low, ymax = rr_high), fill = "#9ecae1", alpha = 0.45) +
  geom_line(color = "#08519c", linewidth = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.3) +
  facet_wrap(~ state_name, ncol = 6, scales = "free_y") +
  labs(
    x        = "Oceanic Niño Index",
    y        = "Cumulative relative risk",
    title    = "State-specific ONI–dengue exposure–response curves",
    subtitle = "Cumulative association across lag 0–6 months"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text       = element_text(face = "bold", size = 8),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold")
  )

p_facets


# ── Forecast model fitting ─────────────────────────────────────────────────────

fit_state_forecast_model <- function(dat, max_lag = MAX_LAG, model_type = "combined") {

  dat <- dat %>% arrange(date)

  cb_oni <- crossbasis(
    dat$oni,
    lag    = max_lag,
    argvar = list(fun = "ns", df = 2),
    arglag = list(fun = "ns", df = 3)
  )

  form <- switch(model_type,
    combined = cases ~ cb_oni + ns(time, df = 4) + sin12 + cos12 +
                 log_cases_lag1 + log_cases_lag2 + log_cases_lag3,
    ar_only  = cases ~ ns(time, df = 4) + sin12 + cos12 +
                 log_cases_lag1 + log_cases_lag2 + log_cases_lag3,
    oni_only = cases ~ cb_oni + ns(time, df = 4) + sin12 + cos12,
    seasonal_null = cases ~ ns(time, df = 4) + sin12 + cos12,
    stop("Unknown model_type: ", model_type)
  )

  model <- glm.nb(form, data = dat, control = glm.control(maxit = 100))

  list(
    model      = model,
    cb_oni     = cb_oni,
    oni_series = dat$oni,   # full training ONI; tail(oni_series, MAX_LAG) is lag history for make_cb_newdata
    max_lag    = max_lag,
    model_type = model_type,
    data       = dat
  )
}

# Build a crossbasis matrix for new rows using lag-history ONI from training
# oni_history: last max_lag observed ONI values (oldest to most recent)
# oni_new:     vector of new ONI values to predict for
make_cb_newdata <- function(oni_history, oni_new, max_lag = MAX_LAG) {
  oni_full <- c(oni_history, oni_new)
  cb_full  <- crossbasis(
    oni_full,
    lag    = max_lag,
    argvar = list(fun = "ns", df = 2),
    arglag = list(fun = "ns", df = 3)
  )
  cb_full[(length(oni_history) + 1):length(oni_full), , drop = FALSE]
}


# ── Expanding-window hindcast ──────────────────────────────────────────────────

states        <- sort(unique(dengue_oni$state_code))
forecast_years <- 2020:2025
model_types   <- c("seasonal_null", "ar_only", "oni_only", "combined")
oni_models    <- c("combined", "oni_only")

all_results <- list()

for (st in states) {

  dat_state <- dengue_oni %>% filter(state_code == st) %>% arrange(date)

  for (forecast_year in forecast_years) {

    train <- dat_state %>% filter(year < forecast_year)
    test  <- dat_state %>% filter(year == forecast_year)
    if (nrow(train) < 60 || nrow(test) == 0) next

    for (mt in model_types) {

      fit <- tryCatch(
        fit_state_forecast_model(train, max_lag = MAX_LAG, model_type = mt),
        error = function(e) NULL
      )
      if (is.null(fit)) next

      test_pred <- test

      if (mt %in% oni_models) {
        # Reconstruct crossbasis using the lag-history from the end of training
        # so each test row has the correct ONI lag matrix
        oni_history <- tail(fit$oni_series, MAX_LAG)
        cb_test <- tryCatch(
          make_cb_newdata(oni_history, test$oni, MAX_LAG),
          error = function(e) NULL
        )
        if (is.null(cb_test)) next
        test_pred[["cb_oni"]] <- cb_test
      }

      preds <- tryCatch(
        predict(fit$model, newdata = test_pred, type = "response"),
        error = function(e) rep(NA_real_, nrow(test))
      )

      all_results[[paste(st, forecast_year, mt, sep = "_")]] <- test %>%
        mutate(
          predicted     = preds,
          theta         = fit$model$theta,
          forecast_year = forecast_year,
          model_type    = mt
        )
    }
  }
}

results_df <- bind_rows(all_results)


# ── Skill metrics ──────────────────────────────────────────────────────────────

null_mae <- results_df %>%
  filter(model_type == "seasonal_null", !is.na(predicted)) %>%
  summarise(mae = mean(abs(cases - predicted))) %>%
  pull(mae)

skill_overall <- results_df %>%
  filter(!is.na(predicted)) %>%
  group_by(model_type) %>%
  summarise(
    n           = n(),
    mae         = mean(abs(cases - predicted), na.rm = TRUE),
    rmse        = sqrt(mean((cases - predicted)^2, na.rm = TRUE)),
    cor         = cor(cases, predicted, use = "complete.obs"),
    crps        = mean(
      crps_nbinom(y = cases, size = theta, mu = predicted),
      na.rm = TRUE
    ),
    skill_score = 1 - mae / null_mae,
    .groups     = "drop"
  )

skill_overall

skill_state <- results_df %>%
  filter(!is.na(predicted)) %>%
  group_by(state_code, model_type) %>%
  summarise(
    n           = n(),
    mae         = mean(abs(cases - predicted), na.rm = TRUE),
    rmse        = sqrt(mean((cases - predicted)^2, na.rm = TRUE)),
    cor         = cor(cases, predicted, use = "complete.obs"),
    .groups     = "drop"
  ) %>%
  left_join(state_lookup %>% select(state_code, state_name), by = "state_code")

skill_state

# Observed vs predicted
ggplot(
  results_df %>%
    filter(model_type == "oni_only"),
  aes(x = date)
) +
  geom_line(aes(y = cases), color = "black") +
  geom_line(aes(y = predicted), color = "#08519c") +
  facet_wrap(~ state_name, scales = "free_y") +
  labs(
    x        = NULL,
    y        = "Monthly dengue cases",
    title    = "Expanding-window dengue hindcasts",
    subtitle = "Black = observed; blue = combined ONI + AR model"
  ) +
  theme_minimal()


# ── Outbreak threshold evaluation ──────────────────────────────────────────────

thresholds <- dengue_oni %>%
  group_by(state_code, month_num) %>%
  summarise(
    p75_cases = quantile(cases, 0.75, na.rm = TRUE),
    p90_cases = quantile(cases, 0.90, na.rm = TRUE),
    .groups   = "drop"
  )

results_df <- results_df %>%
  left_join(thresholds, by = c("state_code", "month_num")) %>%
  mutate(
    obs_above_p75  = cases > p75_cases,
    pred_above_p75 = predicted > p75_cases,
    obs_above_p90  = cases > p90_cases,
    pred_above_p90 = predicted > p90_cases
  )

outbreak_skill <- results_df %>%
  filter(model_type == "combined", !is.na(predicted)) %>%
  summarise(
    sensitivity_p75 = mean(pred_above_p75[obs_above_p75],   na.rm = TRUE),
    specificity_p75 = mean(!pred_above_p75[!obs_above_p75], na.rm = TRUE),
    sensitivity_p90 = mean(pred_above_p90[obs_above_p90],   na.rm = TRUE),
    specificity_p90 = mean(!pred_above_p90[!obs_above_p90], na.rm = TRUE)
  )

outbreak_skill


# ── Scenario forecast ──────────────────────────────────────────────────────────

best_model_type <- "combined"

final_models <- list()
for (st in states) {
  dat_state <- dengue_oni %>% filter(state_code == st) %>% arrange(date)
  final_models[[as.character(st)]] <- tryCatch(
    fit_state_forecast_model(dat_state, max_lag = MAX_LAG, model_type = best_model_type),
    error = function(e) NULL
  )
}

# State-specific time origins so future `time` is on the same scale as training
state_time_origins <- dengue_oni %>%
  group_by(state_code) %>%
  summarise(min_date = min(date), .groups = "drop")

future_months <- tibble(
  date = seq.Date(from = as.Date("2026-01-01"), to = as.Date("2026-12-01"), by = "month")
) %>%
  mutate(
    year      = year(date),
    month_num = month(date),
    sin12     = sin(2 * pi * month_num / 12),
    cos12     = cos(2 * pi * month_num / 12)
  )

oni_scenarios <- tibble::tribble(
  ~scenario,          ~oni,
  "neutral",           0.0,
  "moderate_el_nino",  1.0,
  "strong_el_nino",    1.5,
  "super_el_nino",     2.0
)

future_df <- expand_grid(state_code = states, future_months, oni_scenarios) %>%
  arrange(state_code, scenario, date) %>%
  left_join(state_time_origins, by = "state_code") %>%
  mutate(time = as.numeric(date - min_date) / 30.4) %>%
  select(-min_date)


# Recursive multi-step AR forecast with NB prediction intervals.
# Lags  updated with model predictions each step so the 12-month horizon
# is self-consistent rather than using end-of-2025 values throughout
forecast_recursive <- function(fit, dat_future_sc, cases_history, oni_history) {
  theta <- fit$model$theta
  n     <- nrow(dat_future_sc)

  predictions <- numeric(n)
  pi_lower    <- numeric(n)
  pi_upper    <- numeric(n)

  # cases_history: c(3-months-ago, 2-months-ago, last-month)
  buf <- cases_history

  cb_fut <- tryCatch(
    make_cb_newdata(oni_history, dat_future_sc$oni),
    error = function(e) NULL
  )
  if (!is.null(cb_fut)) dat_future_sc[["cb_oni"]] <- cb_fut

  for (h in seq_len(n)) {
    row_h                  <- dat_future_sc[h, ]
    row_h$log_cases_lag1   <- log1p(buf[3])
    row_h$log_cases_lag2   <- log1p(buf[2])
    row_h$log_cases_lag3   <- log1p(buf[1])

    mu_h <- tryCatch(
      predict(fit$model, newdata = row_h, type = "response"),
      error = function(e) NA_real_
    )

    predictions[h] <- mu_h
    if (!is.na(mu_h) && !is.na(theta) && theta > 0) {
      pi_lower[h] <- qnbinom(0.025, mu = mu_h, size = theta)
      pi_upper[h] <- qnbinom(0.975, mu = mu_h, size = theta)
    } else {
      pi_lower[h] <- NA_real_
      pi_upper[h] <- NA_real_
    }

    buf <- c(buf[2], buf[3], ifelse(is.na(mu_h), buf[3], mu_h))
  }

  dat_future_sc %>%
    mutate(
      predicted_cases = predictions,
      pi_lower        = pi_lower,
      pi_upper        = pi_upper
    )
}

scenario_preds <- list()

for (st in states) {
  fit <- final_models[[as.character(st)]]
  if (is.null(fit)) next

  oni_history   <- tail(fit$oni_series,  MAX_LAG)
  cases_history <- tail(fit$data$cases,  3)

  for (sc in unique(future_df$scenario)) {
    dat_future_sc <- future_df %>%
      filter(state_code == st, scenario == sc) %>%
      arrange(date)

    scenario_preds[[paste(st, sc, sep = "_")]] <- tryCatch(
      forecast_recursive(fit, dat_future_sc, cases_history, oni_history),
      error = function(e) {
        dat_future_sc %>%
          mutate(predicted_cases = NA_real_, pi_lower = NA_real_, pi_upper = NA_real_)
      }
    )
  }
}

scenario_preds_df <- bind_rows(scenario_preds) %>%
  left_join(state_lookup %>% select(state_code, state_name, state_abbrev),
            by = "state_code")


# ── Scenario heatmap ───────────────────────────────────────────────────────────

scenario_heatmap <- scenario_preds_df %>%
  select(state_code, state_name, date, month_num, scenario, predicted_cases) %>%
  pivot_wider(names_from = scenario, values_from = predicted_cases) %>%
  mutate(
    pct_increase_super_vs_neutral = 100 * (super_el_nino - neutral) / neutral
  )

ggplot(
  scenario_heatmap,
  aes(
    x    = factor(month_num, labels = month.abb),
    y    = reorder(state_name, state_code),
    fill = pct_increase_super_vs_neutral
  )
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low      = "#2166ac",
    mid      = "white",
    high     = "#d6604d",
    midpoint = 0,
    na.value = "grey80",
    name     = "% change"
  ) +
  labs(
    x        = "Month",
    y        = NULL,
    title    = "Predicted dengue change under super El Niño vs. neutral",
    subtitle = "2026 scenario forecast; combined ONI + AR model"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y      = element_text(size = 8),
    panel.grid       = element_blank(),
    plot.title       = element_text(face = "bold"),
    legend.position  = "right"
  )
