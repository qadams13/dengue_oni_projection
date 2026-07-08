# ──────────────────────────────────────────────────────────────────────────────
#Author: Quinn Adams
## Adapted by: Jessica Ibiebele
#Date: July 7, 2026
#DLNM methods for dengue forecasting using ONI
# ──────────────────────────────────────────────────────────────────────────────
setwd()
library(dplyr)
library(lubridate)
library(dlnm)
library(tidyr)
library(MASS)
library(splines)
library(ggplot2)
library(purrr)
library(scoringRules)
library(ggforce)
library(zoo)

MAX_LAG <- 6

# ── Data loading ───────────────────────────────────────────────────────────────

dengue_thailand <- read.csv('Thailand_Month_Data.csv') %>%
  dplyr::select(c('Province..Admin1.',
                  'calendar_start_date',
                  'Year',
                  'dengue_total'))
oni <- read.csv("ONI.csv")%>%
  dplyr::select(!X)

# ── Data manipulation ───────────────────────────────────────────────────────────

# Create "month" column
dengue_thailand <- dengue_thailand %>%
  mutate(month = tolower(month(as.Date(calendar_start_date, format = "%m/%d/%Y"), label = TRUE, abbr = TRUE)))

# Rename columns 
dengue_thailand <- dengue_thailand %>%
  rename(c(year = Year,
           state = Province..Admin1.,
           cases = dengue_total))                                  

# Assign a number to each province
dengue_thailand <- dengue_thailand %>%
  mutate(state_code = as.integer(factor(state)))

# Merge with ONI data  
dengue_oni <- left_join(dengue_thailand, oni, by = c("year", "month"))

month_map <- c(
  jan = "01", feb = "02", mar = "03", apr = "04",
  may = "05", jun = "06", jul = "07", aug = "08",
  sept = "09", oct = "10", nov = "11", dec = "12"
)
dengue_oni$month <- month_map[dengue_oni$month]

dengue_oni <- na.omit(dengue_oni)

dengue_oni <- dengue_oni %>%
  dplyr::mutate(date = my(paste(month, year)))

# ── State lookup ───────────────────────────────────────────────────────────────

state_lookup <- tibble::tribble(
  ~state_code, ~state_abbrev, ~state_name,
  1, "AC", "AMNAT CHAROEN",
  2, "AT", "ANG THONG",
  3, "BK", "BANGKOK",
  4, "BU", "BUNGKAN",
  5, "BR", "BURIRAM",
  6, "CH", "CHACHOENGSAO",
  7, "CT", "CHAINAT",
  8, "CY", "CHAIYAPHUM",
  9, "CB", "CHANTHABURI",
  10, "CM", "CHIANG MAI",
  11, "CR", "CHIANG RAI",
  12, "CI", "CHONBURI",
  13, "CP", "CHUMPHON",
  14, "KL", "KALASIN",
  15, "KP", "KAMPAENG PHET",
  16, "KA", "KANCHANABURI",
  17, "KK", "KHON KAEN",
  18, "KR", "KRABI",
  19, "LP", "LAMPANG",
  20, "LH", "LAMPHUN",
  21, "LO", "LOEI",
  22, "LB", "LOPBURI",
  23, "MH", "MAE HONG SON",
  24, "MS", "MAHA SARAKHAM",
  25, "MU", "MUKDAHAN",
  26, "NK", "NAKHON NAYOK",
  27, "NP", "NAKHON PATHOM",
  28, "NH", "NAKHON PHANOM",
  29, "NR", "NAKHON RATCHASIMA",
  30, "NS", "NAKHON SAWAN",
  31, "NT", "NAKHON SI THAMMARAT",
  32, "NN", "NAN",
  33, "NT", "NARATHIWAT",
  34, "NB", "NONG BUA LAMPHU",
  35, "NI", "NONG KHAI",
  36, "NO", "NONTHABURI",
  37, "PT", "PATHUM THANI",
  38, "PA", "PATTANI",
  39, "PH", "PHACHINBURI",
  40, "PG", "PHANGNGA",
  41, "PL", "PHATTHALUNG",
  42, "PO", "PHAYAO",
  43, "PE", "PHETCHABUN",
  44, "PI", "PHETCHABURI",
  45, "PC", "PHICHIT",
  46, "PS", "PHITSANULOK",
  47, "PN", "PHRA NAKHON SI AYUDHYA",
  48, "PR", "PHRAE",
  49, "PK", "PHUKET",
  51, "PP", "PRACHUAP KHILIKHAN",
  52, "RA", "RANONG",
  53, "RT", "RATCHABURI",
  54, "RY", "RAYONG",
  55, "RE", "ROI ET",
  56, "SK", "SA KAEO",
  57, "SN", "SAKON NAKHON",
  58, "SP", "SAMUT PRAKARN",
  59, "SS", "SAMUT SAKHON",
  60, "SM", "SAMUT SONGKHAM",
  61, "SR", "SARABURI",
  62, "ST", "SATUN",
  63, "SI", "SI SAKET",
  64, "SB", "SINGBURI",
  65, "SL", "SONGKHLA",
  66, "SO", "SUKHOTHAI",
  67, "SH", "SUPHANBURI",
  68, "SA", "SURAT THANI",
  69, "SU", "SURIN",
  70, "TK", "TAK",
  71, "TD", "TRAD",
  72, "TG", "TRANG",
  73, "UB", "UBON RATCHATHANI",
  74, "UD", "UDON THANI",
  75, "UT", "UTHAI THANI",
  76, "UR", "UTTARADIT",
  77, "YA", "YALA",
  78, "YS", "YASOTHON"
)
state_lookup$state <- as.character(state_lookup$state_code)


# ── Extract dengue and ONI series ──────────────────────────────────────────────

# Use state_name from state_lookup (canonical, accented) rather than the CSV,
# which has inconsistent/unaccented names that create duplicate facet panels.
dengue_long <- dengue_oni %>%
  filter(!is.na(date), !is.na(cases)) %>%
  dplyr::select(state_code, date, cases) %>%
  left_join(state_lookup %>% dplyr::select(state_code, state_name), by = "state_code")

oni_long <- dengue_oni %>%
  filter(!is.na(date), !is.na(oni)) %>%
  arrange(date) %>%
  dplyr::select(date, oni) %>%
  distinct()

# ── Remove seasonality then smooth — matching ONI construction ────────────────
# ONI = 3-month centered mean of Nino3.4 *anomalies* (anomaly first, then smooth).
# We apply the same two-step operation to dengue cases:
#   1. Subtract the long-term monthly climatology (removes seasonal cycle)
#   2. Apply 3-month centered rolling mean (matches ONI temporal smoothing)

dengue_clim <- dengue_long %>%
  mutate(month_num = month(date)) %>%
  group_by(state_code, month_num) %>%
  summarise(clim_cases = mean(cases, na.rm = TRUE), .groups = "drop")

dengue_smooth <- dengue_long %>%
  mutate(month_num = month(date)) %>%
  left_join(dengue_clim, by = c("state_code", "month_num")) %>%
  mutate(cases_anom = cases - clim_cases) %>%
  arrange(state_code, date) %>%
  group_by(state_code) %>%
  mutate(
    cases_anom_smooth = rollmean(cases_anom, k = 3, fill = NA, align = "center")
  ) %>%
  ungroup()

dengue_smooth_oni <- dengue_smooth %>%
  left_join(oni_long, by = "date") %>%
  mutate(
    year           = year(date),
    time           = as.numeric(date - min(date)) / 30.4
  )

# dengue_oni <- dengue_oni %>%
#   arrange(state_code, date) %>%
#   group_by(state_code) %>%
#   mutate(
#     month_num      = month(date),
#     year           = year(date),
#     time           = as.numeric(date - min(date)) / 30.4,
#     log_cases_lag1 = log1p(lag(cases, 1)), # removing for now
#     log_cases_lag2 = log1p(lag(cases, 2)), # removing for now
#     log_cases_lag3 = log1p(lag(cases, 3)), # removing for now
#     sin12          = sin(2 * pi * month_num / 12),
#     cos12          = cos(2 * pi * month_num / 12)
#   ) %>%
#   ungroup()

# ── DLNM association analysis ──────────────────────────────────────────────────

fit_state_dlnm <- function(dat, max_lag = MAX_LAG) {

  dat <- dat %>% arrange(date)

  cb_oni <- crossbasis(
    dat$oni,
    lag    = max_lag,
    argvar = list(fun = "ns", df = 2),
    arglag = list(fun = "ns", df = 3)
  )

  # n_complete <- sum(complete.cases(cb_oni, dat[c("cases", "sin12", "cos12")]))
  # if (n_complete < max_lag + 20) stop("too few complete rows: ", n_complete)
  # 
  # model <- glm.nb(
  #   cases ~ cb_oni + ns(time, df = 4) + sin12 + cos12,
  #   data    = dat,
  #   control = glm.control(maxit = 100)
  # )
  
  
  model <- glm(                                     # changed from glm.nb to glm due to use of case anomaly variable
    cases_anom_smooth ~ cb_oni + ns(time, df = 4),
    data    = dat,
    family = gaussian()
  )

  pred <- crosspred(cb_oni, model, cen = 0, by = 0.1)

  list(model = model, cb = cb_oni, pred = pred, data = dat)
}

# group_split orders by state_code; sort() ensures setNames aligns correctly
state_models <- dengue_smooth_oni %>%
  group_split(state_code) %>%
  setNames(sort(unique(dengue_smooth_oni$state_code))) %>%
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
extract_effect <- function(x, state_code) {
  pred <- x$pred
  data.frame(
    state    = state_code,
    oni      = as.numeric(names(pred$allfit)), # changed code away from RR since no longer using glm.nb 
    effect   = pred$allfit,
    eff_low  = pred$alllow,
    eff_high = pred$allhigh
  )
}

effect_curves <- bind_rows(
  Map(extract_effect,
      Filter(Negate(is.null), state_models),
      names(Filter(Negate(is.null), state_models)))
) %>%
  left_join(state_lookup, by = "state")

# With 77 states and 10 per page 
n_per_page <- 10
n_states   <- length(unique(effect_curves$state_name))
n_pages    <- ceiling(n_states / n_per_page)

for (i in seq_len(n_pages)) {
  
  p <- effect_curves %>%
    filter(!is.na(oni), !is.na(effect), !is.na(eff_low), !is.na(eff_high)) %>%
    ggplot(aes(x = oni, y = effect)) +
    geom_ribbon(aes(ymin = eff_low, ymax = eff_high), fill = "#9ecae1", alpha = 0.45) +
    geom_line(color = "#08519c", linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.3) +
    facet_wrap_paginate(~ state_name, ncol = 5, nrow = 2, scales = "free_y", page = i) +
    labs(
      x        = "Oceanic Niño Index",
      y        = "Cumulative anomaly in smoothed cases",
      title    = paste0("State-specific ONI–dengue anomaly curves (", i, "/", n_pages, ")"),
      subtitle = "Cumulative association across lag 0–6 months"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      strip.text       = element_text(face = "bold", size = 8),
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold")
    )
  
  print(p)
  # Save each page
  ggsave(paste0("effect_curves_page_", i, ".png"), p, width = 10, height = 5, dpi = 300)
}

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
                 # combined = cases ~ cb_oni + ns(time, df = 4) + 
                 #   log_cases_lag1 + log_cases_lag2 + log_cases_lag3,
                 # ar_only  = cases ~ ns(time, df = 4) + 
                 #   log_cases_lag1 + log_cases_lag2 + log_cases_lag3,
                 oni_only = cases_anom_smooth ~ cb_oni + ns(time, df = 4), # cases will become case anomalies 
                 seasonal_null = cases_anom_smooth ~ ns(time, df = 4), 
                 stop("Unknown model_type: ", model_type)
  )

  model <- glm(form, data = dat, family = gaussian())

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
make_cb_newdata <- function(fit, oni_history, oni_new, max_lag = MAX_LAG) {
  oni_full <- c(oni_history, oni_new)
  cb_full  <- crossbasis(
    oni_full,
    lag    = max_lag,
    argvar = attr(fit$cb_oni, "argvar"), # NS is the default
    arglag = attr(fit$cb_oni, "arglag")
    # argvar = list(fun = "ns", df = 2),
    # arglag = list(fun = "ns", df = 3)
  )
  cb_full[(length(oni_history) + 1):length(oni_full), , drop = FALSE]
}

# ── Hindcast (single fit, no expanding window ──────────────────────────────────

states        <- sort(unique(dengue_smooth_oni$state_code))
model_types   <- c("oni_only", "seasonal_null")
oni_models    <- c("oni_only")

train_years <- 2014:2019
test_years <- 2020:2022

all_results <- list()

for (st in states) {

  dat_state <- dengue_smooth_oni %>% filter(state_code == st) %>% arrange(date)
  
  train <- dat_state %>% filter(year %in% train_years)
  test  <- dat_state %>% filter(year %in% test_years)

  if (nrow(train) < 60 || nrow(test) == 0) next

    for (mt in model_types) {

      # fit <- tryCatch(
      #   fit_state_forecast_model(train, max_lag = MAX_LAG, model_type = mt),
      #   error = function(e) NULL
      # )
      fit <- tryCatch(
        fit_state_forecast_model(train, max_lag = MAX_LAG, model_type = mt),
        error = function(e) {
          message("State ", st, " / ", mt, " failed: ", conditionMessage(e))
          NULL
        }
      )
      if (is.null(fit)) next

      test_pred <- test

      if (mt %in% oni_models) {
        # Reconstruct crossbasis using the lag-history from the end of training
        # so each test row has the correct ONI lag matrix
        oni_history <- tail(fit$oni_series, MAX_LAG)
        cb_test <- tryCatch(
          make_cb_newdata(fit, oni_history, test$oni, MAX_LAG),
          error = function(e) NULL
        )
        if (is.null(cb_test)) next
        test_pred[["cb_oni"]] <- cb_test
      }

      preds <- tryCatch(
        predict(fit$model, newdata = test_pred, type = "response"),
        error = function(e) rep(NA_real_, nrow(test))
      )

      all_results[[paste(st, mt, sep = "_")]] <- test %>%
        mutate(
          predicted     = preds,
          model_type    = mt
        )
    
  }
}

results_df <- bind_rows(all_results)


# ── Skill metrics ──────────────────────────────────────────────────────────────
## Updated to reflect glm rather than negative binomial 

null_mae <- results_df %>%
  filter(model_type == "seasonal_null", !is.na(predicted), !is.na(cases_anom_smooth)) %>%
  summarise(mae = mean(abs(cases_anom_smooth - predicted), na.rm = TRUE)) %>%
  pull(mae)

skill_overall <- results_df %>%
  filter(!is.na(predicted), !is.na(cases_anom_smooth)) %>%
  group_by(model_type) %>%
  summarise(
    n           = n(),
    mae         = mean(abs(cases_anom_smooth - predicted), na.rm = TRUE),
    rmse        = sqrt(mean((cases_anom_smooth - predicted)^2, na.rm = TRUE)),
    cor         = cor(cases_anom_smooth, predicted, use = "complete.obs"),
    skill_score = 1 - mae / null_mae,
    .groups     = "drop"
  )

skill_overall

skill_state <- results_df %>%
  filter(!is.na(predicted), !is.na(cases_anom_smooth)) %>%
  group_by(state_code, model_type) %>%
  summarise(
    n    = n(),
    mae  = mean(abs(cases_anom_smooth - predicted), na.rm = TRUE),
    rmse = sqrt(mean((cases_anom_smooth - predicted)^2, na.rm = TRUE)),
    cor  = cor(cases_anom_smooth, predicted, use = "complete.obs"),
    .groups = "drop"
  ) %>%
  left_join(state_lookup %>% dplyr::select(state_code, state_name), by = "state_code")

skill_state
write_xlsx(skill_state, "thailand_skill_state.xlsx")


# Observed vs predicted
# Determine number of pages needed (10 per page = 2 rows x 5 cols)
n_per_page <- 10
n_states   <- length(unique(results_df$state_name))
n_pages    <- ceiling(n_states / n_per_page)

for (i in seq_len(n_pages)) {
  
  p <- results_df %>%
    filter(model_type == "oni_only") %>%
    ggplot(aes(x = date)) +
    geom_line(aes(y = cases_anom_smooth), color = "black") +
    geom_line(aes(y = predicted), color = "#08519c") +
    facet_wrap_paginate(~ state_name, ncol = 5, nrow = 2, scales = "free_y",
                        page = i) +
    labs(
      x        = NULL,
      y        = "Anomaly in smoothed dengue cases",
      title    = paste0("Dengue hindcasts (", i, "/", n_pages, ")"),
      subtitle = "Black = observed; blue = ONI-only model"
    ) +
    theme_minimal()
  
  print(p)
  
  # Save each page
  ggsave(paste0("dengue_hindcasts_page_", i, ".png"), p, width = 10, height = 5, dpi = 300)
}


# ── Outbreak threshold evaluation ──────────────────────────────────────────────

thresholds <- dengue_smooth_oni %>%
  group_by(state_code, month_num) %>%
  summarise(
    p75_anom = quantile(cases_anom_smooth, 0.75, na.rm = TRUE),
    p90_anom = quantile(cases_anom_smooth, 0.90, na.rm = TRUE),
    .groups   = "drop"
  )

results_df <- results_df %>%
  left_join(thresholds, by = c("state_code", "month_num")) %>%
  mutate(
    obs_above_p75  = cases_anom_smooth > p75_anom,
    pred_above_p75 = predicted > p75_anom,
    obs_above_p90  = cases_anom_smooth > p90_anom,
    pred_above_p90 = predicted > p90_anom
  )

outbreak_skill <- results_df %>%
  filter(model_type == "oni_only", !is.na(predicted)) %>%
  summarise(
    sensitivity_p75 = mean(pred_above_p75[obs_above_p75],   na.rm = TRUE),
    specificity_p75 = mean(!pred_above_p75[!obs_above_p75], na.rm = TRUE),
    sensitivity_p90 = mean(pred_above_p90[obs_above_p90],   na.rm = TRUE),
    specificity_p90 = mean(!pred_above_p90[!obs_above_p90], na.rm = TRUE)
  )

outbreak_skill


# ── Scenario forecast ──────────────────────────────────────────────────────────

best_model_type <- "oni_only"

final_models <- list()
for (st in states) {
  dat_state <- dengue_smooth_oni %>% filter(state_code == st) %>% arrange(date)
  final_models[[as.character(st)]] <- tryCatch(
    fit_state_forecast_model(dat_state, max_lag = MAX_LAG, model_type = best_model_type),
    error = function(e) NULL
  )
}

# State-specific time origins so future `time` is on the same scale as training
state_time_origins <- dengue_smooth_oni %>%
  group_by(state_code) %>%
  summarise(min_date = min(date), .groups = "drop")

future_months <- tibble(
  date = seq.Date(from = as.Date("2026-01-01"), to = as.Date("2026-12-01"), by = "month")
) %>%
  mutate(
    year      = year(date),
    month_num = month(date),
    # sin12     = sin(2 * pi * month_num / 12), # remove? 
    # cos12     = cos(2 * pi * month_num / 12)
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
  dplyr::select(-min_date)


# Non-recursive forecast with Gaussian prediction intervals.
# oni_only model has no AR/lag-of-outcome terms, so each future month's
# prediction depends only on that month's ONI scenario + time trend —
# no carrying forward a case-count buffer between steps.
forecast_scenario <- function(fit, dat_future_sc, oni_history) {
  cb_fut <- tryCatch(
    make_cb_newdata(fit, oni_history, dat_future_sc$oni),
    error = function(e) NULL
  )
  if (is.null(cb_fut)) {
    return(
      dat_future_sc %>%
        mutate(predicted_anom = NA_real_, pi_lower = NA_real_, pi_upper = NA_real_)
    )
  }
  
  dat_future_sc[["cb_oni"]] <- cb_fut
  
  pred <- tryCatch(
    predict(fit$model, newdata = dat_future_sc, type = "response", se.fit = TRUE),
    error = function(e) NULL
  )
  
  if (is.null(pred)) {
    return(
      dat_future_sc %>%
        mutate(predicted_anom = NA_real_, pi_lower = NA_real_, pi_upper = NA_real_)
    )
  }

  # 95% prediction interval, accounting for both parameter uncertainty (se.fit)
  # and residual variance (residual SD of the fitted model)
  resid_sd  <- sqrt(summary(fit$model)$dispersion)
  total_se  <- sqrt(pred$se.fit^2 + resid_sd^2)
  
  dat_future_sc %>%
    mutate(
      predicted_anom = pred$fit,
      pi_lower       = pred$fit - 1.96 * total_se,
      pi_upper       = pred$fit + 1.96 * total_se
    )
}

scenario_preds <- list()
for (st in states) {
  fit <- final_models[[as.character(st)]]
  if (is.null(fit)) next
  
  oni_history <- tail(fit$oni_series, MAX_LAG)
  
  for (sc in unique(future_df$scenario)) {
    dat_future_sc <- future_df %>%
      filter(state_code == st, scenario == sc) %>%
      arrange(date)
    
    scenario_preds[[paste(st, sc, sep = "_")]] <- tryCatch(
      forecast_scenario(fit, dat_future_sc, oni_history),
      error = function(e) {
        dat_future_sc %>%
          mutate(predicted_anom = NA_real_, pi_lower = NA_real_, pi_upper = NA_real_)
      }
    )
  }
}

scenario_preds_df <- bind_rows(scenario_preds) %>%
  left_join(state_lookup %>% dplyr::select(state_code, state_name, state_abbrev),
            by = "state_code")

# ── Scenario heatmap ───────────────────────────────────────────────────────────

scenario_heatmap <- scenario_preds_df %>%
  dplyr::select(state_code, state_name, date, month_num, scenario, predicted_anom) %>%
  pivot_wider(names_from = scenario, values_from = predicted_anom) %>%
  mutate(
    diff_super_vs_neutral = super_el_nino - neutral
  )

h <- ggplot(
  scenario_heatmap,
  aes(
    x    = factor(month_num, labels = month.abb),
    y    = reorder(state_name, state_code),
    fill = diff_super_vs_neutral
  )
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low      = "#2166ac",
    mid      = "white",
    high     = "#d6604d",
    midpoint = 0,
    na.value = "grey80",
    name     = "Anomaly\ndifference"
  ) +
  labs(
    x        = "Month",
    y        = NULL,
    title    = "Predicted dengue anomaly: super El Niño vs. neutral",
    subtitle = "2026 scenario forecast; ONI-only model",
    caption  = "Values reflect difference in smoothed case anomaly, not % change in raw cases"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y      = element_text(size = 8),
    panel.grid       = element_blank(),
    plot.title       = element_text(face = "bold"),
    legend.position  = "right"
  )

ggsave("dengue_anom_preds_thailand.png", h, width = 5, height = 10, dpi = 300)
