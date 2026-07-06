library(dplyr)
library(lubridate)
library(xgboost)
library(zoo)
library(ggplot2)

# ── Data loading ───────────────────────────────────────────────────────────────

dengue <- read.csv(paste0(dir, "Monthly_Dengue_Brazil_States.csv")) %>%
  dplyr::select(!X)

oni <- read.csv(paste0(dir, "ONI.csv"))

dengue_oni <- left_join(dengue, oni, by = c("year", "month"))

month_map <- c(
  jan = "01", feb = "02", mar = "03", apr = "04",
  may = "05", jun = "06", jul = "07", aug = "08",
  sept = "09", oct = "10", nov = "11", dec = "12"
)

dengue_oni$month <- month_map[dengue_oni$month]

dengue_oni <- dengue_oni %>%
  dplyr::mutate(date = my(paste(month, year)))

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

# ── Extract dengue and ONI series ──────────────────────────────────────────────

# Use state_name from state_lookup (canonical, accented) rather than the CSV,
# which has inconsistent/unaccented names that create duplicate facet panels.
dengue_long <- dengue_oni %>%
  filter(!is.na(date), !is.na(cases)) %>%
  select(state_code, date, cases) %>%
  left_join(state_lookup %>% select(state_code, state_name), by = "state_code")

oni_long <- dengue_oni %>%
  filter(!is.na(date), !is.na(oni)) %>%
  arrange(date) %>%
  select(date, oni) %>%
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

# ── Join and build model features ──────────────────────────────────────────────

# Build a date-keyed ONI table for easy lag lookups
oni_lookup <- oni_long %>% rename(lag_date = date, oni_lag = oni)

add_oni_lag <- function(df, k) {
  df %>%
    mutate(lag_date = date %m-% months(k)) %>%
    left_join(oni_lookup, by = "lag_date") %>%
    rename(!!paste0("oni_lag", k) := oni_lag) %>%
    select(-lag_date)
}

dat <- dengue_smooth %>%
  left_join(oni_long, by = "date") %>%
  rename(oni_current = oni) %>%
  arrange(state_code, date) %>%
  group_by(state_code) %>%
  mutate(
    month_num = month(date),
    year_num  = year(date),
    time      = as.numeric(date - min(date)) / 30.4
  ) %>%
  ungroup()

# Add lagged ONI values at lags 1–6 via date arithmetic rather than dplyr::lag,
# so the lag values are correct for both the training set and future rows.
for (k in 1:12) dat <- add_oni_lag(dat, k)


# ── Lag selection: cross-correlation between smoothed anomalies and lagged ONI ──

lag_cors <- dat %>%
  filter(!is.na(cases_anom_smooth)) %>%
  group_by(state_code) %>%
  summarise(
    across(
      paste0("oni_lag", 1:12),
      ~ cor(.x, cases_anom_smooth, use = "complete.obs"),
      .names = "cor_{.col}"
    ),
    .groups = "drop"
  ) %>%
  left_join(state_lookup %>% select(state_code, state_name), by = "state_code")

# Which lag has the strongest correlation (by absolute value) per state
best_lag <- lag_cors %>%
  pivot_longer(starts_with("cor_oni_lag"), names_to = "lag", values_to = "cor") %>%
  mutate(lag = as.integer(gsub("cor_oni_lag", "", lag))) %>%
  group_by(state_code) %>%
  slice_max(abs(cor), n = 1) %>%
  ungroup()

message("Median best lag: ", median(best_lag$lag),
        " | Most common: ", names(sort(table(best_lag$lag), decreasing = TRUE))[1])
print(best_lag %>% select(state_code, state_name, lag, cor) %>% arrange(state_code))

# Use each state's best-correlation lag rather than a single global lag
best_lag_map <- best_lag %>% select(state_code, best_lag = lag)

dat <- dat %>%
  left_join(best_lag_map, by = "state_code") %>%
  mutate(oni_pred = case_when(
    best_lag ==  1 ~ oni_lag1,
    best_lag ==  2 ~ oni_lag2,
    best_lag ==  3 ~ oni_lag3,
    best_lag ==  4 ~ oni_lag4,
    best_lag ==  5 ~ oni_lag5,
    best_lag ==  6 ~ oni_lag6,
    best_lag ==  7 ~ oni_lag7,
    best_lag ==  8 ~ oni_lag8,
    best_lag ==  9 ~ oni_lag9,
    best_lag == 10 ~ oni_lag10,
    best_lag == 11 ~ oni_lag11,
    best_lag == 12 ~ oni_lag12
  ))


# ── Two-step detrending ────────────────────────────────────────────────────────
# Step 1 (done above): subtract monthly climatology → cases_anom_smooth
# Step 2: fit a linear time trend per state and subtract it → cases_anom_detrended
# This separates the long-run trajectory from the ENSO signal so ONI drives the
# model rather than competing with a trend coefficient.
# The trend is stored and added back explicitly at forecast time.

trend_models <- dat %>%
  filter(!is.na(cases_anom_smooth), !is.na(time)) %>%
  group_by(state_code) %>%
  group_map(~ lm(cases_anom_smooth ~ time, data = .x)) %>%
  setNames(sort(unique(dat$state_code[!is.na(dat$cases_anom_smooth) & !is.na(dat$time)])))

dat <- dat %>%
  arrange(state_code, date) %>%
  group_by(state_code) %>%
  group_modify(function(d, k) {
    m <- trend_models[[as.character(k$state_code)]]
    if (is.null(m)) return(d %>% mutate(trend_fitted = NA_real_, cases_anom_detrended = NA_real_))
    d %>% mutate(
      trend_fitted         = predict(m, newdata = d),
      cases_anom_detrended = cases_anom_smooth - trend_fitted
    )
  }) %>%
  ungroup()


# ── XGBoost expanding-window forecast ─────────────────────────────────────────
# Features: ONI at the state-specific best lag + calendar month.
# Time trend is removed via detrending above so it doesn't compete with ONI.

features <- c("oni_pred", "oni_current", "month_num")

HINDCAST_START   <- 2019
states <- sort(unique(dat$state_code))

# With only 2 features (oni_pred, time), parameter tuning adds noise rather than
# signal — selecting on a single holdout year is unreliable and depth > 2 just
# repeats splits on the same variables. Fixed sensible defaults work better here.
XGB_PARAMS <- list(
  objective        = "reg:squarederror",
  eta              = 0.1,
  max_depth        = 2,
  min_child_weight = 3,
  subsample        = 0.8,
  nthread          = 1
)
XGB_NROUNDS <- 100

fit_xgb <- function(train_df) {
  xgb.train(
    params  = XGB_PARAMS,
    data    = xgb.DMatrix(as.matrix(train_df[, features]),
                          label = train_df$cases_anom_detrended),
    nrounds = XGB_NROUNDS,
    verbose = 0
  )
}

xgb_predict <- function(model, newdata_mat) {
  predict(model, xgb.DMatrix(as.matrix(newdata_mat)))
}

# Expanding window hindcast: train on all years < yr, predict yr
hindcast_df <- lapply(states, function(st) {
  dat_st <- dat %>%
    filter(state_code == st, !is.na(cases_anom_detrended), !is.na(oni_pred))

  test_yrs <- sort(unique(dat_st$year_num))
  test_yrs <- test_yrs[test_yrs >= HINDCAST_START]

  lapply(test_yrs, function(yr) {
    train <- dat_st %>% filter(year_num < yr)
    test  <- dat_st %>% filter(year_num == yr)
    if (nrow(train) < 24 || nrow(test) == 0) return(NULL)

    model <- tryCatch(fit_xgb(train), error = function(e) NULL)
    if (is.null(model)) return(NULL)

    preds <- xgb_predict(model, test[, features])
    test %>% mutate(
      anom_predicted = preds,
      predicted      = pmax(0, clim_cases + trend_fitted + anom_predicted)
    )
  }) %>% bind_rows()
}) %>% bind_rows()

message(n_distinct(hindcast_df$state_code), " / ", length(states),
        " states have hindcast results")


# ── Out-of-sample sigma from hindcast residuals ────────────────────────────────
# XGBoost fits training data closely so in-sample residuals underestimate true
# forecast error. Use hindcast residuals (genuinely held-out years) instead.

hindcast_sigma <- hindcast_df %>%
  filter(!is.na(cases_anom_detrended), !is.na(anom_predicted)) %>%
  group_by(state_code) %>%
  summarise(sigma = sd(cases_anom_detrended - anom_predicted, na.rm = TRUE),
            .groups = "drop")

# ── Build future prediction frame ──────────────────────────────────────────────
# Only need month_num and oni_pred — no back-transformation so no clim or trend.

future_dates <- seq.Date(as.Date("2026-03-01"), as.Date("2026-12-01"), by = "month")

future_df <- expand_grid(state_code = states, date = future_dates) %>%
  left_join(best_lag_map, by = "state_code") %>%
  mutate(
    month_num = month(date),
    year_num  = year(date),
    lag_date  = date %m-% months(best_lag)
  ) %>%
  left_join(oni_lookup, by = "lag_date") %>%
  rename(oni_pred = oni_lag) %>%
  left_join(oni_long %>% rename(oni_current = oni), by = "date") %>%
  select(-lag_date)


# ── 2026 ONI-signal forecast ───────────────────────────────────────────────────
# Output is the predicted detrended anomaly — the ONI-driven component only.
# Positive = ONI pushing cases above the seasonal+trend baseline; negative = below.

forecast_df <- lapply(states, function(st) {
  train <- dat %>%
    filter(state_code == st, !is.na(cases_anom_detrended), !is.na(oni_pred))
  if (nrow(train) < 24) return(NULL)

  model <- tryCatch(fit_xgb(train), error = function(e) NULL)
  if (is.null(model)) return(NULL)

  sigma <- hindcast_sigma$sigma[hindcast_sigma$state_code == st]
  if (length(sigma) == 0 || is.na(sigma)) sigma <- NA_real_

  fut   <- future_df %>% filter(state_code == st)
  preds <- xgb_predict(model, fut[, features])

  fut %>% mutate(anom_predicted = preds, sigma = sigma)
}) %>%
  bind_rows() %>%
  left_join(state_lookup %>% select(state_code, state_name, state_abbrev),
            by = "state_code")


# ── Skill summary — evaluated on held-out expanding-window predictions ─────────

skill_xgb <- hindcast_df %>%
  group_by(state_code, state_name) %>%
  summarise(
    n    = n(),
    cor  = cor(cases_anom_detrended, anom_predicted, use = "complete.obs"),
    mae  = mean(abs(cases_anom_detrended - anom_predicted), na.rm = TRUE),
    rmse = sqrt(mean((cases_anom_detrended - anom_predicted)^2, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(model = "XGBoost") %>%
  arrange(desc(cor))

print(skill_xgb, n = 30)


# ── Linear model — expanding-window hindcast + 2026 forecast ──────────────────
# Simple benchmark: lm(cases_anom_smooth ~ oni_pred + time) per state.
# month_num excluded — deseasonalization should handle the seasonal cycle,
# and a linear month effect is less flexible than XGBoost's tree splits.

lm_hindcast_df <- lapply(states, function(st) {
  dat_st <- dat %>%
    filter(state_code == st, !is.na(cases_anom_detrended), !is.na(oni_pred))

  test_yrs <- sort(unique(dat_st$year_num))
  test_yrs <- test_yrs[test_yrs >= HINDCAST_START]

  lapply(test_yrs, function(yr) {
    train <- dat_st %>% filter(year_num < yr)
    test  <- dat_st %>% filter(year_num == yr)
    if (nrow(train) < 24 || nrow(test) == 0) return(NULL)

    m <- tryCatch(
      lm(cases_anom_detrended ~ oni_pred, data = train),
      error = function(e) NULL
    )
    if (is.null(m)) return(NULL)

    preds <- predict(m, newdata = test)
    test %>% mutate(
      anom_predicted = preds,
      predicted      = pmax(0, clim_cases + trend_fitted + anom_predicted)
    )
  }) %>% bind_rows()
}) %>% bind_rows()

skill_lm <- lm_hindcast_df %>%
  group_by(state_code, state_name) %>%
  summarise(
    n    = n(),
    cor  = cor(cases_anom_detrended, anom_predicted, use = "complete.obs"),
    mae  = mean(abs(cases_anom_detrended - anom_predicted), na.rm = TRUE),
    rmse = sqrt(mean((cases_anom_detrended - anom_predicted)^2, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(model = "Linear") %>%
  arrange(desc(cor))

print(skill_lm, n = 30)

# Side-by-side comparison
skill_compare <- bind_rows(skill_xgb, skill_lm) %>%
  select(state_name, model, cor, mae, rmse) %>%
  tidyr::pivot_wider(names_from = model,
                     values_from = c(cor, mae, rmse),
                     names_glue = "{model}_{.value}") %>%
  mutate(cor_diff  = XGBoost_cor  - Linear_cor,
         rmse_diff = XGBoost_rmse - Linear_rmse) %>%
  arrange(desc(cor_diff))

print(skill_compare, n = 30)

# LM sigma from hindcast residuals
lm_hindcast_sigma <- lm_hindcast_df %>%
  filter(!is.na(cases_anom_detrended), !is.na(anom_predicted)) %>%
  group_by(state_code) %>%
  summarise(sigma = sd(cases_anom_detrended - anom_predicted, na.rm = TRUE),
            .groups = "drop")

# LM 2026 forecast
lm_forecast_df <- lapply(states, function(st) {
  train <- dat %>%
    filter(state_code == st, !is.na(cases_anom_detrended), !is.na(oni_pred))
  if (nrow(train) < 24) return(NULL)

  m <- tryCatch(lm(cases_anom_detrended ~ oni_pred, data = train),
                error = function(e) NULL)
  if (is.null(m)) return(NULL)

  sigma <- lm_hindcast_sigma$sigma[lm_hindcast_sigma$state_code == st]
  if (length(sigma) == 0 || is.na(sigma)) sigma <- NA_real_

  fut   <- future_df %>% filter(state_code == st)
  preds <- predict(m, newdata = fut)

  fut %>% mutate(anom_predicted = preds, sigma = sigma)
}) %>%
  bind_rows() %>%
  left_join(state_lookup %>% select(state_code, state_name, state_abbrev),
            by = "state_code")



# ── Plots ──────────────────────────────────────────────────────────────────────

# Hindcast validation: observed detrended anomaly vs expanding-window predictions
ggplot() +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_line(
    data  = dat %>% filter(!is.na(cases_anom_detrended)),
    aes(x = date, y = cases_anom_detrended),
    color = "grey40", linewidth = 0.45
  ) +
  geom_line(
    data  = hindcast_df,
    aes(x = date, y = anom_predicted),
    color = "#2c7bb6", linewidth = 0.5, linetype = "dashed"
  ) +
  facet_wrap(~ state_name, scales = "free_y", ncol = 6) +
  labs(
    x        = NULL,
    y        = "Detrended dengue anomaly",
    title    = "Hindcast validation — XGBoost (ONI-driven)",
    subtitle = "Grey = observed detrended anomaly; dashed blue = expanding-window hindcast"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text       = element_text(face = "bold", size = 7),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold")
  )


# ── Helper: build anomaly heatmap from any forecast data frame ─────────────────
# "Near normal" defined as |predicted ONI anomaly| < 0.5 * out-of-sample sigma.
# If the predicted ONI effect is smaller than half the typical forecast error,
# we can't confidently say it's pushing cases in either direction.

make_anom_heatmap <- function(df, title_str) {
  df %>%
    filter(!is.na(anom_predicted), !is.na(sigma)) %>%
    mutate(
      month_label = factor(month.abb[month_num], levels = month.abb),
      threshold   = 0.5 * sigma,
      direction   = case_when(
        anom_predicted >  threshold ~ "Above normal",
        anom_predicted < -threshold ~ "Below normal",
        TRUE                        ~ "Near normal"
      ),
      direction = factor(direction, levels = c("Above normal", "Near normal", "Below normal")),
      prob = case_when(
        direction == "Above normal" ~ 1 - pnorm( threshold, anom_predicted, sigma),
        direction == "Below normal" ~     pnorm(-threshold, anom_predicted, sigma),
        direction == "Near normal"  ~ pnorm(threshold, anom_predicted, sigma) -
                                      pnorm(-threshold, anom_predicted, sigma)
      ),
      prob_label  = paste0(round(prob * 100), "%"),
      label_color = ifelse(direction == "Near normal", "grey30", "white")
    ) %>%
    ggplot(aes(x = month_label, y = reorder(state_name, desc(state_code)), fill = direction)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = prob_label, color = label_color), size = 2.6, fontface = "bold") +
    scale_fill_manual(
      values = c("Above normal" = "#d6604d", "Near normal" = "white", "Below normal" = "#2166ac"),
      name   = NULL
    ) +
    scale_color_identity() +
    labs(
      x        = "Month",
      y        = NULL,
      title    = title_str,
      subtitle = "ONI-driven signal only; prob. of predicted category (threshold = ±0.5σ)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y     = element_text(size = 8),
      panel.grid      = element_blank(),
      plot.title      = element_text(face = "bold"),
      legend.position = "right"
    )
}

make_anom_heatmap(forecast_df,    "ML model: forecast dengue anomaly by state 2026")
make_anom_heatmap(lm_forecast_df, "Linear model: forecasted dengue anomaly by state")


# ── Feature importance: ONI vs case lags per state ────────────────────────────
# XGBoost gain = total reduction in loss attributable to each feature across all
# splits. Grouped into ONI, case lags (AR), and other (month, time trend).
# States where case lags dominate are epidemically driven — current trajectory
# matters more than ENSO. States where ONI dominates are climate-sensitive.

importance_df <- lapply(states, function(st) {
  train <- dat %>%
    filter(state_code == st, !is.na(cases_anom_detrended), !is.na(oni_pred))
  if (nrow(train) < 24) return(NULL)

  model <- tryCatch(fit_xgb(train), error = function(e) NULL)
  if (is.null(model)) return(NULL)

  xgb.importance(feature_names = features, model = model) %>%
    as.data.frame() %>%
    mutate(state_code = st)
}) %>%
  bind_rows() %>%
  mutate(
    feature_group = case_when(
      Feature == "oni_pred" ~ "ONI",
      TRUE                  ~ "Other"
    )
  ) %>%
  group_by(state_code, feature_group) %>%
  summarise(gain = sum(Gain), .groups = "drop") %>%
  group_by(state_code) %>%
  mutate(pct = gain / sum(gain)) %>%
  ungroup() %>%
  left_join(state_lookup %>% select(state_code, state_name), by = "state_code")

oni_order <- importance_df %>%
  filter(feature_group == "ONI") %>%
  arrange(pct) %>%
  pull(state_name)

importance_df %>%
  mutate(
    state_name    = factor(state_name, levels = oni_order),
    feature_group = factor(feature_group, levels = c("ONI", "Case lags", "Other"))
  ) %>%
  ggplot(aes(x = pct, y = state_name, fill = feature_group)) +
  geom_col(width = 0.7) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(
    values = c("ONI" = "#2166ac", "Other" = "grey75"),
    name   = NULL
  ) +
  labs(
    x        = "Share of predictive gain",
    y        = NULL,
    title    = "Feature importance",
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title       = element_text(face = "bold"),
    legend.position  = "bottom"
  )


# Lag correlation heatmap — circle marks the lag selected per state
lag_cors %>%
  pivot_longer(starts_with("cor_oni_lag"), names_to = "lag", values_to = "cor") %>%
  mutate(lag = as.integer(gsub("cor_oni_lag", "", lag))) %>%
  left_join(best_lag_map, by = "state_code") %>%
  ggplot(aes(x = factor(lag), y = reorder(state_name, state_code), fill = cor)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_point(
    data  = ~ filter(.x, lag == best_lag),
    shape = 21, size = 2.5, color = "black", fill = NA, stroke = 1
  ) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#d6604d",
                       midpoint = 0, name = "Correlation") +
  labs(
    x        = "ONI lag (months)",
    y        = NULL,
    title    = "ONI–dengue anomaly correlation by lag and state",
    subtitle = "Circle = lag selected for each state"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.y      = element_text(size = 8),
    panel.grid       = element_blank(),
    plot.title       = element_text(face = "bold")
  )

dat_piaui <- dat %>%
  subset(state_code == "22") 

dat_piaui <- dat_piaui[order(dat_piaui$date), ]

plot(dat_piaui$date, dat_piaui$cases_anom_smooth/1000)
lines(dat_piaui$date, dat_piaui$oni_current, col = "red")
abline(h=0)

dat_maranhao <- dat %>%
  subset(state_code == "21") 

dat_maranhao <- dat_maranhao[order(dat_maranhao$date), ]

plot(dat_maranhao$date, dat_maranhao$cases_anom_smooth/1000)
lines(dat_maranhao$date, dat_maranhao$oni, col = "red")
abline(h=0)

dat_rio <- dat %>%
  subset(state_code == "33") 

dat_rio <- dat_rio[order(dat_rio$date), ]

plot(dat_rio$date, dat_rio$cases_anom_smooth/10000)
lines(dat_rio$date, dat_rio$oni, col = "red")
abline(h=0)
