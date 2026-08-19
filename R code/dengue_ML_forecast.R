############################################
## Author: Quinn H. Adams
## code for ONI-dengue forecasting using ML
############################################
dir <- "/Users/quad1089/Library/Mobile Documents/com~apple~CloudDocs/Desktop/CU-PostDoc/ONI_forecast/oni_forecast/data/"
outdir <- "/Users/quad1089/Library/Mobile Documents/com~apple~CloudDocs/Desktop/CU-PostDoc/ONI_forecast/oni_forecast/output/"
#libraries
library(xgboost)
library(dplyr)
library(data.table)
library(caret)
library(Metrics)
library(sf)
library(SHAPforxgboost)
library(shapviz)
library(ggpubr)
library(doParallel)
library(foreach)
library(data.table)
library(future)
library(future.apply)
library(lubridate)
library(dlnm)
library(tidyr)
library(MASS)
library(splines)
library(ggplot2)
library(purrr)
library(scoringRules)
# devtools::install_github("AnotherSamWilson/ParBayesianOptimization")
library(ParBayesianOptimization)


#read in dataset
#these data include only the 113 selected municipalities (based on a window threshold of 10 cases per window to ensure
#enough data for training the model)

dengue <- read.csv(paste0(dir, "Monthly_Dengue_Brazil_States.csv"))%>%
  dplyr::select(!X)
oni <- read.csv(paste0(dir,"ONI.csv"))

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

data <- dengue_oni %>%
  arrange(state_code, date) %>%
  group_by(state_code) %>%
  mutate(
    month_num      = month(date),
    year           = year(date),
    # time           = as.numeric(date - min(date)) / 30.4,
    # sin12          = sin(2 * pi * month_num / 12),
    # cos12          = cos(2 * pi * month_num / 12)
  ) %>%
  ungroup()

data <- as.data.table(data)
data$state_code <- as.factor(data$state_code)

# Parameters
window_size      <- 48  # minimum training window (months)
forecast_horizon <- 6   # months ahead to forecast

# Generate lagged ONI variables
weather_vars <- c("oni")
for (var in weather_vars) {
  for (lag in 1:6) {
    lagged_var_name <- paste0(var, "_lag", lag)
    data[, (lagged_var_name) := data.table::shift(get(var), n = lag, type = "lag"), by = state_code]
  }
}

# Lagged case variables
max_case_lag <- 12
for (lag in 1:max_case_lag) {
  lagged_case_name <- paste0("lag_cases_", lag)
  data[, (lagged_case_name) := shift(cases, n = lag, type = "lag"), by = state_code]
}

# Remove rows with NAs due to lagging
data <- na.omit(data)

lagged_case_vars <- paste0("lag_cases_", 1:max_case_lag)
preds <- c("oni", paste0("oni_lag", 1:6), lagged_case_vars)

data <- as.data.table(data)
setorder(data, state_code, date)

# Climatological baseline: long-term median by state x calendar month.
# This is the reference "normal" -- the forecast question becomes:
# "will next month/season exceed this historical seasonal median?"
historical_baseline <- data[, .(p50_cases = median(cases)), by = .(state_code, month_num)]
data <- merge(data, historical_baseline, by = c("state_code", "month_num"), sort = FALSE)
setorder(data, state_code, date)
data[, above_median := as.integer(cases > p50_cases)]

# ---- Bayesian hyperparameter tuning per state -------------------------------
# Trains binary:logistic on temporal 80/20 hold-out, maximising AUC.
# Sensible defaults used when Bayesian tuning cannot run
default_xgb_params <- function() {
  list(
    params = list(
      objective        = "binary:logistic",
      eta              = 0.05,
      max_depth        = 4L,
      subsample        = 0.8,
      colsample_bytree = 0.8,
      min_child_weight = 5L
    ),
    nrounds = 150L
  )
}

tune_state_params <- function(train_x, train_y, init_points = 10, n_iter = 20) {
  n         <- nrow(train_x)
  val_split <- floor(0.8 * n)
  x_tr  <- train_x[1:val_split, , drop = FALSE]
  y_tr  <- train_y[1:val_split]
  x_val <- train_x[(val_split + 1):n, , drop = FALSE]
  y_val <- train_y[(val_split + 1):n]

  # bayesOpt requires score variance across initPoints evaluations.
  # If either fold is single-class, every evaluation returns the same fallback
  # score (0.5) -> zero variance -> GP crash. Skip tuning in that case.
  if (length(unique(y_val)) < 2 || length(unique(y_tr)) < 2) {
    return(default_xgb_params())
  }

  score_fn <- function(eta, max_depth, subsample, colsample_bytree, min_child_weight, nrounds) {
    tryCatch({
      dtrain <- xgb.DMatrix(data = x_tr, label = y_tr)
      model  <- xgb.train(
        params  = list(
          objective        = "binary:logistic",
          eta              = eta,
          max_depth        = as.integer(max_depth),
          subsample        = subsample,
          colsample_bytree = colsample_bytree,
          min_child_weight = as.integer(min_child_weight)
        ),
        data    = dtrain,
        nrounds = as.integer(nrounds),
        verbose = 0
      )
      probs <- predict(model, xgb.DMatrix(data = x_val))
      list(Score = Metrics::auc(y_val, probs))
    }, error = function(e) list(Score = 0.5))
  }

  bounds <- list(
    eta              = c(0.01, 0.3),
    max_depth        = c(3L, 8L),
    subsample        = c(0.6, 1.0),
    colsample_bytree = c(0.6, 1.0),
    min_child_weight = c(1L, 15L),
    nrounds          = c(50L, 300L)
  )

  opt  <- bayesOpt(FUN = score_fn, bounds = bounds, initPoints = init_points,
                   iters.n = n_iter, verbose = 0)
  best <- getBestPars(opt)

  list(
    params = list(
      objective        = "binary:logistic",
      eta              = best$eta,
      max_depth        = as.integer(best$max_depth),
      subsample        = best$subsample,
      colsample_bytree = best$colsample_bytree,
      min_child_weight = as.integer(best$min_child_weight)
    ),
    nrounds = as.integer(best$nrounds)
  )
}

# ---- Expanding-window exceedance forecast -----------------------------------
# At each step, predicts P(cases > historical monthly median) for the next
# forecast_horizon months. Bootstrap mean gives a stable probability estimate.
# Evaluation: Brier score and accuracy -- not coverage intervals.
expanding_window_exceedance <- function(data, window_size, forecast_horizon, preds,
                                        n_bootstrap = 100, init_points = 10, n_iter = 20) {
  if (!is.data.table(data)) data <- as.data.table(data)
  if (!"state_code"   %in% colnames(data)) stop("Column 'state_code' is missing")
  if (!"above_median" %in% colnames(data)) stop("Column 'above_median' is missing -- compute historical baseline first")

  states <- unique(data$state_code)

  process_state <- function(state, data, preds) {
    state_data <- data[state_code == state, ]

    # Tune once on initial window using binary above_median outcome.
    # Falls back to defaults if the window lacks class balance for tuning.
    init_x <- as.matrix(state_data[1:window_size, ..preds, with = FALSE])
    init_y <- state_data$above_median[1:window_size]
    tuned <- tryCatch(
      tune_state_params(init_x, init_y, init_points, n_iter),
      error = function(e) default_xgb_params()
    )
    xgb_params   <- tuned$params
    best_nrounds <- tuned$nrounds

    results <- list()

    for (end_idx in window_size:(nrow(state_data) - forecast_horizon)) {
      train_data <- state_data[1:end_idx, ]
      test_data  <- state_data[(end_idx + 1):(end_idx + forecast_horizon), ]

      train_x <- as.matrix(train_data[, ..preds, with = FALSE])
      test_x  <- as.matrix(test_data[,  ..preds, with = FALSE])
      train_y <- train_data$above_median   # binary 0/1
      test_y  <- test_data$above_median

      bootstrap_probs <- matrix(0, nrow = n_bootstrap, ncol = nrow(test_x))

      for (b in 1:n_bootstrap) {
        idx    <- sample(seq_len(nrow(train_x)), size = nrow(train_x), replace = TRUE)
        dtrain <- xgb.DMatrix(data = train_x[idx, , drop = FALSE], label = train_y[idx])
        model  <- xgb.train(xgb_params, dtrain, nrounds = best_nrounds, verbose = 0)
        bootstrap_probs[b, ] <- predict(model, xgb.DMatrix(data = test_x))
      }

      # Mean probability across bootstrap replicates = P(above median) per forecast month
      prob_above <- colMeans(bootstrap_probs)

      results[[paste0("state_", state, "_window_", end_idx)]] <- data.table(
        state_code            = state,
        date                  = test_data$date,
        cases_observed        = test_data$cases,
        p50_cases             = test_data$p50_cases,
        above_median_observed = test_y,
        prob_above_median     = prob_above,
        forecast_above_median = as.integer(prob_above > 0.5)
      )
    }

    list(forecast_results = rbindlist(results, fill = TRUE))
  }

  plan(multisession, workers = availableCores() - 1)
  all_results <- future_lapply(states, function(state) process_state(state, data, preds),
                               future.seed = TRUE)   # required: workers use sample() internally
  plan(sequential)

  rbindlist(lapply(all_results, `[[`, "forecast_results"), fill = TRUE)
}

# ---- Run forecast -----------------------------------------------------------
forecast_output <- expanding_window_exceedance(
  data             = data,
  window_size      = 48,
  forecast_horizon = 6,
  preds            = preds,
  n_bootstrap      = 100,
  init_points      = 10,
  n_iter           = 20
)

head(forecast_output)
write.csv(forecast_output, paste0(outdir, "dengueoni_forecast_output.csv"))

# ---- Performance metrics ----------------------------------------------------
# Brier score: mean squared error of probabilities (0 = perfect, 0.25 = no skill)
# Accuracy: fraction of months where above/below call was correct

perf <- forecast_output %>%
  dplyr::group_by(state_code) %>%
  dplyr::summarise(
    brier_score = mean((prob_above_median - above_median_observed)^2),
    accuracy    = mean(forecast_above_median == above_median_observed),
    n           = dplyr::n(),
    .groups     = "drop"
  )

summary(perf$brier_score)   # target: well below 0.25 (null = always-predict-0.5)
summary(perf$accuracy)      # target: well above 0.5

write.csv(perf, paste0(outdir, "performance_by_state.csv"))

# ---- Visualisation ----------------------------------------------------------
# Probability ribbon: line = P(above median), points = observed outcome
ggplot(forecast_output, aes(x = date)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = 0.5, ymax = prob_above_median,
                  fill = prob_above_median > 0.5), alpha = 0.25) +
  geom_line(aes(y = prob_above_median), color = "#20A486", linewidth = 0.8) +
  geom_point(aes(y = above_median_observed,
                 color = factor(above_median_observed)), size = 1.2, alpha = 0.7) +
  scale_fill_manual(values  = c("FALSE" = "#440154", "TRUE" = "#20A486"), guide = "none") +
  scale_color_manual(values = c("0" = "#440154", "1" = "#20A486"),
                     labels = c("0" = "Below median", "1" = "Above median")) +
  facet_wrap(~state_code, scales = "free_y") +
  labs(
    x     = "Date",
    y     = "P(cases > historical monthly median)",
    color = "Observed",
    title = "ONI-driven dengue exceedance forecast"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    strip.text      = element_text(size = 10, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1)
  )

ggsave(filename = paste0(outdir, "exceedance_forecast.pdf"),
       plot   = last_plot(),
       width  = 220,
       height = 200,
       units  = "mm",
       dpi    = 300)
