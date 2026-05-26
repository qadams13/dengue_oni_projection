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
oni <- read.csv(paste0(dir,"ONI.csv"))%>%
  dplyr::select(!X)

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
    time           = as.numeric(date - min(date)) / 30.4,
    # log_cases_lag1 = log1p(lag(cases, 1)),
    # log_cases_lag2 = log1p(lag(cases, 2)),
    # log_cases_lag3 = log1p(lag(cases, 3)),
    sin12          = sin(2 * pi * month_num / 12),
    cos12          = cos(2 * pi * month_num / 12)
  ) %>%
  ungroup()

data <- as.data.table(data)
data$state_code <- as.factor(data$state_code)
# Parameters
window_size <- 48 # Minimum training window size (in months) for expanding window
forecast_horizon <- 6 # Forecast horizon (in months)

# # Generate lagged weather variables (up to 4 months lag)
weather_vars <- c("oni")
for (var in weather_vars) {
  for (lag in 1:6) {
    lagged_var_name <- paste0(var, "_lag", lag)
    data[, (lagged_var_name) := data.table::shift(get(var), n = lag, type = "lag"), by = state_code]
  }
}

# Prepare predictors and response variables
max_case_lag <- 12 # Include lagged cases up to 12 months
for (lag in 1:max_case_lag) {
  lagged_case_name <- paste0("lag_cases_", lag)
  data[, (lagged_case_name) := shift(cases, n = lag, type = "lag"), by = state_code]
}


# Remove rows with NAs due to lagging
data <- na.omit(data)

# Split into time-varying and time-invariant predictors
lagged_case_vars <- paste0("lag_cases_", 1:max_case_lag)

preds <- c("oni",
          paste0("oni_lag", 1:6), 
          lagged_case_vars)

data <- as.data.table(data)
setorder(data, state_code, date)

# Bayesian hyperparameter tuning for a single state using temporal hold-out.
# Trains on first 80% of the supplied window, validates on the remaining 20%.
# Returns a list with $params (XGBoost param list) and $nrounds (integer).
tune_state_params <- function(train_x, train_y, init_points = 10, n_iter = 20) {
  n         <- nrow(train_x)
  val_split <- floor(0.8 * n)
  x_tr  <- train_x[1:val_split, , drop = FALSE]
  y_tr  <- train_y[1:val_split]
  x_val <- train_x[(val_split + 1):n, , drop = FALSE]
  y_val <- train_y[(val_split + 1):n]

  score_fn <- function(eta, max_depth, subsample, colsample_bytree, min_child_weight, nrounds) {
    dtrain <- xgb.DMatrix(data = x_tr, label = y_tr)
    model  <- xgb.train(
      params  = list(
        objective        = "count:poisson",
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
    preds    <- predict(model, xgb.DMatrix(data = x_val))
    pois_dev <- mean(2 * (ifelse(y_val > 0, y_val * log(pmax(y_val / pmax(preds, 1e-10), 1e-10)), 0) - (y_val - preds)))
    list(Score = -pois_dev)
  }

  bounds <- list(
    eta              = c(0.01, 0.3),
    max_depth        = c(3L, 8L),
    subsample        = c(0.6, 1.0),
    colsample_bytree = c(0.6, 1.0),
    min_child_weight = c(1L, 15L),
    nrounds          = c(50L, 300L)
  )

  opt  <- bayesOpt(FUN = score_fn, bounds = bounds, initPoints = init_points, iters.n = n_iter, verbose = 0)
  best <- getBestPars(opt)

  list(
    params = list(
      objective        = "count:poisson",
      eta              = best$eta,
      max_depth        = as.integer(best$max_depth),
      subsample        = best$subsample,
      colsample_bytree = best$colsample_bytree,
      min_child_weight = as.integer(best$min_child_weight)
    ),
    nrounds = as.integer(best$nrounds)
  )
}

expanding_window_forecast <- function(data, window_size, forecast_horizon, preds,
                                      n_bootstrap = 100, init_points = 10, n_iter = 20) {
  if (!is.data.table(data)) data <- as.data.table(data)
  if (!"state_code" %in% colnames(data)) stop("Column 'state_code' is missing from the dataset")

  states <- unique(data$state_code)

  process_state <- function(state, data, preds) {
    state_data <- data[state_code == state, ]

    # Tune once per state on the initial window using temporal hold-out
    init_x <- as.matrix(state_data[1:window_size, ..preds, with = FALSE])
    init_y <- state_data$cases[1:window_size]
    tuned       <- tune_state_params(init_x, init_y, init_points, n_iter)
    xgb_params  <- tuned$params
    best_nrounds <- tuned$nrounds

    results <- list()
    models  <- list()

    for (end_idx in window_size:(nrow(state_data) - forecast_horizon)) {
      train_data <- state_data[1:end_idx, ]
      test_data  <- state_data[(end_idx + 1):(end_idx + forecast_horizon), ]

      train_x <- as.matrix(train_data[, ..preds, with = FALSE])
      test_x  <- as.matrix(test_data[, ..preds, with = FALSE])
      train_y <- train_data$cases
      test_y  <- test_data$cases

      bootstrap_preds <- matrix(0, nrow = n_bootstrap, ncol = nrow(test_x))

      for (b in 1:n_bootstrap) {
        idx    <- sample(seq_len(nrow(train_x)), size = nrow(train_x), replace = TRUE)
        dtrain <- xgb.DMatrix(data = train_x[idx, , drop = FALSE], label = train_y[idx])
        model  <- xgb.train(xgb_params, dtrain, nrounds = best_nrounds, verbose = 0)
        bootstrap_preds[b, ] <- predict(model, xgb.DMatrix(data = test_x))
        models[[paste0("state_", state, "_window_", end_idx, "_bootstrap_", b)]] <- model
      }

      results[[paste0("state_", state, "_window_", end_idx)]] <- data.table(
        state_code         = state,
        date               = test_data$date,
        observed           = test_y,
        predicted_mean     = colMeans(bootstrap_preds),
        predicted_lower_ci = apply(bootstrap_preds, 2, quantile, probs = 0.025),
        predicted_upper_ci = apply(bootstrap_preds, 2, quantile, probs = 0.975)
      )
    }

    list(forecast_results = rbindlist(results, fill = TRUE))
  }

  plan(multisession, workers = availableCores() - 1)
  all_results <- future_lapply(states, function(state) process_state(state, data, preds))
  plan(sequential)

  rbindlist(lapply(all_results, `[[`, "forecast_results"), fill = TRUE)
}


#  call expanding window
forecast_output <- expanding_window_forecast(
  data             = data,
  window_size      = 48,
  forecast_horizon = 6,
  preds            = preds,
  init_points      = 10,   # Bayesian opt initial random evaluations per state
  n_iter           = 20    # Bayesian opt follow-up iterations per state
)

head(forecast_output)
#save forecast results
write.csv(forecast_output, paste0(outdir, "dengueoni_forecast_output.csv"))
# #select properties for plotting
# municipio_names <- c(
#   "211130" = "São Luis, Maranhão",
#   "221100" = "Teresina, Piauí",
#   "230440" = "Fortaleza, Ceará",
#   "310620" = "Belo Horizonte, Minas Gerais",
#   "500270" = "Campo Grande, Mato Grosso do Sul"
# )

# plot representative properties
# plot <- deduplicated_results %>%
#   filter(property_id =="210120" | property_id == "291080" |  property_id =="150020" | property_id =="280030")
ggplot(forecast_output, aes(x = date)) +
  # geom_line(aes(y = null_pred, color = "Null"), size = 0.5, linetype = "twodash")+
  geom_line(aes(y = observed, color = "Observed"),  size = 0.75, linetype = "twodash") +
  geom_line(aes(y = predicted_mean, color = "Predicted"),  size = 1 ) +
  # geom_line(aes(y = 2.4), linetype = "dotted")+
  geom_ribbon(aes(ymin = predicted_lower_ci, ymax = predicted_upper_ci), fill = "blue", alpha = 0.2) +
  facet_wrap(~state_code, scales = "free_y") +
  scale_color_manual(values = c("Observed" = "blue", "Predicted" = "lightblue"))+
  labs(
    x = "Date",
    y = "Cases",
    color = "Legend"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(filename = "timeseries_forecasts",
       plot = last_plot(),
       width = 220, # 14.1 x 5.05 in 358 x 256 mm 
       height = 200,# 
       units = "mm",
       dpi = 300,
       device = "pdf"
)

#calculate percent coverage: 

is_within_range <- function(observed, predicted_lower_ci, predicted_upper_ci) {
  observed >= predicted_lower_ci & observed <= predicted_upper_ci
}

percent <- forecast_output %>%
  dplyr::group_by(state_code) %>%
  dplyr::mutate(
    within_range = is_within_range(observed, predicted_lower_ci, predicted_upper_ci),
    percentage = round(mean(within_range) * 100, 2)
  )


df_filtered <- forecast_output %>%
  dplyr::group_by(state_code)%>%
  filter(observed >= predicted_lower_ci & observed <= predicted_upper_ci)
percentage <- nrow(df_filtered) / nrow(forecast_output) * 100
summary(percent$percentage)

percent <- percent %>%
  group_by(state_code)%>%
  summarise(percent = max(percentage))

write.csv(percent, paste0(outdir,  "percent_coverage.csv"))
