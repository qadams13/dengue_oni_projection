############################################
## Author: Quinn H. Adams
## code for ONI-dengue forecasting using ML
############################################
dir <- "/Users/quad1089/Library/Mobile Documents/com~apple~CloudDocs/Desktop/CU-PostDoc/ONI_forecast/oni_forecast/data"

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
library(dplyr)
library(lubridate)
library(dlnm)
library(tidyr)
library(MASS)
library(splines)
library(ggplot2)
library(purrr)
library(scoringRules)


#read in dataset 
#these data include only the 113 selected municipalities (based on a window threshold of 10 cases per window to ensure 
#enough data for training the model)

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
window_size <- 48 # Sliding window size (in months)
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

# # Handle categorical variables
# categorical_vars <- c("social_prosperity",  "slt", "koppen", "month", "region")
# dummies <- dummyVars(~ ., data = data[, ..categorical_vars], fullRank = TRUE)
# encoded_data <- data.table(predict(dummies, newdata = data))
# data <- cbind(data[, !categorical_vars, with = FALSE], encoded_data)

# Remove rows with NAs due to lagging
data <- na.omit(data)

# Split into time-varying and time-invariant predictors
lagged_case_vars <- paste0("lag_cases_", 1:max_case_lag)

preds <- c("oni",
          paste0("oni_lag", 1:6), 
          lagged_case_vars)

data <- as.data.table(data)
setorder(data, state_code, date)

sliding_window_forecast <- function(data, window_size, forecast_horizon, preds, n_bootstrap = 500) {
  # Ensure data is a data.table
  if (!is.data.table(data)) {
    data <- as.data.table(data)
  }
  
  # Check that state_code exists
  if (!"state_code" %in% colnames(data)) {
    stop("Column 'state_code' is missing from the dataset")
  }
  
  states <- unique(data$state_code)
  
  # Function to process a single state
  process_state<- function(state, data, preds) {
    # Filter data for the state
    state_data <- data[state_code == state, ]
    
    results <- list()
    shap_results <- list()
    models <- list()
    
    for (start_idx in 1:(nrow(state_data) - window_size - forecast_horizon)) {
      train_data <- state_data[start_idx:(start_idx + window_size - 1), ]
      test_data <- state_data[(start_idx + window_size):(start_idx + window_size + forecast_horizon - 1), ]
      
      # Prepare training and testing datasets
      train_x <- as.matrix(cbind(train_data[, ..preds, with = FALSE]))
      test_x <- as.matrix(cbind(test_data[, ..preds, with = FALSE]))
      
      
      train_y <- train_data$cases
      test_y <- test_data$cases
      
      # Initialize bootstrap predictions
      bootstrap_preds <- matrix(0, nrow = n_bootstrap, ncol = nrow(test_x))
      
      for (b in 1:n_bootstrap) {
        # Bootstrap sample with replacement
        bootstrap_indices <- sample(seq_len(nrow(train_x)), size = nrow(train_x), replace = TRUE)
        bootstrap_x <- train_x[bootstrap_indices, , drop = FALSE]
        bootstrap_y <- train_y[bootstrap_indices]
        
        # Train XGBoost model
        dtrain <- xgb.DMatrix(data = bootstrap_x, label = bootstrap_y)
        params <- list(
          objective = "reg:squarederror",
          eta = 0.1,
          max_depth = 4,
          subsample = 0.8,
          colsample_bytree = 0.8,
          min_child_weight = 7
        )
        
        model <- xgb.train(params, dtrain, nrounds = 200, verbose = 0)
        bootstrap_preds[b, ] <- predict(model, xgb.DMatrix(data = test_x))
        
        # Save model
        model_key <- paste0("state_", state, "_window_", start_idx, "_bootstrap_", b)
        models[[model_key]] <- model
      }
      
      # Aggregate predictions
      mean_preds <- colMeans(bootstrap_preds)
      median_preds <- apply(bootstrap_preds, 2, median)
      lower_ci <- apply(bootstrap_preds, 2, quantile, probs = 0.025)
      upper_ci <- apply(bootstrap_preds, 2, quantile, probs = 0.975)
      
      # Save results
      results[[paste0("state_", state, "_window_", start_idx)]] <- data.table(
        state_code = state,
        date = test_data$date,
        observed = test_y,
        predicted_mean = mean_preds,
        predicted_lower_ci = lower_ci,
        predicted_upper_ci = upper_ci
      )
    }
    
    list(forecast_results = rbindlist(results, fill = TRUE))
  }
  
  # Parallel processing
  plan(multisession, workers = availableCores() - 1)
  all_results <- future_lapply(
    states,
    function(state) process_state(state, data, preds)
  )
  plan(sequential)  # Reset parallel plan
  
  # Combine results
  forecast_results <- rbindlist(lapply(all_results, `[[`, "forecast_results"), fill = TRUE)
  
  return(forecast_results)
}


#  call sliding window
forecast_output2 <- sliding_window_forecast(
  data = data,
  window_size = 48,
  forecast_horizon = 6,
  preds = preds
)
#save forecast results
write.csv(forecast_output2, "dengueoni_forecast_output.csv")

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
ggplot(forecast_output2, aes(x = date)) +
  # geom_line(aes(y = null_pred, color = "Null"), size = 0.5, linetype = "twodash")+
  geom_line(aes(y = original_observed, color = "Observed"),  size = 0.75, linetype = "twodash") +
  geom_line(aes(y = predicted_mean, color = "Predicted"),  size = 1 ) +
  # geom_line(aes(y = 2.4), linetype = "dotted")+
  geom_ribbon(aes(ymin = predicted_lower_ci, ymax = predicted_upper_ci), fill = "#20A486", alpha = 0.2) +
  facet_wrap(state_code~.) +
  scale_color_manual(values = c("Observed" = "#440154", "Predicted" = "#20A486", "Null" = "#8fd744"))+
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

is_within_range <- function(original_observed, predicted_lower_ci, predicted_upper_ci) {
  original_observed >= predicted_lower_ci & original_observed <= predicted_upper_ci
}

percent <- deduplicated_results %>%
  dplyr::group_by(property_id) %>%
  dplyr::mutate(
    within_range = is_within_range(original_observed, predicted_lower_ci, predicted_upper_ci),
    percentage = round(mean(within_range) * 100, 2)
  )


df_filtered <- deduplicated_results %>%
  dplyr::group_by(property_id)%>%
  filter(original_observed >= predicted_lower_ci & original_observed <= predicted_upper_ci)
percentage <- nrow(df_filtered) / nrow(deduplicated_results) * 100
summary(percent$percentage)

percent <- percent %>%
  group_by(property_id)%>%
  summarise(percent = max(percentage))
