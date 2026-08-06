# Thailand dengue–ONI distributed-lag model and forecast

library(tidyverse)
library(lubridate)
library(zoo)
library(dlnm)
library(INLA)

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

dengue_file <- "data/Thailand_Month_Data.csv"
oni_forecast_file <- "data/ONI.csv"
max_lag <- 12L
n_posterior_draws <- 1000L
set.seed(20260806)

# -----------------------------------------------------------------------------
# Functions
# -----------------------------------------------------------------------------

make_month_date <- function(year, month) {
  ymd(sprintf("%04d-%02d-01", as.integer(year), as.integer(month)))
}

parse_month_number <- function(x) {
  lookup <- c(
    jan = 1L, feb = 2L, mar = 3L, apr = 4L, may = 5L, jun = 6L,
    jul = 7L, aug = 8L, sep = 9L, sept = 9L, oct = 10L, nov = 11L, dec = 12L
  )
  unname(lookup[str_to_lower(str_trim(x))])
}

strip_latent_suffix <- function(x) {
  str_remove(x, "[:.]\\d+$")
}

extract_latent_draws <- function(samples, term_names) {
  latent_names <- rownames(samples[[1]]$latent)
  base_names <- strip_latent_suffix(latent_names)
  idx <- match(term_names, base_names)
  
  if (anyNA(idx)) {
    missing_terms <- term_names[is.na(idx)]
    stop("Could not locate latent terms: ", paste(missing_terms, collapse = ", "))
  }
  
  vapply(
    samples,
    function(sample) sample$latent[idx, 1],
    FUN.VALUE = numeric(length(idx))
  )
}

extract_predictor_draws <- function(samples, data_rows) {
  latent_names <- rownames(samples[[1]]$latent)
  predictor_idx <- grep("^Predictor[:.]", latent_names)
  
  if (length(predictor_idx) == 0L) {
    stop("No Predictor entries were found in the posterior latent field.")
  }
  if (max(data_rows) > length(predictor_idx)) {
    stop("Requested data rows exceed the number of posterior predictors.")
  }
  
  vapply(
    samples,
    function(sample) sample$latent[predictor_idx[data_rows], 1],
    FUN.VALUE = numeric(length(data_rows))
  )
}

# -----------------------------------------------------------------------------
# Dengue surveillance data
# -----------------------------------------------------------------------------

dengue <- read_csv(dengue_file, show_col_types = FALSE) %>%
  filter(S_res == "Admin1") %>%
  transmute(
    province = `Province (Admin1)`,
    date = mdy(calendar_start_date),
    cases = as.integer(dengue_total)
  ) %>%
  filter(!is.na(province), !is.na(date), !is.na(cases)) %>%
  mutate(
    year = year(date),
    month_num = month(date)
  ) %>%
  arrange(province, date)

# if (anyDuplicated(dengue[c("province", "date")])) {
#   stop("Dengue data contain duplicate province-month rows.")
# }

national <- dengue %>%
  summarise(cases = sum(cases), .by = date)

p_national <- ggplot(national, aes(date, cases)) +
  geom_line() +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(x = NULL, y = "Monthly dengue cases", title = "Thailand dengue cases") +
  theme_minimal()

# -----------------------------------------------------------------------------
# Historical and forecast ONI
# -----------------------------------------------------------------------------

download_historical_oni <- function() {
  parse_noaa <- function() {
    url <- "https://psl.noaa.gov/data/correlation/nina34.anom.data"
    raw <- read_lines(url)
    data_lines <- raw[str_detect(raw, "^\\s*\\d{4}(\\s+-?\\d+\\.\\d+){12}\\s*$")]
    
    if (length(data_lines) == 0L) {
      stop("No valid monthly Niño 3.4 anomaly rows were found at the NOAA source.")
    }
    
    read_table(
      paste(data_lines, collapse = "\n"),
      col_names = c("year", month.abb),
      show_col_types = FALSE
    ) %>%
      pivot_longer(all_of(month.abb), names_to = "month_name", values_to = "nino34_anom") %>%
      mutate(
        month_num = match(month_name, month.abb),
        nino34_anom = na_if(nino34_anom, -99.99),
        oni = rollapply(
          nino34_anom,
          width = 3,
          FUN = mean,
          align = "center",
          fill = NA_real_,
          na.rm = FALSE
        )
      ) %>%
      transmute(date = make_month_date(year, month_num), year, month_num, oni)
  }
  
  parse_fallback <- function() {
    season_to_month <- c(
      DJF = 1L, JFM = 2L, FMA = 3L, MAM = 4L, AMJ = 5L, MJJ = 6L,
      JJA = 7L, JAS = 8L, ASO = 9L, SON = 10L, OND = 11L, NDJ = 12L
    )
    
    read_csv(
      "https://raw.githubusercontent.com/ahuang11/oni/master/oni.csv",
      show_col_types = FALSE
    ) %>%
      transmute(
        year = as.integer(year),
        month_num = unname(season_to_month[season]),
        date = make_month_date(year, month_num),
        oni = anom_c
      )
  }
  
  tryCatch(
    parse_noaa(),
    error = function(e) {
      message("NOAA ONI retrieval failed; using fallback source: ", conditionMessage(e))
      parse_fallback()
    }
  ) %>%
    filter(!is.na(oni)) %>%
    arrange(date)
}

historical_oni <- download_historical_oni()

forecast_oni <- read_csv(oni_forecast_file, show_col_types = FALSE) %>%
  transmute(
    year = as.integer(year),
    month_num = parse_month_number(month),
    date = make_month_date(year, month_num),
    oni = as.numeric(oni)
  ) %>%
  filter(!is.na(date), !is.na(oni))

oni <- bind_rows(
  historical_oni %>% mutate(source = "observed"),
  forecast_oni %>% mutate(source = "forecast")
) %>%
  arrange(date, factor(source, levels = c("observed", "forecast"))) %>%
  distinct(date, .keep_all = TRUE) %>%
  arrange(date)

if (any(diff(oni$date) > 31)) {
  warning("The combined ONI series contains one or more missing calendar months.")
}

write_csv(oni, "oni_observed_forecast.csv")

# -----------------------------------------------------------------------------
# Population
# -----------------------------------------------------------------------------
library(terra)
# list of tiff files
files <- list.files(path = "data/", pattern = "\\.tif$", full.names = TRUE)

#load thailand shapefile
thailand <- st_read("data/thailand_shp/tha_admbnda_adm1_rtsd_20190221.shp")
region_id_column <- thailand$ADM1_EN

# Process each file: Crop first, then extend to align
cropped_list <- lapply(files, function(file_path) {
  r <- rast(file_path)
  
  # Crop to the country's geographic bounds immediately
  r_cropped <- crop(r, thailand)
  
  return(r_cropped)
})

# Use the first cropped raster as a template to align the rest
template <- cropped_list[[2]]

aligned_list <- lapply(cropped_list, function(r_cropped) {
  return(extend(r_cropped, template))
})

# stack the rasters
s <- rast(aligned_list)

#assign timesteps
full_dates <- seq(as.Date("2015-01-01"), by = "year", length.out = nlyr(s))
time(s)    <- full_dates
names(s)   <- format(full_dates, "%Y")

#extract
pop_extracted <- extract(s, thailand, fun = "sum", na.rm = TRUE)

# Add the region names back to the extracted data
final_data <- data.frame(
  region = region_id_column,
  pop_extracted[, -1]
)

long_data <- final_data %>%
  pivot_longer(
    cols = -region,           # Pivot all columns except the region column
    names_to = "year",        # Name of the new time column
    values_to = "population"  # Name of the new data column
  ) %>%
  mutate(
    # Remove the 'X' prefix if present, then convert to a clean integer year
    year = as.integer(gsub("^X", "", year)) 
  )

# Expand the grid to include the missing years (2010-2014) for each region
extended_data <- long_data %>%
  complete(region, year = 2010:2027)

# 2. Back-extrapolate the missing values using linear regression per region
final_interpolated_data <- extended_data %>%
  group_by(region) %>%
  mutate(
    # Fit a line through known data and predict for all years (2010-2027)
    population = predict(lm(population ~ year, na.action = na.exclude), newdata = data.frame(year = year))
  ) %>%
  ungroup()

final_interpolated_data <- final_interpolated_data %>%
  mutate(region = toupper(region)) %>%
  rename(province = region)

write.csv(final_interpolated_data, "thailand_population_10-27.csv")


# -----------------------------------------------------------------------------
# Merge population and dengue
# -----------------------------------------------------------------------------
dengue <- dengue %>%
  subset(year > 2009)

dengue <- left_join(dengue, final_interpolated_data)

# -----------------------------------------------------------------------------
# ONI cross-basis and observed model data
# -----------------------------------------------------------------------------
oni_series <- oni %>%
  filter(date >= floor_date(min(dengue$date), "month") %m-% months(max_lag)) %>%
  arrange(date) %>%
  mutate(row_id = row_number())

if (nrow(oni_series) <= max_lag || any(diff(oni_series$date) > 31)) {
  stop("ONI must form a complete monthly series extending through the lag window.")
}

cb_oni <- crossbasis(
  oni_series$oni,
  lag = c(0, max_lag),
  argvar = list(fun = "lin"), #linear exposure response relationship
  arglag = list(fun = "ns", df = 3)
)

model_data <- dengue %>%
  inner_join(oni_series %>% select(date, row_id), by = "date") %>%
  filter(row_id > max_lag) %>%
  arrange(province, date)

# if (nrow(model_data) != nrow(dengue)) {
#   warning("Some dengue observations were excluded because matching ONI values were unavailable.")
# }

cb_matrix <- cb_oni[model_data$row_id, , drop = FALSE]
colnames(cb_matrix) <- paste0("oni_basis_", seq_len(ncol(cb_matrix)))

province_levels <- sort(unique(model_data$province))
calendar_observed <- tibble(date = sort(unique(model_data$date))) %>%
  mutate(time_id = row_number(), season_id = month(date))

model_data <- model_data %>%
  bind_cols(as_tibble(cb_matrix)) %>%
  left_join(calendar_observed, by = "date") %>%
  mutate(
    province_id = match(province, province_levels),
    exposure = (population/10^5)
  )

# WE NEED TO ADD THE POP OFFSET!!!!

oni_terms <- paste(colnames(cb_matrix), collapse = " + ")
model_formula <- as.formula(paste(
  "cases ~ 1 + offset(log(exposure)) +",
  "f(time_id, model = 'rw2', constr = TRUE) +",
  "f(season_id, model = 'seasonal', season.length = 12, constr = TRUE) +",
  "f(province_id, model = 'iid') +",
  oni_terms
))

fit <- inla(
  model_formula,
  family = "nbinomial",
  data = model_data,
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE)
)

print(summary(fit))

p_fitted <- ggplot(
  tibble(observed = model_data$cases, fitted = fit$summary.fitted.values$mean),
  aes(observed, fitted)
) +
  geom_point(alpha = 0.35) +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_sqrt() +
  scale_y_sqrt() +
  coord_equal() +
  labs(x = "Observed cases", y = "Posterior mean fitted cases") +
  theme_minimal()

# -----------------------------------------------------------------------------
# ONI exposure-lag response from posterior draws
# -----------------------------------------------------------------------------

posterior_samples <- inla.posterior.sample(n_posterior_draws, fit)
oni_coef_draws <- extract_latent_draws(posterior_samples, colnames(cb_matrix))
oni_values <- seq(-2, 2.5, by = 0.25)

rr_array <- simplify2array(lapply(seq_len(ncol(oni_coef_draws)), function(i) {
  crosspred(
    cb_oni,
    coef = oni_coef_draws[, i],
    vcov = diag(nrow(oni_coef_draws)) * 1e-12,
    model.link = "log",
    at = oni_values,
    cen = 0
  )$matRRfit
}))

rr_mean <- apply(rr_array, c(1, 2), mean)
rr_lower <- apply(rr_array, c(1, 2), quantile, probs = 0.025)
rr_upper <- apply(rr_array, c(1, 2), quantile, probs = 0.975)

saveRDS(fit, "thailand_dengue_oni_fit_inla.rds")

# -----------------------------------------------------------------------------
# Forecast 
# -----------------------------------------------------------------------------

last_observed_date <- max(model_data$date)
forecast_dates <- oni_series %>%
  filter(date > last_observed_date) %>%
  pull(date)

# if (length(forecast_dates) == 0L) {
#   stop("No ONI months occur after the final observed dengue month.")
# }

full_calendar <- tibble(date = seq(min(model_data$date), max(forecast_dates), by = "month")) %>%
  mutate(time_id = row_number(), season_id = month(date))

future_grid <- crossing(
  province = province_levels,
  date = forecast_dates
) %>%
  left_join(oni_series %>% select(date, row_id), by = "date") %>%
  arrange(province, date)

future_cb <- cb_oni[future_grid$row_id, , drop = FALSE]
colnames(future_cb) <- colnames(cb_matrix)

future_grid <- future_grid %>%
  bind_cols(as_tibble(future_cb)) %>%
  left_join(full_calendar, by = "date") %>%
  mutate(
    year = year(date),
    month_num = month(date),
    province_id = match(province, province_levels),
    cases = NA_integer_,
    exposure = 1,
    is_forecast = TRUE
  )

observed_for_forecast <- model_data %>%
  select(-time_id, -season_id) %>%
  left_join(full_calendar, by = "date") %>%
  mutate(is_forecast = FALSE)

full_data <- bind_rows(observed_for_forecast, future_grid) %>%
  arrange(province, date)

fit_forecast <- inla(
  model_formula,
  family = "nbinomial",
  data = full_data,
  control.predictor = list(compute = TRUE, link = 1),
  control.compute = list(config = TRUE)
)

# -----------------------------------------------------------------------------
# Posterior predictive forecast draws
# -----------------------------------------------------------------------------

forecast_samples <- inla.posterior.sample(n_posterior_draws, fit_forecast)
forecast_rows <- which(full_data$is_forecast)
eta_draws <- extract_predictor_draws(forecast_samples, forecast_rows)
mu_draws <- exp(eta_draws)

hyper_names <- names(forecast_samples[[1]]$hyperpar)
nb_size_name <- grep("size.*nbinomial|nbinomial.*size", hyper_names, value = TRUE, ignore.case = TRUE)

# if (length(nb_size_name) != 1L) {
#   stop("Could not uniquely identify the negative-binomial size parameter. Found: ",
#        paste(hyper_names, collapse = ", "))
# }

nb_size_draws <- vapply(
  forecast_samples,
  function(sample) unname(sample$hyperpar[[nb_size_name]]),
  FUN.VALUE = numeric(1)
)

case_draws <- matrix(
  rnbinom(
    length(mu_draws),
    mu = as.vector(mu_draws),
    size = rep(nb_size_draws, each = nrow(mu_draws))
  ),
  nrow = nrow(mu_draws),
  ncol = ncol(mu_draws)
)

# -----------------------------------------------------------------------------
# Forecast categories relative to province-month climatology
# -----------------------------------------------------------------------------
climatology <- model_data_fit %>%
  group_by(province, month_num) %>%
  summarise(
    lower_threshold = quantile(cases, 1 / 3, na.rm = TRUE),
    upper_threshold = quantile(cases, 2 / 3, na.rm = TRUE),
    .groups = "drop"
  )

future_grid_labeled <- future_grid %>%
  mutate(row_num = row_number()) %>%
  left_join(
    climatology,
    by = c("province", "month_num")
  )

category_probs <- future_grid_labeled %>%
  rowwise() %>%
  mutate(
    p_below = mean(
      case_draws[row_num, ] < lower_threshold,
      na.rm = TRUE
    ),
    p_above = mean(
      case_draws[row_num, ] > upper_threshold,
      na.rm = TRUE
    ),
    p_near = mean(
      case_draws[row_num, ] >= lower_threshold &
        case_draws[row_num, ] <= upper_threshold,
      na.rm = TRUE
    )
  ) %>%
  ungroup() %>%
  mutate(
    modal_category = case_when(
      p_above == pmax(p_below, p_near, p_above) ~ "above",
      p_below == pmax(p_below, p_near, p_above) ~ "below",
      TRUE ~ "near"
    ),
    modal_prob = pmax(p_below, p_near, p_above)
  )

write_csv(category_probs, "thailand_forecast_category_probs.csv")

category_probs %>%
  summarise(
    min_prob = min(modal_prob, na.rm = TRUE),
    median_prob = median(modal_prob, na.rm = TRUE),
    max_prob = max(modal_prob, na.rm = TRUE),
    n_unique = n_distinct(modal_prob)
  )

category_probs %>%
  select(province, date, p_below, p_near, p_above, modal_category, modal_prob) %>%
  arrange(date, province) %>%
  print(n = 50)
# -----------------------------------------------------------------------------
# Forecast heatmap
# -----------------------------------------------------------------------------
# forecast_summary <- future_grid_labeled %>%
#   mutate(
#     pred_mean = rowMeans(case_draws),
#     pred_median = apply(case_draws, 1, median),
#     pred_lower = apply(case_draws, 1, quantile, probs = 0.025),
#     pred_upper = apply(case_draws, 1, quantile, probs = 0.975)
#   ) %>%
#   select(
#     province, date,
#     clim_mean, clim_sd,
#     pred_mean, pred_median, pred_lower, pred_upper
#   )

forecast_summary %>%
  arrange(date, province) %>%
  print(n = 50)
horizon_dates <- sort(unique(category_probs$date))[seq_len(min(9L, n_distinct(category_probs$date)))]
# horizon_dates <- category_probs %>%
#   filter(
#     date >= as.Date("2026-07-01"),
#     date <= as.Date("2027-12-31")
#   ) %>%
#   distinct(date) %>%
#   arrange(date) %>%
#   slice_head(n = 9) %>%
#   pull(date)


heatmap_data <- category_probs %>%
  filter(date %in% horizon_dates) %>%
  mutate(
    month_label = factor(format(date, "%b %Y"), levels = format(horizon_dates, "%b %Y")),
    label_text = scales::percent(modal_prob, accuracy = 1),
    text_color = if_else(modal_category == "near", "grey30", "white")
  )

p_heatmap <- ggplot(
  heatmap_data,
  aes(month_label, fct_rev(province), fill = modal_category)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label_text, color = text_color), size = 3, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_manual(
    values = c(above = "#b2493a", near = "white", below = "#2e5c8a"),
    labels = c(above = "Above normal", near = "Near normal", below = "Below normal"),
    name = NULL
  ) +
  labs(
    title = "",
    subtitle = "",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(face = "bold", angle = 45, hjust = 1)
  )

ggsave("thailand_forecast_heatmap.png", p_heatmap, width = 10, height = 12, dpi = 300)
