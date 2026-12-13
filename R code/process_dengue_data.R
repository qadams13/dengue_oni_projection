# =============================================================================
# PROCESS GLOBAL DENGUE DATA
# =============================================================================

library(tidyverse)
library(lubridate)

#download full global dataset: https://figshare.com/articles/dataset/OpenDengue_V1_2/24259573/4

#read in csv
dengue_file <- "data/dengue_global.csv"

dengue_full <- read_csv(dengue_file, show_col_types = FALSE) %>%
  filter(T_res != "Year")

# =============================================================================
# SETTINGS
# =============================================================================

minimum_years <- 8
minimum_completeness <- 0.80


# Resolution-selection rules
recent_year_tolerance <- 1    # selected resolution must end within 1 year of most recent option
admin1_year_tolerance <- 2    # prefer Admin1 if it sacrifices <=2 observed years vs longest recent option

# =============================================================================
# 1. BASIC CLEANING
# =============================================================================

dengue_clean <- dengue_full %>%
  mutate(
    calendar_start_date = as.Date(calendar_start_date),
    calendar_end_date = as.Date(calendar_end_date),
    adm_0_name = str_squish(str_to_upper(adm_0_name)),
    adm_1_name = str_squish(str_to_upper(adm_1_name)),
    adm_2_name = str_squish(str_to_upper(adm_2_name)),
    dengue_total = as.numeric(dengue_total)
  ) %>%
  filter(!is.na(adm_0_name), !is.na(calendar_start_date), !is.na(dengue_total))

# =============================================================================
# 2. CONVERT ALL WEEKLY DATA TO MONTHLY
# =============================================================================
# Weeks crossing months are allocated proportionally according to days in
# each calendar month.

weekly_monthly <- dengue_clean %>%
  filter(T_res %in% c("Week", "Weekly")) %>%
  mutate(
    n_days_week = as.integer(calendar_end_date - calendar_start_date) + 1
  ) %>%
  filter(!is.na(n_days_week), n_days_week > 0) %>%
  rowwise() %>%
  mutate(day = list(seq(calendar_start_date, calendar_end_date, by = "day"))) %>%
  ungroup() %>%
  unnest(day) %>%
  mutate(
    month_date = floor_date(day, "month"),
    allocated_cases = dengue_total / n_days_week,
    source_type = paste0(S_res, "_Week")
  ) %>%
  group_by(adm_0_name, adm_1_name, adm_2_name, S_res, source_type, month_date) %>%
  summarise(dengue_total = sum(allocated_cases, na.rm = TRUE), .groups = "drop")

monthly_native <- dengue_clean %>%
  filter(T_res %in% c("Month", "Monthly")) %>%
  mutate(
    month_date = floor_date(calendar_start_date, "month"),
    source_type = paste0(S_res, "_Month")
  ) %>%
  group_by(adm_0_name, adm_1_name, adm_2_name, S_res, source_type, month_date) %>%
  summarise(dengue_total = sum(dengue_total, na.rm = TRUE), .groups = "drop")

monthly_sources <- bind_rows(monthly_native, weekly_monthly) %>%
  mutate(year = year(month_date), month_num = month(month_date))

# QC: weekly totals should be preserved
c(
  weekly_raw = sum(dengue_clean$dengue_total[dengue_clean$T_res %in% c("Week", "Weekly")], na.rm = TRUE),
  weekly_after = sum(weekly_monthly$dengue_total, na.rm = TRUE)
)

# =============================================================================
# 3. CREATE ADMIN1 SOURCES
# =============================================================================
# Native Admin1 data retained.
# Admin2 data aggregated upward to Admin1 so recent fine-resolution
# surveillance can still contribute to a stable Admin1 analysis.

native_admin1 <- monthly_sources %>%
  filter(S_res == "Admin1", !is.na(adm_1_name)) %>%
  transmute(
    adm_0_name, adm_1_name, month_date, dengue_total,
    target_resolution = "Admin1",
    source_type,
    source_priority = case_when(
      source_type == "Admin1_Month" ~ 1L,
      source_type == "Admin1_Week" ~ 3L,
      TRUE ~ 9L
    )
  )

admin2_to_admin1 <- monthly_sources %>%
  filter(S_res == "Admin2", !is.na(adm_1_name)) %>%
  group_by(adm_0_name, adm_1_name, month_date, source_type) %>%
  summarise(dengue_total = sum(dengue_total, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    target_resolution = "Admin1",
    source_type = paste0(source_type, "_to_Admin1"),
    source_priority = case_when(
      source_type == "Admin2_Month_to_Admin1" ~ 2L,
      source_type == "Admin2_Week_to_Admin1" ~ 4L,
      TRUE ~ 9L
    )
  )

admin1_sources <- bind_rows(native_admin1, admin2_to_admin1)

# =============================================================================
# 4. SCREEN ADMIN1 SOURCE STREAMS
# =============================================================================
# Completeness is calculated ONLY across years in which the source has data.
# Gaps between observed years are retained separately 

admin1_source_coverage <- admin1_sources %>%
  group_by(adm_0_name, source_type) %>%
  summarise(
    first_year = min(year(month_date), na.rm = TRUE),
    last_year = max(year(month_date), na.rm = TRUE),
    n_years = n_distinct(year(month_date)),
    n_months = n_distinct(month_date),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years
  )

eligible_admin1_sources <- admin1_source_coverage %>%
  filter(
    n_years >= minimum_source_years,
    active_year_completeness >= minimum_source_completeness
  )

admin1_sources <- admin1_sources %>%
  semi_join(eligible_admin1_sources, by = c("adm_0_name", "source_type"))

# =============================================================================
# 5. STITCH ADMIN1 SOURCES WITHOUT DOUBLE-COUNTING
# =============================================================================
# Priority for overlapping province-months:
# 1 native Admin1 monthly
# 2 Admin2 monthly aggregated to Admin1
# 3 native Admin1 weekly converted to monthly
# 4 Admin2 weekly converted and aggregated to Admin1

admin1_monthly <- admin1_sources %>%
  group_by(adm_0_name, adm_1_name, month_date) %>%
  arrange(source_priority) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  transmute(
    adm_0_name,
    adm_1_name,
    adm_2_name = NA_character_,
    S_res = "Admin1",
    month_date,
    dengue_total,
    source_used = source_type
  )

# =============================================================================
# 6. CREATE AND SCREEN ADMIN0 SOURCES
# =============================================================================

admin0_sources <- monthly_sources %>%
  filter(S_res == "Admin0") %>%
  mutate(
    source_priority = case_when(
      source_type == "Admin0_Month" ~ 1L,
      source_type == "Admin0_Week" ~ 2L,
      TRUE ~ 9L
    )
  )

admin0_source_coverage <- admin0_sources %>%
  group_by(adm_0_name, source_type) %>%
  summarise(
    first_year = min(year(month_date), na.rm = TRUE),
    last_year = max(year(month_date), na.rm = TRUE),
    n_years = n_distinct(year(month_date)),
    n_months = n_distinct(month_date),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years
  )

eligible_admin0_sources <- admin0_source_coverage %>%
  filter(
    n_years >= minimum_source_years,
    active_year_completeness >= minimum_source_completeness
  )

admin0_monthly <- admin0_sources %>%
  semi_join(eligible_admin0_sources, by = c("adm_0_name", "source_type")) %>%
  group_by(adm_0_name, month_date) %>%
  arrange(source_priority) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  transmute(
    adm_0_name,
    adm_1_name = NA_character_,
    adm_2_name = NA_character_,
    S_res = "Admin0",
    month_date,
    dengue_total,
    source_used = source_type
  )

# =============================================================================
# 7. COMBINE ADMIN0 AND ADMIN1 CANDIDATE DATASETS
# =============================================================================

candidate_monthly <- bind_rows(admin0_monthly, admin1_monthly) %>%
  mutate(year = year(month_date), month_num = month(month_date))

# =============================================================================
# 8. SUMMARIZE AVAILABLE ADMIN0 VS ADMIN1 OPTIONS
# =============================================================================

resolution_options <- candidate_monthly %>%
  group_by(adm_0_name, S_res) %>%
  summarise(
    first_year = min(year, na.rm = TRUE),
    last_year = max(year, na.rm = TRUE),
    n_years = n_distinct(year),
    n_months = n_distinct(month_date),
    n_locations = if_else(first(S_res) == "Admin0", 1L, n_distinct(adm_1_name, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years
  )

# Inspect all available options
resolution_options %>%
  arrange(adm_0_name, desc(last_year), desc(n_years))

# =============================================================================
# 9. CHOOSE ADMIN0 OR ADMIN1 WITHIN EACH COUNTRY
# =============================================================================
# Favor data extending to the latest period available for that country.
# Options ending within 1 year of the latest are considered current.
# Among current options, prefer Admin1 if it loses <=2 observed years
#    relative to the longest current series.
# Otherwise choose the current option with the most observed years.

best_resolution <- resolution_options %>%
  group_by(adm_0_name) %>%
  mutate(
    latest_year = max(last_year, na.rm = TRUE),
    recent_enough = last_year >= latest_year - recent_year_tolerance
  ) %>%
  filter(recent_enough) %>%
  mutate(
    max_years_current = max(n_years, na.rm = TRUE),
    admin1_acceptable = S_res == "Admin1" & n_years >= max_years_current - admin1_year_tolerance,
    selection_rank = case_when(
      admin1_acceptable ~ 1L,
      n_years == max_years_current ~ 2L,
      TRUE ~ 3L
    )
  ) %>%
  arrange(
    selection_rank,
    desc(last_year),
    desc(n_years),
    desc(active_year_completeness)
  ) %>%
  slice_head(n = 1) %>%
  ungroup()

best_resolution %>%
  select(
    adm_0_name, S_res,
    first_year, last_year, n_years,
    active_year_completeness, gap_years, n_locations
  ) %>%
  arrange(adm_0_name) %>%
  print(n = Inf)

# =============================================================================
# 10. KEEP SELECTED RESOLUTION
# =============================================================================

dengue_monthly <- candidate_monthly %>%
  inner_join(
    best_resolution %>% select(adm_0_name, S_res),
    by = c("adm_0_name", "S_res")
  ) %>%
  mutate(
    location_name = if_else(S_res == "Admin0", adm_0_name, adm_1_name),
    location_id = paste(adm_0_name, location_name, sep = " | ")
  ) %>%
  filter(!is.na(location_name)) %>%
  arrange(adm_0_name, location_name, month_date)

# =============================================================================
# 11. LOCATION-LEVEL COVERAGE AND ELIGIBILITY
# =============================================================================
# Again, completeness is within observed years.
# gap_years records temporal discontinuity separately.

location_coverage <- dengue_monthly %>%
  group_by(adm_0_name, S_res, location_id, location_name) %>%
  summarise(
    first_year = min(year, na.rm = TRUE),
    last_year = max(year, na.rm = TRUE),
    n_years = n_distinct(year),
    n_months = n_distinct(month_date),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years
  )

eligible_locations <- location_coverage %>%
  filter(
    n_years >= minimum_years,
    active_year_completeness >= minimum_completeness
  )

dengue_subnational <- dengue_monthly %>%
  semi_join(
    eligible_locations,
    by = c("adm_0_name", "S_res", "location_id", "location_name")
  )

write.csv(dengue_subnational, "dengue_subnational.csv", row.names = FALSE)

# =============================================================================
# 12. CREATE COUNTRY-LEVEL MONTHLY SERIES
# =============================================================================
# Admin0 countries remain unchanged.
# Admin1 countries are aggregated across eligible subnational locations.

dengue_country <- dengue_subnational %>%
  group_by(adm_0_name, month_date) %>%
  summarise(cases = sum(dengue_total, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    year = year(month_date),
    month_num = month(month_date),
    location_id = adm_0_name,
    location_name = adm_0_name
  ) %>%
  arrange(adm_0_name, month_date)

# =============================================================================
# 13. COUNTRY-LEVEL COVERAGE AND ELIGIBILITY
# =============================================================================

country_coverage <- dengue_country %>%
  group_by(adm_0_name) %>%
  summarise(
    first_year = min(year, na.rm = TRUE),
    last_year = max(year, na.rm = TRUE),
    n_years = n_distinct(year),
    n_months = n_distinct(month_date),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years
  )

eligible_countries <- country_coverage %>%
  filter(
    n_years >= minimum_years,
    active_year_completeness >= minimum_completeness
  )

dengue_country <- dengue_country %>%
  semi_join(eligible_countries, by = "adm_0_name")

write.csv(dengue_country, "dengue_country.csv", row.names = FALSE)

# =============================================================================
# 14. FINAL QC TABLES
# =============================================================================

selected_data_summary <- dengue_monthly %>%
  group_by(adm_0_name, S_res) %>%
  summarise(
    first_year = min(year, na.rm = TRUE),
    last_year = max(year, na.rm = TRUE),
    n_years = n_distinct(year),
    n_months = n_distinct(month_date),
    n_locations = n_distinct(location_id),
    sources = paste(sort(unique(source_used)), collapse = "; "),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years,
    date_range = paste0(first_year, "–", last_year)
  ) %>%
  arrange(adm_0_name)

selected_data_summary %>% print(n = Inf)

# Country series actually entering national models
country_date_ranges <- dengue_country %>%
  group_by(adm_0_name) %>%
  summarise(
    first_year = min(year, na.rm = TRUE),
    last_year = max(year, na.rm = TRUE),
    n_years = n_distinct(year),
    n_months = n_distinct(month_date),
    .groups = "drop"
  ) %>%
  mutate(
    year_span = last_year - first_year + 1,
    active_year_completeness = n_months / (12 * n_years),
    gap_years = year_span - n_years,
    date_range = paste0(first_year, "–", last_year)
  ) %>%
  arrange(adm_0_name)

country_date_ranges %>% print(n = Inf)



