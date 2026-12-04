#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(readr)
  library(stringr)
  library(tidyr)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
if (!length(script_arg)) stop("Could not determine script path from commandArgs().")
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
source(file.path(script_dir, "helpers_ccpi_style_burden.R"))

# Companion project (not distributed with this repository): a separate project
# on climate change and physical inactivity that holds the mortality and cost
# inputs read below. By default it is expected in a folder with the name below,
# next to the project root (analysis/); set the environment variable
# PM25_COMPANION_ROOT to use another location.
companion_root <- Sys.getenv("PM25_COMPANION_ROOT", unset = "")
if (!nzchar(companion_root)) {
  companion_root <- file.path(repo_root, "..", "Climate change and Physical inactivity")
}
if (!dir.exists(companion_root)) {
  stop("Companion project folder not found: ", companion_root,
       ". Set the environment variable PM25_COMPANION_ROOT.", call. = FALSE)
}

cfg <- list(
  input_country_pm_file = file.path(repo_root, "outputs", "derived", "cmip6", "cmip6_gfdl_pop_pm25_country_deltas.csv"),
  regional_reference_file = file.path(repo_root, "outputs", "alternative_burden_ccpi_style", "final", "global_summary_ccpi_style.csv"),
  regional_reference_country_file = file.path(repo_root, "outputs", "alternative_burden_ccpi_style", "final", "country_summary_ccpi_style.csv"),
  current_global_file = file.path(repo_root, "outputs", "derived", "PM25_cmip6_gfdl_pop_mortality_costs_regions_main_totals.csv"),
  panel_file = file.path(repo_root, "final_country_anio_panel.dta"),
  climate_input_file = normalizePath(file.path(companion_root, "mortality_costs_2022_2050_ppp.csv"), winslash = "/", mustWork = TRUE),
  region_def_do = file.path(repo_root, "projection_PM25_to_PI_annexstyle.do"),
  params_file = file.path(repo_root, "code", "00_config", "pipeline_parameters.csv"),
  baseline_year = 2020
)

out_root <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_country_delta_pi")
out_intermediate <- file.path(out_root, "intermediate")
out_final <- file.path(out_root, "final")
out_validation <- file.path(out_root, "validation")
dir.create(out_intermediate, recursive = TRUE, showWarnings = FALSE)
dir.create(out_final, recursive = TRUE, showWarnings = FALSE)
dir.create(out_validation, recursive = TRUE, showWarnings = FALSE)

scenario_map <- scenario_map_default()

params <- read_csv(cfg$params_file, show_col_types = FALSE)
beta_hat <- params %>% filter(group == "benchmark", param == "beta_hat_PI0") %>% pull(value) %>% as.numeric()
rr_acm <- params %>% filter(group == "health", param == "rr_acm") %>% pull(value) %>% as.numeric()
phi <- params %>% filter(group == "health", param == "phi") %>% pull(value) %>% as.numeric()

country_pm <- read_csv(cfg$input_country_pm_file, show_col_types = FALSE) %>%
  transmute(
    iso3 = str_to_upper(str_trim(iso3)),
    country_name_pm = country_name,
    pop_est_pm = as.numeric(pop_est),
    scenario = scenario,
    scenario_label = recode(scenario, !!!scenario_map),
    pm25_model_base_ugm3 = as.numeric(pm25_model_base_ugm3),
    pm25_model_future_ugm3 = as.numeric(pm25_model_future_ugm3),
    delta_pm25_ugm3 = as.numeric(delta_pm25_pop_exposed_ugm3),
    country_weight_basis = country_weight_basis
  ) %>%
  filter(!is.na(iso3), !is.na(scenario)) %>%
  mutate(
    invalid_pm = is.na(pm25_model_base_ugm3) | is.na(pm25_model_future_ugm3) |
      pm25_model_base_ugm3 <= 0 | pm25_model_future_ugm3 <= 0,
    d_lnpm25_10 = if_else(
      !invalid_pm,
      (log(pm25_model_future_ugm3) - log(pm25_model_base_ugm3)) / log(1.1),
      NA_real_
    ),
    delta_pi_pp = beta_hat * d_lnpm25_10,
    delta_pi_prop = delta_pi_pp / 100
  )

write_csv(country_pm, file.path(out_intermediate, "country_delta_pi_from_country_pm_ccpi_style.csv"), na = "")

panel <- read_dta(cfg$panel_file)
yvar <- detect_year_var(panel)

panel_iso <- panel %>%
  transmute(objectid = as.numeric(objectid), iso3 = str_to_upper(str_trim(iso3)), country = country) %>%
  filter(!is.na(objectid), !is.na(iso3), iso3 != "", iso3 != "-99") %>%
  distinct(objectid, iso3, .keep_all = TRUE) %>%
  arrange(iso3, objectid) %>%
  group_by(iso3) %>%
  slice(1) %>%
  ungroup()

pi2020 <- panel %>%
  filter(.data[[yvar]] == cfg$baseline_year) %>%
  transmute(objectid = as.numeric(objectid), PI2020_pct = as.numeric(PI0)) %>%
  group_by(objectid) %>%
  summarise(PI2020_pct = mean(PI2020_pct, na.rm = TRUE), .groups = "drop")

country_inputs <- read_csv(cfg$climate_input_file, show_col_types = FALSE) %>%
  transmute(
    objectid = as.numeric(objectid),
    employment = as.numeric(employment),
    gdp_ppp = as.numeric(gdp_ppp),
    deathtotal_2050 = as.numeric(deathtotal_2050),
    pop_est = as.numeric(pop_est),
    country_standard = country_standard,
    region_wb = region_wb
  ) %>%
  filter(!is.na(objectid)) %>%
  arrange(objectid) %>%
  distinct(objectid, .keep_all = TRUE)

region_members <- parse_region_defs(cfg$region_def_do) %>%
  separate_rows(member_list, sep = "\\s+") %>%
  transmute(region_code, region_order, region_name, iso3 = str_to_upper(member_list)) %>%
  filter(iso3 != "") %>%
  distinct()

base_country <- panel_iso %>%
  left_join(pi2020, by = "objectid") %>%
  left_join(country_inputs, by = "objectid") %>%
  mutate(
    country_name = coalesce(country, country_standard),
    PI2020_prop = PI2020_pct / 100
  ) %>%
  select(objectid, iso3, country_name, PI2020_pct, PI2020_prop, employment, gdp_ppp, deathtotal_2050, pop_est, region_wb)

country_scenarios <- base_country %>%
  inner_join(country_pm, by = "iso3") %>%
  left_join(region_members, by = "iso3") %>%
  mutate(
    PI2050_pct = PI2020_pct + delta_pi_pp,
    PI2050_prop = PI2020_prop + delta_pi_prop,
    prevalence_below_zero = PI2050_prop < 0,
    prevalence_above_one = PI2050_prop > 1,
    paf_2020 = paf_fun(PI2020_prop, rr_acm),
    paf_2050 = paf_fun(PI2050_prop, rr_acm),
    delta_paf = paf_2050 - paf_2020,
    delta_deaths_2050 = delta_paf * deathtotal_2050,
    delta_costs_2050 = delta_deaths_2050 * employment * gdp_ppp * phi,
    avoidable_deaths_2050 = -delta_deaths_2050,
    saved_costs_2050 = -delta_costs_2050
  ) %>%
  arrange(scenario, iso3)

write_csv(country_scenarios, file.path(out_intermediate, "country_level_ccpi_style_country_delta_pi_full.csv"), na = "")

out_of_range <- country_scenarios %>%
  filter(prevalence_below_zero | prevalence_above_one) %>%
  select(scenario, scenario_label, iso3, country_name, region_code, region_name, PI2020_pct, delta_pi_pp, PI2050_pct, PI2050_prop, prevalence_below_zero, prevalence_above_one)
write_csv(out_of_range, file.path(out_validation, "prevalence_out_of_range_country_delta_pi.csv"), na = "")

scenario_prevalence <- country_scenarios %>%
  select(scenario, scenario_label, iso3, country_name, region_code, region_name, PI2020_pct, delta_pi_pp, PI2050_pct, PI2020_prop, PI2050_prop, prevalence_below_zero, prevalence_above_one)
scenario_paf <- country_scenarios %>%
  select(scenario, scenario_label, iso3, country_name, region_code, region_name, PI2020_prop, PI2050_prop, paf_2020, paf_2050, delta_paf, prevalence_below_zero, prevalence_above_one)
scenario_deaths <- country_scenarios %>%
  select(scenario, scenario_label, iso3, country_name, region_code, region_name, delta_paf, deathtotal_2050, delta_deaths_2050, avoidable_deaths_2050)
scenario_costs <- country_scenarios %>%
  select(scenario, scenario_label, iso3, country_name, region_code, region_name, delta_deaths_2050, employment, gdp_ppp, delta_costs_2050, saved_costs_2050)

country_summary <- country_scenarios %>%
  select(
    scenario, scenario_label, iso3, country_name, region_code, region_name,
    pm25_model_base_ugm3, pm25_model_future_ugm3, delta_pm25_ugm3,
    d_lnpm25_10, delta_pi_pp, PI2020_pct, PI2050_pct, PI2020_prop, PI2050_prop,
    paf_2020, paf_2050, delta_paf, deathtotal_2050, employment, gdp_ppp, pop_est,
    delta_deaths_2050, avoidable_deaths_2050, delta_costs_2050, saved_costs_2050,
    prevalence_below_zero, prevalence_above_one, country_weight_basis, invalid_pm
  )

regional_summary <- country_scenarios %>%
  filter(!is.na(region_code), region_code != "") %>%
  group_by(scenario, scenario_label, region_order, region_code, region_name) %>%
  summarise(
    n_countries = n(),
    pm25_base_popw = weighted_mean_safe(pm25_model_base_ugm3, pop_est),
    pm25_future_popw = weighted_mean_safe(pm25_model_future_ugm3, pop_est),
    delta_pm25_popw = weighted_mean_safe(delta_pm25_ugm3, pop_est),
    delta_pi_pp_popw = weighted_mean_safe(delta_pi_pp, pop_est),
    PI2020_pct_popw = weighted_mean_safe(PI2020_pct, pop_est),
    PI2050_pct_popw = weighted_mean_safe(PI2050_pct, pop_est),
    paf_2020_popw = weighted_mean_safe(paf_2020, pop_est),
    paf_2050_popw = weighted_mean_safe(paf_2050, pop_est),
    delta_paf_popw = weighted_mean_safe(delta_paf, pop_est),
    deathtotal_2050 = sum(deathtotal_2050, na.rm = TRUE),
    delta_deaths_2050 = sum(delta_deaths_2050, na.rm = TRUE),
    avoidable_deaths_2050 = -delta_deaths_2050,
    delta_costs_2050 = sum(delta_costs_2050, na.rm = TRUE),
    saved_costs_2050 = -delta_costs_2050,
    n_below_zero = sum(prevalence_below_zero, na.rm = TRUE),
    n_above_one = sum(prevalence_above_one, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(scenario, region_order)

global_summary <- country_scenarios %>%
  group_by(scenario, scenario_label) %>%
  summarise(
    n_countries = n(),
    pm25_base_popw = weighted_mean_safe(pm25_model_base_ugm3, pop_est),
    pm25_future_popw = weighted_mean_safe(pm25_model_future_ugm3, pop_est),
    delta_pm25_popw = weighted_mean_safe(delta_pm25_ugm3, pop_est),
    delta_pi_pp_popw = weighted_mean_safe(delta_pi_pp, pop_est),
    PI2020_pct_popw = weighted_mean_safe(PI2020_pct, pop_est),
    PI2050_pct_popw = weighted_mean_safe(PI2050_pct, pop_est),
    paf_2020_popw = weighted_mean_safe(paf_2020, pop_est),
    paf_2050_popw = weighted_mean_safe(paf_2050, pop_est),
    delta_paf_popw = weighted_mean_safe(delta_paf, pop_est),
    deathtotal_2050 = sum(deathtotal_2050, na.rm = TRUE),
    delta_deaths_2050 = sum(delta_deaths_2050, na.rm = TRUE),
    avoidable_deaths_2050 = -delta_deaths_2050,
    delta_costs_2050 = sum(delta_costs_2050, na.rm = TRUE),
    saved_costs_2050 = -delta_costs_2050,
    share_deaths2050_pct = 100 * delta_deaths_2050 / deathtotal_2050,
    n_below_zero = sum(prevalence_below_zero, na.rm = TRUE),
    n_above_one = sum(prevalence_above_one, na.rm = TRUE),
    n_invalid_pm = sum(invalid_pm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(match(scenario, names(scenario_map)))

write_csv(scenario_prevalence, file.path(out_final, "scenario_prevalence_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(scenario_paf, file.path(out_final, "scenario_paf_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(scenario_deaths, file.path(out_final, "scenario_deaths_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(scenario_costs, file.path(out_final, "scenario_costs_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(country_summary, file.path(out_final, "country_summary_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(regional_summary, file.path(out_final, "regional_summary_ccpi_style_country_delta_pi.csv"), na = "")
write_csv(global_summary, file.path(out_final, "global_summary_ccpi_style_country_delta_pi.csv"), na = "")

regional_reference_global <- read_csv(cfg$regional_reference_file, show_col_types = FALSE) %>%
  transmute(
    scenario, scenario_label,
    regional_delta_pi_pp_popw = delta_pi_pp_popw,
    regional_delta_deaths_2050 = delta_deaths_2050,
    regional_delta_costs_2050 = delta_costs_2050,
    regional_avoidable_deaths_2050 = avoidable_deaths_2050,
    regional_saved_costs_2050 = saved_costs_2050
  )

current_global <- read_csv(cfg$current_global_file, show_col_types = FALSE) %>%
  transmute(
    scenario,
    scenario_label = recode(scenario, !!!scenario_map),
    current_delta_deaths_2050 = as.numeric(deathsPI_2050),
    current_delta_costs_2050 = as.numeric(ecosts),
    current_avoidable_deaths_2050 = -as.numeric(deathsPI_2050),
    current_saved_costs_2050 = -as.numeric(ecosts)
  )

validation_global <- global_summary %>%
  left_join(regional_reference_global, by = c("scenario", "scenario_label")) %>%
  left_join(current_global, by = c("scenario", "scenario_label")) %>%
  mutate(
    gap_vs_regional_delta_pi_pp = delta_pi_pp_popw - regional_delta_pi_pp_popw,
    gap_vs_regional_deaths = delta_deaths_2050 - regional_delta_deaths_2050,
    gap_vs_regional_costs = delta_costs_2050 - regional_delta_costs_2050,
    gap_vs_current_deaths = delta_deaths_2050 - current_delta_deaths_2050,
    gap_vs_current_costs = delta_costs_2050 - current_delta_costs_2050
  )
write_csv(validation_global, file.path(out_validation, "comparison_country_delta_vs_regional_delta_and_current_global.csv"), na = "")

message("Alternative CC-PI style burden route with country-level ΔPI completed successfully.")
