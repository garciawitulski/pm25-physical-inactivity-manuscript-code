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
script_path <- if (length(script_arg) > 0) {
  normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
} else {
  normalizePath(file.path(getwd(), "code", "14_histPM_PI2020_ensemble", "build_histPM_PI2020_burden.R"), winslash = "/", mustWork = TRUE)
}
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
source(file.path(repo_root, "code", "alternative_burden_ccpi_style_country_delta_pi", "helpers_ccpi_style_burden.R"))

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

out_root <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020")
out_intermediate <- file.path(out_root, "intermediate")
out_final <- file.path(out_root, "final")
out_validation <- file.path(out_root, "validation")
out_derived <- file.path(repo_root, "outputs", "derived")
out_tables <- file.path(repo_root, "outputs", "tables", "manuscript")
dir.create(out_intermediate, recursive = TRUE, showWarnings = FALSE)
dir.create(out_final, recursive = TRUE, showWarnings = FALSE)
dir.create(out_validation, recursive = TRUE, showWarnings = FALSE)
dir.create(out_derived, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

cfg <- list(
  country_pm_file = file.path(out_intermediate, "pm_country_by_model.csv"),
  panel_file = file.path(repo_root, "final_country_anio_panel.dta"),
  climate_input_file = normalizePath(file.path(companion_root, "mortality_costs_2022_2050_ppp.csv"), winslash = "/", mustWork = TRUE),
  region_def_do = file.path(repo_root, "projection_PM25_to_PI_annexstyle.do"),
  params_file = file.path(repo_root, "code", "00_config", "pipeline_parameters.csv"),
  baseline_year = 2020
)

old_global_path <- file.path(out_final, "global_summary_histPM_PI2020.csv")
old_comparison_path <- file.path(out_final, "comparison_old_hist_linear_vs_bounded_global.csv")
old_global <- if (file.exists(old_global_path)) {
  readr::read_csv(old_global_path, show_col_types = FALSE)
} else {
  tibble::tibble()
}
old_comparison <- if (file.exists(old_comparison_path)) {
  readr::read_csv(old_comparison_path, show_col_types = FALSE)
} else {
  tibble::tibble()
}

safe_mean <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

read_param_num <- function(params, name) {
  value <- params %>%
    filter(param == name) %>%
    pull(value)
  if (length(value) != 1) {
    stop("Expected exactly one pipeline parameter named ", name, call. = FALSE)
  }
  as.numeric(value)
}

bounded_project_prop <- function(p0, beta, delta_x) {
  out <- rep(NA_real_, length(p0))
  ok <- is.finite(p0) & p0 > 0 & p0 < 1 & is.finite(delta_x)
  if (!any(ok)) return(out)
  p0_ok <- pmin(pmax(p0[ok], 1e-8), 1 - 1e-8)
  d_eta <- ((beta * delta_x[ok]) / 100) / (p0_ok * (1 - p0_ok))
  out[ok] <- stats::plogis(stats::qlogis(p0_ok) + d_eta)
  out
}

clip01 <- function(x) {
  pmin(pmax(x, 0), 1)
}

add_series_projection <- function(df, series, beta, se) {
  p0_col <- paste0(series, "_2020_prop")
  if (!p0_col %in% names(df)) {
    stop("Missing baseline prevalence column: ", p0_col, call. = FALSE)
  }

  p0 <- df[[p0_col]]
  delta_x <- df$delta_x
  beta_l <- beta - 1.96 * se
  beta_u <- beta + 1.96 * se

  delta_pi_pp <- beta * delta_x
  delta_pi_pp_l <- beta_l * delta_x
  delta_pi_pp_u <- beta_u * delta_x
  pproj <- bounded_project_prop(p0, beta, delta_x)
  pproj_l <- bounded_project_prop(p0, beta_l, delta_x)
  pproj_u <- bounded_project_prop(p0, beta_u, delta_x)

  reduction <- (p0 - pproj) * 100
  reduction_l_raw <- (p0 - pproj_l) * 100
  reduction_u_raw <- (p0 - pproj_u) * 100

  pproj_lin <- p0 + delta_pi_pp / 100
  pproj_lin_clamped <- clip01(pproj_lin)

  df[[paste0("delta_pi_pp_", series)]] <- delta_pi_pp
  df[[paste0("delta_pi_pp_ci_low_", series)]] <- pmin(delta_pi_pp_l, delta_pi_pp_u)
  df[[paste0("delta_pi_pp_ci_high_", series)]] <- pmax(delta_pi_pp_l, delta_pi_pp_u)
  df[[paste0("pproj_bounded_", series)]] <- pproj
  df[[paste0("pproj_bounded_beta_low_", series)]] <- pproj_l
  df[[paste0("pproj_bounded_beta_high_", series)]] <- pproj_u
  df[[paste0("pproj_bounded_ci_low_", series)]] <- pmin(pproj_l, pproj_u)
  df[[paste0("pproj_bounded_ci_high_", series)]] <- pmax(pproj_l, pproj_u)
  df[[paste0("PI2050_pct_", series)]] <- 100 * pproj
  df[[paste0("pi_reduction_pp_", series)]] <- reduction
  df[[paste0("pi_reduction_pp_ci_low_", series)]] <- pmin(reduction_l_raw, reduction_u_raw)
  df[[paste0("pi_reduction_pp_ci_high_", series)]] <- pmax(reduction_l_raw, reduction_u_raw)
  df[[paste0("pproj_lin_", series)]] <- pproj_lin
  df[[paste0("pproj_lin_clamped_", series)]] <- pproj_lin_clamped
  df[[paste0("inadmissible_naive_linear_", series)]] <- !is.na(pproj_lin) & (pproj_lin < 0 | pproj_lin > 1)
  df[[paste0("prevalence_below_zero_", series)]] <- !is.na(pproj_lin) & pproj_lin < 0
  df[[paste0("prevalence_above_one_", series)]] <- !is.na(pproj_lin) & pproj_lin > 1
  df
}

write_simple_tex_table <- function(df, path) {
  route_label <- c(
    bounded = "Logistic saturation mapping",
    naive_linear = "Naive-linear (additive, clamped)"
  )
  lines <- c(
    "\\begin{table}[htbp]\\centering",
    "\\caption{Sensitivity of global burden estimates to the prevalence-projection route}",
    "\\label{tab:pm25_sensitivity_naive_linear_bounded}",
    "\\scriptsize",
    "\\begin{tabular}{llrrr}",
    "\\toprule",
    "Scenario & Route & Deaths (millions) & Costs (Int\\$ billions) & Costs/GDP (\\%) \\\\",
    "\\midrule"
  )
  for (i in seq_len(nrow(df))) {
    row <- df[i, ]
    lines <- c(
      lines,
      sprintf(
        "%s & %s & %.3f & %.2f & %.4f \\\\",
        as.character(row$scenario_label),
        route_label[[as.character(row$route)]],
        row$deaths_m,
        row$costs_bn,
        row$costs_share_gdp
      )
    )
  }
  lines <- c(
    lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{minipage}{0.96\\linewidth}",
    "\\scriptsize\\textit{Notes:} The main route maps the projected exposure change onto prevalence through a locally calibrated logistic saturation mapping, which reproduces the linear percentage-point change around baseline prevalence while keeping projected prevalence within the feasible 0--100\\% range. The naive-linear sensitivity uses the same PM$_{2.5}$ change factor but adds the coefficient additively on the prevalence scale, clamps projected prevalence to the feasible range, and flags country-scenario cells that would otherwise fall outside it. Costs are in constant 2021 PPP international dollars (Int\\$).",
    "\\end{minipage}",
    "\\end{table}"
  )
  writeLines(lines, path, useBytes = TRUE)
}

scenario_map <- scenario_map_default()

params <- read_csv(cfg$params_file, show_col_types = FALSE) %>%
  mutate(
    param = trimws(param),
    value = trimws(as.character(value))
  )

coef_tbl <- tibble::tribble(
  ~series, ~outcome_label, ~beta, ~se,
  "PI0", "Both sexes", read_param_num(params, "beta_hat_PI0"), read_param_num(params, "beta_se_PI0"),
  "PI1", "Men", read_param_num(params, "beta_hat_PI1"), read_param_num(params, "beta_se_PI1"),
  "PI2", "Women", read_param_num(params, "beta_hat_PI2"), read_param_num(params, "beta_se_PI2")
)
rr_acm <- read_param_num(params, "rr_acm")
phi <- read_param_num(params, "phi")

if (!file.exists(cfg$country_pm_file)) stop("Missing input: ", cfg$country_pm_file, call. = FALSE)

country_pm_raw <- read_csv(cfg$country_pm_file, show_col_types = FALSE)
required_pm_cols <- c("pm25_model_base_ugm3", "pm25_model_present_ugm3", "pm25_model_future_ugm3")
missing_pm_cols <- setdiff(required_pm_cols, names(country_pm_raw))
if (length(missing_pm_cols) > 0) {
  stop(
    "Missing PM columns in ", cfg$country_pm_file, ": ",
    paste(missing_pm_cols, collapse = ", "),
    ". Re-run code/14_histPM_PI2020_ensemble/run_all.R from the first step.",
    call. = FALSE
  )
}

country_pm <- country_pm_raw %>%
  transmute(
    source_model = source_model,
    member_id = member_id,
    iso3 = str_to_upper(str_trim(iso3)),
    country_name_pm = country_name,
    pop_est_pm = as.numeric(pop_est),
    scenario = scenario,
    scenario_label = recode(scenario, !!!scenario_map),
    scenario_experiment = scenario_experiment,
    pm25_model_hist_1995_2014_ugm3 = as.numeric(pm25_model_base_ugm3),
    pm25_model_present_ugm3 = as.numeric(pm25_model_present_ugm3),
    pm25_model_future_ugm3 = as.numeric(pm25_model_future_ugm3),
    delta_pm25_hist_future_ugm3 = as.numeric(delta_pm25_ugm3),
    delta_pm25_present_future_ugm3 = as.numeric(delta_pm25_present_future_ugm3),
    country_weight_basis = country_weight_basis,
    baseline_window = baseline_window,
    present_window = present_window,
    future_window = future_window
  )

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
  transmute(
    objectid = as.numeric(objectid),
    PI0_2020_pct = as.numeric(PI0),
    PI1_2020_pct = as.numeric(PI1),
    PI2_2020_pct = as.numeric(PI2),
    pm25_obs_2020_ugm3 = as.numeric(pm25)
  ) %>%
  group_by(objectid) %>%
  summarise(
    PI0_2020_pct = safe_mean(PI0_2020_pct),
    PI1_2020_pct = safe_mean(PI1_2020_pct),
    PI2_2020_pct = safe_mean(PI2_2020_pct),
    pm25_obs_2020_ugm3 = safe_mean(pm25_obs_2020_ugm3),
    .groups = "drop"
  )

country_inputs <- read_csv(cfg$climate_input_file, show_col_types = FALSE) %>%
  transmute(
    objectid = as.numeric(objectid),
    country_standard = country_standard,
    region_wb = region_wb,
    income_grp = income_grp,
    income_group3 = case_when(
      str_detect(income_grp, regex("high income", ignore_case = TRUE)) ~ "High income",
      str_detect(income_grp, regex("middle income", ignore_case = TRUE)) ~ "Middle income",
      str_detect(income_grp, regex("low income", ignore_case = TRUE)) ~ "Low income",
      TRUE ~ "Other"
    ),
    employment = as.numeric(employment),
    gdp_ppp = as.numeric(gdp_ppp),
    deathtotal_2022 = as.numeric(deathtotal_2022),
    deathtotal_2050 = as.numeric(deathtotal_2050),
    pop_est = as.numeric(pop_est)
  ) %>%
  filter(!is.na(objectid)) %>%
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
    PI0_2020_prop = PI0_2020_pct / 100,
    PI1_2020_prop = PI1_2020_pct / 100,
    PI2_2020_prop = PI2_2020_pct / 100
  ) %>%
  select(
    objectid, iso3, country_name, country_standard, region_wb, income_grp, income_group3,
    PI0_2020_pct, PI1_2020_pct, PI2_2020_pct,
    PI0_2020_prop, PI1_2020_prop, PI2_2020_prop,
    pm25_obs_2020_ugm3,
    employment, gdp_ppp, deathtotal_2022, deathtotal_2050, pop_est
  )

country_all <- country_pm %>%
  left_join(base_country, by = "iso3") %>%
  left_join(region_members, by = "iso3") %>%
  mutate(
    missing_PMobs2020 = is.na(pm25_obs_2020_ugm3),
    missing_PI2020 = is.na(PI0_2020_pct),
    missing_PI1_2020 = is.na(PI1_2020_pct),
    missing_PI2_2020 = is.na(PI2_2020_pct),
    missing_deaths2050 = is.na(deathtotal_2050),
    missing_employment = is.na(employment),
    missing_gdp = is.na(gdp_ppp),
    missing_pop = is.na(pop_est),
    invalid_pm = is.na(pm25_obs_2020_ugm3) | is.na(pm25_model_present_ugm3) | is.na(pm25_model_future_ugm3) |
      pm25_obs_2020_ugm3 <= 0 | pm25_model_present_ugm3 <= 0 | pm25_model_future_ugm3 <= 0,
    invalid_pm_naive_hist = is.na(pm25_model_hist_1995_2014_ugm3) | is.na(pm25_model_future_ugm3) |
      pm25_model_hist_1995_2014_ugm3 <= 0 | pm25_model_future_ugm3 <= 0,
    pm25_change_factor = if_else(!invalid_pm, pm25_model_future_ugm3 / pm25_model_present_ugm3, NA_real_),
    pm25_proj2050_ugm3 = if_else(!invalid_pm, pm25_obs_2020_ugm3 * pm25_change_factor, NA_real_),
    pm25_base_ugm3 = pm25_obs_2020_ugm3,
    pm25_future_ugm3 = pm25_proj2050_ugm3,
    delta_pm25_ugm3 = pm25_future_ugm3 - pm25_base_ugm3,
    delta_x = if_else(!invalid_pm, log(pm25_change_factor) / log(1.1), NA_real_),
    delta_x_naive_hist = if_else(
      !invalid_pm_naive_hist,
      (log(pm25_model_future_ugm3) - log(pm25_model_hist_1995_2014_ugm3)) / log(1.1),
      NA_real_
    )
  )

for (i in seq_len(nrow(coef_tbl))) {
  country_all <- add_series_projection(
    country_all,
    series = coef_tbl$series[[i]],
    beta = coef_tbl$beta[[i]],
    se = coef_tbl$se[[i]]
  )
}

country_all <- country_all %>%
  mutate(
    valid_PI0_for_logit = is.finite(PI0_2020_prop) & PI0_2020_prop > 0 & PI0_2020_prop < 1,
    valid_for_burden = !invalid_pm & valid_PI0_for_logit & !missing_deaths2050 &
      !missing_employment & !missing_gdp & !missing_pop,
    delta_pi_pp = delta_pi_pp_PI0,
    delta_pi_prop = delta_pi_pp / 100,
    delta_pi_pp_ci_low = delta_pi_pp_ci_low_PI0,
    delta_pi_pp_ci_high = delta_pi_pp_ci_high_PI0,
    PI2020_pct = PI0_2020_pct,
    PI2020_prop = PI0_2020_prop,
    PI2050_prop = pproj_bounded_PI0,
    PI2050_pct = 100 * PI2050_prop,
    PI2050_prop_ci_low = pproj_bounded_ci_low_PI0,
    PI2050_prop_ci_high = pproj_bounded_ci_high_PI0,
    PI2050_pct_ci_low = 100 * PI2050_prop_ci_low,
    PI2050_pct_ci_high = 100 * PI2050_prop_ci_high,
    PI2050_prop_naive_linear = pproj_lin_clamped_PI0,
    PI2050_pct_naive_linear = 100 * PI2050_prop_naive_linear,
    prevalence_below_zero = prevalence_below_zero_PI0,
    prevalence_above_one = prevalence_above_one_PI0,
    inadmissible_naive_linear = inadmissible_naive_linear_PI0,
    paf_2020 = if_else(!is.na(PI2020_prop), paf_fun(PI2020_prop, rr_acm), NA_real_),
    paf_2050 = if_else(!is.na(PI2050_prop), paf_fun(PI2050_prop, rr_acm), NA_real_),
    paf_2050_beta_low = if_else(!is.na(pproj_bounded_beta_low_PI0), paf_fun(pproj_bounded_beta_low_PI0, rr_acm), NA_real_),
    paf_2050_beta_high = if_else(!is.na(pproj_bounded_beta_high_PI0), paf_fun(pproj_bounded_beta_high_PI0, rr_acm), NA_real_),
    paf_2050_naive_linear = if_else(!is.na(PI2050_prop_naive_linear), paf_fun(PI2050_prop_naive_linear, rr_acm), NA_real_),
    delta_paf = paf_2050 - paf_2020,
    delta_paf_beta_low = paf_2050_beta_low - paf_2020,
    delta_paf_beta_high = paf_2050_beta_high - paf_2020,
    delta_paf_naive_linear = paf_2050_naive_linear - paf_2020,
    delta_deaths_2050 = if_else(valid_for_burden, delta_paf * deathtotal_2050, NA_real_),
    delta_deaths_2050_beta_low = if_else(valid_for_burden, delta_paf_beta_low * deathtotal_2050, NA_real_),
    delta_deaths_2050_beta_high = if_else(valid_for_burden, delta_paf_beta_high * deathtotal_2050, NA_real_),
    delta_deaths_2050_naive_linear = if_else(valid_for_burden, delta_paf_naive_linear * deathtotal_2050, NA_real_),
    avoidable_deaths_2050 = -delta_deaths_2050,
    avoidable_deaths_2050_beta_low = -delta_deaths_2050_beta_low,
    avoidable_deaths_2050_beta_high = -delta_deaths_2050_beta_high,
    avoidable_deaths_2050_ci_low = pmin(avoidable_deaths_2050_beta_low, avoidable_deaths_2050_beta_high),
    avoidable_deaths_2050_ci_high = pmax(avoidable_deaths_2050_beta_low, avoidable_deaths_2050_beta_high),
    avoidable_deaths_2050_naive_linear = -delta_deaths_2050_naive_linear,
    delta_costs_2050 = if_else(valid_for_burden, delta_deaths_2050 * employment * gdp_ppp * phi, NA_real_),
    delta_costs_2050_beta_low = if_else(valid_for_burden, delta_deaths_2050_beta_low * employment * gdp_ppp * phi, NA_real_),
    delta_costs_2050_beta_high = if_else(valid_for_burden, delta_deaths_2050_beta_high * employment * gdp_ppp * phi, NA_real_),
    delta_costs_2050_naive_linear = if_else(valid_for_burden, delta_deaths_2050_naive_linear * employment * gdp_ppp * phi, NA_real_),
    saved_costs_2050 = -delta_costs_2050,
    saved_costs_2050_beta_low = -delta_costs_2050_beta_low,
    saved_costs_2050_beta_high = -delta_costs_2050_beta_high,
    saved_costs_2050_ci_low = pmin(saved_costs_2050_beta_low, saved_costs_2050_beta_high),
    saved_costs_2050_ci_high = pmax(saved_costs_2050_beta_low, saved_costs_2050_beta_high),
    saved_costs_2050_naive_linear = -delta_costs_2050_naive_linear,
    gdp_total = employment * pop_est * gdp_ppp,
    pi_change_pp = pi_reduction_pp_PI0,
    pi_reduction_pp = pi_reduction_pp_PI0,
    pi_change_pp_ci_low = pi_reduction_pp_ci_low_PI0,
    pi_change_pp_ci_high = pi_reduction_pp_ci_high_PI0,
    pi0_prop = PI2020_prop,
    pi_proj_prop = PI2050_prop,
    pi_proj_prop_naive_linear = PI2050_prop_naive_linear,
    paf0_formula = paf_2020,
    paf_proj = paf_2050,
    net_deaths_benefit = avoidable_deaths_2050,
    net_saved_costs = saved_costs_2050,
    avoidable_deaths = avoidable_deaths_2050,
    saved_costs = saved_costs_2050,
    deaths_per_100k = if_else(pop_est > 0, avoidable_deaths_2050 / pop_est * 1e5, NA_real_),
    costs_per_capita = if_else(pop_est > 0, saved_costs_2050 / pop_est, NA_real_),
    costs_share_gdp = if_else(gdp_total > 0, 100 * saved_costs_2050 / gdp_total, NA_real_),
    costs_share_gdp_naive_linear = if_else(gdp_total > 0, 100 * saved_costs_2050_naive_linear / gdp_total, NA_real_)
  ) %>%
  arrange(source_model, scenario, iso3)

bounded_cols <- paste0("pproj_bounded_", coef_tbl$series)
bounded_values <- unlist(country_all[bounded_cols], use.names = FALSE)
bounded_values <- bounded_values[!is.na(bounded_values)]
bounded_ok <- length(bounded_values) == 0 || all(bounded_values >= 0 & bounded_values <= 1)
if (!bounded_ok) {
  stop("Bounded projected prevalence is outside [0,1].", call. = FALSE)
}

write_csv(country_all, file.path(out_intermediate, "country_pm_deltaPI_inputs_histPM_PI2020.csv"), na = "")

invalid_pm_cases <- country_all %>%
  filter(invalid_pm) %>%
  select(
    source_model, member_id, scenario, scenario_label, iso3, country_name_pm,
    pm25_obs_2020_ugm3, pm25_model_present_ugm3, pm25_model_future_ugm3, invalid_pm
  )
write_csv(invalid_pm_cases, file.path(out_validation, "invalid_pm_cases_histPM_PI2020.csv"), na = "")

missing_input_cases <- country_all %>%
  filter(missing_PMobs2020 | missing_PI2020 | missing_deaths2050 | missing_employment | missing_gdp | missing_pop) %>%
  select(
    source_model, member_id, scenario, scenario_label, iso3, country_name,
    missing_PMobs2020, missing_PI2020, missing_deaths2050, missing_employment, missing_gdp, missing_pop
  )
write_csv(missing_input_cases, file.path(out_validation, "missing_input_cases_histPM_PI2020.csv"), na = "")

out_of_range <- country_all %>%
  filter(inadmissible_naive_linear) %>%
  select(
    source_model, member_id, scenario, scenario_label, iso3, country_name,
    PI2020_pct, delta_pi_pp, pproj_lin_PI0, pproj_lin_clamped_PI0,
    PI2050_pct, PI2050_prop, prevalence_below_zero, prevalence_above_one, valid_for_burden
  )
write_csv(out_of_range, file.path(out_validation, "prevalence_out_of_range_naive_linear_histPM_PI2020.csv"), na = "")

country_summary <- country_all %>%
  mutate(
    unit_type = "country",
    unit_id = iso3,
    unit_name = country_name
  ) %>%
  select(
    source_model, member_id, scenario, scenario_label,
    unit_type, unit_id, unit_name,
    objectid, iso3, country_standard, region_wb, income_grp, income_group3,
    region_code, region_name,
    pm25_base_ugm3, pm25_future_ugm3, delta_pm25_ugm3,
    pm25_obs_2020_ugm3, pm25_proj2050_ugm3, pm25_change_factor,
    pm25_model_hist_1995_2014_ugm3, pm25_model_present_ugm3, pm25_model_future_ugm3,
    delta_pm25_hist_future_ugm3, delta_pm25_present_future_ugm3,
    delta_x, delta_x_naive_hist,
    delta_pi_pp, delta_pi_prop, delta_pi_pp_ci_low, delta_pi_pp_ci_high,
    pi_change_pp, pi_reduction_pp, pi_change_pp_ci_low, pi_change_pp_ci_high,
    PI2020_pct, PI2050_pct, PI2020_prop, PI2050_prop,
    PI2050_pct_ci_low, PI2050_pct_ci_high, PI2050_prop_ci_low, PI2050_prop_ci_high,
    PI2050_pct_naive_linear, PI2050_prop_naive_linear,
    starts_with("PI0_2020_"), starts_with("PI1_2020_"), starts_with("PI2_2020_"),
    starts_with("delta_pi_pp_"), starts_with("pproj_bounded_"), starts_with("PI2050_pct_"),
    starts_with("pi_reduction_pp_"), starts_with("pproj_lin_"), starts_with("inadmissible_naive_linear_"),
    pi0_prop, pi_proj_prop, pi_proj_prop_naive_linear,
    paf_2020, paf_2050, delta_paf, paf0_formula, paf_proj,
    paf_2050_naive_linear, delta_paf_naive_linear,
    deathtotal_2022, deathtotal_2050, employment, gdp_ppp, pop_est, gdp_total,
    delta_deaths_2050, avoidable_deaths_2050, avoidable_deaths_2050_ci_low, avoidable_deaths_2050_ci_high,
    delta_deaths_2050_naive_linear, avoidable_deaths_2050_naive_linear,
    net_deaths_benefit, avoidable_deaths, deaths_per_100k,
    delta_costs_2050, saved_costs_2050, saved_costs_2050_ci_low, saved_costs_2050_ci_high,
    delta_costs_2050_naive_linear, saved_costs_2050_naive_linear,
    net_saved_costs, saved_costs, costs_per_capita, costs_share_gdp, costs_share_gdp_naive_linear,
    prevalence_below_zero, prevalence_above_one, inadmissible_naive_linear,
    starts_with("prevalence_below_zero_"), starts_with("prevalence_above_one_"),
    invalid_pm, invalid_pm_naive_hist, valid_for_burden,
    baseline_window, present_window, future_window, country_weight_basis
  )

weighted_cols <- c(
  "pm25_base_ugm3", "pm25_future_ugm3", "delta_pm25_ugm3",
  "pm25_obs_2020_ugm3", "pm25_proj2050_ugm3", "pm25_change_factor",
  "pm25_model_hist_1995_2014_ugm3", "pm25_model_present_ugm3", "pm25_model_future_ugm3",
  "delta_pm25_hist_future_ugm3", "delta_pm25_present_future_ugm3",
  "delta_x", "delta_x_naive_hist",
  "delta_pi_pp", "delta_pi_prop", "delta_pi_pp_ci_low", "delta_pi_pp_ci_high",
  "pi_change_pp", "pi_reduction_pp", "pi_change_pp_ci_low", "pi_change_pp_ci_high",
  "PI2020_pct", "PI2050_pct", "PI2020_prop", "PI2050_prop",
  "PI2050_pct_ci_low", "PI2050_pct_ci_high", "PI2050_prop_ci_low", "PI2050_prop_ci_high",
  "PI2050_pct_naive_linear", "PI2050_prop_naive_linear",
  "paf_2020", "paf_2050", "delta_paf", "paf0_formula", "paf_proj",
  "paf_2050_naive_linear", "delta_paf_naive_linear",
  "costs_share_gdp", "costs_share_gdp_naive_linear",
  paste0("delta_pi_pp_", coef_tbl$series),
  paste0("delta_pi_pp_ci_low_", coef_tbl$series),
  paste0("delta_pi_pp_ci_high_", coef_tbl$series),
  paste0("PI", 0:2, "_2020_pct"),
  paste0("PI", 0:2, "_2020_prop"),
  paste0("PI2050_pct_", coef_tbl$series),
  paste0("pproj_bounded_", coef_tbl$series),
  paste0("pi_reduction_pp_", coef_tbl$series),
  paste0("pi_reduction_pp_ci_low_", coef_tbl$series),
  paste0("pi_reduction_pp_ci_high_", coef_tbl$series)
)
weighted_cols <- intersect(unique(weighted_cols), names(country_summary))

regional_summary <- country_all %>%
  filter(valid_for_burden, !is.na(region_code), region_code != "") %>%
  group_by(source_model, member_id, scenario, scenario_label, region_order, region_code, region_name) %>%
  summarise(
    unit_type = "region",
    unit_id = first(region_code),
    unit_name = first(region_name),
    n_units = n(),
    n_valid_burden = sum(valid_for_burden, na.rm = TRUE),
    across(all_of(weighted_cols), ~weighted_mean_safe(.x, pop_est)),
    deathtotal_2022 = sum(deathtotal_2022, na.rm = TRUE),
    deathtotal_2050 = sum(deathtotal_2050, na.rm = TRUE),
    pop_est = sum(pop_est, na.rm = TRUE),
    gdp_total = sum(gdp_total, na.rm = TRUE),
    delta_deaths_2050 = sum(delta_deaths_2050, na.rm = TRUE),
    avoidable_deaths_2050 = -delta_deaths_2050,
    avoidable_deaths_2050_ci_low = sum(avoidable_deaths_2050_ci_low, na.rm = TRUE),
    avoidable_deaths_2050_ci_high = sum(avoidable_deaths_2050_ci_high, na.rm = TRUE),
    delta_deaths_2050_naive_linear = sum(delta_deaths_2050_naive_linear, na.rm = TRUE),
    avoidable_deaths_2050_naive_linear = -delta_deaths_2050_naive_linear,
    net_deaths_benefit = sum(net_deaths_benefit, na.rm = TRUE),
    avoidable_deaths = sum(avoidable_deaths, na.rm = TRUE),
    deaths_per_100k = if_else(sum(pop_est, na.rm = TRUE) > 0, sum(avoidable_deaths, na.rm = TRUE) / sum(pop_est, na.rm = TRUE) * 1e5, NA_real_),
    delta_costs_2050 = sum(delta_costs_2050, na.rm = TRUE),
    saved_costs_2050 = -delta_costs_2050,
    saved_costs_2050_ci_low = sum(saved_costs_2050_ci_low, na.rm = TRUE),
    saved_costs_2050_ci_high = sum(saved_costs_2050_ci_high, na.rm = TRUE),
    delta_costs_2050_naive_linear = sum(delta_costs_2050_naive_linear, na.rm = TRUE),
    saved_costs_2050_naive_linear = -delta_costs_2050_naive_linear,
    net_saved_costs = sum(net_saved_costs, na.rm = TRUE),
    saved_costs = sum(saved_costs, na.rm = TRUE),
    costs_per_capita = if_else(sum(pop_est, na.rm = TRUE) > 0, sum(saved_costs, na.rm = TRUE) / sum(pop_est, na.rm = TRUE), NA_real_),
    costs_share_gdp = if_else(sum(gdp_total, na.rm = TRUE) > 0, 100 * sum(saved_costs, na.rm = TRUE) / sum(gdp_total, na.rm = TRUE), NA_real_),
    costs_share_gdp_naive_linear = if_else(sum(gdp_total, na.rm = TRUE) > 0, 100 * sum(saved_costs_2050_naive_linear, na.rm = TRUE) / sum(gdp_total, na.rm = TRUE), NA_real_),
    n_below_zero = sum(prevalence_below_zero & valid_for_burden, na.rm = TRUE),
    n_above_one = sum(prevalence_above_one & valid_for_burden, na.rm = TRUE),
    n_inadmissible_naive_linear = sum(inadmissible_naive_linear & valid_for_burden, na.rm = TRUE),
    n_invalid_pm = sum(invalid_pm, na.rm = TRUE),
    baseline_window = first(baseline_window),
    present_window = first(present_window),
    future_window = first(future_window),
    .groups = "drop"
  ) %>%
  select(-region_order)

global_summary <- country_all %>%
  filter(valid_for_burden) %>%
  group_by(source_model, member_id, scenario, scenario_label) %>%
  summarise(
    unit_type = "global",
    unit_id = "GLOBAL",
    unit_name = "Global",
    n_units = n(),
    n_valid_burden = sum(valid_for_burden, na.rm = TRUE),
    across(all_of(weighted_cols), ~weighted_mean_safe(.x, pop_est)),
    deathtotal_2022 = sum(deathtotal_2022, na.rm = TRUE),
    deathtotal_2050 = sum(deathtotal_2050, na.rm = TRUE),
    pop_est = sum(pop_est, na.rm = TRUE),
    gdp_total = sum(gdp_total, na.rm = TRUE),
    delta_deaths_2050 = sum(delta_deaths_2050, na.rm = TRUE),
    avoidable_deaths_2050 = -delta_deaths_2050,
    avoidable_deaths_2050_ci_low = sum(avoidable_deaths_2050_ci_low, na.rm = TRUE),
    avoidable_deaths_2050_ci_high = sum(avoidable_deaths_2050_ci_high, na.rm = TRUE),
    delta_deaths_2050_naive_linear = sum(delta_deaths_2050_naive_linear, na.rm = TRUE),
    avoidable_deaths_2050_naive_linear = -delta_deaths_2050_naive_linear,
    net_deaths_benefit = sum(net_deaths_benefit, na.rm = TRUE),
    avoidable_deaths = sum(avoidable_deaths, na.rm = TRUE),
    deaths_per_100k = if_else(sum(pop_est, na.rm = TRUE) > 0, sum(avoidable_deaths, na.rm = TRUE) / sum(pop_est, na.rm = TRUE) * 1e5, NA_real_),
    delta_costs_2050 = sum(delta_costs_2050, na.rm = TRUE),
    saved_costs_2050 = -delta_costs_2050,
    saved_costs_2050_ci_low = sum(saved_costs_2050_ci_low, na.rm = TRUE),
    saved_costs_2050_ci_high = sum(saved_costs_2050_ci_high, na.rm = TRUE),
    delta_costs_2050_naive_linear = sum(delta_costs_2050_naive_linear, na.rm = TRUE),
    saved_costs_2050_naive_linear = -delta_costs_2050_naive_linear,
    net_saved_costs = sum(net_saved_costs, na.rm = TRUE),
    saved_costs = sum(saved_costs, na.rm = TRUE),
    costs_per_capita = if_else(sum(pop_est, na.rm = TRUE) > 0, sum(saved_costs, na.rm = TRUE) / sum(pop_est, na.rm = TRUE), NA_real_),
    costs_share_gdp = if_else(sum(gdp_total, na.rm = TRUE) > 0, 100 * sum(saved_costs, na.rm = TRUE) / sum(gdp_total, na.rm = TRUE), NA_real_),
    costs_share_gdp_naive_linear = if_else(sum(gdp_total, na.rm = TRUE) > 0, 100 * sum(saved_costs_2050_naive_linear, na.rm = TRUE) / sum(gdp_total, na.rm = TRUE), NA_real_),
    share_deaths2050_pct = 100 * delta_deaths_2050 / deathtotal_2050,
    n_below_zero = sum(prevalence_below_zero & valid_for_burden, na.rm = TRUE),
    n_above_one = sum(prevalence_above_one & valid_for_burden, na.rm = TRUE),
    n_inadmissible_naive_linear = sum(inadmissible_naive_linear & valid_for_burden, na.rm = TRUE),
    n_invalid_pm = sum(invalid_pm, na.rm = TRUE),
    baseline_window = first(baseline_window),
    present_window = first(present_window),
    future_window = first(future_window),
    .groups = "drop"
  )

write_csv(country_summary, file.path(out_final, "country_summary_histPM_PI2020.csv"), na = "")
write_csv(regional_summary, file.path(out_final, "regional_summary_histPM_PI2020.csv"), na = "")
write_csv(global_summary, file.path(out_final, "global_summary_histPM_PI2020.csv"), na = "")

deltaPI_by_model_unit_scenario <- bind_rows(
  country_summary %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, pm25_base_ugm3, pm25_future_ugm3, delta_pm25_ugm3, delta_x, delta_pi_pp, pi_reduction_pp, PI2020_pct, PI2050_pct, pop_est),
  regional_summary %>% mutate(region_code = unit_id, region_name = unit_name) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, pm25_base_ugm3, pm25_future_ugm3, delta_pm25_ugm3, delta_x, delta_pi_pp, pi_reduction_pp, PI2020_pct, PI2050_pct, pop_est),
  global_summary %>% mutate(region_code = NA_character_, region_name = NA_character_) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, pm25_base_ugm3, pm25_future_ugm3, delta_pm25_ugm3, delta_x, delta_pi_pp, pi_reduction_pp, PI2020_pct, PI2050_pct, pop_est)
) %>% arrange(source_model, scenario, unit_type, unit_id)

deaths_by_model_unit_scenario <- bind_rows(
  country_summary %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, paf_2020, paf_2050, delta_paf, deathtotal_2050, delta_deaths_2050, avoidable_deaths_2050, pop_est),
  regional_summary %>% mutate(region_code = unit_id, region_name = unit_name) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, paf_2020, paf_2050, delta_paf, deathtotal_2050, delta_deaths_2050, avoidable_deaths_2050, pop_est),
  global_summary %>% mutate(region_code = NA_character_, region_name = NA_character_) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, paf_2020, paf_2050, delta_paf, deathtotal_2050, delta_deaths_2050, avoidable_deaths_2050, pop_est)
) %>% arrange(source_model, scenario, unit_type, unit_id)

costs_by_model_unit_scenario <- bind_rows(
  country_summary %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, delta_deaths_2050, delta_costs_2050, saved_costs_2050, pop_est),
  regional_summary %>% mutate(region_code = unit_id, region_name = unit_name) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, delta_deaths_2050, delta_costs_2050, saved_costs_2050, pop_est),
  global_summary %>% mutate(region_code = NA_character_, region_name = NA_character_) %>% select(source_model, member_id, scenario, scenario_label, unit_type, unit_id, unit_name, region_code, region_name, delta_deaths_2050, delta_costs_2050, saved_costs_2050, pop_est)
) %>% arrange(source_model, scenario, unit_type, unit_id)

write_csv(deltaPI_by_model_unit_scenario, file.path(out_final, "deltaPI_by_model_unit_scenario.csv"), na = "")
write_csv(deaths_by_model_unit_scenario, file.path(out_final, "deaths_by_model_unit_scenario.csv"), na = "")
write_csv(costs_by_model_unit_scenario, file.path(out_final, "costs_by_model_unit_scenario.csv"), na = "")

summarise_ensemble <- function(df, group_cols, value_cols) {
  safe_stat <- function(fun) {
    force(fun)
    function(x) if (all(is.na(x))) NA_real_ else fun(x, na.rm = TRUE)
  }
  df %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      n_models = n_distinct(source_model),
      across(
        all_of(value_cols),
        list(
          mean = safe_stat(mean),
          median = safe_stat(stats::median),
          min = safe_stat(min),
          max = safe_stat(max)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

ensemble_group_cols <- c("scenario", "scenario_label", "unit_type", "unit_id", "unit_name")
deltaPI_ensemble_summary <- summarise_ensemble(deltaPI_by_model_unit_scenario, ensemble_group_cols, c("pm25_base_ugm3", "pm25_future_ugm3", "delta_pm25_ugm3", "delta_x", "delta_pi_pp", "pi_reduction_pp"))
deaths_ensemble_summary <- summarise_ensemble(deaths_by_model_unit_scenario, ensemble_group_cols, c("paf_2020", "paf_2050", "delta_paf", "deathtotal_2050", "delta_deaths_2050", "avoidable_deaths_2050"))
costs_ensemble_summary <- summarise_ensemble(costs_by_model_unit_scenario, ensemble_group_cols, c("delta_deaths_2050", "delta_costs_2050", "saved_costs_2050"))

write_csv(deltaPI_ensemble_summary, file.path(out_final, "deltaPI_ensemble_summary.csv"), na = "")
write_csv(deaths_ensemble_summary, file.path(out_final, "deaths_ensemble_summary.csv"), na = "")
write_csv(costs_ensemble_summary, file.path(out_final, "costs_ensemble_summary.csv"), na = "")

bounded_global <- global_summary %>%
  transmute(
    route = "bounded",
    source_model, member_id, scenario, scenario_label,
    deaths_m = avoidable_deaths_2050 / 1e6,
    costs_bn = saved_costs_2050 / 1e9,
    costs_share_gdp
  )

naive_global <- global_summary %>%
  transmute(
    route = "naive_linear",
    source_model, member_id, scenario, scenario_label,
    deaths_m = avoidable_deaths_2050_naive_linear / 1e6,
    costs_bn = saved_costs_2050_naive_linear / 1e9,
    costs_share_gdp = costs_share_gdp_naive_linear
  )

sensitivity_global <- bind_rows(bounded_global, naive_global) %>%
  mutate(route = factor(route, levels = c("bounded", "naive_linear"))) %>%
  arrange(scenario, route)

write_csv(sensitivity_global, file.path(out_final, "sensitivity_naive_linear_vs_bounded_global.csv"), na = "")
write_csv(sensitivity_global, file.path(out_derived, "pm25_sensitivity_naive_linear_vs_bounded.csv"), na = "")
write_simple_tex_table(sensitivity_global, file.path(out_tables, "Table_PM25_sensitivity_naive_linear_vs_bounded.tex"))

old_headline_reference <- if (
  nrow(old_comparison) > 0 &&
    all(c("old_deaths_m", "old_costs_bn", "old_costs_share_gdp", "old_n_below_zero", "old_n_above_one") %in% names(old_comparison))
) {
  old_comparison %>%
    transmute(
      source_model, member_id, scenario,
      old_scenario_label = dplyr::coalesce(old_scenario_label, scenario_label),
      old_deaths_m, old_costs_bn, old_costs_share_gdp,
      old_n_below_zero, old_n_above_one
    )
} else if (nrow(old_global) > 0) {
  old_global %>%
    transmute(
      source_model, member_id, scenario,
      old_scenario_label = scenario_label,
      old_deaths_m = avoidable_deaths_2050 / 1e6,
      old_costs_bn = saved_costs_2050 / 1e9,
      old_costs_share_gdp = costs_share_gdp,
      old_n_below_zero = n_below_zero,
      old_n_above_one = n_above_one
    )
} else {
  tibble::tibble()
}

if (nrow(old_headline_reference) > 0) {
  comparison_global <- global_summary %>%
    left_join(
      old_headline_reference,
      by = c("source_model", "member_id", "scenario")
    ) %>%
    transmute(
      source_model, member_id, scenario, scenario_label,
      old_scenario_label,
      old_deaths_m, new_deaths_m = avoidable_deaths_2050 / 1e6,
      deaths_m_change = new_deaths_m - old_deaths_m,
      old_costs_bn, new_costs_bn = saved_costs_2050 / 1e9,
      costs_bn_change = new_costs_bn - old_costs_bn,
      old_costs_share_gdp, new_costs_share_gdp = costs_share_gdp,
      costs_share_gdp_change = new_costs_share_gdp - old_costs_share_gdp,
      old_n_below_zero, old_n_above_one,
      new_n_inadmissible_naive_linear = n_inadmissible_naive_linear
    )
  write_csv(comparison_global, old_comparison_path, na = "")
} else {
  comparison_global <- tibble::tibble()
}

naive_flags_valid <- country_summary %>%
  filter(valid_for_burden, inadmissible_naive_linear) %>%
  select(scenario, scenario_label, iso3, unit_name, PI2020_pct, pproj_lin_PI0, pproj_lin_clamped_PI0, PI2050_pct)
write_csv(naive_flags_valid, file.path(out_validation, "naive_linear_inadmissible_countries.csv"), na = "")

flag_counts <- naive_flags_valid %>%
  count(scenario, scenario_label, name = "n_inadmissible_naive_linear")

headline <- bounded_global %>%
  mutate(
    line = sprintf(
      "- %s: %.3f million deaths, US$%.2f billion, %.4f%% GDP",
      scenario_label, deaths_m, costs_bn, costs_share_gdp
    )
  ) %>%
  pull(line)

flag_lines <- if (nrow(flag_counts) > 0) {
  sprintf("- %s: %d", flag_counts$scenario_label, flag_counts$n_inadmissible_naive_linear)
} else {
  "- None"
}

spot_check <- country_summary %>%
  filter(iso3 %in% c("CHN", "DEU")) %>%
  select(iso3, unit_name, scenario_label, PI2020_pct, PI2050_pct, PI2050_prop, pproj_lin_PI0, inadmissible_naive_linear)
spot_lines <- if (nrow(spot_check) > 0) {
  sprintf(
    "- %s %s: bounded PI2050 = %.3f%% (prop %.5f); naive raw = %.5f; naive inadmissible = %s",
    spot_check$iso3,
    spot_check$scenario_label,
    spot_check$PI2050_pct,
    spot_check$PI2050_prop,
    spot_check$pproj_lin_PI0,
    spot_check$inadmissible_naive_linear
  )
} else {
  "- China/Germany rows not found"
}

qa_lines <- c(
  "# PM2.5 burden projection QA",
  "",
  paste0("Generated: ", Sys.time()),
  "",
  "## Bounded prevalence",
  paste0("- All bounded projected prevalence columns in [0,1]: ", bounded_ok),
  paste0("- Bounded columns checked: ", paste(bounded_cols, collapse = ", ")),
  "",
  "## Naive-linear inadmissible country-scenario cells",
  flag_lines,
  paste0("- Total valid burden cells flagged: ", nrow(naive_flags_valid)),
  "",
  "## Bounded global headlines",
  headline,
  "",
  "## China/Germany spot check",
  spot_lines,
  "",
  "## RR note",
  paste0("- RR_ACM = ", rr_acm, ". All-cause-mortality relative risk read from code/00_config/pipeline_parameters.csv (parameter rr_acm).")
)
writeLines(qa_lines, file.path(out_validation, "qa_bounded_projection_report.md"), useBytes = TRUE)

message("2020-aligned bounded histPM + PI2020 burden route exported successfully.")
