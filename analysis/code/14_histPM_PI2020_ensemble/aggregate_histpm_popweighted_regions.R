#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(sf)
  library(stringr)
  library(tidyr)
  library(terra)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

# Companion project (not distributed with this repository): a separate project
# on climate change and physical inactivity that holds the country boundaries
# and the population raster read below. By default it is expected in a folder
# with the name below, next to the project root (analysis/); set the
# environment variable PM25_COMPANION_ROOT to use another location.
companion_root <- Sys.getenv("PM25_COMPANION_ROOT", unset = "")
if (!nzchar(companion_root)) {
  companion_root <- file.path(repo_root, "..", "Climate change and Physical inactivity")
}
if (!dir.exists(companion_root)) {
  stop("Companion project folder not found: ", companion_root,
       ". Set the environment variable PM25_COMPANION_ROOT.", call. = FALSE)
}
climate_root <- normalizePath(companion_root, winslash = "/", mustWork = TRUE)

out_root <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020")
out_intermediate <- file.path(out_root, "intermediate")
out_validation <- file.path(out_root, "validation")
dir.create(out_intermediate, recursive = TRUE, showWarnings = FALSE)
dir.create(out_validation, recursive = TRUE, showWarnings = FALSE)

grid_in <- file.path(out_intermediate, "grid_pm_by_model.csv")
shape_in <- file.path(climate_root, "WB_countries_Admin0_10m", "WB_countries_Admin0_10m.shp")
pop_in <- file.path(climate_root, "Population data", "landscan-global-2010.tif")
region_def_do <- file.path(repo_root, "projection_PM25_to_PI_annexstyle.do")

if (!file.exists(grid_in)) stop("Missing grid input: ", grid_in)
if (!file.exists(shape_in)) stop("Missing Climate shapefile: ", shape_in)
if (!file.exists(pop_in)) stop("Missing Climate population raster: ", pop_in)

parse_region_defs <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  start <- which(trimws(lines) == "input str5 region_code int region_order str150 region_name strL member_list")
  if (!length(start)) stop("Could not find region definitions in projection do-file.")
  end <- which(seq_along(lines) > start[1] & trimws(lines) == "end")[1]
  block <- trimws(lines[(start[1] + 1):(end - 1)])
  pattern <- '^"([^"]+)"\\s+(\\d+)\\s+"([^"]+)"\\s+"([^"]+)"$'
  mat <- stringr::str_match(block, pattern)
  mat <- mat[!is.na(mat[, 1]), , drop = FALSE]
  tibble(
    region_code = mat[, 2],
    region_order = as.integer(mat[, 3]),
    region_name = mat[, 4],
    member_list = mat[, 5]
  )
}

weighted_or_fallback <- function(x, pop_w, area_w) {
  ok_x <- !is.na(x)
  pop_use <- ifelse(is.na(pop_w) | pop_w <= 0, 0, pop_w)
  if (sum(pop_use[ok_x], na.rm = TRUE) > 0) {
    return(weighted.mean(x[ok_x], w = pop_use[ok_x], na.rm = TRUE))
  }
  area_use <- ifelse(is.na(area_w) | area_w <= 0, 1, area_w)
  weighted.mean(x[ok_x], w = area_use[ok_x], na.rm = TRUE)
}

region_defs <- parse_region_defs(region_def_do)
region_members <- region_defs %>%
  separate_rows(member_list, sep = "\\s+") %>%
  transmute(
    region_code,
    region_order,
    region_name,
    iso3 = str_to_upper(member_list)
  ) %>%
  filter(iso3 != "") %>%
  distinct()

target_iso3 <- sort(unique(region_members$iso3))

grid <- read_csv(grid_in, show_col_types = FALSE)

points <- grid %>%
  distinct(source_model, member_id, grid_id, lon, lat, grid_weight) %>%
  arrange(source_model, member_id, grid_id)

points_sf <- st_as_sf(points, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

countries <- st_read(shape_in, quiet = TRUE) %>%
  st_make_valid() %>%
  st_transform(4326) %>%
  transmute(
    iso3 = str_to_upper(ISO_A3),
    country_name = NAME_EN,
    pop_est = as.numeric(POP_EST),
    geometry
  ) %>%
  filter(iso3 %in% target_iso3, iso3 != "-99")

joined <- st_join(points_sf, countries, left = TRUE, join = st_intersects) %>%
  st_drop_geometry() %>%
  arrange(source_model, member_id, grid_id, iso3) %>%
  group_by(source_model, member_id, grid_id) %>%
  slice(1) %>%
  ungroup() %>%
  select(source_model, member_id, grid_id, lon, lat, grid_weight, iso3, country_name, pop_est)

assigned_keys <- joined %>%
  filter(!is.na(iso3)) %>%
  transmute(source_model, member_id, grid_id) %>%
  distinct()

missing_iso <- region_members %>%
  distinct(iso3) %>%
  anti_join(joined %>% filter(!is.na(iso3)) %>% distinct(iso3), by = "iso3") %>%
  pull(iso3)

fallback_rows <- tibble()
if (length(missing_iso) > 0) {
  rep_pts <- st_point_on_surface(countries %>% filter(iso3 %in% missing_iso))
  nearest_idx <- st_nearest_feature(rep_pts, points_sf)
  nearest_grid <- points[nearest_idx, c("source_model", "member_id", "grid_id", "lon", "lat", "grid_weight")]
  rep_attr <- rep_pts %>% st_drop_geometry() %>% select(iso3, country_name, pop_est)
  fallback_rows <- bind_cols(nearest_grid, rep_attr)
}

map_df <- joined %>%
  filter(!is.na(iso3)) %>%
  distinct(source_model, member_id, grid_id, iso3, .keep_all = TRUE)
if (nrow(fallback_rows) > 0) {
  map_df <- bind_rows(map_df, fallback_rows %>% distinct(source_model, member_id, grid_id, iso3, .keep_all = TRUE))
}

pop_rast <- terra::rast(pop_in)
pop_vals <- terra::extract(pop_rast, terra::vect(points_sf))
pop_col <- names(pop_vals)[2]
points_pop <- points %>%
  mutate(pop_sample = as.numeric(pop_vals[[pop_col]]))

map_df <- map_df %>%
  left_join(points_pop %>% select(source_model, member_id, grid_id, pop_sample), by = c("source_model", "member_id", "grid_id")) %>%
  mutate(pop_sample = if_else(is.na(pop_sample) | pop_sample < 0, 0, pop_sample))

grid_country <- grid %>%
  left_join(map_df, by = c("source_model", "member_id", "grid_id", "lon", "lat", "grid_weight")) %>%
  filter(!is.na(iso3))

country_out <- grid_country %>%
  group_by(source_model, member_id, iso3, country_name, pop_est, scenario, scenario_experiment, baseline_window, present_window, future_window) %>%
  summarise(
    pm25_model_base_ugm3 = weighted_or_fallback(pm25_model_base_ugm3, pop_sample, grid_weight),
    pm25_model_present_ugm3 = weighted_or_fallback(pm25_model_present_ugm3, pop_sample, grid_weight),
    pm25_model_future_ugm3 = weighted_or_fallback(pm25_model_future_ugm3, pop_sample, grid_weight),
    delta_pm25_ugm3 = weighted_or_fallback(delta_pm25_pop_exposed_ugm3, pop_sample, grid_weight),
    delta_pm25_present_future_ugm3 = weighted_or_fallback(delta_pm25_present_future_ugm3, pop_sample, grid_weight),
    n_grid_cells = n_distinct(grid_id),
    country_pop_weight_sum = sum(pop_sample, na.rm = TRUE),
    country_weight_basis = if_else(sum(pop_sample, na.rm = TRUE) > 0, "LandScan2010_point_weight", "area_fallback"),
    .groups = "drop"
  )

region_country <- region_members %>%
  left_join(country_out, by = "iso3") %>%
  mutate(region_weight = if_else(!is.na(country_pop_weight_sum) & country_pop_weight_sum > 0, country_pop_weight_sum, pop_est))

unmatched <- region_members %>% anti_join(country_out %>% distinct(iso3), by = "iso3")
write_csv(unmatched, file.path(out_validation, "unmatched_region_members_histPM_PI2020.csv"))

region_out <- region_country %>%
  filter(!is.na(delta_pm25_ugm3), !is.na(region_weight), region_weight > 0) %>%
  group_by(source_model, member_id, region_order, region_code, region_name, scenario, scenario_experiment) %>%
  summarise(
    PM25_model_base_ugm3 = weighted.mean(pm25_model_base_ugm3, region_weight, na.rm = TRUE),
    PM25_model_present_ugm3 = weighted.mean(pm25_model_present_ugm3, region_weight, na.rm = TRUE),
    PM25_model_future_ugm3 = weighted.mean(pm25_model_future_ugm3, region_weight, na.rm = TRUE),
    delta_pm25_ugm3 = weighted.mean(delta_pm25_ugm3, region_weight, na.rm = TRUE),
    delta_pm25_present_future_ugm3 = weighted.mean(delta_pm25_present_future_ugm3, region_weight, na.rm = TRUE),
    n_valid_countries = n_distinct(iso3),
    pop_weight_sum = sum(region_weight, na.rm = TRUE),
    n_fallback_countries = sum(country_weight_basis == "area_fallback", na.rm = TRUE),
    baseline_window = first(baseline_window),
    present_window = first(present_window),
    future_window = first(future_window),
    .groups = "drop"
  ) %>%
  mutate(
    weight_basis = "LandScan2010 at CMIP6 grid centroids within Climate WB country shapefile; country weights fallback to area only when sampled population sums to zero",
    climate_shapefile = shape_in,
    climate_population_raster = pop_in
  ) %>%
  arrange(source_model, region_order, scenario)

write_csv(country_out, file.path(out_intermediate, "pm_country_by_model.csv"))
write_csv(region_out, file.path(out_intermediate, "pm_region_by_model.csv"))

message("Population-weighted country and region PM outputs for histPM_PI2020 exported successfully.")
