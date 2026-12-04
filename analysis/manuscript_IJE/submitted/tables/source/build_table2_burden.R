# Table 2 (burden by region), submitted version of the IJE manuscript.
#
# Reproduces exactly the aggregation used for Figure 4 of the earlier version
# (R/figures_02_04.R at the repository root, figT1_burden_by_region):
# country rows with finite avoidable deaths, saved costs and GDP and a
# non-missing World Bank region are summed by region and scenario, and the share
# of GDP is 100 * sum(saved costs) / sum(gdp_total).
#
# In addition, it sums the country-level 95% interval bounds that the pipeline
# already propagated from the benchmark IV coefficient (beta +/- 1.96 SE).
# Before using them, it checks that the summed bounds reproduce
# the global interval in global_summary_histPM_PI2020.csv, which the pipeline
# computed independently. No model is re-estimated.
#
# Usage (path relative to the project root; the script can be run from any folder):
#   Rscript manuscript_IJE/submitted/tables/source/build_table2_burden.R
#
# Inputs are read relative to the project root (the folder analysis/ of the
# repository), resolved from the location of this script; set the environment
# variable PM25_ANALYSIS_ROOT to read them from another folder. The outputs
# (table2_burden_full_precision.csv and table2_check.json) are written next to
# this script. table_helpers.R has to be in the same folder.

options(stringsAsFactors = FALSE)
script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else getwd()
})
if (!file.exists(file.path(script_dir, "table_helpers.R"))) {
  stop("table_helpers.R not found in ", script_dir,
       "\nRun this script with Rscript, or from the folder that holds it.", call. = FALSE)
}
source(file.path(script_dir, "table_helpers.R"))

# Project root (analysis/): PM25_ANALYSIS_ROOT if set, otherwise four levels above this script.
root <- Sys.getenv("PM25_ANALYSIS_ROOT", unset = "")
if (!nzchar(root)) {
  root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."), winslash = "/", mustWork = FALSE)
}
scen_csv <- file.path(root, "outputs", "derived", "pm25_country_scenario_figure_data.csv")
glob_csv <- file.path(root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020", "final",
                      "global_summary_histPM_PI2020.csv")
for (f in c(scen_csv, glob_csv)) {
  if (!file.exists(f)) {
    stop("Input file not found: ", f,
         "\nCopy it under the project root or set PM25_ANALYSIS_ROOT (see analysis/README.md).", call. = FALSE)
  }
}
out_dir <- script_dir

need_columns <- function(data, columns, path) {
  missing <- setdiff(columns, names(data))
  if (length(missing)) stop("Columns not found in ", path, ": ", paste(missing, collapse = ", "), call. = FALSE)
}

kahan_sum <- function(x) {
  # Compensated (Kahan) sum of the non-missing values, in the order given
  total <- 0
  comp <- 0
  for (v in x[!is.na(x)]) {
    y <- v - comp
    t <- total + y
    comp <- (t - total) - y
    if (is.nan(comp)) comp <- 0
    total <- t
  }
  total
}

n_unique <- function(x) length(unique(x[!is.na(x)]))

cols <- c("avoidable_deaths_2050", "avoidable_deaths_2050_ci_low", "avoidable_deaths_2050_ci_high",
          "saved_costs_2050", "saved_costs_2050_ci_low", "saved_costs_2050_ci_high", "gdp_total")

scen_na <- c(CSV_NA, ".")
raw <- read_csv_text(scen_csv)
need_columns(raw, c(cols, "region_wb", "scenario", "objectid"), scen_csv)
d <- data.frame(region_wb = raw$region_wb, scenario = raw$scenario)
d$region_wb[d$region_wb %in% scen_na] <- NA
d$scenario[d$scenario %in% scen_na] <- NA
d$objectid <- csv_column(raw$objectid, scen_na)
for (v in cols) d[[v]] <- csv_number(raw[[v]], scen_na)      # text that is not a number becomes missing
# Columns written as whole numbers without missing values: their sums are written as whole numbers
whole_cols <- cols[vapply(cols, function(v) whole_column(raw[[v]], scen_na), TRUE)]
keep <- !is.na(d$avoidable_deaths_2050) & !is.na(d$saved_costs_2050) & !is.na(d$gdp_total) &
  !is.na(d$region_wb) & nchar(d$region_wb) > 0
d <- d[keep, ]

scenarios <- sort(unique(d$scenario[!is.na(d$scenario)]), method = "radix")
regions <- sort(unique(d$region_wb), method = "radix")
per_scenario <- vapply(scenarios, function(s) n_unique(d$objectid[which(d$scenario == s)]), 0L)
cat("rows kept: ", nrow(d), " | countries per scenario: {",
    paste0("'", scenarios, "': ", per_scenario, collapse = ", "), "}\n", sep = "")

# Are the interval columns ordered consistently (low <= point <= high) in every country?
for (base in c("avoidable_deaths_2050", "saved_costs_2050")) {
  lo <- d[[paste0(base, "_ci_low")]]
  hi <- d[[paste0(base, "_ci_high")]]
  swapped <- sum(lo > hi, na.rm = TRUE)
  smaller <- ifelse(!is.na(lo) & !is.na(hi) & hi < lo, hi, lo)
  larger <- ifelse(!is.na(lo) & !is.na(hi) & hi > lo, hi, lo)
  outside <- sum((d[[base]] < smaller - 1e-6) | (d[[base]] > larger + 1e-6), na.rm = TRUE)
  cat(base, ": rows with low>high = ", swapped, "; point outside [low,high] = ", outside, "\n", sep = "")
}

# Sums by scenario (global) and by region and scenario, in the row order of the file
sum_rows <- function(scenario, region, rows) {
  data.frame(scenario = scenario, as.list(vapply(cols, function(v) kahan_sum(d[[v]][rows]), 0)),
             region_wb = region)
}
glob <- lapply(scenarios, function(s) sum_rows(s, "Global", which(d$scenario == s)))
agg <- list()
for (r in regions) {
  for (s in scenarios) {
    rows <- which(d$region_wb == r & d$scenario == s)
    if (length(rows)) agg[[length(agg) + 1]] <- sum_rows(s, r, rows)
  }
}
full <- do.call(rbind, c(glob, agg))
full$gdp_pct <- 100 * full$saved_costs_2050 / full$gdp_total
full$gdp_pct_ci_low <- 100 * full$saved_costs_2050_ci_low / full$gdp_total
full$gdp_pct_ci_high <- 100 * full$saved_costs_2050_ci_high / full$gdp_total
full$n_countries <- vapply(seq_len(nrow(full)), function(i) {
  n_unique(d$objectid[which(d$scenario == full$scenario[i] &
                              (full$region_wb[i] == "Global" | d$region_wb == full$region_wb[i]))])
}, 0L)

# Check against the independently computed global summary
g_raw <- read_csv_text(glob_csv)
check_cols <- cols[1:6]
need_columns(g_raw, c("scenario", check_cols, "costs_share_gdp"), glob_csv)
g <- data.frame(scenario = g_raw$scenario)
g$scenario[g$scenario %in% CSV_NA] <- NA
for (v in c(check_cols, "costs_share_gdp")) g[[v]] <- csv_number(g_raw[[v]])
checks <- list()
for (i in seq_len(nrow(g))) {
  mine <- full[which(full$region_wb == "Global" & full$scenario == g$scenario[i]), ]
  if (!nrow(mine)) stop("Scenario of ", glob_csv, " not found in ", scen_csv, ": ", g$scenario[i], call. = FALSE)
  mine <- mine[1, ]
  for (v in check_cols) {
    rel <- abs(mine[[v]] - g[[v]][i]) / abs(g[[v]][i])
    checks[[length(checks) + 1]] <- list(g$scenario[i], v, mine[[v]], g[[v]][i], rel)
  }
  checks[[length(checks) + 1]] <- list(g$scenario[i], "costs_share_gdp(%)", mine$gdp_pct, g$costs_share_gdp[i],
                                       abs(mine$gdp_pct - g$costs_share_gdp[i]) / abs(g$costs_share_gdp[i]))
}
cat("\nCheck: sum of country values vs global_summary_histPM_PI2020.csv\n")
pad <- function(s, width) paste0(s, strrep(" ", max(width - nchar(s), 0)))
maxrel <- 0
for (k in checks) {
  if (!is.na(k[[5]]) && k[[5]] > maxrel) maxrel <- k[[5]]
  cat("  ", pad(k[[1]], 6), " ", pad(k[[2]], 32), " summed=", format_fixed(k[[3]], 3, big.mark = ","),
      " global_file=", format_fixed(k[[4]], 3, big.mark = ","), " relerr=", format_sci(k[[5]], 2), "\n", sep = "")
}
maxrel_text <- if (maxrel == 0) "0" else format_shortest(maxrel)
cat("max relative difference: ", maxrel_text, "\n", sep = "")
json_number <- if (is.infinite(maxrel)) "Infinity" else maxrel_text   # JSON has no infinity; non-standard token

csv_cell <- function(v, whole) ifelse(is.na(v), "", if (whole && is.finite(v)) format_fixed(v, 0) else value_text(v))
lines <- c(csv_line(names(full)),
           vapply(seq_len(nrow(full)), function(i) {
             csv_line(vapply(names(full), function(v) csv_cell(full[[v]][i], v %in% whole_cols), "", USE.NAMES = FALSE))
           }, ""))
write_text(paste0(paste(lines, collapse = "\n"), "\n"), file.path(out_dir, "table2_burden_full_precision.csv"))
write_text(paste0("{\"max_rel_diff_vs_global_summary\": ", json_number, "}"), file.path(out_dir, "table2_check.json"))

# Summary on the console: text right-aligned; numbers with six decimals, or in scientific notation
# when the fixed form would be wider than twelve characters or would hide values below 1e-6
show_number <- function(v) {
  if (is.integer(v)) return(ifelse(v < 0, as.character(v), paste0(" ", v)))
  signed <- function(txt) ifelse(is.na(v), "NaN", ifelse(startsWith(txt, "-"), txt, paste0(" ", txt)))
  out <- signed(format_fixed(v, 6))
  a <- abs(v[!is.na(v)])
  if (any(a < 1e-6 & a > 0) || (max(nchar(out)) > 12 && any(a > 1e6))) return(signed(format_sci(v, 6)))
  num <- grepl("^\\s*[+-]?[0-9]+\\.[0-9]*$", out)
  while (any(num) && all(endsWith(out[num], "0"))) out[num] <- substr(out[num], 1, nchar(out[num]) - 1)
  ifelse(num & endsWith(out, "."), paste0(out, "0"), out)
}
show <- c("region_wb", "scenario", "n_countries", "avoidable_deaths_2050", "avoidable_deaths_2050_ci_low",
          "avoidable_deaths_2050_ci_high", "saved_costs_2050", "gdp_pct")
right <- function(s) paste0(strrep(" ", max(nchar(s)) - nchar(s)), s)
index <- as.character(seq_len(nrow(full)) - 1L)
index <- paste0(c("", index), strrep(" ", max(nchar(index)) - nchar(c("", index))))
body <- lapply(show, function(v) {
  right(if (is.character(full[[v]])) c(v, paste0(" ", full[[v]])) else c(paste0(" ", v), show_number(full[[v]])))
})
cat("\n ", paste(do.call(paste, c(list(index), body)), collapse = "\n"), "\n", sep = "")
