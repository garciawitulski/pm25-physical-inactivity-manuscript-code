#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tidyr)
})

detect_year_var <- function(df) {
  if ("year" %in% names(df)) return("year")
  if ("año" %in% names(df)) return("año")
  candidates <- names(df)[vapply(df, is.numeric, logical(1))]
  for (v in candidates) {
    vals <- df[[v]]
    vals <- vals[!is.na(vals)]
    if (!length(vals)) next
    if (min(vals) >= 1990 && max(vals) <= 2100) {
      k <- length(unique(vals))
      if (k >= 10 && k <= 100) return(v)
    }
  }
  stop("Could not identify year variable.")
}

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

scenario_map_default <- function() {
  c(RCP26 = "SSP1-2.6", RCP45 = "SSP2-4.5", RCP85 = "SSP5-8.5")
}

paf_fun <- function(p, rr) {
  (p * (rr - 1)) / (1 + p * (rr - 1))
}

weighted_mean_safe <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NA_real_)
  stats::weighted.mean(x[ok], w[ok], na.rm = TRUE)
}
