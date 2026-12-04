#!/usr/bin/env Rscript

# Grid-level PM2.5 concentrations from the CMIP6 files of each model that is complete locally.
#
# For each model, the script takes the first ensemble member (in the byte order of the member
# labels, so r10i1p1f1 comes before r2i1p1f1) whose files cover all the required periods, averages
# the PM2.5 mass mixing ratio at the first model level (mmrpm2p5), surface pressure (ps) and
# near-surface air temperature (tas) over 1995-2014 (historical run) and over 2015-2024 and
# 2040-2059 (SSP1-2.6, SSP2-4.5 and SSP5-8.5), and converts the mixing ratio to a concentration in
# ug/m3:
#   concentration = mixing ratio * pressure / (gas constant of dry air * temperature) * 1e9
#
# Usage:
#   Rscript code/14_histPM_PI2020_ensemble/build_histpm_model_grids.R
#
# The project root (the folder analysis/ of the repository) is found from the location of this
# script. The CMIP6 files are read from the subfolders of "PM2.5 projections/cmip6_raw" under the
# project root, or of the folder given in the environment variable PM25_CMIP6_DIR. Their names
# follow the CMIP6 convention:
#   <variable>_<table>_<model>_<experiment>_<member>_<grid>_<YYYYMM>-<YYYYMM>.nc
#
# Outputs, under outputs/alternative_burden_ccpi_style_histPM_PI2020/:
#   intermediate/grid_pm_by_model.csv         one row per model, scenario and grid cell
#   validation/model_availability_checks.csv  coverage of the required periods by model and member
#   validation/processed_models.csv           models and members that were processed
#   validation/grid_build_metadata.json
#   validation/build_status.txt               written when no model is complete; the grid file, the
#                                             list of processed models and the metadata are then
#                                             not written

suppressPackageStartupMessages({
  library(ncdf4)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
if (!length(script_arg)) stop("Run this script with Rscript.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

# CMIP6 files (not distributed with this repository). By default they are expected in the folder
# below, one subfolder per model; set the environment variable PM25_CMIP6_DIR to use another
# location.
raw_root <- Sys.getenv("PM25_CMIP6_DIR", unset = "")
if (!nzchar(raw_root)) raw_root <- file.path(repo_root, "PM2.5 projections", "cmip6_raw")

out_root <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020")
out_intermediate <- file.path(out_root, "intermediate")
out_validation <- file.path(out_root, "validation")

baseline_window <- c("1995-01-01", "2014-12-31")
present_window <- c("2015-01-01", "2024-12-31")
future_window <- c("2040-01-01", "2059-12-31")
rd_air <- 287.05
scenarios <- c(RCP26 = "ssp126", RCP45 = "ssp245", RCP85 = "ssp585")
variables <- c("mmrpm2p5", "ps", "tas")

# Periods (first and last month) that the files of a model and member have to cover
required_windows <- rbind(
  data.frame(experiment = "historical", variable = variables, start = "199501", end = "201412"),
  do.call(rbind, lapply(unname(scenarios), function(experiment) {
    data.frame(experiment = experiment, variable = rep(variables, each = 2L),
               start = c("201501", "204001"), end = c("202412", "205912"))
  }))
)

file_pattern <- paste0(
  "^([^_]+)_([^_]+)_(.+?)_(historical|ssp126|ssp245|ssp585)_(r\\d+i\\d+p\\d+f?\\d*)_([^_]+)",
  "_(\\d{6})-(\\d{6})\\.nc$"
)

# ---------------------------------------------------------------------------
# Files available locally
# ---------------------------------------------------------------------------

month_index <- function(yyyymm) {
  as.integer(substr(yyyymm, 1L, 4L)) * 12L + as.integer(substr(yyyymm, 5L, 6L))
}

# TRUE when the periods of a set of files, taken together, cover every month of the target period
interval_covers <- function(period_start, period_end, target_start, target_end) {
  first <- month_index(target_start)
  last <- month_index(target_end)
  a <- pmax(month_index(period_start), first)
  b <- pmin(month_index(period_end), last)
  keep <- a <= b
  if (!any(keep)) return(FALSE)
  ord <- order(a[keep], b[keep])
  a <- a[keep][ord]
  b <- b[keep][ord]
  if (a[1L] > first) return(FALSE)
  covered_to <- b[1L]
  for (k in seq_along(a)[-1L]) {
    if (a[k] > covered_to + 1L) return(FALSE)
    covered_to <- max(covered_to, b[k])
  }
  covered_to >= last
}

# Paths in the order of their folder and file names (byte order, not the order of the locale)
sort_paths <- function(paths) {
  paths[order(dirname(paths), basename(paths), method = "radix")]
}

scan_local_files <- function() {
  if (!dir.exists(raw_root)) {
    stop("CMIP6 folder not found: ", raw_root,
         ". Set the environment variable PM25_CMIP6_DIR.", call. = FALSE)
  }
  model_dirs <- list.dirs(raw_root, full.names = TRUE, recursive = FALSE)
  paths <- as.character(unlist(lapply(model_dirs, function(model_dir) {
    list.files(model_dir, pattern = "\\.nc$", all.files = TRUE, full.names = TRUE)
  })))
  parts <- regmatches(basename(paths), regexec(file_pattern, basename(paths), perl = TRUE))
  matched <- lengths(parts) > 0L
  if (!any(matched)) stop("No CMIP6 NetCDF files found under ", raw_root, call. = FALSE)
  parts <- do.call(rbind, parts[matched])
  files <- data.frame(
    path = paths[matched],
    model = parts[, 4L],
    member_id = parts[, 6L],
    experiment = parts[, 5L],
    variable = parts[, 2L],
    period_start = parts[, 8L],
    period_end = parts[, 9L]
  )

  members <- unique(files[, c("model", "member_id")])
  members <- members[order(members$model, members$member_id, method = "radix"), ]
  availability <- do.call(rbind, lapply(seq_len(nrow(members)), function(k) {
    sub <- files[files$model == members$model[k] & files$member_id == members$member_id[k], ]
    covered <- vapply(seq_len(nrow(required_windows)), function(w) {
      window <- required_windows[w, ]
      use <- sub$experiment == window$experiment & sub$variable == window$variable
      interval_covers(sub$period_start[use], sub$period_end[use], window$start, window$end)
    }, logical(1L))
    labels <- paste0(required_windows$experiment, ":", required_windows$variable, ":",
                     required_windows$start, "-", required_windows$end)
    data.frame(
      model = members$model[k],
      member_id = members$member_id[k],
      status = if (all(covered)) "complete" else "incomplete",
      missing_requirements = paste(labels[!covered], collapse = "; ")
    )
  }))
  # One member per model: the first complete one in the order of the member labels
  availability$selected <- availability$status == "complete" &
    !duplicated(availability[, c("model", "status")])
  list(files = files, availability = availability)
}

# ---------------------------------------------------------------------------
# Time axis
# ---------------------------------------------------------------------------

# Count of days up to a date in the calendar of the file (only differences between counts are used)
day_count <- function(year, month, day, calendar) {
  days_before_month <- c(0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334)
  julian <- function(year, month, day) {
    365 * year + floor((year - 1) / 4) + days_before_month[month] +
      (year %% 4 == 0 && month > 2) + day
  }
  gregorian <- function(year, month, day) {
    y <- year - 1
    365 * year + floor(y / 4) - floor(y / 100) + floor(y / 400) + days_before_month[month] +
      (((year %% 4 == 0 && year %% 100 != 0) || year %% 400 == 0) && month > 2) + day
  }
  switch(calendar,
    noleap = , `365_day` = 365 * year + days_before_month[month] + day,
    all_leap = , `366_day` = 366 * year + days_before_month[month] + (month > 2) + day,
    # every month has 30 days, so the 31st is read as the 30th
    `360_day` = 360 * year + 30 * (month - 1) + min(day, 30),
    julian = julian(year, month, day),
    proleptic_gregorian = gregorian(year, month, day),
    # Julian calendar up to 1582-10-04, followed by 1582-10-15 of the Gregorian calendar
    standard = , gregorian =
      if ((year * 100 + month) * 100 + day >= 15821015) {
        gregorian(year, month, day)
      } else {
        julian(year, month, day) + gregorian(1582, 10, 15) - julian(1582, 10, 5)
      },
    stop("Unsupported calendar: ", calendar, call. = FALSE)
  )
}

# Microseconds in one unit of the time axis, for the usual names and abbreviations of the units
time_unit_us <- c(
  microseconds = 1, microsecond = 1, microsec = 1, microsecs = 1,
  milliseconds = 1e3, millisecond = 1e3, millisec = 1e3, millisecs = 1e3, msec = 1e3, msecs = 1e3,
  ms = 1e3,
  seconds = 1e6, second = 1e6, sec = 1e6, secs = 1e6, s = 1e6,
  minutes = 6e7, minute = 6e7, min = 6e7, mins = 6e7,
  hours = 3.6e9, hour = 3.6e9, hr = 3.6e9, hrs = 3.6e9, h = 3.6e9,
  days = 8.64e10, day = 8.64e10, d = 8.64e10
)

# Positions on the time axis of a file that fall within a window, from 00:00 of its first day to
# the end of its last day. The time values are first rounded to whole microseconds, and a value
# one microsecond away from a whole second is taken as that second.
window_steps <- function(nc, window, path) {
  if (is.null(nc$dim$time)) stop("No time dimension in ", path, call. = FALSE)
  time <- nc$dim$time$vals
  units <- nc$dim$time$units
  calendar <- ncatt_get(nc, "time", "calendar")
  calendar <- if (calendar$hasatt) tolower(calendar$value) else "standard"
  # <unit> since <year>-<month>-<day>, optionally followed by <hour>:<minute>[:<second>] and by
  # an offset from UTC
  units_pattern <- paste0(
    "^\\s*(\\S+)\\s+[Ss][Ii][Nn][Cc][Ee]\\s+(\\d+)-(\\d{1,2})-(\\d{1,2})",
    "(?:[T ]+(\\d{1,2}):(\\d{1,2})(?::(\\d{1,2})(?:\\.(\\d+))?)?)?",
    "\\s*(?:Z|UTC|([+-])(\\d{2}):?(\\d{2})?)?\\s*$"
  )
  ref <- regmatches(units, regexec(units_pattern, units, perl = TRUE))[[1L]]
  unit_us <- if (length(ref)) time_unit_us[tolower(ref[2L])] else NA
  if (is.na(unit_us)) stop("Unsupported time units in ", path, ": ", units, call. = FALSE)
  ref_date <- as.numeric(ref[3:5])
  if (ref_date[1L] < 1 &&
      calendar %in% c("standard", "gregorian", "proleptic_gregorian", "julian")) {
    stop("Reference year before 1 in the ", calendar, " calendar is not supported: ", path,
         call. = FALSE)
  }
  number <- function(x) if (nzchar(x)) as.numeric(x) else 0
  fraction <- if (nzchar(ref[9L])) trunc(as.numeric(paste0("0.", ref[9L])) * 1e6) else 0
  utc_offset <- (if (identical(ref[10L], "-")) -1 else 1) *
    (number(ref[11L]) * 60 + number(ref[12L]))
  # time of day of the reference in microseconds, in UTC
  ref_us <- ((number(ref[6L]) * 60 + number(ref[7L])) * 60 + number(ref[8L])) * 1e6 + fraction -
    utc_offset * 6e7
  ref_day <- day_count(ref_date[1L], ref_date[2L], ref_date[3L], calendar)

  scaled <- time * unit_us
  us <- round(scaled)
  if (unit_us >= 1e6) {
    rest <- us %% 1e6
    us <- ifelse(rest == 1, floor(scaled), ifelse(rest == 999999, ceiling(scaled), us))
  }
  bound <- function(date, extra_days = 0) {
    ymd <- as.numeric(strsplit(date, "-", fixed = TRUE)[[1L]])
    (day_count(ymd[1L], ymd[2L], ymd[3L], calendar) + extra_days - ref_day) * 86400e6 - ref_us
  }
  which(us >= bound(window[1L]) & us < bound(window[2L], 1))
}

# ---------------------------------------------------------------------------
# Means over time
# ---------------------------------------------------------------------------

# Value of a double rounded to single precision
as_single <- function(x) {
  out <- readBin(writeBin(as.vector(x), raw(), size = 4L), "numeric", n = length(x), size = 4L)
  dim(out) <- dim(x)
  out
}

# Sum over the time steps of a window, and count of non-missing values, for one variable of one
# file. Only the first position of a level dimension is read. The fields are returned as
# [lon, lat] matrices. NetCDF variables stored in single precision are summed in single precision,
# one time step after the other, and missing values are skipped.
window_sum <- function(path, variable, window) {
  nc <- nc_open(path)
  on.exit(nc_close(nc))
  var <- nc$var[[variable]]
  if (is.null(var)) stop("Variable ", variable, " not found in ", path, call. = FALSE)
  steps <- window_steps(nc, window, path)
  if (!length(steps)) return(NULL)

  # ncdf4 lists the dimensions in reverse order of the file: lon, lat, [level,] time
  dim_names <- vapply(var$dim, function(d) d$name, character(1L))
  level <- setdiff(rev(dim_names), c("time", "lat", "lon", "bnds", "nbnd"))[1L]
  if (!identical(setdiff(dim_names, level), c("lon", "lat", "time"))) {
    stop("Unexpected dimensions of ", variable, " in ", path, ": ",
         paste(rev(dim_names), collapse = ", "), call. = FALSE)
  }
  if (!var$prec %in% c("float", "double") ||
      ncatt_get(nc, variable, "scale_factor")$hasatt ||
      ncatt_get(nc, variable, "add_offset")$hasatt) {
    stop("Packed or non-floating-point variable ", variable, " in ", path, call. = FALSE)
  }
  single <- var$prec == "float"
  round_sum <- if (single) as_single else identity
  fill <- unlist(lapply(c("_FillValue", "missing_value"), function(att) {
    att <- ncatt_get(nc, variable, att)
    if (att$hasatt) att$value
  }))

  start <- rep(1L, length(dim_names))
  count <- ifelse(dim_names %in% c("lon", "lat"), -1L, 1L)
  total <- NULL
  n <- NULL
  for (step in steps) {
    start[dim_names == "time"] <- step
    x <- ncvar_get(nc, variable, start = start, count = count,
                   raw_datavals = TRUE, collapse_degen = FALSE)
    dim(x) <- dim(x)[1:2]
    missing <- is.na(x) | x %in% fill
    x[missing] <- 0
    if (is.null(total)) {
      total <- x
      n <- array(as.integer(!missing), dim(x))
    } else {
      total <- round_sum(total + x)
      n <- n + !missing
    }
  }
  list(total = total, n = n, single = single, lon = nc$dim$lon$vals, lat = nc$dim$lat$vals)
}

# Mean over a window from all the files of one variable, accumulated in the order given. The sums
# of the files are added in single precision while every file so far is in single precision, and
# in double precision from the first file in double precision on.
time_mean <- function(paths, variable, window) {
  acc <- NULL
  for (path in paths) {
    piece <- window_sum(path, variable, window)
    if (is.null(piece)) next
    if (is.null(acc)) {
      acc <- piece
    } else {
      if (!identical(acc$lon, piece$lon) || !identical(acc$lat, piece$lat)) {
        stop("Grid of ", path, " differs from the other files of ", variable, call. = FALSE)
      }
      acc$single <- acc$single && piece$single
      acc$total <- if (acc$single) as_single(acc$total + piece$total) else acc$total + piece$total
      acc$n <- acc$n + piece$n
    }
  }
  if (is.null(acc)) {
    stop("No data available for ", variable, " in window ", window[1L], " to ", window[2L], ".",
         call. = FALSE)
  }
  list(values = acc$total / acc$n, lon = acc$lon, lat = acc$lat)
}

# ---------------------------------------------------------------------------
# Concentration
# ---------------------------------------------------------------------------

# Linear interpolation along the columns of a matrix, from coordinates x to x_new. Values outside
# the range of x are NaN; there is no extrapolation.
interp_columns <- function(y, x, x_new) {
  ord <- order(x)
  x <- x[ord]
  y <- y[, ord, drop = FALSE]
  hi <- pmin(pmax(findInterval(x_new, x, left.open = TRUE), 1L), length(x) - 1L) + 1L
  lo <- hi - 1L
  w_hi <- (x_new - x[lo]) / (x[hi] - x[lo])
  w_lo <- (x[hi] - x_new) / (x[hi] - x[lo])
  out <- rep(w_hi, each = nrow(y)) * y[, hi, drop = FALSE] +
    rep(w_lo, each = nrow(y)) * y[, lo, drop = FALSE]
  out[, x_new < x[1L] | x_new > x[length(x)]] <- NaN
  out
}

# A [lon, lat] field on the grid of another one: latitude first, then longitude
regrid <- function(field, target) {
  by_lat <- interp_columns(field$values, field$lat, target$lat)
  t(interp_columns(t(by_lat), field$lon, target$lon))
}

# Pressure at the first model level, from the hybrid coefficients of the mixing-ratio file when it
# has them, otherwise surface pressure
level_pressure <- function(path, ps) {
  nc <- nc_open(path)
  on.exit(nc_close(nc))
  first_value <- function(name) {
    x <- ncvar_get(nc, name)
    if (length(dim(x)) > 1L) stop("Unexpected dimensions of ", name, " in ", path, call. = FALSE)
    x[1L]
  }
  if (all(c("a", "b", "p0") %in% names(nc$var))) {
    return(list(values = first_value("a") * first_value("p0") + first_value("b") * ps,
                method = "hybrid_a_b_p0"))
  }
  if (all(c("ap", "b") %in% names(nc$var))) {
    return(list(values = first_value("ap") + first_value("b") * ps, method = "hybrid_ap_b"))
  }
  list(values = ps, method = "surface_pressure_direct")
}

# PM2.5 concentration (ug/m3) of one experiment averaged over a window, on the grid of mmrpm2p5
concentration <- function(files, experiment, window) {
  paths <- function(variable) {
    sort_paths(files$path[files$experiment == experiment & files$variable == variable])
  }
  mmr <- time_mean(paths("mmrpm2p5"), "mmrpm2p5", window)
  ps <- regrid(time_mean(paths("ps"), "ps", window), mmr)
  tas <- regrid(time_mean(paths("tas"), "tas", window), mmr)
  pressure <- level_pressure(paths("mmrpm2p5")[1L], ps)
  list(values = mmr$values * (pressure$values / (rd_air * tas)) * 1e9,
       lon = mmr$lon, lat = mmr$lat, pressure_method = pressure$method)
}

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

# Text of a double: the shortest decimal number that reads back as the same double (15 to 17
# significant digits), with an empty field for missing values. The digits come from the product of
# the value and a power of ten, split into its rounded value and its rounding error (Dekker), so
# that they do not depend on the number formatting or parsing of the platform. Values below 1e-28
# or of 1e15 or more in absolute value are written with 17 significant digits.
format_float <- function(x) {
  out <- sprintf("%.17g", x)
  out[is.na(x)] <- ""
  out[is.infinite(x)] <- ifelse(x[is.infinite(x)] > 0, "inf", "-inf")
  zero <- !is.na(x) & x == 0
  out[zero] <- ifelse(1 / x[zero] < 0, "-0.0", "0.0")
  i <- which(!is.na(x) & abs(x) >= 1e-28 & abs(x) < 1e15)
  if (!length(i)) return(out)
  a <- abs(x[i])
  two_prod <- function(u, v) {
    p <- u * v
    tu <- 134217729 * u; uh <- tu - (tu - u); ul <- u - uh
    tv <- 134217729 * v; vh <- tv - (tv - v); vl <- v - vh
    list(p = p, e = ((uh * vh - p) + uh * vl + ul * vh) + ul * vl)
  }
  # a * 10^m = whole + frac, where whole holds the first 15 significant digits
  m <- 43L - findInterval(a, 10^(-28:14))
  m1 <- pmin(m, 22L)
  s1 <- two_prod(a, 10^m1)
  s2 <- two_prod(s1$p, 10^(m - m1))
  whole <- floor(s2$p)
  frac <- (s2$p - whole) + (s2$e + s1$e * 10^(m - m1))
  # half the distance to the next double above and below, in units of the 15th digit
  half_up <- 10^m * ((a + a * 0.75 * 2^-52) - a) / 2
  half_down <- ifelse(a == 2^round(log2(a)), half_up / 2, half_up)
  # fewest digits after the 15th (2, 1 or 0) that still identify the double
  extra <- rep(2L, length(a))
  last <- round(frac * 100)
  for (j in 1:0) {
    scaled <- frac * 10^j
    below <- floor(scaled)
    ok_below <- scaled - below < half_down * 10^j
    ok_above <- below + 1 - scaled < half_up * 10^j
    use <- which(ok_below | ok_above)
    extra[use] <- j
    nearest <- ifelse(ok_below & ok_above, round(scaled), ifelse(ok_below, below, below + 1))
    last[use] <- nearest[use]
  }
  whole <- whole + floor(last / 10^extra)
  last <- last - 10^extra * floor(last / 10^extra)
  last_text <- ifelse(extra == 1L, sprintf("%d", last), sprintf("%02d", last))
  digits <- paste0(sprintf("%.0f", whole), ifelse(extra == 0L, "", last_text))
  point <- nchar(digits) - m - extra
  digits <- sub("0+$", "", digits)
  n <- nchar(digits)
  # plain notation, or exponent notation below 1e-4
  s <- ifelse(point <= 0L,
              paste0("0.", strrep("0", pmax(-point, 0L)), digits),
       ifelse(point >= n,
              paste0(digits, strrep("0", pmax(point - n, 0L)), ".0"),
              paste0(substr(digits, 1L, point), ".", substring(digits, point + 1L))))
  sci <- point <= -4L
  s[sci] <- paste0(substr(digits[sci], 1L, 1L),
                   ifelse(n[sci] > 1L, paste0(".", substring(digits[sci], 2L)), ""),
                   sprintf("e-%02d", 1L - point[sci]))
  out[i] <- paste0(ifelse(x[i] < 0, "-", ""), s)
  out
}

# Comma-separated file from a list of character columns; fields are quoted only when needed
write_csv_text <- function(columns, path) {
  quote_field <- function(x) {
    ifelse(grepl("[\",\r\n]", x), paste0("\"", gsub("\"", "\"\"", x, fixed = TRUE), "\""), x)
  }
  rows <- do.call(paste, c(lapply(unname(columns), quote_field), sep = ","))
  con <- file(path, open = "w")
  on.exit(close(con))
  writeLines(c(paste(quote_field(names(columns)), collapse = ","), rows), con)
}

# Rows of the grid file for one model and member: every scenario on the grid of the baseline field
build_grid_rows <- function(files, model, member_id) {
  message("Processing ", model, " ", member_id)
  base <- concentration(files, "historical", baseline_window)
  n_lon <- length(base$lon)
  lon <- rep(base$lon, times = length(base$lat))
  lat <- rep(base$lat, each = n_lon)
  base_values <- as.vector(base$values)
  points <- list(
    grid_id = sprintf("%d", seq_along(lon) - 1L),
    lon_model = format_float(lon),
    lon = format_float(((lon + 180) %% 360) - 180),
    lat = format_float(lat),
    # cos() of R is correctly rounded. The grid file used for the paper was computed with a cosine
    # that differs from it by one unit in the last place at |lat| 31.5, 41.5 to 44.5 and 46.5 of
    # the GFDL-ESM4 grid, so grid_weight can differ there in its last digit. It only enters as the
    # area weight of countries whose sampled population is zero, which moves their mean
    # concentration by about 1e-16 in relative terms.
    grid_weight = format_float(cos(lat * (pi / 180))),
    pm25_model_base_ugm3 = format_float(base_values),
    baseline_pressure_method = base$pressure_method,
    source_model = model,
    member_id = member_id,
    baseline_window = "1995-2014",
    present_window = "2015-2024",
    future_window = "2040-2059"
  )
  lapply(names(scenarios), function(scenario) {
    present <- concentration(files, scenarios[[scenario]], present_window)
    future <- concentration(files, scenarios[[scenario]], future_window)
    present_values <- as.vector(present$values)
    future_values <- as.vector(future$values)
    if (length(present_values) != length(lon) || length(future_values) != length(lon)) {
      stop("Grid of ", scenarios[[scenario]], " differs from the historical grid for ", model,
           call. = FALSE)
    }
    rows <- c(points, list(
      scenario = scenario,
      scenario_experiment = scenarios[[scenario]],
      pm25_model_present_ugm3 = format_float(present_values),
      pm25_model_future_ugm3 = format_float(future_values),
      delta_pm25_pop_exposed_ugm3 = format_float(future_values - base_values),
      delta_pm25_present_future_ugm3 = format_float(future_values - present_values),
      present_pressure_method = present$pressure_method,
      future_pressure_method = future$pressure_method
    ))
    lapply(rows, rep_len, length.out = length(lon))
  })
}

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------

dir.create(out_intermediate, recursive = TRUE, showWarnings = FALSE)
dir.create(out_validation, recursive = TRUE, showWarnings = FALSE)

local_files <- scan_local_files()
availability <- local_files$availability
write_csv_text(
  c(as.list(availability[, c("model", "member_id", "status", "missing_requirements")]),
    list(selected = ifelse(availability$selected, "True", "False"))),
  file.path(out_validation, "model_availability_checks.csv")
)
selected <- availability[availability$selected, c("model", "member_id")]

if (!nrow(selected)) {
  cat("No locally complete models found for historical 1995-2014, present 2015-2024, ",
      "and future 2040-2059.\n",
      file = file.path(out_validation, "build_status.txt"), sep = "")
  message("No locally complete models found.")
  quit(save = "no", status = 0L)
}

grid_rows <- unlist(lapply(seq_len(nrow(selected)), function(k) {
  files <- local_files$files
  files <- files[files$model == selected$model[k] & files$member_id == selected$member_id[k], ]
  build_grid_rows(files, selected$model[k], selected$member_id[k])
}), recursive = FALSE)
grid_columns <- lapply(
  stats::setNames(names(grid_rows[[1L]]), names(grid_rows[[1L]])),
  function(column) unlist(lapply(grid_rows, `[[`, column), use.names = FALSE)
)
write_csv_text(grid_columns, file.path(out_intermediate, "grid_pm_by_model.csv"))
write_csv_text(as.list(selected), file.path(out_validation, "processed_models.csv"))

json_string <- function(x) paste0("\"", gsub("([\"\\\\])", "\\\\\\1", x), "\"")
metadata <- c(
  "{",
  "  \"baseline_window\": \"1995-2014\",",
  "  \"present_window\": \"2015-2024\",",
  "  \"future_window\": \"2040-2059\",",
  "  \"processed_models\": [",
  paste0("    {\n      \"model\": ", json_string(selected$model),
         ",\n      \"member_id\": ", json_string(selected$member_id), "\n    }", collapse = ",\n"),
  "  ],",
  "  \"note\": \"Only locally complete models were processed. No new downloads were performed.\"",
  "}"
)
cat(paste(metadata, collapse = "\n"), file = file.path(out_validation, "grid_build_metadata.json"))

message("Grid-level PM2.5 concentrations of ", nrow(selected), " model(s) exported successfully.")
