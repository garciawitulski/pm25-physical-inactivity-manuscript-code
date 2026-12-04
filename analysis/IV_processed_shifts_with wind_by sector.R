
############################################################
## Instruments for PM2.5: sector-specific imported-pollution indices
##
## Part 1 (sections 0-10): population-weighted monthly wind speed and
##   direction by country, from ERA5.
## Part 2: indices built from the EDGAR/HTAP emissions of the other
##   countries, weighted by distance: annual index by quadrant (no wind)
##   and monthly index weighted by wind direction, by emission sector and
##   in total.
############################################################

############################################################
## 0. Libraries --------------------------------------------
############################################################
library(ncdf4)
library(raster)        # brick(), projectRaster(), calc(), rotate()
library(sf)            # st_read(), st_transform()
library(dplyr)
library(lubridate)
library(exactextractr)
library(tidyr)
library(data.table)

############################################################
## 1. Input / output paths ---------------------------------
############################################################
## All paths are relative to the project root, which is the folder analysis/ of
## the repository: run this script with that folder as the working directory.
## The ERA5 wind file, the World Bank country boundaries and the LandScan
## population raster are third-party inputs that are not distributed with the
## repository; place them at the locations below.
nc_path       <- "WIND_ERA5.nc"
countries_shp <- "WB_countries_Admin0_10m/WB_countries_Admin0_10m.shp"
pop_tif       <- "Population data/landscan-global-2010.tif"
out_dir       <- "."

missing_inputs <- c(nc_path, countries_shp, pop_tif)
missing_inputs <- missing_inputs[!file.exists(missing_inputs)]
if (length(missing_inputs) > 0) {
  stop("Missing required inputs (paths are relative to the project root, the folder analysis/):\n- ",
       paste(missing_inputs, collapse = "\n- "), call. = FALSE)
}

############################################################
## 2. Read countries and population ------------------------
############################################################
countries   <- st_read(countries_shp)
pop_raster  <- raster(pop_tif)
n_countries <- nrow(countries)

############################################################
## 3. Detect U/V variables and convert time ----------------
############################################################
nc        <- nc_open(nc_path)
var_names <- names(nc$var)

u_var <- grep("(u10|10m_u_component_of_wind)$", var_names,
              value = TRUE, ignore.case = TRUE)[1]
v_var <- grep("(v10|10m_v_component_of_wind)$", var_names,
              value = TRUE, ignore.case = TRUE)[1]
if (is.na(u_var) || is.na(v_var))
  stop("No se encontraron variables U/V en el NetCDF.")

time_num   <- ncvar_get(nc, "valid_time")
time_units <- try(ncatt_get(nc, "valid_time", "units")$value, silent = TRUE)
nc_close(nc)

convert_time <- function(num, units) {
  if (!is.character(units) || units %in% c("", "0", NA)) {
    as.POSIXct("1970-01-01", tz = "UTC") + num
  } else if (grepl("^seconds since", units, ignore.case = TRUE)) {
    as.POSIXct(sub("seconds since ", "", units, ignore.case = TRUE), tz = "UTC") + num
  } else if (grepl("^hours since", units, ignore.case = TRUE)) {
    ymd_hms(sub("hours since ", "", units, ignore.case = TRUE),
            tz = "UTC") + dhours(num)
  } else if (grepl("^days since", units, ignore.case = TRUE)) {
    ymd(sub("days since ", "", units, ignore.case = TRUE)) + ddays(num)
  } else if (grepl("^months since", units, ignore.case = TRUE)) {
    ymd(sub("months since ", "", units, ignore.case = TRUE)) %m+% months(num)
  } else stop("Unidad de tiempo no reconocida: ", units)
}

time_POSIX    <- convert_time(time_num, time_units)
yyyymm        <- format(time_POSIX, "%Y%m")
months_unique <- unique(yyyymm)
stopifnot(length(months_unique) == 276)     # 2000-01 ... 2022-12

############################################################
## 4. Create lazy bricks for U and V -----------------------
############################################################
u_brick <- brick(nc_path, varname = u_var)
v_brick <- brick(nc_path, varname = v_var)

############################################################
## 5. Function for monthly speed and direction -------------
############################################################
process_month <- function(idx, countries, pop_raster) {
  # 5.1. Select the layers of the month
  u_sel <- u_brick[[idx]]
  v_sel <- v_brick[[idx]]
  
  # Rotate longitudes from 0-360 to -180-180 (to align with the shapefile)
  u_sel <- rotate(u_sel)
  v_sel <- rotate(v_sel)
  
  # 5.2. Speed and direction
  speed_stack <- sqrt(u_sel * u_sel + v_sel * v_sel)
  speed_month <- if (nlayers(speed_stack) > 1)
    calc(speed_stack, mean, na.rm = TRUE) else speed_stack
  
  dir_stack <- (atan2(-u_sel, -v_sel) * 180/pi + 360) %% 360
  dir_month <- if (nlayers(dir_stack) > 1)
    calc(dir_stack, mean, na.rm = TRUE) else dir_stack
  
  # 5.3. Align the countries to the CRS of the raster
  countries_tr <- st_transform(countries, crs(speed_month))
  
  speed_algn <- projectRaster(speed_month, crs = crs(countries_tr))
  dir_algn   <- projectRaster(dir_month,   crs = crs(countries_tr))
  
  # 5.4. Population aligned to the wind grid
  pop_algn <- resample(pop_raster, speed_algn, method = "bilinear")
  
  # 5.5. Exact extraction with population weights
  # fun receives: values, coverage_fraction, weights
  speed_vals <- exact_extract(
    speed_algn, countries_tr,
    weights = pop_algn,
    fun = function(values, coverage_fraction, weights) {
      ok <- !is.na(values) & !is.na(weights)
      if (!any(ok)) return(NA_real_)
      weighted.mean(values[ok], weights[ok])
    }
  )
  
  dir_vals <- exact_extract(
    dir_algn, countries_tr,
    weights = pop_algn,
    fun = function(values, coverage_fraction, weights) {
      ok <- !is.na(values) & !is.na(weights)
      if (!any(ok)) return(NA_real_)
      th <- values[ok] * pi/180
      w  <- weights[ok]
      Sx <- sum(w * cos(th))
      Sy <- sum(w * sin(th))
      (atan2(Sy, Sx) * 180/pi + 360) %% 360
    }
  )
  
  list(speed = speed_vals, direction = dir_vals)
}

############################################################
## 6. Monthly loop -----------------------------------------
############################################################
speed_list     <- vector("list", length(months_unique))
direction_list <- vector("list", length(months_unique))
names(speed_list)     <- months_unique
names(direction_list) <- months_unique

for (mm in months_unique) {
  idx <- which(yyyymm == mm)
  msg <- sprintf("Procesando %s  (%d capas)", mm, length(idx))
  message(msg)
  res <- process_month(idx, countries, pop_raster)
  speed_list[[mm]]     <- res$speed
  direction_list[[mm]] <- res$direction
}

############################################################
## 7. Combine matrices and rename before exporting ---------
############################################################
speed_mat <- do.call(cbind, speed_list)
dir_mat   <- do.call(cbind, direction_list)

colnames(speed_mat) <- paste0("spd_", months_unique)   # spd_200001 ...
colnames(dir_mat)   <- paste0("dir_", months_unique)   # dir_200001 ...

countries <- cbind(countries, speed_mat, dir_mat)

############################################################
## 8. Annual averages --------------------------------------
############################################################
yrs <- unique(substr(months_unique, 1, 4))

for (yr in yrs) {
  countries[[paste0("wind_spd_", yr)]] <-
    rowMeans(speed_mat[, grepl(yr, colnames(speed_mat)), drop = FALSE],
             na.rm = TRUE)
  
  countries[[paste0("wind_dir_", yr)]] <-
    rowMeans(dir_mat[, grepl(yr, colnames(dir_mat)),   drop = FALSE],
             na.rm = TRUE)
}

############################################################
## 9. Export shapefile and wide CSV ------------------------
############################################################
st_write(
  countries,
  file.path(out_dir, "WIND10m_mensual_pop.shp"),
  append = FALSE
)

wide <- st_drop_geometry(countries)
fwrite(wide, file.path(out_dir, "WIND10m_mensual_pop_wide.csv"))

############################################################
## 10. Long CSV (country-year-month panel) -----------------
############################################################
long <- wide %>%
  pivot_longer(
    cols = matches("^(spd|dir)_\\d{6}$"),
    names_to = c(".value", "yyyymm"),
    names_pattern = "(spd|dir)_(\\d{6})"
  ) %>%
  mutate(
    year  = as.integer(substr(yyyymm, 1, 4)),
    month = as.integer(substr(yyyymm, 5, 6))
  ) %>%
  rename(
    wind_spd_pop = spd,
    wind_dir_pop = dir
  )

fwrite(long, file.path(out_dir, "WIND10m_mensual_pop_long.csv"))

message("??? Panel long generado con columnas: OBJECTID, year, month, wind_spd_pop, wind_dir_pop")



# ============================================================
# Imported-pollution indices (SHIFT) from EDGAR/HTAP emissions, by sector
# ------------------------------------------------------------
# Reads EDGAR/HTAP v3.1 (XLSX with months + Annual) and computes:
#   A) annual "geometric" SHIFT by quadrant (diagnostic)
#      and total (geometric IV without wind).
#   B) monthly SHIFT with ERA5 wind (population-weighted CSV),
#      by SECTOR and TOTAL; aggregated to annual.
#
# Outputs:
#   - outputs/emis_country_year_species.csv
#   - outputs/shift_geom_country_year_byquadrant.csv
#   - outputs/wind_country_year_month.csv
#   - outputs/emis_country_year_month_species_sector.csv   (raw monthly)
#   - outputs/shift_wind_country_year_month_bysector.csv   (monthly by sector)
#   - outputs/shift_wind_country_year_month_TOTAL.csv      (monthly total)
#   - outputs/shift_wind_country_year_bysector.csv         (annual by sector, long)
#   - outputs/shift_wind_country_year_bysector_WIDE.csv    (annual by sector, wide)
#   - outputs/shift_wind_country_year_TOTAL.csv            (annual total)
# ============================================================

# ===== Packages =====
need <- c("data.table","readxl","stringr","dplyr","tidyr",
          "sf","rnaturalearth","rnaturalearthdata","geosphere",
          "countrycode","fs","lubridate")
to_install <- setdiff(need, rownames(installed.packages()))
if(length(to_install)) install.packages(to_install, repos="https://cloud.r-project.org")
invisible(lapply(need, require, character.only=TRUE))
data.table::setDTthreads(percent = 100)

# ===== Config =====
# Folder with the EDGAR/HTAP emission workbooks (edgar_HTAPv3_1_*.xlsx), which
# are third-party inputs not distributed with the repository. Default location,
# relative to the project root: data_raw/EDGAR_HTAPv3_1. Set the environment
# variable PM25_EDGAR_DIR to read them from another folder.
INPUT_DIR <- Sys.getenv("PM25_EDGAR_DIR", unset = "data_raw/EDGAR_HTAPv3_1")
OUT_DIR   <- "outputs"; dir.create(OUT_DIR, showWarnings = FALSE)
# CSV with population-weighted monthly wind by country (written in section 10)
WIND_CSV_PATH <- "WIND10m_mensual_pop_long.csv"

FILES <- dir(INPUT_DIR, pattern = "^edgar_HTAPv3_1_.*\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
if(!length(FILES)) stop("No se encontró ningún XLSX 'edgar_HTAPv3_1_*.xlsx' en: ", INPUT_DIR)

years_keep        <- 2000:2022
pollutants_keep   <- c("SO2","NOX","NH3","NMVOC","OC","BC")
# Species summed within the SHIFT
POLLUTANTS_FOR_SHIFT <- c("SO2","NOX","OC","BC","NMVOC","NH3")

# Distance kernel
D0_km               <- 500         # 1/(1+(d/D0)^2)
MIN_KM              <- 0           # exclude pairs closer than X km (0 disables)
MAX_KM              <- 8000        # upper cut-off to reduce memory use (NA/Inf to disable)
STANDARDIZE_BY_YEAR <- FALSE       # z-score by species-year (optional)

# Wind parameters (used in the option with wind)
K_WIND     <- 1    # angular penalty: cos(dtheta)^K
ALPHA_WIND <- 0    # power of the wind speed
DISTRIBUTE_ANNUAL_IF_NO_MONTHS <- TRUE  # if months are missing and Annual exists, spreads Annual/12

# ===== Utilities =====
months_en <- c("January","February","March","April","May","June",
               "July","August","September","October","November","December")
month_idx <- function(x) match(tolower(x), tolower(months_en))

std_substance <- function(x){
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\s+", "", x)
  x <- gsub("PM2_5|PM25|PM2\\.?5", "PM2.5", x)
  x <- gsub("^NOX$|^NO\\.?X$", "NOX", x)
  x
}

pollutant_from_filename <- function(f){
  s <- tolower(basename(f))
  s <- gsub("\\.xlsx$", "", s)
  pol <- sub("^edgar_htapv3_1_", "", s)
  pol <- toupper(pol)
  std_substance(pol)
}

select_data_sheet <- function(path, pol){
  sh  <- readxl::excel_sheets(path); if(!length(sh)) return(NULL)
  shl <- tolower(sh)
  keep <- !grepl("info|readme|guide|desc|metadata", shl)
  sh2  <- sh[if(any(keep)) keep else TRUE]
  shl2 <- tolower(sh2)
  pol_low <- tolower(pol)
  alts <- unique(c(pol_low, gsub("\\.", "_", pol_low), gsub("[^a-z0-9]", "", pol_low)))
  exact <- paste0("edgar_htapv3_1_", alts)
  w <- which(shl2 %in% exact); if(length(w)) return(sh2[w[1]])
  pats <- c(paste0("^edgar_htapv3_1_(", paste(alts, collapse="|"), ")$"),
            paste0("edgar.*(", paste(alts, collapse="|"), ")"),
            paste0("(", paste(alts, collapse="|"), ")"))
  w <- which(Reduce(`|`, lapply(pats, function(p) grepl(p, shl2))))
  if(length(w)) return(sh2[w[1]])
  sh2[1]
}

to_num_comma <- function(x){
  if(is.numeric(x)) return(as.numeric(x))
  x <- gsub("\\s+", "", as.character(x))
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

# minimum angular difference in [0,180]
angdiff <- function(a, b) { d <- abs(((a - b + 180) %% 360) - 180); pmin(d, 180) }

# circular mean in degrees (0-360)
circ_mean_deg <- function(x_deg){
  x <- as.numeric(x_deg)
  x <- x[is.finite(x)]
  if(!length(x)) return(NA_real_)
  x_rad <- (x %% 360) * pi/180
  m <- atan2(mean(sin(x_rad), na.rm=TRUE), mean(cos(x_rad), na.rm=TRUE)) * 180/pi
  if(is.na(m)) return(NA_real_)
  if(m < 0) m <- m + 360
  m
}

# ===== EDGAR readers =====
# Annual (sum of the months or uses 'Annual'); aggregates by iso3-year-substance
read_edgar_fixed <- function(path){
  pol   <- pollutant_from_filename(path)
  sheet <- select_data_sheet(path, pol)
  message("Leyendo (ANUAL): ", basename(path), " | hoja: ", sheet, " | pol: ", pol)
  df <- readxl::read_xlsx(path, sheet = sheet)
  
  names(df) <- trimws(names(df))
  nml <- tolower(names(df))
  
  col_sub   <- names(df)[match("substance", nml)]
  col_year  <- names(df)[match("year", nml)]
  col_ctry  <- names(df)[match("country", nml)]
  col_sect  <- names(df)[match("sector", nml)]  # may be missing
  col_ann   <- names(df)[match("annual", nml)]
  if(is.na(col_ann)){ w <- which(grepl("^annual\\s*$", nml)); if(length(w)) col_ann <- names(df)[w[1]] }
  
  mcols <- names(df)[tolower(names(df)) %in% tolower(months_en)]
  need <- c(col_year, col_ctry)
  if(any(is.na(need))) stop("Faltan Year/Country en ", basename(path),
                            ". Detectadas: ", paste(names(df), collapse=", "))
  
  keep <- unique(na.omit(c(col_sub, col_year, col_ctry, col_sect, mcols, col_ann)))
  out  <- df[, keep, drop = FALSE]
  
  for(mc in mcols) out[[mc]] <- to_num_comma(out[[mc]])
  if(!is.na(col_ann) && col_ann %in% names(out)) out[[col_ann]] <- to_num_comma(out[[col_ann]])
  
  if(length(mcols)) out$value_msum <- rowSums(out[, mcols, drop=FALSE], na.rm=TRUE) else out$value_msum <- NA_real_
  if(!is.na(col_ann) && col_ann %in% names(out)) out$value <- ifelse(is.na(out[[col_ann]]), out$value_msum, out[[col_ann]]) else out$value <- out$value_msum
  
  out$iso3 <- toupper(out[[col_ctry]])
  bad <- nchar(out$iso3)!=3 | grepl("[^A-Z]", out$iso3)
  if(any(bad, na.rm=TRUE)){
    out$iso3[bad] <- countrycode::countrycode(out[[col_ctry]][bad],
                                              origin="country.name", destination="iso3c")
  }
  
  if(!is.na(col_sub) && col_sub %in% names(out)) out$substance <- std_substance(out[[col_sub]]) else out$substance <- std_substance(pol)
  out$sector <- if(!is.na(col_sect) && col_sect %in% names(out)) trimws(as.character(out[[col_sect]])) else "UNSPECIFIED"
  
  res <- out |>
    dplyr::transmute(
      iso3      = toupper(iso3),
      year      = as.integer(.data[[col_year]]),
      substance = std_substance(substance),
      sector    = sector,
      value     = as.numeric(value)
    ) |>
    dplyr::filter(!is.na(iso3), !is.na(year), !is.na(value))
  as.data.table(res)
}

# Monthly (melts the months; if months are missing and Annual exists, spreads Annual/12)
read_edgar_monthly <- function(path){
  pol   <- pollutant_from_filename(path)
  sheet <- select_data_sheet(path, pol)
  message("Leyendo (MENSUAL): ", basename(path), " | hoja: ", sheet, " | pol: ", pol)
  df <- readxl::read_xlsx(path, sheet = sheet)
  
  names(df) <- trimws(names(df)); nml <- tolower(names(df))
  col_sub  <- names(df)[match("substance", nml)]
  col_year <- names(df)[match("year", nml)]
  col_ctry <- names(df)[match("country", nml)]
  col_sect <- names(df)[match("sector", nml)]
  col_ann  <- names(df)[match("annual", nml)]
  if(is.na(col_ann)){ w <- which(grepl("^annual\\s*$", nml)); if(length(w)) col_ann <- names(df)[w[1]] }
  mcols <- names(df)[tolower(names(df)) %in% tolower(months_en)]
  if(any(is.na(c(col_year, col_ctry)))) stop("Mensual | Faltan Year/Country en ", basename(path))
  
  keep <- unique(na.omit(c(col_sub, col_year, col_ctry, col_sect, mcols, col_ann)))
  out  <- df[, keep, drop = FALSE]
  for(mc in mcols) out[[mc]] <- to_num_comma(out[[mc]])
  if(!is.na(col_ann) && col_ann %in% names(out)) out[[col_ann]] <- to_num_comma(out[[col_ann]])
  
  out$iso3 <- toupper(out[[col_ctry]])
  bad <- nchar(out$iso3)!=3 | grepl("[^A-Z]", out$iso3)
  if(any(bad, na.rm=TRUE)){
    out$iso3[bad] <- countrycode::countrycode(out[[col_ctry]][bad],
                                              origin="country.name", destination="iso3c")
  }
  if(!is.na(col_sub) && col_sub %in% names(out)) out$substance <- std_substance(out[[col_sub]]) else out$substance <- std_substance(pol)
  out$sector <- if(!is.na(col_sect) && col_sect %in% names(out)) trimws(as.character(out[[col_sect]])) else "UNSPECIFIED"
  if(!is.na(col_ann) && col_ann %in% names(out)) out$Annual <- out[[col_ann]] else out$Annual <- NA_real_
  
  Lm <- as.data.table(out)
  Lm <- melt(Lm,
             id.vars = c("iso3", col_year, "substance", "sector", "Annual"),
             measure.vars = intersect(names(out), months_en),
             variable.name = "month_name", value.name = "value_m", variable.factor = FALSE)
  setnames(Lm, col_year, "year")
  Lm[, year  := as.integer(year)]
  Lm[, month := month_idx(month_name)]
  
  if(DISTRIBUTE_ANNUAL_IF_NO_MONTHS){
    Lm[, has_m := any(!is.na(value_m)), by = .(iso3, year, substance, sector)]
    Lm[is.na(value_m) & !has_m & is.finite(Annual), value_m := Annual/12]
    Lm[, has_m := NULL]
  }
  Lm <- Lm[year %in% years_keep & !is.na(month)]
  Lm[, value_m := as.numeric(value_m)]
  Lm <- Lm[!is.na(value_m)]
  Lm[, .(iso3, year, month, substance, sector, value_m)]
}

# ===== 1) Read and aggregate (ANNUAL) by country-year-species =====
tb_list <- lapply(FILES, read_edgar_fixed)
tb_list <- Filter(function(x) nrow(x) > 0, tb_list)
if(!length(tb_list)) stop("No se obtuvo ninguna tabla ANUAL con filas > 0.")
emis <- rbindlist(tb_list, fill = TRUE)
emis <- emis[year %in% years_keep & toupper(substance) %in% toupper(pollutants_keep)]

emis_ann <- emis[, .(value = sum(value, na.rm=TRUE)), by = .(iso3, year, substance)]
if(STANDARDIZE_BY_YEAR){
  emis_ann <- emis_ann[, .(value = as.numeric(scale(value))), by = .(iso3, year, substance)]
}

# Save the table of emissions by species (ANNUAL)
f_emis <- file.path(OUT_DIR, "emis_country_year_species.csv")
fwrite(emis_ann, f_emis); message("Guardado: ", f_emis)

# ===== 2) Centroids and receptor-emitter pairs =====
world <- rnaturalearth::ne_countries(scale = 10, returnclass = "sf") |>
  sf::st_transform(4326) |>
  dplyr::mutate(iso3 = .data$iso_a3) |>
  dplyr::filter(!is.na(iso3), iso3 != "-99", iso3 != "ATA")
world$rep_point <- sf::st_point_on_surface(world$geometry)
crd <- sf::st_coordinates(world$rep_point)
world <- world |> dplyr::mutate(lon = crd[,1], lat = crd[,2]) |> dplyr::select(iso3, lon, lat)
cents <- as.data.table(world)

missing_iso <- setdiff(unique(emis_ann$iso3), cents$iso3)
if(length(missing_iso)){
  message("OJO: Hay ISO3 en emisiones sin geometría Natural Earth (omitidos en SHIFT): ",
          paste(missing_iso, collapse = ", "))
}

pairs <- CJ(iso_i = cents$iso3, iso_j = cents$iso3, unique = TRUE)[iso_i != iso_j]
pairs <- merge(pairs, cents[, .(iso_i = iso3, lat_i = lat, lon_i = lon)], by = "iso_i")
pairs <- merge(pairs, cents[, .(iso_j = iso3, lat_j = lat, lon_j = lon)], by = "iso_j")
pairs[, az := (geosphere::bearing(cbind(lon_i, lat_i), cbind(lon_j, lat_j)) + 360) %% 360]
pairs[, dist_km := geosphere::distHaversine(cbind(lon_i, lat_i), cbind(lon_j, lat_j)) / 1000]
if(MIN_KM > 0) pairs <- pairs[dist_km >= MIN_KM]
if(is.finite(MAX_KM)) pairs <- pairs[dist_km <= MAX_KM]
pairs[, q := fifelse(az <  90, 1L, fifelse(az < 180, 2L, fifelse(az < 270, 3L, 4L)))]
pairs[, w := 1 / (1 + (dist_km / D0_km)^2)]
setkeyv(pairs, c("iso_i","iso_j"))

# ===== 3) GEOMETRIC SHIFT (ANNUAL) =====
emis_for_shift <- emis_ann[toupper(substance) %in% toupper(POLLUTANTS_FOR_SHIFT),
                           .(value = sum(value, na.rm=TRUE)),
                           by = .(iso3, year)]
setkeyv(emis_for_shift, c("iso3","year"))

dt_all <- pairs[emis_for_shift, on = .(iso_j = iso3), allow.cartesian=TRUE, nomatch=0L]
dt_all[, contrib := w * as.numeric(value)]
agg_all <- dt_all[, .(shift = sum(contrib, na.rm=TRUE)), by = .(iso_i, year, q)]
shift_dt <- dcast(agg_all, iso_i + year ~ q, value.var = "shift", fill = 0)
setnames(shift_dt, old = c("1","2","3","4"), new = c("shift_q1","shift_q2","shift_q3","shift_q4"))
setnames(shift_dt, "iso_i", "iso3")
shift_dt[, `:=`(
  shift_geom_total = shift_q1 + shift_q2 + shift_q3 + shift_q4,
  shift_geom_dw    = shift_q3 + shift_q4   # diagnostic only
)]

f_shift_geom <- file.path(OUT_DIR, "shift_geom_country_year_byquadrant.csv")
fwrite(shift_dt, f_shift_geom); message("Guardado: ", f_shift_geom)

rm(dt_all, agg_all); gc(FALSE)

# ===== 4) SHIFT with WIND (MONTHLY) by SECTOR and TOTAL =====

# 4.1 Monthly emissions (with sector)
tbm_list <- lapply(FILES, read_edgar_monthly)
tbm_list <- Filter(function(x) nrow(x)>0, tbm_list)
if(!length(tbm_list)) stop("No se obtuvo ninguna tabla mensual EDGAR.")
emis_m <- rbindlist(tbm_list, fill = TRUE)
emis_m <- emis_m[year %in% years_keep & toupper(substance) %in% toupper(pollutants_keep)]

# Clean the sector labels
emis_m[, sector := ifelse(is.na(sector) | sector=="", "UNSPECIFIED", sector)]
emis_m[, sector := gsub("\\s+", " ", sector)]
emis_m[, sector := trimws(sector)]

# Aggregate by country-year-month-SECTOR (sum of precursors)
emis_for_shift_m_bysec <- emis_m[
  toupper(substance) %in% toupper(POLLUTANTS_FOR_SHIFT),
  .(value_m = sum(value_m, na.rm = TRUE)),
  by = .(iso3, year, month, sector)
]
setkeyv(emis_for_shift_m_bysec, c("iso3","year","month","sector"))
emis_for_shift_m_bysec <- unique(emis_for_shift_m_bysec)

# TOTAL emissions (summing over sectors)
emis_for_shift_m_total <- emis_for_shift_m_bysec[
  , .(value_m = sum(value_m, na.rm = TRUE)),
  by = .(iso3, year, month)
]
setkeyv(emis_for_shift_m_total, c("iso3","year","month"))
emis_for_shift_m_total <- unique(emis_for_shift_m_total)

# Save the raw monthly table (for audit)
f_emis_m <- file.path(OUT_DIR, "emis_country_year_month_species_sector.csv")
fwrite(emis_m, f_emis_m); message("Guardado (mensual crudo): ", f_emis_m)

# 4.2 Monthly wind (deduplicated to one row per iso3-year-month)
if(!file.exists(WIND_CSV_PATH)) stop("No se encontró el CSV de viento: ", WIND_CSV_PATH)
wind_raw <- fread(WIND_CSV_PATH)

cols_needed <- c("ISO_A3","year","month","wind_spd_pop","wind_dir_pop")
if(!all(cols_needed %in% names(wind_raw))){
  stop("El CSV de viento no tiene las columnas esperadas: ",
       paste(cols_needed, collapse = ", "),
       ". Columnas disponibles: ", paste(names(wind_raw), collapse = ", "))
}

wind_i_m <- wind_raw[year %in% years_keep,
                     .(iso3     = toupper(ISO_A3),
                       year     = as.integer(year),
                       month    = as.integer(month),
                       speed    = as.numeric(wind_spd_pop),
                       dir_from = as.numeric(wind_dir_pop))]

wind_i_m <- wind_i_m[
  , .(speed    = mean(speed, na.rm = TRUE),
      dir_from = circ_mean_deg(dir_from)),
  by = .(iso3, year, month)
]
setkeyv(wind_i_m, c("iso3","year","month"))

f_wind_m <- file.path(OUT_DIR, "wind_country_year_month.csv")
fwrite(wind_i_m, f_wind_m); message("Guardado viento mensual (dedup): ", f_wind_m)

# 4.3 Chunked computation of the shift with wind by (year-month); TOTAL and by SECTOR
compute_shift_chunked <- function(years, months, sectors, pairs, wind_i_m, emis_bysec, emis_tot){
  res_sec_list <- list()
  res_tot_list <- list()
  setkeyv(pairs, c("iso_i","iso_j"))
  
  for (yy in years){
    for (mm in months){
      # wind in i
      W_i <- wind_i_m[list(unique(pairs$iso_i), yy, mm), nomatch=0L]
      if(nrow(W_i)==0L) next
      setkey(W_i, iso3)
      
      # pairs restricted to i with wind
      pairs_w <- pairs[W_i, on = .(iso_i = iso3), nomatch = 0L, allow.cartesian = TRUE]
      if(nrow(pairs_w)==0L) next
      
      # wind weights
      pairs_w[, dtheta := angdiff(dir_from, az)]
      pairs_w[, w_wind := (pmax(cos(dtheta * pi/180), 0))^K_WIND * (speed^ALPHA_WIND)]
      pairs_w[, w_final := w * w_wind]
      
      # ---- TOTAL (summing over sectors) ----
      E_tot <- emis_tot[list(unique(pairs_w$iso_j), yy, mm), nomatch=0L]
      if(nrow(E_tot)){
        setkey(E_tot, iso3)
        pwe_tot <- pairs_w[E_tot, on = .(iso_j = iso3), nomatch = 0L, allow.cartesian = TRUE]
        if(nrow(pwe_tot)){
          pwe_tot[, contrib := w_final * as.numeric(value_m)]
          agg_tot <- pwe_tot[, .(shift_wind_total = sum(contrib, na.rm = TRUE)), by = .(iso_i)]
          agg_tot[, `:=`(year = yy, month = mm)]
          setnames(agg_tot, "iso_i", "iso3")
          res_tot_list[[length(res_tot_list)+1L]] <- agg_tot
        }
      }
      
      # ---- BY SECTOR ----
      secs_ym <- unique(emis_bysec[year==yy & month==mm, sector])
      if(length(secs_ym)){
        for (ss in secs_ym){
          E_sec <- emis_bysec[list(unique(pairs_w$iso_j), yy, mm, ss), nomatch=0L]
          if(!nrow(E_sec)) next
          setkey(E_sec, iso3)
          pwe_sec <- pairs_w[E_sec, on = .(iso_j = iso3), nomatch = 0L, allow.cartesian = TRUE]
          if(nrow(pwe_sec)){
            pwe_sec[, contrib := w_final * as.numeric(value_m)]
            agg_sec <- pwe_sec[, .(shift_wind = sum(contrib, na.rm = TRUE)), by = .(iso_i)]
            agg_sec[, `:=`(year = yy, month = mm, sector = ss)]
            setnames(agg_sec, "iso_i", "iso3")
            res_sec_list[[length(res_sec_list)+1L]] <- agg_sec
          }
        }
      }
      rm(W_i, pairs_w, E_tot, pwe_tot, E_sec, pwe_sec, agg_tot, agg_sec); gc(FALSE)
    }
  }
  list(
    by_sector_month = if(length(res_sec_list)) rbindlist(res_sec_list, fill = TRUE) else data.table(),
    total_month     = if(length(res_tot_list)) rbindlist(res_tot_list, fill = TRUE) else data.table()
  )
}

years_vec   <- sort(unique(emis_for_shift_m_bysec$year))
months_vec  <- 1:12
sectors_vec <- sort(unique(emis_for_shift_m_bysec$sector))

out_chunk <- compute_shift_chunked(
  years     = years_vec,
  months    = months_vec,
  sectors   = sectors_vec,
  pairs     = pairs,
  wind_i_m  = wind_i_m,
  emis_bysec= emis_for_shift_m_bysec,
  emis_tot  = emis_for_shift_m_total
)

agg_wind_sec_m <- out_chunk$by_sector_month
agg_wind_tot_m <- out_chunk$total_month

# Save monthly
f_shift_wind_m_bysec <- file.path(OUT_DIR, "shift_wind_country_year_month_bysector.csv")
if(nrow(agg_wind_sec_m)) { fwrite(agg_wind_sec_m, f_shift_wind_m_bysec); message("Guardado: ", f_shift_wind_m_bysec) }

f_shift_wind_m_total <- file.path(OUT_DIR, "shift_wind_country_year_month_TOTAL.csv")
if(nrow(agg_wind_tot_m)) { fwrite(agg_wind_tot_m, f_shift_wind_m_total); message("Guardado: ", f_shift_wind_m_total) }

# 4.4 ANNUAL aggregate (by sector and total)
shift_wind_y_bysec <- if(nrow(agg_wind_sec_m)) agg_wind_sec_m[
  , .(shift_wind = sum(shift_wind, na.rm = TRUE)), by = .(iso3, year, sector)
] else data.table()
f_shift_wind_y_bysec <- file.path(OUT_DIR, "shift_wind_country_year_bysector.csv")
if(nrow(shift_wind_y_bysec)) { fwrite(shift_wind_y_bysec, f_shift_wind_y_bysec); message("Guardado: ", f_shift_wind_y_bysec) }

if(nrow(shift_wind_y_bysec)){
  shift_wind_y_bysec[, sector_clean := gsub("[^A-Za-z0-9]+","_", sector)]
  shift_wind_y_bysec_WIDE <- dcast(shift_wind_y_bysec[, .(iso3, year, sector_clean, shift_wind)],
                                   iso3 + year ~ sector_clean, value.var = "shift_wind", fill = 0)
  f_shift_wind_y_bysec_w <- file.path(OUT_DIR, "shift_wind_country_year_bysector_WIDE.csv")
  fwrite(shift_wind_y_bysec_WIDE, f_shift_wind_y_bysec_w); message("Guardado: ", f_shift_wind_y_bysec_w)
}

shift_wind_y_total <- if(nrow(agg_wind_tot_m)) agg_wind_tot_m[
  , .(shift_wind_total = sum(shift_wind_total, na.rm = TRUE)), by = .(iso3, year)
] else data.table()
f_shift_wind_y_total <- file.path(OUT_DIR, "shift_wind_country_year_TOTAL.csv")
if(nrow(shift_wind_y_total)) { fwrite(shift_wind_y_total, f_shift_wind_y_total); message("Guardado: ", f_shift_wind_y_total) }

# ===== Consistency checks =====
if(nrow(shift_wind_y_total) && nrow(shift_wind_y_bysec)){
  chk <- merge(shift_wind_y_total,
               shift_wind_y_bysec[, .(shift_wind_total_from_sectors = sum(shift_wind, na.rm = TRUE)),
                                  by = .(iso3, year)],
               by = c("iso3","year"), all.x = TRUE)
  chk[, diff := shift_wind_total - shift_wind_total_from_sectors]
  message("Chequeo ANUAL (Total - Suma sectores):"); print(summary(chk$diff))
}

if(nrow(agg_wind_tot_m) && nrow(agg_wind_sec_m)){
  chk_m <- merge(agg_wind_tot_m,
                 agg_wind_sec_m[, .(shift_wind_total_from_sectors = sum(shift_wind, na.rm = TRUE)),
                                by = .(iso3, year, month)],
                 by = c("iso3","year","month"), all.x = TRUE)
  chk_m[, diff := shift_wind_total - shift_wind_total_from_sectors]
  message("Chequeo MENSUAL (Total - Suma sectores):"); print(summary(chk_m$diff))
}

message("Todo OK. Archivos en 'outputs/':")
print(c(f_emis,
        f_shift_geom,
        f_wind_m,
        f_emis_m,
        f_shift_wind_m_bysec,
        f_shift_wind_m_total,
        f_shift_wind_y_bysec,
        f_shift_wind_y_bysec_w,
        f_shift_wind_y_total))


# ===== 6) DIAGNOSTICS OF DISTANCE AND WIND WEIGHTS =====

# --- 6.1 Diagnostic of DISTANCE weights ---
if (exists("pairs")) {
  # Overall summary of distances and weights
  dist_summary <- pairs[, .(
    n_pairs     = .N,
    dist_min_km = min(dist_km, na.rm = TRUE),
    dist_max_km = max(dist_km, na.rm = TRUE),
    w_min       = min(w, na.rm = TRUE),
    w_max       = max(w, na.rm = TRUE)
  )]
  message("Resumen pesos de distancia:")
  print(dist_summary)
  
  # Some example pairs (closest and farthest)
  message("Ejemplos de pares más cercanos:")
  print(pairs[order(dist_km)][1:10, .(iso_i, iso_j, dist_km, w)])
  
  message("Ejemplos de pares más lejanos:")
  print(pairs[order(-dist_km)][1:10, .(iso_i, iso_j, dist_km, w)])
  
  # Save all distance weights to CSV
  f_pairs_w <- file.path(OUT_DIR, "diagnostic_distance_weights_pairs.csv")
  fwrite(pairs[, .(iso_i, iso_j, dist_km, w)], f_pairs_w)
  message("Guardado diagnostico de pesos de distancia: ", f_pairs_w)
} else {
  warning("Objeto 'pairs' no existe, no se pueden generar diagnósticos de distancia.")
}

# --- 6.2 Diagnostic of WIND weights (choose year/month) ---
if (exists("pairs") && exists("wind_i_m")) {
  
  diag_year  <- 2010   # <- year of the diagnostic (change as needed)
  diag_month <- 7      # <- month (1-12) of the diagnostic (change as needed)
  
  W_i_diag <- wind_i_m[year == diag_year & month == diag_month]
  if (nrow(W_i_diag) == 0L) {
    warning("No hay datos de viento para year=", diag_year,
            " month=", diag_month, ". No se genera diagnóstico de viento.")
  } else {
    setkey(W_i_diag, iso3)
    
    # Pairs restricted to receptor countries with wind in that year-month
    pairs_w_diag <- pairs[W_i_diag,
                          on = .(iso_i = iso3),
                          nomatch = 0L, allow.cartesian = TRUE]
    
    # Wind weights and final weight (distance * wind)
    pairs_w_diag[, dtheta  := angdiff(dir_from, az)]
    pairs_w_diag[, w_wind  := (pmax(cos(dtheta * pi/180), 0))^K_WIND * (speed^ALPHA_WIND)]
    pairs_w_diag[, w_final := w * w_wind]
    
    message("Ejemplos de pesos de viento (primeras 20 filas):")
    print(pairs_w_diag[1:20,
                       .(iso_i, iso_j, year = diag_year, month = diag_month,
                         dist_km, w,
                         dir_from, az, dtheta, speed,
                         w_wind, w_final)])
    
    # Save everything to CSV
    f_wind_diag <- file.path(
      OUT_DIR,
      sprintf("diagnostic_wind_weights_%d_%02d.csv", diag_year, diag_month)
    )
    
    fwrite(pairs_w_diag[, .(
      iso_i, iso_j,
      year  = diag_year,
      month = diag_month,
      dist_km, w,
      dir_from, az, dtheta, speed,
      w_wind, w_final
    )], f_wind_diag)
    
    message("Guardado diagnostico de pesos de viento: ", f_wind_diag)
  }
  
} else {
  warning("No existen 'pairs' y/o 'wind_i_m'; no se genera diagnóstico de viento.")
}
