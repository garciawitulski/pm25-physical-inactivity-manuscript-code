
############################################################
## Instruments for PM2.5: imported-pollution indices
##
## Part 1 (sections 0-10): population-weighted monthly wind speed and
##   direction by country, from ERA5.
## Part 2: indices built from the EDGAR/HTAP emissions of the other
##   countries, weighted by distance: annual index by quadrant (no wind)
##   and monthly index weighted by wind direction.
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
# Imported-pollution indices (SHIFT) from EDGAR/HTAP emissions
# ------------------------------------------------------------
# Reads EDGAR/HTAP v3.1 (XLSX with months + Annual) and computes:
#   1) annual "geometric" SHIFT by quadrant (no wind)
#   2) monthly SHIFT with ERA5 winds using country points (centroids),
#      with the wind read from a population-weighted CSV
# Writes:
#   - outputs/emis_country_year_species.csv
#   - outputs/shift_upwind_country_year.csv
#   - outputs/emis_country_year_month_species.csv
#   - outputs/wind_country_year_month.csv
#   - outputs/shift_upwind_country_year_month.csv
#   - outputs/shift_upwind_country_year_from_monthly.csv
# ------------------------------------------------------------

# ===== Packages =====
need <- c("readxl","stringr","dplyr","tidyr","data.table",
          "sf","rnaturalearth","rnaturalearthdata","geosphere",
          "countrycode","fs","ncdf4","raster","lubridate")
to_install <- setdiff(need, rownames(installed.packages()))
if(length(to_install)) install.packages(to_install, repos="https://cloud.r-project.org")
invisible(lapply(need, library, character.only = TRUE))

# ===== Config =====
# Folder with the EDGAR/HTAP emission workbooks (edgar_HTAPv3_1_*.xlsx), which
# are third-party inputs not distributed with the repository. Default location,
# relative to the project root: data_raw/EDGAR_HTAPv3_1. Set the environment
# variable PM25_EDGAR_DIR to read them from another folder.
INPUT_DIR <- Sys.getenv("PM25_EDGAR_DIR", unset = "data_raw/EDGAR_HTAPv3_1")
OUT_DIR   <- "outputs"; dir.create(OUT_DIR, showWarnings = FALSE)

# Single NetCDF with u and v + time (no longer used when the wind CSV is read)
NC_PATH   <- "WIND_ERA5.nc"

# CSV with population-weighted monthly wind by country (written in section 10)
WIND_CSV_PATH <- "WIND10m_mensual_pop_long.csv"

FILES <- dir(INPUT_DIR, pattern = "^edgar_HTAPv3_1_.*\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
if(!length(FILES)) stop("No se encontró ningún XLSX 'edgar_HTAPv3_1_*.xlsx' en: ", INPUT_DIR)

years_keep        <- 2000:2022
pollutants_keep   <- c("SO2","NOX","NH3","NMVOC","OC","BC")
# Species summed within the SHIFT (adjustable)
POLLUTANTS_FOR_SHIFT <- c("SO2","NOX","OC","BC","NMVOC","NH3")

D0_km               <- 300   # kernel 1/(1+(d/D0)^2)
MIN_KM              <- 0   # exclude pairs closer than X km (0 disables)
STANDARDIZE_BY_YEAR <- FALSE

# Wind parameters (for the monthly option)
K_WIND     <- 1     # angular penalty: cos(dtheta)^K
ALPHA_WIND <- 0   # power of the wind speed
DISTRIBUTE_ANNUAL_IF_NO_MONTHS <- TRUE  # if EDGAR has no monthly values, spreads Annual/12

# ===== Utilities =====
months_en <- c("January","February","March","April","May","June",
               "July","August","September","October","November","December")
month_idx <- function(x) match(tolower(x), tolower(months_en))

# normalise species names
std_substance <- function(x){
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\s+", "", x)
  x <- gsub("PM2_5|PM25|PM2\\.?5", "PM2.5", x)
  x <- gsub("^NOX$|^NO\\.?X$", "NOX", x)
  x
}

# detect the pollutant from the file name (to choose the sheet)
pollutant_from_filename <- function(f){
  s <- tolower(basename(f))
  s <- gsub("\\.xlsx$", "", s)
  pol <- sub("^edgar_htapv3_1_", "", s)
  pol <- toupper(pol)
  std_substance(pol)
}

# choose the data sheet (skips info/readme sheets and prefers 'edgar_HTAPv3_1_<pol>')
select_data_sheet <- function(path, pol){
  sh  <- readxl::excel_sheets(path)
  if(!length(sh)) return(NULL)
  shl <- tolower(sh)
  keep <- !grepl("info|readme|guide|desc|metadata", shl)
  sh2  <- sh[if(any(keep)) keep else TRUE]
  shl2 <- tolower(sh2)
  pol_low <- tolower(pol)
  alts <- unique(c(pol_low, gsub("\\.", "_", pol_low), gsub("[^a-z0-9]", "", pol_low)))
  exact <- paste0("edgar_htapv3_1_", alts)
  w <- which(shl2 %in% exact)
  if(length(w)) return(sh2[w[1]])
  pats <- c(paste0("^edgar_htapv3_1_(", paste(alts, collapse="|"), ")$"),
            paste0("edgar.*(", paste(alts, collapse="|"), ")"),
            paste0("(", paste(alts, collapse="|"), ")"))
  w <- which(Reduce(`|`, lapply(pats, function(p) grepl(p, shl2))))
  if(length(w)) return(sh2[w[1]])
  sh2[1]
}

# safe numeric coercion for decimal commas
to_num_comma <- function(x){
  if(is.numeric(x)) return(as.numeric(x))
  x <- gsub("\\s+", "", as.character(x))
  x <- gsub(",", ".", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

# "annual" reader (sums the months or uses 'Annual')
read_edgar_fixed <- function(path){
  pol   <- pollutant_from_filename(path)
  sheet <- select_data_sheet(path, pol)
  message("Leyendo: ", basename(path), " | hoja: ", sheet, " | pol (from file name): ", pol)
  df <- readxl::read_xlsx(path, sheet = sheet)
  
  names(df) <- trimws(names(df))
  nml <- tolower(names(df))
  col_sub   <- names(df)[match("substance", nml)]
  col_year  <- names(df)[match("year", nml)]
  col_ctry  <- names(df)[match("country", nml)]
  col_sect  <- names(df)[match("sector", nml)]
  col_ann   <- names(df)[match("annual", nml)]
  if(is.na(col_ann)){
    w <- which(grepl("^annual\\s*$", nml)); if(length(w)) col_ann <- names(df)[w[1]]
  }
  month_cols <- names(df)[tolower(names(df)) %in% tolower(months_en)]
  need <- c(col_year, col_ctry)
  if(any(is.na(need))){
    stop("Faltan columnas Year/Country en ", basename(path),
         ". Columnas detectadas: ", paste(names(df), collapse=", "))
  }
  keep <- unique(na.omit(c(col_sub, col_year, col_ctry, col_sect, month_cols, col_ann)))
  out  <- df[, keep, drop = FALSE]
  
  # months/Annual to numeric
  for(mc in month_cols) out[[mc]] <- to_num_comma(out[[mc]])
  if(!is.na(col_ann) && col_ann %in% names(out)) out[[col_ann]] <- to_num_comma(out[[col_ann]])
  
  # annual value = Annual if present and not NA; otherwise the sum of the months
  if(length(month_cols)){
    out$value_msum <- rowSums(out[, month_cols], na.rm = TRUE)
  } else out$value_msum <- NA_real_
  if(!is.na(col_ann) && col_ann %in% names(out)){
    out$value <- ifelse(is.na(out[[col_ann]]), out$value_msum, out[[col_ann]])
  } else out$value <- out$value_msum
  
  # ISO3
  out$iso3 <- toupper(out[[col_ctry]])
  bad <- nchar(out$iso3)!=3 | grepl("[^A-Z]", out$iso3)
  if(any(bad, na.rm=TRUE)){
    out$iso3[bad] <- countrycode::countrycode(out[[col_ctry]][bad],
                                              origin="country.name", destination="iso3c")
  }
  # Substance from the file (or fall back to the file name)
  if(!is.na(col_sub) && col_sub %in% names(out)) out$substance <- std_substance(out[[col_sub]])
  else out$substance <- std_substance(pol)
  
  res <- out |>
    dplyr::transmute(
      iso3      = toupper(iso3),
      year      = as.integer(.data[[col_year]]),
      substance = std_substance(substance),
      value     = as.numeric(value)
    ) |>
    dplyr::filter(!is.na(iso3), !is.na(year), !is.na(value))
  res
}

# MONTHLY reader (melts the months; if months are missing and Annual exists, spreads Annual/12)
read_edgar_monthly <- function(path){
  pol   <- pollutant_from_filename(path)
  sheet <- select_data_sheet(path, pol)
  message("Mensual | Leyendo: ", basename(path), " | hoja: ", sheet, " | pol (from file name): ", pol)
  df <- readxl::read_xlsx(path, sheet = sheet)
  
  names(df) <- trimws(names(df)); nml <- tolower(names(df))
  col_sub  <- names(df)[match("substance", nml)]
  col_year <- names(df)[match("year", nml)]
  col_ctry <- names(df)[match("country", nml)]
  col_ann  <- names(df)[match("annual", nml)]
  if(is.na(col_ann)){ w <- which(grepl("^annual\\s*$", nml)); if(length(w)) col_ann <- names(df)[w[1]] }
  mcols <- names(df)[tolower(names(df)) %in% tolower(months_en)]
  if(any(is.na(c(col_year, col_ctry)))) stop("Mensual | Faltan Year/Country en ", basename(path))
  
  keep <- unique(na.omit(c(col_sub, col_year, col_ctry, mcols, col_ann)))
  out  <- df[, keep, drop = FALSE]
  for(mc in mcols) out[[mc]] <- to_num_comma(out[[mc]])
  if(!is.na(col_ann) && col_ann %in% names(out)) out[[col_ann]] <- to_num_comma(out[[col_ann]])
  
  # clean ISO3
  out$iso3 <- toupper(out[[col_ctry]])
  bad <- nchar(out$iso3)!=3 | grepl("[^A-Z]", out$iso3)
  if(any(bad, na.rm=TRUE)){
    out$iso3[bad] <- countrycode::countrycode(out[[col_ctry]][bad],
                                              origin="country.name", destination="iso3c")
  }
  # Substance
  if(!is.na(col_sub) && col_sub %in% names(out)) out$substance <- std_substance(out[[col_sub]])
  else out$substance <- std_substance(pol)
  
  # add the Annual column (if present) under a standard name
  if(!is.na(col_ann) && col_ann %in% names(out)) out$Annual <- out[[col_ann]] else out$Annual <- NA_real_
  
  Lm <- data.table::as.data.table(out)
  Lm <- data.table::melt(Lm,
                         id.vars = c("iso3", col_year, "substance","Annual"),
                         measure.vars = intersect(names(out), months_en),
                         variable.name = "month_name", value.name = "value_m", variable.factor = FALSE)
  data.table::setnames(Lm, col_year, "year")
  Lm[, year := as.integer(year)]
  Lm[, month := month_idx(month_name)]
  
  if(DISTRIBUTE_ANNUAL_IF_NO_MONTHS){
    Lm[, has_m := any(!is.na(value_m)), by = .(iso3, year, substance)]
    Lm[is.na(value_m) & !has_m & !is.na(Annual), value_m := Annual/12]
    Lm[, has_m := NULL]
  }
  Lm <- Lm[year %in% years_keep & !is.na(month)]
  Lm[, value_m := as.numeric(value_m)]
  Lm <- Lm[!is.na(value_m)]
  Lm[, .(iso3, year, month, substance, value_m)]
}

# minimum angular difference in [0,180]
angdiff <- function(a, b) { d <- abs(((a - b + 180) %% 360) - 180); pmin(d, 180) }

# ===== 1) Read all files and aggregate by country-year-species (ANNUAL) =====
tb_list <- lapply(FILES, read_edgar_fixed)
lens <- sapply(tb_list, nrow); names(lens) <- basename(FILES)
message("Filas leídas por archivo (anual):"); print(lens)

tb_list <- Filter(function(x) nrow(x) > 0, tb_list)
if(!length(tb_list)) stop("No se obtuvo ninguna tabla anual con filas > 0.")

emis <- data.table::rbindlist(tb_list, fill = TRUE)
emis <- emis[year %in% years_keep]
emis <- emis[toupper(substance) %in% toupper(pollutants_keep)]
# Aggregate by country-year-species (sum over sectors)
emis <- emis[, .(value = sum(value, na.rm = TRUE)), by = .(iso3, year, substance)]

# Save the table of emissions by species (annual)
f_emis <- file.path(OUT_DIR, "emis_country_year_species.csv")
data.table::fwrite(emis, f_emis)
message("Guardado: ", f_emis)

message("Resumen por especie (anual):")
print(emis[, .N, by = substance][order(substance)])

# ===== 2) Centroids and receptor-emitter pairs =====
world <- rnaturalearth::ne_countries(scale = 10, returnclass = "sf") |>
  sf::st_transform(4326) |>
  dplyr::mutate(iso3 = .data$iso_a3) |>
  dplyr::filter(!is.na(iso3), iso3 != "-99", iso3 != "ATA")
world$rep_point <- sf::st_point_on_surface(world$geometry)
crd <- sf::st_coordinates(world$rep_point)
world <- world |> dplyr::mutate(lon = crd[,1], lat = crd[,2]) |> dplyr::select(iso3, lon, lat)
cents <- as.data.table(world)

# Check ISO3 codes present in the emissions but not in the world map (dropped in the merge)
missing_iso <- setdiff(unique(emis$iso3), cents$iso3)
if(length(missing_iso)){
  message("OJO: Hay ISO3 sin geometría en Natural Earth (omitidos en SHIFT): ",
          paste(missing_iso, collapse = ", "))
}

# i-j pairs
pairs <- data.table::CJ(iso_i = cents$iso3, iso_j = cents$iso3, unique = TRUE)[iso_i != iso_j]
pairs <- merge(pairs, cents[, .(iso_i = iso3, lat_i = lat, lon_i = lon)], by = "iso_i")
pairs <- merge(pairs, cents[, .(iso_j = iso3, lat_j = lat, lon_j = lon)], by = "iso_j")
pairs[, az := (geosphere::bearing(cbind(lon_i, lat_i), cbind(lon_j, lat_j)) + 360) %% 360]
pairs[, dist_km := geosphere::distHaversine(cbind(lon_i, lat_i), cbind(lon_j, lat_j)) / 1000]
if(MIN_KM > 0) pairs <- pairs[dist_km >= MIN_KM]
pairs[, q := fifelse(az <  90, 1L, fifelse(az < 180, 2L, fifelse(az < 270, 3L, 4L)))]
pairs[, w := 1 / (1 + (dist_km / D0_km)^2)]

# ===== 3) Geometric SHIFT by quadrant (ANNUAL, no wind) =====
emis_use <- copy(emis)
if(STANDARDIZE_BY_YEAR){
  emis_use <- emis_use[, .(value = as.numeric(scale(value))), by = .(iso3, year, substance)]
}
emis_for_shift <- emis_use[toupper(substance) %in% toupper(POLLUTANTS_FOR_SHIFT),
                           .(value = sum(value, na.rm = TRUE)),
                           by = .(iso3, year)]

dt_all <- merge(pairs, emis_for_shift, by.x = "iso_j", by.y = "iso3", allow.cartesian = TRUE)
if(nrow(dt_all) == 0L) stop("dt_all vacío: no hay intersección entre emis_for_shift$iso3 y centroides.")
dt_all[, contrib := w * as.numeric(value)]
agg_all <- dt_all[, .(shift = sum(contrib, na.rm = TRUE)), by = .(iso_i, year, q)]
shift_dt <- data.table::dcast(agg_all, iso_i + year ~ q, value.var = "shift", fill = 0)
data.table::setnames(shift_dt, old = c("1","2","3","4"), new = c("shift_q1","shift_q2","shift_q3","shift_q4"))
data.table::setnames(shift_dt, "iso_i", "iso3")
shift_dt[, shift_dirty := shift_q3 + shift_q4]

f_shift <- file.path(OUT_DIR, "shift_upwind_country_year.csv")
data.table::fwrite(shift_dt, f_shift)
message("Guardado: ", f_shift)

# ===== 4) Monthly SHIFT with observed wind (country points) =====

# ---- 4.1 Monthly emissions ----
tbm_list <- lapply(FILES, read_edgar_monthly)
tbm_list <- Filter(function(x) nrow(x)>0, tbm_list)
if(!length(tbm_list)) stop("No se obtuvo ninguna tabla mensual EDGAR.")

emis_m <- data.table::rbindlist(tbm_list, fill = TRUE)
emis_m <- emis_m[toupper(substance) %in% toupper(pollutants_keep)]

emis_m_use <- copy(emis_m)
if(STANDARDIZE_BY_YEAR){
  emis_m_use <- emis_m_use[, .(value_m = as.numeric(scale(value_m))),
                           by = .(iso3, year, month, substance)]
}

emis_for_shift_m <- emis_m_use[toupper(substance) %in% toupper(POLLUTANTS_FOR_SHIFT),
                               .(value_m = sum(value_m, na.rm = TRUE)),
                               by = .(iso3, year, month)]

f_emis_m <- file.path(OUT_DIR, "emis_country_year_month_species.csv")
data.table::fwrite(emis_m, f_emis_m)
message("Guardado (mensual): ", f_emis_m)

# ---- 4.2 Monthly wind: use the population-weighted CSV ----
if(!file.exists(WIND_CSV_PATH)) stop("No se encontró el CSV de viento: ", WIND_CSV_PATH)

wind_raw <- data.table::fread(WIND_CSV_PATH)

# Adjust these names if the wind CSV uses different ones
cols_needed <- c("ISO_A3","year","month","wind_spd_pop","wind_dir_pop")
if(!all(cols_needed %in% names(wind_raw))){
  stop("El CSV de viento no tiene las columnas esperadas: ",
       paste(cols_needed, collapse = ", "),
       ". Columnas disponibles: ", paste(names(wind_raw), collapse = ", "))
}

wind_i_m <- wind_raw[year %in% years_keep,
                     .(iso3     = ISO_A3,
                       year     = as.integer(year),
                       month    = as.integer(month),
                       speed    = as.numeric(wind_spd_pop),
                       dir_from = as.numeric(wind_dir_pop))]

f_wind_m <- file.path(OUT_DIR, "wind_country_year_month.csv")
data.table::fwrite(wind_i_m, f_wind_m)
message("Guardado viento mensual (desde CSV pop-ponderado): ", f_wind_m)

# ---- 4.3 Monthly SHIFT with wind (country points) ----
dt_all_m <- merge(pairs, emis_for_shift_m, by.x="iso_j", by.y="iso3", allow.cartesian=TRUE)
dt_all_m <- merge(dt_all_m, wind_i_m, by.x=c("iso_i","year","month"),
                  by.y=c("iso3","year","month"),
                  all.x=TRUE, allow.cartesian=TRUE)
dt_all_m <- dt_all_m[!is.na(dir_from) & !is.na(speed)]

dt_all_m[, dtheta := angdiff(dir_from, az)]
dt_all_m[, w_wind := (pmax(cos(dtheta * pi/180), 0))^K_WIND * (speed^ALPHA_WIND)]
dt_all_m[, w_final := w * w_wind]
dt_all_m[, contrib := w_final * as.numeric(value_m)]

agg_m <- dt_all_m[, .(shift = sum(contrib, na.rm = TRUE)), by = .(iso_i, year, month, q)]
shift_m <- data.table::dcast(agg_m, iso_i + year + month ~ q, value.var = "shift", fill = 0)
data.table::setnames(shift_m, old = c("1","2","3","4"),
                     new = c("shift_q1","shift_q2","shift_q3","shift_q4"))
data.table::setnames(shift_m, "iso_i", "iso3")
shift_m[, shift_dirty := shift_q3 + shift_q4]

f_shift_m <- file.path(OUT_DIR, "shift_upwind_country_year_month.csv")
data.table::fwrite(shift_m, f_shift_m)
message("Guardado (mensual): ", f_shift_m)

# ---- 4.4 Annual aggregate from the monthly SHIFT ----
shift_y_from_m <- shift_m[, .(
  shift_q1 = sum(shift_q1, na.rm = TRUE),
  shift_q2 = sum(shift_q2, na.rm = TRUE),
  shift_q3 = sum(shift_q3, na.rm = TRUE),
  shift_q4 = sum(shift_q4, na.rm = TRUE),
  shift_dirty = sum(shift_dirty, na.rm = TRUE)
), by = .(iso3, year)]

f_shift_y_from_m <- file.path(OUT_DIR, "shift_upwind_country_year_from_monthly.csv")
data.table::fwrite(shift_y_from_m, f_shift_y_from_m)
message("Guardado (anual desde mensual): ", f_shift_y_from_m)

message("Todo OK. Archivos en 'outputs/':")
print(c(f_emis, f_shift, f_emis_m, f_wind_m, f_shift_m, f_shift_y_from_m))
