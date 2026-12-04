# IJE Figure 2: country-level projected change in physical inactivity under SSP1-2.6, SSP2-4.5, SSP5-8.5,
# and the Supplementary burden maps (attributable deaths per 100 000; productivity losses, % of GDP).
#
# Source: published manuscript figure `figM3_projection_burden_maps`
# (R/figures_02_04.R at the repository root, lines 108-200 map helpers and 437-482 figure body).
# The Robinson projection, country polygons, colour ramps, the rule for
# the common colour limit (98th percentile of absolute values across all three scenarios, rounded up to two
# significant digits) and the input column are verbatim.
#
# Figure 2 maps the percentage-point CHANGE in prevalence, PI2050_pct - PI2020_pct (negative = lower
# inactivity), which equals -pi_reduction_pp_PI0 in the input (checked below). The same limits (+/-z) are
# used for the three maps, with blue for decreases and red for increases, as in the published maps.
#
# Usage, from the project root (the folder analysis/ of the repository):
#   Rscript manuscript_IJE/revised/figures/source/figure2_IJE.R [DATA_ROOT] [OUT_DIR]
#
# The two arguments are optional; the defaults are resolved from the location of this script.
#   DATA_ROOT  folder with the processed inputs (outputs/derived/pm25_country_scenario_figure_data.csv
#              and outputs/derived/msa_temperature_style_previews/). Default: the environment variable
#              PM25_DATA_ROOT if set, otherwise data/ at the repository root.
#   OUT_DIR    existing folder for Figure2.pdf, Figure2.png and Figure2.tif. Default: ../final.
# The supplementary burden maps are written to ../../supplement/figures.

options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else getwd()
})
# Repository root, five levels above this script (analysis/manuscript_IJE/revised/figures/source/).
root <- if (length(args) >= 1) args[1] else Sys.getenv("PM25_DATA_ROOT", unset = "")
if (!nzchar(root)) {
  root <- file.path(normalizePath(file.path(script_dir, "..", "..", "..", "..", ".."),
                                  winslash = "/", mustWork = FALSE), "data")
}
if (!dir.exists(root)) {
  stop("Data folder not found: ", root,
       "\nPass it as the first argument or set PM25_DATA_ROOT.", call. = FALSE)
}
fig_dir <- if (length(args) >= 2) args[2] else file.path(dirname(script_dir), "final")
supp_dir <- file.path(dirname(dirname(script_dir)), "supplement", "figures")

INK <- "#1a1a1a"; INK2 <- "#4d4d4d"; SPINE <- "#8c8c8c"; LAND_NA <- "#D6D6D6"
SCEN_ORDER <- c("RCP26", "RCP45", "RCP85")
SCEN_LABS  <- c(RCP26 = "SSP1-2.6", RCP45 = "SSP2-4.5", RCP85 = "SSP5-8.5")
FAN_STROKE <- c(RCP26 = "#0072B2", RCP45 = "#E69F00", RCP85 = "#B2182B")
pal_div         <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))   # low = blue, high = red
pal_div_benefit <- grDevices::colorRampPalette(c("#B2182B", "#F7F7F7", "#2166AC"))   # low = red, high = blue
read_csv0 <- function(path) utils::read.csv(path, check.names = FALSE, na.strings = c("", "NA", "."), comment.char = "")
num <- function(x) suppressWarnings(as.numeric(x))

panel_letter <- function(txt, adj_x = -0.14, line = 0.55) {
  mtext(toupper(txt), side = 3, line = line, at = par("usr")[1] + adj_x * diff(par("usr")[1:2]),
        font = 2, cex = 1.05, col = INK)
}

# ---------------------------------------------------------------- Robinson projection + map support (verbatim)
rob_lat <- seq(0, 90, by = 5)
rob_X <- c(1.0000, 0.9986, 0.9954, 0.9900, 0.9822, 0.9730, 0.9600, 0.9427, 0.9216,
           0.8962, 0.8679, 0.8350, 0.7986, 0.7597, 0.7186, 0.6732, 0.6213, 0.5722, 0.5322)
rob_Y <- c(0.0000, 0.0620, 0.1240, 0.1860, 0.2480, 0.3100, 0.3720, 0.4340, 0.4958,
           0.5571, 0.6176, 0.6769, 0.7346, 0.7903, 0.8435, 0.8936, 0.9394, 0.9761, 1.0000)
rob_fx <- stats::splinefun(rob_lat, rob_X, method = "natural")
rob_fy <- stats::splinefun(rob_lat, rob_Y, method = "natural")
project_robinson <- function(lon, lat) {
  list(x = 0.8487 * rob_fx(abs(lat)) * lon * pi / 180,
       y = 1.3523 * sign(lat) * rob_fy(abs(lat)))
}
prev_dir <- file.path(root, "outputs", "derived", "msa_temperature_style_previews")
wc <- read_csv0(file.path(prev_dir, "world_coords.csv"))
wa <- read_csv0(file.path(prev_dir, "world_attributes.csv"))
wc$lon <- num(wc$lon); wc$lat <- num(wc$lat); wc$`_ID` <- as.integer(wc$`_ID`)
wa$id <- as.integer(wa$id)
wc <- wc[wc$`_ID` %in% wa$id[wa$CONTINENT != "Antarctica"], ]
proj_parts <- list()
for (dat in split(wc, wc$`_ID`)) {
  id <- as.character(dat$`_ID`[1])
  miss <- is.na(dat$lon) | is.na(dat$lat)
  grp <- cumsum(miss)
  parts <- split(dat[!miss, c("lon", "lat")], grp[!miss])
  pp <- list()
  for (p in parts) {
    if (nrow(p) >= 3) {
      pr <- project_robinson(p$lon, p$lat)
      pp[[length(pp) + 1]] <- cbind(pr$x, pr$y)
    }
  }
  if (length(pp) > 0) proj_parts[[id]] <- pp
}
map_xlim <- range(unlist(lapply(proj_parts, function(pl) lapply(pl, function(m) range(m[, 1])))))
map_ylim <- range(unlist(lapply(proj_parts, function(pl) lapply(pl, function(m) range(m[, 2])))))
draw_world <- function(fill_by_id, border = "white", lwd = 0.18) {
  plot.new()
  plot.window(xlim = map_xlim, ylim = map_ylim, asp = 1, xaxs = "i", yaxs = "i")
  for (nm in names(proj_parts)) {
    col <- fill_by_id[[nm]]
    if (is.null(col) || is.na(col)) col <- LAND_NA
    for (m in proj_parts[[nm]]) polygon(m[, 1], m[, 2], col = col, border = border, lwd = lwd)
  }
}
map_fill <- function(objectid, values, zlim, palette_fun, n = 256) {
  pal <- palette_fun(n)
  v <- pmax(zlim[1], pmin(zlim[2], values))
  idx <- pmax(1L, pmin(n, floor((v - zlim[1]) / diff(zlim) * (n - 1)) + 1L))
  setNames(as.list(pal[idx]), as.character(objectid))
}
colorbar_h <- function(x0, x1, y0, y1, zlim, palette_fun, title = "", diverging = FALSE,
                       cex = 0.62, n = 256, fmt = "%.0f", truncated = FALSE,
                       dir_labels = NULL, nodata = FALSE, title_offset = 1.15, dir_cols = c("#B2182B", "#2166AC")) {
  pal <- palette_fun(n)
  xs <- seq(x0, x1, length.out = n + 1)
  for (i in seq_len(n)) rect(xs[i], y0, xs[i + 1], y1, col = pal[i], border = NA)
  rect(x0, y0, x1, y1, col = NA, border = SPINE, lwd = 0.5)
  labs_at <- if (diverging) c(zlim[1], 0, zlim[2]) else c(zlim[1], zlim[2])
  for (lv in labs_at) {
    lx <- x0 + (lv - zlim[1]) / diff(zlim) * (x1 - x0)
    segments(lx, y0, lx, y0 - 0.25 * (y1 - y0), col = SPINE, lwd = 0.5)
    lab <- sub("^-", "−", sprintf(fmt, lv))
    if (lv > 0) lab <- paste0("+", lab)
    if (truncated && lv == zlim[1]) lab <- paste0("\u2264", lab)
    if (truncated && lv == zlim[2]) lab <- paste0("\u2265", lab)
    text(lx, y0 - 1.05 * (y1 - y0), lab, cex = cex, col = INK2, xpd = NA)
  }
  if (!is.null(dir_labels)) {
    text(x0, y1 + 0.55 * (y1 - y0), dir_labels[1], cex = cex, col = dir_cols[1], adj = c(0, 0), font = 2, xpd = NA)
    text(x1, y1 + 0.55 * (y1 - y0), dir_labels[2], cex = cex, col = dir_cols[2], adj = c(1, 0), font = 2, xpd = NA)
  }
  if (nodata) {
    sw <- 0.35 * (y1 - y0)
    sx <- x1 + 0.055 * (x1 - x0)
    rect(sx, (y0 + y1) / 2 - sw, sx + 0.03, (y0 + y1) / 2 + sw, col = LAND_NA, border = SPINE, lwd = 0.4, xpd = NA)
    text(sx + 0.04, (y0 + y1) / 2, "No estimate", cex = cex, col = INK2, adj = c(0, 0.5), xpd = NA)
  }
  if (nzchar(title)) text((x0 + x1) / 2, y1 + title_offset * (y1 - y0), title, cex = cex + 0.04, col = INK2, xpd = NA)
}
round_up2 <- function(z) {  # verbatim: round up to two significant digits
  mag <- 10^floor(log10(z))
  ceiling(z / mag * 10) / 10 * mag
}

# ---------------------------------------------------------------- data
scen <- read_csv0(file.path(root, "outputs", "derived", "pm25_country_scenario_figure_data.csv"))
for (v in c("pi_reduction_pp_PI0", "PI2020_pct", "PI2050_pct", "deaths_per_100k", "costs_share_gdp")) scen[[v]] <- num(scen[[v]])
scen$objectid <- as.integer(scen$objectid)
scen$pi_change_pp <- scen$PI2050_pct - scen$PI2020_pct
ok <- is.finite(scen$pi_change_pp) & is.finite(scen$pi_reduction_pp_PI0)
stopifnot(max(abs(scen$pi_change_pp[ok] + scen$pi_reduction_pp_PI0[ok])) < 1e-8)

vals_all <- scen$pi_reduction_pp_PI0[is.finite(scen$pi_reduction_pp_PI0)]
z <- round_up2(as.numeric(stats::quantile(abs(vals_all), 0.98)))   # identical rule to the published figure

log_vals <- list(colour_limit_pp = z)
for (s in SCEN_ORDER) {
  d <- scen[scen$scenario == s & is.finite(scen$pi_change_pp), ]
  log_vals[[paste0(s, "_countries_mapped")]] <- nrow(d)
  log_vals[[paste0(s, "_countries_increase")]] <- sum(d$pi_change_pp > 0)
  log_vals[[paste0(s, "_countries_decrease")]] <- sum(d$pi_change_pp < 0)
  log_vals[[paste0(s, "_countries_beyond_limit")]] <- sum(abs(d$pi_change_pp) > z)
  log_vals[[paste0(s, "_min_change")]] <- min(d$pi_change_pp)
  log_vals[[paste0(s, "_max_change")]] <- max(d$pi_change_pp)
}

# ---------------------------------------------------------------- Figure 2
plot_fig2 <- function() {
  layout(rbind(c(1, 2), c(3, 4)))
  par(oma = c(0.2, 0.2, 0.6, 0.2), mar = c(0.2, 0.3, 2.2, 0.3))
  letters_ <- c(RCP26 = "a", RCP45 = "b", RCP85 = "c")
  for (s in SCEN_ORDER) {
    d <- scen[scen$scenario == s & is.finite(scen$pi_change_pp) & is.finite(scen$objectid), ]
    draw_world(map_fill(d$objectid, d$pi_change_pp, c(-z, z), pal_div), border = "#C8CDD3", lwd = 0.16)
    mtext(SCEN_LABS[[s]], side = 3, line = 0.9, cex = 0.95, col = FAN_STROKE[[s]], font = 2)
    mtext(sprintf("Inactivity lower in %d and higher in %d of %d countries",
                  sum(d$pi_change_pp < 0), sum(d$pi_change_pp > 0), nrow(d)),
          side = 3, line = 0.05, cex = 0.72, col = INK2)
    panel_letter(letters_[[s]], adj_x = 0.0, line = 0.9)
  }
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  text(0.5, 0.86, "Projected change in the prevalence of physical inactivity,\n2020 to 2040\u20132059 (percentage points)",
       cex = 0.86, col = INK, font = 2)
  colorbar_h(0.10, 0.82, 0.46, 0.56, c(-z, z), pal_div, diverging = TRUE, cex = 0.78, fmt = "%.0f",
             truncated = TRUE, dir_labels = c("Lower inactivity", "Higher inactivity"),
             dir_cols = c("#2166AC", "#B2182B"), nodata = TRUE)
  text(0.5, 0.18, sprintf("Same colour scale in all three maps; values beyond \u00b1%g pp take the end colours.", z),
       cex = 0.72, col = INK2)
}

# ---------------------------------------------------------------- Supplementary burden maps (rows 2-3 of published figure)
plot_supp_burden <- function() {
  layout(rbind(c(1, 2, 3), c(4, 4, 4), c(5, 6, 7), c(8, 8, 8)), heights = c(1, 0.24, 1, 0.24))
  par(oma = c(0.2, 2.6, 1.8, 0.4), mar = c(0.1, 0.25, 0.6, 0.25))
  rows <- list(
    list(col = "deaths_per_100k", lab = "Avoided deaths",
         cb = "Annual deaths attributable to physical inactivity per 100,000 population at mid-century", fmt = "%.0f",
         dirs = c("Added deaths", "Avoided deaths")),
    list(col = "costs_share_gdp", lab = "Productivity losses",
         cb = "Productivity losses at mid-century (% of GDP)", fmt = "%.3f",
         dirs = c("Added losses", "Avoided losses"))
  )
  row_letters <- list(c(RCP26 = "a", RCP45 = "b", RCP85 = "c"), c(RCP26 = "d", RCP45 = "e", RCP85 = "f"))
  first <- TRUE
  for (ri in seq_along(rows)) {
    r <- rows[[ri]]
    vals <- scen[[r$col]][is.finite(scen[[r$col]])]
    zz <- round_up2(as.numeric(stats::quantile(abs(vals), 0.98)))
    log_vals[[paste0(r$col, "_colour_limit")]] <<- zz
    for (s in SCEN_ORDER) {
      d <- scen[scen$scenario == s & is.finite(scen[[r$col]]) & is.finite(scen$objectid), ]
      draw_world(map_fill(d$objectid, d[[r$col]], c(-zz, zz), pal_div_benefit), border = "#C8CDD3", lwd = 0.16)
      if (first) mtext(SCEN_LABS[[s]], side = 3, line = 0.15, cex = 0.8, col = FAN_STROKE[[s]], font = 2)
      if (s == "RCP26") mtext(r$lab, side = 2, line = 0.4, cex = 0.74, col = INK, font = 2)
      panel_letter(row_letters[[ri]][[s]], adj_x = 0.0, line = if (first) 0.15 else 0.05)
    }
    first <- FALSE
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
    colorbar_h(0.38, 0.62, 0.5, 0.86, c(-zz, zz), pal_div_benefit, diverging = TRUE,
               title = r$cb, cex = 0.68, fmt = r$fmt, truncated = TRUE,
               dir_labels = r$dirs, nodata = TRUE, title_offset = 1.85)
  }
}

W <- 7.2; H <- 4.5; PS <- 7.5; RES <- 600
stem <- file.path(fig_dir, "Figure2")
grDevices::cairo_pdf(paste0(stem, ".pdf"), width = W, height = H, family = "Arial", pointsize = PS)
plot_fig2(); grDevices::dev.off()
grDevices::png(paste0(stem, ".png"), width = W, height = H, units = "in", res = RES, type = "cairo-png",
               family = "Arial", bg = "white", pointsize = PS)
plot_fig2(); grDevices::dev.off()
grDevices::tiff(paste0(stem, ".tif"), width = W, height = H, units = "in", res = RES, type = "cairo",
                family = "Arial", bg = "white", pointsize = PS, compression = "lzw")
plot_fig2(); grDevices::dev.off()

grDevices::png(file.path(supp_dir, "figS_burden_maps_deaths_productivity.png"), width = 11.6, height = 5.3,
               units = "in", res = 300, type = "cairo-png", family = "Arial", bg = "white")
plot_supp_burden(); grDevices::dev.off()

lv <- unlist(log_vals)
write.csv(data.frame(quantity = names(lv), value = unname(lv)),
          file.path(script_dir, "figure2_printed_values.csv"), row.names = FALSE)
print(lv)
