# =============================================================================
# FINAL paper figure set: multi-panel composites assembled from the
# replication figures, organised so each composite tells one story and no
# estimation is shown twice.
#
# Manuscript:
#   figM1  IV anatomy (first stage + reduced form binscatters)
#   figM2  PM2.5 exposure, observed and projected (fanA + histogram + climatology)
#   figM3  projected change in PI by 2050 (global Monte-Carlo wedge + maps)
#   figM4  health and economic burden maps
# Online appendix:
#   figA1  cross-country descriptives (average maps + scatter diagnostics)
#   figA2  sex-stratified projection maps (Men / Women)
#   figA3  projected PI levels by country (slopegraph)
#   figA4  robustness of the response function (models + subgroups)
#   figA6  local-projection dynamics (optional)
#
# Outputs -> outputs/figures/paper_final/   (PDF + PNG 300 dpi, manifest.csv)
# Base R + cairo only.
# =============================================================================

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = FALSE)
sp <- sub("--file=", "", args[grepl("--file=", args)])
script_dir <- if (length(sp) > 0) dirname(normalizePath(sp[1], winslash = "/")) else normalizePath(getwd(), winslash = "/")
# Project root (analysis/), two levels above this script; inputs and outputs are relative to it.
root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

fig_dir <- file.path(root, "outputs", "figures", "paper_final")
drv_dir <- file.path(root, "outputs", "derived", "msa_style_replication")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Style + helpers
# ---------------------------------------------------------------------------
BLUE <- "#2A6EBB"; TEAL <- "#3FA396"; MAGENTA <- "#C6417F"; GOLD <- "#E8A013"
INK <- "#1a1a1a"; INK2 <- "#4d4d4d"; MUTED <- "#7a7a7a"
GRID_HAIR <- "#ececec"; NULL_LINE <- "#333333"; SPINE <- "#8c8c8c"; LAND_NA <- "#D6D6D6"
PT_GRAY <- "#AEB8C2"   # neutral data-point fill for binscatters

SCEN_ORDER <- c("RCP26", "RCP45", "RCP85")
SCEN_LABS  <- c(RCP26 = "SSP1-2.6", RCP45 = "SSP2-4.5", RCP85 = "SSP5-8.5")
# scenario colours graded by co-benefit: blue = largest projected co-benefits,
# amber = intermediate, dark red = smallest; matches the blue = benefit /
# red = burden semantics of the diverging maps (identity always doubled by an
# explicit legend or panel title; hues are CVD-separable with distinct lightness)
FAN_STROKE <- c(RCP26 = "#0072B2", RCP45 = "#E69F00", RCP85 = "#B2182B")
FAN_ALPHA  <- c(RCP26 = 0.32, RCP45 = 0.50, RCP85 = 0.30)
OBS_LINE   <- "#ABABAB"   # observed-history hairlines (grey, so amber stays free)

pal_div         <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))
pal_div_benefit <- grDevices::colorRampPalette(c("#B2182B", "#F7F7F7", "#2166AC"))
pal_seq_pi <- grDevices::colorRampPalette(c("#FCEFF6", "#DA9BBC", "#8E2F62"))
pal_seq_pm <- grDevices::colorRampPalette(c("#FDF4DE", "#E8A013", "#6E4A05"))

REF_PM <- 5
xlab_pm <- expression(paste("Population-weighted PM"[2.5], " (", mu, "g/m"^3, ")"))
ylab_pp <- "Percentage-point difference in physical inactivity (95% CI)"

read_csv0 <- function(path) utils::read.csv(path, check.names = FALSE, na.strings = c("", "NA", "."), comment.char = "")
alpha_col <- function(col, a) grDevices::adjustcolor(col, alpha.f = a)
num <- function(x) suppressWarnings(as.numeric(x))

manifest <- data.frame(stem = character(), pdf = character(), png = character())
save_figure <- function(stem, width, height, plot_fun) {
  pdf_path <- file.path(fig_dir, paste0(stem, ".pdf"))
  png_path <- file.path(fig_dir, paste0(stem, ".png"))
  grDevices::cairo_pdf(pdf_path, width = width, height = height, family = "Arial")
  plot_fun(); grDevices::dev.off()
  grDevices::png(png_path, width = width, height = height, units = "in", res = 300,
                 type = "cairo-png", family = "Arial", bg = "white")
  plot_fun(); grDevices::dev.off()
  cat("wrote", stem, "\n")
  manifest <<- rbind(manifest, data.frame(stem = stem, pdf = pdf_path, png = png_path))
}

style_panel <- function(xlim, ylim, xat = NULL, yat = NULL, xlab = "", ylab = "",
                        grid_y = TRUE, xlabels = TRUE, cex_lab = 0.78) {
  plot.new(); plot.window(xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "r")
  if (is.null(xat)) xat <- pretty(xlim, 6)
  if (is.null(yat)) yat <- pretty(ylim, 5)
  if (grid_y) abline(h = yat, col = GRID_HAIR, lwd = 0.7)
  axis(1, at = xat, labels = if (isTRUE(xlabels)) xat else FALSE, col = SPINE, col.ticks = SPINE,
       col.axis = INK2, cex.axis = 0.82, tck = -0.02, mgp = c(2, 0.45, 0), lwd = 0.8)
  axis(2, at = yat, col = SPINE, col.ticks = SPINE, col.axis = INK2,
       cex.axis = 0.82, tck = -0.02, mgp = c(2, 0.55, 0), las = 1, lwd = 0.8)
  if (nzchar(as.character(xlab)[1]) || is.expression(xlab)) mtext(xlab, side = 1, line = 1.9, cex = cex_lab, col = INK2)
  if (nzchar(as.character(ylab)[1]) || is.expression(ylab)) mtext(ylab, side = 2, line = 2.45, cex = cex_lab, col = INK2)
  invisible(list(xat = xat, yat = yat))
}

panel_letter <- function(txt, adj_x = -0.14, line = 0.55) {
  txt <- toupper(txt)
  mtext(txt, side = 3, line = line, at = par("usr")[1] + adj_x * diff(par("usr")[1:2]),
        font = 2, cex = 1.05, col = INK)
}

fig_note <- function(txt, cex = 0.6, start = 0.15, step = 0.72) {
  wrap_chars <- max(80, floor(grDevices::dev.size("in")[1] * 17.5))
  lines <- strwrap(txt, width = wrap_chars)
  for (i in seq_along(lines)) {
    mtext(lines[i], side = 1, line = start + (i - 1) * step, outer = TRUE,
          adj = 0.01, cex = cex, col = MUTED)
  }
}

wq <- function(x, w, p) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  sapply(p, function(pp) x[which(cw >= pp)[1]])
}
wmean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  sum(x[ok] * w[ok]) / sum(w[ok])
}

reg_short <- function(x) {
  x <- gsub(" \\(.*\\)$", "", x)
  x <- gsub("Latin America & Caribbean", "Lat. America & Carib.", x)
  x <- gsub("Europe & Central Asia", "Europe & Cent. Asia", x)
  x
}

dr_curve <- function(x, beta, se, ref = REF_PM) {
  d <- log(x / ref) / log(1.1)
  list(est = beta * d, lo = beta * d - 1.96 * se * abs(d), hi = beta * d + 1.96 * se * abs(d))
}

# ---------------------------------------------------------------------------
# Robinson projection + map support
# ---------------------------------------------------------------------------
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

cat("loading map support...\n")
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
                       dir_labels = NULL, nodata = FALSE, title_offset = 1.15) {
  pal <- palette_fun(n)
  xs <- seq(x0, x1, length.out = n + 1)
  for (i in seq_len(n)) rect(xs[i], y0, xs[i + 1], y1, col = pal[i], border = NA)
  rect(x0, y0, x1, y1, col = NA, border = SPINE, lwd = 0.5)
  labs_at <- if (diverging) c(zlim[1], 0, zlim[2]) else c(zlim[1], zlim[2])
  for (lv in labs_at) {
    lx <- x0 + (lv - zlim[1]) / diff(zlim) * (x1 - x0)
    segments(lx, y0, lx, y0 - 0.25 * (y1 - y0), col = SPINE, lwd = 0.5)
    lab <- sprintf(fmt, lv)
    # censored scale: flag that end values extend beyond the bar limits
    if (truncated && lv == zlim[1]) lab <- paste0("≤", lab)
    if (truncated && lv == zlim[2]) lab <- paste0("≥", lab)
    text(lx, y0 - 1.05 * (y1 - y0), lab, cex = cex, col = INK2, xpd = NA)
  }
  if (!is.null(dir_labels)) {
    text(x0, y1 + 0.55 * (y1 - y0), dir_labels[1], cex = cex - 0.04, col = "#B2182B",
         adj = c(0, 0), font = 3, xpd = NA)
    text(x1, y1 + 0.55 * (y1 - y0), dir_labels[2], cex = cex - 0.04, col = "#2166AC",
         adj = c(1, 0), font = 3, xpd = NA)
  }
  if (nodata) {
    sw <- 0.35 * (y1 - y0)
    sx <- x1 + 0.055 * (x1 - x0)
    rect(sx, (y0 + y1) / 2 - sw, sx + 0.014, (y0 + y1) / 2 + sw,
         col = LAND_NA, border = SPINE, lwd = 0.4, xpd = NA)
    text(sx + 0.019, (y0 + y1) / 2, "No data", cex = cex - 0.02, col = INK2,
         adj = c(0, 0.5), xpd = NA)
  }
  if (nzchar(title)) text((x0 + x1) / 2, y1 + title_offset * (y1 - y0), title,
                          cex = cex + 0.04, col = INK2, xpd = NA)
}

# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
cat("loading data...\n")
panel <- read_csv0(file.path(root, "Data_base.csv"))
coefs <- read_csv0(file.path(root, "coef_allmodels_pm25.csv"))
bench <- read_csv0(file.path(root, "outputs", "derived", "benchmark_iv_parameters.csv"))
scen  <- read_csv0(file.path(root, "outputs", "derived", "pm25_country_scenario_figure_data.csv"))
glob  <- read_csv0(file.path(root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020",
                             "final", "global_summary_histPM_PI2020.csv"))
mon   <- read_csv0(file.path(root, "PM25_mensual_pop_long.csv"))
lp    <- read_csv0(file.path(drv_dir, "lp_sum.csv"))

for (v in c("PI0", "PI1", "PI2", "pm25", "pm25_mean", "lnz_wind", "lnpm25_10")) panel[[v]] <- num(panel[[v]])
panel$objectid <- as.integer(panel$objectid); panel$año <- as.integer(panel$año)
for (v in c("beta", "se", "ll", "ul")) { coefs[[v]] <- num(coefs[[v]]); bench[[v]] <- num(bench[[v]]) }
for (v in c("pop_est", "pm25_obs_2020_ugm3", "pm25_proj2050_ugm3", "pm25_change_factor",
            "PI2020_pct", "PI2050_pct", "deaths_per_100k", "costs_share_gdp",
            "delta_pi_pp_PI0", "delta_pi_pp_PI1", "delta_pi_pp_PI2",
            "pi_reduction_pp_PI0", "pi_reduction_pp_PI1", "pi_reduction_pp_PI2",
            "pi_reduction_pp_ci_low_PI0", "pi_reduction_pp_ci_high_PI0",
            "pi_reduction_pp_ci_low_PI1", "pi_reduction_pp_ci_high_PI1",
            "pi_reduction_pp_ci_low_PI2", "pi_reduction_pp_ci_high_PI2",
            "pproj_bounded_beta_low_PI0", "pproj_bounded_beta_high_PI0",
            "PI2050_pct_ci_low", "PI2050_pct_ci_high",
            "avoidable_deaths_2050", "saved_costs_2050",
            "avoidable_deaths_2050_ci_low", "avoidable_deaths_2050_ci_high",
            "saved_costs_2050_ci_low", "saved_costs_2050_ci_high",
            "gdp_total")) scen[[v]] <- num(scen[[v]])
scen$objectid <- as.integer(scen$objectid)
glob$delta_x <- num(glob$delta_x)
mon$pm25_pop_weighted <- num(mon$pm25_pop_weighted); mon$POP_EST <- num(mon$POP_EST)
mon$OBJECTID <- as.integer(mon$OBJECTID)
lp$horizon <- num(lp$horizon); lp$beta <- num(lp$beta); lp$se <- num(lp$se)

bench_by <- setNames(split(bench, bench$outcome), bench$outcome)
pop_by_obj <- aggregate(list(pop = scen$pop_est), by = list(objectid = scen$objectid), FUN = max)
OUTCOLS <- c(PI0 = BLUE, PI1 = TEAL, PI2 = MAGENTA)
OUTLABS <- c(PI0 = "Overall", PI1 = "Men", PI2 = "Women")

panel_country <- aggregate(panel[, c("PI0", "pm25_mean")],
                           by = list(objectid = panel$objectid), FUN = mean, na.rm = TRUE)
panel_country <- merge(panel_country, pop_by_obj, by = "objectid", all.x = TRUE)

pm_q <- stats::quantile(panel$pm25_mean, probs = c(0.01, 0.99), na.rm = TRUE)
pm_lo <- min(REF_PM - 1, pm_q[1])
pm_grid <- seq(pm_lo, pm_q[2], length.out = 260)

# Five-year monthly exposure window ending with the estimation period.
mrec <- mon[mon$year >= 2016 & mon$year <= 2020 &
              is.finite(mon$pm25_pop_weighted) & is.finite(mon$POP_EST), ]

# =============================================================================
# figM2 - from exposure to inactivity, per scenario (manuscript Figure 2)
#   a-c: observed country PM2.5 trajectories 2000-2020 + projected paths to
#        2050 (per scenario columns)
#   d-f: observed country PI prevalence 2000-2020 + projected 2050 levels
#        (bounded-logit route), column-aligned with a-c
#   g:   Monte-Carlo wedge of the projected global bounded reduction
# =============================================================================
save_figure("figM2_exposure_pi_projection", 12.6, 11.4, function() {
  layout(rbind(c(1, 2, 3), c(4, 5, 6), c(7, 8, 9)), heights = c(1, 1.05, 1))
  par(oma = c(0.9, 0.6, 0.6, 0.3))

  # --- a-c: exposure fans
  # NOTE: the observed history uses the `pm25` annual country series, i.e. the
  # SAME series that the projection route anchors on (pm25_obs_2020 == pm25 at
  # 2020), so projected paths start exactly where the observed lines end.
  # The estimation exposure (pm25_mean) is a different aggregation and is
  # shown in appendix figure S1.
  par(mar = c(2.9, 3.9, 1.8, 1.3))
  obs <- panel[is.finite(panel$pm25), c("objectid", "año", "pm25")]
  obs <- merge(obs, pop_by_obj, by = "objectid", all.x = TRUE)
  yrs <- sort(unique(obs$año))
  med_obs <- sapply(yrs, function(y) { dd <- obs[obs$año == y, ]; wq(dd$pm25, dd$pop, 0.5) })
  # Show every observed trajectory and projected endpoint.  The previous
  # 99.5th-percentile cap (about 80.5 ug/m3) clipped observed country-years
  # that reach 101.5 ug/m3 in panels a-c.
  fan_pm_max <- max(
    obs$pm25,
    scen$pm25_obs_2020_ugm3,
    scen$pm25_proj2050_ugm3,
    na.rm = TRUE
  )
  ylf <- c(0, ceiling((fan_pm_max * 1.03) / 5) * 5)
  letters_ <- c(RCP26 = "a", RCP45 = "b", RCP85 = "c")

  for (s in SCEN_ORDER) {
    d <- scen[scen$scenario == s & is.finite(scen$pm25_obs_2020_ugm3) &
                is.finite(scen$pm25_proj2050_ugm3) & is.finite(scen$pop_est), ]
    style_panel(c(2000, 2052.5), ylf, xat = c(2000, 2010, 2020, 2030, 2040, 2050),
                xlab = "Year", ylab = if (s == "RCP26") xlab_pm else "")
    abline(v = 2020, col = "#bfbfbf", lwd = 0.9, lty = "13")
    for (dd in split(obs, obs$objectid)) {
      dd <- dd[order(dd$año), ]
      lines(dd$año, dd$pm25, col = alpha_col(OBS_LINE, 0.45), lwd = 0.55)
    }
    segments(rep(2020, nrow(d)), d$pm25_obs_2020_ugm3, rep(2050, nrow(d)), d$pm25_proj2050_ugm3,
             col = alpha_col(FAN_STROKE[[s]], FAN_ALPHA[[s]]), lwd = 0.55)
    lines(yrs, med_obs, col = INK, lwd = 1.9)
    qq <- wq(d$pm25_proj2050_ugm3, d$pop_est, c(0.10, 0.50, 0.90))
    lines(c(2020, 2050), c(med_obs[yrs == 2020], qq[2]), col = INK, lwd = 1.9, lty = "42")
    segments(2050, qq[1], 2050, qq[3], col = INK, lwd = 2.4)
    points(2050, qq[2], pch = 16, col = INK, cex = 0.8)
    text(2050.9, qq[2], sprintf("%.0f", qq[2]), cex = 0.72, col = INK, adj = c(0, 0.5), xpd = NA)
    mtext(SCEN_LABS[[s]], side = 3, line = 0.55, cex = 0.82, col = INK, font = 2)
    panel_letter(letters_[[s]], adj_x = -0.13)
  }

  # data prep for the PI panels (drawn in row 3, and used by panel f)
  d_all <- scen[is.finite(scen$PI2020_pct) & is.finite(scen$PI2050_pct) & is.finite(scen$pop_est), ]
  proj_ids <- unique(d_all$objectid)
  obs_pi <- panel[is.finite(panel$PI0) & panel$objectid %in% proj_ids, c("objectid", "año", "PI0")]
  obs_pi <- merge(obs_pi, pop_by_obj, by = "objectid", all.x = TRUE)
  mean_pi <- sapply(yrs, function(y) { dd <- obs_pi[obs_pi$año == y, ]; wmean(dd$PI0, dd$pop) })
  ylp <- range(obs_pi$PI0, d_all$PI2050_pct, na.rm = TRUE) + c(-1, 1)
  col_dn <- "#2166AC"; col_up <- "#B2182B"

  # --- d: exposure-distribution shift under all three scenarios
  par(mar = c(3.1, 3.9, 1.8, 0.9))
  binw <- 2.5
  brk <- seq(0, ceiling(max(mrec$pm25_pop_weighted, na.rm = TRUE) / binw) * binw, by = binw)
  wobs <- tapply(mrec$POP_EST, cut(mrec$pm25_pop_weighted, brk), sum)
  wobs[is.na(wobs)] <- 0; wobs <- 100 * wobs / sum(wobs)
  wsh <- sapply(SCEN_ORDER, function(s) {
    f <- scen[scen$scenario == s & is.finite(scen$pm25_change_factor), c("objectid", "pm25_change_factor")]
    names(f)[1] <- "OBJECTID"
    dd <- merge(mrec, f, by = "OBJECTID", all.x = TRUE)
    dd <- dd[is.finite(dd$pm25_change_factor), ]
    x_sh <- dd$pm25_pop_weighted * dd$pm25_change_factor
    w <- tapply(dd$POP_EST, cut(pmin(x_sh, max(brk) - 1e-9), brk), sum)
    w[is.na(w)] <- 0
    100 * w / sum(w)
  })
  xmax <- 80
  style_panel(c(0, xmax), c(0, max(wobs, wsh) * 1.07), xlab = xlab_pm,
              ylab = "Share of population-months (%)")
  ii <- which(brk[-length(brk)] < xmax)
  for (i in ii) rect(brk[i], 0, brk[i + 1], wobs[i], col = "#D9D9D9", border = "white", lwd = 0.4)
  for (s in rev(SCEN_ORDER)) {
    lines(rep(brk[c(ii, max(ii) + 1)], each = 2)[-1][1:(2 * length(ii))],
          rep(wsh[ii, s], each = 2), col = FAN_STROKE[[s]], lwd = 1.6,
          lty = if (s == "RCP26") "solid" else "62")
  }
  abline(v = c(5, 35), col = MUTED, lwd = 0.9, lty = "13")
  text(5, par("usr")[4] * 0.985, "WHO guideline", cex = 0.6, col = MUTED, adj = c(-0.05, 1))
  text(35, par("usr")[4] * 0.985, "WHO interim target 1", cex = 0.6, col = MUTED, adj = c(-0.05, 1))
  legend("topright", inset = c(0.01, 0.10),
         legend = c("Observed 2016-2020", paste("Shifted,", SCEN_LABS)),
         col = c("#D9D9D9", FAN_STROKE), lwd = c(7, 1.6, 1.6, 1.6),
         lty = c("solid", "solid", "62", "62"), bty = "n", cex = 0.7, text.col = INK, seg.len = 1.6)
  panel_letter("d", adj_x = -0.13)

  # --- e: monthly exposure climatology
  cl_obs <- sapply(1:12, function(m) {
    dd <- mrec[mrec$month == m, ]
    c(wmean(dd$pm25_pop_weighted, dd$POP_EST), wq(dd$pm25_pop_weighted, dd$POP_EST, c(0.1, 0.9)))
  })
  cl_sh <- sapply(SCEN_ORDER, function(s) {
    f <- scen[scen$scenario == s & is.finite(scen$pm25_change_factor), c("objectid", "pm25_change_factor")]
    names(f)[1] <- "OBJECTID"
    dd <- merge(mrec, f, by = "OBJECTID", all.x = TRUE)
    dd <- dd[is.finite(dd$pm25_change_factor), ]
    sapply(1:12, function(m) {
      d2 <- dd[dd$month == m, ]
      wmean(d2$pm25_pop_weighted * d2$pm25_change_factor, d2$POP_EST)
    })
  })
  ylb <- range(cl_obs, cl_sh, 0, 45)
  style_panel(c(1, 12), ylb, xat = 1:12, xlab = "", ylab = xlab_pm, xlabels = FALSE)
  text(1:12, par("usr")[3] - 0.05 * diff(par("usr")[3:4]),
       c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"),
       cex = 0.76, col = INK2, xpd = NA)
  mtext("Calendar month", side = 1, line = 1.9, cex = 0.78, col = INK2)
  polygon(c(1:12, 12:1), c(cl_obs[2, ], rev(cl_obs[3, ])), col = alpha_col("#9a9a9a", 0.18), border = NA)
  abline(h = c(5, 35), col = MUTED, lwd = 0.9, lty = "13")
  lines(1:12, cl_obs[1, ], col = INK, lwd = 2.2)
  for (s in SCEN_ORDER) lines(1:12, cl_sh[, s], col = FAN_STROKE[[s]], lwd = 1.9)
  legend("topright", inset = c(0.01, 0.01),
         legend = c("Observed (10th-90th pctile band)", paste("Shifted,", SCEN_LABS)),
         col = c(INK, FAN_STROKE), lwd = 2, bty = "n", cex = 0.7, text.col = INK, seg.len = 1.3)
  panel_letter("e", adj_x = -0.13)

  # --- f: global mean prevalence trajectory with scenario divergence
  par(mar = c(2.9, 3.9, 1.8, 4.6))
  glo <- lapply(SCEN_ORDER, function(s) {
    d <- d_all[d_all$scenario == s & is.finite(d_all$PI2050_pct_ci_low) &
                 is.finite(d_all$PI2050_pct_ci_high), ]
    c(m = wmean(d$PI2050_pct, d$pop_est),
      lo = wmean(pmin(d$PI2050_pct_ci_low, d$PI2050_pct_ci_high), d$pop_est),
      hi = wmean(pmax(d$PI2050_pct_ci_low, d$PI2050_pct_ci_high), d$pop_est))
  })
  names(glo) <- SCEN_ORDER
  m2020 <- mean_pi[yrs == 2020]
  yli <- range(mean_pi, unlist(glo))
  yli <- yli + c(-0.06, 0.06) * diff(yli)
  style_panel(c(2000, 2052.5), yli, xat = c(2000, 2010, 2020, 2030, 2040, 2050),
              xlab = "Year", ylab = "Prevalence of physical inactivity (%)")
  abline(v = 2020, col = "#bfbfbf", lwd = 0.9, lty = "13")
  for (s in SCEN_ORDER) {
    g <- glo[[s]]
    polygon(c(2020, 2050, 2050), c(m2020, g["lo"], g["hi"]),
            col = alpha_col(FAN_STROKE[[s]], 0.13), border = NA)
  }
  lines(yrs, mean_pi, col = INK, lwd = 2.2)
  # stagger endpoint labels that would collide
  ords <- order(sapply(glo, `[[`, "m"))
  lab_y <- sapply(glo, `[[`, "m")
  min_gap <- 0.055 * diff(yli)
  for (k in seq(2, length(ords))) {
    if (lab_y[ords[k]] - lab_y[ords[k - 1]] < min_gap) {
      lab_y[ords[k]] <- lab_y[ords[k - 1]] + min_gap
    }
  }
  for (s in SCEN_ORDER) {
    g <- glo[[s]]
    lines(c(2020, 2050), c(m2020, g["m"]), col = FAN_STROKE[[s]], lwd = 2.1, lty = "42")
    points(2050, g["m"], pch = 21, bg = "white", col = FAN_STROKE[[s]], lwd = 1.5, cex = 0.85)
    text(2051.2, lab_y[[s]], sprintf("%s  %.0f", SCEN_LABS[[s]], g["m"]),
         cex = 0.64, col = FAN_STROKE[[s]], font = 2, adj = c(0, 0.5), xpd = NA)
  }
  text(2001, par("usr")[4], "Shading: 95% interval from IV-coefficient uncertainty",
       cex = 0.58, col = MUTED, adj = c(0, 1), xpd = FALSE)
  panel_letter("f", adj_x = -0.13)

  # --- g-i: PI prevalence fans, observed history + projected 2050 levels
  par(mar = c(2.9, 3.9, 1.8, 1.3))
  letters3_ <- c(RCP26 = "g", RCP45 = "h", RCP85 = "i")
  for (s in SCEN_ORDER) {
    d <- d_all[d_all$scenario == s, ]
    style_panel(c(2000, 2052.5), ylp, xat = c(2000, 2010, 2020, 2030, 2040, 2050),
                xlab = "Year", ylab = if (s == "RCP26") "Prevalence of physical inactivity (%)" else "")
    abline(v = 2020, col = "#bfbfbf", lwd = 0.9, lty = "13")
    for (dd in split(obs_pi, obs_pi$objectid)) {
      dd <- dd[order(dd$año), ]
      lines(dd$año, dd$PI0, col = alpha_col(OBS_LINE, 0.45), lwd = 0.55)
    }
    up <- d$PI2050_pct > d$PI2020_pct
    segments(rep(2020, nrow(d)), d$PI2020_pct, rep(2050, nrow(d)), d$PI2050_pct,
             col = ifelse(up, alpha_col(col_up, 0.45), alpha_col(col_dn, 0.30)), lwd = 0.55)
    lines(yrs, mean_pi, col = INK, lwd = 1.9)
    m1 <- wmean(d$PI2050_pct, d$pop_est)
    lines(c(2020, 2050), c(mean_pi[yrs == 2020], m1), col = INK, lwd = 1.9, lty = "42")
    points(2050, m1, pch = 16, col = INK, cex = 0.8)
    text(2050.9, m1, sprintf("%.0f", m1), cex = 0.72, col = INK, adj = c(0, 0.5), xpd = NA)
    mtext(SCEN_LABS[[s]], side = 3, line = 0.55, cex = 0.78, col = INK, font = 2)
    panel_letter(letters3_[[s]], adj_x = -0.13)
  }
})


# =============================================================================
# figM3 - projected reductions and burden by country: PI reduction, avoided
# deaths, and cost savings (3 map rows x 3 scenarios, merged manuscript figure)
# =============================================================================
save_figure("figM3_projection_burden_maps", 11.6, 7.5, function() {
  layout(rbind(c(1, 2, 3), c(4, 4, 4), c(5, 6, 7), c(8, 8, 8), c(9, 10, 11), c(12, 12, 12)),
         heights = c(1, 0.19, 1, 0.19, 1, 0.19))
  par(oma = c(0.2, 2.6, 1.8, 0.4), mar = c(0.1, 0.25, 0.6, 0.25))
  # NOTE: costs_share_gdp is already expressed in per cent of GDP (e.g. 0.013
  # means 0.013% of GDP) - do not rescale it.
  rows <- list(
    list(col = "pi_reduction_pp_PI0", mult = 1, lab = "Physical inactivity",
         cb = "Change in physical inactivity at mid-century (pp)", fmt = "%.0f",
         dirs = c("Increase", "Reduction")),
    list(col = "deaths_per_100k", mult = 1, lab = "Avoided deaths",
         cb = "Annual deaths per 100,000 population at mid-century", fmt = "%.0f",
         dirs = c("Added deaths", "Avoided deaths")),
    list(col = "costs_share_gdp", mult = 1, lab = "Productivity losses",
         cb = "Productivity losses at mid-century (% of GDP)", fmt = "%.3f",
         dirs = c("Added losses", "Avoided losses"))
  )
  row_letters <- list(c(RCP26 = "a", RCP45 = "b", RCP85 = "c"),
                      c(RCP26 = "d", RCP45 = "e", RCP85 = "f"),
                      c(RCP26 = "g", RCP45 = "h", RCP85 = "i"))
  first <- TRUE
  round_up2 <- function(z) {  # round up to two significant digits
    mag <- 10^floor(log10(z))
    ceiling(z / mag * 10) / 10 * mag
  }
  for (ri in seq_along(rows)) {
    r <- rows[[ri]]
    vals_all <- scen[[r$col]][is.finite(scen[[r$col]])] * r$mult
    z <- round_up2(as.numeric(stats::quantile(abs(vals_all), 0.98)))
    for (s in SCEN_ORDER) {
      d <- scen[scen$scenario == s & is.finite(scen[[r$col]]) & is.finite(scen$objectid), ]
      draw_world(map_fill(d$objectid, d[[r$col]] * r$mult, c(-z, z), pal_div_benefit),
                 border = "#C8CDD3", lwd = 0.16)
      if (first) mtext(SCEN_LABS[[s]], side = 3, line = 0.15, cex = 0.8,
                       col = FAN_STROKE[[s]], font = 2)
      if (s == "RCP26") mtext(r$lab, side = 2, line = 0.4, cex = 0.74, col = INK, font = 2)
      panel_letter(row_letters[[ri]][[s]], adj_x = 0.0, line = if (first) 0.15 else 0.05)
    }
    first <- FALSE
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
    colorbar_h(0.38, 0.62, 0.5, 0.86, c(-z, z), pal_div_benefit, diverging = TRUE,
               title = r$cb, cex = 0.68, fmt = r$fmt, truncated = TRUE,
               dir_labels = r$dirs, nodata = TRUE,
               title_offset = 1.85)
  }
})

# =============================================================================
# figM5 - regional burden: avoided deaths and cost savings by region and
# scenario (diverging dodged bars; replaces the alluvial figure)
# =============================================================================
save_figure("figM5_burden_by_region", 11.4, 5.0, function() {
  layout(matrix(1:2, 1, 2), widths = c(1.32, 1))
  par(oma = c(2.6, 0.4, 1.6, 0.4))
  d <- scen[is.finite(scen$avoidable_deaths_2050) & is.finite(scen$saved_costs_2050) &
              !is.na(scen$region_wb) & nzchar(scen$region_wb), ]
  agg <- aggregate(list(deaths = d$avoidable_deaths_2050 / 1e6,
                        costs = d$saved_costs_2050 / 1e9),
                   by = list(region = d$region_wb, scenario = d$scenario), FUN = sum)
  ord <- agg[agg$scenario == "RCP26", c("region", "deaths")]
  regions <- ord$region[order(ord$deaths)]
  ypos <- setNames(seq_along(regions), regions)
  off <- c(RCP26 = 0.26, RCP45 = 0, RCP85 = -0.26)

  barpanel <- function(vcol, xlab, letter, left_labels) {
    xr <- range(0, agg[[vcol]])
    xr <- xr + c(-0.04, 0.06) * diff(xr)
    par(mar = c(2.9, if (left_labels) 11.5 else 1.2, 1.2, 1.6))
    plot.new(); plot.window(xlim = xr, ylim = c(0.45, length(regions) + 0.75), xaxs = "i")
    abline(h = seq_along(regions), col = GRID_HAIR, lwd = 0.7)
    abline(v = 0, col = NULL_LINE, lwd = 0.9)
    axis(1, col = SPINE, col.ticks = SPINE, col.axis = INK2, cex.axis = 0.8,
         tck = -0.02, mgp = c(2, 0.45, 0), lwd = 0.8)
    mtext(xlab, side = 1, line = 1.9, cex = 0.78, col = INK2)
    for (s in SCEN_ORDER) {
      ds <- agg[agg$scenario == s, ]
      yy <- ypos[ds$region] + off[[s]]
      rect(0, yy - 0.11, ds[[vcol]], yy + 0.11, col = FAN_STROKE[[s]], border = NA)
    }
    if (left_labels) {
      text(par("usr")[1] - 0.015 * diff(par("usr")[1:2]), ypos, regions, adj = c(1, 0.5),
           cex = 0.78, col = INK2, xpd = NA)
    }
    panel_letter(letter, adj_x = if (left_labels) -0.02 else -0.04, line = 0.15)
  }
  barpanel("deaths", "Annual PI-attributable deaths avoided at mid-century (millions)", "a", TRUE)
  barpanel("costs", "Avoided productivity losses (Int$ billion, constant 2021 PPP)", "b", FALSE)
  fig_note(paste("Regional totals of annual physical-inactivity-attributable deaths avoided (a) and avoided productivity",
                 "losses (b) at mid-century under each scenario (GFDL-ESM4 x benchmark IV response, PAF and friction-period",
                 "routes; sums over the 145 countries in the burden sample). Bars extending left of zero indicate",
                 "added deaths or productivity losses. Regions ordered by avoided deaths under SSP1-2.6. The two outcomes rank",
                 "regions differently because the friction-cost valuation weights each death by employment and GDP",
                 "per worker; global and regional totals: manuscript table 1."), start = 0.35)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("top", inset = c(0, 0.005), legend = SCEN_LABS, fill = unname(FAN_STROKE),
         border = NA, horiz = TRUE, bty = "n", cex = 0.8, text.col = INK)
})

# =============================================================================
# figT1_burden_by_region - graphical replacement for manuscript Table 1, as a
# shaded "graphical table" (heatmap) in the style of annex figure S5: three
# panels (avoided deaths, avoided productivity losses, and % of GDP), each a
# region x scenario grid with cells shaded by magnitude (blue = larger avoided
# burden, red = added burden) and the value printed in every cell; the Global
# total is a bold, separated row at the top of each panel
# =============================================================================
save_figure("figT1_burden_by_region", 12.0, 6.0, function() {
  layout(matrix(1:3, 1, 3), widths = c(1.62, 1, 1))
  par(oma = c(0.9, 0.4, 0.4, 0.4))
  d <- scen[is.finite(scen$avoidable_deaths_2050) & is.finite(scen$saved_costs_2050) &
              is.finite(scen$gdp_total) & !is.na(scen$region_wb) & nzchar(scen$region_wb), ]
  agg <- aggregate(list(deaths = d$avoidable_deaths_2050 / 1e6,
                        costs = d$saved_costs_2050 / 1e9,
                        sc = d$saved_costs_2050, gdp = d$gdp_total),
                   by = list(region = d$region_wb, scenario = d$scenario), FUN = sum)
  agg$gdp_pct <- agg$sc / agg$gdp * 100
  glob <- aggregate(list(deaths = d$avoidable_deaths_2050 / 1e6,
                         costs = d$saved_costs_2050 / 1e9,
                         sc = d$saved_costs_2050, gdp = d$gdp_total),
                    by = list(scenario = d$scenario), FUN = sum)
  glob$gdp_pct <- glob$sc / glob$gdp * 100
  glob$region <- "Global"
  full <- rbind(agg[, c("region", "scenario", "deaths", "costs", "gdp_pct")],
                glob[, c("region", "scenario", "deaths", "costs", "gdp_pct")])

  ord <- agg[agg$scenario == "RCP26", c("region", "deaths")]
  regions <- ord$region[order(-ord$deaths)]        # descending -> largest on top
  reg_full <- function(x) gsub(" \\(.*\\)$", "", x) # keep full World Bank names
  R <- length(regions)
  yreg <- setNames(seq(R, 1), regions)             # first (largest) at top
  y_glob <- R + 1.4                                # sample total sits above, with a gap

  # Diverging palette (ColorBrewer RdBu, reversed): deep red = added burden,
  # white = none, deep blue = avoided burden. A two-slope mapping keeps white
  # fixed at zero, so the small added-burden cells read as red and the negative
  # range is shown in the colour key.
  pal_div <- grDevices::colorRampPalette(c(
    "#B2182B", "#D6604D", "#F4A582", "#FDDBC7",
    "#F7F7F7",
    "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC", "#08519C"))(255)
  clampi <- function(i) pmax(1L, pmin(255L, as.integer(i)))

  heatpanel <- function(vcol, title, unit, letter, fmt, dig, left_labels) {
    rv_all <- round(full[[vcol]], dig)
    vmax <- max(rv_all[rv_all > 0], na.rm = TRUE)
    vmin <- if (any(rv_all < 0, na.rm = TRUE)) min(rv_all[rv_all < 0], na.rm = TRUE) else 0
    has_neg <- vmin < 0
    idx_of <- function(v) {                          # two-slope: white (128) at 0
      rv <- round(v, dig)
      if (rv == 0) 128L
      else if (rv > 0) clampi(128 + round(min(1, rv / vmax) * 127))
      else clampi(128 - round(min(1, rv / vmin) * 127))
    }
    cell_fill <- function(v) pal_div[idx_of(v)]
    is_dark   <- function(v) abs(idx_of(v) - 128L) > 95L
    fmt_lab   <- function(v) {                        # avoid a spurious "-0.00"
      lab <- sprintf(fmt, v)
      if (grepl("^-0[.]?0*$", lab)) lab <- sub("-", "", lab)
      lab
    }
    par(mar = c(3.4, if (left_labels) 13.0 else 0.6, 3.1, 0.6))
    plot.new(); plot.window(xlim = c(0, 3), ylim = c(0.3, y_glob + 0.55), yaxs = "i")

    for (si in seq_along(SCEN_ORDER)) {
      s <- SCEN_ORDER[si]
      text(si - 0.5, y_glob + 0.62, SCEN_LABS[[s]], cex = 0.74, col = FAN_STROKE[[s]],
           font = 2, xpd = NA)
    }
    g <- 0.045                                       # thin white gap between tiles
    draw_cells <- function(rg, y, h) {
      for (si in seq_along(SCEN_ORDER)) {
        s <- SCEN_ORDER[si]
        v <- full[[vcol]][full$region == rg & full$scenario == s]
        if (length(v) == 0 || !is.finite(v)) next
        rect(si - 1 + g, y - h, si - g, y + h, col = cell_fill(v), border = "white", lwd = 0.6)
        text(si - 0.5, y, fmt_lab(v), cex = 0.76, font = if (rg == "Global") 2 else 1,
             col = if (is_dark(v)) "white" else INK)
      }
    }
    for (rg in regions) draw_cells(rg, yreg[[rg]], 0.42)
    draw_cells("Global", y_glob, 0.46)
    mtext(sprintf("%s (%s)", title, unit), side = 3, line = 1.55, at = 1.5,
          cex = 0.74, col = INK, font = 2)
    if (left_labels) {
      xl <- par("usr")[1] - 0.04 * diff(par("usr")[1:2])
      text(xl, yreg, reg_full(regions), adj = c(1, 0.5), cex = 0.84, col = INK2, xpd = NA)
      text(xl, y_glob, "Global", adj = c(1, 0.5), cex = 0.84, col = INK, font = 2, xpd = NA)
    }
    # diverging colour key: red (added) -- white (0) -- blue (avoided)
    nb <- 128; cbx0 <- 0.35; cbx1 <- 2.65; cby <- -0.06; cbh <- 0.17
    xmid <- (cbx0 + cbx1) / 2
    xs <- seq(cbx0, cbx1, length.out = nb + 1)
    for (i in seq_len(nb)) {
      t <- (i - 0.5) / nb
      pidx <- if (has_neg) {
        if (t < 0.5) clampi(1 + round((t / 0.5) * 127)) else clampi(128 + round(((t - 0.5) / 0.5) * 127))
      } else clampi(128 + round(t * 127))
      rect(xs[i], cby - cbh, xs[i + 1], cby, col = pal_div[pidx], border = NA, xpd = NA)
    }
    rect(cbx0, cby - cbh, cbx1, cby, col = NA, border = SPINE, lwd = 0.4, xpd = NA)
    text(cbx0 - 0.05, cby - cbh / 2, if (has_neg) fmt_lab(vmin) else "0",
         cex = 0.6, col = INK2, adj = c(1, 0.5), xpd = NA)
    text(cbx1 + 0.05, cby - cbh / 2, fmt_lab(vmax), cex = 0.6, col = INK2, adj = c(0, 0.5), xpd = NA)
    if (has_neg) {
      text(xmid, cby - cbh - 0.12, "0", cex = 0.56, col = INK2, adj = c(0.5, 1), xpd = NA)
      text(cbx0, cby + 0.05, "added", cex = 0.52, col = "#B2182B", adj = c(0, 0), xpd = NA)
      text(cbx1, cby + 0.05, "avoided", cex = 0.52, col = "#2166AC", adj = c(1, 0), xpd = NA)
    }
    panel_letter(letter, adj_x = if (left_labels) -0.46 else -0.07, line = 1.7)
  }
  heatpanel("deaths",  "Avoided deaths",              "millions",    "a", "%.2f", 2, TRUE)
  heatpanel("costs",   "Avoided productivity losses", "Int$ billion", "b", "%.1f", 1, FALSE)
  heatpanel("gdp_pct", "Avoided losses",              "% of GDP",    "c", "%.3f", 3, FALSE)
})

# =============================================================================
# figA1_combined - annex S1 (landscape): outcome/exposure maps, instrument
# maps, and cross-country scatter diagnostics in one figure
# =============================================================================
save_figure("figA1_combined_descriptives", 13, 8.8, function() {
  layout(rbind(c(1, 2), c(3, 4), c(5, 6)), heights = c(1, 1, 1.12))
  par(oma = c(0.6, 0.4, 0.4, 0.4))

  colorbar_inmap <- function(zlim, palette_fun, fmt = "%.0f", n = 256) {
    x0 <- -0.75; x1 <- 0.75
    y0 <- map_ylim[1] + 0.02; y1 <- y0 + 0.11
    pal <- palette_fun(n)
    xs <- seq(x0, x1, length.out = n + 1)
    for (i in seq_len(n)) rect(xs[i], y0, xs[i + 1], y1, col = pal[i], border = NA)
    rect(x0, y0, x1, y1, col = NA, border = SPINE, lwd = 0.5)
    text(x0 - 0.05, (y0 + y1) / 2, sprintf(fmt, zlim[1]), cex = 0.6, col = INK2, adj = c(1, 0.5))
    text(x1 + 0.05, (y0 + y1) / 2, sprintf(fmt, zlim[2]), cex = 0.6, col = INK2, adj = c(0, 0.5))
  }

  # --- a: average PI map
  par(mar = c(0.4, 0.3, 1.5, 0.3))
  d <- panel_country[is.finite(panel_country$PI0), ]
  z1 <- round(as.numeric(stats::quantile(d$PI0, c(0.02, 0.98))))
  draw_world(map_fill(d$objectid, d$PI0, z1, pal_seq_pi))
  colorbar_inmap(z1, pal_seq_pi)
  mtext("Prevalence of physical inactivity, 2000-2020 average (%)", side = 3, line = 0.2,
        cex = 0.72, col = INK, font = 2)
  panel_letter("a", adj_x = 0.0, line = 0.2)

  # --- b: average PM2.5 map
  d2 <- panel_country[is.finite(panel_country$pm25_mean), ]
  z2 <- c(0, ceiling(as.numeric(stats::quantile(d2$pm25_mean, 0.98)) / 5) * 5)
  draw_world(map_fill(d2$objectid, d2$pm25_mean, z2, pal_seq_pm))
  colorbar_inmap(z2, pal_seq_pm)
  mtext(expression(bold(paste("Population-weighted PM"[2.5], ", 2000-2020 average (", mu, "g/m"^3, ")"))),
        side = 3, line = 0.2, cex = 0.72, col = INK)
  panel_letter("b", adj_x = 0.0, line = 0.2)

  # --- c: benchmark instrument map
  pal_seq_blue <- grDevices::colorRampPalette(c("#EFF5FA", "#7FAFD4", "#0B3D6B"))
  pal_seq_teal <- grDevices::colorRampPalette(c("#EDF7F5", "#7FC4B9", "#1F5E54"))
  zw <- aggregate(list(lnz = panel$lnz_wind), by = list(objectid = panel$objectid),
                  FUN = mean, na.rm = TRUE)
  zw <- zw[is.finite(zw$lnz), ]
  z3 <- round(as.numeric(stats::quantile(zw$lnz, c(0.02, 0.98))), 1)
  draw_world(map_fill(zw$objectid, zw$lnz, z3, pal_seq_blue))
  colorbar_inmap(z3, pal_seq_blue, fmt = "%.1f")
  mtext("Imported-pollution index (benchmark): mean log value, 2000-2020",
        side = 3, line = 0.2, cex = 0.72, col = INK)
  panel_letter("c", adj_x = 0.0, line = 0.2)

  # --- d: directional (geometric) instrument family map
  iso_by_obj <- unique(panel[!is.na(panel$iso3), c("objectid", "iso3")])
  geom <- read_csv0(file.path(root, "outputs", "shift_geometric_country_year_quadrants.csv"))
  for (v in c("shift_q1", "shift_q2", "shift_q3", "shift_q4")) geom[[v]] <- num(geom[[v]])
  geom$total <- geom$shift_q1 + geom$shift_q2 + geom$shift_q3 + geom$shift_q4
  gm <- aggregate(list(total = geom$total), by = list(iso3 = geom$iso3), FUN = mean, na.rm = TRUE)
  gm$lntot <- log(gm$total)
  gm <- merge(gm, iso_by_obj, by = "iso3")
  gm <- gm[is.finite(gm$lntot), ]
  z4 <- round(as.numeric(stats::quantile(gm$lntot, c(0.02, 0.98))), 1)
  draw_world(map_fill(gm$objectid, gm$lntot, z4, pal_seq_teal))
  colorbar_inmap(z4, pal_seq_teal, fmt = "%.1f")
  mtext("Directional shift-share instrument: mean log total, 2000-2020",
        side = 3, line = 0.2, cex = 0.72, col = INK, font = 2)
  panel_letter("d", adj_x = 0.0, line = 0.2)

  # --- e-f: cross-country scatters
  par(mar = c(3.1, 3.9, 1.6, 0.9))
  dd <- panel_country[is.finite(panel_country$PI0) & is.finite(panel_country$pm25_mean), ]
  dd$cex <- 0.5 + 1.7 * sqrt(dd$pop / max(dd$pop, na.rm = TRUE)); dd$cex[!is.finite(dd$cex)] <- 0.6

  style_panel(range(dd$pm25_mean) + c(-1, 2), range(dd$PI0) + c(-2, 2),
              xlab = xlab_pm, ylab = "Physical inactivity, period average (%)")
  points(dd$pm25_mean, dd$PI0, pch = 21, bg = alpha_col(BLUE, 0.35), col = alpha_col(BLUE, 0.8),
         lwd = 0.6, cex = dd$cex)
  ft <- stats::lm(PI0 ~ pm25_mean, data = dd)
  xx <- seq(min(dd$pm25_mean), max(dd$pm25_mean), length.out = 50)
  lines(xx, predict(ft, data.frame(pm25_mean = xx)), col = INK, lwd = 1.7, lty = "42")
  text(par("usr")[1] + 0.97 * diff(par("usr")[1:2]), par("usr")[3] + 0.05 * diff(par("usr")[3:4]),
       sprintf("slope %.2f pp per µg/m³", stats::coef(ft)[2]), cex = 0.72, col = INK2, adj = c(1, 0))
  panel_letter("e", adj_x = -0.06)

  early <- panel[panel$año <= 2004, ]; late <- panel[panel$año >= 2016, ]
  agg <- function(x) aggregate(x[, c("PI0", "pm25_mean")], by = list(objectid = x$objectid),
                               FUN = mean, na.rm = TRUE)
  e <- agg(early); l <- agg(late)
  ch <- merge(e, l, by = "objectid", suffixes = c("_e", "_l"))
  ch$dpi <- ch$PI0_l - ch$PI0_e; ch$dpm <- ch$pm25_mean_l - ch$pm25_mean_e
  ch <- merge(ch, pop_by_obj, by = "objectid", all.x = TRUE)
  ch$cex <- 0.5 + 1.7 * sqrt(ch$pop / max(ch$pop, na.rm = TRUE)); ch$cex[!is.finite(ch$cex)] <- 0.6
  ch <- ch[is.finite(ch$dpi) & is.finite(ch$dpm), ]
  style_panel(range(ch$dpm) + c(-1, 1), range(ch$dpi) + c(-1, 1),
              xlab = expression(paste("Change in PM"[2.5], ", 2000-04 to 2016-20 (", mu, "g/m"^3, ")")),
              ylab = "Change in physical inactivity (pp)")
  abline(h = 0, col = GRID_HAIR, lwd = 1.4); abline(v = 0, col = GRID_HAIR, lwd = 1.4)
  points(ch$dpm, ch$dpi, pch = 21, bg = alpha_col(BLUE, 0.35), col = alpha_col(BLUE, 0.8),
         lwd = 0.6, cex = ch$cex)
  ft2 <- stats::lm(dpi ~ dpm, data = ch)
  xx2 <- seq(min(ch$dpm), max(ch$dpm), length.out = 50)
  lines(xx2, predict(ft2, data.frame(dpm = xx2)), col = INK, lwd = 1.7, lty = "42")
  text(par("usr")[1] + 0.97 * diff(par("usr")[1:2]), par("usr")[3] + 0.05 * diff(par("usr")[3:4]),
       sprintf("slope %.2f pp per µg/m³", stats::coef(ft2)[2]), cex = 0.72, col = INK2, adj = c(1, 0))
  panel_letter("f", adj_x = -0.06)
})

# =============================================================================
# figA2_identification - annex S2: FE-only binscatters (a-b), dose-response by
# identification strategy with an Obradovich-style benchmark fan (c-e), and the
# subgroup forest with Monte-Carlo draw clouds (f)
# =============================================================================
save_figure("figA2_identification_robustness", 13.4, 9.0, function() {
  layout(rbind(c(1, 1, 1, 2, 2, 2), c(3, 3, 4, 4, 5, 5), c(6, 6, 6, 6, 6, 6)),
         heights = c(1, 1, 1.02))
  par(oma = c(0.6, 0.4, 0.4, 0.3))

  # --- a-b: FE-only binscatters
  par(mar = c(3.1, 3.9, 1.8, 0.8))
  d <- panel[is.finite(panel$lnz_wind) & is.finite(panel$lnpm25_10) & is.finite(panel$PI0), ]
  demean2 <- function(v, id, t, iters = 10) {
    r <- v
    for (i in seq_len(iters)) {
      r <- r - stats::ave(r, id)
      r <- r - stats::ave(r, t)
    }
    r + mean(v)
  }
  d$z <- demean2(d$lnz_wind, d$objectid, d$año)
  d$x <- demean2(d$lnpm25_10, d$objectid, d$año)
  d$y <- demean2(d$PI0, d$objectid, d$año)
  brk <- unique(stats::quantile(d$z, probs = seq(0, 1, length.out = 21)))
  d$bin <- cut(d$z, brk, include.lowest = TRUE)
  binplot <- function(yvar, ylab, letter, seed) {
    bx <- tapply(d$z, d$bin, mean)
    by <- tapply(d[[yvar]], d$bin, mean)
    ft <- stats::lm(stats::reformulate("z", yvar), data = d)
    style_panel(range(bx) + c(-1, 1) * diff(range(bx)) * 0.06,
                range(by) + c(-1, 1) * diff(range(by)) * 0.12,
                xlab = "Imported-pollution index",
                ylab = ylab)
    # Obradovich-style fan: 400 draws of (intercept, slope) from the OLS fit
    # on the underlying residualised country-year data, one thin line each
    V <- stats::vcov(ft)
    set.seed(seed)
    dr <- matrix(stats::rnorm(800), 400, 2) %*% chol(V)
    dr <- sweep(dr, 2, stats::coef(ft), "+")
    x2 <- range(bx) + c(-1, 1) * diff(range(bx)) * 0.06
    for (j in seq_len(400)) {
      lines(x2, dr[j, 1] + dr[j, 2] * x2, col = alpha_col(BLUE, 0.03), lwd = 0.3)
    }
    lines(x2, stats::coef(ft)[1] + stats::coef(ft)[2] * x2, col = BLUE, lwd = 2.1)
    points(bx, by, pch = 21, bg = PT_GRAY, col = "white", lwd = 0.9, cex = 1.4)
    text(par("usr")[1] + 0.96 * diff(par("usr")[1:2]), par("usr")[3] + 0.06 * diff(par("usr")[3:4]),
         sprintf("slope %.3f", stats::coef(ft)[2]), cex = 0.74, col = INK2, adj = c(1, 0))
    panel_letter(letter, adj_x = -0.07)
  }
  binplot("x", expression(paste("Scaled log PM"[2.5], " (10% units; fixed-effect residuals)")),
          "a", seed = 20260717)
  mtext("First stage", side = 3, line = 0.55, cex = 0.8, col = INK)
  binplot("y", "Physical inactivity (pp, FE-residualized)", "b", seed = 20260718)
  mtext("Reduced form", side = 3, line = 0.55, cex = 0.8, col = INK)

  # --- c-e: dose-response by identification strategy, benchmark draw fan
  par(mar = c(2.9, 3.9, 1.8, 0.7))
  spec <- list(
    list(model = 1, lab = "OLS", col = "#9a9a9a", lty = "42"),
    list(model = 3, lab = "IV: wind-bin-by-region", col = GOLD, lty = "solid"),
    list(model = 4, lab = "IV: directional shift-share", col = TEAL, lty = "solid"),
    list(model = 5, lab = "IV: imported-pollution index (benchmark)", col = BLUE, lty = "solid")
  )
  letters_ <- c(PI0 = "c", PI1 = "d", PI2 = "e")
  lookup <- function(k, m) coefs[coefs$outcome == k & coefs$model == m & coefs$spec_type == "lnpm25_10", ]
  ylm <- range(0, unlist(lapply(names(OUTLABS), function(k) {
    b5 <- lookup(k, 5); cv <- dr_curve(pm_grid, b5$beta, b5$se); c(cv$lo, cv$hi)
  })), unlist(lapply(names(OUTLABS), function(k)
    sapply(spec, function(sll) dr_curve(pm_q[2], lookup(k, sll$model)$beta, 0)$est))))
  set.seed(20260715)
  dgrid <- log(pm_grid / REF_PM) / log(1.1)
  for (k in names(OUTLABS)) {
    style_panel(c(pm_lo, pm_q[2]), ylm, xlab = xlab_pm,
                ylab = if (k == "PI0") "Difference relative to 5 ug/m3 (percentage points)" else "",
                cex_lab = 0.72)
    abline(h = 0, col = NULL_LINE, lwd = 0.9)
    abline(v = REF_PM, col = "#bfbfbf", lwd = 0.9, lty = "42")
    b5 <- lookup(k, 5)
    bd <- stats::rnorm(400, b5$beta, b5$se)
    for (b in bd) lines(pm_grid, b * dgrid, col = alpha_col(BLUE, 0.035), lwd = 0.3)
    for (sll in spec) {
      bb <- lookup(k, sll$model)
      cv <- dr_curve(pm_grid, bb$beta, bb$se)
      lines(pm_grid, cv$est, col = sll$col, lwd = if (sll$model == 5) 2.4 else 1.9, lty = sll$lty)
    }
    points(REF_PM, 0, pch = 21, bg = "white", col = BLUE, lwd = 1.6, cex = 1.05)
    mtext(OUTLABS[[k]], side = 3, line = 0.55, cex = 0.78, col = INK)
    panel_letter(letters_[[k]], adj_x = -0.13)
    if (k == "PI0") {
      legend("topleft", inset = c(0.02, 0.01), legend = sapply(spec, `[[`, "lab"),
             col = sapply(spec, `[[`, "col"), lwd = 2, lty = sapply(spec, `[[`, "lty"),
             bty = "n", cex = 0.6, seg.len = 1.3, text.col = INK)
    }
  }

  # --- f: subgroup forest with Monte-Carlo draw clouds
  par(mar = c(2.8, 11.5, 1.6, 9.6))
  fr <- data.frame(
    label = c("All countries (benchmark)", "Lower- and middle-income", "High-income",
              "Excluding top decile of mean PM2.5", "Below-median population age",
              "Above-median population age", "Below-median mean temperature",
              "Above-median mean temperature"),
    beta = c(2.461, 1.869, 2.144, 2.303, 3.254, 2.613, 2.233, 3.583),
    se   = c(0.580, 0.887, 0.689, 0.555, 2.705, 0.666, 0.746, 2.175),
    F    = c(NA, 17.1, 37.9, 50.0, 3.3, 48.9, 46.8, 6.1)
  )
  fr$lo <- fr$beta - 1.96 * fr$se; fr$hi <- fr$beta + 1.96 * fr$se
  fr$ypos <- rev(seq_len(nrow(fr))) + c(0.6, rep(0, nrow(fr) - 1))
  xlim <- c(min(fr$lo) - 0.5, max(fr$hi) + 0.5)
  plot.new(); plot.window(xlim = xlim, ylim = range(fr$ypos) + c(-0.5, 0.5), xaxs = "i")
  abline(v = 0, col = NULL_LINE, lwd = 0.9)
  abline(v = fr$beta[1], col = alpha_col(BLUE, 0.55), lwd = 1.0, lty = "42")
  axis(1, col = SPINE, col.ticks = SPINE, col.axis = INK2, cex.axis = 0.82,
       tck = -0.02, mgp = c(2, 0.45, 0), lwd = 0.8)
  mtext(expression(paste("Percentage-point change in physical inactivity per +10% PM"[2.5])),
        side = 1, line = 1.9, cex = 0.74, col = INK2)
  set.seed(20260716)
  for (i in seq_len(nrow(fr))) {
    weak <- is.finite(fr$F[i]) && fr$F[i] < 10
    ptcol <- if (i == 1) BLUE else INK
    xd <- stats::rnorm(400, fr$beta[i], fr$se[i])
    yj <- fr$ypos[i] + stats::runif(400, -0.17, 0.17)
    points(xd, yj, pch = 16, cex = 0.35, col = alpha_col(ptcol, 0.22))
    points(fr$beta[i], fr$ypos[i], pch = if (i == 1) 22 else if (weak) 21 else 16,
           bg = if (i == 1) BLUE else if (weak) "white" else INK,
           col = ptcol, cex = if (i == 1) 1.5 else 1.15, lwd = 1.5)
    text(xlim[1] - 0.02 * diff(xlim), fr$ypos[i], fr$label[i], adj = c(1, 0.5),
         cex = 0.78, col = if (i == 1) INK else INK2, font = if (i == 1) 2 else 1, xpd = NA)
    text(xlim[2] + 0.02 * diff(xlim), fr$ypos[i],
         if (is.finite(fr$F[i])) sprintf("%.2f (%.2f to %.2f)   F = %.1f", fr$beta[i], fr$lo[i], fr$hi[i], fr$F[i])
         else sprintf("%.2f (%.2f to %.2f)", fr$beta[i], fr$lo[i], fr$hi[i]),
         adj = c(0, 0.5), cex = 0.66, col = INK2, xpd = NA)
  }
  panel_letter("f", adj_x = -0.02, line = 0.3)
})

# =============================================================================
# figA2 - sex-stratified projection maps (Men / Women x scenarios)
# =============================================================================
save_figure("figA2_projection_maps_by_sex", 11.6, 5.0, function() {
  layout(rbind(c(1, 2, 3), c(4, 5, 6), c(7, 7, 7)), heights = c(1, 1, 0.18))
  par(oma = c(0.4, 2.6, 1.8, 0.4), mar = c(0.1, 0.25, 0.6, 0.25))
  sex_cols <- c("pi_reduction_pp_PI1", "pi_reduction_pp_PI2")
  pooled_abs <- abs(unlist(scen[sex_cols], use.names = FALSE))
  pooled_abs <- pooled_abs[is.finite(pooled_abs)]
  z <- ceiling(as.numeric(stats::quantile(pooled_abs, 0.98, names = FALSE)))
  for (ki in seq_along(c("PI1", "PI2"))) {
    k <- c("PI1", "PI2")[[ki]]
    vcol <- paste0("pi_reduction_pp_", k)
    for (s in SCEN_ORDER) {
      d <- scen[scen$scenario == s & is.finite(scen[[vcol]]) & is.finite(scen$objectid), ]
      draw_world(map_fill(d$objectid, d[[vcol]], c(-z, z), pal_div_benefit))
      if (ki == 1) mtext(SCEN_LABS[[s]], side = 3, line = 0.15, cex = 0.8, col = INK, font = 2)
      if (s == "RCP26") mtext(OUTLABS[[k]], side = 2, line = 0.4, cex = 0.78, col = INK, font = 2)
    }
  }
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  colorbar_h(0.38, 0.62, 0.36, 0.70, c(-z, z), pal_div_benefit, diverging = TRUE,
             title = "Reduction in physical inactivity at mid-century (pp)", cex = 0.6)
})
# ---------------------------------------------------------------------------
# Shared pieces for the S5 candidates: summary panel (former table S3) and a
# region-grouped country ordering (former table S4)
# ---------------------------------------------------------------------------
# Panel a: meta-analysis-style forest of population-weighted mean reductions by
# World Bank region (one marker + 95% interval per scenario), with a pooled
# Global summary shown as diamonds at the bottom.
draw_summary_panel <- function() {
  par(mar = c(3.0, 8.4, 2.2, 3.4))
  wsub <- function(dd, col) wmean(dd[[col]], dd$pop_est)
  regs <- sort(unique(scen$region_wb[!is.na(scen$region_wb) & nzchar(scen$region_wb)]))
  reg_stat <- function(rg, s) {
    dd <- scen[scen$scenario == s & scen$region_wb == rg &
                 is.finite(scen$pi_reduction_pp_PI0) & is.finite(scen$pop_est), ]
    c(m = wsub(dd, "pi_reduction_pp_PI0"),
      lo = wsub(dd, "pi_reduction_pp_ci_low_PI0"),
      hi = wsub(dd, "pi_reduction_pp_ci_high_PI0"))
  }
  glob_stat <- function(s) {
    dd <- scen[scen$scenario == s & is.finite(scen$pi_reduction_pp_PI0) &
                 is.finite(scen$pop_est), ]
    c(m = wsub(dd, "pi_reduction_pp_PI0"),
      lo = wsub(dd, "pi_reduction_pp_ci_low_PI0"),
      hi = wsub(dd, "pi_reduction_pp_ci_high_PI0"))
  }
  ord <- sapply(regs, function(rg) reg_stat(rg, "RCP26")["m"])
  regs <- regs[order(ord)]                        # smallest at bottom, largest at top
  nr <- length(regs)
  ypos <- setNames(seq_len(nr) + 1.4, regs)       # gap of ~1.4 for the Global block
  y_glob <- 0.6
  off <- c(RCP26 = 0.24, RCP45 = 0, RCP85 = -0.24)

  allv <- unlist(lapply(regs, function(rg) lapply(SCEN_ORDER, function(s) reg_stat(rg, s))))
  allv <- c(allv, unlist(lapply(SCEN_ORDER, glob_stat)))
  xlim_a <- range(0, allv, na.rm = TRUE) + c(-0.05, 0.07) * diff(range(0, allv, na.rm = TRUE))
  plot.new(); plot.window(xlim = xlim_a, ylim = c(-0.1, nr + 2.2), xaxs = "i")
  abline(v = 0, col = NULL_LINE, lwd = 0.9)
  abline(h = seq_len(nr) + 1.4, col = GRID_HAIR, lwd = 0.6)
  abline(h = 1.35, col = SPINE, lwd = 0.6)         # separator above Global
  axis(1, col = SPINE, col.ticks = SPINE, col.axis = INK2, cex.axis = 0.78,
       tck = -0.02, mgp = c(2, 0.45, 0), lwd = 0.8)
  mtext("Reduction in physical inactivity at mid-century (pp)", side = 1, line = 1.9,
        cex = 0.64, col = INK2)
  for (rg in regs) {
    for (s in SCEN_ORDER) {
      st <- reg_stat(rg, s); y <- ypos[[rg]] + off[[s]]
      segments(st["lo"], y, st["hi"], y, col = FAN_STROKE[[s]], lwd = 1.5)
      points(st["m"], y, pch = 22, bg = FAN_STROKE[[s]], col = "white", lwd = 0.7, cex = 0.95)
    }
    text(par("usr")[1] - 0.02 * diff(par("usr")[1:2]), ypos[[rg]], reg_short(rg),
         adj = c(1, 0.5), cex = 0.66, col = INK2, xpd = NA)
  }
  # Burden-sample pooled summary as diamonds
  for (s in SCEN_ORDER) {
    g <- glob_stat(s); y <- y_glob + off[[s]]; hh <- 0.11
    polygon(c(g["lo"], g["m"], g["hi"], g["m"]), c(y, y + hh, y, y - hh),
            col = FAN_STROKE[[s]], border = "white", lwd = 0.6)
  }
  text(par("usr")[1] - 0.02 * diff(par("usr")[1:2]), y_glob, "145-country sample",
       adj = c(1, 0.5), cex = 0.72, col = INK, font = 2, xpd = NA)
  legend("topright", inset = c(0.0, -0.02), legend = SCEN_LABS, pt.bg = unname(FAN_STROKE),
         pch = 22, col = "white", pt.lwd = 0.7, pt.cex = 1.0, bty = "n", cex = 0.62,
         text.col = INK, xpd = NA)
  panel_letter("a", adj_x = -0.30, line = 0.6)
  mtext("Population-weighted mean by region (95% interval: IV-coefficient uncertainty)",
        side = 3, line = 0.6, cex = 0.58, col = INK)
}

# Country rows grouped by region (header + member countries), ranked by the
# region's and each country's SSP1-2.6 reduction, with a block assignment that
# keeps every region whole within one heatmap column (so no region is split
# across panels b-d).
make_country_rows <- function(n_blk = 3) {
  d0 <- scen[scen$scenario == "RCP26" & is.finite(scen$pi_reduction_pp_PI0) &
               !is.na(scen$region_wb) & nzchar(scen$region_wb), ]
  d0$cname <- ifelse(!is.na(d0$unit_name) & nzchar(d0$unit_name), d0$unit_name, d0$iso3)
  reg_rank <- aggregate(list(m = d0$pi_reduction_pp_PI0 * d0$pop_est, w = d0$pop_est),
                        by = list(region = d0$region_wb), FUN = sum)
  reg_rank$wm <- reg_rank$m / reg_rank$w
  regions <- reg_rank$region[order(-reg_rank$wm)]
  reg_rows <- lapply(regions, function(rg) {
    dr <- d0[d0$region_wb == rg, ]
    dr <- dr[order(-dr$pi_reduction_pp_PI0), ]
    rbind(data.frame(type = "header", label = reg_short(rg), iso3 = NA),
          data.frame(type = "country", label = dr$cname, iso3 = dr$iso3))
  })
  sizes <- vapply(reg_rows, nrow, integer(1))
  total <- sum(sizes); target <- total / n_blk
  blk <- integer(length(regions)); cur <- 1L; cum <- 0
  for (i in seq_along(regions)) {
    blk[i] <- cur
    cum <- cum + sizes[i]
    if (cur < n_blk && cum >= target * cur) cur <- cur + 1L
  }
  list(blocks = lapply(seq_len(n_blk), function(b) do.call(rbind, reg_rows[blk == b])))
}

# =============================================================================
# figA4_projection_* - annex S5, split across four pages for legibility
# =============================================================================
save_figure("figA4_projection_summary", 7.6, 5.8, function() {
  par(oma = c(0.4, 0.3, 0.4, 0.3))
  draw_summary_panel()
})

country_blocks <- make_country_rows(3)$blocks
country_maxh <- max(vapply(country_blocks, nrow, integer(1)))
country_zmax <- 14
country_letters <- c("b", "c", "d")
country_val <- function(iso, s) {
  v <- scen$pi_reduction_pp_PI0[scen$scenario == s & scen$iso3 == iso]
  if (length(v) == 0) NA_real_ else v[1]
}

draw_country_block <- function(rr, letter) {
  layout(matrix(c(1, 2), 2, 1), heights = c(1, 0.075))
  par(oma = c(0.2, 0.2, 0.4, 0.2), mar = c(0.7, 11.0, 2.5, 0.5))
  rr$ypos <- country_maxh - (seq_len(nrow(rr)) - 1)
  plot.new(); plot.window(xlim = c(0, 3), ylim = c(0.5, country_maxh + 0.5), yaxs = "i")
  for (si in seq_along(SCEN_ORDER)) {
    s <- SCEN_ORDER[si]
    text(si - 0.5, country_maxh + 0.9, SCEN_LABS[[s]], cex = 0.78,
         col = FAN_STROKE[[s]], font = 2, xpd = NA)
    for (i in seq_len(nrow(rr))) {
      if (rr$type[i] == "header") next
      v <- country_val(rr$iso3[i], s)
      if (!is.finite(v)) next
      vc <- pmax(-country_zmax, pmin(country_zmax, v))
      fill <- pal_div_benefit(256)[pmax(1, pmin(256,
        floor((vc + country_zmax) / (2 * country_zmax) * 255) + 1))]
      rect(si - 1, rr$ypos[i] - 0.5, si, rr$ypos[i] + 0.5,
           col = fill, border = "white", lwd = 0.4)
      text(si - 0.5, rr$ypos[i], sprintf("%.1f", v), cex = 0.55,
           col = if (abs(vc) > 0.6 * country_zmax) "white" else INK)
    }
  }
  hdr <- rr$type == "header"
  text(-0.06, rr$ypos[!hdr], rr$label[!hdr], adj = c(1, 0.5), cex = 0.62,
       col = INK2, xpd = NA)
  text(-0.06, rr$ypos[hdr], rr$label[hdr], adj = c(1, 0.5), cex = 0.72,
       col = INK, font = 2, xpd = NA)
  panel_letter(letter, adj_x = -0.13, line = 0.9)

  par(mar = c(0.2, 0.2, 0.1, 0.2))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  colorbar_h(0.27, 0.73, 0.30, 0.66, c(-country_zmax, country_zmax),
             pal_div_benefit, diverging = TRUE,
             title = "Reduction in physical inactivity at mid-century (pp)", cex = 0.66)
}

for (bk in seq_along(country_blocks)) {
  local({
    block_id <- bk
    save_figure(sprintf("figA4_projection_countries_%d", block_id), 7.6, 9.7, function() {
      draw_country_block(country_blocks[[block_id]], country_letters[[block_id]])
    })
  })
}

# =============================================================================
# figA6 - local-projection dynamics (optional: relevant only if the manuscript
# discusses persistence)
# =============================================================================
save_figure("figA6_lp_dynamics", 7.6, 4.9, function() {
  par(oma = c(2.8, 0.2, 0.2, 0.2), mar = c(3.1, 4.1, 1.4, 1.0))
  d <- lp[is.finite(lp$beta) & is.finite(lp$se), ]
  d <- d[order(d$horizon), ]
  d$lo <- d$beta - 1.96 * d$se; d$hi <- d$beta + 1.96 * d$se
  style_panel(range(d$horizon), range(d$lo, d$hi, 0), xat = d$horizon,
              xlab = "Years after the PM2.5 shock (local-projection horizon)",
              ylab = "Percentage-point change in physical inactivity (95% CI)")
  abline(h = 0, col = NULL_LINE, lwd = 0.9)
  polygon(c(d$horizon, rev(d$horizon)), c(d$lo, rev(d$hi)),
          col = alpha_col(BLUE, 0.15), border = NA)
  lines(d$horizon, d$beta, col = BLUE, lwd = 2.2)
  points(d$horizon, d$beta, pch = 21, bg = "white", col = BLUE, lwd = 1.5, cex = 0.95)
  fig_note(paste("Jorda local-projection estimates of the dynamic effect of a PM2.5 shock on physical inactivity at",
                 "each horizon (country-year panel, country and year fixed effects; shaded band: 95% CI from",
                 "country-clustered SEs). Source: lp_sum estimation output."))
})

write.csv(manifest, file.path(fig_dir, "manifest.csv"), row.names = FALSE)
cat("done:", nrow(manifest), "figures ->", fig_dir, "\n")
