# IJE Figure 1 (combined, 9 panels: exposure trajectories, exposure distribution, monthly
# climatology, mean inactivity trajectory and country inactivity trajectories).
#
# Source: published manuscript figure `figM2_exposure_pi_projection`
# (R/figures_02_04.R at the repository root, lines 201-430).
# Revised version: panel F interval from common draws; inactivity axes labelled WHO-modelled.
# Data preparation and every plotted quantity are copied verbatim; the panel arrangement follows the
# published nine-panel figure (A-C PM2.5 trajectories by scenario; D exposure-distribution shift;
# E monthly exposure climatology; F mean inactivity trajectory; G-I country inactivity trajectories).
# Presentation-only changes: journal canvas (183 mm wide), device pointsize and a few cex values raised,
# legend wording spelled out. Outputs: TIFF (LZW) and PNG at 600 dpi for IJE; vector PDF.
#
# Usage, from the project root (the folder analysis/ of the repository):
#   Rscript manuscript_IJE/revised/figures/source/figure1_IJE.R [DATA_ROOT] [OUT_DIR] [COMMONDRAW_CSV]
#
# The three arguments are optional; the defaults are resolved from the location of this script.
#   DATA_ROOT       folder with the processed inputs (Data_base.csv, PM25_mensual_pop_long.csv and
#                   outputs/derived/pm25_country_scenario_figure_data.csv). Default: the environment
#                   variable PM25_DATA_ROOT if set, otherwise data/ at the repository root.
#   OUT_DIR         folder for Figure1.pdf, Figure1.png and Figure1.tif. Default: ../final.
#   COMMONDRAW_CSV  common-draw intervals written by code/20_IJE_revision/04_burden_revision.do.
#                   Default: outputs/ije_revision/burden_commondraw_by_region.csv under the project
#                   root (the environment variable PM25_ANALYSIS_ROOT if set, otherwise analysis/).

options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
script_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1], winslash = "/")) else getwd()
})
# Project root (analysis/), four levels above this script; the repository root is its parent folder.
default_analysis_root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."),
                                       winslash = "/", mustWork = FALSE)
root <- if (length(args) >= 1) args[1] else Sys.getenv("PM25_DATA_ROOT", unset = "")
if (!nzchar(root)) root <- file.path(dirname(default_analysis_root), "data")
fig_dir <- if (length(args) >= 2) args[2] else file.path(dirname(script_dir), "final")
analysis_root <- Sys.getenv("PM25_ANALYSIS_ROOT", unset = "")
if (!nzchar(analysis_root)) analysis_root <- default_analysis_root
commondraw_csv <- if (length(args) >= 3) args[3] else
  file.path(analysis_root, "outputs", "ije_revision", "burden_commondraw_by_region.csv")
if (!dir.exists(root)) {
  stop("Data folder not found: ", root,
       "\nPass it as the first argument or set PM25_DATA_ROOT.", call. = FALSE)
}
if (!file.exists(commondraw_csv)) {
  stop("Common-draw intervals not found: ", commondraw_csv,
       "\nRun code/20_IJE_revision/04_burden_revision.do, pass the file as the third argument",
       " or set PM25_ANALYSIS_ROOT.", call. = FALSE)
}
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Style + helpers (verbatim from figures_02_04.R unless marked IJE)
# ---------------------------------------------------------------------------
INK <- "#1a1a1a"; INK2 <- "#4d4d4d"; MUTED <- "#7a7a7a"
GRID_HAIR <- "#ececec"; SPINE <- "#8c8c8c"
SCEN_ORDER <- c("RCP26", "RCP45", "RCP85")
SCEN_LABS  <- c(RCP26 = "SSP1-2.6", RCP45 = "SSP2-4.5", RCP85 = "SSP5-8.5")
FAN_STROKE <- c(RCP26 = "#0072B2", RCP45 = "#E69F00", RCP85 = "#B2182B")
FAN_ALPHA  <- c(RCP26 = 0.32, RCP45 = 0.50, RCP85 = 0.30)
OBS_LINE   <- "#ABABAB"
xlab_pm <- expression(paste("Population-weighted PM"[2.5], " (", mu, "g/m"^3, ")"))

read_csv0 <- function(path) utils::read.csv(path, check.names = FALSE, na.strings = c("", "NA", "."), comment.char = "")
# Revised version: common-draw intervals for the mean change in prevalence
cd_global <- read_csv0(commondraw_csv)
cd_global <- cd_global[cd_global$region_wb == "Global", ]
alpha_col <- function(col, a) grDevices::adjustcolor(col, alpha.f = a)
num <- function(x) suppressWarnings(as.numeric(x))

style_panel <- function(xlim, ylim, xat = NULL, yat = NULL, xlab = "", ylab = "",
                        grid_y = TRUE, xlabels = TRUE, cex_lab = 0.86) {          # IJE: 0.78 -> 0.86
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

# ---------------------------------------------------------------------------
# Data (verbatim)
# ---------------------------------------------------------------------------
cat("loading data...\n")
panel <- read_csv0(file.path(root, "Data_base.csv"))
scen  <- read_csv0(file.path(root, "outputs", "derived", "pm25_country_scenario_figure_data.csv"))
mon   <- read_csv0(file.path(root, "PM25_mensual_pop_long.csv"))

for (v in c("PI0", "PI1", "PI2", "pm25", "pm25_mean", "lnz_wind", "lnpm25_10")) panel[[v]] <- num(panel[[v]])
panel$objectid <- as.integer(panel$objectid); panel$año <- as.integer(panel$año)
for (v in c("pop_est", "pm25_obs_2020_ugm3", "pm25_proj2050_ugm3", "pm25_change_factor",
            "PI2020_pct", "PI2050_pct", "PI2050_pct_ci_low", "PI2050_pct_ci_high")) scen[[v]] <- num(scen[[v]])
scen$objectid <- as.integer(scen$objectid)
mon$pm25_pop_weighted <- num(mon$pm25_pop_weighted); mon$POP_EST <- num(mon$POP_EST)
mon$OBJECTID <- as.integer(mon$OBJECTID)

pop_by_obj <- aggregate(list(pop = scen$pop_est), by = list(objectid = scen$objectid), FUN = max)
mrec <- mon[mon$year >= 2016 & mon$year <= 2020 &
              is.finite(mon$pm25_pop_weighted) & is.finite(mon$POP_EST), ]

obs <- panel[is.finite(panel$pm25), c("objectid", "año", "pm25")]
obs <- merge(obs, pop_by_obj, by = "objectid", all.x = TRUE)
yrs <- sort(unique(obs$año))
med_obs <- sapply(yrs, function(y) { dd <- obs[obs$año == y, ]; wq(dd$pm25, dd$pop, 0.5) })
fan_pm_max <- max(obs$pm25, scen$pm25_obs_2020_ugm3, scen$pm25_proj2050_ugm3, na.rm = TRUE)
ylf <- c(0, ceiling((fan_pm_max * 1.03) / 5) * 5)

d_all <- scen[is.finite(scen$PI2020_pct) & is.finite(scen$PI2050_pct) & is.finite(scen$pop_est), ]
proj_ids <- unique(d_all$objectid)
obs_pi <- panel[is.finite(panel$PI0) & panel$objectid %in% proj_ids, c("objectid", "año", "PI0")]
obs_pi <- merge(obs_pi, pop_by_obj, by = "objectid", all.x = TRUE)
mean_pi <- sapply(yrs, function(y) { dd <- obs_pi[obs_pi$año == y, ]; wmean(dd$PI0, dd$pop) })
ylp <- range(obs_pi$PI0, d_all$PI2050_pct, na.rm = TRUE) + c(-1, 1)
col_dn <- "#2166AC"; col_up <- "#B2182B"

printed <- list()

# ---------------------------------------------------------------------------
# Panels (bodies verbatim from figures_02_04.R; letters passed as arguments)
# ---------------------------------------------------------------------------
panel_pm_fan <- function(s, letter) {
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
  printed[[paste0("median_pm25_2050_", s)]] <<- qq[2]
  printed[["median_pm25_2020"]] <<- med_obs[yrs == 2020]
  lines(c(2020, 2050), c(med_obs[yrs == 2020], qq[2]), col = INK, lwd = 1.9, lty = "42")
  segments(2050, qq[1], 2050, qq[3], col = INK, lwd = 2.4)
  points(2050, qq[2], pch = 16, col = INK, cex = 0.8)
  text(2050.9, qq[2], sprintf("%.0f", qq[2]), cex = 0.8, col = INK, adj = c(0, 0.5), xpd = NA)
  mtext(SCEN_LABS[[s]], side = 3, line = 0.55, cex = 0.86, col = INK, font = 2)
  panel_letter(letter, adj_x = -0.13)
}

panel_distribution <- function(letter, adj_x = -0.075) {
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
  text(5, par("usr")[4] * 0.985, "WHO guideline", cex = 0.74, col = MUTED, adj = c(-0.05, 1))
  text(35, par("usr")[4] * 0.985, "WHO interim target 1", cex = 0.74, col = MUTED, adj = c(-0.05, 1))
  legend("topright", inset = c(0.01, 0.10),
         legend = c("Observed 2016\u20132020", paste("Shifted,", SCEN_LABS)),
         col = c("#D9D9D9", FAN_STROKE), lwd = c(7, 1.6, 1.6, 1.6),
         lty = c("solid", "solid", "62", "62"), bty = "n", cex = 0.8, text.col = INK, seg.len = 1.6)
  panel_letter(letter, adj_x = adj_x)
}

panel_climatology <- function(letter) {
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
       cex = 0.82, col = INK2, xpd = NA)
  mtext("Calendar month", side = 1, line = 1.9, cex = 0.86, col = INK2)
  polygon(c(1:12, 12:1), c(cl_obs[2, ], rev(cl_obs[3, ])), col = alpha_col("#9a9a9a", 0.18), border = NA)
  abline(h = c(5, 35), col = MUTED, lwd = 0.9, lty = "13")
  lines(1:12, cl_obs[1, ], col = INK, lwd = 2.2)
  for (s in SCEN_ORDER) lines(1:12, cl_sh[, s], col = FAN_STROKE[[s]], lwd = 1.9)
  legend("topright", inset = c(0.01, 0.01),
         legend = c("Observed mean (10th\u201390th percentile band)", paste("Shifted,", SCEN_LABS)),
         col = c(INK, FAN_STROKE), lwd = 2, bty = "n", cex = 0.8, text.col = INK, seg.len = 1.3)
  panel_letter(letter, adj_x = -0.13)
}

panel_pi_mean <- function(letter) {
  glo <- lapply(SCEN_ORDER, function(s) {
    # Revised version: 95% interval from 10,000 common draws of the IV coefficient
    # (one draw applied to every country), population-weighted mean change in
    # prevalence, from code/20_IJE_revision/04_burden_revision.do
    d <- d_all[d_all$scenario == s, ]
    cd <- cd_global[cd_global$scenario == s, ]
    m20 <- wmean(d$PI2020_pct, d$pop_est)
    c(m = wmean(d$PI2050_pct, d$pop_est),
      lo = m20 + cd$dpi_lo,
      hi = m20 + cd$dpi_hi)
  })
  names(glo) <- SCEN_ORDER
  m2020 <- mean_pi[yrs == 2020]
  printed[["mean_PI_2000"]] <<- mean_pi[yrs == 2000]
  printed[["mean_PI_2020"]] <<- m2020
  for (s in SCEN_ORDER) printed[[paste0("mean_PI_2050_", s)]] <<- glo[[s]]
  yli <- range(mean_pi, unlist(glo))
  yli <- yli + c(-0.06, 0.06) * diff(yli)
  style_panel(c(2000, 2052.5), yli, xat = c(2000, 2010, 2020, 2030, 2040, 2050),
              xlab = "Year", ylab = "WHO-modelled physical inactivity (%)")
  abline(v = 2020, col = "#bfbfbf", lwd = 0.9, lty = "13")
  for (s in SCEN_ORDER) {
    g <- glo[[s]]
    polygon(c(2020, 2050, 2050), c(m2020, g["lo"], g["hi"]),
            col = alpha_col(FAN_STROKE[[s]], 0.13), border = NA)
  }
  lines(yrs, mean_pi, col = INK, lwd = 2.2)
  ords <- order(sapply(glo, `[[`, "m"))
  lab_y <- sapply(glo, `[[`, "m")
  min_gap <- 0.07 * diff(yli)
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
         cex = 0.8, col = FAN_STROKE[[s]], font = 2, adj = c(0, 0.5), xpd = NA)
  }
  text(2001, par("usr")[4], "Shading: 95% interval from IV-coefficient uncertainty",
       cex = 0.74, col = MUTED, adj = c(0, 1), xpd = FALSE)
  panel_letter(letter, adj_x = -0.10)
}

panel_pi_fan <- function(s, letter) {
  d <- d_all[d_all$scenario == s, ]
  style_panel(c(2000, 2052.5), ylp, xat = c(2000, 2010, 2020, 2030, 2040, 2050),
              xlab = "Year", ylab = "WHO-modelled physical inactivity (%)")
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
  text(2050.9, m1, sprintf("%.0f", m1), cex = 0.8, col = INK, adj = c(0, 0.5), xpd = NA)
  mtext(SCEN_LABS[[s]], side = 3, line = 0.55, cex = 0.86, col = INK, font = 2)
  panel_letter(letter, adj_x = -0.13)
}

# ---------------------------------------------------------------------------
# Figure 1 (combined, 9 panels, as in the published figure): a-c exposure fans;
# d exposure distribution; e monthly climatology; f mean inactivity trajectory;
# g-i country inactivity trajectories
# ---------------------------------------------------------------------------
plot_fig1 <- function() {
  layout(rbind(c(1, 2, 3), c(4, 5, 6), c(7, 8, 9)), heights = c(1, 1.05, 1))
  par(oma = c(0.9, 0.6, 0.6, 0.3))
  par(mar = c(2.9, 3.9, 1.8, 1.5))
  letters_ <- c(RCP26 = "a", RCP45 = "b", RCP85 = "c")
  for (s in SCEN_ORDER) panel_pm_fan(s, letters_[[s]])
  par(mar = c(3.1, 3.9, 1.8, 0.9)); panel_distribution("d", adj_x = -0.13)
  par(mar = c(3.1, 3.9, 1.8, 0.9)); panel_climatology("e")
  par(mar = c(2.9, 3.9, 1.8, 5.2)); panel_pi_mean("f")
  par(mar = c(2.9, 3.9, 1.8, 1.5))
  letters3_ <- c(RCP26 = "g", RCP45 = "h", RCP85 = "i")
  for (s in SCEN_ORDER) panel_pi_fan(s, letters3_[[s]])
}

export <- function(stem, W, H, fun, formats = c("pdf", "png", "tif")) {
  PS <- 7.5; RES <- 600
  if ("pdf" %in% formats) {
    grDevices::cairo_pdf(paste0(stem, ".pdf"), width = W, height = H, family = "Arial", pointsize = PS)
    fun(); grDevices::dev.off()
  }
  if ("png" %in% formats) {
    grDevices::png(paste0(stem, ".png"), width = W, height = H, units = "in", res = RES,
                   type = "cairo-png", family = "Arial", bg = "white", pointsize = PS)
    fun(); grDevices::dev.off()
  }
  if ("tif" %in% formats) {
    grDevices::tiff(paste0(stem, ".tif"), width = W, height = H, units = "in", res = RES,
                    type = "cairo", family = "Arial", bg = "white", pointsize = PS, compression = "lzw")
    fun(); grDevices::dev.off()
  }
  cat("wrote", stem, "\n")
}

export(file.path(fig_dir, "Figure1"), 7.2, 7.0, plot_fig1)

pv <- unlist(printed)
write.csv(data.frame(quantity = names(pv), value = unname(pv)),
          file.path(script_dir, "figure1_printed_values.csv"), row.names = FALSE)
print(pv)
