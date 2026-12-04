# Build IJE Tables 1 and 2 (LaTeX + editable CSV grids + provenance) from verified sources.
#
# The table entries are parsed from the analysis outputs, except the full-sample N (3234), which is
# written in this script; so are most figures in the titles and notes (for example Hansen P, the F of
# the wind-bin set, the 21 year clusters, the 145 countries and the population share of Table 2).
#
# Sources (relative to the project root, the folder analysis/ of the repository):
#   coef_allmodels_pm25.csv ............ OLS and IV second-stage estimates by outcome
#                                        (PI0 both sexes, PI1 men, PI2 women), beta, se, ll, ul
#   01_run_benchmark_iv.log ............ benchmark first stage (lnz_wind) and Kleibergen-Paap
#                                        rk Wald F for the three IV families (PI0 block)
#   regression_IV_byincome.log ......... income-group IV estimates, KP F, N, clusters
#   Table_IV_sources_PI0.tex ........... sector-specific IV beta, SE (3 d.p.) and KP F
#   outputs/derived/iv_robustness_results.csv
#                                        sensitivity analyses of the main model
#   manuscript_IJE/submitted/tables/source/table2_burden_full_precision.csv
#                                        (built by build_table2_burden.R)
#
# Usage, after build_table2_burden.R (path relative to the project root; the script can be run
# from any folder):
#   Rscript manuscript_IJE/submitted/tables/source/build_tables.R
#
# The project root is resolved from the location of this script. Set the environment variable
# PM25_ANALYSIS_ROOT to read the analysis outputs from another folder;
# table2_burden_full_precision.csv is always read from the folder of this script. Outputs:
#   ../final/Table1_IV_estimates.tex, ../final/Table2_burden_by_region.tex
#   ../editable/Table1_IV_estimates.csv, ../editable/Table2_burden_by_region.csv
#       the same tables as grids of text cells, one line per table row (title, empty row, header
#       rows, panel and data rows, empty row, note), UTF-8, every cell in double quotes
#   provenance_tables.csv (next to this script): source and full-precision value of every entry
# table_helpers.R has to be in the same folder.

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

here <- script_dir
sub_dir <- dirname(dirname(here))
# Project root (analysis/): PM25_ANALYSIS_ROOT if set, otherwise four levels above this script.
root <- Sys.getenv("PM25_ANALYSIS_ROOT", unset = "")
if (!nzchar(root)) root <- dirname(dirname(sub_dir))
final_dir <- file.path(sub_dir, "tables", "final")
edit_dir <- file.path(sub_dir, "tables", "editable")
MINUS <- "\u2212"

inputs <- c(file.path(root, c("coef_allmodels_pm25.csv", "01_run_benchmark_iv.log", "regression_IV_byincome.log",
                              "Table_IV_sources_PI0.tex")),
            file.path(root, "outputs", "derived", "iv_robustness_results.csv"))
if (any(!file.exists(inputs))) {
  stop("Input file(s) not found:\n- ", paste(inputs[!file.exists(inputs)], collapse = "\n- "),
       "\nRun the estimation steps first or set PM25_ANALYSIS_ROOT (see analysis/README.md).", call. = FALSE)
}
if (!file.exists(file.path(here, "table2_burden_full_precision.csv"))) {
  stop("table2_burden_full_precision.csv not found in ", here, "\nRun build_table2_burden.R first.", call. = FALSE)
}

prov <- list()  # provenance rows
add_prov <- function(source_file, quantity, value, ci_low, ci_high) {
  prov[[length(prov) + 1]] <<- c(source_file, quantity, value_text(value), value_text(ci_low), value_text(ci_high))
}


rd <- function(x, k = 2) {
  # Round half away from zero on the decimal representation (avoids float artefacts): the shortest
  # decimal that converts back to x is rounded to k decimals, and the result is returned as a double
  if (!is.finite(x)) stop("rd(): not a finite number", call. = FALSE)
  if (x == 0) return(x)
  s <- shortest_decimal(abs(x))
  d <- round_digits(s$d, s$exp10 + k, half_even = FALSE)
  d <- c(integer(max(k + 1 - length(d), 0)), d)
  parse_decimal(paste0(if (x < 0) "-", paste(d[seq_len(length(d) - k)], collapse = ""), ".",
                       paste(d[length(d) - k + seq_len(k)], collapse = "")))
}

fmt <- function(x, k = 2, tex = TRUE) {
  v <- rd(x, k)
  if (v == 0) v <- 0
  s <- format_fixed(abs(v), k)
  if (v < 0) paste0(if (tex) "$-$" else MINUS, s) else s
}

ci <- function(b, lo, hi, k = 2, tex = TRUE) {
  paste0(fmt(b, k, tex), " (", fmt(lo, k, tex), " to ", fmt(hi, k, tex), ")")
}

intfmt <- function(x, tex = TRUE) {
  # IJE: no separator up to 9999, thin space from 10 000
  if (!is.finite(x)) stop("intfmt(): not a finite number", call. = FALSE)
  v <- round(x)                               # an exact half goes to the even whole number
  s <- format_fixed(abs(v), 0)
  if (abs(v) >= 10000) s <- group_thousands(s, if (tex) "\\," else "\u2009")
  if (v < 0) s <- paste0(if (tex) "$-$" else MINUS, s)
  s
}

ci_int <- function(b, lo, hi, tex = TRUE) {
  paste0(intfmt(b, tex), " (", intfmt(lo, tex), " to ", intfmt(hi, tex), ")")
}

re_groups <- function(pattern, text) {
  # Capture groups of every match of a Perl regular expression in one string, one row per match
  m <- gregexpr(pattern, text, perl = TRUE)[[1]]
  if (m[1] == -1) return(matrix(character(0), nrow = 0, ncol = 1))
  start <- attr(m, "capture.start")
  matrix(substring(text, start, start + attr(m, "capture.length") - 1), nrow = nrow(start))
}

re_first <- function(pattern, text, what) {
  # First capture group of the first match; stops when the pattern is not found
  g <- re_groups(pattern, text)
  if (!nrow(g)) stop("Could not find ", what, " in: ", text, call. = FALSE)
  g[1, 1]
}

piece <- function(text, sep, i, what) {
  # i-th piece of a text split at every occurrence of the fixed string `sep`
  parts <- strsplit(text, sep, fixed = TRUE)[[1]]
  if (length(parts) < i) stop("Could not find ", what, call. = FALSE)
  parts[i]
}

# Line breaks of a log: line feed, vertical tab, form feed and the other separator characters
LINE_BREAKS <- "[\n\v\f\u001c\u001d\u001e\u0085\u2028\u2029]"
# White space between the fields of a log or table: the ASCII white-space characters, the separators
# U+001C to U+001F, next line (U+0085), no-break space (U+00A0) and the other Unicode spaces. Written
# out because \s and \S of the regular expressions only cover the ASCII characters; WS replaces \s and
# TOKEN is a run of characters other than white space.
WS_CHARS <- "\t\n\v\f\r\u001c-\u001f \u0085\u00a0\u1680\u2000-\u200a\u2028\u2029\u202f\u205f\u3000"
WS <- paste0("[", WS_CHARS, "]")
TOKEN <- paste0("[^", WS_CHARS, "]+")

# ----------------------------------------------------------------------------- sources
coef <- read_csv_typed(file.path(root, "coef_allmodels_pm25.csv"))
coef <- coef[which(coef$term == "lnpm25_10"), ]

second_stage <- function(outcome, model) {
  r <- coef[which(coef$outcome == outcome & coef$model == model), ]
  if (!nrow(r)) stop("coef_allmodels_pm25.csv: no row for outcome ", outcome, ", model ", model, call. = FALSE)
  add_prov("coef_allmodels_pm25.csv", paste0("outcome=", outcome, ", model=", model), r$beta[1], r$ll[1], r$ul[1])
  c(r$beta[1], r$ll[1], r$ul[1])
}

log_lines <- strsplit(read_text(file.path(root, "01_run_benchmark_iv.log"), latin1 = TRUE), LINE_BREAKS, perl = TRUE)[[1]]
# PI0 block ends where the PI1 OLS starts; take the first occurrence of each quantity
fs_line <- log_lines[grepl(paste0("^", WS, "*lnz_wind \\|"), log_lines, perl = TRUE)][1]
if (is.na(fs_line)) stop("01_run_benchmark_iv.log: first-stage row of lnz_wind not found", call. = FALSE)
fs_text <- piece(fs_line, "|", 2, "the first-stage estimates")
fs <- vapply(regmatches(fs_text, gregexpr(TOKEN, fs_text, perl = TRUE))[[1]], parse_decimal, 0, USE.NAMES = FALSE)
if (length(fs) < 6) stop("01_run_benchmark_iv.log: the first-stage row of lnz_wind has fewer than six numbers", call. = FALSE)
fs_b <- fs[1]; fs_lo <- fs[5]; fs_hi <- fs[6]
add_prov("01_run_benchmark_iv.log", "first stage lnpm25_10 on lnz_wind (PI0)", fs_b, fs_lo, fs_hi)
kp <- vapply(log_lines[grepl("Kleibergen-Paap rk Wald F statistic", log_lines, fixed = TRUE)], function(l) {
  parse_decimal(re_first(paste0("statistic\\):", WS, "*([0-9.]+)"), l, "the Kleibergen-Paap F statistic"))
}, 0, USE.NAMES = FALSE)
if (length(kp) < 3) stop("01_run_benchmark_iv.log: fewer than three Kleibergen-Paap F statistics", call. = FALSE)
kp_windbin <- kp[1]; kp_dir <- kp[2]; kp_bench <- kp[3]
add_prov("01_run_benchmark_iv.log", "KP rk Wald F wind-bin / directional / benchmark (PI0)", kp_windbin, kp_dir, kp_bench)

inc <- read_text(file.path(root, "regression_IV_byincome.log"), latin1 = TRUE)
inc_pattern <- paste0("(?s)Number of clusters \\(objectid\\) =\\s+(\\d+)\\s+Number of obs =\\s+(\\d+).*?",
                      "lnpm25_10 \\|\\s+([-0-9.]+)\\s+([-0-9.]+)\\s+[-0-9.]+\\s+[0-9.]+\\s+([-0-9.]+)\\s+([-0-9.]+).*?",
                      "Kleibergen-Paap rk Wald F statistic\\):\\s+([0-9.]+)")
inc_match <- re_groups(gsub("\\s", WS, inc_pattern, fixed = TRUE), inc)
inc_rows <- lapply(seq_len(nrow(inc_match)), function(i) {
  g <- inc_match[i, ]
  list(clusters = as.integer(g[1]), n = as.integer(g[2]), b = parse_decimal(g[3]), se = parse_decimal(g[4]),
       lo = parse_decimal(g[5]), hi = parse_decimal(g[6]), kpF = parse_decimal(g[7]))
})
if (length(inc_rows) < 2) stop("regression_IV_byincome.log: the two income-group models were not found", call. = FALSE)
lmic <- inc_rows[[1]]; hic <- inc_rows[[2]]
if (!(lmic$n == 2415 && hic$n == 819)) {
  stop("regression_IV_byincome.log: unexpected numbers of observations (", lmic$n, ", ", hic$n, ")", call. = FALSE)
}
for (lab in c("LMIC", "HIC")) {
  r <- if (lab == "LMIC") lmic else hic
  add_prov("regression_IV_byincome.log",
           paste0(lab, ": N=", r$n, ", countries=", r$clusters, ", F=", format_shortest(r$kpF)), r$b, r$lo, r$hi)
}

sec_tex <- read_text(file.path(root, "Table_IV_sources_PI0.tex"))
sector_names <- c("Agriculture", "Aviation", "Energy", "Industry", "Residential", "Transport", "Waste")
sec_rows <- piece(sec_tex, "PM2.5 (10\\% increase)&", 2, "the row of sector estimates in Table_IV_sources_PI0.tex")
betas <- vapply(re_groups("([0-9.]+)\\*{0,3}", piece(sec_rows, "\\\\", 1, "the sector estimates"))[, 1],
                parse_decimal, 0, USE.NAMES = FALSE)
ses <- vapply(re_groups("\\(([0-9.]+)\\)", piece(sec_rows, "\\\\", 2, "the sector standard errors"))[, 1],
              parse_decimal, 0, USE.NAMES = FALSE)
fsec_text <- gsub("&", " ", piece(piece(sec_tex, "Kleibergen\u2013Paap F", 2, "the row of sector F statistics"),
                                  "\\\\", 1, "the sector F statistics"), fixed = TRUE)
fsec <- vapply(regmatches(fsec_text, gregexpr(TOKEN, fsec_text, perl = TRUE))[[1]], parse_decimal, 0, USE.NAMES = FALSE)
sectors <- list()
for (i in seq_len(min(length(sector_names), length(betas), length(ses), length(fsec)))) {
  b <- betas[i]; s <- ses[i]
  lo <- b - 1.96 * s
  hi <- b + 1.96 * s
  sectors[[i]] <- list(name = sector_names[i], b = b, lo = lo, hi = hi, kpF = fsec[i])
  add_prov("Table_IV_sources_PI0.tex",
           paste0("sector=", sector_names[i], ", beta=", format_shortest(b), ", se=", format_shortest(s),
                  ", F=", format_shortest(fsec[i]), "; CI=beta+/-1.96*se"), b, lo, hi)
}

# Anderson-Rubin Wald F-test P values, PI0 block (order in log: wind-bin, directional, main)
ar_p <- vapply(log_lines[grepl(paste0("^Anderson-Rubin Wald test", WS, "+F\\("), log_lines, perl = TRUE)], function(l) {
  parse_decimal(re_first("P-val=([0-9.]+)", l, "the Anderson-Rubin P value"))
}, 0, USE.NAMES = FALSE)
if (length(ar_p) < 3) stop("01_run_benchmark_iv.log: fewer than three Anderson-Rubin tests", call. = FALSE)
ar_windbin <- ar_p[1]; ar_dir <- ar_p[2]; ar_bench <- ar_p[3]
add_prov("01_run_benchmark_iv.log", "Anderson-Rubin Wald F P-values wind-bin / directional / main (PI0)", ar_windbin, ar_dir, ar_bench)

# Sensitivity analyses of the main model (Stata ivreg2 output; scripts/validation/iv_robustness.do)
rob <- read_csv_typed(file.path(root, "outputs", "derived", "iv_robustness_results.csv"))

rob_row <- function(prefix) {
  r <- rob[which(startsWith(rob$spec, prefix)), ]
  if (!nrow(r)) stop("iv_robustness_results.csv: no specification starting with '", prefix, "'", call. = FALSE)
  r <- r[1, ]
  add_prov("outputs/derived/iv_robustness_results.csv",
           paste0(r$spec, ": se=", value_text(r$se), ", F=", value_text(r$kpF), ", N=", value_text(r$nobs),
                  ", clusters=", value_text(r$nclust)), r$beta, r$ll, r$ul)
  r
}

r_regyr <- rob_row("3. + region-by-year fixed effects")
r_wind <- rob_row("4. + wind-condition controls")
r_2way <- rob_row("5. Two-way clustered SE")
r_eca <- rob_row("LOO: drop Europe & Central Asia")
loo_other <- rob[which(startsWith(rob$spec, "LOO") & !grepl("Europe", rob$spec)), ]
for (i in seq_len(nrow(loo_other))) {
  r <- loo_other[i, ]
  add_prov("outputs/derived/iv_robustness_results.csv",
           paste0(r$spec, ": F=", value_text(r$kpF), ", N=", value_text(r$nobs)), r$beta, r$ll, r$ul)
}
benchmark <- rob[which(startsWith(rob$spec, "1. Benchmark")), ]
if (!nrow(benchmark) || !(abs(benchmark$beta[1] - 2.461351567717883) < 1e-9)) {
  stop("iv_robustness_results.csv: the benchmark estimate is not the one of the main analysis", call. = FALSE)
}

# ----------------------------------------------------------------------------- Table 1
outcomes <- c("PI0", "PI1", "PI2")
bench <- lapply(setNames(outcomes, outcomes), second_stage, model = 5)
direc <- lapply(setNames(outcomes, outcomes), second_stage, model = 4)
windb <- lapply(setNames(outcomes, outcomes), second_stage, model = 3)   # Supplementary Table only (weak instrument)
ols <- lapply(setNames(outcomes, outcomes), second_stage, model = 1)

panel_row <- function(text) list(type = "panel", cells = text)
data_row <- function(cells, bold = FALSE) list(type = "row", cells = cells, bold = bold)
whole <- function(x) {
  # Whole part of a number (truncated toward zero) as text; stops on a missing value
  if (length(x) != 1 || !is.numeric(x) || !is.finite(x)) stop("whole(): not a finite number", call. = FALSE)
  format_fixed(trunc(x) + 0, 0)                 # + 0 turns a negative zero into zero
}
# Smallest and largest value of a column, skipping missing values (NA when all are missing)
col_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
col_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

t1_rows <- function(tex = TRUE) {
  dash <- if (tex) "---" else "\u2014"
  sup <- if (tex) function(s) paste0("$^{\\mathrm{", s, "}}$") else function(s) paste0(" (", s, ")")
  dag <- if (tex) "$^{\\dagger}$" else " \u2020"
  to <- "to"
  est <- function(v) ci(v[1], v[2], v[3], 2, tex)
  three <- function(m) vapply(outcomes, function(o) est(m[[o]]), "", USE.NAMES = FALSE)
  one <- function(r) c(ci(r$beta, r$ll, r$ul, 2, tex), "", "", format_fixed(r$kpF, 1), whole(r$nobs))
  range_dash <- if (tex) "--" else "\u2013"
  R <- list()
  R[[length(R) + 1]] <- panel_row(if (tex) paste0("Panel A. Instrument--exposure association (first stage)", sup("b"))
                                  else "Panel A. Instrument-exposure association (first stage) (b)")
  R[[length(R) + 1]] <- data_row(c("Log imported-pollution index", ci(fs_b, fs_lo, fs_hi, 2, tex), "Same", "Same",
                                   format_fixed(kp_bench, 1), "3234"))
  R[[length(R) + 1]] <- panel_row(if (tex) "Panel B. Physical inactivity, percentage-point difference per 10\\% higher PM$_{2.5}$"
                                  else "Panel B. Physical inactivity, percentage-point difference per 10% higher PM2.5")
  R[[length(R) + 1]] <- data_row(c("IV, imported-pollution index (main analysis)", three(bench), format_fixed(kp_bench, 1), "3234"))
  R[[length(R) + 1]] <- data_row(c(paste0("IV, directional foreign emissions", sup("c")), three(direc),
                                   format_fixed(kp_dir, 1), "3234"))
  R[[length(R) + 1]] <- data_row(c("OLS, not instrumented", three(ols), dash, "3234"))
  R[[length(R) + 1]] <- panel_row(paste0("Panel C. Strata and sensitivity analyses of the main analysis, both sexes", sup("d")))
  R[[length(R) + 1]] <- data_row(c(paste0("Low- and middle-income countries (", lmic$clusters, " countries)"),
                                   ci(lmic$b, lmic$lo, lmic$hi, 2, tex), "", "", format_fixed(lmic$kpF, 1), as.character(lmic$n)))
  R[[length(R) + 1]] <- data_row(c(paste0("High-income countries (", hic$clusters, " countries)"),
                                   ci(hic$b, hic$lo, hic$hi, 2, tex), "", "", format_fixed(hic$kpF, 1), as.character(hic$n)))
  R[[length(R) + 1]] <- data_row(c("Region-specific year fixed effects", one(r_regyr)))
  R[[length(R) + 1]] <- data_row(c("Additional wind-condition controls", one(r_wind)))
  R[[length(R) + 1]] <- data_row(c("Two-way clustering, country and year", one(r_2way)))
  R[[length(R) + 1]] <- data_row(c(paste0("Excluding Europe and Central Asia", dag), one(r_eca)))
  R[[length(R) + 1]] <- data_row(c(paste0("Excluding each other region in turn (range)", sup("e")),
                                   paste(fmt(col_min(loo_other$beta), 2, tex), to, fmt(col_max(loo_other$beta), 2, tex)), "", "",
                                   paste0(format_fixed(col_min(loo_other$kpF), 1), range_dash, format_fixed(col_max(loo_other$kpF), 1)),
                                   paste0(whole(col_min(loo_other$nobs)), range_dash, whole(col_max(loo_other$nobs)))))
  R[[length(R) + 1]] <- panel_row(paste0("Panel D. Instrument built from a single foreign-emission sector, both sexes", sup("f")))
  for (s in sectors) {
    R[[length(R) + 1]] <- data_row(c(s$name, ci(s$b, s$lo, s$hi, 2, tex), "", "", format_fixed(s$kpF, 1), "3234"))
  }
  R
}


T1_TITLE <- paste0("Instrumental-variable estimates of the association between long-term fine particulate matter ",
                   "exposure and adult physical inactivity, 154 countries, 2000--2020")
T1_NOTE <- paste0(
  "Estimates with 95\\% confidence intervals. Exposure is annual population-weighted PM$_{2.5}$ on a log scale divided by ",
  "$\\ln(1.1)$, so one unit corresponds to 10\\% higher PM$_{2.5}$; the outcome is the age-standardised prevalence of physical ",
  "inactivity (\\%). All models are estimated on country--years with country and year fixed effects, six meteorological covariates ",
  "(temperature, precipitation, cloud cover, frost days, vapour pressure, wet days) and three socioeconomic covariates (log GDP per ",
  "capita, crude death rate, urban population share), with standard errors clustered by country (154 clusters unless stated). ",
  "$^{\\mathrm{a}}$Kleibergen--Paap rk Wald $F$ statistic for the excluded instrument(s); $F<10$ is a conventional warning threshold ",
  "for a weak instrument, and $F\\geq10$ does not by itself guarantee valid conventional intervals. ",
  "$^{\\mathrm{b}}$Change in scaled log PM$_{2.5}$ per one-unit higher log imported-pollution index, identical for the three outcomes. ",
  "The index sums monthly emissions of four gaseous precursors (sulphur dioxide, nitrogen oxides, ammonia, non-methane volatile organic ",
  "compounds) and two carbonaceous components (black and organic carbon) from all foreign countries, weighted by source--receptor ",
  "distance and monthly wind alignment; domestic emissions are excluded. The Anderson--Rubin test of a null IV coefficient gave $P<0.001$ ",
  "for the main analysis and $P=", format_fixed(ar_dir, 3), "$ for the directional instrument. ",
  "$^{\\mathrm{c}}$Distance-weighted foreign emissions in four fixed compass sectors, without monthly wind alignment (four instruments; ",
  "Hansen $P=0.830$). A third instrument set based on wind-direction counts by region was weak ($F=4.8$) and is reported in ",
  "Supplementary Table~\\ref{tab:overall_models}. ",
  "$^{\\mathrm{d}}$Separate models; no formal test compared strata. Region-specific year fixed effects replace year fixed effects; ",
  "wind-condition controls add annual mean wind speed, the share of stagnant months (mean speed below 1~m/s) and the share of months with wind from 180\\textdegree--360\\textdegree; two-way ",
  "clustering uses 154 country and 21 year clusters. ",
  "$^{\\dagger}$Weak instrument ($F<10$), so the conventional interval may be unreliable; weak-instrument-robust intervals were not ",
  "estimated. ",
  "Excluding Europe and Central Asia leaves ", whole(r_eca$nclust), " country clusters. ",
  "$^{\\mathrm{e}}$Range of point estimates, $F$ statistics and sample sizes across six models, each excluding one of the other World Bank regions ",
  "(", whole(col_min(loo_other$nclust)), "--", whole(col_max(loo_other$nclust)), " country clusters). ",
  "$^{\\mathrm{f}}$Each row uses an instrument built only from foreign emissions of the indicated sector, with a distance-decay ",
  "parameter of 500~km and a maximum source--receptor distance of 8000~km (300~km and no maximum in the main analysis), so differences between ",
  "rows cannot be attributed solely to sector. Intervals are $\\beta\\pm1.96\\,$SE from coefficients and standard errors reported ",
  "to three decimals. ",
  "GDP, gross domestic product; IV, instrumental variable; $N$, country--years; OLS, ordinary least squares; PM$_{2.5}$, fine particulate matter with aerodynamic diameter $\\leq$2.5~\\textmu m; SE, standard error."
)


table1_tex <- function() {
  L <- c("\\begin{table}[p]",
         "\\centering",
         paste0("\\caption{", T1_TITLE, "}"),
         "\\label{tab:iv_main}",
         "\\footnotesize",
         "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}>{\\raggedright\\arraybackslash}p{3.8cm}ccccr@{}}",
         "\\toprule",
         " & \\multicolumn{3}{c}{Estimate (95\\% CI)} & & \\\\",
         "\\cmidrule(lr){2-4}",
         "Specification & Both sexes & Men & Women & $F^{\\mathrm{a}}$ & $N$ \\\\",
         "\\midrule")
  first <- TRUE
  for (r in t1_rows(TRUE)) {
    if (r$type == "panel") {
      if (!first) L <- c(L, "\\addlinespace[0.35em]")
      L <- c(L, paste0("\\multicolumn{6}{@{}l}{\\textit{", r$cells, "}} \\\\"))
      first <- FALSE
    } else {
      L <- c(L, paste0(paste(r$cells, collapse = " & "), " \\\\"))
    }
  }
  L <- c(L, "\\bottomrule",
         "\\end{tabular*}",
         "\\par\\smallskip",
         "\\begin{minipage}{\\textwidth}\\scriptsize",
         T1_NOTE,
         "\\end{minipage}",
         "\\end{table}")
  paste0(paste(L, collapse = "\n"), "\n")
}


# ----------------------------------------------------------------------------- Table 2
b2_raw <- read_csv_text(file.path(here, "table2_burden_full_precision.csv"))
b2 <- b2_raw
b2[] <- lapply(b2_raw, csv_column)
# Columns of whole numbers are reported as whole numbers in the provenance file, at any magnitude
b2_whole <- names(b2_raw)[vapply(b2_raw, whole_column, TRUE)]
prov_value <- function(r, col) if (col %in% b2_whole) format_fixed(r[[col]], 0) else r[[col]]
ORDER <- c("Global", "East Asia & Pacific", "South Asia", "Europe & Central Asia", "North America",
           "Sub-Saharan Africa", "Latin America & Caribbean", "Middle East & North Africa")
LABEL <- c("Global" = "Global total", "East Asia & Pacific" = "East Asia and Pacific",
           "South Asia" = "South Asia", "Europe & Central Asia" = "Europe and Central Asia",
           "North America" = "North America", "Sub-Saharan Africa" = "Sub-Saharan Africa",
           "Latin America & Caribbean" = "Latin America and the Caribbean",
           "Middle East & North Africa" = "Middle East and North Africa")
SCN <- c("RCP26", "RCP45", "RCP85")
by_deaths <- b2[which(b2$region_wb != "Global" & b2$scenario == "RCP26"), ]
if (!identical(by_deaths$region_wb[order(-by_deaths$avoidable_deaths_2050)], ORDER[-1])) {
  stop("table2_burden_full_precision.csv: the regions are not in the order of the table ",
       "(avoided deaths under RCP26, descending)", call. = FALSE)
}


cell <- function(region, scen) {
  r <- b2[which(b2$region_wb == region & b2$scenario == scen), ]
  if (!nrow(r)) stop("table2_burden_full_precision.csv: no row for ", region, ", ", scen, call. = FALSE)
  r[1, ]
}


t2_rows <- function(tex = TRUE) {
  R <- list()
  R[[length(R) + 1]] <- panel_row(if (tex) "Panel A. Avoided annual deaths attributable to physical inactivity, thousands (95\\% interval)"
                                  else "Panel A. Avoided annual deaths attributable to physical inactivity, thousands (95% interval)")
  for (g in ORDER) {
    n <- whole(cell(g, "RCP26")$n_countries)
    vals <- character(0)
    for (s in SCN) {
      r <- cell(g, s)
      vals <- c(vals, ci_int(r$avoidable_deaths_2050 / 1e3, r$avoidable_deaths_2050_ci_low / 1e3,
                             r$avoidable_deaths_2050_ci_high / 1e3, tex))
      add_prov("table2_burden_full_precision.csv", paste("deaths", g, s), prov_value(r, "avoidable_deaths_2050"),
               prov_value(r, "avoidable_deaths_2050_ci_low"), prov_value(r, "avoidable_deaths_2050_ci_high"))
    }
    R[[length(R) + 1]] <- data_row(c(LABEL[[g]], n, vals), g == "Global")
  }
  R[[length(R) + 1]] <- panel_row(if (tex) "Panel B. Avoided productivity losses, constant 2021 PPP international dollars, millions (95\\% interval)"
                                  else "Panel B. Avoided productivity losses, constant 2021 PPP international dollars, millions (95% interval)")
  for (g in ORDER) {
    n <- whole(cell(g, "RCP26")$n_countries)
    vals <- character(0)
    for (s in SCN) {
      r <- cell(g, s)
      vals <- c(vals, ci_int(r$saved_costs_2050 / 1e6, r$saved_costs_2050_ci_low / 1e6,
                             r$saved_costs_2050_ci_high / 1e6, tex))
      add_prov("table2_burden_full_precision.csv", paste("costs", g, s), prov_value(r, "saved_costs_2050"),
               prov_value(r, "saved_costs_2050_ci_low"), prov_value(r, "saved_costs_2050_ci_high"))
    }
    R[[length(R) + 1]] <- data_row(c(LABEL[[g]], n, vals), g == "Global")
  }
  R[[length(R) + 1]] <- panel_row("Panel C. Avoided productivity losses as a percentage of GDP")
  for (g in ORDER) {
    n <- whole(cell(g, "RCP26")$n_countries)
    vals <- character(0)
    for (s in SCN) {
      r <- cell(g, s)
      vals <- c(vals, fmt(r$gdp_pct, 4, tex))
      add_prov("table2_burden_full_precision.csv", paste("gdp_pct", g, s), prov_value(r, "gdp_pct"), "", "")
    }
    R[[length(R) + 1]] <- data_row(c(LABEL[[g]], n, vals), g == "Global")
  }
  R
}


T2_TITLE <- paste0("Projected annual deaths and productivity losses avoided at mid-century through changes in physical inactivity ",
                   "associated with scenario changes in fine particulate matter, by World Bank region")
T2_NOTE <- paste0(
  "Positive values are reductions and negative values are increases relative to a counterfactual in which physical-inactivity ",
  "prevalence stays at its 2020 level. Estimates refer to the calendar year 2050 (exposure change 2015--2024 to 2040--2059, GFDL-ESM4) ",
  "and are annual, not cumulative. Changes in prevalence were obtained by applying the main IV estimate (Table~\\ref{tab:iv_main}) to ",
  "each country's projected proportional change in PM$_{2.5}$, anchored to its 2020 prevalence with a logit-scale transformation. ",
  "Deaths combine the change in the population attributable fraction (all-cause relative risk 1.28) with projected deaths at ages ",
  "$\\geq$15 years in 2050 (World Population Prospects 2024, medium variant). Productivity losses use the friction-cost method (3-month ",
  "friction period) with 2018 employment-to-population ratios and 2022 GDP per employed person held fixed. Intervals reflect uncertainty ",
  "in the IV coefficient only ($\\beta\\pm1.96\\,$SE propagated through the projection and burden calculations); all other inputs are ",
  "fixed. Regional and total intervals are sums of country-level limits, which reproduce the totals computed by the analysis ",
  "pipeline; in regions with both increases and decreases this gives a conservative envelope. Panel C divides Panel B by a fixed GDP ",
  "denominator built from the same inputs, so its uncertainty is proportional to Panel B. Totals cover the 145 countries with complete ",
  "inputs (92.7\\% of the population of the projection geography) and are not extrapolated. ",
  "GDP, gross domestic product; IV, instrumental variable; PPP, purchasing power parity; SSP, Shared Socioeconomic Pathway."
)


table2_tex <- function() {
  L <- c("\\begin{table}[p]",
         "\\centering",
         paste0("\\caption{", T2_TITLE, "}"),
         "\\label{tab:burden}",
         "\\footnotesize",
         "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}>{\\raggedright\\arraybackslash}p{3.9cm}cccc@{}}",
         "\\toprule",
         "Region & Countries & SSP1-2.6 & SSP2-4.5 & SSP5-8.5 \\\\",
         "\\midrule")
  first <- TRUE
  for (r in t2_rows(TRUE)) {
    if (r$type == "panel") {
      if (!first) L <- c(L, "\\addlinespace[0.35em]")
      L <- c(L, paste0("\\multicolumn{5}{@{}l}{\\textit{", r$cells, "}} \\\\"))
      first <- FALSE
    } else {
      cells <- r$cells[1:5]
      if (r$bold) cells[1:2] <- paste0("\\textbf{", cells[1:2], "}")
      L <- c(L, paste0(paste(cells, collapse = " & "), " \\\\"))
    }
  }
  L <- c(L, "\\bottomrule",
         "\\end{tabular*}",
         "\\par\\smallskip",
         "\\begin{minipage}{\\textwidth}\\scriptsize",
         T2_NOTE,
         "\\end{minipage}",
         "\\end{table}")
  paste0(paste(L, collapse = "\n"), "\n")
}


# ----------------------------------------------------------------------------- editable tables
SUPP_NUM <- c("tab:overall_models" = "S4")   # number of the table in the compiled supplement


plain <- function(s) {
  # LaTeX fragment -> plain Unicode text for the editable tables
  s <- gsub("\\$\\^\\{\\\\mathrm\\{([a-z])\\}\\}\\$", "(\\1) ", s, perl = TRUE)
  s <- gsub("$^{\\dagger}$", "\u2020", s, fixed = TRUE)
  m <- gregexpr("Supplementary Table~\\\\ref\\{[^}]*\\}", s, perl = TRUE)
  if (m[[1]][1] != -1) {
    label <- sub("^.*\\{([^}]*)\\}$", "\\1", regmatches(s, m)[[1]], perl = TRUE)
    if (!all(label %in% names(SUPP_NUM))) stop("No supplementary table number for label ", label[!label %in% names(SUPP_NUM)][1], call. = FALSE)
    regmatches(s, m) <- list(paste0("Supplementary Table ", SUPP_NUM[label]))
  }
  swap <- c("\\%", "%", "PM$_{2.5}$", "PM2.5", "---", "\u2014", "--", "\u2013",
            "~\\textmu m", " \u00b5m", "\\textdegree", "\u00b0", "\\leq", "\u2264", "\\geq", "\u2265",
            "\\beta\\pm1.96\\,", "beta \u00b1 1.96 ", "\\ln(1.1)", "ln(1.1)",
            "Table~\\ref{tab:iv_main}", "Table 1", "~", " ", "\\,", "\u2009", "$-$", MINUS)
  for (i in seq(1, length(swap), by = 2)) s <- gsub(swap[i], swap[i + 1], s, fixed = TRUE)
  m <- gregexpr("\\$[^$]*\\$", s, perl = TRUE)
  if (m[[1]][1] != -1) {
    math <- regmatches(s, m)[[1]]
    math <- substr(math, 2, nchar(math) - 1)
    math <- gsub("  ", " ", gsub("=", " = ", gsub("<", " < ", math, fixed = TRUE), fixed = TRUE), fixed = TRUE)
    regmatches(s, m) <- list(math)
  }
  if (grepl("\\", s, fixed = TRUE) || grepl("$", s, fixed = TRUE)) stop("LaTeX markup left in: ", substr(s, 1, 200), call. = FALSE)
  s
}


write_grid <- function(path, title, header, rows, note, ncol) {
  # Editable table as a CSV grid of text cells: every row has ncol cells and every cell is quoted
  grid <- c(list(plain(title)), list(character(0)), header,
            lapply(rows, function(r) {
              if (r$type == "panel") plain(r$cells) else vapply(r$cells[seq_len(ncol)], plain, "", USE.NAMES = FALSE)
            }),
            list(character(0)), list(plain(note)))
  lines <- vapply(grid, function(cells) csv_line(c(cells, rep("", ncol - length(cells))), quote_all = TRUE), "")
  write_text(paste0(paste(lines, collapse = "\n"), "\n"), path)
}


dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(edit_dir, recursive = TRUE, showWarnings = FALSE)
write_text(table1_tex(), file.path(final_dir, "Table1_IV_estimates.tex"))
write_text(table2_tex(), file.path(final_dir, "Table2_burden_by_region.tex"))

write_grid(file.path(edit_dir, "Table1_IV_estimates.csv"), paste0("Table 1. ", T1_TITLE),
           list(c("", "Estimate (95% CI)", "", "", "", ""),
                c("Specification", "Both sexes", "Men", "Women", "F (a)", "N (country-years)")),
           t1_rows(FALSE), T1_NOTE, 6)
write_grid(file.path(edit_dir, "Table2_burden_by_region.csv"), paste0("Table 2. ", T2_TITLE),
           list(c("Region", "Countries", "SSP1-2.6", "SSP2-4.5", "SSP5-8.5")),
           t2_rows(FALSE), T2_NOTE, 5)

prov_lines <- c(csv_line(c("source_file", "quantity", "value_full_precision", "ci_low_full_precision", "ci_high_full_precision")),
                vapply(prov, csv_line, ""))
write_text(paste0(paste(prov_lines, collapse = "\n"), "\n"), file.path(here, "provenance_tables.csv"), eol = "\r\n")

cat(table1_tex(), "\n", sep = "")
cat(table2_tex(), "\n", sep = "")
