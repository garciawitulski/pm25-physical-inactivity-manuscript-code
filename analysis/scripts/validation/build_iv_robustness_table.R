#!/usr/bin/env Rscript
# Builds the IV robustness LaTeX table (Supplementary Table S6) from the Stata-generated
# results CSV (outputs/derived/iv_robustness_results.csv), which is produced by
# the robustness do-file. Presentation only; all numbers come from Stata.

args <- commandArgs(trailingOnly = FALSE)
sp <- sub("--file=", "", args[grepl("--file=", args)])
root <- normalizePath(file.path(dirname(sp[1]), "..", ".."), winslash = "/", mustWork = TRUE)
csv <- file.path(root, "outputs", "derived", "iv_robustness_results.csv")
out <- file.path(root, "outputs", "tables", "manuscript", "Table_S_iv_robustness.tex")

d <- utils::read.csv(csv, check.names = FALSE, stringsAsFactors = FALSE)
if (!"pval" %in% names(d)) {
  d$pval <- 2 * stats::pnorm(-abs(d$beta / d$se))
}

# Append the OLS benchmark (both sexes) from the authoritative coefficient CSV,
# inserted after the IV specifications and before the leave-one-out block.
coef <- utils::read.csv(file.path(root, "coef_allmodels_pm25.csv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
ols <- coef[coef$outcome == "PI0" & coef$model == 1, ]
if (nrow(ols) == 1) {
  ols_row <- data.frame(spec = "6. OLS (for comparison)",
                        beta = ols$beta, se = ols$se, ll = ols$ll, ul = ols$ul,
                        pval = 2 * stats::pt(-abs(ols$beta / ols$se), df = 153),
                        kpF = NA_real_, nobs = 3234, nclust = 154)
  is_loo <- grepl("^LOO", d$spec)
  d <- rbind(d[!is_loo, ], ols_row, d[is_loo, ])
}

# Drop the leading row numbering and replace abbreviated implementation labels
# with publication-facing descriptions. The weak linear-trends specification
# is retained transparently as a sensitivity diagnostic.
d$spec <- sub("^[0-9]+\\. ", "", d$spec)
d$spec <- sub("^\\+\\s*", "", d$spec)
d$spec <- sub("^LOO: drop ", "Leave-one-region-out: ", d$spec)
d$spec[d$spec == "Benchmark (country + year FE)"] <- "Benchmark: country and year fixed effects"
d$spec[d$spec == "country-specific linear trends"] <- "Country-specific linear trends"
d$spec[d$spec == "region-by-year fixed effects"] <- "Region-by-year fixed effects"
d$spec[d$spec == "wind-condition controls"] <- "Additional wind-condition controls"
d$spec[d$spec == "Two-way clustered SE (country, year)"] <- "Two-way clustered standard errors: country and year"
d$spec[d$spec == "OLS (for comparison)"] <- "OLS comparison"
fmt <- function(x, k) formatC(as.numeric(x), format = "f", digits = k)
fmt_tex <- function(x, k) {
  value <- fmt(x, k)
  if (as.numeric(x) < 0) paste0("$", value, "$") else value
}
fmt_p <- function(x) {
  if (is.na(x)) return("---")
  if (x < 0.001) return("$<0.001$")
  fmt(x, 3)
}
row_tex <- function(r) {
  ci <- paste0(fmt_tex(r$ll, 2), " to ", fmt_tex(r$ul, 2))
  kp <- if (is.na(suppressWarnings(as.numeric(r$kpF)))) "---" else fmt(r$kpF, 1)
  sprintf("%s & %s & %s & %s & %s & %s & %s \\\\",
          gsub("&", "\\\\&", r$spec), fmt_tex(r$beta, 2), fmt_tex(r$se, 2), ci,
          fmt_p(as.numeric(r$pval)), kp,
          formatC(as.numeric(r$nobs), format = "d", big.mark = ","))
}
lines <- c(
  "\\begin{table}[htbp]\\centering",
  "\\caption{Sensitivity of the benchmark instrumental-variable estimate to alternative specifications and samples}",
  "\\label{tab:iv_robustness}",
  "\\scriptsize",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  "Specification & $\\hat{\\beta}$ & SE & 95\\% CI & Wald $P$ & KP $F$ & $N$ \\\\",
  "\\midrule",
  vapply(seq_len(nrow(d)), function(i) row_tex(d[i, ]), character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{minipage}{0.95\\linewidth}",
  paste0("\\scriptsize\\textit{Notes:} The outcome is physical inactivity prevalence for both sexes, ",
         "and $\\hat{\\beta}$ is the percentage-point difference associated with 10\\% higher PM$_{2.5}$. ",
         "Unless otherwise stated, each row uses the benchmark wind-adjusted shift-share instrument, ",
         "includes country and year fixed effects, and clusters standard errors by country. KP $F$ denotes ",
         "the Kleibergen--Paap rk Wald first-stage statistic. Two-sided Wald $P$ values use the asymptotic ",
         "normal approximation for the IV rows; the OLS $P$ value uses the country-clustered $t$ distribution. ",
         "The specifications with country-specific ",
         "linear trends ($F=7.4$) and with Europe and Central Asia excluded ($F=5.8$) have weak first stages. ",
         "Because only conventional cluster-robust 2SLS intervals are available for these rows, they are ",
         "presented as sensitivity diagnostics and are not interpreted substantively. The OLS and IV ",
         "estimates use different sources of variation and need not coincide. CI=confidence interval; ",
         "OLS=ordinary least squares; SE=standard error; 2SLS=two-stage least squares."),
  "\\end{minipage}",
  "\\end{table}"
)
writeLines(lines, out, useBytes = TRUE)
cat("wrote", out, "\n")
