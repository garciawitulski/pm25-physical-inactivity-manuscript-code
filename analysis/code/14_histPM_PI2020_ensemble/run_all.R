#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
out_root <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_histPM_PI2020")
validation_dir <- file.path(out_root, "validation")
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)

rscript <- file.path(R.home("bin"), "Rscript.exe")
if (!file.exists(rscript)) stop("Could not find Rscript at ", rscript)

run_step <- function(label, command, args, log_file) {
  started <- Sys.time()
  status <- system2(command, args = args, stdout = log_file, stderr = log_file)
  ended <- Sys.time()
  list(label = label, command = paste(command, paste(args, collapse = " ")), started = started, ended = ended, status = status, log_file = log_file)
}

steps <- list(
  run_step(
    "01_build_histpm_model_grids",
    rscript,
    c(shQuote(file.path(script_dir, "build_histpm_model_grids.R"))),
    file.path(validation_dir, "01_build_histpm_model_grids.log")
  ),
  run_step(
    "02_aggregate_histpm_popweighted_regions",
    rscript,
    c(shQuote(file.path(script_dir, "aggregate_histpm_popweighted_regions.R"))),
    file.path(validation_dir, "02_aggregate_histpm_popweighted_regions.log")
  ),
  run_step(
    "03_build_histPM_PI2020_burden",
    rscript,
    c(shQuote(file.path(script_dir, "build_histPM_PI2020_burden.R"))),
    file.path(validation_dir, "03_build_histPM_PI2020_burden.log")
  )
)

status_vec <- vapply(steps, `[[`, integer(1), "status")
if (any(status_vec != 0)) {
  failed <- steps[[which(status_vec != 0)[1]]]
  stop("Step failed: ", failed$label, ". See ", failed$log_file)
}

log_df <- do.call(rbind, lapply(steps, function(x) {
  data.frame(
    label = x$label,
    command = x$command,
    started = format(x$started, "%Y-%m-%d %H:%M:%S"),
    ended = format(x$ended, "%Y-%m-%d %H:%M:%S"),
    status = x$status,
    log_file = x$log_file,
    stringsAsFactors = FALSE
  )
}))
write_csv(log_df, file.path(validation_dir, "run_log_histPM_PI2020.csv"))

message("Alternative histPM_PI2020 route completed successfully.")
