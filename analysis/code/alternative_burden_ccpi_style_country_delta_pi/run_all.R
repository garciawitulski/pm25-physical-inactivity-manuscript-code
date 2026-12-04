#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
if (!length(script_arg)) stop("Could not determine script path from commandArgs().")
script_path <- normalizePath(sub("^--file=", "", script_arg[1]), winslash = "/", mustWork = TRUE)
script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)
out_dir <- file.path(repo_root, "outputs", "alternative_burden_ccpi_style_country_delta_pi", "validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_step <- function(step_id, label, command, args, wd) {
  message(sprintf("[%s] %s", step_id, label))
  started <- Sys.time()
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(wd)
  out <- tryCatch(
    system2(command, args = args, stdout = TRUE, stderr = TRUE, wait = TRUE, env = character()),
    error = function(e) structure(sprintf("ERROR: %s", e$message), status = 1)
  )
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  log_path <- file.path(out_dir, sprintf("%s_%s.log", step_id, gsub("[^A-Za-z0-9]+", "_", tolower(label))))
  writeLines(enc2utf8(as.character(out)), log_path, useBytes = TRUE)
  ended <- Sys.time()
  data.frame(
    step_id = step_id,
    label = label,
    command = paste(c(command, args), collapse = " "),
    working_dir = wd,
    started = format(started, "%Y-%m-%d %H:%M:%S"),
    ended = format(ended, "%Y-%m-%d %H:%M:%S"),
    status = as.integer(status),
    log_file = log_path,
    stringsAsFactors = FALSE
  )
}

rscript_bin <- file.path(R.home("bin"), "Rscript.exe")
if (!file.exists(rscript_bin)) rscript_bin <- Sys.which("Rscript")
if (!nzchar(rscript_bin)) stop("Rscript not found.")

steps <- list(
  list("01", "build_ccpi_style_country_delta_pi", rscript_bin, c("code/alternative_burden_ccpi_style_country_delta_pi/01_build_ccpi_style_burden_country_delta_pi.R"))
)

logs <- do.call(rbind, lapply(steps, function(x) run_step(x[[1]], x[[2]], x[[3]], x[[4]], repo_root)))
write.csv(logs, file.path(out_dir, "run_log_ccpi_style_country_delta_pi.csv"), row.names = FALSE)

if (any(logs$status != 0L)) {
  stop("Alternative CC-PI style country-ΔPI route failed. See outputs/alternative_burden_ccpi_style_country_delta_pi/validation/run_log_ccpi_style_country_delta_pi.csv")
}

message("Alternative CC-PI style country-ΔPI route completed successfully.")
