# Path helpers of the analysis pipeline.
#
# Settings:
#   - Project root: the folder analysis/ of the repository. It is found by
#     walking up from the working directory until the tracked files listed in
#     `pm25_root_markers` are found. The scripts that load this file do so with
#     a relative path, so they have to be run from the project root.
#   - PM25_COMPANION_ROOT (environment variable, optional): folder of the
#     companion project (see `pm25_companion_dirname` below).
#   - STATA_EXE (environment variable, optional): full path of the Stata
#     executable, needed when Stata is not installed in a standard location.

# Files tracked in the repository that identify the project root.
pm25_root_markers <- c(
  file.path("code", "00_config", "pipeline_parameters.csv"),
  file.path("code", "00_config", "path_helpers.R")
)

# Companion project. Some inputs of the burden step (mortality and cost inputs,
# country boundaries and the population raster) belong to a companion project
# on climate change and physical inactivity and are not distributed with this
# repository. By default that project is expected in a folder with the name
# below, next to the project root; set PM25_COMPANION_ROOT to use another
# location.
pm25_companion_dirname <- "Climate change and Physical inactivity"

find_pm25_root <- function(start = getwd()) {
  current <- normalizePath(start, winslash = "/", mustWork = TRUE)

  repeat {
    if (all(file.exists(file.path(current, pm25_root_markers)))) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Could not locate the project root (the folder analysis/ of the repository) from ", start,
        ". Run the script from that folder.",
        call. = FALSE
      )
    }
    current <- parent
  }
}

get_pm25_pipeline_paths <- function(root = find_pm25_root()) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  paper_root <- dirname(root)
  climate_root <- Sys.getenv("PM25_COMPANION_ROOT", unset = "")
  if (!nzchar(climate_root)) {
    climate_root <- file.path(paper_root, pm25_companion_dirname)
  }

  list(
    root = root,
    paper_root = paper_root,
    climate_root = climate_root,
    code_root = file.path(root, "code"),
    outputs_dir = file.path(root, "outputs"),
    derived_dir = file.path(root, "outputs", "derived"),
    figures_dir = file.path(root, "outputs", "figures", "manuscript"),
    tables_dir = file.path(root, "outputs", "tables", "manuscript"),
    manuscript_dir = file.path(root, "Manuscript"),
    annex_tex = file.path(root, "Annex_PM25_PI_Data_Methods.tex"),
    manuscript_tex = file.path(root, "Manuscript", "main.tex"),
    validation_dir = file.path(root, "outputs", "derived", "validation")
  )
}

read_pipeline_parameters <- function(root = find_pm25_root()) {
  cfg <- file.path(root, "code", "00_config", "pipeline_parameters.csv")
  if (!file.exists(cfg)) {
    stop("Missing pipeline parameter file: ", cfg, call. = FALSE)
  }

  required <- c("dplyr", "readr", "tibble")
  invisible(lapply(required, library, character.only = TRUE))

  readr::read_csv(cfg, show_col_types = FALSE) |>
    dplyr::mutate(
      param = trimws(param),
      value = trimws(as.character(value))
    )
}

get_pipeline_parameter <- function(params, name, numeric = FALSE) {
  value <- params |>
    dplyr::filter(param == name) |>
    dplyr::pull(value)

  if (length(value) != 1) {
    stop("Expected exactly one value for parameter ", name, call. = FALSE)
  }

  if (numeric) {
    return(as.numeric(value))
  }
  value
}

get_default_stata_exe <- function() {
  candidates <- c(
    Sys.getenv("STATA_EXE", unset = ""),
    "C:/Program Files/Stata18/StataMP-64.exe",
    "C:/Program Files/Stata17/StataMP-64.exe",
    "C:/Program Files/Stata16/StataMP-64.exe",
    "C:/Program Files/Stata15/StataMP-64.exe"
  )
  candidates <- unique(candidates[nzchar(candidates)])
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0) {
    stop("Could not find a Stata executable. Set STATA_EXE or install Stata in a standard path.", call. = FALSE)
  }
  normalizePath(existing[[1]], winslash = "/", mustWork = TRUE)
}

run_system_command <- function(command, args = character(), wd = getwd()) {
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(wd)

  status <- system2(
    command = command,
    args = args,
    stdout = "",
    stderr = "",
    wait = TRUE,
    env = character()
  )
  if (!identical(status, 0L)) {
    stop("Command failed [", command, " ", paste(args, collapse = " "), "] with exit code ", status, call. = FALSE)
  }
  invisible(status)
}

write_validation_text <- function(path, lines) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path, useBytes = TRUE)
}
