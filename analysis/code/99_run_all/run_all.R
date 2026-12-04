source(file.path("code", "00_config", "path_helpers.R"))

required_packages <- c("dplyr", "readr", "tibble")
invisible(lapply(required_packages, library, character.only = TRUE))

paths <- get_pm25_pipeline_paths()
dir.create(paths$validation_dir, recursive = TRUE, showWarnings = FALSE)

stata_exe <- get_default_stata_exe()

run_r_script <- function(rel_path) {
  run_system_command(
    command = file.path(R.home("bin"), "Rscript.exe"),
    args = c(rel_path),
    wd = paths$root
  )
}

run_stata_do <- function(rel_path) {
  run_system_command(
    command = stata_exe,
    args = c("/e", "do", rel_path),
    wd = paths$root
  )
}

run_pdflatex <- function(tex_file, wd) {
  run_system_command("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", tex_file), wd = wd)
}

steps <- tibble::tribble(
  ~step, ~type, ~target, ~wd,
  "canonical_inputs", "r", "code/01_data_prep/01_select_canonical_inputs.R", paths$root,
  "benchmark_regression", "stata", "code/02_regressions/01_run_benchmark_iv.do", paths$root,
  "extract_benchmark_params", "r", "code/02_regressions/02_extract_benchmark_iv_parameters.R", paths$root,
  "aligned_PM2020_PI2020_projection_burden", "r", "code/14_histPM_PI2020_ensemble/run_all.R", paths$root,
  "table_manifest", "r", "code/07_tables/01_table_manifest.R", paths$root,
  "sanitize_generated_tex", "r", "code/07_tables/02_sanitize_generated_tex.R", paths$root,
  "manuscript_figures", "r", "code/08_figures/01_run_manuscript_figures.R", paths$root,
  "figure_s1", "r", "code/08_figures/02_build_figure_s1.R", paths$root,
  "compile_manuscript_1", "latex", "main.tex", paths$manuscript_dir,
  "compile_manuscript_2", "latex", "main.tex", paths$manuscript_dir,
  "compile_annex_1", "latex", "Annex_PM25_PI_Data_Methods.tex", paths$root,
  "compile_annex_2", "latex", "Annex_PM25_PI_Data_Methods.tex", paths$root,
  "compare_reproduced_vs_reported", "r", "code/09_validation/01_compare_reproduced_vs_reported.R", paths$root
)

step_results <- vector("list", nrow(steps))

for (i in seq_len(nrow(steps))) {
  row <- steps[i, ]
  message("[", i, "/", nrow(steps), "] ", row$step)
  start <- Sys.time()
  if (row$type == "r") {
    run_r_script(row$target)
  } else if (row$type == "stata") {
    run_stata_do(row$target)
  } else if (row$type == "latex") {
    run_pdflatex(row$target, row$wd)
  } else {
    stop("Unknown step type: ", row$type, call. = FALSE)
  }
  step_results[[i]] <- tibble::tibble(
    step = row$step,
    type = row$type,
    target = row$target,
    started_at = start,
    finished_at = Sys.time(),
    status = "completed"
  )
}

run_log <- dplyr::bind_rows(step_results)
readr::write_csv(run_log, file.path(paths$validation_dir, "code_run_log.csv"))

message("Pipeline completed. Run log written to outputs/derived/validation/code_run_log.csv")
