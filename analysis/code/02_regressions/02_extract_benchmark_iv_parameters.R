source(file.path("code", "00_config", "path_helpers.R"))

required_packages <- c("dplyr", "readr", "tibble")
invisible(lapply(required_packages, library, character.only = TRUE))

paths <- get_pm25_pipeline_paths()
params <- read_pipeline_parameters(paths$root)

coef_path <- file.path(paths$root, "coef_allmodels_pm25.csv")
if (!file.exists(coef_path)) {
  stop("Benchmark coefficient file not found: ", coef_path, call. = FALSE)
}

benchmark <- readr::read_csv(coef_path, show_col_types = FALSE) |>
  dplyr::filter(
    term == "lnpm25_10",
    as.character(model) == "5",
    outcome %in% c("PI0", "PI1", "PI2")
  ) |>
  dplyr::transmute(
    outcome,
    beta = as.numeric(beta),
    se = as.numeric(se),
    ll = as.numeric(ll),
    ul = as.numeric(ul)
  ) |>
  dplyr::arrange(outcome)

if (nrow(benchmark) != 3) {
  stop("Could not extract the three benchmark coefficients from coef_allmodels_pm25.csv", call. = FALSE)
}

cfg_compare <- tibble::tribble(
  ~outcome, ~beta_cfg, ~se_cfg,
  "PI0", get_pipeline_parameter(params, "beta_hat_PI0", numeric = TRUE), get_pipeline_parameter(params, "beta_se_PI0", numeric = TRUE),
  "PI1", get_pipeline_parameter(params, "beta_hat_PI1", numeric = TRUE), get_pipeline_parameter(params, "beta_se_PI1", numeric = TRUE),
  "PI2", get_pipeline_parameter(params, "beta_hat_PI2", numeric = TRUE), get_pipeline_parameter(params, "beta_se_PI2", numeric = TRUE)
)

comparison <- benchmark |>
  dplyr::left_join(cfg_compare, by = "outcome") |>
  dplyr::mutate(
    beta_gap = beta - beta_cfg,
    se_gap = se - se_cfg
  )

readr::write_csv(
  benchmark,
  file.path(paths$derived_dir, "benchmark_iv_parameters.csv")
)
readr::write_csv(
  comparison,
  file.path(paths$validation_dir, "benchmark_iv_parameters_vs_config.csv")
)

message("Extracted benchmark IV parameters to outputs/derived/benchmark_iv_parameters.csv")
