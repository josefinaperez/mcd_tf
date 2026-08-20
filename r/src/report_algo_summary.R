suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

MODELS_MANIFEST <- "data/outputs/sdm_models/manifest.csv"
OUT_PATH        <- "data/outputs/sdm_models/algo_summary_report.csv"

CV_SCHEME  <- "spatial_block"
ALGO_LABEL <- c(maxnet = "MaxEnt", ranger = "Random Forest", xgboost = "XGBoost")

report_algo_summary <- function(manifest_path = MODELS_MANIFEST) {
  man <- read_csv(manifest_path, show_col_types = FALSE)

  pool <- man |>
    filter(
      cv_scheme == CV_SCHEME,
      bias_method == "none",
      !grepl("anthro", env_set),
      !is.na(boyce), !is.na(tss)
    )

  summary_tbl <- pool |>
    group_by(algorithm) |>
    summarise(
      n           = n(),
      boyce_med   = median(boyce),
      boyce_max   = max(boyce),
      tss_med     = median(tss),
      tss_max     = max(tss),
      .groups = "drop"
    )

  tss_max_src <- pool |>
    group_by(algorithm) |>
    slice_max(tss, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(algorithm, tss_max_bp_method = bp_method, tss_max_env_set = env_set)

  out <- summary_tbl |>
    left_join(tss_max_src, by = "algorithm") |>
    mutate(algoritmo = ALGO_LABEL[algorithm], .before = 1) |>
    arrange(match(algorithm, names(ALGO_LABEL)))

  out
}

if (sys.nframe() == 0) {
  out <- report_algo_summary()
  print(out, width = Inf)
  write_csv(out, OUT_PATH)
  message("OK. Resumen por algoritmo en: ", OUT_PATH)
}
