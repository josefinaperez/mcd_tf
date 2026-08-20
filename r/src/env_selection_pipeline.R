source("r/src/select_env_vars.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

out_dir <- "data/outputs/env_selection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

DATASETS_ROOT <- "data/outputs/sdm_parallel"


run_selection <- function(ref_run_id, predictor_cols_fn, suffix = "", cutoff = 0.7) {
  ref_path <- file.path(DATASETS_ROOT, ref_run_id, "sdm_dataset_model_ready.csv")
  if (!file.exists(ref_path)) {
    stop("Dataset de referencia no encontrado. Correr dataset_pipeline.R primero: ",
         ref_path)
  }
  ds <- readr::read_csv(ref_path, show_col_types = FALSE)
  predictor_cols <- predictor_cols_fn(ds)
  message(sprintf("Referencia%s: %s\nFilas: %d | Predictores: %d",
                  suffix, ref_path, nrow(ds), length(predictor_cols)))

  sel <- compute_env_selection(
    dataset        = ds,
    predictor_cols = predictor_cols,
    cutoff         = cutoff
  )

  readr::write_csv(sel$cor_tidy, file.path(out_dir, paste0("corr_matrix", suffix, ".csv")))
  readr::write_csv(
    tibble::tibble(variable = sel$selected, status = "kept") |>
      bind_rows(tibble::tibble(variable = sel$dropped, status = "dropped")),
    file.path(out_dir, paste0("selected_vars", suffix, ".csv"))
  )
  p <- plot_corr_heatmap(sel$cor_tidy, sel$selected, cutoff = sel$cutoff)
  ggplot2::ggsave(file.path(out_dir, paste0("corr_heatmap", suffix, ".png")),
                  p, width = 9, height = 8, dpi = 150)

  message(sprintf("Seleccionadas (%d): %s",
                  length(sel$selected), paste(sel$selected, collapse = ", ")))
  message(sprintf("Descartadas (%d): %s\n",
                  length(sel$dropped), paste(sel$dropped, collapse = ", ")))
  invisible(sel)
}

predictors_minus_meta <- function(ds) {
  setdiff(names(ds), c("class", "decimalLongitude", "decimalLatitude"))
}


slug <- function(x) {
  x <- gsub("[^a-z0-9]+", "_", tolower(x))
  gsub("^_|_$", "", x)
}
REF_SPECIES <- trimws(Sys.getenv("SDM_SPECIES", "Coprinus comatus"))
ref_run_id  <- function(env_set) {
  sprintf("%s__bias-none__bp-random__bpn-fixed_10000__env-%s", slug(REF_SPECIES), env_set)
}
message("Especie de referencia para la selección: ", REF_SPECIES)


families <- tibble::tribble(
  ~env_set,             ~suffix,
  "bioclim",            "",
  "bioclim_veg",        "_veg",
  "bioclim_topo",       "_topo",
  "bioclim_veg_topo",   "_veg_topo",
  "bioclim_soil",       "_soil",
  "bioclim_veg_soil",   "_veg_soil",
  "bioclim_anthro",     "_anthro",
  "bioclim_veg_anthro", "_veg_anthro"
)

for (i in seq_len(nrow(families))) {
  run_selection(
    ref_run_id        = ref_run_id(families$env_set[i]),
    predictor_cols_fn = if (families$suffix[i] == "") {
      function(ds) grep("^wc2", names(ds), value = TRUE)
    } else {
      predictors_minus_meta
    },
    suffix            = families$suffix[i]
  )
}
