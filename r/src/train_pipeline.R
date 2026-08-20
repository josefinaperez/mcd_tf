source("r/src/train_models.R")
source("r/src/evaluate_model.R")
source("r/src/spatial_cv.R")
source("r/src/tune_models.R")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(purrr)
  library(ggplot2)
})

DATASETS_ROOT  <- "data/outputs/sdm_parallel"
MODELS_ROOT    <- "data/outputs/sdm_models"
ENV_DIR        <- "data/features/env_2.5m_ar/bioclim"
ARGENTINA_SHP  <- "data/shp/argentina/argentina.shp"

SEED           <- 42
P_TRAIN        <- 0.7
K_FOLDS        <- 5L
BLOCK_SIZE_CAP_KM <- 300L

CV_SCHEMES     <- c("spatial_block")
ALGOS          <- c("maxnet", "ranger", "xgboost")

ALGO_BP_STRATEGY <- c(
  maxnet  = "fixed",
  ranger  = "match_presence",
  xgboost = "match_presence"
)

FORCE <- tolower(Sys.getenv("SDM_FORCE", "")) %in% c("1", "true", "t", "yes", "y")

dir.create(MODELS_ROOT, recursive = TRUE, showWarnings = FALSE)

best_hp_path <- file.path(MODELS_ROOT, "best_hp.csv")
tuned_hp <- if (file.exists(best_hp_path)) {
  read_csv(best_hp_path, show_col_types = FALSE)
} else {
  message("Aviso: no se encontró best_hp.csv; se usan ALGO_DEFAULTS ",
          "(correr antes r/src/tune_pipeline.R para tunear, #8).")
  NULL
}

lookup_hp <- function(run_id, algo) {
  if (is.null(tuned_hp)) return(list())
  row <- dplyr::filter(tuned_hp, run_id == !!run_id, algorithm == !!algo)
  if (nrow(row) == 0) {
    message("  (sin HP tuneado para ", run_id, " / ", algo, "; ALGO_DEFAULTS)")
    return(list())
  }
  hp_row_to_list(row[1, , drop = FALSE])
}

datasets_manifest_path <- file.path(DATASETS_ROOT, "manifest.csv")
if (!file.exists(datasets_manifest_path)) {
  stop("No se encontró el manifest de datasets en ", datasets_manifest_path,
       ". Corré primero r/src/dataset_pipeline.R")
}

datasets_manifest <- read_csv(datasets_manifest_path, show_col_types = FALSE)

species_filter <- trimws(Sys.getenv("SDM_SPECIES", ""))
if (nzchar(species_filter)) {
  wanted <- trimws(strsplit(species_filter, ",")[[1]])
  datasets_manifest <- dplyr::filter(datasets_manifest,
                                     tolower(species) %in% tolower(wanted))
  message("Filtro SDM_SPECIES activo -> ", paste(wanted, collapse = ", "),
          " (", nrow(datasets_manifest), " datasets)")
  if (nrow(datasets_manifest) == 0) {
    stop("SDM_SPECIES no coincide con ninguna especie del manifest.")
  }
}

env_paths <- list.files(ENV_DIR, pattern = "\\.tif$", full.names = TRUE)
if (length(env_paths) == 0) {
  stop("No se encontraron rasters de BIO en ", ENV_DIR)
}

message("Calibrando tamaño de bloque por autocorrelación...")
block_calib <- calibrate_block_size(
  env_raster_paths = env_paths,
  argentina_shp    = ARGENTINA_SHP,
  size_cap_km      = BLOCK_SIZE_CAP_KM,
  seed             = SEED
)
BLOCK_SIZE_M <- block_calib$size_m
message(sprintf(
  "  autocor range (menor plausible): %.0f km  |  size efectivo: %.0f km  |  capped: %s",
  block_calib$autocor_range_m / 1000,
  BLOCK_SIZE_M / 1000,
  block_calib$capped
))

write_csv(block_calib$range_table, file.path(MODELS_ROOT, "autocor_range_table.csv"))
write_csv(
  tibble(
    size_m            = BLOCK_SIZE_M,
    autocor_range_m   = block_calib$autocor_range_m,
    size_cap_km       = BLOCK_SIZE_CAP_KM,
    capped            = block_calib$capped,
    k_folds           = K_FOLDS
  ),
  file.path(MODELS_ROOT, "spatial_cv_config.csv")
)

fold_cache <- new.env(parent = emptyenv())

failed_runs <- list()

get_folds <- function(run_id, dataset_path) {
  if (!is.null(fold_cache[[run_id]])) return(fold_cache[[run_id]])
  ds_df <- read_csv(dataset_path, show_col_types = FALSE)
  sb <- assign_spatial_folds(df = ds_df, size_m = BLOCK_SIZE_M,
                             k = K_FOLDS, seed = SEED)
  p <- plot_spatial_folds(sb$blocks, ds_df, sb$fold_id,
                          argentina_shp = ARGENTINA_SHP)
  fold_plot_dir <- file.path(MODELS_ROOT, run_id, "spatial_block")
  dir.create(fold_plot_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(fold_plot_dir, "blocks_map.png"), p,
         width = 7, height = 8, dpi = 110)
  fold_cache[[run_id]] <- sb$fold_id
  sb$fold_id
}

train_one <- function(i, cv_scheme, algo) {
  run_id       <- datasets_manifest$run_id[i]
  model_dir    <- file.path(MODELS_ROOT, run_id, cv_scheme, algo)

  if (!FORCE && model_artifacts_exist(model_dir)) {
    message("[", i, "/", nrow(datasets_manifest), "] ", run_id,
            "  (", cv_scheme, " / ", algo, ")  [skip: ya entrenado]")
    return(read_basic_metrics(model_dir))
  }

  dataset_path <- file.path(DATASETS_ROOT, run_id, "sdm_dataset_model_ready.csv")
  hp           <- lookup_hp(run_id, algo)

  message("[", i, "/", nrow(datasets_manifest), "] ", run_id,
          "  (", cv_scheme, " / ", algo, ")")

  tryCatch({
    if (cv_scheme == "spatial_block") {
      run_model_for_dataset(
        algo = algo, run_id = run_id, dataset_path = dataset_path,
        out_root = MODELS_ROOT, cv_scheme = "spatial_block",
        fold_id = get_folds(run_id, dataset_path), hp = hp
      )
    } else {
      run_model_for_dataset(
        algo = algo, run_id = run_id, dataset_path = dataset_path,
        out_root = MODELS_ROOT, cv_scheme = "holdout",
        p_train = P_TRAIN, seed = SEED, hp = hp
      )
    }
  }, error = function(e) {
    message("  [FALLO: fit inviable, se omite] ", conditionMessage(e))
    failed_runs[[length(failed_runs) + 1L]] <<- tibble(
      run_id = run_id, cv_scheme = cv_scheme, algorithm = algo,
      error = conditionMessage(e)
    )
    NULL
  })
}

train_grid <- tidyr::expand_grid(
  cv_scheme = CV_SCHEMES,
  algo      = ALGOS,
  i         = seq_len(nrow(datasets_manifest))
) |>
  mutate(bp_n_strategy = datasets_manifest$bp_n_strategy[i]) |>
  filter(bp_n_strategy == ALGO_BP_STRATEGY[algo]) |>
  select(-bp_n_strategy)

message(sprintf("Entrenando %d pares (run × algo) tras el pareo algo→background (#46):",
                nrow(train_grid)))
train_grid |>
  count(algo, name = "n_runs") |>
  purrr::pwalk(function(algo, n_runs)
    message(sprintf("  %-8s %s -> %d runs", algo, ALGO_BP_STRATEGY[[algo]], n_runs)))

basic_metrics_per_run <- purrr::pmap_dfr(
  train_grid,
  function(cv_scheme, algo, i) train_one(i, cv_scheme, algo)
)

if (length(failed_runs) > 0) {
  failed_df <- dplyr::bind_rows(failed_runs)
  write_csv(failed_df, file.path(MODELS_ROOT, "failed_runs.csv"))
  message(sprintf("\n%d (run × algo) inviables, registrados en failed_runs.csv:",
                  nrow(failed_df)))
  purrr::walk2(failed_df$run_id, failed_df$algorithm,
               ~ message("  - ", .x, " / ", .y))
}

dual_metrics <- basic_metrics_per_run |>
  select(run_id, cv_scheme, algorithm) |>
  mutate(
    model_dir = file.path(MODELS_ROOT, run_id, cv_scheme, algorithm),
    dual = purrr::map(model_dir, evaluate_run_dir)
  ) |>
  tidyr::unnest(dual)

metrics_per_run <- basic_metrics_per_run |>
  left_join(dual_metrics, by = c("run_id", "cv_scheme", "algorithm"))

purrr::walk(seq_len(nrow(metrics_per_run)), function(i) {
  row <- metrics_per_run[i, , drop = FALSE]
  write_csv(row, file.path(row$model_dir, "metrics.csv"))
})

models_manifest <- datasets_manifest |>
  inner_join(metrics_per_run, by = "run_id")

write_csv(models_manifest, file.path(MODELS_ROOT, "manifest.csv"))

ENV_SET_ORDER <- c(
  "bioclim",          "bioclim_reduced",
  "bioclim_veg",      "bioclim_veg_reduced",
  "bioclim_topo",     "bioclim_topo_reduced",
  "bioclim_soil",     "bioclim_soil_reduced",
  "bioclim_veg_topo", "bioclim_veg_topo_reduced",
  "bioclim_veg_soil", "bioclim_veg_soil_reduced"
)

summary_table <- models_manifest |>
  mutate(
    env_set    = factor(env_set, levels = intersect(ENV_SET_ORDER, unique(env_set))),
    bias_label = if_else(bias_method == "none",
                         "sin corrección",
                         paste0("grid ", bias_param, "km")),
    bp_label   = if_else(bp_n_strategy == "fixed",
                         paste0("BG = ", bp_n),
                         "BG = n presencias"),
    bp_group   = case_when(
      bp_method %in% c("random", "spatially_constrained",
                       "environmentally_dissimilar", "three_step") ~ "uniform",
      bp_method == "bias_weighted"                                 ~ "target_group",
      TRUE                                                         ~ NA_character_
    )
  ) |>
  select(run_id, cv_scheme, algorithm, species, env_set, bias_label,
         bp_method, bp_group, bp_label,
         n_train_pres, n_test_pres, n_train_bg, n_test_bg,
         auc_test, threshold_max_tss, sensitivity, specificity,
         tss, fnr, boyce, train_secs) |>
  arrange(cv_scheme, algorithm, desc(tss))

if (any(is.na(summary_table$bp_group))) {
  stop("bp_method sin bp_group asignado: ",
       paste(unique(summary_table$bp_method[is.na(summary_table$bp_group)]),
             collapse = ", "),
       ". Actualizar el mapeo bp_group en train_pipeline.R.")
}

write_csv(summary_table, file.path(MODELS_ROOT, "summary_table.csv"))

auc_plot <- summary_table |>
  ggplot(aes(x = env_set, y = auc_test, fill = algorithm)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
  facet_grid(bias_label ~ bp_label) +
  labs(x = "Conjunto de predictores (env_set)",
       y = "AUC (test)",
       fill = "Algoritmo",
       title = "AUC por env_set — sesgo × background",
       subtitle = "Facet: corrección de sesgo (filas) × background (columnas)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(MODELS_ROOT, "auc_comparison.png"),
       auc_plot, width = 14, height = 8, dpi = 120)

dual_plot <- summary_table |>
  ggplot(aes(x = fnr, y = tss, color = env_set, shape = algorithm)) +
  geom_point(size = 3, alpha = 0.85) +
  facet_wrap(~ bias_label) +
  scale_color_brewer(palette = "Paired", drop = FALSE) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "FNR  (menor es mejor)",
       y = "TSS  (mayor es mejor)",
       color = "env_set",
       shape = "Algoritmo",
       title = "TSS vs FNR — por env_set y algoritmo",
       subtitle = "Cuadrante sup-izq: consistente y discriminatorio · facet por corrección de sesgo") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right")

ggsave(file.path(MODELS_ROOT, "dual_metrics_comparison.png"),
       dual_plot, width = 13, height = 6, dpi = 120)

rank_compare <- summary_table |>
  group_by(cv_scheme, algorithm) |>
  mutate(rank_tss = rank(-tss, ties.method = "min")) |>
  ungroup() |>
  select(run_id, cv_scheme, algorithm, env_set, rank_tss, tss, fnr, boyce) |>
  arrange(cv_scheme, algorithm, rank_tss)

write_csv(rank_compare, file.path(MODELS_ROOT, "rank_compare_spatial_block.csv"))

message("OK. Outputs en: ", MODELS_ROOT)
print(summary_table)
print(rank_compare)
