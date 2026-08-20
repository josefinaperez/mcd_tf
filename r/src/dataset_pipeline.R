source("r/src/download_gbif.R")
source("r/src/preprocessing.R")
source("r/src/grid_thinning.R")
source("r/src/build_parallel_sdm_datasets.R")

FORCE <- tolower(Sys.getenv("SDM_FORCE", "")) %in% c("1", "true", "t", "yes", "y")

for (d in c("data/ocurrences/raw",
            "data/ocurrences/processed",
            "data/outputs/sdm_parallel",
            "data/outputs/sdm_models")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

slug <- function(x) {
  x <- gsub("[^a-z0-9]+", "_", tolower(x))
  gsub("^_|_$", "", x)
}

species_csv <- function(scientific_name, dir) {
  file.path(dir, paste0("df_", slug(scientific_name), ".csv"))
}

species_config <- tibble::tribble(
  ~scientific_name,         ~min_year, ~max_uncertainty_km, ~match_field,
  "Coprinus comatus",             2010,                   5, "species"
)

raw_occ_dir       <- "data/ocurrences/raw"
processed_occ_dir <- "data/ocurrences/processed"
shp_path          <- "data/shp/argentina/argentina.shp"
tests_default     <- c("equal", "duplicates", "outliers", "zeros",
                       "institutions", "centroids", "capitals")

res <- download_gbif_fungi_species_batch(
  species_list = species_config$scientific_name,
  country_code = "AR",
  max_records  = 10000,
  out_dir      = raw_occ_dir,
  force        = FORCE
)

for (i in seq_len(nrow(species_config))) {
  sp <- species_config$scientific_name[i]
  pp_path <- species_csv(sp, processed_occ_dir)

  if (!FORCE && file.exists(pp_path)) {
    message("Skip preprocess (ya existe): ", pp_path)
    next
  }

  message("Preprocessing: ", sp)

  preprocess_dataset(
    df_path            = species_csv(sp, raw_occ_dir),
    preproc_path       = pp_path,
    min_year           = species_config$min_year[i],
    scientific_name    = sp,
    max_uncertainty_km = species_config$max_uncertainty_km[i],
    shp_path           = shp_path,
    tests              = tests_default,
    match_field        = species_config$match_field[i],
    eda_dir            = file.path("data/outputs/occ_eda", slug(sp))
  )
}

species_table <- tibble::tibble(
  species  = species_config$scientific_name,
  occ_file = paste0("df_", slug(species_config$scientific_name), ".csv")
)

bioclim_files    <- list.files("data/features/env_2.5m_ar/bioclim", pattern = "tif$", full.names = TRUE)
vegetation_files <- list.files("data/features/env_2.5m_ar/vegetation", pattern = "tif$", full.names = TRUE)
topo_files       <- list.files("data/features/env_2.5m_ar/topography", pattern = "tif$", full.names = TRUE)
soil_files       <- list.files("data/features/env_2.5m_ar/soil", pattern = "tif$", full.names = TRUE)
anthro_files     <- list.files("data/features/env_2.5m_ar/anthropic", pattern = "tif$", full.names = TRUE)

env_sets <- list(
  bioclim     = list(files = bioclim_files),
  bioclim_veg = list(files = c(bioclim_files, vegetation_files))
)
if (length(topo_files) > 0) {
  env_sets$bioclim_topo     <- list(files = c(bioclim_files, topo_files))
  env_sets$bioclim_veg_topo <- list(files = c(bioclim_files, vegetation_files, topo_files))
}
if (length(soil_files) > 0) {
  env_sets$bioclim_soil     <- list(files = c(bioclim_files, soil_files))
  env_sets$bioclim_veg_soil <- list(files = c(bioclim_files, vegetation_files, soil_files))
}
if (length(anthro_files) > 0) {
  env_sets$bioclim_anthro     <- list(files = c(bioclim_files, anthro_files))
  env_sets$bioclim_veg_anthro <- list(files = c(bioclim_files, vegetation_files, anthro_files))
}

bio_id <- function(x) sub("^.*?(bio_\\d+)$", "\\1", tools::file_path_sans_ext(basename(x)))

register_reduced_env_set <- function(name, selected_path, candidate_files) {
  if (!file.exists(selected_path)) return(invisible())
  selected <- readr::read_csv(selected_path, show_col_types = FALSE) |>
    dplyr::filter(status == "kept") |>
    dplyr::pull(variable)
  reduced <- candidate_files[bio_id(candidate_files) %in% bio_id(selected)]
  if (length(reduced) == length(selected)) {
    env_sets[[name]] <<- list(files = reduced)
    message(sprintf("env_sets: %s registrado con %d variables.", name, length(reduced)))
  } else {
    warning(basename(selected_path), " presente pero no coincide con los archivos. ",
            "Se omite ", name, ".")
  }
}

register_reduced_env_set(
  "bioclim_reduced",
  "data/outputs/env_selection/selected_vars.csv",
  bioclim_files
)
register_reduced_env_set(
  "bioclim_veg_reduced",
  "data/outputs/env_selection/selected_vars_veg.csv",
  c(bioclim_files, vegetation_files)
)
register_reduced_env_set(
  "bioclim_topo_reduced",
  "data/outputs/env_selection/selected_vars_topo.csv",
  c(bioclim_files, topo_files)
)
register_reduced_env_set(
  "bioclim_veg_topo_reduced",
  "data/outputs/env_selection/selected_vars_veg_topo.csv",
  c(bioclim_files, vegetation_files, topo_files)
)
register_reduced_env_set(
  "bioclim_soil_reduced",
  "data/outputs/env_selection/selected_vars_soil.csv",
  c(bioclim_files, soil_files)
)
register_reduced_env_set(
  "bioclim_veg_soil_reduced",
  "data/outputs/env_selection/selected_vars_veg_soil.csv",
  c(bioclim_files, vegetation_files, soil_files)
)
register_reduced_env_set(
  "bioclim_anthro_reduced",
  "data/outputs/env_selection/selected_vars_anthro.csv",
  c(bioclim_files, anthro_files)
)
register_reduced_env_set(
  "bioclim_veg_anthro_reduced",
  "data/outputs/env_selection/selected_vars_veg_anthro.csv",
  c(bioclim_files, vegetation_files, anthro_files)
)

full_families <- intersect(
  c("bioclim", "bioclim_veg", "bioclim_topo",
    "bioclim_veg_topo", "bioclim_soil", "bioclim_veg_soil",
    "bioclim_anthro", "bioclim_veg_anthro"),
  names(env_sets)
)
train_env_sets <- vapply(full_families, function(fam) {
  reduced <- paste0(fam, "_reduced")
  if (reduced %in% names(env_sets)) reduced else fam
}, character(1), USE.NAMES = FALSE)
message("env_sets a entrenar (#45): ", paste(train_env_sets, collapse = ", "))

fixed_bp_n <- 10000L

eco_env_sets <- train_env_sets[!grepl("anthro", train_env_sets)]
bias_weighted_env_sets <- if (length(anthro_files) > 0) eco_env_sets else character(0)

config_table <- make_config_table(
  species_table          = species_table,
  bp_methods             = c("random"),
  bp_n_strategies        = c("fixed", "match_presence"),
  fixed_bp_n             = fixed_bp_n,
  env_sets               = train_env_sets,
  grid_sizes_km          = c(5, 15, 30),
  bias_weighted_env_sets = bias_weighted_env_sets,
  spatially_constrained_env_sets = eco_env_sets,
  environmentally_dissimilar_env_sets = eco_env_sets,
  three_step_env_sets = eco_env_sets
)

manifest <- build_parallel_sdm_datasets(
  config_table = config_table,
  env_sets     = env_sets,
  occ_dir      = processed_occ_dir,
  out_dir      = "data/outputs/sdm_parallel",
  fixed_bp_n   = fixed_bp_n,
  cols_to_keep = NA,
  force        = FORCE
)

print(manifest)
