suppressPackageStartupMessages({
  library(terra)
  library(sf)
})
source("r/src/env_layers.R")

SHP_PATH    <- "data/shp/argentina/argentina.shp"
BIO_RAW_DIR <- "data/features/worldclim/wc2.1_2.5m_bio"
WC_DIR      <- "data/features/vegetation_raw/worldcover"
NDVI_DIR    <- "data/features/vegetation_raw/modis_ndvi"
CANOPY_PATH <- "data/features/vegetation_raw/inta_forest/canopy_height.tif"
OUT_BIO     <- "data/features/env_2.5m_ar/bioclim"
OUT_VEG     <- "data/features/env_2.5m_ar/vegetation"
TOPO_RAW_DIR <- "data/features/topography_raw"
TOPO_VARS    <- c("cti", "slope", "tpi", "tri")
OUT_TOPO     <- "data/features/env_2.5m_ar/topography"
SOIL_RAW_DIR <- "data/features/soil_raw"
SOIL_VARS    <- c("phh2o", "soc", "sand", "silt", "clay", "cec", "bdod")
OUT_SOIL     <- "data/features/env_2.5m_ar/soil"
ANTHRO_RAW_DIR <- "data/features/anthropic_raw"
ANTHRO_VARS    <- c("travel_time", "human_modification")
OUT_ANTHRO     <- "data/features/env_2.5m_ar/anthropic"

build_reference_grid <- function() {
  dir.create(OUT_BIO, recursive = TRUE, showWarnings = FALSE)
  ar <- terra::vect(SHP_PATH)
  bio_raw <- terra::rast(list.files(BIO_RAW_DIR, pattern = "tif$", full.names = TRUE))
  bio_ar <- crop_mask_to_region(bio_raw, ar)
  terra::writeRaster(bio_ar, file.path(OUT_BIO, paste0(names(bio_ar), ".tif")),
                     overwrite = TRUE)
  message(sprintf("grilla de referencia: %d capas escritas en %s", terra::nlyr(bio_ar), OUT_BIO))
  bio_ar[[1]]
}

build_vegetation_layers <- function(template) {
  dir.create(OUT_VEG, recursive = TRUE, showWarnings = FALSE)
  ar <- terra::vect(SHP_PATH)

  wc_vrt_path  <- tempfile(fileext = ".vrt")
  wc_down_path <- tempfile(fileext = ".tif")
  terra::vrt(list.files(WC_DIR, pattern = "tif$", full.names = TRUE),
             filename = wc_vrt_path, overwrite = TRUE)
  sf::gdal_utils("warp", source = wc_vrt_path, destination = wc_down_path,
                 options = c("-tr", "0.0025", "0.0025", "-r", "near",
                             "-ot", "Byte", "-co", "COMPRESS=LZW"))
  tree_pct <- crop_mask_to_region(
    cover_fraction(terra::rast(wc_down_path), target_class = 10, template = template), ar)
  names(tree_pct) <- "tree_cover_pct"
  terra::writeRaster(tree_pct, file.path(OUT_VEG, "tree_cover_pct.tif"), overwrite = TRUE)

  ndvi_stack <- terra::rast(list.files(NDVI_DIR, pattern = "tif$", full.names = TRUE))
  ndvi_mean <- crop_mask_to_region(align_to_template(temporal_mean(ndvi_stack), template), ar)
  ndvi_seas <- crop_mask_to_region(align_to_template(temporal_amplitude(ndvi_stack), template), ar)
  names(ndvi_mean) <- "ndvi_mean"; names(ndvi_seas) <- "ndvi_seasonality"
  terra::writeRaster(ndvi_mean, file.path(OUT_VEG, "ndvi_mean.tif"), overwrite = TRUE)
  terra::writeRaster(ndvi_seas, file.path(OUT_VEG, "ndvi_seasonality.tif"), overwrite = TRUE)

  canopy_down_path <- tempfile(fileext = ".tif")
  sf::gdal_utils("warp", source = CANOPY_PATH, destination = canopy_down_path,
                 options = c("-tr", "0.0025", "0.0025", "-r", "average",
                             "-co", "COMPRESS=LZW"))
  canopy <- crop_mask_to_region(
    fill_na(align_to_template(terra::rast(canopy_down_path), template), 0), ar)
  names(canopy) <- "canopy_height"
  terra::writeRaster(canopy, file.path(OUT_VEG, "canopy_height.tif"), overwrite = TRUE)

  message("capas de vegetación: tree_cover_pct, ndvi_mean, ndvi_seasonality, canopy_height escritas")
}

build_aggregated_layers <- function(raw_dir, vars, out_dir, template, ar) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (v in vars) {
    tiles <- list.files(file.path(raw_dir, v), pattern = "tif$", full.names = TRUE)
    vrt_path  <- tempfile(fileext = ".vrt")
    down_path <- tempfile(fileext = ".tif")
    terra::vrt(tiles, filename = vrt_path, overwrite = TRUE)
    sf::gdal_utils("warp", source = vrt_path, destination = down_path,
                   options = c("-tr", "0.0025", "0.0025", "-r", "average",
                               "-co", "COMPRESS=LZW"))
    layer <- crop_mask_to_region(
      align_to_template(terra::rast(down_path), template), ar)
    names(layer) <- v
    terra::writeRaster(layer, file.path(out_dir, paste0(v, ".tif")), overwrite = TRUE)
  }
}

build_topography_layers <- function(template) {
  ar <- terra::vect(SHP_PATH)
  build_aggregated_layers(TOPO_RAW_DIR, TOPO_VARS, OUT_TOPO, template, ar)
  message("capas topográficas: ", paste(TOPO_VARS, collapse = ", "), " escritas")
}

build_soil_layers <- function(template) {
  ar <- terra::vect(SHP_PATH)
  build_aggregated_layers(SOIL_RAW_DIR, SOIL_VARS, OUT_SOIL, template, ar)
  message("capas de suelo: ", paste(SOIL_VARS, collapse = ", "), " escritas")
}

build_anthropic_layers <- function(template) {
  ar <- terra::vect(SHP_PATH)
  build_aggregated_layers(ANTHRO_RAW_DIR, ANTHRO_VARS, OUT_ANTHRO, template, ar)
  message("capas antrópicas: ", paste(ANTHRO_VARS, collapse = ", "), " escritas")
}

template <- build_reference_grid()

veg_ready <- length(list.files(WC_DIR, pattern = "tif$")) > 0 &&
             length(list.files(NDVI_DIR, pattern = "tif$")) > 0 &&
             file.exists(CANOPY_PATH)

if (veg_ready) {
  build_vegetation_layers(template)
  message("prepare_env_layers: grilla + vegetación OK")
} else {
  message("prepare_env_layers: grilla OK. Vegetación OMITIDA (faltan insumos: ",
          paste(c(if (!length(list.files(WC_DIR, pattern = "tif$"))) "worldcover",
                  if (!length(list.files(NDVI_DIR, pattern = "tif$"))) "modis_ndvi",
                  if (!file.exists(CANOPY_PATH)) "canopy_height"), collapse = ", "),
          "). Re-correr cuando estén.")
}

topo_ready <- all(vapply(TOPO_VARS, function(v)
  length(list.files(file.path(TOPO_RAW_DIR, v), pattern = "tif$")) > 0, logical(1)))

if (topo_ready) {
  build_topography_layers(template)
  message("prepare_env_layers: topografía OK")
} else {
  faltan <- TOPO_VARS[!vapply(TOPO_VARS, function(v)
    length(list.files(file.path(TOPO_RAW_DIR, v), pattern = "tif$")) > 0, logical(1))]
  message("prepare_env_layers: topografía OMITIDA (faltan insumos: ",
          paste(faltan, collapse = ", "), "). Re-correr cuando estén.")
}

soil_ready <- all(vapply(SOIL_VARS, function(v)
  length(list.files(file.path(SOIL_RAW_DIR, v), pattern = "tif$")) > 0, logical(1)))

if (soil_ready) {
  build_soil_layers(template)
  message("prepare_env_layers: suelo OK")
} else {
  faltan <- SOIL_VARS[!vapply(SOIL_VARS, function(v)
    length(list.files(file.path(SOIL_RAW_DIR, v), pattern = "tif$")) > 0, logical(1))]
  message("prepare_env_layers: suelo OMITIDO (faltan insumos: ",
          paste(faltan, collapse = ", "), "). Re-correr cuando estén.")
}

anthro_ready <- all(vapply(ANTHRO_VARS, function(v)
  length(list.files(file.path(ANTHRO_RAW_DIR, v), pattern = "tif$")) > 0, logical(1)))

if (anthro_ready) {
  build_anthropic_layers(template)
  message("prepare_env_layers: antropización OK")
} else {
  faltan <- ANTHRO_VARS[!vapply(ANTHRO_VARS, function(v)
    length(list.files(file.path(ANTHRO_RAW_DIR, v), pattern = "tif$")) > 0, logical(1))]
  message("prepare_env_layers: antropización OMITIDA (faltan insumos: ",
          paste(faltan, collapse = ", "), "). Re-correr cuando estén.")
}
