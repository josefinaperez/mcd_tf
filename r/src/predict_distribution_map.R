source("r/src/xai_predict.R")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(terra)
  library(sf)
  library(tidyterra)
  library(patchwork)
  library(maxnet)
})

BIOCLIM_DIR     <- "data/features/env_2.5m_ar/bioclim"
VEGETATION_DIR  <- "data/features/env_2.5m_ar/vegetation"
SOIL_DIR        <- "data/features/env_2.5m_ar/soil"
TOPOGRAPHY_DIR  <- "data/features/env_2.5m_ar/topography"
ANTHROPIC_DIR   <- "data/features/env_2.5m_ar/anthropic"
ARGENTINA_SHP   <- "data/shp/argentina/argentina.shp"

load_env_stack <- function(bioclim_dir     = BIOCLIM_DIR,
                           vegetation_dir  = VEGETATION_DIR,
                           soil_dir        = SOIL_DIR,
                           topography_dir  = TOPOGRAPHY_DIR,
                           anthropic_dir   = ANTHROPIC_DIR,
                           shp_path        = ARGENTINA_SHP) {
  tif_paths <- c(
    list.files(bioclim_dir,    pattern = "\\.tif$", full.names = TRUE),
    list.files(vegetation_dir, pattern = "\\.tif$", full.names = TRUE),
    list.files(soil_dir,       pattern = "\\.tif$", full.names = TRUE),
    list.files(topography_dir, pattern = "\\.tif$", full.names = TRUE),
    list.files(anthropic_dir,  pattern = "\\.tif$", full.names = TRUE)
  )
  if (length(tif_paths) == 0) {
    stop("load_env_stack: no .tif files in ", bioclim_dir, " / ",
         vegetation_dir, " / ", soil_dir, " / ", topography_dir, " / ",
         anthropic_dir)
  }

  env <- terra::rast(tif_paths)
  ar  <- sf::st_read(shp_path, quiet = TRUE) |> sf::st_union()
  ar_v <- terra::vect(ar)

  env |>
    terra::crop(ar_v) |>
    terra::mask(ar_v)
}

predict_suitability_raster <- function(model, env_stack) {
  pf <- make_predict_fn(model)
  predict_chunk <- function(model, data, ...) {
    pf(model, as.data.frame(data))
  }

  out <- terra::predict(
    object = env_stack,
    model  = model,
    fun    = predict_chunk,
    na.rm  = TRUE
  )
  names(out) <- "suitability"
  out
}

binarize_raster <- function(suit_r, threshold) {
  stopifnot(is.numeric(threshold), length(threshold) == 1L)
  out <- terra::classify(
    suit_r,
    rcl = matrix(c(-Inf, threshold,        0,
                   threshold,        Inf,  1),
                 ncol = 3, byrow = TRUE),
    include.lowest = FALSE,
    right = FALSE
  )
  names(out) <- "binary_presence"
  out
}

plot_map_panel <- function(suit_r, bin_r, run_id, threshold, occ_points) {
  stopifnot(
    inherits(suit_r, "SpatRaster"),
    inherits(bin_r,  "SpatRaster"),
    all(c("decimalLongitude", "decimalLatitude") %in% names(occ_points))
  )

  p_cont <- ggplot() +
    tidyterra::geom_spatraster(data = suit_r) +
    scale_fill_viridis_c(
      name   = "Idoneidad\n[0–1]",
      limits = c(0, 1),
      na.value = "transparent"
    ) +
    geom_point(
      data = occ_points,
      aes(x = decimalLongitude, y = decimalLatitude),
      colour = "white", fill = "#e31a1c",
      shape = 21, size = 1.2, stroke = 0.2, alpha = 0.9
    ) +
    coord_sf(crs = 4326) +
    labs(title = "Idoneidad ambiental (continua)") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "right")

  p_bin <- ggplot() +
    tidyterra::geom_spatraster(data = as.factor(bin_r)) +
    scale_fill_manual(
      name   = paste0("Presencia\n(τ* = ", sprintf("%.3f", threshold), ")"),
      values = c("0" = "#e5e5e5", "1" = "#2c7a3e"),
      labels = c("0" = "no apto", "1" = "apto"),
      na.value = "transparent"
    ) +
    geom_point(
      data = occ_points,
      aes(x = decimalLongitude, y = decimalLatitude),
      colour = "white", fill = "#e31a1c",
      shape = 21, size = 1.2, stroke = 0.2, alpha = 0.9
    ) +
    coord_sf(crs = 4326) +
    labs(title = "Presencia / no apto (binario)") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "right")

  (p_cont | p_bin) +
    patchwork::plot_annotation(
      title    = paste0("Distribución potencial — ", run_id),
      subtitle = "Predicción sobre Argentina (grilla 2.5 arc-min, EPSG:4326)"
    )
}

save_map_artifacts <- function(run_dir, suit_r, bin_r, fig) {
  dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

  terra::writeRaster(
    suit_r,
    file.path(run_dir, "suitability.tif"),
    overwrite = TRUE,
    gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")
  )
  terra::writeRaster(
    bin_r,
    file.path(run_dir, "binary_presence.tif"),
    overwrite = TRUE,
    datatype  = "INT1U",
    gdal      = c("COMPRESS=DEFLATE")
  )
  ggplot2::ggsave(
    filename = file.path(run_dir, "map_panel.png"),
    plot     = fig,
    width    = 14, height = 7, dpi = 110
  )

  invisible(run_dir)
}
