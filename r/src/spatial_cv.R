suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(blockCV)
  library(dplyr)
  library(tibble)
})

AEA_ARGENTINA <- paste0(
  "+proj=aea +lat_1=-5 +lat_2=-42 +lat_0=-32 +lon_0=-60 ",
  "+datum=WGS84 +units=m +no_defs"
)

calibrate_block_size <- function(env_raster_paths,
                                 argentina_shp  = "data/shp/argentina/argentina.shp",
                                 num_sample     = 1000L,
                                 aggregate_fact = 10L,
                                 size_cap_km    = 300L,
                                 seed           = 42L) {
  set.seed(seed)

  r <- terra::rast(env_raster_paths)

  arg <- sf::st_read(argentina_shp, quiet = TRUE)
  arg_bbox <- sf::st_bbox(arg)
  r <- terra::crop(r, terra::ext(arg_bbox["xmin"], arg_bbox["xmax"],
                                 arg_bbox["ymin"], arg_bbox["ymax"]))

  if (aggregate_fact > 1L) {
    r <- terra::aggregate(r, fact = aggregate_fact, fun = "mean", na.rm = TRUE)
  }

  ac <- blockCV::cv_spatial_autocor(
    r          = r,
    num_sample = num_sample,
    plot       = FALSE,
    progress   = FALSE
  )

  range_table <- tibble::as_tibble(ac$range_table) |>
    dplyr::arrange(range)

  plausible <- range_table$range[
    range_table$range > 50e3 & range_table$range < 5e6
  ]
  autocor_range_m <- if (length(plausible) > 0L) {
    min(plausible)
  } else {
    as.numeric(ac$range)
  }

  size_cap_m <- size_cap_km * 1000
  size_m     <- min(autocor_range_m, size_cap_m)

  list(
    size_m          = size_m,
    autocor_range_m = autocor_range_m,
    range_table     = range_table,
    capped          = autocor_range_m > size_cap_m
  )
}

assign_spatial_folds <- function(df,
                                 size_m,
                                 k         = 5L,
                                 seed      = 42L,
                                 iteration = 50L) {
  stopifnot(all(c("decimalLongitude", "decimalLatitude", "class") %in% names(df)))

  points_sf <- sf::st_as_sf(
    df |> mutate(.row_id = seq_len(n())),
    coords = c("decimalLongitude", "decimalLatitude"),
    crs    = 4326,
    remove = FALSE
  )

  set.seed(seed)

  sb <- blockCV::cv_spatial(
    x          = points_sf,
    column     = "class",
    k          = k,
    size       = size_m,
    hexagon    = FALSE,
    selection  = "random",
    iteration  = iteration,
    seed       = seed,
    biomod2    = FALSE,
    progress   = FALSE,
    report     = FALSE,
    plot       = FALSE
  )

  list(
    fold_id = as.integer(sb$folds_ids),
    blocks  = sb$blocks,
    size_m  = size_m,
    k       = as.integer(k)
  )
}

plot_spatial_folds <- function(blocks,
                               df,
                               fold_id,
                               argentina_shp = "data/shp/argentina/argentina.shp") {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(sf)
  })

  arg <- sf::st_read(argentina_shp, quiet = TRUE) |>
    sf::st_transform(sf::st_crs(blocks))

  pres <- df |>
    mutate(fold_id = factor(fold_id)) |>
    filter(class == 1L) |>
    sf::st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) |>
    sf::st_transform(sf::st_crs(blocks))

  blocks_plot <- blocks |>
    mutate(fold_id = factor(folds))

  ggplot() +
    geom_sf(data = arg, fill = "grey95", color = "grey60", linewidth = 0.2) +
    geom_sf(data = blocks_plot, aes(fill = fold_id),
            color = "white", linewidth = 0.1, alpha = 0.55) +
    geom_sf(data = pres, aes(color = fold_id), size = 0.7, alpha = 0.85) +
    scale_fill_brewer(palette = "Set2", name = "Fold (bloque)") +
    scale_color_brewer(palette = "Set2", name = "Fold (presencia)") +
    labs(title = "Spatial-block CV: bloques y presencias por fold",
         subtitle = "Equal-area Argentina (AEA)") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom")
}
