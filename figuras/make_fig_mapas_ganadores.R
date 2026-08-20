suppressPackageStartupMessages({
  library(ggplot2); library(terra); library(sf)
  library(tidyterra); library(patchwork)
})

out <- "docs/informe/figuras/fig_5-8_mapas_ganadores.png"
base <- "data/outputs/sdm_maps"

r_corr <- terra::rast(file.path(base,
  "coprinus_comatus__bias-none__bp-bias_weighted__bpn-match_presence__env-bioclim_reduced",
  "spatial_block/ranger/suitability.tif"))
r_unif <- terra::rast(file.path(base,
  "coprinus_comatus__bias-none__bp-spatially_constrained__bpn-fixed_10000__env-bioclim_topo_reduced",
  "spatial_block/maxnet/suitability.tif"))
ar <- sf::st_read("data/shp/argentina/argentina.shp", quiet = TRUE)

occ <- read.csv(file.path(
  "data/outputs/sdm_parallel",
  "coprinus_comatus__bias-none__bp-bias_weighted__bpn-match_presence__env-bioclim_reduced",
  "occ_processed.csv"))
occ_sf <- sf::st_as_sf(occ, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

names(r_corr) <- "idoneidad"; names(r_unif) <- "idoneidad"

panel <- function(r, titulo) {
  ggplot() +
    geom_spatraster(data = r) +
    geom_sf(data = ar, fill = NA, color = "grey30", linewidth = 0.25) +
    geom_sf(data = occ_sf, color = "red", size = 0.35, alpha = 0.5) +
    scale_fill_viridis_c(option = "viridis", na.value = "transparent",
                         limits = c(0, 1), name = "Idoneidad",
                         labels = scales::label_number(decimal.mark = ",")) +
    coord_sf(expand = FALSE) +
    labs(title = titulo) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.title = element_blank(),
          panel.grid = element_line(color = "grey92", linewidth = 0.2))
}

p <- (panel(r_corr, "Corregido (target-group)") + panel(r_unif, "Uniforme")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave(out, p, width = 10, height = 7, dpi = 200, bg = "white")
cat("written:", out, "\n")
