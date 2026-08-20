suppressPackageStartupMessages({
  library(ggplot2); library(sf); library(dplyr); library(patchwork)
})

out  <- "docs/informe/figuras/fig_5-13_residuos_mapa.png"
base <- "data/outputs/sdm_models"

preds_corr <- read.csv(file.path(base,
  "coprinus_comatus__bias-none__bp-bias_weighted__bpn-match_presence__env-bioclim_reduced",
  "spatial_block/ranger/predictions_test.csv"))
preds_unif <- read.csv(file.path(base,
  "coprinus_comatus__bias-none__bp-spatially_constrained__bpn-fixed_10000__env-bioclim_topo_reduced",
  "spatial_block/maxnet/predictions_test.csv"))

ar <- sf::st_read("data/shp/argentina/argentina.shp", quiet = TRUE) |>
  sf::st_union() |> sf::st_sf()

prep <- function(p) {
  p$residual <- p$class - p$score
  sf::st_as_sf(p, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
}
pc <- prep(preds_corr); pu <- prep(preds_unif)
lim <- max(abs(c(pc$residual, pu$residual)), na.rm = TRUE)  # escala compartida

panel <- function(pts, titulo) {
  ggplot() +
    geom_sf(data = ar, fill = "grey95", color = "grey60", linewidth = 0.2) +
    geom_sf(data = pts, aes(color = residual), size = 1.0, alpha = 0.8) +
    scale_color_gradient2(low = "#2166AC", mid = "grey85", high = "#B2182B",
                          midpoint = 0, limits = c(-lim, lim),
                          name = "Residuo\n(clase - idoneidad)",
                          labels = scales::label_number(decimal.mark = ",")) +
    coord_sf(expand = FALSE) +
    labs(title = titulo) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.title = element_blank(),
          panel.grid = element_line(color = "grey92", linewidth = 0.2))
}

p <- (panel(pc, "Corregido (target-group)") + panel(pu, "Uniforme")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave(out, p, width = 10, height = 7, dpi = 200, bg = "white")
cat("written:", out, "\n")
