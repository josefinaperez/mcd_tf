suppressPackageStartupMessages({
  library(ggplot2); library(terra); library(sf)
  library(tidyterra); library(patchwork)
})

out  <- "docs/informe/figuras/fig_5-9_ensemble.png"
base <- "data/outputs/sdm_ensemble"
corr <- file.path(base, "coprinus_comatus__bias-none__bp-bias_weighted__bpn-match_presence__env-bioclim_reduced/spatial_block/ranger")
unif <- file.path(base, "coprinus_comatus__bias-none__bp-spatially_constrained__bpn-fixed_10000__env-bioclim_topo_reduced/spatial_block/maxnet")

ld <- function(p) { r <- terra::rast(p); names(r) <- "v"; r }
sd_corr <- ld(file.path(corr, "suitability_sd.tif"))
sd_unif <- ld(file.path(unif, "suitability_sd.tif"))
ar <- sf::st_read("data/shp/argentina/argentina.shp", quiet = TRUE)

sd_max <- max(as.numeric(terra::global(sd_corr, "max", na.rm = TRUE)),
              as.numeric(terra::global(sd_unif, "max", na.rm = TRUE)))

psd <- function(r, titulo) ggplot() +
  geom_spatraster(data = r) +
  geom_sf(data = ar, fill = NA, color = "grey30", linewidth = 0.25) +
  scale_fill_viridis_c(option = "magma", na.value = "transparent",
                       limits = c(0, sd_max), name = "Desvío\nestándar",
                       labels = scales::label_number(decimal.mark = ",")) +
  coord_sf(expand = FALSE) + labs(title = titulo) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_blank(),
        panel.grid = element_line(color = "grey92", linewidth = 0.2))

p <- (psd(sd_corr, "Corregido (target-group)") + psd(sd_unif, "Uniforme")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave(out, p, width = 10, height = 7, dpi = 200, bg = "white")
cat("written:", out, "\n")
