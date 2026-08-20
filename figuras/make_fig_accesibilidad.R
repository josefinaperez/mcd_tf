suppressPackageStartupMessages({
  library(ggplot2); library(terra); library(sf)
  library(tidyterra); library(readr); library(dplyr)
})

out <- "docs/informe/figuras/fig_5-2_accesibilidad.png"

tt  <- terra::rast("data/features/env_2.5m_ar/anthropic/travel_time.tif")
ar  <- sf::st_read("data/shp/argentina/argentina.shp", quiet = TRUE)
occ <- readr::read_csv("data/ocurrences/processed/df_coprinus_comatus.csv",
                       show_col_types = FALSE) |>
  dplyr::select(lon = decimalLongitude, lat = decimalLatitude) |>
  dplyr::filter(!is.na(lon), !is.na(lat))

qcap <- as.numeric(terra::global(tt, fun = function(x) quantile(x, 0.97, na.rm = TRUE)))
tt_c <- terra::clamp(tt, upper = qcap, values = TRUE)

p <- ggplot() +
  geom_spatraster(data = tt_c) +
  geom_sf(data = ar, fill = NA, color = "grey25", linewidth = 0.3) +
  geom_point(data = occ, aes(lon, lat),
             color = "#d7301f", size = 0.6, alpha = 0.75) +
  scale_fill_viridis_c(option = "mako", direction = -1, na.value = "transparent",
                       name = "Tiempo de viaje\na la ciudad (min)") +
  coord_sf(expand = FALSE) +
  theme_minimal(base_size = 12) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "right",
        panel.grid = element_line(color = "grey92", linewidth = 0.2))

ggsave(out, p, width = 7, height = 8.2, dpi = 200, bg = "white")
cat("written:", out, "\n")
