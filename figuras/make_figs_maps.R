suppressMessages({library(sf); library(ggplot2)})
OUT <- "docs/informe/figuras"
ar <- st_read("data/shp/argentina/argentina.shp", quiet = TRUE)
ar <- st_transform(ar, 4326); ar <- st_union(ar)
base_map <- function() geom_sf(data = ar, fill = "grey96", color = "grey65", linewidth = 0.3)

occ <- read.csv("data/ocurrences/processed/df_coprinus_comatus.csv", stringsAsFactors = FALSE)
po  <- st_as_sf(occ, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

p <- ggplot() + base_map() +
  geom_sf(data = po, color = "#C44E52", size = 0.7, alpha = 0.55) +
  theme_void(base_size = 12)
ggsave(file.path(OUT, "fig_5-2_presencias.png"), p, width = 5.2, height = 6.5, dpi = 150, bg = "white")

pr <- read.csv("data/outputs/sdm_models/coprinus_comatus__bias-none__bp-spatially_constrained__bpn-fixed_10000__env-bioclim_topo_reduced/spatial_block/maxnet/predictions_test.csv", stringsAsFactors = FALSE)
prs <- st_as_sf(pr, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
prs$Fold <- factor(prs$fold_id)
p <- ggplot() + base_map() +
  geom_sf(data = prs, aes(color = Fold), size = 0.35, alpha = 0.55) +
  scale_color_brewer(palette = "Set2") +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  theme_void(base_size = 12)
ggsave(file.path(OUT, "fig_4-4_bloques_folds.png"), p, width = 5.8, height = 6.5, dpi = 150, bg = "white")

strat <- c(random = "Aleatorio", spatially_constrained = "Esp. restringido",
           environmentally_dissimilar = "Amb. disímil", three_step = "Tres etapas",
           bias_weighted = "Target-group")
runs <- setNames(sprintf("coprinus_comatus__bias-none__bp-%s__bpn-match_presence__env-bioclim_reduced",
                         names(strat)), names(strat))
bg <- do.call(rbind, lapply(names(runs), function(k) {
  f <- file.path("data/outputs/sdm_parallel", runs[k], "background_points.csv")
  if (!file.exists(f)) { message("falta: ", f); return(NULL) }
  d <- read.csv(f, stringsAsFactors = FALSE)
  lon <- intersect(c("decimalLongitude", "x", "lon", "longitude"), names(d))[1]
  lat <- intersect(c("decimalLatitude", "y", "lat", "latitude"), names(d))[1]
  data.frame(lon = d[[lon]], lat = d[[lat]], Estrategia = strat[k])
}))
bg$Estrategia <- factor(bg$Estrategia, levels = strat)
bgsf <- st_as_sf(bg, coords = c("lon", "lat"), crs = 4326)
p <- ggplot() + base_map() +
  geom_sf(data = bgsf, color = "#4C72B0", size = 0.4, alpha = 0.6) +
  geom_sf(data = po, color = "#C44E52", size = 0.22, alpha = 0.7) +
  facet_wrap(~Estrategia, nrow = 1) +
  theme_void(base_size = 11) + theme(strip.text = element_text(size = 10.5, face = "bold"))
ggsave(file.path(OUT, "fig_4-1_presencias_vs_fondo.png"), p, width = 12.5, height = 3.8, dpi = 150, bg = "white")

cat("OK mapas:\n"); print(list.files(OUT, pattern = "png$"))
