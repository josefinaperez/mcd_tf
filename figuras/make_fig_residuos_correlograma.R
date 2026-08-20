suppressPackageStartupMessages({
  library(ggplot2); library(dplyr)
})

out  <- "docs/informe/figuras/fig_5-14_residuos_correlograma.png"
base <- "data/outputs/sdm_residuals"

read_corr <- function(run_dir, algo, modelo) {
  read.csv(file.path(base, run_dir, "spatial_block", algo, "correlogram.csv")) |>
    filter(!is.na(moran_i)) |>
    mutate(dist_km = dist_mid / 1000, modelo = modelo)
}

corr <- bind_rows(
  read_corr("coprinus_comatus__bias-none__bp-bias_weighted__bpn-match_presence__env-bioclim_reduced",
            "ranger", "Corregido (target-group)"),
  read_corr("coprinus_comatus__bias-none__bp-spatially_constrained__bpn-fixed_10000__env-bioclim_topo_reduced",
            "maxnet", "Uniforme")
)

cols <- c("Corregido (target-group)" = "#2166AC", "Uniforme" = "#B2182B")

p <- ggplot(corr, aes(x = dist_km, y = moran_i, color = modelo)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.4) +
  scale_color_manual(values = cols, name = NULL) +
  scale_y_continuous(labels = scales::label_number(decimal.mark = ",")) +
  labs(x = "Distancia (km)", y = "Índice de Moran") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank())

ggsave(out, p, width = 8, height = 5.5, dpi = 200, bg = "white")
cat("written:", out, "\n")
