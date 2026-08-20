suppressMessages({library(dplyr); library(readr); library(tibble); library(tidyr); library(ggplot2)})
source("r/src/select_env_vars.R")
OUT <- "docs/informe/figuras"
clean <- function(v) sub("^wc2\\.1_2\\.5m_", "", v)

ct <- read_csv("data/outputs/env_selection/corr_matrix.csv", show_col_types = FALSE)
ct$var_i <- clean(ct$var_i); ct$var_j <- clean(ct$var_j)
lev <- paste0("bio_", sort(unique(as.integer(sub("bio_", "", ct$var_i)))))
ct <- ct |>
  mutate(var_i = factor(var_i, levels = lev), var_j = factor(var_j, levels = lev)) |>
  arrange(var_i, var_j) |>
  mutate(var_i = as.character(var_i), var_j = as.character(var_j))

sv <- read_csv("data/outputs/env_selection/selected_vars.csv", show_col_types = FALSE)
selected <- clean(sv$variable[sv$status == "kept"])

p <- plot_corr_heatmap(ct, selected, cutoff = 0.7)
ggsave(file.path(OUT, "fig_3-2_corr_bioclim.png"), p, width = 9, height = 8, dpi = 150, bg = "white")
cat("OK corr bioclim ->", length(selected), "conservadas\n")
