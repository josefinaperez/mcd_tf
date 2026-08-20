suppressMessages({library(ggplot2); library(sf)})
OUT <- "docs/informe/figuras"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_minimal(base_size = 13))
dc <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
lab_coma <- scales::label_number(decimal.mark = ","
save_fig <- function(p, name, w = 7, h = 4.5)
  ggsave(file.path(OUT, name), p, width = w, height = h, dpi = 150, bg = "white")

mm  <- read.csv("data/outputs/sdm_models/manifest.csv", stringsAsFactors = FALSE)
cop <- mm[mm$species == "Coprinus comatus", ]

env_lbl <- c(bioclim_reduced = "Clima", bioclim_veg_reduced = "Clima+veg",
             bioclim_topo_reduced = "Clima+topo", bioclim_veg_topo_reduced = "Clima+veg+topo",
             bioclim_soil_reduced = "Clima+suelo", bioclim_veg_soil_reduced = "Clima+veg+suelo",
             bioclim_anthro_reduced = "Clima+antrop", bioclim_veg_anthro_reduced = "Clima+veg+antrop")
bp_lbl  <- c(random = "Aleatorio", spatially_constrained = "Esp. restringido",
             environmentally_dissimilar = "Amb. disímil", three_step = "Tres etapas",
             bias_weighted = "Target-group")

fn <- read.csv("data/outputs/occ_eda/coprinus_comatus/cleaning_funnel.csv", stringsAsFactors = FALSE)
keep <- fn[fn$n_removed > 0 | fn$stage %in% c("no_coords", "coordinate_cleaner"), ]
lab <- c(no_coords = "Descargados", year = "Fecha <2010", outside_argentina = "Fuera de Argentina",
         coord_uncertainty = "Incert. >5 km", coordinate_cleaner = "CoordinateCleaner")
keep$lbl <- factor(lab[keep$stage], levels = lab[keep$stage])
keep$rem <- ifelse(keep$n_removed > 0, paste0("−", keep$n_removed), "")
p <- ggplot(keep, aes(lbl, n_out)) +
  geom_col(fill = "#4C72B0", width = 0.7) +
  geom_text(aes(label = n_out), vjust = -0.4, size = 4) +
  geom_text(aes(label = rem), vjust = 1.5, color = "white", size = 3.6) +
  labs(x = NULL, y = "Registros") + coord_cartesian(ylim = c(0, 1060)) +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))
save_fig(p, "fig_5-2_embudo_limpieza.png")

r <- cop[cop$bp_method == "random", ]; r$bias_param[is.na(r$bias_param)] <- 0
ag <- aggregate(cbind(boyce, tss) ~ bias_param, data = r, FUN = median)
N  <- c("0" = 801, "5" = 295, "15" = 202, "30" = 158)
ag$N <- N[as.character(ag$bias_param)]
dd <- data.frame(bias = rep(ag$bias_param, 2),
                 Metrica = rep(c("Boyce", "TSS"), each = nrow(ag)),
                 value = c(ag$boyce, ag$tss))
dd$bias <- factor(dd$bias, levels = c(0, 5, 15, 30),
                  labels = c("Sin corr.\n(n=801)", "5 km\n(n=295)", "15 km\n(n=202)", "30 km\n(n=158)"))
p <- ggplot(dd, aes(bias, value, color = Metrica, group = Metrica)) +
  geom_line(linewidth = 1) + geom_point(size = 2.8) +
  geom_text(aes(label = dc(value)), vjust = -0.9, size = 3.4, show.legend = FALSE) +
  scale_color_manual(values = c(Boyce = "#55A868", TSS = "#C44E52")) +
  labs(x = "Rarefacción espacial", y = "Mediana", color = NULL) +
  scale_y_continuous(labels = lab_coma) +
  coord_cartesian(ylim = c(0.4, 1))
save_fig(p, "fig_5-3_thinning.png")

b <- cop[cop$bias_method == "none" & !grepl("anthro", cop$env_set), ]
b$Estrategia <- bp_lbl[b$bp_method]
b$grupo <- ifelse(b$bp_method == "bias_weighted", "Target-group", "Uniforme")
p <- ggplot(b, aes(tss, boyce, color = Estrategia, shape = grupo)) +
  geom_point(size = 2.6, alpha = 0.85) +
  scale_shape_manual(values = c(Uniforme = 16, `Target-group` = 17)) +
  labs(x = "TSS", y = "Boyce", color = "Estrategia de fondo", shape = "Grupo") +
  scale_x_continuous(labels = lab_coma) + scale_y_continuous(labels = lab_coma) +
  coord_cartesian(xlim = c(0.3, 0.95), ylim = c(0.7, 1.0))
save_fig(p, "fig_5-4_tss_vs_boyce.png", w = 7.5)

e <- cop[cop$bp_method == "random" & cop$bias_method == "none", ]
e$env <- factor(env_lbl[e$env_set], levels = env_lbl)
p <- ggplot(e, aes(env, boyce)) +
  geom_boxplot(fill = "#8172B3", alpha = 0.6, outlier.size = 1) +
  labs(x = NULL, y = "Boyce") + scale_y_continuous(labels = lab_coma) +
  coord_cartesian(ylim = c(0.6, 1)) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_fig(p, "fig_5-5_boyce_envset.png")

a <- cop[cop$bias_method == "none" & !grepl("anthro", cop$env_set), ]
a$alg <- factor(a$algorithm, levels = c("maxnet", "ranger", "xgboost"),
                labels = c("MaxEnt", "Random Forest", "XGBoost"))
p <- ggplot(a, aes(alg, boyce)) +
  geom_boxplot(fill = "#CCB974", alpha = 0.7, outlier.size = 1) +
  labs(x = NULL, y = "Boyce") + scale_y_continuous(labels = lab_coma) +
  coord_cartesian(ylim = c(0.6, 1))
save_fig(p, "fig_5-6_boyce_algo.png", w = 5.5)

w <- read.csv("data/outputs/sdm_maps/winner_summary.csv", stringsAsFactors = FALSE)
w$Modelo <- ifelse(grepl("spatially_constrained", w$run_id),
                   "Uniforme\n(spat. constr. / MaxEnt)", "Corregido\n(bias_weighted / RF)")
w$Modelo <- factor(w$Modelo, levels = c("Corregido\n(bias_weighted / RF)", "Uniforme\n(spat. constr. / MaxEnt)"))
cuts <- c(0.15, 0.20, 0.25, 0.30)
p <- ggplot(w, aes(fnr, Modelo)) +
  geom_col(aes(fill = fnr > 0.30), width = 0.45, show.legend = FALSE) +
  geom_vline(xintercept = cuts, linetype = "dashed", color = "grey55") +
  annotate("text", x = cuts, y = 2.55, label = dc(cuts), size = 3, color = "grey40") +
  annotate("text", x = 0.225, y = 2.82, label = "grilla de cutoffs τ_FNR", size = 3.2, color = "grey30") +
  geom_text(aes(label = paste0("FNR = ", dc(fnr))), hjust = -0.15, size = 4.2) +
  scale_fill_manual(values = c(`FALSE` = "#55A868", `TRUE` = "#C44E52")) +
  labs(x = "FNR (tasa de omisión)", y = NULL) +
  scale_x_continuous(labels = lab_coma) +
  coord_cartesian(xlim = c(0, 0.52), ylim = c(0.5, 3), clip = "off") +
  theme(plot.margin = margin(22, 18, 5, 5))
save_fig(p, "fig_5-7_fnr_robustez.png", w = 8, h = 3.2)

aea <- "+proj=aea +lat_1=-5 +lat_2=-42 +lat_0=-32 +lon_0=-60 +datum=WGS84 +units=m +no_defs"
nn_csv <- Sys.glob("data/outputs/sdm_parallel/coprinus_comatus__bias-none__bp-random__*/occ_processed.csv")[1]
oc <- read.csv(nn_csv, stringsAsFactors = FALSE)
oc <- oc[!is.na(oc$decimalLongitude) & !is.na(oc$decimalLatitude), ]
ocp <- st_transform(st_as_sf(oc, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326), aea)
Md <- matrix(as.numeric(st_distance(ocp)), nrow = nrow(ocp)); diag(Md) <- Inf
nn_km <- apply(Md, 1, min) / 1000
ecd <- ecdf(nn_km); cutsk <- c(5, 15, 30); annk <- data.frame(x = cutsk, y = ecd(cutsk))
p <- ggplot(data.frame(nn_km = nn_km), aes(nn_km)) +
  stat_ecdf(geom = "step", color = "#3B6BB0", linewidth = 0.9, pad = FALSE) +
  geom_vline(xintercept = cutsk, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_point(data = annk, aes(x, y), color = "#C44E52", size = 2.6) +
  geom_text(data = annk, aes(x, y, label = sprintf("%d km · %.0f %%", x, y * 100)),
            hjust = -0.1, vjust = 1.6, size = 3.3, color = "grey20") +
  annotate("text", x = 8, y = 0.30, hjust = 0, size = 3.2, color = "grey35",
           label = "mediana = 0,2 km\n(presencias muy agrupadas)") +
  scale_y_continuous(labels = function(y) paste0(round(y * 100), " %"), limits = c(0, 1)) +
  coord_cartesian(xlim = c(0, 40)) +
  labs(x = "Distancia al vecino más cercano (km)", y = "Presencias acumuladas")
save_fig(p, "fig_3-1_nn_distancia.png", w = 7.5, h = 4.5)

cat("OK figuras en", OUT, "\n")
print(list.files(OUT, pattern = "png$"))
