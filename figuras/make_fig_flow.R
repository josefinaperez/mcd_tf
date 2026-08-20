suppressMessages(library(ggplot2))
OUT <- "docs/informe/figuras"

lab <- c(
  "Descarga de ocurrencias\n(GBIF · rgbif)",
  "Depuración y control de calidad\n(filtros + CoordinateCleaner)",
  "Rarefacción espacial\n(opcional: 5 / 15 / 30 km)",
  "Generación de puntos de fondo\n(5 estrategias)",
  "Construcción de datasets SDM",
  "Modelado y ajuste de hiperparámetros\n(MaxEnt · Random Forest · XGBoost)\nCV por bloques",
  "Evaluación (Boyce · TSS · FNR) y\nselección de los 2 modelos ganadores",
  "Productos: mapa + ensemble,\nSHAP / PDP / LIME,\nresiduos · Moran's I"
)
n <- length(lab)
phase <- c(1, 1, 1, 2, 2, 3, 3, 4)

fill_by <- c("#E7EEF7", "#E4F0EB", "#ECE9F4", "#ECEDEF")
brd_by  <- c("#3B6BB0", "#2E8B72", "#6A5AAC", "#565E6B")
boxfill <- fill_by[phase]; boxbrd <- brd_by[phase]

nlines <- vapply(strsplit(lab, "\n"), length, integer(1))
pad <- 0.34; lh <- 0.46; gap <- 0.66; bw <- 2.9
hh  <- 2 * pad + nlines * lh
ymax <- numeric(n); ymin <- numeric(n)
top <- 0
for (i in seq_len(n)) { ymax[i] <- top; ymin[i] <- top - hh[i]; top <- ymin[i] - gap }
yc <- (ymax + ymin) / 2
boxes <- data.frame(xmin = -bw, xmax = bw, ymin = ymin, ymax = ymax, y = yc,
                    label = lab, fill = boxfill, brd = boxbrd)

arrs  <- data.frame(x = 0, xend = 0, y = ymin[-n], yend = ymax[-1])
badge <- data.frame(x = -bw + 0.38, y = ymax - 0.36, num = seq_len(n), brd = boxbrd)

sy <- yc[5]
shh <- 2 * 0.30 + 5 * 0.44
side <- data.frame(
  label = "Predictores ambientales\n(2,5 arc-min):\nclima · vegetación\ntopografía · suelo\nantropización",
  xmax = -bw - 0.8, ymin = sy - shh / 2, ymax = sy + shh / 2, y = sy)
side$xmin <- side$xmax - 3.4; side$x <- (side$xmin + side$xmax) / 2
sidearr <- data.frame(x = side$xmax, xend = -bw, y = sy, yend = sy)

bx <- bw + 0.5; arm <- 0.18
phase_lab <- c("1 · Datos\nde presencia", "2 · Fondo y\narmado del dataset",
               "3 · Modelado\ny evaluación", "4 · Productos e\ninterpretación")
brk_v <- brk_a <- brk_t <- data.frame()
for (p in 1:4) {
  idx <- which(phase == p); a <- min(idx); b <- max(idx); col <- brd_by[p]
  brk_v <- rbind(brk_v, data.frame(x = bx, xend = bx, y = ymax[a], yend = ymin[b], col = col))
  brk_a <- rbind(brk_a,
    data.frame(x = bx, xend = bx - arm, y = ymax[a], yend = ymax[a], col = col),
    data.frame(x = bx, xend = bx - arm, y = ymin[b], yend = ymin[b], col = col))
  brk_t <- rbind(brk_t, data.frame(x = bx + 0.38, y = (ymax[a] + ymin[b]) / 2,
                                   label = phase_lab[p], col = col))
}

p <- ggplot() +
  geom_segment(data = arrs, aes(x, y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               color = "grey45", linewidth = 0.5) +
  geom_segment(data = sidearr, aes(x, y, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
               color = "#C07A33", linewidth = 0.5) +
  geom_rect(data = side, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "#FBF1E5", color = "#C07A33", linewidth = 0.6) +
  geom_text(data = side, aes(x, y, label = label), size = 3.5, lineheight = 0.95,
            color = "#7A4A12") +
  geom_segment(data = brk_v, aes(x, y, xend = xend, yend = yend, color = col), linewidth = 0.7) +
  geom_segment(data = brk_a, aes(x, y, xend = xend, yend = yend, color = col), linewidth = 0.7) +
  geom_text(data = brk_t, aes(x, y, label = label, color = col), angle = 270,
            size = 3.45, fontface = "bold", lineheight = 0.95) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                              fill = fill, color = brd), linewidth = 0.6) +
  geom_text(data = boxes, aes(0, y, label = label), size = 3.75, lineheight = 0.95,
            color = "grey15") +
  geom_point(data = badge, aes(x, y, color = brd), shape = 21, fill = "white",
             size = 6, stroke = 0.7) +
  geom_text(data = badge, aes(x, y, label = num, color = brd), size = 3.4, fontface = "bold") +
  scale_fill_identity() + scale_color_identity() +
  coord_equal(clip = "off") +
  theme_void()

ggsave(file.path(OUT, "fig_4-0_flujo_pipeline.png"), p, width = 8.5, height = 12, dpi = 150, bg = "white")
cat("OK flujo (vertical · fases + numeración)\n")
