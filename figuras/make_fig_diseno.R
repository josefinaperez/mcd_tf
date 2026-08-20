suppressPackageStartupMessages(library(ggplot2))

out <- "docs/informe/figuras/fig_5-1_diseno_experimental.png"

box <- function(xmin, xmax, ymin, ymax, fill) {
  data.frame(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill)
}

boxes <- rbind(
  box(29, 71, 88, 97, "#2c3e50"),   # top: 112 configuraciones
  box( 5, 47, 50, 80, "#eaf2f8"),   # bloque aleatorio
  box(53, 95, 50, 80, "#eaf2f8"),   # bloque avanzado
  box(25, 75, 33, 44, "#d5f5e3"),   # algoritmos
  box(20, 80, 14, 25, "#2c3e50")    # resultado
)

seg <- data.frame(
  x    = c(50, 50, 26, 74, 50),
  xend = c(26, 74, 50, 50, 50),
  y    = c(88, 88, 50, 50, 33),
  yend = c(80, 80, 44, 44, 25)
)

p <- ggplot() +
  geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 0.5, colour = "grey45") +
  geom_rect(data = boxes,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            colour = "grey30", linewidth = 0.4) +
  scale_fill_identity() +
  # nodo superior
  annotate("text", x = 50, y = 92.5, label = "112 configuraciones de datos",
           colour = "white", fontface = "bold", size = 4.2) +
  # bloque aleatorio
  annotate("text", x = 26, y = 76.5, label = "Bloque aleatorio: 64 configuraciones",
           fontface = "bold", size = 3.6) +
  annotate("text", x = 26, y = 63,
           label = "fondo aleatorio\n4 correcciones de sesgo\n2 cantidades de fondo\n8 conjuntos de predictores\n(incluye los 2 antrópicos)",
           size = 3.1, lineheight = 1.2) +
  # bloque avanzado
  annotate("text", x = 74, y = 76.5, label = "Bloque avanzado: 48 configuraciones",
           fontface = "bold", size = 3.6) +
  annotate("text", x = 74, y = 64,
           label = "4 estrategias de fondo avanzadas\nsin rarefacción\n2 cantidades de fondo\n6 conjuntos ecológicos",
           size = 3.1, lineheight = 1.2) +
  # algoritmos
  annotate("text", x = 50, y = 41.4, label = "Entrenamiento con 3 algoritmos",
           fontface = "bold", size = 3.6) +
  annotate("text", x = 50, y = 37,
           label = "MaxEnt, Random Forest y XGBoost\ncada uno con su cantidad de fondo",
           size = 3.1, lineheight = 1.2) +
  # resultado
  annotate("text", x = 50, y = 19.5,
           label = "168 ajustes previstos, 167 entrenados (1 fallo aislado)",
           colour = "white", fontface = "bold", size = 3.9) +
  coord_cartesian(xlim = c(0, 100), ylim = c(11, 100), expand = FALSE) +
  theme_void()

ggsave(out, p, width = 9, height = 6.5, dpi = 200, bg = "white")
cat("written:", out, "\n")
