# ==============================================================================
# ARCHIVO: 29_figuras_clara.R
# PROPÓSITO: Regenerar las 3 proyecciones (UMAP, t-SNE, PCA) de la partición
#            ÓPTIMA de CLARA (clara_resultados.xlsx), reutilizando las
#            coordenadas en caché. No recalcula ningún agrupamiento.
# REQUIERE: scripts 05c y 06a-06c ejecutados (cachés en Resultados/cache).
# SALIDA:   Resultados/Minería de datos/{umap,tsne,pca}_clara_OrthoMaM.png (se sobrescriben)
# ==============================================================================
library(here)
library(ggplot2)
library(openxlsx)

source(here::here("Scripts", "config.R"))

leer_cache <- function(archivo) {
  ruta <- file.path(DIR_CACHE, archivo)
  if (!file.exists(ruta)) stop("No se encontró en caché: ", ruta)
  readRDS(ruta)
}

# --- Etiquetas CLARA (k óptimo) ----------------------------------------------
asig <- read.xlsx(file.path(DIR_MINERIA, "clara_resultados.xlsx"),
                  sheet = "Asignaciones_K_Optimo", startRow = 2)
k <- length(unique(asig$Cluster))
cat(sprintf("CLARA: k = %d | %d árboles\n", k, nrow(asig)))

# --- Coordenadas --------------------------------------------------------------
# El orden de las filas de las coordenadas es el de la matriz RF
arboles <- rownames(leer_cache("matriz_rf.rds"))
invisible(gc())

cluster <- factor(asig$Cluster[match(arboles, asig$Arbol)])
if (anyNA(cluster)) stop("Hay árboles de la matriz RF sin clúster CLARA asignado.")

# irlba registra el método summary() que calcula bien la varianza explicada
if (!requireNamespace("irlba", quietly = TRUE)) stop("Falta el paquete irlba.")

umap <- leer_cache("umap_coords.rds")
tsne <- leer_cache("tsne_coords.rds")$Y
pca  <- leer_cache("pca_resultado.rds")
imp  <- summary(pca)$importance
var_pc <- round(imp["Proportion of Variance", c("PC1", "PC2")] * 100, 2)
var_2d <- imp["Cumulative Proportion", "PC2"] * 100

# --- Gráfico ------------------------------------------------------------------
PALETA <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
            "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62")
stopifnot(k <= length(PALETA))

graficar <- function(coords, nombre, subtitulo, eje_x, eje_y) {
  stopifnot(nrow(coords) == length(arboles))
  df <- data.frame(x = coords[, 1], y = coords[, 2], Cluster = cluster)
  p <- ggplot(df, aes(x = x, y = y, color = Cluster)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = PALETA[seq_len(k)], name = "Cluster") +
    labs(title = "CLARA", subtitle = subtitulo, x = eje_x, y = eje_y) +
    theme_minimal(base_size = 11) +
    theme(plot.title      = element_text(face = "bold", size = 12),
          plot.subtitle   = element_text(color = "gray40", size = 9),
          legend.position = "bottom") +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
  ruta <- file.path(DIR_MINERIA, paste0(nombre, "_clara_", NOMBRE_BDD, ".png"))
  ggsave(ruta, plot = p, width = 8, height = 6, dpi = 300, bg = "white")
  cat("Gráfico guardado:", ruta, "\n")
}

base <- sprintf("k = %d  |  n = %d árboles", k, length(arboles))
graficar(umap, "umap", base, "UMAP 1", "UMAP 2")
graficar(tsne, "tsne", base, "t-SNE 1", "t-SNE 2")
graficar(pca$x, "pca", sprintf("%s  |  PC1+PC2 = %.1f%%", base, var_2d),
         sprintf("PC1 (%s%%)", var_pc[1]), sprintf("PC2 (%s%%)", var_pc[2]))
