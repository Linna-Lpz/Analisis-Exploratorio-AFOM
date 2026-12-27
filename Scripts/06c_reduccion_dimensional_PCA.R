# =============================================================================
# 06c_reduccion_dimensional_PCA.R
# PCA sobre la matriz RF normalizada — con caché .rds
# Salidas: coordenadas en Excel, gráfico ggplot2, scree plot, caché .rds
# =============================================================================

library(ggplot2)
library(openxlsx)
library(patchwork)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# CARGAR MATRIZ RF DESDE CACHÉ
# =============================================================================
cat("=== CARGANDO MATRIZ RF ===\n")

ruta_cache_matriz <- file.path(DIR_CACHE, "matriz_rf.rds")

if (!file.exists(ruta_cache_matriz)) {
  stop("No se encontró la matriz RF en caché: ", ruta_cache_matriz,
       "\nEjecuta primero el script 04_calcular_matriz.R")
}

matriz_cuadrada <- readRDS(ruta_cache_matriz)
cat("Matriz cargada:", nrow(matriz_cuadrada), "x", ncol(matriz_cuadrada), "\n")

# =============================================================================
# CALCULAR PCA — con caché condicional
# =============================================================================
cat("\n=== CALCULANDO PCA ===\n")

ruta_cache_pca <- file.path(DIR_CACHE, "pca_resultado.rds")

# Número de componentes a retener para exportar coordenadas
# (guarda 10 para tener flexibilidad, se grafica solo PC1 y PC2)
N_COMPONENTS_GUARDAR <- 10

if (file.exists(ruta_cache_pca)) {
  cat("PCA encontrado en caché. Cargando...\n")
  tiempo_pca <- system.time({
    pca_resultado <- readRDS(ruta_cache_pca)
  })
  cat("Cargado desde caché.\n")
  
} else {
  cat("Calculando PCA...\n")
  tiempo_pca <- system.time({
    
    # PCA sobre la matriz de distancias RF
    # center = TRUE : resta la media de cada columna (estándar en PCA)
    # scale  = FALSE: no escala por SD — las columnas ya están en la misma
    #                 unidad [0,1] al ser distancias RF normalizadas
    pca_resultado <- irlba::prcomp_irlba(
      x      = matriz_cuadrada,
      n      = N_COMPONENTS_GUARDAR,   # solo las 10 PCs que necesitas
      center = TRUE,
      scale. = FALSE
    )
    saveRDS(pca_resultado, file = ruta_cache_pca)
  })
  cat("PCA calculado y guardado en caché.\n")
}

cat(sprintf("Tiempo PCA: %.1f segundos\n", tiempo_pca["elapsed"]))

# =============================================================================
# PROPORCIÓN VARIANZA EXPLICADA (PVE)
# =============================================================================
cat("\n=== VARIANZA EXPLICADA ===\n")

varianza_prop    <- summary(pca_resultado)$importance["Proportion of Variance", ]
varianza_acum    <- summary(pca_resultado)$importance["Cumulative Proportion", ]
desv_std         <- summary(pca_resultado)$importance["Standard deviation", ]

var_pc1 <- round(varianza_prop["PC1"] * 100, 2)
var_pc2 <- round(varianza_prop["PC2"] * 100, 2)
var_total_2d <- round(varianza_acum["PC2"] * 100, 2)

# Número de componentes necesarios para alcanzar umbrales de varianza
n_comp_70 <- which(varianza_acum >= 0.70)[1]
n_comp_80 <- which(varianza_acum >= 0.80)[1]
n_comp_90 <- which(varianza_acum >= 0.90)[1]

cat(sprintf("PC1: %.2f%%  |  PC2: %.2f%%  |  Total 2D: %.2f%%\n",
            var_pc1, var_pc2, var_total_2d))
cat(sprintf("Componentes para 70%% varianza: %d\n", n_comp_70))
cat(sprintf("Componentes para 80%% varianza: %d\n", n_comp_80))
cat(sprintf("Componentes para 90%% varianza: %d\n", n_comp_90))

# =============================================================================
# CONSTRUIR DATAFRAME DE COORDENADAS (primeras 10 PCs)
# =============================================================================
n_comp_real <- min(N_COMPONENTS_GUARDAR, ncol(pca_resultado$x))

coords_matrix <- pca_resultado$x[, 1:n_comp_real]
colnames(coords_matrix) <- paste0("PC", 1:n_comp_real)

coords_df <- data.frame(
  Arbol = rownames(matriz_cuadrada),
  as.data.frame(coords_matrix),
  stringsAsFactors = FALSE
)

# =============================================================================
# VERIFICACIÓN — ¿PC1 representa la excentricidad de cada árbol?
# Cada fila de la matriz RF es el "perfil de distancias" de un árbol al resto.
# Si PC1 resume cuán lejos está cada árbol del conjunto, su score debe
# correlacionar fuertemente con la distancia RF media de cada árbol.
# (El signo de PC1 es arbitrario en PCA: se interpreta el valor absoluto.)
# =============================================================================
cat("\n=== VERIFICACIÓN PC1 vs. DISTANCIA RF MEDIA (EXCENTRICIDAD) ===\n")

excentricidad_df <- data.frame(
  Arbol              = rownames(matriz_cuadrada),
  PC1                = pca_resultado$x[, 1],
  Distancia_media_RF = rowSums(matriz_cuadrada) / (ncol(matriz_cuadrada) - 1),  # excluye la diagonal
  stringsAsFactors   = FALSE
)

cor_exc_pearson  <- cor(excentricidad_df$PC1, excentricidad_df$Distancia_media_RF,
                        method = "pearson")
cor_exc_spearman <- cor(excentricidad_df$PC1, excentricidad_df$Distancia_media_RF,
                        method = "spearman")

cat(sprintf("Pearson  r   = %.4f  (|r| = %.4f, r^2 = %.4f)\n",
            cor_exc_pearson, abs(cor_exc_pearson), cor_exc_pearson^2))
cat(sprintf("Spearman rho = %.4f\n", cor_exc_spearman))
cat(ifelse(abs(cor_exc_pearson) >= 0.9,
           "=> PC1 resume la excentricidad: separa árboles cercanos al consenso de los más divergentes.\n",
           "=> PC1 no se reduce a la excentricidad; revisar qué otra señal captura.\n"))

p_exc <- ggplot(excentricidad_df, aes(x = Distancia_media_RF, y = PC1)) +
  geom_point(alpha = 0.25, size = 0.6, color = "#16857A") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              color = "#D62728", linewidth = 0.8) +
  labs(
    title    = "PC1 frente a la distancia RF media de cada árbol",
    subtitle = sprintf("Pearson r = %s  |  Spearman \u03c1 = %s  |  n = %d árboles",
                       format(round(cor_exc_pearson, 4), decimal.mark = ","),
                       format(round(cor_exc_spearman, 4), decimal.mark = ","),
                       nrow(excentricidad_df)),
    x        = "Distancia RF normalizada media al resto del bosque",
    y        = paste0("Score PC1 (", var_pc1, "%)"),
    caption  = "Distancia media alta = árbol excéntrico (lejos del consenso); baja = árbol cercano al consenso."
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(color = "gray40", size = 10),
        plot.caption  = element_text(color = "gray50", size = 9))

ruta_exc <- file.path(DIR_MINERIA, paste0("pca_PC1_vs_excentricidad_", NOMBRE_BDD, ".png"))
ggsave(ruta_exc, plot = p_exc, width = 9, height = 6.5, dpi = 300, bg = "white")
write.csv2(excentricidad_df,
           file.path(DIR_MINERIA, paste0("pca_PC1_vs_excentricidad_", NOMBRE_BDD, ".csv")),
           row.names = FALSE)
cat("Gráfico guardado:", ruta_exc, "\n")

# --- Liberar matriz y resultado PCA de memoria ---
rm(matriz_cuadrada, pca_resultado, coords_matrix)
gc(verbose = FALSE)

cat("\nPrimeras filas de coordenadas (PC1 y PC2):\n")
print(head(coords_df[, 1:3], 5))

# =============================================================================
# LEER Y UNIR ETIQUETAS DE CLUSTERING
# =============================================================================
resultado  <- unir_etiquetas_clustering(coords_df, DIR_MINERIA)
coords_df  <- resultado$coords_df
k_optimos  <- resultado$k_optimos
k_extra    <- resultado$k_extra

# =============================================================================
# VERIFICAR QUE HAY ETIQUETAS DE CLUSTERING
# =============================================================================
cols_cluster <- grep("^Cluster_", colnames(coords_df), value = TRUE)
if (length(cols_cluster) == 0) {
  stop(
    "[PCA] No se encontraron asignaciones de clustering en Resultados/Minería de datos/.\n",
    "Ejecuta primero los scripts de clustering antes de la visualización:\n",
    "  - clustering_kmeans.R\n",
    "  - clustering_pam.R\n",
    "  - clustering_clara.R\n",
    "Los archivos esperados en Resultados/Minería de datos/ son:\n",
    "  kmeans_subdivision_iterativa.xlsx, pam_resultados.xlsx, clara_subdivision_iterativa.xlsx"
  )
}
cat(sprintf("  [OK] Columnas de clustering cargadas (%d): %s\n",
            length(cols_cluster), paste(cols_cluster, collapse = ", ")))

k_km  <- ifelse(is.na(k_optimos["KMeans"]), "?", k_optimos["KMeans"])
k_pam <- ifelse(is.na(k_optimos["PAM"]),    "?", k_optimos["PAM"])
k_cl  <- ifelse(is.na(k_optimos["CLARA"]),  "?", k_optimos["CLARA"])

# =============================================================================
# DETECTAR ALGORITMO DOWNSTREAM (si fue definido por run_pipeline.R)
# Si no existe (ejecución manual), se usa ALGORITMO_POR_DEFECTO
# =============================================================================
algoritmo <- resolver_algoritmo()
cat(sprintf("Algoritmo downstream para gráficos PCA: %s\n", algoritmo))

# =============================================================================
# GRÁFICO PRINCIPAL — PC1 vs PC2 (solo del algoritmo elegido)
# =============================================================================
cat("\n=== GENERANDO GRÁFICOS ===\n")

graficar_clustering_pca <- function(df, col_cluster, titulo, subtitulo = "") {
  if (!col_cluster %in% colnames(df)) {
    warning(sprintf("Columna '%s' no encontrada. Saltando gráfico.", col_cluster))
    return(NULL)
  }
  n_clusters <- length(unique(na.omit(df[[col_cluster]])))
  
  # Paleta dinámica: fija hasta 20 clusters, generada dinámicamente para más
  paleta <- if (n_clusters <= 20) {
    c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
      "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62",
      "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494",
      "#B3B3B3", "#1B9E77", "#D95F02", "#7570B3", "#E7298A")[seq_len(n_clusters)]
  } else {
    hcl.colors(n_clusters, palette = "Dynamic")
  }
  
  ggplot(df, aes(x = PC1, y = PC2, color = .data[[col_cluster]])) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = paleta,
                       name = "Cluster", na.value = "grey80") +
    labs(
      title    = titulo,
      subtitle = subtitulo,
      x        = paste0("PC1 (", var_pc1, "%)"),
      y        = paste0("PC2 (", var_pc2, "%)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(color = "gray40", size = 9),
      # oculta la leyenda si hay demasiados clusters — evita que domine el panel
      legend.position = if (n_clusters > 15) "none" else "bottom"
    ) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1), ncol = 5))
}

graficos_individuales <- list()

if (algoritmo %in% c("TODOS", "K-Means")) {
  p_kmeans <- graficar_clustering_pca(coords_df, "Cluster_KMeans", "K-Means",
                                      sprintf("k = %s  |  n = %d árboles  |  PC1+PC2 = %.1f%%", k_km,  nrow(coords_df), var_total_2d))
  graficos_individuales <- c(graficos_individuales,
                             list(list(plot = p_kmeans, nombre = "pca_kmeans")))
}

if (algoritmo %in% c("TODOS", "PAM")) {
  p_pam <- graficar_clustering_pca(coords_df, "Cluster_PAM", "PAM (K-Medoids)",
                                   sprintf("k = %s  |  n = %d árboles  |  PC1+PC2 = %.1f%%", k_pam, nrow(coords_df), var_total_2d))
  graficos_individuales <- c(graficos_individuales,
                             list(list(plot = p_pam, nombre = "pca_pam")))
}

if (algoritmo %in% c("TODOS", "CLARA")) {
  p_clara <- graficar_clustering_pca(coords_df, "Cluster_CLARA", "CLARA",
                                     sprintf("k = %s  |  n = %d árboles  |  PC1+PC2 = %.1f%%", k_cl,  nrow(coords_df), var_total_2d))
  graficos_individuales <- c(graficos_individuales,
                             list(list(plot = p_clara, nombre = "pca_clara")))
}

# =============================================================================
# GUARDAR GRÁFICOS INDIVIDUALES POR ALGORITMO (K ÓPTIMO)
# =============================================================================
cat("\n=== GUARDANDO GRÁFICOS INDIVIDUALES (K ÓPTIMO) ===\n")

if (length(graficos_individuales) > 0) {
  for (g in graficos_individuales) {
    if (!is.null(g$plot)) {
      ruta_g <- file.path(DIR_MINERIA, paste0(g$nombre, "_", NOMBRE_BDD, ".png"))
      ggsave(ruta_g, plot = g$plot, width = 8, height = 6, dpi = 300)
      cat("Gráfico guardado:", ruta_g, "\n")
    }
  }
  gc(verbose = FALSE)
} else {
  cat("  [aviso] Ninguna columna de clustering con k óptimo encontrada. Saltando gráficos individuales.\n")
}

# =============================================================================
# GRÁFICOS PCA — K EXTRA (k=10, k=15, etc.)
# Solo para el algoritmo elegido
# =============================================================================
for (ke in k_extra) {
  cat(sprintf("\n=== GENERANDO GRÁFICOS PCA (K = %d) ===\n", ke))
  
  plots_extra <- list()
  
  if (algoritmo %in% c("TODOS", "K-Means")) {
    col_km <- paste0("Cluster_KMeans_K", ke)
    pe_kmeans <- graficar_clustering_pca(coords_df, col_km, "K-Means",
                                         sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%", ke, nrow(coords_df), var_total_2d))
    plots_extra <- c(plots_extra,
                     list(list(plot = pe_kmeans, nombre = paste0("pca_kmeans_K", ke))))
  }
  
  if (algoritmo %in% c("TODOS", "PAM")) {
    col_pam <- paste0("Cluster_PAM_K", ke)
    pe_pam <- graficar_clustering_pca(coords_df, col_pam, "PAM (K-Medoids)",
                                      sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%", ke, nrow(coords_df), var_total_2d))
    plots_extra <- c(plots_extra,
                     list(list(plot = pe_pam, nombre = paste0("pca_pam_K", ke))))
  }
  
  if (algoritmo %in% c("TODOS", "CLARA")) {
    col_cl <- paste0("Cluster_CLARA_K", ke)
    pe_clara <- graficar_clustering_pca(coords_df, col_cl, "CLARA",
                                        sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%", ke, nrow(coords_df), var_total_2d))
    plots_extra <- c(plots_extra,
                     list(list(plot = pe_clara, nombre = paste0("pca_clara_K", ke))))
  }
  
  for (g in plots_extra) {
    if (!is.null(g$plot)) {
      ruta_g <- file.path(DIR_MINERIA, paste0(g$nombre, "_", NOMBRE_BDD, ".png"))
      ggsave(ruta_g, plot = g$plot, width = 8, height = 6, dpi = 300)
      cat("Gráfico guardado:", ruta_g, "\n")
    }
  }
}

# =============================================================================
# SCREE PLOT — varianza explicada por componente
# Herramienta clave para decidir cuántos componentes usar en k-means
# =============================================================================
n_scree <- min(30, length(varianza_prop))  # mostrar hasta 30 PCs

scree_df <- data.frame(
  componente     = paste0("PC", 1:n_scree),
  varianza_pct   = as.numeric(varianza_prop[1:n_scree]) * 100,
  varianza_acum  = as.numeric(varianza_acum[1:n_scree]) * 100,
  stringsAsFactors = FALSE
)
scree_df$componente <- factor(scree_df$componente,
                              levels = scree_df$componente)

p_scree <- ggplot(scree_df, aes(x = componente)) +
  
  # Barras: varianza individual por componente
  geom_col(aes(y = varianza_pct),
           fill = "mediumpurple", alpha = 0.7) +
  
  # Línea: varianza acumulada
  geom_line(aes(y = varianza_acum, group = 1),
            color = "firebrick", linewidth = 0.8) +
  geom_point(aes(y = varianza_acum),
             color = "firebrick", size = 2) +
  
  # Líneas de referencia en 70%, 80%, 90%
  geom_hline(yintercept = c(70, 80, 90),
             linetype = "dashed", color = "gray50", linewidth = 0.5) +
  annotate("text", x = n_scree, y = c(71, 81, 91),
           label = c("70%", "80%", "90%"),
           hjust = 1, size = 3, color = "gray40") +
  
  scale_y_continuous(
    name     = "Varianza individual (%)",
    limits   = c(0, 100),
    sec.axis = sec_axis(~ ., name = "Varianza acumulada (%)")
  ) +
  labs(
    title    = paste0("Scree Plot PCA — ", NOMBRE_BDD),
    subtitle = paste0(
      "Componentes para 70%: ", n_comp_70,
      "  |  80%: ", n_comp_80,
      "  |  90%: ", n_comp_90
    ),
    x       = "Componente principal",
    caption = "Barras: varianza individual  |  Línea roja: varianza acumulada"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold"),
    plot.subtitle = element_text(color = "gray40"),
    plot.caption  = element_text(color = "gray60", size = 8),
    axis.text.x   = element_text(angle = 45, hjust = 1, size = 8)
  )

ruta_scree <- file.path(DIR_MINERIA, paste0("pca_scree_", NOMBRE_BDD, ".png"))
ggsave(ruta_scree, plot = p_scree, width = 10, height = 6, dpi = 300)
cat("Scree plot guardado:", ruta_scree, "\n")

# =============================================================================
# GRÁFICOS PCA — SUBDIVISIÓN ITERATIVA (solo del algoritmo elegido)
# =============================================================================

# --- K-Means Iterativa ---
if (algoritmo %in% c("TODOS", "K-Means") &&
    "Cluster_KMeans_Iter" %in% colnames(coords_df)) {
  
  n_iter <- length(unique(na.omit(coords_df$Cluster_KMeans_Iter)))
  cat(sprintf("\n=== GENERANDO GRÁFICO KMEANS ITERATIVA (k=%d) ===\n", n_iter))
  
  paleta_iter <- if (n_iter <= 20) {
    c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00",
      "#A65628","#F781BF","#999999","#66C2A5","#FC8D62",
      "#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494",
      "#B3B3B3","#1B9E77","#D95F02","#7570B3","#E7298A")[seq_len(n_iter)]
  } else {
    hcl.colors(n_iter, palette = "Dynamic")
  }
  
  p_iter <- ggplot(coords_df,
                   aes(x = PC1, y = PC2, color = Cluster_KMeans_Iter)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = paleta_iter,
                       name   = "Cluster",
                       na.value = "grey80") +
    labs(
      title    = "KMEANS — Subdivisión Iterativa",
      subtitle = sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%",
                         n_iter, nrow(coords_df), var_total_2d),
      x        = paste0("PC1 (", var_pc1, "%)"),
      y        = paste0("PC2 (", var_pc2, "%)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(color = "gray40", size = 9),
      legend.position = if (n_iter > 15) "none" else "bottom"
    ) +
    guides(color = guide_legend(
      override.aes = list(size = 3, alpha = 1),
      ncol = 5
    ))
  
  ruta_iter <- file.path(DIR_MINERIA,
                         paste0("pca_kmeans_iterativa_", NOMBRE_BDD, ".png"))
  ggsave(ruta_iter, plot = p_iter, width = 9, height = 7, dpi = 300)
  cat("Gráfico KMEANS iterativa guardado:", ruta_iter, "\n")
  
} else if (algoritmo %in% c("TODOS", "K-Means")) {
  cat("Columna 'Cluster_KMeans_Iter' no encontrada. Saltando gráfico iterativo K-Means.\n")
}

# --- CLARA Iterativa ---
if (algoritmo %in% c("TODOS", "CLARA") &&
    "Cluster_CLARA_Iter" %in% colnames(coords_df)) {
  
  n_iter <- length(unique(na.omit(coords_df$Cluster_CLARA_Iter)))
  cat(sprintf("\n=== GENERANDO GRÁFICO CLARA ITERATIVA (k=%d) ===\n", n_iter))
  
  paleta_iter <- if (n_iter <= 20) {
    c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00",
      "#A65628","#F781BF","#999999","#66C2A5","#FC8D62",
      "#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494",
      "#B3B3B3","#1B9E77","#D95F02","#7570B3","#E7298A")[seq_len(n_iter)]
  } else {
    hcl.colors(n_iter, palette = "Dynamic")
  }
  
  p_iter <- ggplot(coords_df,
                   aes(x = PC1, y = PC2, color = Cluster_CLARA_Iter)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = paleta_iter,
                       name   = "Cluster",
                       na.value = "grey80") +
    labs(
      title    = "CLARA — Subdivisión Iterativa",
      subtitle = sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%",
                         n_iter, nrow(coords_df), var_total_2d),
      x        = paste0("PC1 (", var_pc1, "%)"),
      y        = paste0("PC2 (", var_pc2, "%)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(color = "gray40", size = 9),
      legend.position = if (n_iter > 15) "none" else "bottom"
    ) +
    guides(color = guide_legend(
      override.aes = list(size = 3, alpha = 1),
      ncol = 5
    ))
  
  ruta_iter <- file.path(DIR_MINERIA,
                         paste0("pca_clara_iterativa_", NOMBRE_BDD, ".png"))
  ggsave(ruta_iter, plot = p_iter, width = 9, height = 7, dpi = 300)
  cat("Gráfico CLARA iterativa guardado:", ruta_iter, "\n")
  
} else if (algoritmo %in% c("TODOS", "CLARA")) {
  cat("Columna 'Cluster_CLARA_Iter' no encontrada. Saltando gráfico iterativo CLARA.\n")
}

# --- PAM Iterativa ---
if (algoritmo %in% c("TODOS", "PAM") &&
    "Cluster_PAM_Iter" %in% colnames(coords_df)) {
  
  n_iter <- length(unique(na.omit(coords_df$Cluster_PAM_Iter)))
  cat(sprintf("\n=== GENERANDO GRÁFICO PAM ITERATIVA (k=%d) ===\n", n_iter))
  
  paleta_iter <- if (n_iter <= 20) {
    c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00",
      "#A65628","#F781BF","#999999","#66C2A5","#FC8D62",
      "#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494",
      "#B3B3B3","#1B9E77","#D95F02","#7570B3","#E7298A")[seq_len(n_iter)]
  } else {
    hcl.colors(n_iter, palette = "Dynamic")
  }
  
  p_iter <- ggplot(coords_df,
                   aes(x = PC1, y = PC2, color = Cluster_PAM_Iter)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = paleta_iter,
                       name   = "Cluster",
                       na.value = "grey80") +
    labs(
      title    = "PAM — Subdivisión Iterativa",
      subtitle = sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%",
                         n_iter, nrow(coords_df), var_total_2d),
      x        = paste0("PC1 (", var_pc1, "%)"),
      y        = paste0("PC2 (", var_pc2, "%)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(color = "gray40", size = 9),
      legend.position = if (n_iter > 15) "none" else "bottom"
    ) +
    guides(color = guide_legend(
      override.aes = list(size = 3, alpha = 1),
      ncol = 5
    ))
  
  ruta_iter <- file.path(DIR_MINERIA,
                         paste0("pca_pam_iterativa_", NOMBRE_BDD, ".png"))
  ggsave(ruta_iter, plot = p_iter, width = 9, height = 7, dpi = 300)
  cat("Gráfico PAM iterativa guardado:", ruta_iter, "\n")
  
} else if (algoritmo %in% c("TODOS", "PAM")) {
  cat("Columna 'Cluster_PAM_Iter' no encontrada. Saltando gráfico iterativo PAM.\n")
}

# --- MST-kNN Iterativa ---
if (algoritmo %in% c("TODOS", "MST-kNN") &&
    "Cluster_MSTKNN_Iter" %in% colnames(coords_df)) {
  
  n_iter <- length(unique(na.omit(coords_df$Cluster_MSTKNN_Iter)))
  cat(sprintf("\n=== GENERANDO GRÁFICO MST-KNN ITERATIVA (k=%d) ===\n", n_iter))
  
  paleta_iter <- if (n_iter <= 20) {
    c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00",
      "#A65628","#F781BF","#999999","#66C2A5","#FC8D62",
      "#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494",
      "#B3B3B3","#1B9E77","#D95F02","#7570B3","#E7298A")[seq_len(n_iter)]
  } else {
    hcl.colors(n_iter, palette = "Dynamic")
  }
  
  p_iter <- ggplot(coords_df,
                   aes(x = PC1, y = PC2, color = Cluster_MSTKNN_Iter)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = paleta_iter,
                       name   = "Cluster",
                       na.value = "grey80") +
    labs(
      title    = "MST-KNN — Subdivisión Iterativa",
      subtitle = sprintf("k = %d  |  n = %d árboles  |  PC1+PC2 = %.1f%%",
                         n_iter, nrow(coords_df), var_total_2d),
      x        = paste0("PC1 (", var_pc1, "%)"),
      y        = paste0("PC2 (", var_pc2, "%)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(color = "gray40", size = 9),
      legend.position = if (n_iter > 15) "none" else "bottom"
    ) +
    guides(color = guide_legend(
      override.aes = list(size = 3, alpha = 1),
      ncol = 5
    ))
  
  ruta_iter <- file.path(DIR_MINERIA,
                         paste0("pca_mstknn_iterativa_", NOMBRE_BDD, ".png"))
  ggsave(ruta_iter, plot = p_iter, width = 9, height = 7, dpi = 300)
  cat("Gráfico MST-KNN iterativa guardado:", ruta_iter, "\n")
  
} else if (algoritmo %in% c("TODOS", "MST-kNN")) {
  cat("Columna 'Cluster_MSTKNN_Iter' no encontrada. Saltando gráfico iterativo MST-kNN.\n")
}

# =============================================================================
# FIGURAS DESTACADAS — top 10 por tamaño y clústeres con enriquecimiento (GO / GO:BP)
# Antes de 09_enriquecimiento.R se grafica el top 10 por tamaño (resto en gris).
# Tras 09_enriquecimiento.R se generan además dos figuras: GO general y GO:BP.
# =============================================================================
destacados_go   <- obtener_clusters_destacados(DIR_EVALUACION, NOMBRE_BDD,
                                               columna_conteo = "N_Terminos_Sig",
                                               max_n = 10)
destacados_gobp <- obtener_clusters_destacados(DIR_EVALUACION, NOMBRE_BDD,
                                               columna_conteo = "N_GO_BP",
                                               max_n = 10)

generar_figuras_destacadas(
  df                = coords_df,
  col_x             = "PC1",
  col_y             = "PC2",
  lab_x             = paste0("PC1 (", var_pc1, "%)"),
  lab_y             = paste0("PC2 (", var_pc2, "%)"),
  nombre_proyeccion = "PCA",
  prefijo           = "pca",
  dir_results       = DIR_MINERIA,
  dir_evaluacion    = DIR_EVALUACION,
  nombre_bdd        = NOMBRE_BDD,
  destacados        = destacados_go,
  destacados_gobp   = destacados_gobp,
  top_n_tamano      = 10,
  nota              = sprintf(paste0("PCA sobre la matriz RF (PC1 + PC2 = %s%% de la varianza). ",
                                     "Proyección lineal y global: no separa estructuras locales."),
                              format(var_total_2d, decimal.mark = ","))
)

# =============================================================================
# EXPORTAR COORDENADAS Y DIAGNÓSTICO A EXCEL
# =============================================================================
cat("\n=== EXPORTANDO RESULTADOS ===\n")

# Tabla de varianza por componente (todas las PCs)
n_total_comp <- length(varianza_prop)
varianza_df <- data.frame(
  Componente        = paste0("PC", 1:n_total_comp),
  Desv_std          = round(as.numeric(desv_std), 6),
  Varianza_pct      = round(as.numeric(varianza_prop) * 100, 4),
  Varianza_acum_pct = round(as.numeric(varianza_acum) * 100, 4),
  stringsAsFactors  = FALSE
)

# Tabla de parámetros
parametros_df <- data.frame(
  Parametro = c("metodo", "funcion_R", "center", "scale",
                "n_componentes_guardados", "var_PC1_pct", "var_PC2_pct",
                "var_total_2D_pct", "n_comp_para_70pct",
                "n_comp_para_80pct", "n_comp_para_90pct",
                "n_arboles", "tiempo_calculo_s"),
  Valor     = c("PCA", "prcomp", "TRUE", "FALSE",
                n_comp_real, var_pc1, var_pc2,
                var_total_2d, n_comp_70,
                n_comp_80, n_comp_90,
                nrow(coords_df), round(tiempo_pca["elapsed"], 1)),
  stringsAsFactors = FALSE
)

# Anchos dinámicos para coordenadas según n_comp_real
anchos_coords <- c(40,                          # columna Arbol
                   rep(16, n_comp_real),         # columnas PC1..PC10
                   rep(14, ncol(coords_df) - 1 - n_comp_real))  # columnas de clustering

wb <- createWorkbook()

agregar_hoja_formateada(wb, "Coordenadas_PCA",
                        paste0("Coordenadas PCA — ", NOMBRE_BDD),
                        coords_df,
                        anchos_col = anchos_coords)

agregar_hoja_formateada(wb, "Varianza_Explicada",
                        "Varianza Explicada por Componente",
                        varianza_df,
                        anchos_col = c(15, 18, 18, 22))

agregar_hoja_formateada(wb, "Diagnostico",
                        "Diagnóstico y Parámetros PCA",
                        parametros_df,
                        anchos_col = c(30, 25))

ruta_excel <- file.path(DIR_MINERIA, paste0("pca_coordenadas_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb, ruta_excel, overwrite = TRUE)
rm(wb)
gc(verbose = FALSE)
cat("Coordenadas guardadas:", ruta_excel, "\n")

cat("\n=== COMPLETADO ===\n")