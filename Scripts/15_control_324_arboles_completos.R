# =============================================================================
# 15_control_324_arboles_completos.R
# =============================================================================

library(here)
library(ape)
library(TreeDist)
library(cluster)
library(gprofiler2)
library(openxlsx)
library(ggplot2)
library(mstknnclust)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# Metodo de clustering: se hereda de ALGORITMO_DOWNSTREAM si está definido
# (patrón estándar del pipeline), o se puede sobreescribir manualmente.
# Valores válidos: "clara", "kmeans", "mst-knn"
METODO_CLUSTERING <- if (exists("ALGORITMO_DOWNSTREAM")) {
  switch(toupper(ALGORITMO_DOWNSTREAM),
    "CLARA"   = "clara",
    "K-MEANS" = "kmeans",
    "KMEANS"  = "kmeans",
    "MST-KNN" = "mst-knn",
    "MSTKNN"  = "mst-knn",
    "mst-knn"   # fallback por defecto
  )
} else {
  "mst-knn"   # valor por defecto cuando se ejecuta directamente
}

# =============================================================================
# 1. CARGAR CONJUNTO CORE SET (ARBOLES COMPLETOS) DESDE CACHE
#    Generado en 02_filtro_arboles_medioide.R
# =============================================================================
cat("--- [1] Cargando conjunto core set (arboles completos) desde cache ---\n")

ruta_cache_core_set <- file.path(DIR_CACHE, "conjunto_core_set.rds")
if (!file.exists(ruta_cache_core_set))
  stop("Falta: ", ruta_cache_core_set,
       "\nEjecuta primero 02_filtro_arboles_medioide.R")

bosque_324 <- readRDS(ruta_cache_core_set)
class(bosque_324) <- "multiPhylo"

cat(sprintf("  Arboles cargados: %d\n", length(bosque_324)))
cat(sprintf("  Ejemplo ID: %s\n", names(bosque_324)[1]))

# Guardamos los nombres reales para poder reasignarlos a la matriz RF
# mas adelante, por si RobinsonFoulds() no los conserva como dimnames
nombres_ids <- names(bosque_324)

# Verificar que todos los arboles tienen el mismo numero de hojas (core set)
n_hojas_ctrl <- sapply(bosque_324, function(t) length(t$tip.label))
cat(sprintf("  Hojas por arbol: min=%d max=%d (deben ser todas iguales)\n",
            min(n_hojas_ctrl), max(n_hojas_ctrl)))

if (min(n_hojas_ctrl) != max(n_hojas_ctrl)) {
  warning("Los arboles del conjunto core set no tienen todos el mismo numero ",
          "de hojas. Revisa el cache: ", ruta_cache_core_set)
}


# =============================================================================
# 2. CALCULAR MATRIZ RF 324x324
# =============================================================================
cat("\n--- [2] Calculando matriz RF 324x324 ---\n")

ruta_cache_324 <- file.path(DIR_CACHE, "matriz_rf_324.rds")

if (file.exists(ruta_cache_324)) {
  cat("  Matriz 324x324 encontrada en cache. Cargando...\n")
  mat_324 <- readRDS(ruta_cache_324)
} else {
  cat("  Calculando Distancia (puede tomar 1-2 min)...\n")
  t_mat <- system.time({
    dist_obj <- RobinsonFoulds(bosque_324, normalize = TRUE)
    mat_324  <- as.matrix(dist_obj)
  })
  saveRDS(mat_324, ruta_cache_324)
  cat(sprintf("  Calculado en %.1f s. Cache guardado.\n", t_mat["elapsed"]))
}

rm(bosque_324); gc(verbose = FALSE)
cat(sprintf("  Matriz: %d x %d\n", nrow(mat_324), ncol(mat_324)))
cat(sprintf("  Rango valores: [%.4f, %.4f]\n",
            min(mat_324[upper.tri(mat_324)]),
            max(mat_324[upper.tri(mat_324)])))

# --- Asegurar que la matriz tenga los nombres reales de los arboles ---
# RobinsonFoulds() devuelve un objeto "dist"; si este no trae la etiqueta
# "Labels", as.matrix() NO deja rownames en NULL: les asigna nombres
# genericos "1","2",...,"n". Por eso no basta con chequear is.null();
# forzamos siempre los nombres reales capturados en nombres_ids, que estan
# en el mismo orden en que se paso bosque_324 a RobinsonFoulds().
if (!identical(rownames(mat_324), nombres_ids)) {
  cat("  AVISO: mat_324 no tenia los nombres reales de los arboles (traia nombres genericos). Reasignando desde nombres_ids.\n")
  rownames(mat_324) <- nombres_ids
  colnames(mat_324) <- nombres_ids
}


# =============================================================================
# 3. CLUSTERING (clara, kmeans o mst-knn)
# =============================================================================
cat(sprintf("\n--- [3] Clustering %s sobre submatriz 324x324 ---\n", toupper(METODO_CLUSTERING)))

K_RANGO   <- 2:10
SEED      <- 42
MUESTRAS  <- 50

set.seed(SEED)
resultados_k <- list()
silhouettes_k <- numeric()

if (METODO_CLUSTERING %in% c("clara", "kmeans")) {
  # Calcular embedding MDS para tener un espacio Euclidiano válido
  N_DIMS <- min(20, nrow(mat_324) - 1)
  cat(sprintf("  Calculando embedding MDS (k=%d) para %s...\n", N_DIMS, toupper(METODO_CLUSTERING)))
  mds_coords <- cmdscale(as.dist(mat_324), k = N_DIMS)
  
  silhouettes_k <- numeric(length(K_RANGO))
  names(silhouettes_k) <- as.character(K_RANGO)
  
  for (k in K_RANGO) {
    res_k <- tryCatch({
      if (METODO_CLUSTERING == "clara") {
        clara(x = mds_coords, k = k, metric = "euclidean",
              samples  = MUESTRAS,
              sampsize = min(nrow(mds_coords), 40 + 2 * k),
              keep.data = FALSE, rngR = TRUE)
      } else {
        kmeans(x = mds_coords, centers = k, nstart = 25)
      }
    }, error = function(e) { cat("  ERROR k=", k, ":", e$message, "\n"); NULL })
    
    if (!is.null(res_k)) {
      resultados_k[[as.character(k)]] <- res_k
      
      # Calcular silhouette sobre la matriz de distancias ORIGINAL para ambos métodos
      if (METODO_CLUSTERING == "kmeans") {
        asignaciones_temp <- res_k$cluster
      } else {
        asignaciones_temp <- res_k$clustering
      }
      
      sil <- cluster::silhouette(asignaciones_temp, as.dist(mat_324))
      sil_avg <- mean(sil[, 3])
      
      silhouettes_k[as.character(k)] <- sil_avg
      cat(sprintf("  k=%2d  Silhouette=%.4f\n", k, sil_avg))
    }
  }
  
  k_optimo <- as.integer(names(which.max(silhouettes_k)))
  cat(sprintf("\n  K optimo: %d (Silhouette = %.4f)\n",
              k_optimo, silhouettes_k[as.character(k_optimo)]))
  
  if (METODO_CLUSTERING == "clara") {
    clustering_final <- setNames(
      as.integer(resultados_k[[as.character(k_optimo)]]$clustering),
      rownames(mat_324)
    )
  } else {
    clustering_final <- setNames(
      as.integer(resultados_k[[as.character(k_optimo)]]$cluster),
      rownames(mat_324)
    )
  }
  
  sil_df <- data.frame(
    k          = K_RANGO,
    Silhouette = as.numeric(silhouettes_k),
    stringsAsFactors = FALSE
  )
  
} else if (METODO_CLUSTERING == "mst-knn") {
  mst_res <- mstknnclust::mst.knn(mat_324)
  k_optimo <- mst_res$cnumber
  
  clustering_final <- setNames(
    as.integer(mst_res$cluster),
    names(mst_res$cluster)
  )
  k_inicial_mst <- k_optimo
  cat(sprintf("  MST-kNN inicial: %d clusteres, %d arboles asignados\n",
              k_inicial_mst, length(clustering_final)))

  # Mismo procedimiento que el pipeline principal (script 07): subdivisión
  # iterativa con PAM y PARAMS_SUBDIVISION sobre la partición MST-kNN.
  res_sub_ctrl <- subdividir_iterativo(clustering_final, mat_324,
                                       params = PARAMS_SUBDIVISION, verbose = TRUE)
  clustering_final <- renumerar_clusters(res_sub_ctrl$estado)
  k_optimo <- length(unique(clustering_final))
  
  # Calcular silhouette para el mst-knn optimo
  sil <- cluster::silhouette(clustering_final, as.dist(mat_324[names(clustering_final), names(clustering_final)]))
  silhouettes_k <- setNames(mean(sil[, 3]), as.character(k_optimo))
  
  cat(sprintf("\n  K optimo: %d (Silhouette = %.4f)\n",
              k_optimo, silhouettes_k[as.character(k_optimo)]))
  
  sil_df <- data.frame(
    k          = k_optimo,
    Silhouette = as.numeric(silhouettes_k),
    stringsAsFactors = FALSE
  )
}

# Tabla de asignaciones
asig_df <- data.frame(
  Arbol   = names(clustering_final),
  Cluster = clustering_final,
  stringsAsFactors = FALSE
)
asig_df <- asig_df[order(asig_df$Cluster), ]
rownames(asig_df) <- NULL

tamanos <- as.data.frame(table(Cluster = asig_df$Cluster))
tamanos$Cluster <- as.integer(as.character(tamanos$Cluster))
colnames(tamanos)[2] <- "Tamano"
cat("  Tamanos de clusteres:\n")
print(tamanos)

# Silhouette por k — tabla
sil_df <- data.frame(
  k          = sil_df$k,
  Silhouette = as.numeric(sil_df$Silhouette),
  stringsAsFactors = FALSE
)

# Exportar clustering
wb_cl <- createWorkbook()
wb_cl <- agregar_hoja_formateada(wb_cl, "Asignaciones",
                                 paste0("Asignaciones Finales — 324 arboles completos (k=", k_optimo, ")"),
                                 asig_df, anchos_col = "auto")
wb_cl <- agregar_hoja_formateada(wb_cl, "Tamanos",
                                 "Tamanos de Clusteres",
                                 tamanos, anchos_col = "auto")
wb_cl <- agregar_hoja_formateada(wb_cl, "Silhouette_por_k",
                                 "Silhouette promedio por k",
                                 sil_df, anchos_col = "auto")

ruta_cl <- file.path(DIR_EVALUACION,
                     paste0("control_324_clustering_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb_cl, ruta_cl, overwrite = TRUE)
cat("  Clustering guardado:", ruta_cl, "\n")

rm(resultados_k, mat_324); gc(verbose = FALSE)


# =============================================================================
# 4. CONVERSION NCBI -> HGNC (usando cache existente)
# =============================================================================
cat("\n--- [4] Mapeando Gene IDs a HGNC ---\n")

ruta_cache_hgnc <- file.path(DIR_CACHE, "hgnc_conversion.rds")
if (!file.exists(ruta_cache_hgnc))
  stop("No se encontro el cache HGNC: ", ruta_cache_hgnc,
       "\nEjecuta primero 08_etiquetas.R")

hgnc_df <- readRDS(ruta_cache_hgnc)
cat(sprintf("  HGNC cache cargado: %d entradas\n", nrow(hgnc_df)))

# Extraer Gene_ID del nombre del arbol (numero antes del primer _)
asig_df$Gene_ID <- sub("^(\\d+)_.*$", "\\1", asig_df$Arbol)

# Unir
genes_ctrl <- merge(asig_df, hgnc_df[, c("Gene_ID", "HGNC_Symbol")],
                    by = "Gene_ID", all.x = TRUE)
genes_ctrl <- genes_ctrl[order(genes_ctrl$Cluster), ]
rownames(genes_ctrl) <- NULL

n_hgnc <- sum(!is.na(genes_ctrl$HGNC_Symbol))
cat(sprintf("  Con simbolo HGNC: %d de %d (%.1f%%)\n",
            n_hgnc, nrow(genes_ctrl),
            100 * n_hgnc / nrow(genes_ctrl)))


# =============================================================================
# 5. ENRIQUECIMIENTO FUNCIONAL POR CLUSTER
# =============================================================================
cat("\n--- [5] Enriquecimiento funcional (gprofiler2) ---\n")

# Mismos parámetros que el pipeline principal (PARAMS_ENRIQUECIMIENTO):
# fuentes GO:BP/MF/CC, FDR < 0.05, intersección >= 3 y clústeres con >= 15 genes.
PARAMS_CTRL    <- PARAMS_ENRIQUECIMIENTO
ORGANISMO      <- PARAMS_CTRL$organismo
FUENTES        <- PARAMS_CTRL$fuentes
P_UMBRAL       <- PARAMS_CTRL$umbral_fdr
MIN_GENES      <- PARAMS_CTRL$min_genes_cluster   # mínimo de genes para analizar un clúster

clusters_unicos <- sort(unique(asig_df$Cluster))
cat(sprintf("  Clusters a analizar: %d\n", length(clusters_unicos)))

# Cache de enriquecimiento especifico para el control 324
dir_cache_ctrl <- file.path(DIR_CACHE, "enrichment_324")
if (!dir.exists(dir_cache_ctrl))
  dir.create(dir_cache_ctrl, recursive = TRUE)

VERSION_GPROFILER <- obtener_version_gprofiler(ORGANISMO)
cat(sprintf("  g:Profiler version: %s\n", VERSION_GPROFILER))

# Se calculan DOS fondos y se reportan ambos (hallazgo M7):
#   - corpus : todos los genes del corpus con símbolo (el mismo fondo del
#              pipeline principal). Es el resultado principal de este script.
#   - control: solo los genes del grupo de control. Responde si, DENTRO de los
#              árboles completos, un clúster concentra alguna función.
universo_hgnc <- unique(na.omit(hgnc_df$HGNC_Symbol))
universo_hgnc <- universo_hgnc[universo_hgnc != ""]

universo_ctrl <- unique(na.omit(genes_ctrl$HGNC_Symbol))
universo_ctrl <- universo_ctrl[universo_ctrl != ""]
cat(sprintf("  Fondo corpus: %d genes | fondo control: %d genes\n",
            length(universo_hgnc), length(universo_ctrl)))

resultados_enrich <- list()
resumen_enrich    <- data.frame()

for (cid in clusters_unicos) {
  simbolos_cid <- genes_ctrl$HGNC_Symbol[
    genes_ctrl$Cluster == cid & !is.na(genes_ctrl$HGNC_Symbol)
  ]
  simbolos_cid <- simbolos_cid[simbolos_cid != ""]
  
  if (length(simbolos_cid) < MIN_GENES) {
    cat(sprintf("  Cluster %d: menos de %d genes. Saltando.\n", cid, MIN_GENES))
    res_cid <- NULL
  } else {
    # Función común de 00_funciones_globales.R: reintentos ante errores de la
    # API, caché direccionado por contenido (hash de genes + fondo + parámetros
    # + versión de g:Profiler) y validación de query_size. El caché ya no
    # depende del número de cluster.
    res_bruto <- enriquecer_con_cache(
      genes      = simbolos_cid,
      universo   = universo_hgnc,
      dir_cache  = dir_cache_ctrl,
      params     = PARAMS_CTRL,
      version_gp = VERSION_GPROFILER,
      evcodes    = FALSE,
      etiqueta   = paste("control 324, cluster", cid)
    )
    cat(sprintf("  Cluster %d: %d genes HGNC, %d terminos (%s)\n",
                cid, length(simbolos_cid), nrow(res_bruto), attr(res_bruto, "origen")))
    if (nrow(res_bruto) == 0) {
      res_cid <- NULL
    } else {
      res_cid <- res_bruto
      res_cid$Cluster <- cid
      res_cid <- res_cid[order(res_cid$p_value), ]
    }
  }

  resultados_enrich[[as.character(cid)]] <- res_cid
  
  resumen_enrich <- rbind(resumen_enrich, data.frame(
    Cluster        = cid,
    N_Genes_Input  = nrow(genes_ctrl[genes_ctrl$Cluster == cid, ]),
    N_Genes_HGNC   = length(simbolos_cid),
    N_Terminos_Sig = if (!is.null(res_cid)) nrow(res_cid) else 0L,
    N_GO_BP        = if (!is.null(res_cid)) sum(res_cid$source == "GO:BP") else 0L,
    N_GO_MF        = if (!is.null(res_cid)) sum(res_cid$source == "GO:MF") else 0L,
    N_GO_CC        = if (!is.null(res_cid)) sum(res_cid$source == "GO:CC") else 0L,
    Top_Termino    = if (!is.null(res_cid) && nrow(res_cid) > 0)
      res_cid$term_name[1] else "—",
    stringsAsFactors = FALSE
  ))
}

n_clusters_sig <- sum(resumen_enrich$N_Terminos_Sig > 0)
n_terminos_tot <- sum(resumen_enrich$N_Terminos_Sig)
n_clusters_analizados <- sum(resumen_enrich$N_Genes_HGNC >= MIN_GENES)

# -----------------------------------------------------------------------------
# Segundo fondo: solo los genes del grupo de control
# -----------------------------------------------------------------------------
cat("\n  Enriquecimiento con fondo = genes del control\n")
resumen_fondo_ctrl  <- data.frame()
terminos_fondo_ctrl <- list()

for (cid in clusters_unicos) {
  simbolos_cid <- genes_ctrl$HGNC_Symbol[
    genes_ctrl$Cluster == cid & !is.na(genes_ctrl$HGNC_Symbol)
  ]
  simbolos_cid <- simbolos_cid[simbolos_cid != ""]

  n_term_cid <- 0L
  top_cid    <- "—"
  if (length(simbolos_cid) >= MIN_GENES) {
    res_fc <- enriquecer_con_cache(
      genes      = simbolos_cid,
      universo   = universo_ctrl,
      dir_cache  = dir_cache_ctrl,
      params     = PARAMS_CTRL,
      version_gp = VERSION_GPROFILER,
      evcodes    = FALSE,
      etiqueta   = paste("control 324 (fondo control), cluster", cid)
    )
    n_term_cid <- nrow(res_fc)
    if (n_term_cid > 0) {
      res_fc$Cluster <- cid
      res_fc <- res_fc[order(res_fc$p_value), ]
      top_cid <- res_fc$term_name[1]
      terminos_fondo_ctrl[[as.character(cid)]] <- res_fc
    }
    cat(sprintf("  Cluster %d: %d genes, %d terminos\n", cid, length(simbolos_cid), n_term_cid))
  }

  resumen_fondo_ctrl <- rbind(resumen_fondo_ctrl, data.frame(
    Cluster        = cid,
    N_Genes_HGNC   = length(simbolos_cid),
    Analizado      = length(simbolos_cid) >= MIN_GENES,
    N_Terminos_Sig = n_term_cid,
    Top_Termino    = top_cid,
    stringsAsFactors = FALSE
  ))
}
n_terminos_fondo_ctrl <- sum(resumen_fondo_ctrl$N_Terminos_Sig)
cat(sprintf("  Total terminos con fondo control: %d\n", n_terminos_fondo_ctrl))
cat(sprintf("\n  Clusters con terminos GO significativos: %d de %d\n",
            n_clusters_sig, length(clusters_unicos)))
cat(sprintf("  Total terminos significativos: %d\n", n_terminos_tot))


# =============================================================================
# 6. GRAFICO DE BURBUJAS
# =============================================================================
cat("\n--- [6] Generando grafico de burbujas ---\n")

resultados_df <- do.call(rbind,
                         Filter(Negate(is.null), resultados_enrich))
if (!is.null(resultados_df)) rownames(resultados_df) <- NULL

ruta_png <- file.path(DIR_EVALUACION,
                      paste0("control_324_burbujas_", NOMBRE_BDD, ".png"))

if (!is.null(resultados_df) && nrow(resultados_df) > 0) {
  
  # Filtrar a GO:BP
  gobp <- resultados_df[resultados_df$source == "GO:BP", ]
  
  if (nrow(gobp) > 0) {
    # Top 20 términos por clúster según p_value
    gobp_plot <- do.call(rbind, lapply(split(gobp, gobp$Cluster), function(df_cluster) {
      head(df_cluster[order(df_cluster$p_value), ], 20)
    }))
    rownames(gobp_plot) <- NULL
    
    # Truncar nombres
    gobp_plot$term_short <- ifelse(
      nchar(gobp_plot$term_name) > 45,
      paste0(substr(gobp_plot$term_name, 1, 42), "..."),
      gobp_plot$term_name
    )
    gobp_plot$log10_fdr  <- -log10(gobp_plot$p_value)
    gobp_plot$Cluster    <- factor(gobp_plot$Cluster)
    
    p_burbuja <- ggplot(gobp_plot,
                        aes(x = Cluster,
                            y = reorder(term_short, log10_fdr),
                            size = intersection_size,
                            color = log10_fdr)) +
      geom_point(alpha = 0.85) +
      scale_color_gradient(low = "#74C4DE", high = "#C0392B",
                           name = expression(-log[10](FDR))) +
      scale_size_continuous(name = "Genes en\ntermino", range = c(2, 9)) +
      labs(
        title    = "Control: enriquecimiento GO:BP en los 324 arboles sin injerto",
        subtitle = sprintf(
          "k = %d clusteres | %d terminos GO:BP en total (%d burbujas ilustradas) | n = 324 arboles (190 sp. completas)",
          k_optimo, nrow(gobp), nrow(gobp_plot)
        ),
        x        = "Cluster",
        y        = NULL,
        caption  = paste0(
          "FDR < 0.05 (gprofiler2) | Grupo de control: arboles completos, sin injerto\n",
          "Mismo procedimiento y parametros que el pipeline principal; fondo = genes del corpus."
        )
      ) +
      theme_minimal(base_size = 11) +
      theme(
        plot.title    = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(color = "gray40", size = 9),
        plot.caption  = element_text(color = "gray60", size = 8),
        axis.text.y   = element_text(size = 8),
        legend.position = "right"
      )
    
    ggsave(ruta_png, plot = p_burbuja,
           width = 10,
           height = max(6, length(unique(gobp_plot$term_short)) * 0.38 + 3),
           dpi = 300)
    cat("  Grafico guardado:", ruta_png, "\n")
  } else {
    cat("  Sin terminos GO:BP para graficar.\n")
  }
} else {
  cat("  Sin terminos significativos en ningun cluster.\n")
}


# =============================================================================
# 7. EXPORTAR EXCEL DE ENRIQUECIMIENTO
# =============================================================================
cat("\n--- [7] Exportando Excel de enriquecimiento ---\n")

wb_en <- createWorkbook()
wb_en <- agregar_hoja_formateada(wb_en, "Resumen",
                                 paste0("Resumen enriquecimiento — 324 arboles completos (k=", k_optimo, ")"),
                                 resumen_enrich, anchos_col = "auto")

if (!is.null(resultados_df) && nrow(resultados_df) > 0) {
  cols_keep <- intersect(
    c("Cluster", "source", "term_id", "term_name", "p_value",
      "intersection_size", "term_size", "query_size"),
    colnames(resultados_df)
  )
  wb_en <- agregar_hoja_formateada(wb_en, "Todos_Terminos",
                                   "Todos los terminos significativos",
                                   resultados_df[, cols_keep], anchos_col = "auto")
  
  for (cid in names(resultados_enrich)) {
    res_cid <- resultados_enrich[[cid]]
    if (is.null(res_cid) || nrow(res_cid) == 0) next
    nombre_h <- paste0("Cluster_", cid)
    wb_en <- agregar_hoja_formateada(wb_en, nombre_h,
                                     paste0("Cluster ", cid, " — ", nrow(res_cid), " terminos"),
                                     res_cid[, cols_keep], anchos_col = "auto")
  }
}

# Resultados con el segundo fondo (genes del control)
wb_en <- agregar_hoja_formateada(wb_en, "Fondo_control_resumen",
                                 "Resumen con fondo = genes del grupo de control",
                                 resumen_fondo_ctrl, anchos_col = "auto")
if (length(terminos_fondo_ctrl) > 0) {
  terminos_fc_df <- do.call(rbind, terminos_fondo_ctrl)
  rownames(terminos_fc_df) <- NULL
  cols_fc <- intersect(c("Cluster", "source", "term_id", "term_name", "p_value",
                         "intersection_size", "term_size", "query_size"),
                       colnames(terminos_fc_df))
  wb_en <- agregar_hoja_formateada(wb_en, "Fondo_control_terminos",
                                   "Terminos significativos con fondo = genes del control",
                                   terminos_fc_df[, cols_fc], anchos_col = "auto")
}

ruta_en <- file.path(DIR_EVALUACION,
                     paste0("control_324_enrichment_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb_en, ruta_en, overwrite = TRUE)
cat("  Excel guardado:", ruta_en, "\n")


# =============================================================================
# 8. CSV RESUMEN
# =============================================================================
cat("\n--- [8] Resumen ---\n")

resumen_csv <- data.frame(
  Metrica = c("n_arboles_control", "n_arboles_con_hgnc",
              "k_optimo", "silhouette_k_optimo",
              "n_clusters_con_go_sig", "n_clusters_total",
              "n_terminos_gobp_sig", "n_terminos_total_sig"),
  Valor   = c(nrow(asig_df),
              n_hgnc,
              k_optimo,
              round(silhouettes_k[as.character(k_optimo)], 4),
              n_clusters_sig,
              length(clusters_unicos),
              if (!is.null(resultados_df) && nrow(resultados_df) > 0)
                sum(resultados_df$source == "GO:BP") else 0L,
              n_terminos_tot),
  stringsAsFactors = FALSE
)

resumen_csv <- rbind(resumen_csv, data.frame(
  Metrica = c("n_clusters_analizados_min_genes", "min_genes_cluster",
              "n_terminos_total_sig_fondo_control",
              "n_genes_fondo_corpus", "n_genes_fondo_control",
              "version_gprofiler"),
  Valor   = c(n_clusters_analizados, MIN_GENES,
              n_terminos_fondo_ctrl,
              length(universo_hgnc), length(universo_ctrl),
              VERSION_GPROFILER),
  stringsAsFactors = FALSE
))

ruta_csv <- file.path(DIR_EVALUACION,
                      paste0("control_324_resumen_", NOMBRE_BDD, ".csv"))
write.csv(resumen_csv, ruta_csv, row.names = FALSE)
cat("  CSV guardado:", ruta_csv, "\n")

cat("=============================================================")
cat(" RESULTADO FINAL")
cat("=============================================================")

cat(sprintf("  Arboles analizados   : %d (100%% completos, sin injerto)\n",
            nrow(asig_df)))
cat(sprintf("  k optimo             : %d (Silhouette = %.4f)\n",
            k_optimo, silhouettes_k[as.character(k_optimo)]))
cat(sprintf("  Clusters con GO sig  : %d / %d\n",
            n_clusters_sig, length(clusters_unicos)))
cat(sprintf("  Terminos sig totales : %d\n", n_terminos_tot))

cat("\n=== COMPLETADO ===\n")