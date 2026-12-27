# =============================================================================
# ANÁLISIS DE ENRIQUECIMIENTO FUNCIONAL — gprofiler2
# GO terms, KEGG, Reactome por cluster
# =============================================================================
library(gprofiler2)
library(openxlsx)
library(ggplot2)
library(patchwork)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
# Los parámetros del enriquecimiento viven en 00_funciones_globales.R
# (PARAMS_ENRIQUECIMIENTO) y son los mismos que usa el modelo nulo (script 12).
PARAMS            <- PARAMS_ENRIQUECIMIENTO
ORGANISMO         <- PARAMS$organismo
FUENTES           <- PARAMS$fuentes
P_VALOR_UMBRAL    <- PARAMS$umbral_fdr          # umbral de significancia (FDR intra-clúster)
MIN_GENES_TERMINO <- PARAMS$min_interseccion    # mínimo de genes del cluster en el término
MIN_GENES_CLUSTER <- PARAMS$min_genes_cluster   # mínimo de genes para analizar un cluster
MAX_TERMINOS_PLOT <- 15                         # top N términos a graficar por cluster

algoritmo <- resolver_algoritmo()

# =============================================================================
# 1. CARGAR TABLA DE GENES AGRUPADOS
# =============================================================================
cat("=== CARGANDO GENES AGRUPADOS ===\n")

# Tabla canónica gen -> símbolo -> clúster generada por 08_etiquetas.R
genes_df <- cargar_genes_clusters()

genes_df$Arbol       <- as.character(genes_df$Arbol)
genes_df$HGNC_Symbol <- as.character(genes_df$HGNC_Symbol)

# Columna de clustering: se detiene con error si no existe (no se sustituye)
COL_CLUSTER <- resolver_columna_cluster(colnames(genes_df), algoritmo)

clusters_unicos <- sort(unique(na.omit(genes_df[[COL_CLUSTER]])))
cat(sprintf("Clusters a analizar : %d\n", length(clusters_unicos)))
cat(sprintf("Genes totales       : %d\n", nrow(genes_df)))
cat(sprintf("Con símbolo HGNC    : %d\n", sum(!is.na(genes_df$HGNC_Symbol))))

# =============================================================================
# 2. FORMATO DE LA TABLA DE UN CLUSTER
#    La consulta a g:Profiler, los reintentos, el caché y la validación están
#    en 00_funciones_globales.R (enriquecer_con_cache / consultar_gost).
# =============================================================================
formatear_resultado_cluster <- function(res_df, cluster_id, n_genes) {

  if (is.null(res_df) || nrow(res_df) == 0) return(NULL)

  res_df$Cluster         <- cluster_id
  res_df$N_Genes_Cluster <- n_genes

  cols_exportar <- c("Cluster", "N_Genes_Cluster", "source", "term_id",
                     "term_name", "p_value",
                     "intersection_size", "term_size", "query_size",
                     "effective_domain_size", "intersection")

  cols_exportar <- cols_exportar[cols_exportar %in% colnames(res_df)]
  res_df        <- res_df[, cols_exportar]

  colnames(res_df)[colnames(res_df) == "source"]           <- "Fuente"
  colnames(res_df)[colnames(res_df) == "term_id"]          <- "Term_ID"
  colnames(res_df)[colnames(res_df) == "term_name"]        <- "Termino"
  colnames(res_df)[colnames(res_df) == "p_value"]          <- "FDR"
  colnames(res_df)[colnames(res_df) == "intersection_size"]<- "N_Genes_en_Termino"
  colnames(res_df)[colnames(res_df) == "term_size"]        <- "Tamano_Termino"
  colnames(res_df)[colnames(res_df) == "query_size"]       <- "Tamano_Query"
  colnames(res_df)[colnames(res_df) == "intersection"]     <- "Genes_en_Termino"

  res_df <- res_df[order(res_df$FDR), ]
  rownames(res_df) <- NULL

  return(res_df)
}

# =============================================================================
# 3. EJECUTAR ENRIQUECIMIENTO — con caché por cluster
# =============================================================================
cat("\n=== EJECUTANDO ENRIQUECIMIENTO FUNCIONAL ===\n")
cat(sprintf("Fuentes    : %s\n", paste(FUENTES, collapse = ", ")))
cat(sprintf("FDR umbral : %.2f\n", P_VALOR_UMBRAL))
cat(sprintf("Min genes  : %d\n", MIN_GENES_TERMINO))

universo_hgnc <- unique(na.omit(genes_df$HGNC_Symbol))
universo_hgnc <- universo_hgnc[universo_hgnc != ""]
cat(sprintf("Fondo (bg) : %d genes únicos\n\n", length(universo_hgnc)))

dir_cache_enrich <- file.path(DIR_CACHE, "enrichment")
if (!dir.exists(dir_cache_enrich)) dir.create(dir_cache_enrich, recursive = TRUE)

VERSION_GPROFILER <- obtener_version_gprofiler(ORGANISMO)
cat(sprintf("g:Profiler : versión %s\n\n", VERSION_GPROFILER))

# Listas de genes por cluster con el criterio común (el mismo del script 12)
listas_cluster <- construir_listas_cluster(genes_df$HGNC_Symbol,
                                           genes_df[[COL_CLUSTER]],
                                           MIN_GENES_CLUSTER)
n_clusters_analizados <- length(listas_cluster)
n_desde_cache         <- 0L
cat(sprintf("Clusters con >= %d genes (analizados): %d de %d\n\n",
            MIN_GENES_CLUSTER, n_clusters_analizados, length(clusters_unicos)))

resultados_todos <- list()
resumen_enrich   <- data.frame()
tiempo_total     <- proc.time()

for (cid in clusters_unicos) {

  clave_cid <- as.character(cid)

  simbolos_cid <- genes_df$HGNC_Symbol[
    !is.na(genes_df[[COL_CLUSTER]]) & genes_df[[COL_CLUSTER]] == cid
  ]

  if (!clave_cid %in% names(listas_cluster)) {
    cat(sprintf("  Cluster %s: Omitido (n=%d < %d genes)\n", cid, sum(!is.na(simbolos_cid)), MIN_GENES_CLUSTER))
    res_cid <- NULL
  } else {
    # Caché direccionado por contenido: la clave es un hash de los genes, el
    # fondo, los parámetros y la versión de g:Profiler (no el número de cluster).
    res_bruto <- enriquecer_con_cache(
      genes      = listas_cluster[[clave_cid]],
      universo   = universo_hgnc,
      dir_cache  = dir_cache_enrich,
      params     = PARAMS,
      version_gp = VERSION_GPROFILER,
      evcodes    = TRUE,
      etiqueta   = paste("cluster", cid)
    )
    origen <- attr(res_bruto, "origen")
    if (identical(origen, "cache")) n_desde_cache <- n_desde_cache + 1L
    cat(sprintf("  Cluster %s: %d genes, %d términos (%s)\n",
                cid, length(listas_cluster[[clave_cid]]), nrow(res_bruto), origen))

    res_cid <- formatear_resultado_cluster(res_bruto, cid,
                                           length(listas_cluster[[clave_cid]]))
  }

  resultados_todos[[as.character(cid)]] <- res_cid
  
  # Fila de resumen
  resumen_enrich <- rbind(resumen_enrich, data.frame(
    Cluster           = cid,
    N_Genes_Input     = length(simbolos_cid),
    N_Genes_HGNC      = sum(!is.na(simbolos_cid)),
    N_Terminos_Sig    = if (!is.null(res_cid)) nrow(res_cid) else 0,
    N_GO_BP           = if (!is.null(res_cid)) sum(res_cid$Fuente == "GO:BP") else 0,
    N_GO_MF           = if (!is.null(res_cid)) sum(res_cid$Fuente == "GO:MF") else 0,
    N_GO_CC           = if (!is.null(res_cid)) sum(res_cid$Fuente == "GO:CC") else 0,
    Top_Termino       = if (!is.null(res_cid) && nrow(res_cid) > 0)
      res_cid$Termino[1] else "—",
    stringsAsFactors = FALSE
  ))
}

tiempo_total <- as.numeric(proc.time() - tiempo_total)[3]
cat(sprintf("\nEnriquecimiento completado en %.1f segundos.\n", tiempo_total))

# Tabla combinada de todos los clusters
lista_validos <- Filter(Negate(is.null), resultados_todos)

if (length(lista_validos) > 0) {
  resultados_df <- do.call(rbind, lista_validos)
  rownames(resultados_df) <- NULL
  n_terminos_totales <- nrow(resultados_df)
} else {
  # Crear un dataframe dummy con la estructura para no romper scripts downstream
  resultados_df <- data.frame(
    Cluster = character(), N_Genes_Cluster = numeric(), Fuente = character(),
    Term_ID = character(), Termino = character(), FDR = numeric(),
    N_Genes_en_Termino = numeric(), Tamano_Termino = numeric(),
    Tamano_Query = numeric(), effective_domain_size = numeric(),
    Genes_en_Termino = character(), stringsAsFactors = FALSE
  )
  n_terminos_totales <- 0
}

cat(sprintf("Clusters analizados (>= %d genes)     : %d de %d\n",
            MIN_GENES_CLUSTER, n_clusters_analizados, length(clusters_unicos)))
cat(sprintf("Clusters con términos significativos: %d\n",
            sum(resumen_enrich$N_Terminos_Sig > 0)))
cat(sprintf("Total términos (FDR < %.2f)          : %d\n",
            P_VALOR_UMBRAL, n_terminos_totales))
cat(sprintf("Resultados leídos desde caché        : %d de %d\n",
            n_desde_cache, n_clusters_analizados))

# Resumen canónico para que el modelo nulo (script 12) verifique que su valor
# "real" coincide con el de este script.
saveRDS(list(
  col_cluster           = COL_CLUSTER,
  n_clusters_analizados = n_clusters_analizados,
  n_terminos_total      = n_terminos_totales,
  n_terminos_bp         = sum(resultados_df$Fuente == "GO:BP"),
  version_gprofiler     = VERSION_GPROFILER,
  params                = PARAMS,
  fecha                 = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
), file.path(DIR_CACHE, "enriquecimiento_resumen_real.rds"))

# =============================================================================
# 4. GRÁFICOS — top términos por cluster (solo clusters con resultados)
# =============================================================================
cat("\n=== GENERANDO GRÁFICOS ===\n")

dir_graficos <- file.path(DIR_EVALUACION, paste0("enrichment_plots_", gsub("-","",tolower(algoritmo))))
if (!dir.exists(dir_graficos)) dir.create(dir_graficos, recursive = TRUE)

# Paleta por fuente
paleta_fuentes <- c(
  "GO:BP" = "#4DAF4A",
  "GO:MF" = "#377EB8",
  "GO:CC" = "#984EA3"
)

clusters_con_resultados <- names(Filter(Negate(is.null), resultados_todos))

for (cid in clusters_con_resultados) {
  
  res_plot <- resultados_todos[[cid]]
  if (is.null(res_plot) || nrow(res_plot) == 0) next
  
  # Top N términos por FDR
  res_plot <- res_plot[order(res_plot$FDR), ]
  res_plot <- head(res_plot, MAX_TERMINOS_PLOT)
  
  # Truncar nombres largos
  res_plot$Termino_corto <- ifelse(
    nchar(res_plot$Termino) > 50,
    paste0(substr(res_plot$Termino, 1, 47), "..."),
    res_plot$Termino
  )
  
  # Desambiguar duplicados añadiendo sufijo con Term_ID
  duplicados <- duplicated(res_plot$Termino_corto) |
    duplicated(res_plot$Termino_corto, fromLast = TRUE)
  
  res_plot$Termino_corto[duplicados] <- paste0(
    res_plot$Termino_corto[duplicados], " [", res_plot$Term_ID[duplicados], "]"
  )
  
  # Truncar de nuevo si el sufijo alargó demasiado
  res_plot$Termino_corto <- ifelse(
    nchar(res_plot$Termino_corto) > 65,
    paste0(substr(res_plot$Termino_corto, 1, 55), "...[",
           res_plot$Term_ID, "]"),
    res_plot$Termino_corto
  )
  
  res_plot$Termino_corto <- factor(res_plot$Termino_corto,
                                   levels = rev(unique(res_plot$Termino_corto)))
  res_plot$log10_FDR     <- -log10(res_plot$FDR)
  
  p_enrich <- ggplot(res_plot,
                     aes(x = log10_FDR, y = Termino_corto,
                         fill = Fuente, size = N_Genes_en_Termino)) +
    geom_point(shape = 21, alpha = 0.85) +
    scale_fill_manual(values = paleta_fuentes, name = "Fuente") +
    scale_size_continuous(name = "Genes en\ntérmino", range = c(3, 10)) +
    geom_vline(xintercept = -log10(P_VALOR_UMBRAL),
               linetype = "dashed", color = "gray50", linewidth = 0.5) +
    labs(
      title    = paste0("Enriquecimiento Funcional — Cluster ", cid),
      subtitle = sprintf("Top %d términos  |  FDR < %.2f  |  %d genes input",
                         nrow(res_plot), P_VALOR_UMBRAL,
                         resumen_enrich$N_Genes_HGNC[resumen_enrich$Cluster == cid]),
      x        = expression(-log[10](FDR)),
      y        = NULL,
      caption  = paste0("Fuentes: ", paste(FUENTES, collapse = ", "))
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title    = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(color = "gray40", size = 9),
      plot.caption  = element_text(color = "gray60", size = 8),
      legend.position = "right",
      axis.text.y   = element_text(size = 8)
    )
  
  ruta_plot <- file.path(dir_graficos,
                         paste0("enrichment_cluster_", cid, "_",
                                NOMBRE_BDD, ".png"))
  ggsave(ruta_plot, plot = p_enrich,
         width = 10, height = max(5, nrow(res_plot) * 0.4 + 2),
         dpi = 300)
}

cat(sprintf("Gráficos guardados en: %s\n", dir_graficos))

# =============================================================================
# 5. EXPORTAR EXCEL
# =============================================================================
cat("\n=== EXPORTANDO RESULTADOS ===\n")

wb <- createWorkbook()

# Hoja 1: Resumen por cluster
wb <- agregar_hoja_formateada(wb, "Resumen",
                              paste0("Resumen de Enriquecimiento por Cluster — ",
                                     NOMBRE_BDD),
                              resumen_enrich,
                              anchos_col = "auto")

# Hoja 2: Todos los términos combinados
wb <- agregar_hoja_formateada(wb, "Todos_los_Terminos",
                              paste0("Términos Significativos — Todos los Clusters",
                                     " (FDR < ", P_VALOR_UMBRAL, ")"),
                              resultados_df,
                              anchos_col = "auto")

# Hojas individuales por cluster (solo los que tienen resultados)
for (cid in clusters_con_resultados) {
  res_cid <- resultados_todos[[cid]]
  if (is.null(res_cid) || nrow(res_cid) == 0) next
  
  nombre_hoja <- paste0("Cluster_", cid)
  if (nchar(nombre_hoja) > 31) nombre_hoja <- substr(nombre_hoja, 1, 31)
  
  wb <- agregar_hoja_formateada(
    wb           = wb,
    nombre_hoja  = nombre_hoja,
    titulo_tabla = paste0("Enriquecimiento Cluster ", cid,
                          " — ", nrow(res_cid), " términos significativos"),
    datos        = res_cid,
    anchos_col   = "auto"
  )
}

# Hoja de parámetros
parametros_df <- data.frame(
  Parametro = c("organismo", "fuentes", "fdr_umbral", "min_genes_termino",
                "min_genes_cluster", "col_cluster", "n_clusters_total",
                "n_clusters_analizados", "n_clusters_con_resultados",
                "n_terminos_fdr",
                "version_gprofiler", "resultados_desde_cache", "tiempo_total_s"),
  Valor     = c(ORGANISMO, paste(FUENTES, collapse = ", "),
                P_VALOR_UMBRAL, MIN_GENES_TERMINO,
                MIN_GENES_CLUSTER, COL_CLUSTER, length(clusters_unicos),
                n_clusters_analizados, length(clusters_con_resultados),
                n_terminos_totales,
                VERSION_GPROFILER, n_desde_cache, round(tiempo_total, 1))
)

wb <- agregar_hoja_formateada(wb, "Parametros",
                              "Parámetros del Análisis",
                              parametros_df,
                              anchos_col = c(30, 40))

ruta_excel <- file.path(DIR_EVALUACION,
                        paste0("enrichment_funcional_", gsub("-","",tolower(algoritmo)), "_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb, ruta_excel, overwrite = TRUE)
cat("Excel guardado:", ruta_excel, "\n")
cat("\n=== COMPLETADO ===\n")