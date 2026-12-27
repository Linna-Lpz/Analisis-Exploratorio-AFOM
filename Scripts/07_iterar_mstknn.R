# =============================================================================
# 07_iterar_mstknn.R
# SUBDIVISIÓN ITERATIVA CON PAM SOBRE LA PARTICIÓN MST-kNN
#
# QUÉ HACE (configuración actual, PARAMS_SUBDIVISION en 00_funciones_globales.R):
#   - Punto de partida: asignaciones de MST-kNN (escenario automático, k = 5).
#     MST-kNN deja casi todos los árboles en un solo clúster; la partición
#     final la produce esta subdivisión, no MST-kNN.
#   - Todo clúster con más de tamano_max (200) árboles se divide en dos con
#     PAM sobre su submatriz RF.
#   - delta_sil = -999: el criterio de Silhouette está DESACTIVADO. Los cortes
#     se aplican aunque su Silhouette sea negativa.
#   - El proceso termina cuando no quedan clústeres grandes o al alcanzar
#     max_iteraciones (30). Con estos datos termina por el tope.
#   - Clústeres con menos de tamano_min_duro (15) árboles no se subdividen ni
#     se usan en el enriquecimiento funcional.
#   - El efecto de estas decisiones se mide en 20_experimento_E1_subdivision.R.
# =============================================================================
library(cluster)      # pam(), silhouette()
library(openxlsx)
library(igraph)       # grafo y layout de la red (figura de red)
library(mstknnclust)  # reconstrucción de la red MST-kNN para la figura

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
# Los parámetros viven en 00_funciones_globales.R (PARAMS_SUBDIVISION) y son
# los mismos que usan el control de 324 árboles (15, 17) y la sensibilidad (16).
PARAMS          <- PARAMS_SUBDIVISION
TAMANO_MAX      <- PARAMS$tamano_max        # clusters > N se intentan dividir
TAMANO_MIN_DURO <- PARAMS$tamano_min_duro   # clusters con n < N no se subdividen
DELTA_SIL       <- PARAMS$delta_sil         # -999 = criterio de Silhouette desactivado
K_SUBDIVISION   <- PARAMS$k_subdivision     # cortes binarios
MAX_ITERACIONES <- PARAMS$max_iteraciones   # tope de iteraciones
SEED            <- PARAMS$seed

# =============================================================================
# 1. CARGAR INSUMOS
# =============================================================================
cat("=== CARGANDO INSUMOS ===\n")

# Matriz RF
ruta_cache_matriz <- file.path(DIR_CACHE, "matriz_rf.rds")
if (!file.exists(ruta_cache_matriz)) stop("No se encontró matriz_rf.rds")
matriz_cuadrada <- readRDS(ruta_cache_matriz)
dist_rf         <- as.dist(matriz_cuadrada)
cat(sprintf("Matriz RF: %d x %d\n", nrow(matriz_cuadrada), ncol(matriz_cuadrada)))

# Asignaciones MST-kNN (mejor escenario)
ruta_mst_xlsx <- file.path(DIR_MINERIA, "mstknn_resultados.xlsx")
if (!file.exists(ruta_mst_xlsx)) stop("No se encontró mstknn_resultados.xlsx")

asig_inicial <- read.xlsx(ruta_mst_xlsx, sheet = "Asignaciones", startRow = 2,
                          colNames = TRUE)
asig_inicial$Arbol   <- as.character(asig_inicial$Arbol)
asig_inicial$Cluster <- as.integer(asig_inicial$Cluster)

# Filtrar NAs (nodos excluidos por MST-kNN)
asig_inicial <- asig_inicial[!is.na(asig_inicial$Cluster), ]

cat(sprintf("Árboles con asignación MST-kNN: %d de %d\n",
            nrow(asig_inicial), nrow(matriz_cuadrada)))
cat("Distribución inicial de clusters:\n")
print(sort(table(asig_inicial$Cluster), decreasing = TRUE))

# =============================================================================
# 2. FUNCIÓN DE SUBDIVISIÓN
#    subdividir_con_pam() y subdividir_iterativo() están definidas en
#    00_funciones_globales.R (definición única, compartida con 15, 16 y 17).
# =============================================================================

# =============================================================================
# 2B. FUNCIONES PARA LA FIGURA DE RED (igraph)
#     Misma representación que 05d_clustering_mstknn.R (red MST-kNN + layout
#     Fruchterman-Reingold), pero coloreando los nodos por la partición que se
#     indique. Permite visualizar cómo la subdivisión fragmenta el gran clúster.
# =============================================================================

# Resuelve el ID de árbol de cada vértice de la red.
# IMPORTANTE: mstknnclust nombra los vértices con el ÍNDICE de fila de la matriz
# ("1","2",...) y no con el ID del árbol (ver generate.complete.graph(1:nrow(x),d)).
# Por eso hay que traducir esos índices a rownames(matriz). La función también
# acepta el caso en que los vértices ya vengan con los IDs de árbol.
resolver_ids_arbol <- function(net, matriz_cuadrada) {
  vname <- igraph::V(net)$name
  if (is.null(vname)) return(rep(NA_character_, igraph::vcount(net)))

  # ¿Ya son IDs de árbol?
  if (mean(vname %in% rownames(matriz_cuadrada)) >= 0.9) return(vname)

  # Si no, interpretarlos como índices de fila de la matriz.
  idx <- suppressWarnings(as.integer(vname))
  if (!any(is.na(idx)) &&
      min(idx) >= 1 && max(idx) <= nrow(matriz_cuadrada)) {
    return(rownames(matriz_cuadrada)[idx])
  }
  vname  # último recurso: devolver lo que haya
}

# Reconstruye la red MST-kNN (escenario automático, igual que 05d) y su layout.
# El resultado se cachea en RDS porque mst.knn() y el layout sobre ~16k nodos
# son costosos: la primera corrida tarda varios minutos, las siguientes son
# instantáneas. Los IDs de árbol por vértice se re-resuelven siempre (es barato),
# de modo que una caché antigua con nombres por índice se corrige al vuelo.
construir_red_mstknn <- function(matriz_cuadrada, seed = 2) {

  ruta_cache_red <- file.path(DIR_CACHE, "mstknn_red_auto.rds")

  if (file.exists(ruta_cache_red)) {
    cat("  Red MST-kNN (red + layout) cargada desde caché.\n")
    red <- readRDS(ruta_cache_red)
    red$vnames <- resolver_ids_arbol(red$network, matriz_cuadrada)
    return(red)
  }

  cat("  Reconstruyendo la red MST-kNN con mst.knn() (puede tardar varios minutos)...\n")
  set.seed(seed)
  mst_res <- mst.knn(distance.matrix = matriz_cuadrada)
  net     <- mst_res$network

  cat("  Calculando layout Fruchterman-Reingold (niter = 10000)...\n")
  set.seed(seed)
  lay <- igraph::layout_with_fr(net, niter = 10000)

  red <- list(network = net,
              layout  = lay,
              vnames  = resolver_ids_arbol(net, matriz_cuadrada))
  saveRDS(red, ruta_cache_red)
  cat(sprintf("  Red y layout guardados en caché: %s\n", basename(ruta_cache_red)))
  red
}

# Dibuja la red destacando en color solo los n_leyenda clústeres más grandes
# según la columna indicada de asig_df (que debe tener una columna 'Arbol') y
# dejando el resto de los nodos en gris (misma idea que graficar_clusters_destacados
# en 00_funciones_globales.R / 06c_reduccion_dimensional_PCA.R). Los nodos
# destacados se dibujan encima de los grises para que no queden ocultos.
guardar_red_coloreada <- function(red, asig_df, col_cluster, ruta_png, titulo,
                                  n_leyenda = 15, vertex_size = 4) {
  tryCatch({

    net    <- red$network
    lay    <- red$layout
    vnames <- red$vnames
    if (is.null(vnames)) vnames <- rownames(lay)

    # Clúster de cada vértice según la partición pedida
    clu     <- asig_df[[col_cluster]][match(vnames, asig_df$Arbol)]
    ids_clu <- sort(unique(clu[!is.na(clu)]))
    n_clu   <- length(ids_clu)

    # Seleccionar solo los n_leyenda clústeres más grandes para colorear
    tam     <- sort(table(clu), decreasing = TRUE)
    top     <- head(tam, n_leyenda)
    ids_top <- names(top)

    # Paleta de alto contraste (PALETA_DESTACADOS definida en 00_funciones_globales.R)
    if (length(ids_top) == 0) {
      paleta <- character(0)
    } else if (exists("PALETA_DESTACADOS") && length(ids_top) <= length(PALETA_DESTACADOS)) {
      paleta <- PALETA_DESTACADOS[seq_along(ids_top)]
    } else {
      paleta <- grDevices::hcl.colors(length(ids_top), palette = "Dynamic")
    }
    names(paleta) <- ids_top

    # Colorear solo los top n_leyenda; el resto de nodos se mantiene en gris
    es_destacado <- !is.na(clu) & (as.character(clu) %in% ids_top)
    col_vert     <- rep("grey85", length(clu))
    col_vert[es_destacado] <- unname(paleta[as.character(clu[es_destacado])])

    size_vert <- ifelse(es_destacado, vertex_size, vertex_size * 0.75)

    n_coloreados <- sum(es_destacado)
    cat(sprintf("  Nodos destacados (top %d clústeres): %d de %d (%d en gris) | %d clústeres totales\n",
                length(ids_top), n_coloreados, length(col_vert),
                length(col_vert) - n_coloreados, n_clu))
    if (n_coloreados == 0 && length(ids_top) > 0)
      cat("  AVISO: ningún nodo coincidió con la partición; revisar IDs de árbol.\n")

    # Reordenar vértices para dibujar los nodos grises primero y los destacados encima
    ord      <- order(es_destacado)
    inv_ord  <- order(ord)
    net_ord  <- igraph::permute(net, inv_ord)
    lay_ord  <- lay[ord, , drop = FALSE]
    col_ord  <- col_vert[ord]
    size_ord <- size_vert[ord]

    png(filename = ruta_png, width = 1800, height = 1400, res = 150)

    plot(net_ord,
         layout             = lay_ord,
         vertex.size        = size_ord,
         vertex.color       = col_ord,
         vertex.label       = NA,
         vertex.frame.color = NA,
         edge.width         = 0.5,
         edge.color         = "gray90",
         main               = titulo)

    # Leyenda: solo los clústeres destacados + entrada gris para el resto
    etiquetas <- if (length(ids_top) > 0) {
      paste0("Cluster ", ids_top, " (n=", as.integer(top), ")")
    } else {
      character(0)
    }
    rellenos <- unname(paleta[ids_top])
    if (n_clu > length(top)) {
      etiquetas <- c(etiquetas, paste0("Otros clústeres (+", n_clu - length(top), ")"))
      rellenos  <- c(rellenos, "grey85")
    }
    legend("bottomleft",
           legend = etiquetas,
           fill   = rellenos,
           border = NA,
           cex    = 0.75,
           bty    = "n",
           title  = sprintf("Top %d clústeres por tamaño (de %d)",
                            length(top), n_clu))

    dev.off()
    cat(sprintf("  Figura guardada: %s\n", basename(ruta_png)))

  }, error = function(e) {
    if (grDevices::dev.cur() > 1) grDevices::dev.off()
    cat(sprintf("  ERROR al generar '%s': %s\n", basename(ruta_png), e$message))
  })
}

# =============================================================================
# 3. BUCLE ITERATIVO DE SUBDIVISIÓN
# =============================================================================
cat("\n=== INICIANDO SUBDIVISIÓN ITERATIVA (PAM, k = 2) ===\n")
cat(sprintf("TAMANO_MAX     : %d (umbral operacional)\n", TAMANO_MAX))
cat(sprintf("TAMANO_MIN_DURO: %d (mínimo absoluto para subdivisión)\n", TAMANO_MIN_DURO))
cat(sprintf("DELTA_SIL      : %s\n", if (DELTA_SIL <= -1) "desactivado (se aplican todos los cortes)" else sprintf("%.3f (Silhouette mínima del corte)", DELTA_SIL)))
cat(sprintf("k por corte    : %d\n\n", K_SUBDIVISION))

# Estado inicial
estado_inicial <- setNames(asig_inicial$Cluster, asig_inicial$Arbol)
tiempo_total   <- proc.time()

res_subdivision <- subdividir_iterativo(estado_inicial, matriz_cuadrada,
                                        params = PARAMS, verbose = TRUE)

estado_actual       <- res_subdivision$estado
log_subdivisiones   <- res_subdivision$log_subdivisiones
clusters_rechazados <- res_subdivision$clusters_rechazados
iteracion           <- res_subdivision$iteraciones + 1L   # compatibilidad con el resto del script

tiempo_total <- as.numeric(proc.time() - tiempo_total)[3]

# =============================================================================
# 4. TABLA FINAL DE ASIGNACIONES (reetiquetado secuencial)
# =============================================================================
cat("\n=== CONSTRUYENDO TABLA FINAL ===\n")

ids_originales <- sort(unique(estado_actual))
mapa_final     <- setNames(seq_along(ids_originales), ids_originales)
cluster_final  <- mapa_final[as.character(estado_actual)]

asig_final_df <- data.frame(
  Arbol         = names(estado_actual),
  Cluster_Final = as.integer(cluster_final),
  stringsAsFactors = FALSE
)
asig_final_df <- asig_final_df[order(asig_final_df$Cluster_Final), ]
rownames(asig_final_df) <- NULL

# Distribución de tamaños
tamanos_finales <- as.data.frame(table(Cluster = asig_final_df$Cluster_Final))
tamanos_finales$Cluster <- as.integer(as.character(tamanos_finales$Cluster))
colnames(tamanos_finales)[2] <- "Tamano"
tamanos_finales <- tamanos_finales[order(tamanos_finales$Tamano, decreasing = TRUE), ]

n_clusters_final  <- length(unique(asig_final_df$Cluster_Final))
n_bajo_15         <- sum(tamanos_finales$Tamano < 15)
n_bajo_50         <- sum(tamanos_finales$Tamano < 50)

cat(sprintf("Clusters iniciales (MST-kNN)      : %d\n",
            length(unique(asig_inicial$Cluster))))
cat(sprintf("Clusters finales                  : %d\n", n_clusters_final))
cat(sprintf("Árboles cubiertos                 : %d de %d\n",
            nrow(asig_final_df), nrow(matriz_cuadrada)))
cat(sprintf("Iteraciones realizadas            : %d\n", iteracion - 1L))
cat(sprintf("Tiempo total                      : %.1f s\n", tiempo_total))
cat(sprintf("Clusters con n < 15 (insuficientes): %d de %d (%.1f%%)\n",
            n_bajo_15, n_clusters_final,
            100 * n_bajo_15 / n_clusters_final))
cat(sprintf("Clusters con n < 50               : %d de %d (%.1f%%)\n",
            n_bajo_50, n_clusters_final,
            100 * n_bajo_50 / n_clusters_final))
cat("\nResumen estadístico de tamaños:\n")
print(summary(tamanos_finales$Tamano))

# =============================================================================
# 5. SILHOUETTE GLOBAL DE LA PARTICIÓN FINAL (sobre dist_rf)
# =============================================================================
cat("\n=== CALCULANDO SILHOUETTE GLOBAL DE LA PARTICIÓN FINAL ===\n")
cat("(sobre disimilitud RF — puede tardar varios minutos)\n")

# Usar solo los nodos con asignación
ids_con_asig   <- asig_final_df$Arbol
ids_con_asig   <- ids_con_asig[ids_con_asig %in% rownames(matriz_cuadrada)]
submat_final   <- matriz_cuadrada[ids_con_asig, ids_con_asig]
dist_final     <- as.dist(submat_final)
asig_vec_final <- asig_final_df$Cluster_Final[
  match(ids_con_asig, asig_final_df$Arbol)
]

tiempo_sil <- proc.time()
sil_final  <- tryCatch(
  silhouette(asig_vec_final, dist_final),
  error = function(e) { cat("ERROR silhouette global:", e$message, "\n"); NULL }
)
tiempo_sil <- as.numeric(proc.time() - tiempo_sil)[3]

sil_global_avg <- if (!is.null(sil_final)) round(mean(sil_final[, 3]), 4) else NA
cat(sprintf("Silhouette global (partición final, %d clusters): %.4f\n",
            n_clusters_final, sil_global_avg))
cat(sprintf("Tiempo cálculo Silhouette: %.1f s\n", tiempo_sil))

# Silhouette por cluster
if (!is.null(sil_final)) {
  sil_por_cluster <- tapply(sil_final[, 3], sil_final[, 1], mean)
  tamanos_finales$Silhouette_Cluster <- round(
    sil_por_cluster[as.character(tamanos_finales$Cluster)], 4
  )
} else {
  tamanos_finales$Silhouette_Cluster <- NA
}

# Etiqueta de suficiencia para enriquecimiento
tamanos_finales$Apto_Enriquecimiento <- tamanos_finales$Tamano >= 15

# =============================================================================
# 6. GUARDAR ASIGNACIONES COMO .rds PARA SCRIPTS POSTERIORES
# =============================================================================
ruta_cache_asig <- file.path(DIR_CACHE, "mstknn_iter_asignaciones.rds")
saveRDS(asig_final_df, ruta_cache_asig)
cat(sprintf("Asignaciones guardadas en: %s\n", ruta_cache_asig))

# =============================================================================
# 6B. FIGURA DE RED DE LA PARTICIÓN FINAL (igraph)
#     Reconstruye la red MST-kNN y la dibuja coloreada por el clúster final de
#     la subdivisión iterativa — la misma figura que produce 05d para MST-kNN,
#     pero mostrando los grupos que genera esta subdivisión. Se genera además
#     una figura comparativa con la partición inicial MST-kNN sobre la MISMA red
#     y el MISMO layout, para apreciar cómo la subdivisión fragmenta el gran
#     clúster verde de MST-kNN.
# =============================================================================
cat("\n=== GENERANDO FIGURA DE RED DE LA PARTICIÓN FINAL ===\n")

ruta_png_sub <- NA
red_mstknn <- tryCatch(
  construir_red_mstknn(matriz_cuadrada, seed = SEED),
  error = function(e) {
    cat("ERROR al construir la red MST-kNN:", e$message, "\n"); NULL
  }
)

if (!is.null(red_mstknn)) {

  # Figura principal: coloreada por el clúster FINAL de la subdivisión
  ruta_png_sub <- file.path(
    DIR_MINERIA, sprintf("mstknn_subdivision_red_k%d.png", n_clusters_final)
  )
  titulo_sub <- paste0(
    "Subdivisión iterativa (PAM) sobre la red MST-kNN\n",
    "Clusters finales: ", n_clusters_final,
    "  |  Nodos: ", nrow(asig_final_df),
    "  |  Silhouette global (RF): ",
    ifelse(is.na(sil_global_avg), "NA", sprintf("%.4f", sil_global_avg))
  )
  guardar_red_coloreada(red_mstknn, asig_final_df, "Cluster_Final",
                        ruta_png_sub, titulo_sub, n_leyenda = 5)
} else {
  cat("Se omite la figura de red (no se pudo construir la red MST-kNN).\n")
}

# =============================================================================
# 7. EXPORTAR EXCEL COMPLETO
# =============================================================================
cat("\n=== EXPORTANDO RESULTADOS ===\n")

# Parámetros
parametros_df <- data.frame(
  Parametro = c("tamano_max", "tamano_min_duro", "delta_sil", "k_subdivision",
                "max_iteraciones", "iteraciones_realizadas", "seed",
                "clusters_iniciales_mstknn", "clusters_finales",
                "arboles_cubiertos", "arboles_totales",
                "n_clusters_bajo_15", "n_clusters_bajo_50",
                "silhouette_global_final", "tiempo_total_s"),
  Valor     = c(TAMANO_MAX, TAMANO_MIN_DURO, DELTA_SIL, K_SUBDIVISION,
                MAX_ITERACIONES, iteracion - 1L, SEED,
                length(unique(asig_inicial$Cluster)), n_clusters_final,
                nrow(asig_final_df), nrow(matriz_cuadrada),
                n_bajo_15, n_bajo_50,
                sil_global_avg, round(tiempo_total, 1))
)

wb <- createWorkbook()

wb <- agregar_hoja_formateada(
  wb           = wb,
  nombre_hoja  = "Asignaciones_Finales",
  titulo_tabla = paste0("Asignaciones MST-kNN Iterativo — ",
                        n_clusters_final, " clusters"),
  datos        = asig_final_df,
  anchos_col   = "auto"
)

wb <- agregar_hoja_formateada(
  wb           = wb,
  nombre_hoja  = "Tamanos_y_Silhouette",
  titulo_tabla = paste0("Tamaño y Silhouette por Cluster — Sil global = ",
                        sil_global_avg),
  datos        = tamanos_finales,
  anchos_col   = "auto"
)

if (nrow(log_subdivisiones) > 0) {
  wb <- agregar_hoja_formateada(
    wb           = wb,
    nombre_hoja  = "Log_Subdivisiones_Aceptadas",
    titulo_tabla = "Log de subdivisiones aplicadas",
    datos        = log_subdivisiones,
    anchos_col   = "auto"
  )
}

if (nrow(clusters_rechazados) > 0) {
  wb <- agregar_hoja_formateada(
    wb           = wb,
    nombre_hoja  = "Log_Rechazados",
    titulo_tabla = "Clusters grandes no subdivididos (Silhouette bajo el umbral o n insuficiente)",
    datos        = clusters_rechazados,
    anchos_col   = "auto"
  )
}

wb <- agregar_hoja_formateada(
  wb           = wb,
  nombre_hoja  = "Parametros",
  titulo_tabla = "Parámetros de la subdivisión iterativa (PAM sobre partición MST-kNN)",
  datos        = parametros_df,
  anchos_col   = c(35, 25)
)

ruta_excel <- file.path(DIR_MINERIA, "mstknn_subdivision_iterativa.xlsx")
saveWorkbook(wb, ruta_excel, overwrite = TRUE)
cat("Excel guardado:", ruta_excel, "\n")

cat(sprintf("\n=== RESUMEN FINAL ===\n"))
cat(sprintf("  Clusters MST-kNN iniciales : %d\n", length(unique(asig_inicial$Cluster))))
cat(sprintf("  Clusters finales           : %d\n", n_clusters_final))
cat(sprintf("  Silhouette global (RF)     : %.4f\n", sil_global_avg))
cat(sprintf("  Clusters aptos (n >= 15)   : %d\n",
            sum(tamanos_finales$Apto_Enriquecimiento)))
cat(sprintf("  Clusters insuficientes     : %d\n", n_bajo_15))
if (!is.na(ruta_png_sub)) {
  cat(sprintf("  Figura de red              : %s\n", basename(ruta_png_sub)))
}
cat("\n=== COMPLETADO: 07_iterar_mstknn.R ===\n")
