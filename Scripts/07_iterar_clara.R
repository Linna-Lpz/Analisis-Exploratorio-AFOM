# =============================================================================
# SUBDIVISIÓN ITERATIVA DE CLUSTERS GRANDES — CLARA (subdivisión con PAM sobre RF)
#
# Parte de la partición inicial de CLARA y la subdivide con la MISMA regla que el
# pipeline principal (07_iterar_mstknn.R): subdividir_iterativo() con
# PARAMS_SUBDIVISION (00_funciones_globales.R): todo clúster con más de
# tamano_max (200) árboles se divide en dos con PAM sobre su submatriz RF, con el
# criterio de Silhouette desactivado (delta_sil = -999) y un tope de 30
# iteraciones. Así los tres algoritmos son comparables.
#
# Historial: hasta el 20-dic-2026 este script tenía una copia local del bucle con
# DELTA_SIL = 0,01 (solo aceptaba cortes con Silhouette >= 0,01), distinta de la
# del pipeline. El resultado anterior se conserva con el sufijo _previo_ en el
# nombre del Excel de salida.
# =============================================================================
library(cluster)
library(openxlsx)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS AJUSTABLES
# =============================================================================
# Los parámetros viven en 00_funciones_globales.R (PARAMS_SUBDIVISION): son los
# mismos que usan 07_iterar_mstknn.R, el control de 324 y la sensibilidad.
PARAMS          <- PARAMS_SUBDIVISION
TAMANO_MAX      <- PARAMS$tamano_max        # clusters > N se intentan dividir
TAMANO_MIN_DURO <- PARAMS$tamano_min_duro   # clusters con n < N no se subdividen
TAMANO_MIN_META <- 50                       # tamaño mínimo deseado (informativo)
DELTA_SIL       <- PARAMS$delta_sil         # -999 = criterio de Silhouette desactivado
K_SUBDIVISION   <- PARAMS$k_subdivision     # cortes binarios
MAX_ITERACIONES <- PARAMS$max_iteraciones   # tope de iteraciones
SEED            <- PARAMS$seed

# k_extra disponibles en clara_resultados.xlsx (deben existir como hojas)
K_FUENTE        <- "optimo"    # usar asignaciones de k=10 como punto de partida
# alternativa: "optimo" para usar k óptimo

# =============================================================================
# 1. CARGAR INSUMOS
# =============================================================================
cat("=== CARGANDO INSUMOS ===\n")

# Matriz RF
ruta_cache_matriz <- file.path(DIR_CACHE, "matriz_rf.rds")
matriz_cuadrada <- if (file.exists(ruta_cache_matriz)) {
  readRDS(ruta_cache_matriz)
} else {
  as.matrix(read.table(file.path(DIR_TRANSFORMACION, "matriz_rf_conjunto.csv"),
                       sep = ";", header = TRUE, row.names = 1,
                       check.names = FALSE))
}
cat("Matriz RF:", nrow(matriz_cuadrada), "x", ncol(matriz_cuadrada), "\n")

# dist_rf global (se reutilizará para la Silhouette final)
dist_rf <- as.dist(matriz_cuadrada)

# Asignaciones CLARA iniciales
ruta_clara <- file.path(DIR_MINERIA, "clara_resultados.xlsx")

if (K_FUENTE == "optimo") {
  hoja_fuente  <- "Asignaciones_K_Optimo"
  titulo_fuente <- "k óptimo"
} else {
  hoja_fuente  <- paste0("Asignaciones_K_", K_FUENTE)
  titulo_fuente <- paste0("k = ", K_FUENTE)
}

cat(sprintf("Leyendo asignaciones iniciales desde hoja '%s'...\n", hoja_fuente))

asig_inicial <- read.xlsx(ruta_clara,
                          sheet    = hoja_fuente,
                          startRow = 2,
                          colNames = TRUE)

asig_inicial$Arbol   <- as.character(asig_inicial$Arbol)
asig_inicial$Cluster <- as.integer(asig_inicial$Cluster)

cat(sprintf("Árboles cargados: %d\n", nrow(asig_inicial)))
cat("Distribución inicial:\n")
print(sort(table(asig_inicial$Cluster), decreasing = TRUE))

# =============================================================================
# 2. FUNCIÓN DE SUBDIVISIÓN
#    subdividir_con_pam() y subdividir_iterativo() están definidas en
#    00_funciones_globales.R (definición única, compartida con 07_iterar_mstknn.R,
#    15, 16 y 17).
# =============================================================================

# =============================================================================
# 3. BUCLE ITERATIVO DE SUBDIVISIÓN (PAM sobre RF + criterio DELTA_SIL)
# =============================================================================
cat("\n=== INICIANDO SUBDIVISIÓN ITERATIVA (PAM sobre RF) ===\n")
cat(sprintf("Umbral de subdivisión : n > %d\n", TAMANO_MAX))
cat(sprintf("TAMANO_MIN_DURO       : n < %d no se subdividen\n", TAMANO_MIN_DURO))
cat(sprintf("DELTA_SIL         : %.3f (-999 = Silhouette desactivado, como en MST-kNN)
", DELTA_SIL))
cat(sprintf("k por corte           : %d\n\n", K_SUBDIVISION))

# Estado inicial: vector nombrado Arbol -> Cluster_Final
estado_inicial <- setNames(asig_inicial$Cluster, asig_inicial$Arbol)
tiempo_total   <- proc.time()

res_sub <- subdividir_iterativo(estado_inicial, matriz_cuadrada,
                                params = PARAMS, verbose = TRUE)

estado_actual       <- res_sub$estado
log_subdivisiones   <- res_sub$log_subdivisiones
clusters_rechazados <- res_sub$clusters_rechazados

tiempo_total <- as.numeric(proc.time() - tiempo_total)[3]

# =============================================================================
# 4. CONSTRUIR TABLA FINAL DE ASIGNACIONES
# =============================================================================
cat("\n=== CONSTRUYENDO TABLA FINAL ===\n")

# Reetiquetado secuencial limpio (1, 2, 3, ...) para el resultado final
ids_originales <- sort(unique(estado_actual))
mapa_final     <- setNames(seq_along(ids_originales), ids_originales)
cluster_final  <- mapa_final[as.character(estado_actual)]

asig_final_df <- data.frame(
  Arbol          = names(estado_actual),
  Cluster_Final  = as.integer(cluster_final),
  stringsAsFactors = FALSE
)
asig_final_df <- asig_final_df[order(asig_final_df$Cluster_Final), ]
rownames(asig_final_df) <- NULL

tamanos_finales <- as.data.frame(table(Cluster = asig_final_df$Cluster_Final))
tamanos_finales$Cluster <- as.integer(as.character(tamanos_finales$Cluster))
colnames(tamanos_finales)[2] <- "Tamano"
tamanos_finales <- tamanos_finales[order(tamanos_finales$Tamano, decreasing = TRUE), ]

n_clusters_final <- length(unique(asig_final_df$Cluster_Final))
n_bajo_15        <- sum(tamanos_finales$Tamano < 15)
n_bajo_50        <- sum(tamanos_finales$Tamano < 50)

cat(sprintf("Clusters iniciales        : %d\n", length(unique(asig_inicial$Cluster))))
cat(sprintf("Clusters finales          : %d\n", n_clusters_final))
cat(sprintf("Árboles cubiertos         : %d de %d\n",
            nrow(asig_final_df), nrow(matriz_cuadrada)))
cat(sprintf("Iteraciones realizadas    : %d\n", res_sub$iteraciones))
cat(sprintf("Tiempo total              : %.1f s\n", tiempo_total))
cat(sprintf("Clusters con n < 15       : %d de %d (%.1f%%)\n",
            n_bajo_15, n_clusters_final, 100 * n_bajo_15 / n_clusters_final))
cat(sprintf("Clusters con n < 50       : %d de %d (%.1f%%)\n",
            n_bajo_50, n_clusters_final, 100 * n_bajo_50 / n_clusters_final))
cat("\nResumen estadístico de tamaños:\n")
print(summary(tamanos_finales$Tamano))

# =============================================================================
# 4b. SILHOUETTE GLOBAL DE LA PARTICIÓN FINAL (sobre dist_rf)
# =============================================================================
cat("\n=== CALCULANDO SILHOUETTE GLOBAL DE LA PARTICIÓN FINAL ===\n")
cat("(sobre disimilitud RF — puede tardar varios minutos)\n")

ids_con_asig   <- asig_final_df$Arbol[asig_final_df$Arbol %in% rownames(matriz_cuadrada)]
submat_final   <- matriz_cuadrada[ids_con_asig, ids_con_asig]
dist_final     <- as.dist(submat_final)
asig_vec_final <- asig_final_df$Cluster_Final[match(ids_con_asig, asig_final_df$Arbol)]

tiempo_sil <- proc.time()
sil_final  <- tryCatch(
  silhouette(asig_vec_final, dist_final),
  error = function(e) { cat("ERROR silhouette global:", e$message, "\n"); NULL }
)
tiempo_sil <- as.numeric(proc.time() - tiempo_sil)[3]

sil_global_avg <- if (!is.null(sil_final)) round(mean(sil_final[, 3]), 4) else NA
cat(sprintf("Silhouette global (%d clusters, dist RF): %.4f\n",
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
tamanos_finales$Apto_Enriquecimiento <- tamanos_finales$Tamano >= 15

# =============================================================================
# 5. EXPORTAR
# =============================================================================
cat("\n=== EXPORTANDO RESULTADOS ===\n")

# Parámetros del proceso
parametros_df <- data.frame(
  Parametro = c("k_fuente", "hoja_fuente", "metodo_subdivision",
                "tamano_max", "tamano_min_duro", "delta_sil",
                "k_por_corte", "max_iteraciones", "iteraciones_realizadas",
                "clusters_iniciales", "clusters_finales",
                "arboles_totales", "n_clusters_bajo_15", "n_clusters_bajo_50",
                "silhouette_global_final", "tiempo_total_s"),
  Valor     = c(as.character(K_FUENTE), hoja_fuente, "PAM sobre submatriz RF",
                TAMANO_MAX, TAMANO_MIN_DURO, DELTA_SIL,
                K_SUBDIVISION, MAX_ITERACIONES, res_sub$iteraciones,
                length(unique(asig_inicial$Cluster)),
                n_clusters_final,
                nrow(asig_final_df), n_bajo_15, n_bajo_50,
                sil_global_avg, round(tiempo_total, 1))
)

tiempos_df <- data.frame(
  Proceso  = c("Subdivisión iterativa CLARA (PAM sobre RF)", "TOTAL"),
  Tiempo_s = c(round(tiempo_total, 2), round(tiempo_total, 2))
)

wb <- createWorkbook()

wb <- agregar_hoja_formateada(wb, "Asignaciones_K_Optimo",
                              paste0("Asignaciones Finales — ",
                                     length(unique(asig_final_df$Cluster_Final)),
                                     " clusters (subdivisión iterativa desde ",
                                     titulo_fuente, ")"),
                              asig_final_df,
                              anchos_col = "auto")

wb <- agregar_hoja_formateada(wb, "Tamanos_y_Silhouette",
                              paste0("Tamaño y Silhouette por Cluster (Sil global = ",
                                     sil_global_avg, ")"),
                              tamanos_finales,
                              anchos_col = "auto")

if (nrow(log_subdivisiones) > 0) {
  wb <- agregar_hoja_formateada(wb, "Log_Subdivisiones_Aceptadas",
                                "Log de Subdivisiones Aceptadas (Sil >= DELTA_SIL)",
                                log_subdivisiones,
                                anchos_col = "auto")
}

if (nrow(clusters_rechazados) > 0) {
  wb <- agregar_hoja_formateada(wb, "Log_Rechazados",
                                "Clusters grandes conservados (Sil < DELTA_SIL)",
                                clusters_rechazados,
                                anchos_col = "auto")
}

wb <- agregar_hoja_formateada(wb, "Parametros",
                              "Parámetros del Proceso",
                              parametros_df,
                              anchos_col = c(35, 25))

wb <- agregar_hoja_formateada(wb, "Tiempos",
                              "Tiempos de Ejecución",
                              tiempos_df,
                              anchos_col = "auto")

ruta_excel <- file.path(DIR_MINERIA, "clara_subdivision_iterativa.xlsx")
# Respaldo del resultado anterior (si existía) antes de sobrescribirlo
if (file.exists(ruta_excel)) {
  ruta_previo <- sub("\\.xlsx$", paste0("_previo_", format(Sys.Date(), "%Y%m%d"), ".xlsx"), ruta_excel)
  if (!file.exists(ruta_previo)) file.copy(ruta_excel, ruta_previo)
}
saveWorkbook(wb, ruta_excel, overwrite = TRUE)
cat("Excel guardado:", ruta_excel, "\n")
cat("\n=== COMPLETADO ===\n")