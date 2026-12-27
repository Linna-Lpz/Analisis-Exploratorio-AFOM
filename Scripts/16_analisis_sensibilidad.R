# =============================================================================
# 16_ANALISIS_SENSIBILIDAD.R
# Análisis de sensibilidad del medoide usado como andamiaje del injerto
#
# Repite el injerto, la matriz RF y el clustering usando OTRO árbol de
# referencia (por defecto, el segundo del ranking de medoides) y compara la
# partición resultante con la original mediante el Índice de Rand Ajustado.
#
# Cambios respecto de la versión anterior (hallazgos M6, I3):
#   - Usa las MISMAS funciones que el pipeline: unir_por_ancla(),
#     subdividir_iterativo() y PARAMS_SUBDIVISION (00_funciones_globales.R).
#   - El MST-kNN inicial se ejecuta en modo automático, que es el escenario
#     seleccionado en el pipeline (05d). Antes usaba suggested.k = 10, por lo
#     que el ARI mezclaba el cambio de medoide con un cambio de parámetro.
#   - Autoprueba: con POSICION_MEDIOIDE <- 1 se usa el medoide original y el
#     ARI debe ser 1. Si no lo es, el script no replica el pipeline.
#
# MEMORIA: el script se ejecuta en DOS FASES para no saturar la RAM.
#   Fase "matriz"   : injerto + matriz RF, que se guarda en caché y termina.
#   Fase "clustering": carga solo la matriz y ejecuta MST-kNN + subdivisión.
# Con FASE <- "auto" (por defecto) el script hace la fase que falte:
#   1a ejecución -> calcula y guarda la matriz, y se detiene.
#   2a ejecución -> encuentra la matriz y hace el clustering.
# Cada fase debe correrse en un proceso de R NUEVO (Rscript desde la terminal
# o "Restart R" en RStudio), para que el bosque de árboles no siga en memoria
# cuando se ejecuta mst.knn().
# =============================================================================

library(ape)
library(TreeDist)
library(openxlsx)
library(cluster)
library(mstknnclust)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
POSICION_MEDIOIDE <- 2   # 2 = segundo medoide (análisis); 1 = medoide original (autoprueba)
SEED_MSTKNN       <- 2   # misma semilla que 05d_clustering_mstknn.R
FASE              <- "auto"  # "auto", "matriz" o "clustering"

# =============================================================================
# 1. IDENTIFICAR EL MEDOIDE ALTERNATIVO Y LA PARTICIÓN ORIGINAL
# =============================================================================
cat("=== LEYENDO MEDIOIDE ALTERNATIVO Y PARTICION ORIGINAL ===\n")

ruta_ranking <- file.path(DIR_PREPROCESAMIENTO, paste0("ranking_medioide_", NOMBRE_BDD, ".xlsx"))
ranking <- read.xlsx(ruta_ranking, sheet = "Ranking_Medioide", startRow = 2)
segundo_medioide <- ranking$nombre_arbol[ranking$posicion == POSICION_MEDIOIDE]
cat(sprintf("Medoide usado (posición %d del ranking): %s\n",
            POSICION_MEDIOIDE, segundo_medioide))

ruta_mstknn_final <- file.path(DIR_MINERIA, "mstknn_subdivision_iterativa.xlsx")
if (!file.exists(ruta_mstknn_final)) {
  stop("No se encontró la partición final en ", ruta_mstknn_final)
}

asig_original <- read.xlsx(ruta_mstknn_final, sheet = "Asignaciones_Finales", startRow = 2)
k_original <- length(unique(asig_original$Cluster_Final))
cat("Partición original (MST-kNN + subdivisión) cargada. K final =", k_original, "clústeres.\n")

ruta_matriz_sens <- file.path(DIR_CACHE,
                              paste0("matriz_rf_sensibilidad_pos", POSICION_MEDIOIDE, "_",
                                     tools::file_path_sans_ext(segundo_medioide), ".rds"))

fase_actual <- if (FASE == "auto") {
  if (file.exists(ruta_matriz_sens)) "clustering" else "matriz"
} else {
  FASE
}
cat(sprintf("\nFase: %s (matriz en caché: %s)\n", fase_actual,
            if (file.exists(ruta_matriz_sens)) "sí" else "no"))

if (fase_actual == "matriz") {

# =============================================================================
# 2. INJERTO CON EL MEDOIDE ALTERNATIVO (misma lógica que el script 03)
# =============================================================================
cat("\n=== INJERTANDO ===\n")
arboles <- leer_bosque_zip(directorio = file.path(DIR_INPUT, CARPETA_ARBOLES),
                           ext_interna = EXTENSION_ARBOLES,
                           dir_cache   = DIR_CACHE)

tree1_sens      <- arboles[[segundo_medioide]]
nombres_arboles <- names(arboles)
n_arboles       <- length(arboles)

arboles_unidos_sens <- vector("list", n_arboles)
names(arboles_unidos_sens) <- nombres_arboles

for (i in seq_len(n_arboles)) {
  if (nombres_arboles[i] == segundo_medioide) {
    arboles_unidos_sens[[i]] <- tree1_sens
    next
  }
  res <- unir_por_ancla(tree1_sens, arboles[[i]])
  if (!is.null(res$arbol)) {
    arboles_unidos_sens[[i]] <- res$arbol
  }
}

n_fallidos <- sum(sapply(arboles_unidos_sens, is.null))
arboles_unidos_sens <- arboles_unidos_sens[!sapply(arboles_unidos_sens, is.null)]
class(arboles_unidos_sens) <- "multiPhylo"
cat("Árboles injertados exitosamente:", length(arboles_unidos_sens),
    "| fallidos:", n_fallidos, "\n")

rm(arboles); gc(verbose = FALSE)

# =============================================================================
# 3. MATRIZ RF
# =============================================================================
cat("\n=== CALCULANDO MATRIZ RF (SENSIBILIDAD) ===\n")
matriz_distancias_sens <- RobinsonFoulds(arboles_unidos_sens, normalize = TRUE)
matriz_cuadrada_sens   <- as.matrix(matriz_distancias_sens)
rownames(matriz_cuadrada_sens) <- names(arboles_unidos_sens)
colnames(matriz_cuadrada_sens) <- names(arboles_unidos_sens)
cat("Matriz calculada:", nrow(matriz_cuadrada_sens), "x", ncol(matriz_cuadrada_sens), "\n")

rm(matriz_distancias_sens, arboles_unidos_sens); gc(verbose = FALSE)

saveRDS(list(matriz = matriz_cuadrada_sens, n_fallidos = n_fallidos,
             medoide = segundo_medioide, posicion = POSICION_MEDIOIDE),
        ruta_matriz_sens)
cat("\nMatriz guardada en:", ruta_matriz_sens, "\n")
cat("FASE 1 COMPLETADA. Reinicia R (o abre una terminal nueva) y vuelve a ejecutar\n",
    "este script para la fase de clustering.\n")
quit_fase <- TRUE

} else {
  quit_fase <- FALSE
}

if (!quit_fase) {

# Solo la matriz en memoria antes de MST-kNN
datos_sens           <- readRDS(ruta_matriz_sens)
matriz_cuadrada_sens <- datos_sens$matriz
n_fallidos           <- datos_sens$n_fallidos
rm(datos_sens); gc(verbose = FALSE, full = TRUE)
cat(sprintf("Matriz cargada desde caché: %d x %d\n",
            nrow(matriz_cuadrada_sens), ncol(matriz_cuadrada_sens)))

# =============================================================================
# 4. CLUSTERING: MST-kNN automático + subdivisión iterativa del pipeline
# =============================================================================
cat("\n=== CLUSTERING MST-kNN INICIAL (automático, como en el pipeline) ===\n")
set.seed(SEED_MSTKNN)
mst_sens_res <- mst.knn(distance.matrix = matriz_cuadrada_sens)

asig_inicial_sens <- setNames(as.integer(mst_sens_res$cluster),
                              names(mst_sens_res$cluster))
k_inicial_sens <- length(unique(asig_inicial_sens))
cat(sprintf("Clústeres iniciales: %d | árboles asignados: %d de %d\n",
            k_inicial_sens, length(asig_inicial_sens), nrow(matriz_cuadrada_sens)))

cat("\n=== SUBDIVISION ITERATIVA (PAM, parámetros del pipeline) ===\n")
res_sub <- subdividir_iterativo(asig_inicial_sens, matriz_cuadrada_sens,
                                params = PARAMS_SUBDIVISION, verbose = FALSE)
cluster_final <- renumerar_clusters(res_sub$estado)

asig_sens_df <- data.frame(
  Arbol = names(cluster_final),
  Cluster_Sensibilidad = as.integer(cluster_final),
  stringsAsFactors = FALSE
)
k_sens <- length(unique(asig_sens_df$Cluster_Sensibilidad))
cat(sprintf("Clústeres finales: %d | iteraciones: %d | tope alcanzado: %s\n",
            k_sens, res_sub$iteraciones, res_sub$tope_alcanzado))

# =============================================================================
# 5. ÍNDICE DE RAND AJUSTADO
# =============================================================================
cat("\n=== CALCULANDO INDICE DE RAND AJUSTADO (ARI) ===\n")
comparacion <- merge(asig_original, asig_sens_df, by = "Arbol", all = FALSE)
ari_score <- adjusted_rand_index(comparacion$Cluster_Final, comparacion$Cluster_Sensibilidad)

cat(sprintf("-> ARI obtenido: %.4f (%d árboles comparados)\n", ari_score, nrow(comparacion)))

if (POSICION_MEDIOIDE == 1) {
  if (isTRUE(all.equal(ari_score, 1))) {
    cat("[OK] Autoprueba superada: con el medoide original se reproduce la partición.\n")
  } else {
    warning("Autoprueba NO superada: con el medoide original el ARI debería ser 1. ",
            "El script no está replicando el pipeline.", immediate. = TRUE)
  }
}

if (POSICION_MEDIOIDE == 1) {
  conclusion <- if (isTRUE(all.equal(ari_score, 1))) {
    "Autoprueba superada: con el medoide original se reproduce la partición del pipeline."
  } else {
    "Autoprueba NO superada: el script no reproduce la partición del pipeline."
  }
} else if (ari_score > 0.7) {
  conclusion <- "Alto: la partición es estable frente al cambio de medoide."
} else if (ari_score > 0.4) {
  conclusion <- "Moderado: se conserva parte de la estructura, con diferencias apreciables."
} else {
  conclusion <- "Bajo: la partición depende del medoide elegido como andamiaje."
}
cat("Conclusión ARI:", conclusion, "\n")

resumen_sensibilidad <- data.frame(
  Metrica = c("Posicion del medoide en el ranking", "Medoide usado",
              "Arboles comparados", "Injertos fallidos",
              "K original", "K inicial MST-kNN (sensibilidad)", "K final (sensibilidad)",
              "MST-kNN", "Tope de iteraciones alcanzado",
              "ARI obtenido", "Conclusion"),
  Valor = c(POSICION_MEDIOIDE, segundo_medioide,
            nrow(comparacion), n_fallidos,
            k_original, k_inicial_sens, k_sens,
            "automatico (sin suggested.k)", as.character(res_sub$tope_alcanzado),
            round(ari_score, 4), conclusion)
)

wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen_Sensibilidad", "Análisis de Sensibilidad de Medioide", resumen_sensibilidad)
wb <- agregar_hoja_formateada(wb, "Comparacion_Clusters", "Clusters Originales vs Sensibilidad", comparacion)

sufijo <- if (POSICION_MEDIOIDE == 1) "_autoprueba" else ""
ruta_salida_sens <- file.path(DIR_EVALUACION,
                              paste0("analisis_sensibilidad_medioide_", NOMBRE_BDD, sufijo, ".xlsx"))
saveWorkbook(wb, ruta_salida_sens, overwrite = TRUE)

cat("\nReporte guardado en:", ruta_salida_sens, "\n")
cat("=== FIN DEL SCRIPT ===\n")

}  # fin de la fase de clustering
