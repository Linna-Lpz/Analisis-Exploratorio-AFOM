# =============================================================================
# 20_experimento_E1_subdivision.R
# EXPERIMENTO E1 (hallazgo M1): ¿cuánto depende el resultado de cómo se
# subdivide la partición MST-kNN?
#
# El pipeline (07) subdivide con PAM(k=2) todo clúster de más de 200 árboles,
# con el criterio de Silhouette DESACTIVADO (delta_sil = -999), y se detiene
# por el tope de 30 iteraciones, no porque los clústeres dejen de ser grandes.
# Este script repite la subdivisión con otras configuraciones y, para cada una,
# mide la partición resultante y su enriquecimiento funcional con los MISMOS
# parámetros que el script 09.
#
# Variantes:
#   V0  pipeline            delta_sil = -999, 30 iteraciones  (debe reproducir 07)
#   V1  tope 60             delta_sil = -999, 60 iteraciones
#   V2  tope 100            delta_sil = -999, 100 iteraciones
#   V3  Silhouette >= 0     se acepta un corte solo si su Silhouette es >= 0
#   V4  Silhouette >= 0,05  se acepta un corte solo si su Silhouette es >= 0,05
#
# No reemplaza al pipeline: escribe en Resultados/Evaluación/experimentos/ y no modifica
# ningún archivo usado por los demás scripts.
#
# Requisitos: matriz_rf.rds, mstknn_resultados.xlsx, genes_clusters.rds (08).
# Memoria: carga la matriz RF (~2 GB) y calcula una Silhouette sobre 15.861
# árboles por variante. Tiempo estimado: 1–3 h (PAM + consultas a g:Profiler).
# =============================================================================

library(cluster)
library(openxlsx)
suppressPackageStartupMessages(library(gprofiler2))

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

VARIANTES <- list(
  V0_pipeline     = list(delta_sil = -999, max_iteraciones = 30),
  V1_tope_60      = list(delta_sil = -999, max_iteraciones = 60),
  V2_tope_100     = list(delta_sil = -999, max_iteraciones = 100),
  V3_sil_0        = list(delta_sil = 0,    max_iteraciones = 100),
  V4_sil_005      = list(delta_sil = 0.05, max_iteraciones = 100)
)

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

# =============================================================================
# 1. INSUMOS
# =============================================================================
cat("=== E1: CARGANDO INSUMOS ===\n")
matriz_cuadrada <- readRDS(file.path(DIR_CACHE, "matriz_rf.rds"))
cat(sprintf("Matriz RF: %d x %d\n", nrow(matriz_cuadrada), ncol(matriz_cuadrada)))

asig_inicial <- read.xlsx(file.path(DIR_MINERIA, "mstknn_resultados.xlsx"),
                          sheet = "Asignaciones", startRow = 2)
asig_inicial <- asig_inicial[!is.na(asig_inicial$Cluster), ]
estado_inicial <- setNames(as.integer(asig_inicial$Cluster), as.character(asig_inicial$Arbol))
cat(sprintf("Partición inicial MST-kNN: %d árboles, %d clústeres\n",
            length(estado_inicial), length(unique(estado_inicial))))

# Símbolos HGNC por árbol (tabla canónica del script 08)
genes_df <- cargar_genes_clusters()
simbolo_por_arbol <- setNames(genes_df$HGNC_Symbol, genes_df$Arbol)

# Mismo universo y parámetros que el script 09
universo <- unique(na.omit(genes_df$HGNC_Symbol))
universo <- universo[universo != ""]
PARAMS_E <- PARAMS_ENRIQUECIMIENTO
VERSION_GPROFILER <- obtener_version_gprofiler(PARAMS_E$organismo)
dir_cache_enrich  <- file.path(DIR_CACHE, "enrichment")
cat(sprintf("Universo: %d genes | g:Profiler %s\n", length(universo), VERSION_GPROFILER))

# Partición del pipeline, para verificar que V0 la reproduce
asig_pipeline <- read.xlsx(file.path(DIR_MINERIA, "mstknn_subdivision_iterativa.xlsx"),
                           sheet = "Asignaciones_Finales", startRow = 2)

# =============================================================================
# 2. EVALUAR CADA VARIANTE
# =============================================================================
evaluar_variante <- function(nombre, cfg) {

  cat(sprintf("\n================ %s ================\n", nombre))
  params <- modifyList(PARAMS_SUBDIVISION, cfg)
  cat(sprintf("delta_sil = %s | max_iteraciones = %d\n",
              format(params$delta_sil), params$max_iteraciones))

  t0  <- proc.time()
  res <- subdividir_iterativo(estado_inicial, matriz_cuadrada, params = params, verbose = FALSE)
  t_sub <- as.numeric(proc.time() - t0)[3]

  cl <- renumerar_clusters(res$estado)
  tam <- table(cl)
  cat(sprintf("Clústeres: %d | iteraciones: %d | tope alcanzado: %s | %.0f s\n",
              length(tam), res$iteraciones, res$tope_alcanzado, t_sub))

  # Silhouette global sobre la disimilitud RF
  ids <- names(cl)
  sil <- tryCatch(
    cluster::silhouette(cl, dmatrix = matriz_cuadrada[ids, ids]),
    error = function(e) { cat("  ERROR silhouette:", e$message, "\n"); NULL }
  )
  sil_global <- if (is.null(sil)) NA else mean(sil[, 3])
  gc(verbose = FALSE)

  # Enriquecimiento con los parámetros del 09 (caché por contenido)
  listas <- construir_listas_cluster(simbolo_por_arbol[ids], cl,
                                     PARAMS_E$min_genes_cluster)
  cat(sprintf("Clústeres con >= %d genes: %d\n", PARAMS_E$min_genes_cluster, length(listas)))

  n_term <- 0L; n_bp <- 0L; n_cl_term <- 0L; fdr_min <- c()
  for (k in names(listas)) {
    r <- enriquecer_con_cache(listas[[k]], universo, dir_cache_enrich,
                              params = PARAMS_E, version_gp = VERSION_GPROFILER,
                              evcodes = TRUE, etiqueta = paste(nombre, "cluster", k))
    if (nrow(r) > 0) {
      n_term    <- n_term + nrow(r)
      n_bp      <- n_bp + sum(r$source == "GO:BP")
      n_cl_term <- n_cl_term + 1L
      fdr_min   <- c(fdr_min, r$p_value)
    }
  }
  n_global <- sum(pmin(1, fdr_min * length(listas)) < PARAMS_E$umbral_fdr)

  # Concordancia con la partición del pipeline
  comun <- intersect(ids, asig_pipeline$Arbol)
  ari_pipeline <- adjusted_rand_index(
    cl[comun], asig_pipeline$Cluster_Final[match(comun, asig_pipeline$Arbol)])

  fila <- data.frame(
    Variante                 = nombre,
    Delta_Sil                = params$delta_sil,
    Max_Iteraciones          = params$max_iteraciones,
    Iteraciones_Realizadas   = res$iteraciones,
    Tope_Alcanzado           = res$tope_alcanzado,
    N_Clusters               = length(tam),
    N_Mayores_200            = sum(tam > 200),
    Tamano_Maximo            = max(tam),
    N_Menores_15             = sum(tam < 15),
    N_Tamano_1               = sum(tam == 1),
    Silhouette_Global        = round(sil_global, 4),
    N_Clusters_Analizados    = length(listas),
    N_Clusters_Con_Terminos  = n_cl_term,
    N_Terminos               = n_term,
    N_Terminos_GO_BP         = n_bp,
    N_Terminos_Corr_Global   = n_global,
    Terminos_por_Cluster_Analizado = round(n_term / max(1, length(listas)), 3),
    ARI_vs_Pipeline          = round(ari_pipeline, 4),
    Tiempo_Subdivision_s     = round(t_sub, 1),
    stringsAsFactors = FALSE
  )
  print(fila)

  saveRDS(data.frame(Arbol = names(cl), Cluster = as.integer(cl)),
          file.path(dir_exp, paste0("E1_asignaciones_", nombre, ".rds")))
  fila
}

tabla <- do.call(rbind, Map(evaluar_variante, names(VARIANTES), VARIANTES))
rownames(tabla) <- NULL

# =============================================================================
# 3. VERIFICACIÓN Y EXPORTACIÓN
# =============================================================================
v0 <- tabla[tabla$Variante == "V0_pipeline", ]
if (isTRUE(all.equal(v0$ARI_vs_Pipeline, 1)) && v0$N_Clusters == 456) {
  cat("\n[OK] V0 reproduce la partición del pipeline (ARI = 1, 456 clústeres).\n")
} else {
  warning("V0 NO reproduce la partición del pipeline. Revisa los insumos antes de interpretar E1.",
          immediate. = TRUE)
}

cat("\n=== RESULTADO E1 ===\n")
print(tabla)

write.csv(tabla, file.path(dir_exp, "E1_subdivision_variantes.csv"), row.names = FALSE)
wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "E1_Variantes",
                              "E1 — Variantes de la subdivisión iterativa (PAM)", tabla)
saveWorkbook(wb, file.path(dir_exp, "E1_subdivision_variantes.xlsx"), overwrite = TRUE)
cat("Guardado en:", dir_exp, "\n")
cat("Nota: los conteos de términos de V1–V4 no tienen modelo nulo propio; compáralos\n",
    "con 'Terminos_por_Cluster_Analizado' y no como evidencia de asociación.\n")
