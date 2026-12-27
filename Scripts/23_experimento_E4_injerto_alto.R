# =============================================================================
# 23_experimento_E4_injerto_alto.R
# EXPERIMENTO E4: ¿dependen los resultados de los árboles con mucho injerto?
#
# Este script excluye los árboles cuya proporción de especies injertadas supera
# un umbral (por defecto, más del 50 %) y repite, con las MISMAS funciones y
# parámetros del pipeline, todo el análisis posterior a la matriz:
#   1. MST-kNN automático (como 05d, semilla 2)
#   2. Subdivisión iterativa (como 07, PARAMS_SUBDIVISION)
#   3. Silhouette global sobre la matriz RF
#   4. Enriquecimiento GO por clúster (como 09, PARAMS_ENRIQUECIMIENTO)
#   5. Modelo nulo de 1.000 permutaciones (como 12, semilla 42)
# y compara el resultado con la partición y los términos del pipeline.
#
# La matriz RF NO se recalcula: la distancia entre dos árboles no depende de
# qué otros árboles haya en el corpus, así que basta con tomar la submatriz.
#
# Universo de fondo: los genes que quedan tras la exclusión (mismo criterio
# que el pipeline: el universo son los genes del estudio).
#
# AUTOPRUEBA: con UMBRAL_INJERTO <- Inf no se excluye ningún árbol y el script
# debe reproducir el pipeline (ARI = 1 y los mismos 65 términos). En ese modo
# no se ejecuta el modelo nulo.
#
# Uso recomendado (memoria): ejecutar en un proceso de R NUEVO, sin otros
# objetos cargados (Rscript desde la terminal o "Restart R" en RStudio):
#   Rscript Scripts/23_experimento_E4_injerto_alto.R        # por defecto: 0.50
#   Rscript Scripts/23_experimento_E4_injerto_alto.R 0.25   # umbral > 25 %
#   Rscript Scripts/23_experimento_E4_injerto_alto.R 0.10   # umbral > 10 %
#   Rscript Scripts/23_experimento_E4_injerto_alto.R Inf    # autoprueba (sin exclusiones)
#   Rscript Scripts/23_experimento_E4_injerto_alto.R 0.10,0.25,0.50
#       # varios umbrales: ejecuta cada uno en un proceso de R NUEVO, uno tras otro
#       # (así la memoria se libera entre umbrales) y al final genera
#       # experimentos/E4_comparacion_umbrales.csv con todos los umbrales lado a lado.
# El umbral es la proporción máxima de especies injertadas que se tolera: se
# excluyen los árboles con proporción INJERTADA > umbral (0.10 = más del 10 %).
# MST-kNN sobre ~15.600 árboles usa una cantidad de memoria similar a la del
# pipeline (~35 GB de pico): debe estar activa la memoria de intercambio.
#
# Tiempo estimado: MST-kNN ~25 min + subdivisión ~10 min + enriquecimiento
# ~5 min + modelo nulo 1–2 h (depende de g:Profiler).
#
# Reanudación: la partición se guarda en caché al terminar el clustering, y el
# modelo nulo se guarda por lotes. Si la ejecución se corta, al volver a
# ejecutar el script continúa desde donde quedó.
#
# No modifica ningún archivo del pipeline: escribe en Resultados/Evaluación/experimentos/.
# =============================================================================

suppressPackageStartupMessages({
  library(openxlsx)
  library(cluster)
  library(mstknnclust)
  library(gprofiler2)
  library(parallel)
  library(ggplot2)
})

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
# Se puede pasar el umbral por línea de comandos (p. ej. 0.50, 0.25, 0.10 o Inf).
# Si no se indica argumento, usa 0.50 por defecto.
args_cli <- commandArgs(trailingOnly = TRUE)

# --- Tabla comparativa de todos los umbrales ya ejecutados -------------------
# Lee los E4_resumen_umbral_XX.csv de experimentos/ y los une en una sola tabla
# (una columna por umbral, de mayor a menor), lista para la tabla del informe.
consolidar_umbrales <- function(dir_exp) {
  archivos <- list.files(dir_exp, pattern = "^E4_resumen_umbral_[0-9]+\\.csv$", full.names = TRUE)
  if (length(archivos) == 0) return(invisible(NULL))
  etiquetas <- sub("^E4_resumen_(umbral_[0-9]+)\\.csv$", "\\1", basename(archivos))
  orden     <- order(as.integer(sub("umbral_", "", etiquetas)), decreasing = TRUE)
  archivos  <- archivos[orden]; etiquetas <- etiquetas[orden]
  tablas <- lapply(archivos, read.csv, stringsAsFactors = FALSE, check.names = FALSE)
  comp <- tablas[[1]][, "Metrica", drop = FALSE]
  for (i in seq_along(tablas)) {
    comp[[paste0("Injerto > ", sub("umbral_", "", etiquetas[i]), " %")]] <-
      tablas[[i]]$Valor[match(comp$Metrica, tablas[[i]]$Metrica)]
  }
  ruta <- file.path(dir_exp, "E4_comparacion_umbrales.csv")
  write.csv(comp, ruta, row.names = FALSE)
  cat("\nTabla comparativa de umbrales guardada en:", ruta, "\n")
  invisible(comp)
}

# --- Varios umbrales en una sola llamada: "0.10,0.25,0.50" --------------------
if (length(args_cli) >= 1 && grepl(",", args_cli[1], fixed = TRUE)) {
  umbrales <- trimws(strsplit(args_cli[1], ",", fixed = TRUE)[[1]])
  valores  <- suppressWarnings(as.numeric(umbrales))
  if (anyNA(valores) || any(!is.finite(valores)) || any(valores <= 0 | valores > 1)) {
    stop(sprintf("Lista de umbrales inválida '%s'. Usa valores en (0, 1], p. ej. 0.10,0.25,0.50",
                 args_cli[1]))
  }
  dir_exp_lanzador <- DIR_EXPERIMENTOS
  if (!dir.exists(dir_exp_lanzador)) dir.create(dir_exp_lanzador, recursive = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  script  <- here::here("Scripts", "23_experimento_E4_injerto_alto.R")
  for (u in umbrales) {
    cat(sprintf("\n##### E4: umbral %s (proceso de R nuevo) #####\n", u))
    estado <- system2(rscript, c(shQuote(script), u))
    if (!identical(as.integer(estado), 0L)) {
      stop(sprintf("La ejecución con umbral %s terminó con error (estado %s). ", u, estado),
           "El avance quedó en caché; vuelve a ejecutar para reanudar.")
    }
  }
  consolidar_umbrales(dir_exp_lanzador)
  quit(save = "no", status = 0)
}

if (length(args_cli) >= 1) {
  umbral_arg <- suppressWarnings(as.numeric(args_cli[1]))
  if (is.na(umbral_arg) || (!is.infinite(umbral_arg) && (umbral_arg <= 0 || umbral_arg > 1))) {
    stop(sprintf(
      "Umbral inválido '%s'. Usa un valor en (0, 1] (ej. 0.10, 0.25, 0.50) o Inf para autoprueba.",
      args_cli[1]
    ))
  }
  UMBRAL_INJERTO <- umbral_arg
} else {
  UMBRAL_INJERTO <- 0.50  # se excluyen árboles con proporción injertada > umbral
                          # (0.50 = análisis principal; 0.25 / 0.10 = variantes estrictas;
                          #  Inf = autoprueba, no excluye nada)
}
SEED_MSTKNN     <- 2      # misma semilla que 05d_clustering_mstknn.R
N_PERMUTACIONES <- 1000   # como 12_validacion_nula_GO.R
SEMILLA_NULO    <- 42     # como 12_validacion_nula_GO.R
N_NUCLEOS       <- 2      # consultas simultáneas a g:Profiler (mantener bajo)
TAMANO_LOTE     <- 20
MAX_RONDAS      <- 3

PARAMS     <- PARAMS_ENRIQUECIMIENTO
AUTOPRUEBA <- !is.finite(UMBRAL_INJERTO)
etiqueta   <- if (AUTOPRUEBA) "autoprueba" else sprintf("umbral_%02d", round(100 * UMBRAL_INJERTO))

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

cat("=====================================================================\n")
cat(sprintf(" E4: exclusión de árboles con injerto alto | %s\n", etiqueta))
cat("=====================================================================\n")

# =============================================================================
# 1. COBERTURA ORIGINAL DE CADA ÁRBOL Y ÁRBOLES A EXCLUIR
# =============================================================================
cobertura <- read.xlsx(file.path(DIR_PREPROCESAMIENTO, paste0("comparaciones_medioide_", NOMBRE_BDD, ".xlsx")),
                       sheet = "Log_Comparaciones", startRow = 2)
cobertura <- cobertura[, c("nombre", "n_tips_tree2")]
colnames(cobertura) <- c("Arbol", "N_Especies_Originales")
N_ESPECIES <- max(cobertura$N_Especies_Originales, na.rm = TRUE)
cobertura$Prop_Injertada <- 1 - cobertura$N_Especies_Originales / N_ESPECIES
cat(sprintf("Cobertura leída: %d árboles | especies en el andamiaje: %d\n",
            nrow(cobertura), N_ESPECIES))

excluir <- cobertura$Arbol[!is.na(cobertura$Prop_Injertada) &
                             cobertura$Prop_Injertada > UMBRAL_INJERTO]
cat(sprintf("Árboles excluidos (injerto > %s): %d\n",
            if (AUTOPRUEBA) "Inf" else sprintf("%.0f %%", 100 * UMBRAL_INJERTO),
            length(excluir)))

# Partición y términos del pipeline, para comparar
asig_pipeline <- read.xlsx(file.path(DIR_MINERIA, "mstknn_subdivision_iterativa.xlsx"),
                           sheet = "Asignaciones_Finales", startRow = 2)
terminos_pipeline <- read.xlsx(file.path(DIR_EVALUACION, paste0("enrichment_funcional_mstknn_", NOMBRE_BDD, ".xlsx")),
                               sheet = "Todos_los_Terminos", startRow = 2)
cat(sprintf("Pipeline: %d árboles agrupados en %d clústeres | %d términos (%d GO:BP)\n",
            nrow(asig_pipeline), length(unique(asig_pipeline$Cluster_Final)),
            nrow(terminos_pipeline), sum(terminos_pipeline$Fuente == "GO:BP")))

# =============================================================================
# 2. CLUSTERING SOBRE LA SUBMATRIZ (con caché para poder reanudar)
# =============================================================================
ruta_particion <- file.path(DIR_CACHE, paste0("E4_particion_", etiqueta, ".rds"))

if (file.exists(ruta_particion)) {
  cat("\nPartición encontrada en caché:", basename(ruta_particion), "\n")
  part <- readRDS(ruta_particion)
} else {
  cat("\n=== CARGANDO MATRIZ RF Y TOMANDO LA SUBMATRIZ ===\n")
  matriz <- readRDS(file.path(DIR_CACHE, "matriz_rf.rds"))
  conservar <- setdiff(rownames(matriz), excluir)
  if (length(excluir) > 0) {
    matriz <- matriz[conservar, conservar]
    gc(verbose = FALSE, full = TRUE)
  }
  cat(sprintf("Submatriz: %d x %d\n", nrow(matriz), ncol(matriz)))

  cat("\n=== MST-kNN AUTOMÁTICO (como 05d) ===\n")
  t0 <- proc.time()
  set.seed(SEED_MSTKNN)
  mst_res <- mst.knn(distance.matrix = matriz)
  t_mst <- as.numeric(proc.time() - t0)[3]
  estado_inicial <- setNames(as.integer(mst_res$cluster), names(mst_res$cluster))
  aislados <- setdiff(rownames(matriz), names(estado_inicial))
  cat(sprintf("Clústeres iniciales: %d | árboles agrupados: %d | aislados: %d | %.0f s\n",
              length(unique(estado_inicial)), length(estado_inicial), length(aislados), t_mst))
  tam_ini <- table(estado_inicial)
  cat(sprintf("Clúster inicial más grande: %d árboles (%.1f %%)\n",
              max(tam_ini), 100 * max(tam_ini) / length(estado_inicial)))
  rm(mst_res); gc(verbose = FALSE)

  cat("\n=== SUBDIVISIÓN ITERATIVA (como 07) ===\n")
  t0 <- proc.time()
  res_sub <- subdividir_iterativo(estado_inicial, matriz,
                                  params = PARAMS_SUBDIVISION, verbose = FALSE)
  t_sub <- as.numeric(proc.time() - t0)[3]
  cl_final <- renumerar_clusters(res_sub$estado)
  cat(sprintf("Clústeres finales: %d | iteraciones: %d | tope alcanzado: %s | %.0f s\n",
              length(unique(cl_final)), res_sub$iteraciones, res_sub$tope_alcanzado, t_sub))

  cat("\n=== SILHOUETTE GLOBAL SOBRE LA MATRIZ RF ===\n")
  ids <- names(cl_final)
  sil <- tryCatch(cluster::silhouette(cl_final, dmatrix = matriz[ids, ids]),
                  error = function(e) { cat("  ERROR silhouette:", e$message, "\n"); NULL })
  sil_global <- if (is.null(sil)) NA_real_ else mean(sil[, 3])
  cat(sprintf("Silhouette global: %.4f\n", sil_global))

  part <- list(
    cl_final       = cl_final,
    k_inicial      = length(unique(estado_inicial)),
    max_inicial    = as.integer(max(tam_ini)),
    n_aislados     = length(aislados),
    aislados       = aislados,
    iteraciones    = res_sub$iteraciones,
    tope_alcanzado = res_sub$tope_alcanzado,
    sil_global     = sil_global,
    t_mst_s        = t_mst,
    t_sub_s        = t_sub,
    excluidos      = excluir
  )
  saveRDS(part, ruta_particion)
  cat("Partición guardada en caché:", basename(ruta_particion), "\n")
  rm(matriz, sil); gc(verbose = FALSE, full = TRUE)
}

cl_final <- part$cl_final
tam <- table(cl_final)

# =============================================================================
# 3. ENRIQUECIMIENTO POR CLÚSTER (como 09)
# =============================================================================
cat("\n=== ENRIQUECIMIENTO FUNCIONAL ===\n")
genes_df <- cargar_genes_clusters()
simbolo_por_arbol <- setNames(as.character(genes_df$HGNC_Symbol), genes_df$Arbol)

# Universo: genes del estudio que quedan tras la exclusión
arboles_conservados <- setdiff(genes_df$Arbol, excluir)
universo <- unique(na.omit(simbolo_por_arbol[arboles_conservados]))
universo <- universo[universo != ""]

VERSION_GPROFILER <- obtener_version_gprofiler(PARAMS$organismo)
cat(sprintf("Universo: %d genes | g:Profiler %s\n", length(universo), VERSION_GPROFILER))

simbolos_cl <- simbolo_por_arbol[names(cl_final)]
listas <- construir_listas_cluster(simbolos_cl, cl_final, PARAMS$min_genes_cluster)
cat(sprintf("Clústeres con >= %d genes: %d\n", PARAMS$min_genes_cluster, length(listas)))

dir_cache_enrich <- file.path(DIR_CACHE, "enrichment")
terminos <- list()
for (k in names(listas)) {
  cat(sprintf("  [%d/%d] clúster %s (%d genes) | %s\n", match(k, names(listas)),
              length(listas), k, length(listas[[k]]), format(Sys.time(), "%H:%M:%S")))
  flush.console()
  r <- enriquecer_con_cache(listas[[k]], universo, dir_cache_enrich,
                            params = PARAMS, version_gp = VERSION_GPROFILER,
                            evcodes = TRUE, etiqueta = paste("E4", etiqueta, "cluster", k))
  if (nrow(r) > 0) {
    terminos[[k]] <- data.frame(
      Cluster            = as.integer(k),
      N_Genes_Cluster    = length(listas[[k]]),
      Fuente             = r$source,
      Term_ID            = r$term_id,
      Termino            = r$term_name,
      FDR                = r$p_value,
      N_Genes_en_Termino = r$intersection_size,
      Genes_en_Termino   = if ("intersection" %in% colnames(r)) r$intersection else NA_character_,
      stringsAsFactors   = FALSE
    )
  }
}
terminos_df <- if (length(terminos) > 0) do.call(rbind, terminos) else
  data.frame(Cluster = integer(0), N_Genes_Cluster = integer(0), Fuente = character(0),
             Term_ID = character(0), Termino = character(0), FDR = numeric(0),
             N_Genes_en_Termino = integer(0), Genes_en_Termino = character(0))
rownames(terminos_df) <- NULL

n_total  <- nrow(terminos_df)
n_bp     <- sum(terminos_df$Fuente == "GO:BP")
cat(sprintf("Términos (FDR < %.2f): %d (%d GO:BP) en %d clústeres\n",
            PARAMS_ENRIQUECIMIENTO$umbral_fdr, n_total, n_bp,
            length(unique(terminos_df$Cluster))))

# Recuperación de los términos del pipeline (por identificador GO)
ids_pipeline    <- unique(terminos_pipeline$Term_ID)
ids_pipeline_bp <- unique(terminos_pipeline$Term_ID[terminos_pipeline$Fuente == "GO:BP"])
recuperados     <- sum(ids_pipeline %in% terminos_df$Term_ID)
recuperados_bp  <- sum(ids_pipeline_bp %in% terminos_df$Term_ID[terminos_df$Fuente == "GO:BP"])
cat(sprintf("Términos del pipeline recuperados: %d de %d (GO:BP: %d de %d)\n",
            recuperados, length(ids_pipeline), recuperados_bp, length(ids_pipeline_bp)))

# =============================================================================
# 4. COMPARACIÓN CON LA PARTICIÓN DEL PIPELINE
# =============================================================================
comun <- intersect(names(cl_final), asig_pipeline$Arbol)
ari <- adjusted_rand_index(cl_final[comun],
                           asig_pipeline$Cluster_Final[match(comun, asig_pipeline$Arbol)])
cat(sprintf("\nARI con la partición del pipeline (%d árboles en común): %.4f\n",
            length(comun), ari))

# Qué pasó con los clústeres enriquecidos del pipeline
cl_enriq <- sort(unique(terminos_pipeline$Cluster))
seguimiento <- do.call(rbind, lapply(cl_enriq, function(k) {
  arb   <- asig_pipeline$Arbol[asig_pipeline$Cluster_Final == k]
  quedan <- intersect(arb, names(cl_final))
  dest  <- if (length(quedan) > 0) table(cl_final[quedan]) else integer(0)
  data.frame(
    Cluster_Pipeline     = k,
    N_Arboles            = length(arb),
    N_Excluidos          = sum(arb %in% excluir),
    N_Conservados        = length(quedan),
    Cluster_Destino_Mayor = if (length(dest) > 0) as.integer(names(dest)[which.max(dest)]) else NA_integer_,
    Pct_Reunidos         = if (length(dest) > 0) round(100 * max(dest) / length(quedan), 1) else NA_real_,
    Terminos_Pipeline    = sum(terminos_pipeline$Cluster == k),
    stringsAsFactors     = FALSE
  )
}))
cat("\nSeguimiento de los clústeres enriquecidos del pipeline:\n")
print(seguimiento)

# =============================================================================
# 5. MODELO NULO (como 12): permutaciones con los tamaños de clúster reales
# =============================================================================
contar_terminos <- function(i, simbolos, clusters, universo, params, semilla) {
  if (i > 0) {
    set.seed(semilla + i)
    clusters <- sample(clusters)
  }
  tryCatch({
    listas <- construir_listas_cluster(simbolos, clusters, params$min_genes_cluster)
    if (length(listas) == 0) {
      return(data.frame(perm = i, total = 0L, bp = 0L, error = NA_character_,
                        stringsAsFactors = FALSE))
    }
    res <- consultar_gost(listas, universo, params = params, evcodes = FALSE)
    data.frame(perm = i, total = nrow(res),
               bp = if (nrow(res) > 0) sum(res$source == "GO:BP") else 0L,
               error = NA_character_, stringsAsFactors = FALSE)
  }, error = function(e) {
    data.frame(perm = i, total = NA_integer_, bp = NA_integer_,
               error = conditionMessage(e), stringsAsFactors = FALSE)
  })
}
environment(contar_terminos) <- globalenv()

validos    <- !is.na(simbolos_cl) & simbolos_cl != ""
simbolos_v <- unname(simbolos_cl[validos])
clusters_v <- unname(cl_final[validos])

p_total <- NA_real_; p_bp <- NA_real_
nulos   <- data.frame(perm = integer(0), total = integer(0), bp = integer(0))
real    <- data.frame(total = n_total, bp = n_bp)

if (AUTOPRUEBA) {
  cat("\nAutoprueba: no se ejecuta el modelo nulo.\n")
} else {
  cat("\n=== MODELO NULO ===\n")
  real <- contar_terminos(0, simbolos_v, clusters_v, universo, PARAMS, SEMILLA_NULO)
  if (is.na(real$total)) stop("No se pudo calcular el valor real: ", real$error)
  cat(sprintf("Valor real (consulta conjunta): %d términos | %d GO:BP\n", real$total, real$bp))
  if (real$total != n_total || real$bp != n_bp) {
    warning(sprintf("La consulta conjunta (%d/%d) no coincide con la suma por clúster (%d/%d).",
                    real$total, real$bp, n_total, n_bp), immediate. = TRUE)
  }

  clave <- digest::digest(list(simbolos = simbolos_v, clusters = as.character(clusters_v),
                               universo = sort(universo), params = PARAMS,
                               semilla = SEMILLA_NULO, version = VERSION_GPROFILER))
  ruta_parcial <- file.path(DIR_CACHE, paste0("E4_nulo_parcial_", etiqueta, "_", clave, ".rds"))
  if (file.exists(ruta_parcial)) {
    nulos <- readRDS(ruta_parcial)
    cat(sprintf("Reanudando: %d permutaciones ya guardadas\n", nrow(nulos)))
  }

  t_inicio <- proc.time()
  cl_par <- makeCluster(max(1, min(N_NUCLEOS, parallel::detectCores() - 1)))
  tryCatch({
    clusterEvalQ(cl_par, suppressPackageStartupMessages(library(gprofiler2)))
    clusterExport(cl_par, c("construir_listas_cluster", "consultar_gost"), envir = globalenv())
    for (ronda in seq_len(MAX_RONDAS)) {
      pendientes <- setdiff(seq_len(N_PERMUTACIONES), nulos$perm)
      if (length(pendientes) == 0) break
      cat(sprintf("--- Ronda %d: %d permutaciones pendientes ---\n", ronda, length(pendientes)))
      for (lote in split(pendientes, ceiling(seq_along(pendientes) / TAMANO_LOTE))) {
        res_lote <- do.call(rbind, parLapply(
          cl_par, lote, contar_terminos,
          simbolos = simbolos_v, clusters = clusters_v, universo = universo,
          params = PARAMS, semilla = SEMILLA_NULO))
        exitosas <- res_lote[!is.na(res_lote$total), c("perm", "total", "bp"), drop = FALSE]
        nulos <- rbind(nulos, exitosas)
        saveRDS(nulos, ruta_parcial)
        cat(sprintf("  %4d / %d | %.0f min\n", nrow(nulos), N_PERMUTACIONES,
                    as.numeric(proc.time() - t_inicio)[3] / 60))
        if (nrow(exitosas) == 0) {
          stop("Falló un lote completo: g:Profiler no responde. El avance quedó guardado; ",
               "vuelve a ejecutar el script para reanudar.")
        }
      }
    }
  }, finally = stopCluster(cl_par))

  pendientes <- setdiff(seq_len(N_PERMUTACIONES), nulos$perm)
  if (length(pendientes) > 0) {
    stop(sprintf("Quedaron %d permutaciones pendientes; vuelve a ejecutar para reanudar.",
                 length(pendientes)))
  }
  nulos <- nulos[order(nulos$perm), ]
  N <- nrow(nulos)
  p_total <- (sum(nulos$total >= real$total) + 1) / (N + 1)
  p_bp    <- (sum(nulos$bp    >= real$bp)    + 1) / (N + 1)
  cat(sprintf("PRINCIPAL GO:BP : %d | nulo: media %.2f, DE %.2f | p = %.4f\n",
              real$bp, mean(nulos$bp), sd(nulos$bp), p_bp))
  cat(sprintf("BP + MF + CC    : %d | nulo: media %.2f, DE %.2f | p = %.4f\n",
              real$total, mean(nulos$total), sd(nulos$total), p_total))

  write.csv(data.frame(Modelo = c("Real", paste0("Nulo_", nulos$perm)),
                       Terminos_Total = c(real$total, nulos$total),
                       Terminos_GO_BP = c(real$bp, nulos$bp)),
            file.path(dir_exp, paste0("E4_nulo_", etiqueta, ".csv")), row.names = FALSE)

  g <- ggplot(data.frame(v = nulos$bp), aes(x = v)) +
    geom_histogram(binwidth = 1, fill = "steelblue", color = "black", alpha = 0.7) +
    geom_vline(xintercept = real$bp, color = "red", linetype = "dashed", linewidth = 1) +
    labs(title = sprintf("E4 (%s): modelo nulo, términos GO:BP", etiqueta),
         subtitle = sprintf("Real = %d | nulo: media %.1f | p = %.3f | %d permutaciones",
                            real$bp, mean(nulos$bp), p_bp, N),
         x = "Términos GO:BP significativos", y = "Frecuencia") +
    theme_minimal()
  ggsave(file.path(dir_exp, paste0("E4_histograma_nulo_", etiqueta, ".png")),
         g, width = 8, height = 5, dpi = 150)
}

# =============================================================================
# 6. RESUMEN Y EXPORTACIÓN
# =============================================================================
excl_df <- cobertura[cobertura$Arbol %in% excluir, ]
excl_df$HGNC_Symbol      <- simbolo_por_arbol[excl_df$Arbol]
excl_df$Cluster_Pipeline <- asig_pipeline$Cluster_Final[match(excl_df$Arbol, asig_pipeline$Arbol)]
excl_df <- excl_df[order(excl_df$N_Especies_Originales), ]

resumen <- data.frame(
  Metrica = c("Etiqueta", "Umbral de proporción injertada", "Árboles excluidos",
              "Excluidos que estaban en clústeres enriquecidos del pipeline",
              "Árboles en la submatriz", "Clústeres iniciales MST-kNN",
              "Clúster inicial más grande", "Árboles aislados por MST-kNN",
              "Clústeres finales", "Iteraciones de subdivisión", "Tope de iteraciones alcanzado",
              "Clústeres de 1 árbol", "Clústeres analizados (>= 15 genes)",
              "Silhouette global",
              "Clústeres con términos", "Términos (BP + MF + CC)", "Términos GO:BP",
              "Términos del pipeline recuperados", "Términos GO:BP del pipeline recuperados",
              "Nulo GO:BP: media", "Nulo GO:BP: DE", "p GO:BP (principal)",
              "Nulo total: media", "Nulo total: DE", "p total (complementario)",
              "ARI con la partición del pipeline", "Árboles en común para el ARI",
              "Universo de fondo (genes)", "Versión de g:Profiler",
              "Tiempo MST-kNN (s)", "Tiempo subdivisión (s)"),
  Valor = c(etiqueta, if (AUTOPRUEBA) "Inf" else UMBRAL_INJERTO, length(excluir),
            sum(excl_df$Cluster_Pipeline %in% cl_enriq),
            length(part$cl_final) + part$n_aislados, part$k_inicial,
            part$max_inicial, part$n_aislados,
            length(tam), part$iteraciones, as.character(part$tope_alcanzado),
            sum(tam == 1), length(listas),
            round(part$sil_global, 4),
            length(unique(terminos_df$Cluster)), n_total, n_bp,
            sprintf("%d de %d", recuperados, length(ids_pipeline)),
            sprintf("%d de %d", recuperados_bp, length(ids_pipeline_bp)),
            if (nrow(nulos)) round(mean(nulos$bp), 3) else NA,
            if (nrow(nulos)) round(sd(nulos$bp), 3) else NA,
            signif(p_bp, 4),
            if (nrow(nulos)) round(mean(nulos$total), 3) else NA,
            if (nrow(nulos)) round(sd(nulos$total), 3) else NA,
            signif(p_total, 4),
            round(ari, 4), length(comun),
            length(universo), VERSION_GPROFILER,
            round(part$t_mst_s, 1), round(part$t_sub_s, 1)),
  stringsAsFactors = FALSE
)

cat("\n=== RESUMEN E4 ===\n")
print(resumen, right = FALSE)

write.csv(resumen, file.path(dir_exp, paste0("E4_resumen_", etiqueta, ".csv")), row.names = FALSE)
write.csv(terminos_df, file.path(dir_exp, paste0("E4_terminos_", etiqueta, ".csv")), row.names = FALSE)
saveRDS(data.frame(Arbol = names(cl_final), Cluster = as.integer(cl_final)),
        file.path(dir_exp, paste0("E4_asignaciones_", etiqueta, ".rds")))

wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen", paste("E4 — Exclusión de árboles con injerto alto:", etiqueta), resumen)
wb <- agregar_hoja_formateada(wb, "Seguimiento_Clusters", "Clústeres enriquecidos del pipeline tras la exclusión", seguimiento)
wb <- agregar_hoja_formateada(wb, "Terminos", "Términos significativos tras la exclusión", terminos_df)
wb <- agregar_hoja_formateada(wb, "Arboles_Excluidos", "Árboles excluidos y su clúster en el pipeline", excl_df)
saveWorkbook(wb, file.path(dir_exp, paste0("E4_injerto_alto_", etiqueta, ".xlsx")), overwrite = TRUE)

if (AUTOPRUEBA) {
  ok <- isTRUE(all.equal(ari, 1)) && n_total == nrow(terminos_pipeline) &&
        n_bp == sum(terminos_pipeline$Fuente == "GO:BP")
  if (ok) {
    cat("\n[OK] Autoprueba superada: sin exclusiones se reproduce el pipeline",
        "(ARI = 1 y los mismos términos).\n")
  } else {
    warning("Autoprueba NO superada: sin exclusiones el script debería reproducir el pipeline.",
            immediate. = TRUE)
  }
}

if (!AUTOPRUEBA) consolidar_umbrales(dir_exp)

cat("\nArchivos guardados en:", dir_exp, "\n")
cat("=== FIN E4 ===\n")
