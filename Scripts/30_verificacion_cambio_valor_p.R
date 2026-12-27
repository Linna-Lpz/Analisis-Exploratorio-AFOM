# ==============================================================================
# 30_verificacion_cambio_valor_p.R
# ¿Por qué el valor p del modelo nulo (GO:BP) pasó de 0,08 a 0,048?
#
# Entre la versión anterior del script 12 (publicada en agosto de 2026) y la
# actual cambiaron, para GO:BP:
#   - el tamaño mínimo de clúster (de 10 a 15 genes)
#   - las fuentes consultadas (de GO:BP a GO:BP, GO:MF y GO:CC)
#   - el mínimo de genes del clúster en el término (de sin mínimo a 3)
#   - el fondo (de los genes con clúster a todos los genes con símbolo HGNC)
#   - el número de permutaciones (de 50 a 1.000)
#   - la fórmula del valor p (de c/N a (c + 1)/(N + 1))
#
# Paso 1: repite la consulta de los clústeres reales aplicando los cambios de a
#         uno, para ver cuál lleva de 40 a 33 términos.
# Paso 2: repite las 50 permutaciones de la versión anterior (mismas semillas)
#         sin el mínimo de 3 genes y las compara con los valores guardados.
#
# Paso 3 (opcional, unas 2 horas): calcula el valor p con las 1.000 permutaciones
#         y sin el mínimo de 3 genes, para saber cuánto depende el resultado
#         definitivo de ese filtro. Si se interrumpe, continúa donde quedó.
#
# Uso:  Rscript Scripts/30_verificacion_cambio_valor_p.R           (pasos 1 y 2)
#       Rscript Scripts/30_verificacion_cambio_valor_p.R --paso3   (solo paso 3)
#
# Requiere conexión a g:Profiler. No modifica los resultados del script 12.
# Salidas (Resultados/Evaluación/): verificacion_cambio_p_real.csv,
#                                   verificacion_cambio_p_permutaciones.csv,
#                                   verificacion_cambio_p_sin_filtro_1000.csv
# ==============================================================================
source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))
suppressPackageStartupMessages(library(gprofiler2))

SEMILLA <- 42   # la misma de ambas versiones del script 12

# Valores de la corrida del 11-11-2026 con la versión anterior del script 12
REAL_ANTERIOR  <- 40
NULOS_ANTERIOR <- c(11, 28, 23, 9, 2, 8, 8, 12, 70, 5, 15, 16, 6, 54, 20, 10, 27,
                    6, 18, 23, 16, 17, 9, 8, 2, 20, 20, 21, 3, 20, 10, 14, 14, 19,
                    20, 57, 1, 21, 33, 14, 10, 1, 19, 5, 3, 33, 16, 43, 21, 3)

# Mismos genes y clústeres que el script 12
df       <- cargar_genes_clusters()
simbolos <- as.character(df$HGNC_Symbol)
columna  <- resolver_columna_cluster(colnames(df), resolver_algoritmo())
universo <- unique(simbolos[!is.na(simbolos) & simbolos != ""])
validos  <- !is.na(simbolos) & simbolos != "" & !is.na(df[[columna]])
simbolos <- simbolos[validos]
clusters <- df[[columna]][validos]
cat("Versión de g:Profiler:", obtener_version_gprofiler(), "\n")

consultar <- function(clusters, min_genes, fuentes) {
  params <- PARAMS_ENRIQUECIMIENTO
  params$fuentes          <- fuentes
  params$min_interseccion <- 1            # sin filtro: se aplica al contar
  res <- consultar_gost(construir_listas_cluster(simbolos, clusters, min_genes),
                        universo, params = params)
  if (nrow(res) == 0) return(res)
  res[res$source == "GO:BP", , drop = FALSE]
}
contar <- function(res, min_inter) if (nrow(res) == 0) 0L else sum(res$intersection_size >= min_inter)

valor_p <- function(nulos, real) (sum(nulos >= real) + 1) / (length(nulos) + 1)

# ------------------------------------------------------------------------------
# PASO 3 (opcional): 1.000 permutaciones, con y sin el mínimo de 3 genes
# ------------------------------------------------------------------------------
if ("--paso3" %in% commandArgs(trailingOnly = TRUE)) {
  N_PERM <- 1000
  FUENTES <- PARAMS_ENRIQUECIMIENTO$fuentes
  real    <- consultar(clusters, 15, FUENTES)
  # El avance se identifica por los datos y la versión de g:Profiler
  clave <- digest::digest(list(simbolos, as.character(clusters), sort(universo),
                               FUENTES, SEMILLA, obtener_version_gprofiler()))
  ruta_avance <- file.path(DIR_CACHE, paste0("cambio_p_sin_filtro_", clave, ".rds"))
  avance <- if (file.exists(ruta_avance)) readRDS(ruta_avance) else
    data.frame(perm = integer(0), sin_minimo = integer(0), con_minimo_3 = integer(0))
  pendientes <- setdiff(seq_len(N_PERM), avance$perm)
  cat(sprintf("Permutaciones pendientes: %d de %d\n", length(pendientes), N_PERM))

  una <- function(i) {
    set.seed(SEMILLA + i)
    res <- consultar(sample(clusters), 15, FUENTES)
    data.frame(perm = i, sin_minimo = contar(res, 1), con_minimo_3 = contar(res, 3))
  }
  cl <- parallel::makeCluster(2)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(gprofiler2)))
  parallel::clusterExport(cl, c("consultar", "contar", "consultar_gost", "construir_listas_cluster",
                                "PARAMS_ENRIQUECIMIENTO", "simbolos", "clusters", "universo",
                                "SEMILLA", "FUENTES"))
  tryCatch({
    for (lote in split(pendientes, ceiling(seq_along(pendientes) / 20))) {
      avance <- rbind(avance, do.call(rbind, parallel::parLapply(cl, lote, una)))
      saveRDS(avance, ruta_avance)
      cat(sprintf("  %d / %d\n", nrow(avance), N_PERM))
    }
  }, finally = parallel::stopCluster(cl))

  avance <- avance[order(avance$perm), ]
  paso3 <- data.frame(
    Criterio       = c("Sin mínimo de genes por término", "Mínimo de 3 genes por término"),
    Real           = c(contar(real, 1), contar(real, 3)),
    Media_nula     = round(c(mean(avance$sin_minimo), mean(avance$con_minimo_3)), 2),
    N_igual_o_mayor = c(sum(avance$sin_minimo >= contar(real, 1)),
                        sum(avance$con_minimo_3 >= contar(real, 3))),
    p              = signif(c(valor_p(avance$sin_minimo, contar(real, 1)),
                              valor_p(avance$con_minimo_3, contar(real, 3))), 4)
  )
  cat("\n=== PASO 3: 1.000 PERMUTACIONES, GO:BP ===\n")
  print(paso3, row.names = FALSE)
  write.csv(paso3, file.path(DIR_EVALUACION, "verificacion_cambio_p_sin_filtro_1000.csv"),
            row.names = FALSE)
  quit(save = "no")
}

# ------------------------------------------------------------------------------
# PASO 1: clústeres reales, un cambio a la vez
# ------------------------------------------------------------------------------
tres    <- PARAMS_ENRIQUECIMIENTO$fuentes
r_10_bp <- consultar(clusters, 10, "GO:BP")
r_15_bp <- consultar(clusters, 15, "GO:BP")
r_15_3f <- consultar(clusters, 15, tres)

paso1 <- data.frame(
  Configuracion = c("Versión anterior (>= 10 genes, solo GO:BP, sin mínimo por término)",
                    "+ clústeres de >= 15 genes",
                    "+ tres fuentes GO",
                    "+ mínimo de 3 genes por término (versión actual)"),
  Terminos_GO_BP = c(contar(r_10_bp, 1), contar(r_15_bp, 1),
                     contar(r_15_3f, 1), contar(r_15_3f, 3))
)
cat("\n=== PASO 1: TÉRMINOS GO:BP DE LOS CLÚSTERES REALES ===\n")
print(paso1, row.names = FALSE)
write.csv(paso1, file.path(DIR_EVALUACION, "verificacion_cambio_p_real.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# PASO 2: las 50 permutaciones de la versión anterior
# ------------------------------------------------------------------------------
cat("\nRepitiendo las 50 permutaciones de la versión anterior...\n")
paso2 <- do.call(rbind, lapply(seq_along(NULOS_ANTERIOR), function(i) {
  set.seed(SEMILLA + i)
  res <- consultar(sample(clusters), 10, "GO:BP")
  if (i %% 10 == 0) cat(sprintf("  %d / %d\n", i, length(NULOS_ANTERIOR)))
  data.frame(Permutacion = i, Guardado_version_anterior = NULOS_ANTERIOR[i],
             Sin_minimo = contar(res, 1), Con_minimo_3 = contar(res, 3))
}))
write.csv(paso2, file.path(DIR_EVALUACION, "verificacion_cambio_p_permutaciones.csv"), row.names = FALSE)

real_sin <- paso1$Terminos_GO_BP[1]
real_con <- paso1$Terminos_GO_BP[4]

cat("\n=== PASO 2: MISMAS 50 PERMUTACIONES ===\n")
cat(sprintf("Coinciden con la versión anterior (sin mínimo): %d de %d\n",
            sum(paso2$Sin_minimo == paso2$Guardado_version_anterior), nrow(paso2)))
cat(sprintf("p con 50 permutaciones, sin mínimo : %.3f\n", valor_p(paso2$Sin_minimo, real_sin)))
cat(sprintf("p con 50 permutaciones, mínimo de 3: %.3f\n", valor_p(paso2$Con_minimo_3, real_con)))

cat("\n=== LECTURA ===\n")
if (real_sin == REAL_ANTERIOR && paso1$Terminos_GO_BP[3] == REAL_ANTERIOR && real_con < REAL_ANTERIOR) {
  cat("Confirmado: solo el mínimo de 3 genes por término cambia el conteo real (de ",
      REAL_ANTERIOR, " a ", real_con, ").\n", sep = "")
} else {
  cat("No confirmado: revisar en la tabla del paso 1 qué cambio altera el conteo.\n",
      "Si la primera fila no da ", REAL_ANTERIOR,
      ", puede haber cambiado la versión de g:Profiler.\n", sep = "")
}
