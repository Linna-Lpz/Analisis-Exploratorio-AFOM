# =============================================================================
# 27_experimento_E8_validacion_distancia.R
# EXPERIMENTO E8: Validación de la matriz de distancias Robinson-Foulds
#
# PROPÓSITO:
#   1. Verificar propiedades matemáticas de la matriz de distancias del pipeline
#      (Resultados/cache/matriz_rf.rds, 15.868 x 15.868):
#        - Simetría exacta (m[i, j] == m[j, i] para todo par i, j)
#        - Diagonal exactamente igual a 0
#        - Todos los valores finitos (sin NA/NaN/Inf) y en el intervalo [0, 1]
#   2. Contrastar la distancia del pipeline (TreeDist::RobinsonFoulds) contra
#      una implementación independiente (phangorn::RF.dist(..., normalize = TRUE))
#      en una muestra aleatoria de 10.000 pares de árboles injertados.
#
# SALIDAS (en Resultados/Evaluación/experimentos/):
#   - E8_validacion_distancia_resumen.csv
#   - E8_validacion_distancia_pares.csv
#   - E8_validacion_distancia.xlsx
# =============================================================================

library(ape)
library(phangorn)
library(openxlsx)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

N_PARES    <- 10000L
SEMILLA    <- 42L
TOLERANCIA <- 1e-12

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

t_inicio <- proc.time()

# =============================================================================
# 1. CARGAR MATRIZ RF DEL PIPELINE Y VERIFICAR PROPIEDADES GLOBALES
# =============================================================================
cat("=== E8: VERIFICACIÓN DE PROPIEDADES DE LA MATRIZ RF ===\n")

ruta_matriz <- file.path(DIR_CACHE, "matriz_rf.rds")
if (!file.exists(ruta_matriz)) {
  stop("No se encontró la matriz RF en caché: ", ruta_matriz,
       "\nEjecuta primero 04_calcular_matriz_rf.R")
}

m <- readRDS(ruta_matriz)
n <- nrow(m)
cat(sprintf("Matriz cargada: %d x %d\n", nrow(m), ncol(m)))

es_cuadrada   <- (nrow(m) == ncol(m))
nombres_igual <- identical(rownames(m), colnames(m))

# Diagonal
diag_vals     <- diag(m)
diag_cero     <- all(!is.na(diag_vals) & diag_vals == 0)
max_abs_diag  <- max(abs(diag_vals), na.rm = TRUE)

# Valores NA / NaN / Inf y rango [0, 1]
n_na          <- sum(is.na(m))
n_no_finitos  <- sum(!is.finite(m))
val_min       <- min(m, na.rm = TRUE)
val_max       <- max(m, na.rm = TRUE)
en_rango_01   <- (n_na == 0L) && (n_no_finitos == 0L) && (val_min >= 0) && (val_max <= 1)

# Simetría exacta por bloques (evita duplicar la matriz completa de ~2 GB en RAM)
cat("Verificando simetría por bloques...\n")
tam_bloque   <- 1000L
bloques      <- split(seq_len(n), ceiling(seq_len(n) / tam_bloque))
max_asimetria <- 0
for (b1 in seq_along(bloques)) {
  idx1 <- bloques[[b1]]
  for (b2 in b1:length(bloques)) {
    idx2 <- bloques[[b2]]
    diff_b <- max(abs(m[idx1, idx2, drop = FALSE] - t(m[idx2, idx1, drop = FALSE])))
    if (diff_b > max_asimetria) max_asimetria <- diff_b
  }
}
es_simetrica <- (max_asimetria == 0)

cat(sprintf("  Cuadrada (%d x %d) : %s\n", nrow(m), ncol(m), es_cuadrada))
cat(sprintf("  Nombres iguales    : %s\n", nombres_igual))
cat(sprintf("  Simétrica exacta   : %s (máx |m - t(m)| = %g)\n", es_simetrica, max_asimetria))
cat(sprintf("  Diagonal == 0      : %s (máx |diag| = %g)\n", diag_cero, max_abs_diag))
cat(sprintf("  NA / no finitos    : %d / %d\n", n_na, n_no_finitos))
cat(sprintf("  Rango [min, max]   : [%.6f, %.6f] (en [0, 1]: %s)\n", val_min, val_max, en_rango_01))

# =============================================================================
# 2. MUESTRA ALEATORIA DE 10.000 PARES Y CONTRASTE CON phangorn::RF.dist
# =============================================================================
cat(sprintf("\n=== E8: CONTRASTE CONTRA phangorn::RF.dist (%d PARES) ===\n", N_PARES))

dir_injertados <- file.path(DIR_PROCESSED, "arboles_injertados")
bosque_injertado <- tryCatch(
  leer_bosque_zip(
    directorio  = dir_injertados,
    ext_interna = EXTENSION_ARBOLES,
    dir_cache   = DIR_CACHE
  ),
  error = function(e) {
    stop("No se encontró el bosque injertado ni en caché ni en ", dir_injertados,
         "\nEjecuta primero 03_comparar_medioide_vs_arboles.R\nDetalle: ",
         conditionMessage(e))
  }
)

nombres_comunes <- intersect(rownames(m), names(bosque_injertado))
n_comunes <- length(nombres_comunes)
cat(sprintf("Árboles en común (matriz y bosque injertado): %d\n", n_comunes))

# Muestrear N_PARES pares únicos no ordenados (i < j)
set.seed(SEMILLA)
n_sobre <- as.integer(N_PARES * 1.2)
idx_a <- sample.int(n_comunes, n_sobre, replace = TRUE)
idx_b <- sample.int(n_comunes, n_sobre, replace = TRUE)
ok <- idx_a != idx_b
p_min <- pmin(idx_a[ok], idx_b[ok])
p_max <- pmax(idx_a[ok], idx_b[ok])
pares_idx <- unique(data.frame(i = p_min, j = p_max))
if (nrow(pares_idx) < N_PARES) {
  stop("No se obtuvieron suficientes pares únicos: ", nrow(pares_idx))
}
pares_idx <- pares_idx[seq_len(N_PARES), , drop = FALSE]
rownames(pares_idx) <- NULL

nom_a <- nombres_comunes[pares_idx$i]
nom_b <- nombres_comunes[pares_idx$j]

# Extraer distancias del pipeline y liberar la matriz de 2 GB antes del bucle
rf_pipeline <- m[cbind(nom_a, nom_b)]
rm(m); invisible(gc(verbose = FALSE))

rf_phangorn <- numeric(N_PARES)
for (k in seq_len(N_PARES)) {
  rf_phangorn[k] <- as.numeric(
    phangorn::RF.dist(
      bosque_injertado[[nom_a[k]]],
      bosque_injertado[[nom_b[k]]],
      check.labels = TRUE,
      rooted       = FALSE,
      normalize    = TRUE
    )
  )
  if (k %% 2000L == 0L || k == N_PARES) {
    cat(sprintf("  %d / %d pares calculados con phangorn\n", k, N_PARES))
  }
}

rm(bosque_injertado); invisible(gc(verbose = FALSE))

diff_abs <- abs(rf_pipeline - rf_phangorn)
coincide <- diff_abs <= TOLERANCIA

pares_df <- data.frame(
  Arbol_1     = nom_a,
  Arbol_2     = nom_b,
  RF_Pipeline = rf_pipeline,
  RF_phangorn = rf_phangorn,
  Diff_Abs    = diff_abs,
  Coincide    = coincide,
  stringsAsFactors = FALSE
)

# =============================================================================
# 3. RESUMEN DE RESULTADOS
# =============================================================================
n_coinciden     <- sum(coincide, na.rm = TRUE)
n_discrepantes  <- sum(!coincide, na.rm = TRUE)
max_diff_abs    <- max(diff_abs, na.rm = TRUE)
mean_diff_abs   <- mean(diff_abs, na.rm = TRUE)
cor_pearson     <- suppressWarnings(cor(rf_pipeline, rf_phangorn, method = "pearson"))
tiempo_s        <- round(as.numeric((proc.time() - t_inicio)["elapsed"]), 1)

prueba_matriz   <- es_cuadrada && nombres_igual && es_simetrica && diag_cero && en_rango_01
prueba_phangorn <- (n_coinciden == N_PARES)
prueba_superada <- prueba_matriz && prueba_phangorn

resumen_df <- data.frame(
  Metrica = c(
    "dimension_matriz",
    "es_cuadrada",
    "nombres_filas_y_columnas_iguales",
    "es_simetrica_exacta",
    "max_asimetria",
    "diagonal_igual_cero",
    "max_abs_diagonal",
    "n_valores_NA",
    "n_valores_no_finitos",
    "valor_minimo",
    "valor_maximo",
    "valores_en_0_1",
    "pares_muestreados_phangorn",
    "semilla_muestreo",
    "tolerancia_comparacion",
    "pares_coincidentes_phangorn",
    "pares_discrepantes_phangorn",
    "porcentaje_coincidencia_phangorn",
    "max_diferencia_absoluta",
    "media_diferencia_absoluta",
    "correlacion_pearson",
    "prueba_matriz_superada",
    "prueba_phangorn_superada",
    "prueba_superada",
    "tiempo_ejecucion_s"
  ),
  Valor = c(
    paste0(n, " x ", n),
    as.character(es_cuadrada),
    as.character(nombres_igual),
    as.character(es_simetrica),
    as.character(max_asimetria),
    as.character(diag_cero),
    as.character(max_abs_diag),
    n_na,
    n_no_finitos,
    round(val_min, 6),
    round(val_max, 6),
    as.character(en_rango_01),
    N_PARES,
    SEMILLA,
    as.character(TOLERANCIA),
    n_coinciden,
    n_discrepantes,
    round(100 * n_coinciden / N_PARES, 4),
    signif(max_diff_abs, 6),
    signif(mean_diff_abs, 6),
    round(cor_pearson, 8),
    as.character(prueba_matriz),
    as.character(prueba_phangorn),
    as.character(prueba_superada),
    tiempo_s
  ),
  stringsAsFactors = FALSE
)

cat("\n=== RESUMEN E8: VALIDACIÓN DE LA MATRIZ DE DISTANCIAS ===\n")
print(resumen_df, row.names = FALSE)

if (prueba_superada) {
  cat(sprintf("\n[OK] Prueba superada: matriz simétrica con diagonal 0 en [0, 1] y 100%% de coincidencia con phangorn::RF.dist en %d pares.\n",
              N_PARES))
} else {
  warning(sprintf("Prueba NO superada: matriz=%s, phangorn=%s (%d discrepantes, máx diff=%g).",
                  prueba_matriz, prueba_phangorn, n_discrepantes, max_diff_abs),
          immediate. = TRUE)
}

# =============================================================================
# 4. EXPORTAR RESULTADOS
# =============================================================================
ruta_resumen_csv <- file.path(dir_exp, "E8_validacion_distancia_resumen.csv")
ruta_pares_csv   <- file.path(dir_exp, "E8_validacion_distancia_pares.csv")
ruta_xlsx        <- file.path(dir_exp, "E8_validacion_distancia.xlsx")

write.csv(resumen_df, ruta_resumen_csv, row.names = FALSE)
write.csv(pares_df, ruta_pares_csv, row.names = FALSE)

discrepancias_df <- pares_df[!pares_df$Coincide, , drop = FALSE]
if (nrow(discrepancias_df) == 0) {
  discrepancias_df <- data.frame(
    Arbol_1 = "NINGUNO",
    Nota    = sprintf("Los %d pares coincidieron con phangorn::RF.dist dentro de tolerancia %g.",
                      N_PARES, TOLERANCIA),
    stringsAsFactors = FALSE
  )
}

wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen",
                              "E8 — Validación de la matriz RF (propiedades + contraste con phangorn)",
                              resumen_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Discrepancias",
                              "Pares con diferencia > tolerancia",
                              discrepancias_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Muestra_Pares",
                              sprintf("Contraste de %d pares aleatorios (pipeline vs. phangorn)", N_PARES),
                              pares_df, anchos_col = "auto")
saveWorkbook(wb, ruta_xlsx, overwrite = TRUE)

cat("\nArchivos guardados:\n")
cat("  -", ruta_resumen_csv, "\n")
cat("  -", ruta_pares_csv, "\n")
cat("  -", ruta_xlsx, "\n")
cat("=== E8 COMPLETADO ===\n")
