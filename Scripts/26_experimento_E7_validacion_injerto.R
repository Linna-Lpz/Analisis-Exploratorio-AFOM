# =============================================================================
# 26_experimento_E7_validacion_injerto.R
# EXPERIMENTO E7: Validación topológica del injerto filogenético
#
# PROPÓSITO:
#   Verificar empíricamente sobre los 15.544 árboles injertados (y los 324
#   completos como control) que, al retirar de cada árbol injertado las hojas
#   copiadas desde el medoide mediante ape::drop.tip(), el árbol resultante
#   conserva exactamente la misma topología que el árbol original (distancia
#   Robinson-Foulds = 0).
#
#   Se evalúa con ape::dist.topo(..., method = "PH85") (distancia RF sin raíz
#   en ape) y se contrasta con TreeDist::RobinsonFoulds(..., normalize = FALSE).
#
# SALIDAS (en Resultados/Evaluación/experimentos/):
#   - E7_validacion_injerto_resumen.csv
#   - E7_validacion_injerto_detalle.csv
#   - E7_validacion_injerto.xlsx
# =============================================================================

library(ape)
library(TreeDist)
library(openxlsx)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

t_inicio <- proc.time()

# =============================================================================
# 1. LECTURA DE BOSQUES (ORIGINAL E INJERTADO)
# =============================================================================
cat("=== E7: LECTURA DE BOSQUES ===\n")

bosque_original <- leer_bosque_zip(
  directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
  ext_interna = EXTENSION_ARBOLES,
  dir_cache   = DIR_CACHE
)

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

nombres_comunes <- intersect(names(bosque_original), names(bosque_injertado))
cat(sprintf("Árboles originales : %d\n", length(bosque_original)))
cat(sprintf("Árboles injertados : %d\n", length(bosque_injertado)))
cat(sprintf("Árboles en común   : %d\n", length(nombres_comunes)))

if (length(nombres_comunes) != length(bosque_original)) {
  warning(sprintf("Faltan %d árboles en el bosque injertado.",
                  length(bosque_original) - length(nombres_comunes)),
          immediate. = TRUE)
}

# =============================================================================
# 2. VERIFICACIÓN POR ÁRBOL: PODAR HOJAS COPIADAS Y MEDIR RF CONTRA ORIGINAL
# =============================================================================
cat("\n=== E7: VERIFICANDO PRESERVACIÓN TOPOLÓGICA ===\n")

n_total <- length(nombres_comunes)
n_orig_v      <- integer(n_total)
n_inj_v       <- integer(n_total)
n_copiadas_v  <- integer(n_total)
n_faltantes_v <- integer(n_total)
es_injertado  <- logical(n_total)
rf_ape_v      <- numeric(n_total)
rf_treedist_v <- numeric(n_total)
estado_v      <- character(n_total)

for (i in seq_len(n_total)) {
  nom <- nombres_comunes[i]
  t_orig <- bosque_original[[nom]]
  t_inj  <- bosque_injertado[[nom]]

  tips_orig <- t_orig$tip.label
  tips_inj  <- t_inj$tip.label

  hojas_copiadas  <- setdiff(tips_inj, tips_orig)
  hojas_faltantes <- setdiff(tips_orig, tips_inj)

  n_orig_v[i]      <- length(tips_orig)
  n_inj_v[i]       <- length(tips_inj)
  n_copiadas_v[i]  <- length(hojas_copiadas)
  n_faltantes_v[i] <- length(hojas_faltantes)
  es_injertado[i]  <- length(hojas_copiadas) > 0L

  if (length(hojas_faltantes) > 0L) {
    rf_ape_v[i]      <- NA_real_
    rf_treedist_v[i] <- NA_real_
    estado_v[i]      <- "ERROR_FALTAN_HOJAS_ORIGINALES"
    next
  }

  # Quitar las hojas copiadas del medoide usando ape::drop.tip()
  t_podado <- if (length(hojas_copiadas) > 0L) {
    ape::drop.tip(t_inj, hojas_copiadas)
  } else {
    t_inj
  }

  # Comparación topológica sin raíz con ape (PH85 = distancia Robinson-Foulds)
  rf_a <- tryCatch(
    as.numeric(ape::dist.topo(ape::unroot(t_podado), ape::unroot(t_orig),
                              method = "PH85")),
    error = function(e) NA_real_
  )

  # Contraste con TreeDist::RobinsonFoulds (sin normalizar, sin raíz)
  rf_td <- tryCatch(
    as.numeric(TreeDist::RobinsonFoulds(t_podado, t_orig, normalize = FALSE)),
    error = function(e) NA_real_
  )

  rf_ape_v[i]      <- rf_a
  rf_treedist_v[i] <- rf_td
  estado_v[i]      <- if (!is.na(rf_a) && rf_a == 0 && !is.na(rf_td) && rf_td == 0) {
    "OK"
  } else if (is.na(rf_a) || is.na(rf_td)) {
    "ERROR_CALCULO"
  } else {
    "DISCREPANCIA_RF"
  }

  if (i %% 2500 == 0 || i == n_total) {
    cat(sprintf("  %d / %d árboles verificados\n", i, n_total))
  }
}

detalle_df <- data.frame(
  Arbol              = nombres_comunes,
  N_Hojas_Original   = n_orig_v,
  N_Hojas_Injertado  = n_inj_v,
  N_Hojas_Copiadas   = n_copiadas_v,
  N_Hojas_Faltantes  = n_faltantes_v,
  Es_Injertado       = es_injertado,
  RF_ape             = rf_ape_v,
  RF_TreeDist        = rf_treedist_v,
  Estado             = estado_v,
  stringsAsFactors   = FALSE
)

rm(bosque_original, bosque_injertado); invisible(gc(verbose = FALSE))

# =============================================================================
# 3. RESUMEN DE RESULTADOS
# =============================================================================
solo_inj <- detalle_df[detalle_df$Es_Injertado, , drop = FALSE]
solo_comp <- detalle_df[!detalle_df$Es_Injertado, , drop = FALSE]

n_inj_total     <- nrow(solo_inj)
n_inj_rf0_ape   <- sum(!is.na(solo_inj$RF_ape) & solo_inj$RF_ape == 0)
n_inj_rf0_td    <- sum(!is.na(solo_inj$RF_TreeDist) & solo_inj$RF_TreeDist == 0)
n_inj_distintos <- sum(!is.na(solo_inj$RF_ape) & solo_inj$RF_ape > 0)
n_inj_errores   <- sum(is.na(solo_inj$RF_ape) | solo_inj$N_Hojas_Faltantes > 0)
max_rf_ape_inj  <- if (any(!is.na(solo_inj$RF_ape))) max(solo_inj$RF_ape, na.rm = TRUE) else NA_real_
max_rf_td_inj   <- if (any(!is.na(solo_inj$RF_TreeDist))) max(solo_inj$RF_TreeDist, na.rm = TRUE) else NA_real_

n_comp_total    <- nrow(solo_comp)
n_comp_rf0_ape  <- sum(!is.na(solo_comp$RF_ape) & solo_comp$RF_ape == 0)

tiempo_s <- round(as.numeric((proc.time() - t_inicio)["elapsed"]), 1)

prueba_superada <- (n_inj_rf0_ape == n_inj_total) &&
  (n_inj_rf0_td == n_inj_total) &&
  (n_comp_rf0_ape == n_comp_total) &&
  (n_inj_errores == 0)

resumen_df <- data.frame(
  Metrica = c(
    "arboles_totales_verificados",
    "arboles_completos_sin_injerto",
    "arboles_completos_con_RF0_ape",
    "arboles_injertados_evaluados",
    "arboles_injertados_con_RF0_ape",
    "arboles_injertados_con_RF0_TreeDist",
    "arboles_injertados_con_RF_mayor_0",
    "arboles_injertados_con_error_o_NA",
    "porcentaje_injertados_RF0",
    "max_RF_ape_injertados",
    "max_RF_TreeDist_injertados",
    "hojas_copiadas_media_injertados",
    "hojas_copiadas_mediana_injertados",
    "hojas_copiadas_max_injertados",
    "prueba_superada",
    "tiempo_ejecucion_s"
  ),
  Valor = c(
    n_total,
    n_comp_total,
    n_comp_rf0_ape,
    n_inj_total,
    n_inj_rf0_ape,
    n_inj_rf0_td,
    n_inj_distintos,
    n_inj_errores,
    round(100 * n_inj_rf0_ape / n_inj_total, 4),
    max_rf_ape_inj,
    max_rf_td_inj,
    round(mean(solo_inj$N_Hojas_Copiadas), 2),
    median(solo_inj$N_Hojas_Copiadas),
    max(solo_inj$N_Hojas_Copiadas),
    as.character(prueba_superada),
    tiempo_s
  ),
  stringsAsFactors = FALSE
)

cat("\n=== RESUMEN E7: VALIDACIÓN TOPOLÓGICA DEL INJERTO ===\n")
print(resumen_df, row.names = FALSE)

if (prueba_superada) {
  cat(sprintf("\n[OK] Prueba superada: los %d árboles injertados (y los %d completos) tienen RF = 0 tras retirar las hojas copiadas.\n",
              n_inj_total, n_comp_total))
} else {
  warning(sprintf("Prueba NO superada: %d árboles injertados con RF > 0 y %d con error/NA.",
                  n_inj_distintos, n_inj_errores), immediate. = TRUE)
}

# =============================================================================
# 4. EXPORTAR RESULTADOS
# =============================================================================
ruta_resumen_csv <- file.path(dir_exp, "E7_validacion_injerto_resumen.csv")
ruta_detalle_csv <- file.path(dir_exp, "E7_validacion_injerto_detalle.csv")
ruta_xlsx        <- file.path(dir_exp, "E7_validacion_injerto.xlsx")

write.csv(resumen_df, ruta_resumen_csv, row.names = FALSE)
write.csv(detalle_df, ruta_detalle_csv, row.names = FALSE)

discrepancias_df <- detalle_df[detalle_df$Estado != "OK", , drop = FALSE]
if (nrow(discrepancias_df) == 0) {
  discrepancias_df <- data.frame(
    Arbol = "NINGUNO",
    Nota  = "Todos los árboles obtuvieron RF = 0 tras podar las hojas copiadas.",
    stringsAsFactors = FALSE
  )
}

wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen",
                              "E7 — Validación topológica del injerto (RF = 0 tras podar hojas copiadas)",
                              resumen_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Discrepancias",
                              "Árboles con RF > 0 o error",
                              discrepancias_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Detalle",
                              "Detalle por árbol (original vs. injertado podado)",
                              detalle_df, anchos_col = "auto")
saveWorkbook(wb, ruta_xlsx, overwrite = TRUE)

cat("\nArchivos guardados:\n")
cat("  -", ruta_resumen_csv, "\n")
cat("  -", ruta_detalle_csv, "\n")
cat("  -", ruta_xlsx, "\n")
cat("=== E7 COMPLETADO ===\n")
