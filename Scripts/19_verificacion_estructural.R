# =============================================================================
# 19_verificacion_estructural.R
# PROPÓSITO: Verificar sobre la copia local del corpus los supuestos heredados
#            de OrthoMaM v12a (Allio et al., 2024) que se citan en el informe:
#   1. Binariedad de los árboles (antes y después del injerto)
#   2. Ramas de longitud nula o casi nula (nodos no resueltos)
#   3. Presencia y distribución de soporte UFBoot en node.label
#   4. Consistencia de etiquetas de especies
#   5. Pares de árboles topológicamente idénticos (RF = 0)
#   6. Unicidad de los Gene IDs NCBI y de los símbolos HGNC
# SALIDAS (en Resultados/Evaluación/verificacion_estructural/):
#   - verificacion_estructural_OrthoMaM.xlsx   (resumen + detalle por árbol)
#   - tabla_verificacion_estructural.tex      (tabla lista para el informe)
#   - histograma_soporte_ufboot_OrthoMaM.png
#   - histograma_ramas_cortas_OrthoMaM.png
# =============================================================================

library(ape)
library(openxlsx)
library(ggplot2)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

UMBRAL_RAMA_NULA  <- 1e-6   # IQ-TREE asigna ~1e-6 a ramas no resueltas
UMBRAL_UFBOOT     <- 95     # umbral recomendado para UFBoot (Hoang et al., 2018)
UMBRAL_UFBOOT_BAJO <- 70

dir_salida <- file.path(DIR_EVALUACION, "verificacion_estructural")
if (!dir.exists(dir_salida)) dir.create(dir_salida, recursive = TRUE)

# =============================================================================
# 1. LECTURA DE BOSQUES
# =============================================================================
cat("\n=== LECTURA DEL BOSQUE ORIGINAL ===\n")
bosque_original <- leer_bosque_zip(
  directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
  ext_interna = EXTENSION_ARBOLES,
  dir_cache   = DIR_CACHE
)

dir_injertados <- file.path(DIR_PROCESSED, "arboles_injertados")
bosque_injertado <- NULL
if (dir.exists(dir_injertados)) {
  cat("\n=== LECTURA DEL BOSQUE INJERTADO ===\n")
  bosque_injertado <- leer_bosque_zip(
    directorio  = dir_injertados,
    ext_interna = EXTENSION_ARBOLES,
    dir_cache   = DIR_CACHE
  )
} else {
  warning("No se encontró ", dir_injertados, ": se omite la verificación post-injerto.")
}

# =============================================================================
# 2. DIAGNÓSTICO POR ÁRBOL
# =============================================================================
diagnosticar_arbol <- function(arbol) {
  n_hojas   <- Ntip(arbol)
  arbol_nr  <- unroot(arbol)
  # Un árbol sin raíz binario con n hojas tiene n - 3 ramas internas
  internas_esperadas <- max(n_hojas - 3, 0)
  internas_obs       <- max(arbol_nr$Nnode - 1, 0)

  # --- Longitudes de rama ---
  el <- arbol$edge.length
  es_interna <- arbol$edge[, 2] > n_hojas
  if (is.null(el)) {
    n_na <- NA; n_neg <- NA; n_cortas <- NA; n_cortas_int <- NA
  } else {
    n_na         <- sum(is.na(el))
    n_neg        <- sum(el < 0, na.rm = TRUE)
    n_cortas     <- sum(el < UMBRAL_RAMA_NULA, na.rm = TRUE)
    n_cortas_int <- sum(el[es_interna] < UMBRAL_RAMA_NULA, na.rm = TRUE)
  }

  # --- Soporte en node.label ---
  soporte <- suppressWarnings(as.numeric(arbol$node.label))
  soporte <- soporte[!is.na(soporte)]
  if (length(soporte) > 0 && max(soporte) <= 1) soporte <- soporte * 100  # escala 0-1

  # --- Etiquetas ---
  tips <- arbol$tip.label

  data.frame(
    N_hojas               = n_hojas,
    Binario_enraizado     = is.binary(arbol),
    Binario_sin_raiz      = is.binary(arbol_nr),
    Ramas_internas_obs    = internas_obs,
    Ramas_internas_esp    = internas_esperadas,
    Ramas_faltantes       = internas_esperadas - internas_obs,
    Ramas_NA              = n_na,
    Ramas_negativas       = n_neg,
    Ramas_cortas          = n_cortas,
    Ramas_internas_cortas = n_cortas_int,
    N_soportes            = length(soporte),
    Soporte_mediana       = if (length(soporte)) median(soporte) else NA,
    Soporte_bajo_95       = if (length(soporte)) sum(soporte < UMBRAL_UFBOOT) else NA,
    Soporte_bajo_70       = if (length(soporte)) sum(soporte < UMBRAL_UFBOOT_BAJO) else NA,
    Tips_duplicados       = sum(duplicated(tips)),
    stringsAsFactors      = FALSE
  )
}

diagnosticar_bosque <- function(bosque, etiqueta) {
  cat(sprintf("Diagnosticando %d árboles (%s)...\n", length(bosque), etiqueta))
  filas <- lapply(bosque, diagnosticar_arbol)
  df <- do.call(rbind, filas)
  df <- cbind(Arbol = names(bosque), df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df
}

diag_orig <- diagnosticar_bosque(bosque_original, "original")
diag_inj  <- if (!is.null(bosque_injertado)) diagnosticar_bosque(bosque_injertado, "injertado") else NULL

# Soportes individuales (para el histograma)
soportes_todos <- unlist(lapply(bosque_original, function(a) {
  s <- suppressWarnings(as.numeric(a$node.label))
  s <- s[!is.na(s)]
  if (length(s) && max(s) <= 1) s <- s * 100
  s
}))

# =============================================================================
# 3. CONSISTENCIA DE ETIQUETAS DE ESPECIES
# =============================================================================
cat("\n=== ETIQUETAS DE ESPECIES ===\n")
todas_etiquetas <- unique(unlist(lapply(bosque_original, `[[`, "tip.label")))
n_especies <- length(todas_etiquetas)

# Caracteres inusuales (cualquier cosa fuera de letras, dígitos, "_", "-", ".")
etiquetas_raras <- todas_etiquetas[grepl("[^A-Za-z0-9_.-]", todas_etiquetas)]

# Colisiones al ignorar mayúsculas
colision_mayus <- todas_etiquetas[duplicated(tolower(todas_etiquetas)) |
                                    duplicated(tolower(todas_etiquetas), fromLast = TRUE)]

# Posibles errores tipográficos: pares a distancia de edición <= 2
d_edicion <- adist(todas_etiquetas)
d_edicion[upper.tri(d_edicion, diag = TRUE)] <- NA
idx_cercanos <- which(d_edicion <= 2, arr.ind = TRUE)
pares_cercanos <- if (nrow(idx_cercanos)) data.frame(
  Etiqueta_1 = todas_etiquetas[idx_cercanos[, 1]],
  Etiqueta_2 = todas_etiquetas[idx_cercanos[, 2]],
  Distancia  = d_edicion[idx_cercanos],
  stringsAsFactors = FALSE
) else data.frame(Etiqueta_1 = "NINGUNO", Etiqueta_2 = NA, Distancia = NA)

# Etiquetas del bosque injertado que no existen en el original
etiquetas_nuevas_inj <- if (!is.null(bosque_injertado)) {
  setdiff(unique(unlist(lapply(bosque_injertado, `[[`, "tip.label"))), todas_etiquetas)
} else character(0)

rm(d_edicion); invisible(gc(verbose = FALSE))

# =============================================================================
# 4. PARES TOPOLÓGICAMENTE IDÉNTICOS (RF = 0) — desde la caché de la matriz
# =============================================================================
cat("\n=== PARES CON RF = 0 ===\n")
ruta_cache_matriz <- file.path(DIR_CACHE, "matriz_rf.rds")
pares_rf0 <- data.frame(Arbol_1 = character(0), Arbol_2 = character(0))
n_pares_rf0 <- NA
if (file.exists(ruta_cache_matriz)) {
  m <- readRDS(ruta_cache_matriz)
  nombres_m <- rownames(m)
  lista_pares <- vector("list", ncol(m))
  for (j in 2:ncol(m)) {          # recorrido por columnas: evita duplicar la matriz
    i <- which(m[1:(j - 1), j] == 0)
    if (length(i)) lista_pares[[j]] <- data.frame(Arbol_1 = nombres_m[i],
                                                  Arbol_2 = nombres_m[j],
                                                  stringsAsFactors = FALSE)
  }
  pares_rf0 <- do.call(rbind, lista_pares)
  if (is.null(pares_rf0)) pares_rf0 <- data.frame(Arbol_1 = character(0), Arbol_2 = character(0))
  n_pares_rf0 <- nrow(pares_rf0)
  arboles_en_pares <- length(unique(c(pares_rf0$Arbol_1, pares_rf0$Arbol_2)))
  # ¿Cuántos pares idénticos involucran al medoide (efecto del injerto)?
  medoide <- grep("^89845", nombres_m, value = TRUE)
  n_rf0_medoide <- sum(pares_rf0$Arbol_1 %in% medoide | pares_rf0$Arbol_2 %in% medoide)
  rm(m); invisible(gc(verbose = FALSE))
} else {
  warning("No existe ", ruta_cache_matriz, ": ejecute 04_calcular_matriz_rf.R primero.")
  arboles_en_pares <- NA; n_rf0_medoide <- NA
}

# =============================================================================
# 5. UNICIDAD DE GENE IDs Y SÍMBOLOS HGNC
# =============================================================================
cat("\n=== IDENTIFICADORES ===\n")
gene_ids <- sub("^(\\d+)_.*$", "\\1", names(bosque_original))
n_ids_invalidos  <- sum(!grepl("^\\d+$", gene_ids))
n_ids_repetidos  <- sum(duplicated(gene_ids))

ruta_cache_hgnc <- file.path(DIR_CACHE, "hgnc_conversion.rds")
hgnc_resumen <- list(n_simbolos = NA, n_na = NA, n_unicos = NA,
                     n_repetidos = NA, n_loc = NA, n_no_humano = NA)
hgnc_repetidos <- data.frame(HGNC_Symbol = "SIN CACHÉ", Gene_IDs = NA, N = NA)
if (file.exists(ruta_cache_hgnc)) {
  hgnc_df <- readRDS(ruta_cache_hgnc)
  hgnc_df <- hgnc_df[hgnc_df$Gene_ID %in% gene_ids, ]
  sim <- hgnc_df$HGNC_Symbol
  sim_ok <- sim[!is.na(sim)]
  tabla_sim <- table(sim_ok)
  rep_sim <- names(tabla_sim)[tabla_sim > 1]
  hgnc_resumen <- list(
    n_simbolos  = length(sim_ok),
    n_na        = sum(is.na(sim)),
    n_unicos    = length(unique(sim_ok)),
    n_repetidos = length(rep_sim),
    # Símbolos provisionales: LOC..., C1orf..., FLJ..., KIAA...
    n_loc       = sum(grepl("^LOC\\d+$|^C\\d+orf\\d+$|^FLJ\\d+$|^KIAA\\d+$", sim_ok)),
    n_no_humano = sum(!is.na(hgnc_df$Tax_ID) & hgnc_df$Tax_ID != as.character(TAXON_ID))
  )
  if (length(rep_sim)) {
    hgnc_repetidos <- do.call(rbind, lapply(rep_sim, function(s) data.frame(
      HGNC_Symbol = s,
      Gene_IDs    = paste(hgnc_df$Gene_ID[hgnc_df$HGNC_Symbol %in% s], collapse = ", "),
      N           = sum(hgnc_df$HGNC_Symbol %in% s, na.rm = TRUE),
      stringsAsFactors = FALSE)))
  } else {
    hgnc_repetidos <- data.frame(HGNC_Symbol = "NINGUNO", Gene_IDs = NA, N = NA)
  }
} else {
  warning("No existe ", ruta_cache_hgnc, ": ejecute 08_etiquetas.R primero.")
}

# =============================================================================
# 6. TABLA RESUMEN
# =============================================================================
pct <- function(x, n) sprintf("%d (%.2f%%)", x, 100 * x / n)
resumir <- function(d) {
  n <- nrow(d)
  tiene_soporte <- sum(d$N_soportes > 0)
  c(
    "Árboles analizados"                         = as.character(n),
    "Árboles binarios (sin raíz)"                = pct(sum(d$Binario_sin_raiz), n),
    "Árboles con politomías"                     = pct(sum(!d$Binario_sin_raiz), n),
    "Ramas internas faltantes (total)"           = as.character(sum(d$Ramas_faltantes)),
    "Árboles con ramas NA o negativas"           = pct(sum((d$Ramas_NA + d$Ramas_negativas) > 0, na.rm = TRUE), n),
    "Árboles con ≥1 rama interna < 1e-6"         = pct(sum(d$Ramas_internas_cortas > 0, na.rm = TRUE), n),
    "Ramas internas < 1e-6 (total)"              = as.character(sum(d$Ramas_internas_cortas, na.rm = TRUE)),
    "Ramas internas < 1e-6 / ramas esperadas"    = sprintf("%.2f%%", 100 * sum(d$Ramas_internas_cortas, na.rm = TRUE) / sum(d$Ramas_internas_esp)),
    "Árboles con soporte en node.label"          = pct(tiene_soporte, n),
    "Nodos con UFBoot < 95 / nodos con soporte"  = if (tiene_soporte) sprintf("%.2f%%", 100 * sum(d$Soporte_bajo_95, na.rm = TRUE) / sum(d$N_soportes)) else "—",
    "Nodos con UFBoot < 70 / nodos con soporte"  = if (tiene_soporte) sprintf("%.2f%%", 100 * sum(d$Soporte_bajo_70, na.rm = TRUE) / sum(d$N_soportes)) else "—",
    "Árboles con especies repetidas"             = pct(sum(d$Tips_duplicados > 0), n)
  )
}

res_orig <- resumir(diag_orig)
res_inj  <- if (!is.null(diag_inj)) resumir(diag_inj) else setNames(rep("—", length(res_orig)), names(res_orig))

resumen_arboles <- data.frame(
  Verificacion = names(res_orig),
  Original     = unname(res_orig),
  Injertado    = unname(res_inj),
  stringsAsFactors = FALSE
)

resumen_global <- data.frame(
  Verificacion = c(
    "Especies distintas en el corpus",
    "Etiquetas con caracteres inusuales",
    "Etiquetas que colisionan sin distinguir mayúsculas",
    "Pares de etiquetas a distancia de edición ≤ 2",
    "Etiquetas nuevas introducidas por el injerto",
    "Pares de árboles con RF = 0 (post-injerto)",
    "Árboles involucrados en pares RF = 0",
    "Pares RF = 0 que involucran al medoide",
    "Gene IDs NCBI no numéricos",
    "Gene IDs NCBI repetidos",
    "Símbolos HGNC recuperados",
    "Símbolos HGNC únicos",
    "Símbolos HGNC asignados a >1 gen",
    "Símbolos provisionales (LOC/orf/FLJ/KIAA)",
    "Registros con taxón distinto de 9606"
  ),
  Valor = as.character(c(
    n_especies, length(etiquetas_raras), length(colision_mayus),
    if (pares_cercanos$Etiqueta_1[1] == "NINGUNO") 0 else nrow(pares_cercanos),
    length(etiquetas_nuevas_inj), n_pares_rf0, arboles_en_pares, n_rf0_medoide,
    n_ids_invalidos, n_ids_repetidos,
    hgnc_resumen$n_simbolos, hgnc_resumen$n_unicos, hgnc_resumen$n_repetidos,
    hgnc_resumen$n_loc, hgnc_resumen$n_no_humano
  )),
  stringsAsFactors = FALSE
)

cat("\n--- RESUMEN POR ÁRBOL ---\n"); print(resumen_arboles, right = FALSE)
cat("\n--- RESUMEN GLOBAL ---\n");    print(resumen_global, right = FALSE)

# =============================================================================
# 7. FIGURAS
# =============================================================================
if (length(soportes_todos)) {
  g1 <- ggplot(data.frame(s = soportes_todos), aes(s)) +
    geom_histogram(binwidth = 2, boundary = 0, fill = "grey40", colour = "white") +
    geom_vline(xintercept = UMBRAL_UFBOOT, linetype = "dashed", colour = "firebrick") +
    labs(x = "Soporte UFBoot (%)", y = "Número de nodos internos",
         title = "Distribución del soporte de ramas en los árboles originales",
         subtitle = sprintf("%s nodos; línea: umbral %d", format(length(soportes_todos), big.mark = "."), UMBRAL_UFBOOT)) +
    theme_minimal(base_size = 12)
  ggsave(file.path(dir_salida, paste0("histograma_soporte_ufboot_", NOMBRE_BDD, ".png")),
         g1, width = 8, height = 5, dpi = 300)
}

g2 <- ggplot(diag_orig, aes(Ramas_internas_cortas)) +
  geom_histogram(binwidth = 1, fill = "grey40", colour = "white") +
  labs(x = sprintf("Ramas internas con longitud < %g por árbol", UMBRAL_RAMA_NULA),
       y = "Número de árboles",
       title = "Nodos no resueltos (ramas casi nulas) en los árboles originales") +
  theme_minimal(base_size = 12)
ggsave(file.path(dir_salida, paste0("histograma_ramas_cortas_", NOMBRE_BDD, ".png")),
       g2, width = 8, height = 5, dpi = 300)

# =============================================================================
# 8. EXPORTAR EXCEL
# =============================================================================
wb <- createWorkbook()
agregar_hoja_formateada(wb, "Resumen_Arboles", "VERIFICACIÓN POR ÁRBOL (RESUMEN)", resumen_arboles)
agregar_hoja_formateada(wb, "Resumen_Global", "VERIFICACIÓN GLOBAL", resumen_global)
agregar_hoja_formateada(wb, "Detalle_Original", "DETALLE POR ÁRBOL — ORIGINAL", diag_orig)
if (!is.null(diag_inj))
  agregar_hoja_formateada(wb, "Detalle_Injertado", "DETALLE POR ÁRBOL — INJERTADO", diag_inj)
agregar_hoja_formateada(wb, "Etiquetas_Cercanas", "ETIQUETAS A DISTANCIA DE EDICIÓN ≤ 2", pares_cercanos)
agregar_hoja_formateada(wb, "Pares_RF0", "PARES DE ÁRBOLES CON RF = 0",
                        if (nrow(pares_rf0)) pares_rf0 else data.frame(Arbol_1 = "NINGUNO", Arbol_2 = NA))
agregar_hoja_formateada(wb, "HGNC_Repetidos", "SÍMBOLOS HGNC ASIGNADOS A MÁS DE UN GEN", hgnc_repetidos)
ruta_xlsx <- file.path(dir_salida, paste0("verificacion_estructural_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb, ruta_xlsx, overwrite = TRUE)

# =============================================================================
# 9. TABLA LaTeX PARA EL INFORME
# =============================================================================
esc <- function(x) {
  x <- gsub("%", "\\\\%", x)
  x <- gsub("≥", "$\\\\geq$", x)
  x <- gsub("≤", "$\\\\leq$", x)
  x <- gsub("1e-6", "$10^{-6}$", x, fixed = TRUE)
  x <- gsub("(\\d)\\.(\\d)", "\\1,\\2", x)    # coma decimal
  x
}
lineas <- c(
  "\\begin{table}[H]",
  "  \\centering",
  "  \\caption{Verificación sobre la copia local del corpus de los supuestos estructurales heredados de OrthoMaM v12a.}",
  "  \\label{tab:verificacion_estructural}",
  "  \\small",
  "  \\resizebox{\\textwidth}{!}{",
  "  \\begin{tabular}{lrr}",
  "    \\toprule",
  "    \\textbf{Verificación} & \\textbf{Original} & \\textbf{Post-injerto} \\\\",
  "    \\midrule",
  paste0("    ", esc(resumen_arboles$Verificacion), " & ", esc(resumen_arboles$Original),
         " & ", esc(resumen_arboles$Injertado), " \\\\"),
  "    \\midrule",
  "    \\multicolumn{3}{l}{\\textit{Verificaciones globales}} \\\\",
  paste0("    ", esc(resumen_global$Verificacion), " & \\multicolumn{2}{r}{", esc(resumen_global$Valor), "} \\\\"),
  "    \\bottomrule",
  "  \\end{tabular}",
  "  }",
  "\\end{table}"
)
ruta_tex <- file.path(dir_salida, "tabla_verificacion_estructural.tex")
writeLines(lineas, ruta_tex, useBytes = FALSE)

cat("\nArchivos generados en:", dir_salida, "\n")
cat("=== COMPLETADO ===\n")
