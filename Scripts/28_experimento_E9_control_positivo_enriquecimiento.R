# =============================================================================
# 28_experimento_E9_control_positivo_enriquecimiento.R
# EXPERIMENTO E9: Control positivo del análisis de enriquecimiento funcional
#
# PROPÓSITO:
#   Verificar que la función de enriquecimiento del pipeline (consultar_gost,
#   con exactamente los mismos parámetros PARAMS_ENRIQUECIMIENTO y el mismo
#   universo de fondo que 09_enriquecimiento.R y 12_validacion_nula_GO.R)
#   recupera los términos biológicos esperados al recibir una lista de genes
#   con función conocida: genes de proteínas ribosomales citoplasmáticas
#   (RPL/RPS) presentes en el corpus OrthoMaM.
#
#   Resultado esperado: enriquecimiento significativo en términos de traducción
#   (GO:BP, p. ej. "cytoplasmic translation" / "translation") y ribosoma
#   (GO:MF / GO:CC).
#
# SALIDAS (en Resultados/Evaluación/experimentos/):
#   - E9_control_positivo_resumen.csv
#   - E9_control_positivo_terminos.csv
#   - E9_control_positivo_enriquecimiento.xlsx
# =============================================================================

library(gprofiler2)
library(openxlsx)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

PARAMS  <- PARAMS_ENRIQUECIMIENTO
dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

t_inicio <- proc.time()

# =============================================================================
# 1. CARGAR UNIVERSO DE FONDO CANÓNICO (idéntico a 09 y 12)
# =============================================================================
cat("=== E9: CARGANDO UNIVERSO DE FONDO ===\n")

df_genes <- cargar_genes_clusters()
universo <- unique(na.omit(as.character(df_genes$HGNC_Symbol)))
universo <- universo[universo != ""]
cat(sprintf("Genes en el universo de fondo : %d\n", length(universo)))

VERSION_GPROFILER <- obtener_version_gprofiler(PARAMS$organismo)
cat(sprintf("Versión de g:Profiler         : %s\n", VERSION_GPROFILER))

# =============================================================================
# 2. CONSTRUIR LISTA DE CONTROL POSITIVO: PROTEÍNAS RIBOSOMALES (RPL / RPS)
#    Se seleccionan símbolos canónicos de proteínas ribosomales citoplasmáticas
#    presentes en el universo de estudio (excluyendo genes tipo RPL...L/P que
#    puedan no ser subunidades principales solo si fuera necesario; el patrón
#    ^RP[SL][0-9]+A?$ captura subunidades ribosomales canónicas).
# =============================================================================
cat("\n=== E9: LISTA DE CONTROL POSITIVO (PROTEÍNAS RIBOSOMALES) ===\n")

genes_ribosomales <- sort(grep("^RP[SL][0-9]+[A-Z]?$", universo, value = TRUE))
cat(sprintf("Genes ribosomales en el universo: %d\n", length(genes_ribosomales)))
cat("Muestra:", paste(head(genes_ribosomales, 15), collapse = ", "), "...\n")

if (length(genes_ribosomales) < PARAMS$min_genes_cluster) {
  stop(sprintf("La lista de control tiene solo %d genes (mínimo requerido: %d).",
               length(genes_ribosomales), PARAMS$min_genes_cluster))
}

# =============================================================================
# 3. EJECUTAR ENRIQUECIMIENTO CON LA FUNCIÓN DEL PIPELINE (consultar_gost)
# =============================================================================
cat("\n=== E9: CONSULTANDO g:Profiler (consultar_gost) ===\n")
cat(sprintf("Fuentes: %s | FDR < %.2f | intersección >= %d\n",
            paste(PARAMS$fuentes, collapse = ", "),
            PARAMS$umbral_fdr, PARAMS$min_interseccion))

res <- consultar_gost(
  query    = genes_ribosomales,
  universo = universo,
  params   = PARAMS,
  evcodes  = TRUE
)

validar_resultado_enriquecimiento(res, length(genes_ribosomales),
                                  etiqueta = "E9_control_positivo_ribosomales")

if (nrow(res) > 0) {
  res <- res[order(res$p_value), , drop = FALSE]
  rownames(res) <- NULL
}

# Formatear tabla de salida (mismo esquema que 09_enriquecimiento.R)
cols_exportar <- c("source", "term_id", "term_name", "p_value",
                   "intersection_size", "term_size", "query_size",
                   "effective_domain_size", "intersection")
cols_exportar <- cols_exportar[cols_exportar %in% colnames(res)]

terminos_df <- if (nrow(res) > 0) {
  df_out <- res[, cols_exportar, drop = FALSE]
  colnames(df_out)[colnames(df_out) == "source"]            <- "Fuente"
  colnames(df_out)[colnames(df_out) == "term_id"]           <- "Term_ID"
  colnames(df_out)[colnames(df_out) == "term_name"]         <- "Termino"
  colnames(df_out)[colnames(df_out) == "p_value"]           <- "FDR"
  colnames(df_out)[colnames(df_out) == "intersection_size"] <- "N_Genes_en_Termino"
  colnames(df_out)[colnames(df_out) == "term_size"]         <- "Tamano_Termino"
  colnames(df_out)[colnames(df_out) == "query_size"]        <- "Tamano_Query"
  colnames(df_out)[colnames(df_out) == "intersection"]      <- "Genes_en_Termino"
  df_out
} else {
  data.frame(
    Fuente = character(0), Term_ID = character(0), Termino = character(0),
    FDR = numeric(0), N_Genes_en_Termino = integer(0),
    Tamano_Termino = integer(0), Tamano_Query = integer(0),
    effective_domain_size = integer(0), Genes_en_Termino = character(0),
    stringsAsFactors = FALSE
  )
}

# =============================================================================
# 4. VERIFICACIÓN DE TÉRMINOS ESPERADOS
# =============================================================================
bp_df <- terminos_df[terminos_df$Fuente == "GO:BP", , drop = FALSE]
mf_df <- terminos_df[terminos_df$Fuente == "GO:MF", , drop = FALSE]
cc_df <- terminos_df[terminos_df$Fuente == "GO:CC", , drop = FALSE]

bp_traduccion <- bp_df[grepl("translation", bp_df$Termino, ignore.case = TRUE) |
                         bp_df$Term_ID %in% c("GO:0006412", "GO:0002181"), , drop = FALSE]
mf_ribosoma   <- mf_df[grepl("ribosom", mf_df$Termino, ignore.case = TRUE), , drop = FALSE]
cc_ribosoma   <- cc_df[grepl("ribosom", cc_df$Termino, ignore.case = TRUE), , drop = FALSE]

top_bp_term <- if (nrow(bp_df) > 0) paste0(bp_df$Term_ID[1], " — ", bp_df$Termino[1]) else "NINGUNO"
top_bp_fdr  <- if (nrow(bp_df) > 0) signif(bp_df$FDR[1], 4) else NA_real_
top_mf_term <- if (nrow(mf_df) > 0) paste0(mf_df$Term_ID[1], " — ", mf_df$Termino[1]) else "NINGUNO"
top_mf_fdr  <- if (nrow(mf_df) > 0) signif(mf_df$FDR[1], 4) else NA_real_
top_cc_term <- if (nrow(cc_df) > 0) paste0(cc_df$Term_ID[1], " — ", cc_df$Termino[1]) else "NINGUNO"
top_cc_fdr  <- if (nrow(cc_df) > 0) signif(cc_df$FDR[1], 4) else NA_real_

prueba_superada <- (nrow(bp_traduccion) > 0) && (nrow(mf_ribosoma) > 0) && (nrow(cc_ribosoma) > 0)
tiempo_s <- round(as.numeric((proc.time() - t_inicio)["elapsed"]), 1)

resumen_df <- data.frame(
  Metrica = c(
    "lista_prueba",
    "n_genes_prueba",
    "n_genes_universo",
    "version_gprofiler",
    "fuentes",
    "umbral_fdr",
    "min_interseccion",
    "terminos_totales_significativos",
    "terminos_GO_BP",
    "terminos_GO_MF",
    "terminos_GO_CC",
    "terminos_BP_traduccion",
    "terminos_MF_ribosoma",
    "terminos_CC_ribosoma",
    "top_1_GO_BP",
    "top_1_GO_BP_FDR",
    "top_1_GO_MF",
    "top_1_GO_MF_FDR",
    "top_1_GO_CC",
    "top_1_GO_CC_FDR",
    "prueba_superada",
    "tiempo_ejecucion_s"
  ),
  Valor = c(
    "Proteínas ribosomales citoplasmáticas (^RP[SL][0-9]+[A-Z]?$ en universo)",
    length(genes_ribosomales),
    length(universo),
    VERSION_GPROFILER,
    paste(PARAMS$fuentes, collapse = ", "),
    PARAMS$umbral_fdr,
    PARAMS$min_interseccion,
    nrow(terminos_df),
    nrow(bp_df),
    nrow(mf_df),
    nrow(cc_df),
    nrow(bp_traduccion),
    nrow(mf_ribosoma),
    nrow(cc_ribosoma),
    top_bp_term,
    as.character(top_bp_fdr),
    top_mf_term,
    as.character(top_mf_fdr),
    top_cc_term,
    as.character(top_cc_fdr),
    as.character(prueba_superada),
    tiempo_s
  ),
  stringsAsFactors = FALSE
)

cat("\n=== RESUMEN E9: CONTROL POSITIVO DE ENRIQUECIMIENTO ===\n")
print(resumen_df, row.names = FALSE)

if (nrow(bp_df) > 0) {
  cat("\nTop 5 términos GO:BP:\n")
  print(head(bp_df[, c("Term_ID", "Termino", "FDR", "N_Genes_en_Termino", "Tamano_Termino")], 5),
        row.names = FALSE)
}

if (prueba_superada) {
  cat("\n[OK] Prueba superada: la lista de proteínas ribosomales recupera términos de traducción (GO:BP) y ribosoma (GO:MF, GO:CC).\n")
} else {
  warning("Prueba NO superada: no se recuperaron todos los términos esperados.", immediate. = TRUE)
}

# =============================================================================
# 5. EXPORTAR RESULTADOS
# =============================================================================
ruta_resumen_csv  <- file.path(dir_exp, "E9_control_positivo_resumen.csv")
ruta_terminos_csv <- file.path(dir_exp, "E9_control_positivo_terminos.csv")
ruta_xlsx         <- file.path(dir_exp, "E9_control_positivo_enriquecimiento.xlsx")

write.csv(resumen_df, ruta_resumen_csv, row.names = FALSE)
write.csv(terminos_df, ruta_terminos_csv, row.names = FALSE)

top_df <- head(terminos_df, 20)
genes_df_out <- data.frame(HGNC_Symbol = genes_ribosomales, stringsAsFactors = FALSE)

wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen",
                              "E9 — Control positivo de enriquecimiento (proteínas ribosomales)",
                              resumen_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Top_20_Terminos",
                              "Top 20 términos GO más significativos",
                              top_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Todos_Terminos",
                              "Todos los términos GO significativos",
                              terminos_df, anchos_col = "auto")
wb <- agregar_hoja_formateada(wb, "Genes_Prueba",
                              sprintf("Lista de %d genes ribosomales evaluados", length(genes_ribosomales)),
                              genes_df_out, anchos_col = "auto")
saveWorkbook(wb, ruta_xlsx, overwrite = TRUE)

cat("\nArchivos guardados:\n")
cat("  -", ruta_resumen_csv, "\n")
cat("  -", ruta_terminos_csv, "\n")
cat("  -", ruta_xlsx, "\n")
cat("=== E9 COMPLETADO ===\n")
