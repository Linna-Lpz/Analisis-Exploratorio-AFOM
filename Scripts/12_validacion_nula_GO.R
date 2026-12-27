# =============================================================================
# VALIDACIÓN NULA DE ENRIQUECIMIENTO FUNCIONAL (GO) MEDIANTE PERMUTACIONES
# Genera agrupamientos aleatorios conservando el tamaño de los clústeres
#
# Cambios respecto de la versión anterior (hallazgos C2, C3, C4):
#   - Usa los MISMOS parámetros y la MISMA función de consulta que el script 09
#     (PARAMS_ENRIQUECIMIENTO, construir_listas_cluster, consultar_gost):
#     mismos clústeres (>= 15 genes), mismas fuentes (GO:BP, GO:MF, GO:CC),
#     mismo filtro de intersección (>= 3) y mismo universo de fondo.
#   - Un error de la API ya no cuenta como "0 términos": se reintenta y, si la
#     permutación sigue fallando, queda pendiente. El script no entrega un
#     valor p mientras falte alguna permutación.
#   - 1.000 permutaciones, p = (b + 1) / (N + 1).
#   - Guardado parcial por lotes: si la ejecución se corta, al volver a
#     ejecutar se reanuda desde la última permutación guardada.
# =============================================================================

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

library(openxlsx)

suppressPackageStartupMessages({
  library(gprofiler2)
  library(parallel)
  library(ggplot2)
})

# =============================================================================
# PARÁMETROS
# =============================================================================
N_PERMUTACIONES <- 1000
SEMILLA         <- 42
N_NUCLEOS       <- 2     # consultas simultáneas a g:Profiler (mantener bajo)
TAMANO_LOTE     <- 20    # permutaciones entre cada guardado parcial
MAX_RONDAS      <- 3     # rondas de reintento sobre las permutaciones fallidas
PARAMS          <- PARAMS_ENRIQUECIMIENTO

cat("=== INICIANDO VALIDACIÓN NULA DE ENRIQUECIMIENTO GO ===\n")
cat(sprintf("Permutaciones: %d | Semilla: %d | Núcleos: %d\n",
            N_PERMUTACIONES, SEMILLA, N_NUCLEOS))
cat(sprintf("Fuentes: %s | FDR < %.2f | intersección >= %d | clúster >= %d genes\n",
            paste(PARAMS$fuentes, collapse = ", "), PARAMS$umbral_fdr,
            PARAMS$min_interseccion, PARAMS$min_genes_cluster))

# =============================================================================
# 1. CARGAR DATOS REALES
# =============================================================================
# Tabla canónica gen -> símbolo -> clúster generada por 08_etiquetas.R
df_genes <- cargar_genes_clusters()
df_genes$HGNC_Symbol <- as.character(df_genes$HGNC_Symbol)

algoritmo   <- resolver_algoritmo()
COL_CLUSTER <- resolver_columna_cluster(colnames(df_genes), algoritmo)

# Universo de fondo: idéntico al del script 09 (todos los genes con símbolo)
universo <- unique(na.omit(df_genes$HGNC_Symbol))
universo <- universo[universo != ""]

# Genes que participan en la permutación: con símbolo y con clúster asignado
validos    <- !is.na(df_genes$HGNC_Symbol) & df_genes$HGNC_Symbol != "" &
  !is.na(df_genes[[COL_CLUSTER]])
simbolos_v <- df_genes$HGNC_Symbol[validos]
clusters_v <- df_genes[[COL_CLUSTER]][validos]

cat(sprintf("Genes en el universo de fondo : %d\n", length(universo)))
cat(sprintf("Genes con clúster (permutados): %d\n", length(simbolos_v)))
cat(sprintf("Clústeres analizados (>= %d)  : %d\n", PARAMS$min_genes_cluster,
            length(construir_listas_cluster(simbolos_v, clusters_v,
                                            PARAMS$min_genes_cluster))))

VERSION_GPROFILER <- obtener_version_gprofiler(PARAMS$organismo)
cat(sprintf("Versión de g:Profiler         : %s\n", VERSION_GPROFILER))

# =============================================================================
# 2. ESTADÍSTICO: número de términos significativos de una partición
#    Devuelve una fila con el total (todas las fuentes) y solo GO:BP.
#    Si la consulta falla tras los reintentos, total = NA (nunca 0).
# =============================================================================
contar_terminos <- function(i, simbolos, clusters, universo, params, semilla) {

  # i = 0 -> partición real; i >= 1 -> permutación i (misma semilla que antes)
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
    data.frame(
      perm  = i,
      total = nrow(res),
      bp    = if (nrow(res) > 0) sum(res$source == "GO:BP") else 0L,
      error = NA_character_,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(perm = i, total = NA_integer_, bp = NA_integer_,
               error = conditionMessage(e), stringsAsFactors = FALSE)
  })
}
# La función se envía a los procesos de trabajo: se le asigna el entorno global
# para que no arrastre los objetos de este script y para que encuentre allí
# las funciones comunes exportadas más abajo.
environment(contar_terminos) <- globalenv()

# =============================================================================
# 3. VALOR REAL
# =============================================================================
cat("\nCalculando enriquecimiento para los clústeres reales...\n")
real <- contar_terminos(0, simbolos_v, clusters_v, universo, PARAMS, SEMILLA)
if (is.na(real$total)) {
  stop("No se pudo calcular el enriquecimiento real: ", real$error)
}
cat(sprintf("Términos significativos reales: %d en total | %d GO:BP\n",
            real$total, real$bp))

# Verificación cruzada con el script 09 (criterio de aceptación de C2)
ruta_resumen_09 <- file.path(DIR_CACHE, "enriquecimiento_resumen_real.rds")
coincide_con_09 <- NA
if (file.exists(ruta_resumen_09)) {
  ref <- readRDS(ruta_resumen_09)
  if (identical(ref$col_cluster, COL_CLUSTER)) {
    coincide_con_09 <- identical(as.integer(ref$n_terminos_total), as.integer(real$total)) &&
      identical(as.integer(ref$n_terminos_bp), as.integer(real$bp))
    if (isTRUE(coincide_con_09)) {
      cat("  [OK] El valor real coincide con el script 09.\n")
    } else {
      warning(sprintf(paste0(
        "El valor real del modelo nulo (%d total, %d GO:BP) NO coincide con el del ",
        "script 09 (%d total, %d GO:BP; g:Profiler %s, %s). Revisa si cambió la ",
        "versión de g:Profiler o la partición entre ambas ejecuciones."),
        real$total, real$bp, ref$n_terminos_total, ref$n_terminos_bp,
        ref$version_gprofiler, ref$fecha), immediate. = TRUE)
    }
  } else {
    cat("  [aviso] El resumen del script 09 corresponde a otra columna de clúster; no se compara.\n")
  }
} else {
  cat("  [aviso] No existe el resumen del script 09; no se pudo verificar la coincidencia.\n")
}

# =============================================================================
# 4. PERMUTACIONES — por lotes, con guardado parcial y reanudación
# =============================================================================
# La clave identifica esta configuración exacta: si cambia la partición, el
# universo, los parámetros, la semilla o la versión de g:Profiler, se empieza
# un archivo parcial nuevo y no se mezclan permutaciones de corridas distintas.
clave_corrida <- digest::digest(list(
  simbolos = simbolos_v,
  clusters = as.character(clusters_v),
  universo = sort(universo),
  params   = PARAMS,
  semilla  = SEMILLA,
  version  = VERSION_GPROFILER
))
ruta_parcial <- file.path(DIR_CACHE, paste0("nulo_GO_parcial_", clave_corrida, ".rds"))

if (file.exists(ruta_parcial)) {
  nulos <- readRDS(ruta_parcial)
  cat(sprintf("\nReanudando: %d permutaciones ya guardadas en %s\n",
              nrow(nulos), basename(ruta_parcial)))
} else {
  nulos <- data.frame(perm = integer(0), total = integer(0), bp = integer(0))
}

n_fallos_total <- 0L
t_inicio       <- proc.time()

cl <- makeCluster(max(1, min(N_NUCLEOS, parallel::detectCores() - 1)))

tryCatch({
  clusterEvalQ(cl, suppressPackageStartupMessages(library(gprofiler2)))
  clusterExport(cl, c("construir_listas_cluster", "consultar_gost"),
                envir = globalenv())

  for (ronda in seq_len(MAX_RONDAS)) {

    pendientes <- setdiff(seq_len(N_PERMUTACIONES), nulos$perm)
    if (length(pendientes) == 0) break

    cat(sprintf("\n--- Ronda %d: %d permutaciones pendientes ---\n",
                ronda, length(pendientes)))
    lotes <- split(pendientes, ceiling(seq_along(pendientes) / TAMANO_LOTE))

    for (lote in lotes) {
      res_lote <- do.call(rbind, parLapply(
        cl, lote, contar_terminos,
        simbolos = simbolos_v, clusters = clusters_v, universo = universo,
        params = PARAMS, semilla = SEMILLA
      ))

      fallidas <- res_lote[is.na(res_lote$total), , drop = FALSE]
      exitosas <- res_lote[!is.na(res_lote$total), c("perm", "total", "bp"), drop = FALSE]

      nulos <- rbind(nulos, exitosas)
      saveRDS(nulos, ruta_parcial)

      n_fallos_total <- n_fallos_total + nrow(fallidas)
      if (nrow(fallidas) > 0) {
        cat(sprintf("  [!] %d permutaciones fallaron en este lote (quedan pendientes). Ejemplo: %s\n",
                    nrow(fallidas), fallidas$error[1]))
      }

      transcurrido <- as.numeric(proc.time() - t_inicio)[3]
      cat(sprintf("  %4d / %d completadas | %.0f min transcurridos\n",
                  nrow(nulos), N_PERMUTACIONES, transcurrido / 60))

      # Si falla un lote completo, la API no está respondiendo: se detiene aquí
      # y el avance queda guardado para reanudar más tarde.
      if (nrow(exitosas) == 0) {
        stop("Falló un lote completo de permutaciones: g:Profiler no responde. ",
             "El avance quedó guardado; vuelve a ejecutar el script para reanudar.")
      }
    }
  }
}, finally = {
  stopCluster(cl)
})

pendientes <- setdiff(seq_len(N_PERMUTACIONES), nulos$perm)
if (length(pendientes) > 0) {
  stop(sprintf(paste0("Quedaron %d permutaciones sin completar tras %d rondas. ",
                      "No se calcula el valor p con un nulo incompleto. ",
                      "Vuelve a ejecutar el script: se reanuda desde el avance guardado."),
               length(pendientes), MAX_RONDAS))
}

nulos <- nulos[nulos$perm <= N_PERMUTACIONES, ]
nulos <- nulos[order(nulos$perm), ]
cat("\nPermutaciones finalizadas.\n")

# =============================================================================
# 5. VALOR P EMPÍRICO — p = (b + 1) / (N + 1)
#    b = permutaciones con un estadístico mayor o igual al real.
#    El +1 cuenta la partición real como una configuración posible más y evita
#    reportar p = 0 (Phipson y Smyth, 2010).
# =============================================================================
N <- nrow(nulos)

p_total <- (sum(nulos$total >= real$total) + 1) / (N + 1)
p_bp    <- (sum(nulos$bp    >= real$bp)    + 1) / (N + 1)

cat("\n=== RESULTADOS FINALES ===\n")
cat(sprintf("PRINCIPAL  GO:BP         : %d | nulo: media %.2f, DE %.2f | p = %.4f\n",
            real$bp, mean(nulos$bp), sd(nulos$bp), p_bp))
cat(sprintf("Complement. BP + MF + CC : %d | nulo: media %.2f, DE %.2f | p = %.4f\n",
            real$total, mean(nulos$total), sd(nulos$total), p_total))
cat(sprintf("Permutaciones completadas : %d | reintentos por fallo de API: %d\n",
            N, n_fallos_total))

# Detalle por permutación
resultados_df <- data.frame(
  Modelo         = c("Real", paste0("Nulo_", nulos$perm)),
  Terminos_Total = c(real$total, nulos$total),
  Terminos_GO_BP = c(real$bp, nulos$bp)
)
ruta_salida <- file.path(DIR_EVALUACION, "validacion_nula_GO.csv")
write.csv(resultados_df, ruta_salida, row.names = FALSE)
cat(sprintf("\nResultados guardados en: %s\n", ruta_salida))

# Resumen con todo lo necesario para reportar y reproducir la cifra
resumen_df <- data.frame(
  Metrica = c("n_permutaciones", "semilla", "col_cluster", "estadistico_principal",
              "real_total", "nulo_media_total", "nulo_de_total", "p_total",
              "real_go_bp", "nulo_media_go_bp", "nulo_de_go_bp", "p_go_bp",
              "reintentos_por_fallo_api", "coincide_con_script_09",
              "version_gprofiler", "fuentes", "umbral_fdr",
              "min_interseccion", "min_genes_cluster"),
  Valor   = c(N, SEMILLA, COL_CLUSTER, "GO:BP",
              real$total, round(mean(nulos$total), 4), round(sd(nulos$total), 4), signif(p_total, 4),
              real$bp, round(mean(nulos$bp), 4), round(sd(nulos$bp), 4), signif(p_bp, 4),
              n_fallos_total, as.character(coincide_con_09),
              VERSION_GPROFILER, paste(PARAMS$fuentes, collapse = ", "), PARAMS$umbral_fdr,
              PARAMS$min_interseccion, PARAMS$min_genes_cluster),
  stringsAsFactors = FALSE
)
ruta_resumen <- file.path(DIR_EVALUACION, "validacion_nula_GO_resumen.csv")
write.csv(resumen_df, ruta_resumen, row.names = FALSE)
cat(sprintf("Resumen guardado en: %s\n", ruta_resumen))

# =============================================================================
# 5b. TABLAS DE FRECUENCIA DEL MODELO NULO
#     Frecuencia por valor exacto (lo que el histograma agrupa en bins); deja
#     leer los conteos finos (p. ej. cuántas permutaciones dieron 11 términos).
# =============================================================================
tabla_frecuencias <- function(valores) {
  rango <- 0:max(valores)
  fr    <- as.integer(table(factor(valores, levels = rango)))
  data.frame(N_terminos = rango, Frecuencia = fr,
             Porcentaje     = round(fr / length(valores) * 100, 1),
             Frec_acumulada = cumsum(fr),
             Pct_acumulado  = round(cumsum(fr) / length(valores) * 100, 1))
}
write.csv(tabla_frecuencias(nulos$bp),
          file.path(DIR_EVALUACION, "tabla_frecuencias_nulo_GO.csv"), row.names = FALSE)
write.csv(tabla_frecuencias(nulos$total),
          file.path(DIR_EVALUACION, "tabla_frecuencias_nulo_GO_total.csv"), row.names = FALSE)
cat("Tablas de frecuencia (GO:BP y total) guardadas en Resultados/Evaluación.\n")

# =============================================================================
# 6. HISTOGRAMAS
#    Estadístico PRINCIPAL (decidido con el profesor guía): términos GO:BP,
#    porque la hipótesis se refiere a genes que participan en los mismos
#    procesos biológicos. El total (BP + MF + CC) se reporta como complementario.
# =============================================================================
graficar_nulo <- function(valores, valor_real, p, titulo, eje_x) {
  ggplot(data.frame(v = valores), aes(x = v)) +
    geom_histogram(binwidth = max(1, round(max(valores) / 30)),
                   fill = "steelblue", color = "black", alpha = 0.7) +
    geom_vline(xintercept = valor_real, color = "red", linetype = "dashed", linewidth = 1) +
    annotate("text", x = valor_real, y = Inf, label = paste("Valor real:", valor_real),
             vjust = 2, hjust = -0.1, color = "red", fontface = "bold") +
    labs(title = titulo,
         subtitle = sprintf("N = %d permutaciones | p empírico = %.4f", N, p),
         x = eje_x, y = "Frecuencia") +
    theme_minimal(base_size = 14)
}

p_hist_bp <- graficar_nulo(nulos$bp, real$bp, p_bp,
                           "Modelo nulo — estadístico principal: términos GO:BP",
                           "Términos GO:BP significativos (FDR intra-clúster)")
ruta_plot <- file.path(DIR_EVALUACION, "histograma_modelo_nulo_GO.png")
ggsave(ruta_plot, plot = p_hist_bp, width = 8, height = 6, dpi = 300, bg = "white")
cat(sprintf("Histograma (principal, GO:BP) guardado en: %s\n", ruta_plot))

p_hist_total <- graficar_nulo(nulos$total, real$total, p_total,
                              "Modelo nulo — complementario: GO:BP + GO:MF + GO:CC",
                              "Términos GO significativos (FDR intra-clúster)")
ruta_plot_total <- file.path(DIR_EVALUACION, "histograma_modelo_nulo_GO_total.png")
ggsave(ruta_plot_total, plot = p_hist_total, width = 8, height = 6, dpi = 300, bg = "white")
cat(sprintf("Histograma (complementario, total) guardado en: %s\n", ruta_plot_total))
