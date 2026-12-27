# =============================================================================
# 18_CALCULAR_BHI.R
# Índice de Homogeneidad Biológica (BHI) con línea base por permutación
#
# BHI (Datta y Datta, 2006): para cada clúster, proporción de pares de genes
# anotados que comparten al menos un término GO; el índice es el promedio de
# esa proporción entre clústeres.
#
# Cambios respecto de la versión anterior (hallazgo M8):
#   - Línea base: el mismo índice calculado sobre particiones aleatorias con
#     los mismos tamaños de clúster. Un BHI solo es interpretable comparado
#     con el que se obtiene por azar.
#   - Dos variantes de anotación: todos los términos GO, y solo términos
#     específicos (que anotan como máximo TAMANO_MAX_TERMINO genes del corpus).
#     Los términos muy generales ("protein binding", "cytoplasm") hacen que
#     casi cualquier par de genes "comparta función".
#   - Además del promedio entre clústeres (definición clásica) se reporta la
#     versión ponderada por pares (todos los pares juntos), que no deja que
#     los clústeres pequeños pesen igual que los grandes.
#   - Cálculo matricial (producto cruzado disperso) en vez de bucles por par.
# =============================================================================

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))
library(openxlsx)
suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(Matrix)
})

# =============================================================================
# PARÁMETROS
# =============================================================================
N_PERMUTACIONES_BHI <- 100
SEMILLA             <- 42
TAMANO_MAX_TERMINO  <- 500   # un término "específico" anota <= N genes del corpus

cat("=== CALCULANDO BHI CON LÍNEA BASE ===\n")

# =============================================================================
# 1. GENES Y CLÚSTERES
# =============================================================================
df_genes    <- cargar_genes_clusters()
COL_CLUSTER <- resolver_columna_cluster(colnames(df_genes), resolver_algoritmo())

df_genes$Cluster_Final <- df_genes[[COL_CLUSTER]]
df_validos <- df_genes[!is.na(df_genes$HGNC_Symbol) & df_genes$HGNC_Symbol != "" &
                         !is.na(df_genes$Cluster_Final), ]
cat(sprintf("Genes con símbolo y clúster: %d en %d clústeres\n",
            nrow(df_validos), length(unique(df_validos$Cluster_Final))))

# =============================================================================
# 2. ANOTACIONES GO (directas, las tres ontologías, todos los códigos de evidencia)
# =============================================================================
cat("Obteniendo anotaciones GO...\n")
hgnc_to_go <- suppressMessages(
  AnnotationDbi::select(
    org.Hs.eg.db,
    keys    = unique(df_validos$HGNC_Symbol),
    keytype = "SYMBOL",
    columns = "GO"
  )
)
hgnc_to_go <- hgnc_to_go[!is.na(hgnc_to_go$GO), ]
pares_go   <- unique(hgnc_to_go[, c("SYMBOL", "GO")])

version_orgdb <- as.character(utils::packageVersion("org.Hs.eg.db"))
cat(sprintf("org.Hs.eg.db %s | %d genes anotados | %d términos GO\n",
            version_orgdb, length(unique(pares_go$SYMBOL)), length(unique(pares_go$GO))))

# Matriz de incidencia términos x genes (dispersa). Se guarda traspuesta
# (términos en filas) porque seleccionar columnas es rápido en formato CSC.
construir_incidencia <- function(pares) {
  genes    <- sort(unique(pares$SYMBOL))
  terminos <- sort(unique(pares$GO))
  Matrix::sparseMatrix(
    i    = match(pares$GO, terminos),
    j    = match(pares$SYMBOL, genes),
    x    = 1,
    dims = c(length(terminos), length(genes)),
    dimnames = list(terminos, genes)
  )
}

Mt_todos <- construir_incidencia(pares_go)

# Variante filtrada: solo términos específicos
tamano_termino <- Matrix::rowSums(Mt_todos)
terminos_ok    <- names(tamano_termino)[tamano_termino <= TAMANO_MAX_TERMINO]
pares_filtrado <- pares_go[pares_go$GO %in% terminos_ok, ]
Mt_filtrado    <- construir_incidencia(pares_filtrado)

cat(sprintf("Términos con <= %d genes: %d de %d | genes que conservan anotación: %d\n",
            TAMANO_MAX_TERMINO, length(terminos_ok), length(tamano_termino),
            ncol(Mt_filtrado)))

# =============================================================================
# 3. FUNCIÓN BHI
#    Para cada clúster: A = t(M_c) %*% M_c cuenta los términos compartidos por
#    cada par de genes; un par "coincide" si A > 0.
#    Igual que en la versión anterior, solo cuentan los genes con anotación y
#    los clústeres con al menos 2 genes anotados.
# =============================================================================
calcular_bhi <- function(simbolos, clusters, Mt) {
  anotado  <- simbolos %in% colnames(Mt)
  idx      <- match(simbolos[anotado], colnames(Mt))
  grupos   <- split(idx, clusters[anotado])

  proporciones <- numeric(0)
  coincidencias <- 0
  pares_totales <- 0

  for (g in grupos) {
    n <- length(g)
    if (n < 2) next
    A   <- as.matrix(Matrix::crossprod(Mt[, g, drop = FALSE]))
    m   <- (sum(A > 0) - sum(diag(A) > 0)) / 2
    tot <- n * (n - 1) / 2
    proporciones  <- c(proporciones, m / tot)
    coincidencias <- coincidencias + m
    pares_totales <- pares_totales + tot
  }

  c(clasico    = mean(proporciones),
    ponderado  = coincidencias / pares_totales,
    n_clusters = length(proporciones))
}

# =============================================================================
# 4. BHI REAL Y LÍNEA BASE POR PERMUTACIÓN
# =============================================================================
simbolos <- df_validos$HGNC_Symbol
clusters <- df_validos$Cluster_Final

variantes <- list(
  "Todos los terminos GO"                         = Mt_todos,
  "Terminos especificos (<= tamano maximo)"       = Mt_filtrado
)

tabla <- data.frame()
t_ini <- proc.time()

for (nombre_var in names(variantes)) {
  Mt <- variantes[[nombre_var]]
  cat(sprintf("\n--- %s ---\n", nombre_var))

  real <- calcular_bhi(simbolos, clusters, Mt)
  cat(sprintf("BHI real: clásico = %.4f | ponderado = %.4f | clústeres evaluados = %d\n",
              real["clasico"], real["ponderado"], real["n_clusters"]))

  nulo <- matrix(NA_real_, nrow = N_PERMUTACIONES_BHI, ncol = 2,
                 dimnames = list(NULL, c("clasico", "ponderado")))
  for (i in seq_len(N_PERMUTACIONES_BHI)) {
    set.seed(SEMILLA + i)
    r <- calcular_bhi(simbolos, sample(clusters), Mt)
    nulo[i, ] <- r[c("clasico", "ponderado")]
    if (i %% 20 == 0) cat(sprintf("  permutación %d / %d\n", i, N_PERMUTACIONES_BHI))
  }

  for (tipo in c("clasico", "ponderado")) {
    tabla <- rbind(tabla, data.frame(
      Anotacion      = nombre_var,
      Indice         = if (tipo == "clasico") "BHI clasico (promedio entre clusteres)"
      else "BHI ponderado por pares",
      BHI_Real       = round(unname(real[tipo]), 4),
      Nulo_Media     = round(mean(nulo[, tipo]), 4),
      Nulo_DE        = round(sd(nulo[, tipo]), 4),
      Nulo_P95       = round(unname(quantile(nulo[, tipo], 0.95)), 4),
      Diferencia     = round(unname(real[tipo]) - mean(nulo[, tipo]), 4),
      P_Empirico     = signif((sum(nulo[, tipo] >= real[tipo]) + 1) /
                                (N_PERMUTACIONES_BHI + 1), 4),
      N_Permutaciones = N_PERMUTACIONES_BHI,
      stringsAsFactors = FALSE
    ))
  }
}

cat(sprintf("\nTiempo total: %.1f s\n", as.numeric(proc.time() - t_ini)[3]))
cat("\n=== RESULTADO ===\n")
print(tabla)

# =============================================================================
# 5. EXPORTAR
# =============================================================================
# bhi_resultado.csv conserva en la primera fila la cifra comparable con la
# versión anterior (BHI clásico con todos los términos).
bhi_clasico_todos <- tabla$BHI_Real[1]
df_res <- data.frame(
  Metrica = c("BHI", "BHI_nulo_media", "BHI_nulo_p95", "BHI_p_empirico",
              "col_cluster", "version_org.Hs.eg.db", "tamano_max_termino"),
  Valor   = c(bhi_clasico_todos, tabla$Nulo_Media[1], tabla$Nulo_P95[1],
              tabla$P_Empirico[1], COL_CLUSTER, version_orgdb, TAMANO_MAX_TERMINO),
  stringsAsFactors = FALSE
)
write.csv(df_res, file.path(DIR_EVALUACION, "bhi_resultado.csv"), row.names = FALSE)
write.csv(tabla,  file.path(DIR_EVALUACION, "bhi_linea_base.csv"), row.names = FALSE)

cat(sprintf("\n-> BHI clásico (todos los términos): %.4f | línea base: %.4f\n",
            bhi_clasico_todos, tabla$Nulo_Media[1]))
cat("Archivos: bhi_resultado.csv, bhi_linea_base.csv\n")
cat("Finalizado.\n")
