# =============================================================================
# 22_experimento_E3_embedding.R
# EXPERIMENTO E3 (hallazgos M4, M5): calidad de los embeddings usados.
#
#   PCA  (06c): prcomp sobre las FILAS de la matriz RF, tratadas como si cada
#               distancia fuera una variable. No es un método de distancias.
#   PCoA (05a): cmdscale (MDS clásico) con 20 dimensiones, usado por K-Means
#               y CLARA. Sí es el método de ordenación para distancias.
#
# Se mide:
#   1. Bondad de ajuste de la PCoA con 20 dimensiones: fracción de la traza de
#      la matriz doble-centrada B que capturan los 20 primeros autovalores.
#      Se calcula sin descomponer la matriz completa:
#        traza(B) = suma(d_ij^2) / (2n)         (suma de TODOS los autovalores)
#        lambda_k = suma de cuadrados de la coordenada k de cmdscale
#      Si RSpectra está instalado, también estima los autovalores más negativos
#      (cuánto se aleja RF de una distancia euclidiana).
#   2. Preservación de distancias: correlación de Spearman entre la distancia RF
#      y la distancia euclidiana en el embedding, sobre una muestra de pares.
#   3. Relación entre PC1 (PCA) y PCoA1 y la distancia media de cada árbol.
#
# Escribe en Resultados/Evaluación/experimentos/. No modifica ningún insumo.
# Memoria: matriz RF (~2 GB); con RSpectra, una copia más para B (~2 GB).
# =============================================================================

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

N_PARES <- 200000
SEMILLA <- 42

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

cat("=== E3: CARGANDO INSUMOS ===\n")
D   <- readRDS(file.path(DIR_CACHE, "matriz_rf.rds"))
n   <- nrow(D)
mds <- readRDS(file.path(DIR_CACHE, "mds_coords_k20.rds"))
pca <- readRDS(file.path(DIR_CACHE, "pca_resultado.rds"))
stopifnot(nrow(mds) == n, nrow(pca$x) == n)
if (!is.null(rownames(mds))) stopifnot(identical(rownames(mds), rownames(D)))
cat(sprintf("n = %d | PCoA: %d dimensiones | PCA: %d componentes\n",
            n, ncol(mds), ncol(pca$x)))

# =============================================================================
# 1. BONDAD DE AJUSTE DE LA PCoA
# =============================================================================
traza_B  <- sum(D^2) / (2 * n)
lambdas  <- colSums(scale(mds, center = TRUE, scale = FALSE)^2)
gof_20   <- sum(lambdas) / traza_B
gof_2    <- sum(lambdas[1:2]) / traza_B
cat(sprintf("Traza(B) = %.2f | GOF PCoA 2 dim = %.4f | 20 dim = %.4f\n",
            traza_B, gof_2, gof_20))

autoval_neg <- NA_real_
if (requireNamespace("RSpectra", quietly = TRUE)) {
  cat("Estimando los autovalores más negativos con RSpectra...\n")
  B <- -0.5 * D^2
  B <- sweep(B, 1, rowMeans(B))
  B <- sweep(B, 2, colMeans(B))
  e <- tryCatch(RSpectra::eigs_sym(B, k = 5, which = "SA"),
                error = function(err) { cat("  ERROR:", err$message, "\n"); NULL })
  if (!is.null(e)) autoval_neg <- min(e$values)
  rm(B); gc(verbose = FALSE)
  cat(sprintf("Autovalor más negativo: %.3f (%.2f%% de la traza)\n",
              autoval_neg, 100 * abs(autoval_neg) / traza_B))
} else {
  cat("RSpectra no está instalado: se omite la estimación de autovalores negativos.\n")
}

# =============================================================================
# 2. PRESERVACIÓN DE DISTANCIAS
# =============================================================================
set.seed(SEMILLA)
ii <- sample(n, N_PARES, replace = TRUE)
jj <- sample(n, N_PARES, replace = TRUE)
ok <- ii != jj; ii <- ii[ok]; jj <- jj[ok]
d_rf <- D[cbind(ii, jj)]
deuc <- function(X) sqrt(rowSums((X[ii, , drop = FALSE] - X[jj, , drop = FALSE])^2))

preservacion <- data.frame(
  Embedding = c("PCoA 2 dim", "PCoA 20 dim", "PCA 2 comp (06c)", "PCA 10 comp (06c)"),
  Spearman_vs_RF = c(cor(d_rf, deuc(mds[, 1:2]),  method = "spearman"),
                     cor(d_rf, deuc(mds[, 1:20]), method = "spearman"),
                     cor(d_rf, deuc(pca$x[, 1:2]), method = "spearman"),
                     cor(d_rf, deuc(pca$x[, 1:min(10, ncol(pca$x))]), method = "spearman")),
  stringsAsFactors = FALSE
)
preservacion$Spearman_vs_RF <- round(preservacion$Spearman_vs_RF, 4)

# =============================================================================
# 3. EJES PRINCIPALES Y DISTANCIA MEDIA
# =============================================================================
dist_media <- rowMeans(D)
ejes <- data.frame(
  Comparacion = c("PC1 (PCA) vs distancia media", "PCoA1 vs distancia media",
                  "PC1 (PCA) vs PCoA1"),
  Pearson = round(c(cor(pca$x[, 1], dist_media), cor(mds[, 1], dist_media),
                    cor(pca$x[, 1], mds[, 1])), 4),
  stringsAsFactors = FALSE
)

resumen <- data.frame(
  Metrica = c("n_arboles", "traza_B", "GOF_PCoA_2dim", "GOF_PCoA_20dim",
              "autovalor_mas_negativo", "pct_traza_autovalor_negativo", "pares_muestra"),
  Valor = c(n, round(traza_B, 3), round(gof_2, 4), round(gof_20, 4),
            round(autoval_neg, 4),
            if (is.na(autoval_neg)) NA else round(100 * abs(autoval_neg) / traza_B, 3),
            length(ii)),
  stringsAsFactors = FALSE
)

cat("\n=== RESULTADO E3 ===\n")
print(resumen, row.names = FALSE); print(preservacion, row.names = FALSE); print(ejes, row.names = FALSE)

write.csv(resumen,      file.path(dir_exp, "E3_resumen.csv"),       row.names = FALSE)
write.csv(preservacion, file.path(dir_exp, "E3_preservacion.csv"),  row.names = FALSE)
write.csv(ejes,         file.path(dir_exp, "E3_ejes.csv"),          row.names = FALSE)
write.csv(data.frame(Dimension = seq_along(lambdas), Autovalor = round(lambdas, 4),
                     Fraccion_Traza = round(lambdas / traza_B, 5)),
          file.path(dir_exp, "E3_autovalores_pcoa.csv"), row.names = FALSE)
cat("Guardado en:", dir_exp, "\n")
