# =============================================================================
# 24_experimento_E5_kendall_colijn.R
# EXPERIMENTO E5: comparación con la métrica de Kendall-Colijn (KC)
#
# PARTE A — Concordancia (324 árboles completos, sin injerto)
#   Se calcula la distancia KC (lambda = 0: solo topología; implementación
#   propia, ver más abajo) y se aplica el MISMO agrupamiento que al control con RF y CID
#   (MST-kNN con semilla 42 + subdivisión iterativa con PARAMS_SUBDIVISION).
#   Se compara la partición KC con la de RF (script 15) y la de CID (script 17)
#   mediante ARI, y las tres matrices mediante correlación de Spearman.
#
# PARTE B — Costo computacional (árboles injertados)
#   Para subconjuntos aleatorios del bosque injertado (misma semilla y misma
#   función de injerto que el script 13), se mide el tiempo y la memoria de
#   la matriz RF (TreeDist) y de la matriz KC sobre los mismos
#   árboles, y se extrapola al corpus completo suponiendo crecimiento
#   cuadrático con el número de árboles.
#
# Implementación de KC: no se usa el paquete treespace porque su instalación
# arrastra dependencias espaciales (sf, s2) que requieren bibliotecas de sistema
# (Abseil, GDAL, cmake). La métrica se calcula según su definición (Kendall y
# Colijn, 2016) con funciones de ape: para lambda = 0, cada árbol se representa
# por el vector de profundidades (en número de aristas desde la raíz) del ancestro
# común más reciente de cada par de especies, y la distancia es la norma
# euclidiana de la diferencia. Las n componentes de aristas terminales valen 1 en
# todos los árboles y no aportan a la distancia, por lo que se omiten.
# Validación: sobre 60 árboles aleatorios de 190 especies (con orden de hojas
# distinto y politomías) la matriz coincide exactamente con
# treespace::multiDist(lambda = 0) de treespace 1.1.4.3 (diferencia máxima 0).
# Si treespace está instalado, el script repite esa verificación con los datos.
#
# Uso:
#   Rscript Scripts/24_experimento_E5_kendall_colijn.R
# Tiempo estimado: parte A, unos minutos; parte B, depende de TAMANOS_TIEMPO.
#
# No modifica ningún archivo del pipeline: escribe en Resultados/Evaluación/experimentos/.
# =============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(TreeDist)
  library(cluster)
  library(openxlsx)
  library(mstknnclust)
})

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
LAMBDA_KC      <- 0                      # 0 = solo topología (la implementación solo cubre lambda = 0)
SEED_CONTROL   <- 42                     # misma semilla que el script 17
TAMANOS_TIEMPO <- c(500, 1000, 2000)     # subconjuntos para medir costo
SEED_MUESTRA   <- 123                    # misma semilla que el script 13
N_TOTAL        <- 15868

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

cat("=====================================================================\n")
cat(" E5: Kendall-Colijn vs Robinson-Foulds\n")
cat("=====================================================================\n")

# Convierte un objeto dist (o matriz) en matriz con los nombres de los árboles
como_matriz <- function(d, nombres) {
  m <- as.matrix(d)
  stopifnot(nrow(m) == length(nombres))
  rownames(m) <- nombres; colnames(m) <- nombres
  m
}

# ARI (misma implementación que el script 16)
adjusted_rand_index <- function(x, y) {
  tab <- table(as.vector(x), as.vector(y))
  if (all(dim(tab) == c(1, 1))) return(1)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2)) - a
  c <- sum(choose(colSums(tab), 2)) - a
  d <- choose(sum(tab), 2) - a - b - c
  (a - (a + b) * (a + c) / (a + b + c + d)) /
    ((a + b + a + c) / 2 - (a + b) * (a + c) / (a + b + c + d))
}

# ---------------------------------------------------------------------------
# Métrica de Kendall-Colijn (lambda = 0)
# ---------------------------------------------------------------------------
# Vector KC de un árbol: profundidad del MRCA de cada par de especies (i < j),
# en número de aristas desde la raíz. Se obtiene de las distancias patrísticas
# con aristas de largo 1: prof(MRCA_ij) = (prof_i + prof_j - d_ij) / 2.
vector_kc <- function(arbol, etiquetas) {
  stopifnot(ape::is.rooted(arbol), setequal(arbol$tip.label, etiquetas))
  arbol$edge.length <- rep(1, nrow(arbol$edge))
  prof <- ape::node.depth.edgelength(arbol)[seq_along(arbol$tip.label)]
  names(prof) <- arbol$tip.label
  d <- ape::cophenetic.phylo(arbol)[etiquetas, etiquetas]
  p <- prof[etiquetas]
  M <- (outer(p, p, "+") - d) / 2
  M[lower.tri(M)]
}

# Matriz de distancias KC: norma euclidiana entre vectores, calculada con
# productos matriciales (||a - b||^2 = ||a||^2 + ||b||^2 - 2 a.b).
distancia_kc <- function(bosque) {
  etiq <- sort(bosque[[1]]$tip.label)
  V <- t(vapply(bosque, vector_kc, numeric(choose(length(etiq), 2)), etiquetas = etiq))
  G <- tcrossprod(V); n2 <- diag(G)
  D <- sqrt(pmax(outer(n2, n2, "+") - 2 * G, 0))
  dimnames(D) <- list(names(bosque), names(bosque))
  D
}

# Agrupamiento idéntico al del control (scripts 15 y 17)
agrupar_como_control <- function(m) {
  set.seed(SEED_CONTROL)
  res <- mstknnclust::mst.knn(m)
  estado <- setNames(as.integer(res$cluster), names(res$cluster))
  sub <- subdividir_iterativo(estado, m, params = PARAMS_SUBDIVISION, verbose = FALSE)
  cl  <- renumerar_clusters(sub$estado)
  sil <- tryCatch(mean(cluster::silhouette(cl, dmatrix = m[names(cl), names(cl)])[, 3]),
                  error = function(e) NA_real_)
  list(cl = cl, k_inicial = res$cnumber, sil = sil)
}

# =============================================================================
# PARTE A — CONCORDANCIA EN LOS 324 ÁRBOLES COMPLETOS
# =============================================================================
cat("\n=== PARTE A: 324 árboles completos ===\n")
bosque_324 <- readRDS(file.path(DIR_CACHE, "conjunto_core_set.rds"))
class(bosque_324) <- "multiPhylo"
nombres_324 <- names(bosque_324)
cat(sprintf("Árboles: %d | ¿todos enraizados?: %s\n", length(bosque_324),
            all(vapply(bosque_324, ape::is.rooted, logical(1)))))

t0 <- proc.time()
m_kc <- como_matriz(distancia_kc(bosque_324), nombres_324)
t_kc_324 <- as.numeric(proc.time() - t0)[3]
cat(sprintf("Matriz KC 324x324 en %.1f s\n", t_kc_324))

# Verificación opcional contra treespace (solo si está instalado)
dif_treespace <- NA_real_
if (requireNamespace("treespace", quietly = TRUE)) {
  sub30 <- bosque_324[1:30]
  dif_treespace <- max(abs(distancia_kc(sub30) -
                           as.matrix(treespace::multiDist(sub30, lambda = 0))))
  cat(sprintf("Verificación con treespace (30 árboles): diferencia máxima %.2e\n", dif_treespace))
}

# Matriz RF 324x324: se reutiliza la del script 15 si existe; si no, se
# calcula aquí con la misma llamada (RF normalizada) y se guarda.
ruta_rf_324 <- file.path(DIR_CACHE, "matriz_rf_324.rds")
if (file.exists(ruta_rf_324)) {
  m_rf <- readRDS(ruta_rf_324)
} else {
  cat("matriz_rf_324.rds no existe: calculando RF 324x324...\n")
  m_rf <- as.matrix(TreeDist::RobinsonFoulds(bosque_324, normalize = TRUE))
  saveRDS(m_rf, ruta_rf_324)
}
rownames(m_rf) <- nombres_324; colnames(m_rf) <- nombres_324
m_cid <- como_matriz(TreeDist::ClusteringInfoDistance(bosque_324, normalize = TRUE), nombres_324)

sup <- upper.tri(m_kc)
cor_kc_rf  <- cor(m_kc[sup],  m_rf[sup],  method = "spearman")
cor_kc_cid <- cor(m_kc[sup],  m_cid[sup], method = "spearman")
cor_rf_cid <- cor(m_rf[sup],  m_cid[sup], method = "spearman")
cat(sprintf("Spearman: KC-RF %.3f | KC-CID %.3f | RF-CID %.3f\n",
            cor_kc_rf, cor_kc_cid, cor_rf_cid))

part_kc <- agrupar_como_control(m_kc)
cat(sprintf("KC: k inicial %d | clústeres finales %d | Silhouette %.4f\n",
            part_kc$k_inicial, length(unique(part_kc$cl)), part_kc$sil))

# Particiones de referencia: RF y CID agrupadas aquí con el mismo
# procedimiento que los scripts 15 y 17 (MST-kNN, semilla 42, subdivisión).
# Así el experimento no depende de que esos scripts se hayan ejecutado.
part_rf  <- agrupar_como_control(m_rf)
part_cid <- agrupar_como_control(m_cid)
cat(sprintf("RF:  k inicial %d | clústeres finales %d | Silhouette %.4f\n",
            part_rf$k_inicial, length(unique(part_rf$cl)), part_rf$sil))
cat(sprintf("CID: k inicial %d | clústeres finales %d | Silhouette %.4f\n",
            part_cid$k_inicial, length(unique(part_cid$cl)), part_cid$sil))

asig_kc <- data.frame(Arbol = names(part_kc$cl), Cluster_KC = as.integer(part_kc$cl))
asig_rf <- data.frame(Arbol = names(part_rf$cl), Cluster = as.integer(part_rf$cl))
asig_cid <- data.frame(Arbol = names(part_cid$cl), Cluster_Smith = as.integer(part_cid$cl))

comp_rf  <- merge(asig_rf, asig_kc, by = "Arbol")
comp_cid <- merge(asig_cid, asig_kc, by = "Arbol")
comp_rc  <- merge(asig_rf, asig_cid, by = "Arbol")
ari_kc_rf  <- adjusted_rand_index(comp_rf$Cluster, comp_rf$Cluster_KC)
ari_kc_cid <- adjusted_rand_index(comp_cid$Cluster_Smith, comp_cid$Cluster_KC)
ari_rf_cid <- adjusted_rand_index(comp_rc$Cluster, comp_rc$Cluster_Smith)
cat(sprintf("ARI RF-CID (referencia, informe: 0,002): %.4f (%d árboles)\n",
            ari_rf_cid, nrow(comp_rc)))

# Verificación opcional: si existen las salidas de los scripts 15/17,
# se comprueba que las particiones calculadas aquí coinciden con ellas.
ruta_x15 <- file.path(DIR_EVALUACION, paste0("control_324_clustering_", NOMBRE_BDD, ".xlsx"))
if (file.exists(ruta_x15)) {
  x15 <- read.xlsx(ruta_x15, sheet = "Asignaciones", startRow = 2)
  chk <- merge(x15[, c("Arbol", "Cluster")], asig_rf, by = "Arbol")
  cat(sprintf("Verificación con script 15: ARI %.4f (1 = idéntica)\n",
              adjusted_rand_index(chk$Cluster.x, chk$Cluster.y)))
}
cat(sprintf("ARI KC-RF: %.4f (%d árboles) | ARI KC-CID: %.4f (%d árboles)\n",
            ari_kc_rf, nrow(comp_rf), ari_kc_cid, nrow(comp_cid)))
rm(m_kc, m_rf, m_cid, bosque_324); gc(verbose = FALSE)

# =============================================================================
# PARTE B — COSTO COMPUTACIONAL EN ÁRBOLES INJERTADOS
# =============================================================================
cat("\n=== PARTE B: costo de RF y KC sobre árboles injertados ===\n")
todos <- leer_bosque_zip(directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
                         ext_interna = EXTENSION_ARBOLES, dir_cache = DIR_CACHE)
ranking <- read.xlsx(file.path(DIR_PREPROCESAMIENTO, paste0("ranking_medioide_", NOMBRE_BDD, ".xlsx")),
                     sheet = "Ranking_Medioide", startRow = 2)
nombre_medioide <- ranking$nombre_arbol[ranking$posicion == 1]
medioide <- todos[[nombre_medioide]]

pico_mb <- function(expr) {
  gc(verbose = FALSE, reset = TRUE)
  t0 <- proc.time()
  force(expr)
  t <- as.numeric(proc.time() - t0)[3]
  list(t = t, mem = sum(gc(verbose = FALSE)[, 6]))
}

tiempos <- data.frame()
for (n in TAMANOS_TIEMPO) {
  set.seed(SEED_MUESTRA)
  muestra <- todos[sample(names(todos), n)]
  inj <- lapply(names(muestra), function(nm) {
    if (identical(nm, nombre_medioide)) return(medioide)
    r <- unir_por_ancla(medioide, muestra[[nm]])
    r$arbol
  })
  inj <- inj[!vapply(inj, is.null, logical(1))]
  class(inj) <- "multiPhylo"
  n_ok <- length(inj)

  r_rf <- pico_mb(d_rf <- TreeDist::RobinsonFoulds(inj, normalize = TRUE))
  rm(d_rf); gc(verbose = FALSE)
  r_kc <- pico_mb(d_kc <- distancia_kc(inj))
  rm(d_kc); gc(verbose = FALSE)

  fila <- data.frame(N_Arboles = n_ok,
                     Tiempo_RF_s = round(r_rf$t, 2), Memoria_RF_MB = round(r_rf$mem, 1),
                     Tiempo_KC_s = round(r_kc$t, 2), Memoria_KC_MB = round(r_kc$mem, 1),
                     Razon_Tiempo_KC_RF = round(r_kc$t / max(r_rf$t, 1e-6), 1))
  print(fila)
  tiempos <- rbind(tiempos, fila)
  rm(muestra, inj); gc(verbose = FALSE)
}

ultimo <- tiempos[nrow(tiempos), ]
factor_cuad <- (N_TOTAL / ultimo$N_Arboles)^2
extrap <- data.frame(
  Metrica = c("RF", "KC"),
  Tiempo_medido_s = c(ultimo$Tiempo_RF_s, ultimo$Tiempo_KC_s),
  N_medido = ultimo$N_Arboles,
  Tiempo_extrapolado_15868_h = round(c(ultimo$Tiempo_RF_s, ultimo$Tiempo_KC_s) * factor_cuad / 3600, 2)
)
cat("\nExtrapolación cuadrática al corpus completo (aproximada):\n")
print(extrap)

# =============================================================================
# EXPORTACIÓN
# =============================================================================
resumen <- data.frame(
  Metrica = c("Implementación KC", "lambda KC", "Dif. máx. con treespace (30 árboles)",
              "Spearman KC-RF (324)", "Spearman KC-CID (324)", "Spearman RF-CID (324)",
              "KC: k inicial MST-kNN", "KC: clústeres finales", "KC: Silhouette",
              "ARI KC-RF (control)", "ARI KC-CID (control)", "ARI RF-CID (control)", "Árboles comparados KC-RF",
              "Tiempo matriz KC 324 (s)",
              "Tiempo RF extrapolado 15.868 (h)", "Tiempo KC extrapolado 15.868 (h)"),
  Valor = c("propia (ape), validada contra treespace 1.1.4.3", LAMBDA_KC,
            ifelse(is.na(dif_treespace), "no verificado (treespace no instalado)",
                   format(dif_treespace, digits = 3)),
            round(cor_kc_rf, 4), round(cor_kc_cid, 4), round(cor_rf_cid, 4),
            part_kc$k_inicial, length(unique(part_kc$cl)), round(part_kc$sil, 4),
            round(ari_kc_rf, 4), round(ari_kc_cid, 4), round(ari_rf_cid, 4), nrow(comp_rf),
            round(t_kc_324, 2),
            extrap$Tiempo_extrapolado_15868_h[1], extrap$Tiempo_extrapolado_15868_h[2]),
  stringsAsFactors = FALSE
)
cat("\n=== RESUMEN E5 ===\n"); print(resumen, right = FALSE)

write.csv(resumen, file.path(dir_exp, "E5_kc_resumen.csv"), row.names = FALSE)
write.csv(tiempos, file.path(dir_exp, "E5_kc_tiempos.csv"), row.names = FALSE)
wb <- createWorkbook()
wb <- agregar_hoja_formateada(wb, "Resumen", "E5 — Kendall-Colijn vs Robinson-Foulds", resumen)
wb <- agregar_hoja_formateada(wb, "Tiempos", "Costo de RF y KC sobre árboles injertados", tiempos)
wb <- agregar_hoja_formateada(wb, "Extrapolacion", "Extrapolación cuadrática al corpus completo", extrap)
wb <- agregar_hoja_formateada(wb, "Asignaciones_KC", "Partición KC del control (324 árboles)",
                              merge(merge(asig_kc, comp_rf[, c("Arbol", "Cluster")], by = "Arbol", all.x = TRUE),
                                    comp_cid[, c("Arbol", "Cluster_Smith")], by = "Arbol", all.x = TRUE))
saveWorkbook(wb, file.path(dir_exp, "E5_kendall_colijn.xlsx"), overwrite = TRUE)
cat("\nArchivos guardados en:", dir_exp, "\n=== FIN E5 ===\n")
