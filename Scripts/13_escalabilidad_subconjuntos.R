# =============================================================================
# CURVAS DE ESCALABILIDAD EMPÍRICAS (TIEMPO Y MEMORIA)
# Calcula los tiempos y el uso de memoria para distintos subconjuntos de árboles
# =============================================================================

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

suppressPackageStartupMessages({
  library(phangorn)
  library(ape)
  library(mstknnclust)
  library(uwot)
})

# =============================================================================
# PARÁMETROS DE ESCALABILIDAD
# =============================================================================
TAMANOS_PRUEBA <- c(1000, 2500, 5000, 10000, 15868)
SEMILLA <- 123

# Reanudación: los tamaños ya guardados en curvas_escalabilidad.csv no se
# repiten. Para medir un solo tamaño en un proceso limpio:
#   Rscript Scripts/13_escalabilidad_subconjuntos.R 15868
# Para repetir todo desde cero, borra Resultados/Evaluación/curvas_escalabilidad.csv.
ruta_csv_escal <- file.path(DIR_EVALUACION, "curvas_escalabilidad.csv")
resultados_escalabilidad <- if (file.exists(ruta_csv_escal)) {
  read.csv(ruta_csv_escal)
} else {
  data.frame()
}
if (nrow(resultados_escalabilidad) > 0 && !"Swap_Usado_MB" %in% colnames(resultados_escalabilidad)) {
  resultados_escalabilidad$Swap_Usado_MB <- NA_real_
}

args_cli <- suppressWarnings(as.integer(commandArgs(trailingOnly = TRUE)))
args_cli <- args_cli[!is.na(args_cli)]
if (length(args_cli) > 0) TAMANOS_PRUEBA <- args_cli

ya_medidos     <- if (nrow(resultados_escalabilidad) > 0) resultados_escalabilidad$N_Arboles else integer(0)
TAMANOS_PRUEBA <- setdiff(TAMANOS_PRUEBA, ya_medidos)
cat(sprintf("Tamaños ya medidos: %s | pendientes: %s\n",
            if (length(ya_medidos)) paste(ya_medidos, collapse = ", ") else "ninguno",
            if (length(TAMANOS_PRUEBA)) paste(TAMANOS_PRUEBA, collapse = ", ") else "ninguno"))
if (length(TAMANOS_PRUEBA) == 0) {
  cat("No hay tamaños pendientes.\n")
}

# Swap en uso del sistema (Linux). Si supera la del inicio del paso, la
# medición incluye paginación a disco y su tiempo no es comparable.
leer_swap_mb <- function() {
  if (!file.exists("/proc/meminfo")) return(NA_real_)
  m  <- readLines("/proc/meminfo")
  kb <- function(clave) as.numeric(gsub("[^0-9]", "", grep(paste0("^", clave, ":"), m, value = TRUE)))
  (kb("SwapTotal") - kb("SwapFree")) / 1024
}

cat("=== INICIANDO PRUEBAS DE ESCALABILIDAD ===\n")

# Cargar todos los árboles originales
todos_los_arboles <- leer_bosque_zip(
  directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
  ext_interna = EXTENSION_ARBOLES
)
cat("Se cargaron", length(todos_los_arboles), "árboles originales.\n")

# Extraer las especies globales directamente de los árboles cargados (para la homogeneización)
trees_species <- lapply(todos_los_arboles, function(arbol) arbol$tip.label)
especies_globales <- sort(unique(unlist(trees_species)))

# Función para registrar memoria (usando gc() de base R)
# La columna 2 de gc() ya está en Mb. Con reset = TRUE se reinicia el máximo, y
# luego "max used (Mb)" (columna 6) entrega el pico desde ese momento.
registrar_memoria <- function(reset = FALSE) {
  gc_info <- gc(verbose = FALSE, reset = reset)
  if (reset) return(as.numeric(sum(gc_info[, 2])))
  as.numeric(sum(gc_info[, 6]))
}

# =============================================================================
# Función de unión por especie ancla (tomada de 03_comparar_medioide...)
# =============================================================================
# unir_por_ancla() se toma de 00_funciones_globales.R: es la misma función que
# usa el pipeline (script 03).

# Medoide REAL del pipeline (posición 1 del ranking del script 02)
ranking_medoide <- openxlsx::read.xlsx(
  file.path(DIR_PREPROCESAMIENTO, paste0("ranking_medioide_", NOMBRE_BDD, ".xlsx")),
  sheet = "Ranking_Medioide", startRow = 2)
nombre_medoide <- ranking_medoide$nombre_arbol[ranking_medoide$posicion == 1]
tree_medoid    <- todos_los_arboles[[nombre_medoide]]
if (is.null(tree_medoid)) stop("No se encontró el medoide '", nombre_medoide, "' en el bosque.")
cat("Medoide del pipeline:", nombre_medoide, "\n")

for (n_arboles in TAMANOS_PRUEBA) {
  cat(sprintf("\n--- Evaluando subconjunto: N = %d ---\n", n_arboles))
  
  if (n_arboles > length(todos_los_arboles)) {
    n_arboles <- length(todos_los_arboles)
  }
  
  set.seed(SEMILLA)
  arboles_muestra <- todos_los_arboles[sample(names(todos_los_arboles), n_arboles)]
  
  # 1. TIEMPO DE HOMOGENEIZACIÓN (Injerto)
  cat("  1. Homogeneización...\n")
  t_inicio_homog <- Sys.time()
  registrar_memoria(reset = TRUE)  # reinicia el pico de memoria de este N
  
  # Usar un árbol completo (190 especies) como medoide para asegurar homogeneización perfecta
  # Misma lógica que el script 03: el medoide se conserva tal cual y todos los
  # demás árboles se injertan; los injertos fallidos se descartan (no se
  # reemplazan por el medoide, como hacía la versión anterior).
  nombres_muestra <- names(arboles_muestra)
  arboles_homogeneizados <- vector("list", n_arboles)
  for (i in seq_len(n_arboles)) {
    if (identical(nombres_muestra[i], nombre_medoide)) {
      arboles_homogeneizados[[i]] <- tree_medoid
    } else {
      res <- unir_por_ancla(tree_medoid, arboles_muestra[[i]])
      if (!is.null(res$arbol)) arboles_homogeneizados[[i]] <- res$arbol
    }
  }
  n_fallidos <- sum(vapply(arboles_homogeneizados, is.null, logical(1)))
  arboles_homogeneizados <- arboles_homogeneizados[!vapply(arboles_homogeneizados, is.null, logical(1))]
  n_ok <- length(arboles_homogeneizados)
  rm(arboles_muestra); gc(verbose = FALSE)
  if (n_fallidos > 0) cat(sprintf("     (%d injertos fallidos descartados)\n", n_fallidos))
  t_fin_homog <- Sys.time()
  tiempo_homog <- as.numeric(difftime(t_fin_homog, t_inicio_homog, units = "secs"))
  
  # 2. TIEMPO DE MATRIZ RF
  cat("  2. Cálculo Matriz RF...\n")
  t_inicio_rf <- Sys.time()
  
  # Cálculo de la matriz Robinson-Foulds normalizada
  multiphylo_obj <- do.call(c, arboles_homogeneizados)
  matriz_distancias <- TreeDist::RobinsonFoulds(multiphylo_obj, normalize = TRUE)
  matriz_rf <- as.matrix(matriz_distancias)
  rownames(matriz_rf) <- paste0("T", seq_len(n_ok))
  colnames(matriz_rf) <- paste0("T", seq_len(n_ok))
  
  t_fin_rf <- Sys.time()
  tiempo_rf <- as.numeric(difftime(t_fin_rf, t_inicio_rf, units = "secs"))
  
  # Liberar todo lo que no necesitan MST-kNN ni UMAP. En el último tamaño se
  # libera también el bosque completo: con N = 15.868 todo junto no cabe en RAM.
  rm(multiphylo_obj, matriz_distancias, arboles_homogeneizados)
  if (n_arboles == max(TAMANOS_PRUEBA)) {
    rm(todos_los_arboles, trees_species)
    cat("     (bosque completo liberado antes de MST-kNN)\n")
  }
  gc(verbose = FALSE, full = TRUE)
  swap_inicio <- leer_swap_mb()
  
  # 3. TIEMPO DE CLUSTERING (MST-kNN)
  cat("  3. Clustering MST-kNN...\n")
  t_inicio_mst <- Sys.time()
  
  tryCatch({
    mst_res <- mst.knn(distance.matrix = matriz_rf)
  }, error = function(e) { NULL })
  
  t_fin_mst <- Sys.time()
  tiempo_mst <- as.numeric(difftime(t_fin_mst, t_inicio_mst, units = "secs"))
  
  # 4. TIEMPO UMAP
  cat("  4. UMAP...\n")
  t_inicio_umap <- Sys.time()
  # as.dist(): UMAP recibe la matriz como distancias precalculadas, igual que
  # en el pipeline (06a). Antes la recibía como tabla de datos.
  umap_res <- umap(as.dist(matriz_rf), n_neighbors = 15, min_dist = 0.1)
  t_fin_umap <- Sys.time()
  tiempo_umap <- as.numeric(difftime(t_fin_umap, t_inicio_umap, units = "secs"))
  
  mem_max  <- registrar_memoria() # pico de memoria R durante todo el subconjunto
  swap_uso <- max(0, leer_swap_mb() - swap_inicio)
  if (!is.na(swap_uso) && swap_uso > 100) {
    cat(sprintf("     AVISO: se usaron ~%.0f MB de swap; el tiempo de este N incluye paginación a disco.\n",
                swap_uso))
  }
  
  # Guardar
  resultados_escalabilidad <- rbind(resultados_escalabilidad, data.frame(
    N_Arboles = n_arboles,
    N_Injertos_Fallidos = n_fallidos,
    Tiempo_Homogeneizacion_s = tiempo_homog,
    Tiempo_Matriz_RF_s = tiempo_rf,
    Tiempo_MSTkNN_s = tiempo_mst,
    Tiempo_UMAP_s = tiempo_umap,
    Memoria_Maxima_MB = mem_max,
    Swap_Usado_MB = round(swap_uso, 1)
  ))
  resultados_escalabilidad <- resultados_escalabilidad[order(resultados_escalabilidad$N_Arboles), ]
  rm(matriz_rf, umap_res)
  if (exists("mst_res")) rm(mst_res)
  gc(verbose = FALSE, full = TRUE)
  # Guardado parcial tras cada N (evita perder avance si el proceso se interrumpe)
  write.csv(resultados_escalabilidad, file.path(DIR_EVALUACION, "curvas_escalabilidad.csv"), row.names = FALSE)
}

cat("\n=== RESULTADOS DE ESCALABILIDAD ===\n")
print(resultados_escalabilidad)

ruta_salida <- file.path(DIR_EVALUACION, "curvas_escalabilidad.csv")
write.csv(resultados_escalabilidad, ruta_salida, row.names = FALSE)
cat(sprintf("\nResultados guardados en: %s\n", ruta_salida))
