# ==============================================================================
# ARCHIVO: config.R
# PROPÓSITO: Variables globales, rutas y setup de infraestructura
# ==============================================================================
library(here) 

# 1. Variable de Control Principal
NOMBRE_BDD <- "OrthoMaM" # Nombre de la base de datos
EXTENSION_ARBOLES <- ".rootree"
CARPETA_ARBOLES <- "archiveTreesV12" # Nombre original de la carpeta con árboles

# Variables de Parametrización Biológica
# IMPORTANTE: ambas deben corresponder a Homo sapiens. Cada árbol se identifica
# por el Gene ID de NCBI de su ortólogo humano, y la anotación funcional se hace
# sobre el gen humano: el mapeo a símbolos HGNC (nomenclatura exclusivamente
# humana) y el BHI (script 18, org.Hs.eg.db) asumen genes humanos. Cambiar solo
# estas variables a otro organismo produciría resultados incoherentes; usar otro
# organismo requiere adaptar también el mapeo de identificadores y el BHI.
TAXON_ID <- 9606          # ID taxonómico de NCBI (9606 = Homo sapiens) para mygene.info
TAXON_GPROFILER <- "hsapiens" # Nombre corto del organismo para enriquecimiento GO (gprofiler2)

# 2. Definición de Rutas Base 
DIR_INPUT     <- here("Datos", "Original")
DIR_PROCESSED <- here("Datos", "Procesados")     
DIR_RESULTS   <- here("Resultados")
DIR_SCRIPTS   <- here("Scripts")

DIR_CACHE <- file.path(DIR_RESULTS, "cache")

# Resultados por etapa de la metodología KDD. Cada script escribe en la carpeta
# de su etapa y lee los insumos desde la carpeta de la etapa que los generó.
# En la raíz de Resultados/ quedan solo la caché, compartida por todas las
# etapas, y los registros de cada corrida (tiempos, memoria y entorno).
DIR_SELECCION        <- file.path(DIR_RESULTS, "Selección")           # 01
DIR_PREPROCESAMIENTO <- file.path(DIR_RESULTS, "Pre-procesamiento")   # 02, 03, visualizar_injerto
DIR_TRANSFORMACION   <- file.path(DIR_RESULTS, "Transformación")      # 04, 08 (conversión HGNC)
DIR_MINERIA          <- file.path(DIR_RESULTS, "Minería de datos")    # 05a-05e, 06a-06d, 07, 08 (listas por clúster), 29
DIR_EVALUACION       <- file.path(DIR_RESULTS, "Evaluación")          # 09-19, evaluacion_sesgo, analisis_nodos_aislados
DIR_EXPERIMENTOS     <- file.path(DIR_EVALUACION, "experimentos")     # 20-28 (E1 a E9)

# ------------------------------------------------------------------------------
# 3. Validación e Infraestructura
# ------------------------------------------------------------------------------
carpetas_necesarias <- c(DIR_PROCESSED, DIR_RESULTS, DIR_CACHE,
                         DIR_SELECCION, DIR_PREPROCESAMIENTO, DIR_TRANSFORMACION,
                         DIR_MINERIA, DIR_EVALUACION, DIR_EXPERIMENTOS)

for (carpeta in carpetas_necesarias) {
  if (!dir.exists(carpeta)) {
    dir.create(carpeta, recursive = TRUE)
    message("Infraestructura: Carpeta creada -> ", carpeta)
  }
}

# Mensaje de confirmación final
message("Configuración cargada y entorno preparado para: ", NOMBRE_BDD)