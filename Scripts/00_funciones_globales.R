# ==============================================================================
# ARCHIVO: 00_funciones_globales.R
# leer_bosque_zip
# ==============================================================================

library(ape)
library(TreeDist)
library(openxlsx)

# ==============================================================================
# FUNCIÓN AUXILIAR: Caché genérico con .rds
# ==============================================================================
#' Ejecuta una expresión y cachea el resultado como .rds.
#' Si el caché ya existe, lo carga directamente.
#'
#' @param ruta_cache  Ruta completa del archivo .rds de caché
#' @param expresion   Bloque de código que produce el objeto (entre llaves)
#' @param forzar      Si TRUE, recalcula aunque exista caché (default FALSE)
#' @return            El objeto cacheado o recién calculado
usar_cache <- function(ruta_cache, expresion, forzar = FALSE) {
  
  if (!forzar && file.exists(ruta_cache)) {
    cat(sprintf("  [caché] Cargando desde: %s\n", basename(ruta_cache)))
    return(readRDS(ruta_cache))
  }
  
  cat(sprintf("  [caché] Calculando y guardando: %s\n", basename(ruta_cache)))
  
  # Crear directorio si no existe
  dir_cache <- dirname(ruta_cache)
  if (!dir.exists(dir_cache)) dir.create(dir_cache, recursive = TRUE)
  
  resultado <- expresion
  saveRDS(resultado, file = ruta_cache)
  
  return(resultado)
}

# ==============================================================================
# FUNCIÓN 1: Lectura y Estandarización de árboles — con caché opcional
# ==============================================================================
#' Leer árboles filogenéticos desde archivos ZIP, con caché .rds opcional
#' @param directorio    Ruta donde están los .zip
#' @param ext_interna   Extensión del archivo de árbol dentro del zip (ej. ".rootree", ".nwk")
#' @param dir_cache     Directorio donde guardar/leer el caché. NULL desactiva el caché.
#' @param forzar_recalc Si TRUE, ignora el caché existente y recalcula siempre.
leer_bosque_zip <- function(directorio,
                            ext_interna   = ".rootree",
                            dir_cache     = NULL,
                            forzar_recalc = FALSE) {
  
  # ---------------------------------------------------------------------------
  # Verificar caché antes de hacer cualquier lectura
  # ---------------------------------------------------------------------------
  if (!is.null(dir_cache)) {
    if (!dir.exists(dir_cache)) dir.create(dir_cache, recursive = TRUE)
    
    # Nombre del caché derivado del directorio fuente (evita colisiones)
    nombre_cache <- paste0("bosque_", digest::digest(directorio), ".rds")
    ruta_cache   <- file.path(dir_cache, nombre_cache)
    
    if (file.exists(ruta_cache) && !forzar_recalc) {
      cat("Bosque encontrado en caché. Cargando desde:", ruta_cache, "\n")
      arboles_validos <- readRDS(ruta_cache)
      cat("Cargados", length(arboles_validos), "árboles desde caché.\n")
      return(arboles_validos)
    }
  }
  
  # ---------------------------------------------------------------------------
  # Lectura real desde los ZIPs (solo si no hay caché válido)
  # ---------------------------------------------------------------------------
  zip_files <- list.files(path = directorio, pattern = "\\.zip$", full.names = TRUE)
  
  if (length(zip_files) == 0) stop("No se encontraron archivos .zip en ", directorio)
  
  arboles_raw <- lapply(zip_files, function(zfile) {
    tryCatch({
      archivos_internos <- unzip(zfile, list = TRUE)$Name
      
      archivo_objetivo <- archivos_internos[
        grepl(paste0("\\", ext_interna, "$"), archivos_internos, ignore.case = TRUE)
      ][1]
      
      if (is.na(archivo_objetivo)) {
        warning("Saltando: No hay archivo ", ext_interna, " dentro de ", basename(zfile))
        return(NULL)
      }
      
      read.tree(unz(zfile, archivo_objetivo))
      
    }, error = function(e) {
      message("Error crítico en ", basename(zfile), ": ", e$message)
      return(NULL)
    })
  })
  
  names(arboles_raw) <- sub("\\.zip$", "", basename(zip_files))
  
  arboles_validos <- arboles_raw[!sapply(arboles_raw, is.null)]
  class(arboles_validos) <- "multiPhylo"
  
  cat("Lectura completada:", length(arboles_validos), "árboles válidos extraídos.\n")
  
  # ---------------------------------------------------------------------------
  # Guardar en caché si corresponde
  # ---------------------------------------------------------------------------
  if (!is.null(dir_cache)) {
    saveRDS(arboles_validos, file = ruta_cache)
    cat("Bosque guardado en caché:", ruta_cache, "\n")
  }
  
  return(arboles_validos)
}


# ==============================================================================
# FUNCIÓN 2: Exportación y reporte en Excel
# ==============================================================================
#' @param wb
#' @param nombre_hoja
#' @param titulo_tabla
#' @param datos
#' @param anchos_col

agregar_hoja_formateada <- function(wb, nombre_hoja, titulo_tabla, datos, anchos_col = "auto") {
  
  # Definir estilos estandarizados internamente
  estilo_titulo <- createStyle(fontColour = "#FFFFFF", fgFill = "#2E4057",
                               textDecoration = "bold", halign = "center",
                               fontSize = 11)
  estilo_header <- createStyle(fontColour = "#FFFFFF", fgFill = "#4472C4",
                               textDecoration = "bold", halign = "center",
                               border = "Bottom", borderColour = "#FFFFFF")
  estilo_celdas <- createStyle(halign = "left", border = "TopBottomLeftRight",
                               borderColour = "#D9D9D9")
  
  # Inicializar la hoja
  addWorksheet(wb, nombre_hoja)
  n_cols <- ncol(datos)
  
  # Escribir y dar estilo al Título General (Fila 1)
  writeData(wb, nombre_hoja, titulo_tabla, startRow = 1, startCol = 1)
  addStyle(wb, nombre_hoja, estilo_titulo, rows = 1, cols = 1:n_cols, gridExpand = TRUE)
  mergeCells(wb, nombre_hoja, cols = 1:n_cols, rows = 1)
  
  # Escribir Datos (Fila 2 en adelante)
  writeData(wb, nombre_hoja, datos, startRow = 2, startCol = 1, rowNames = FALSE)
  
  # Aplicar Estilo de Cabecera (Fila 2)
  addStyle(wb, nombre_hoja, estilo_header, rows = 2, cols = 1:n_cols, gridExpand = TRUE)
  
  # Aplicar Estilo de Celdas (Fila 3 en adelante)
  # Se añade un condicional por si el dataframe está vacío (ej. no hay duplicados)
  if (nrow(datos) > 0) {
    addStyle(wb, nombre_hoja, estilo_celdas, 
             rows = 3:(2 + nrow(datos)), cols = 1:n_cols, gridExpand = TRUE)
  }
  
  # Ajuste de anchos de columna
  if (length(anchos_col) == 1 && anchos_col == "auto") {
    setColWidths(wb, nombre_hoja, cols = 1:n_cols, widths = "auto")
  } else {
    setColWidths(wb, nombre_hoja, cols = 1:n_cols, widths = anchos_col)
  }
  
  return(wb)
}
message("Funciones globales cargadas correctamente.")

# ==============================================================================
# FUNCIÓN 3: Auxiliar para leer hoja de asignaciones desde Excel
# ==============================================================================
leer_asignaciones_xlsx <- function(ruta_xlsx, metodo,
                                   nombre_hoja = "Asignaciones_K_Optimo") {
  
  if (!file.exists(ruta_xlsx)) {
    warning(sprintf("No se encontró el archivo de %s: %s", metodo, ruta_xlsx))
    return(NULL)
  }
  
  # Verificar que la hoja existe dentro del libro
  hojas_disponibles <- getSheetNames(ruta_xlsx)
  
  if (!nombre_hoja %in% hojas_disponibles) {
    warning(sprintf("Hoja '%s' no encontrada en %s.\nHojas disponibles: %s",
                    nombre_hoja, ruta_xlsx, paste(hojas_disponibles, collapse = ", ")))
    return(NULL)
  }
  
  df <- read.xlsx(ruta_xlsx,
                  sheet     = nombre_hoja,
                  startRow  = 2,          # fila 1 = título de agregar_hoja_formateada
                  colNames  = TRUE)
  
  # Estandarizar: conservar solo Arbol + Cluster
  df$Arbol   <- as.character(df$Arbol)
  df$Cluster <- as.factor(df$Cluster)
  
  cat(sprintf("  [%s] %d árboles leídos desde %s (hoja: %s)\n",
              metodo, nrow(df), basename(ruta_xlsx), nombre_hoja))
  
  return(df[, c("Arbol", "Cluster")])
}

# ==============================================================================
# FUNCIÓN 4: Leer y unir etiquetas de clustering al dataframe de coordenadas
# ==============================================================================
#' Lee las asignaciones de K-Means, PAM y CLARA desde sus Excel respectivos
#' y las une al dataframe de coordenadas por la columna "Arbol".
#' Además de las asignaciones del k óptimo, lee también hojas de k adicionales
#' (por defecto k=10 y k=15) cuando existen.
#'
#' @param coords_df   Dataframe con coordenadas (debe tener columna "Arbol")
#' @param dir_results Directorio donde están los Excel de clustering (DIR_MINERIA)
#' @param nombre_kmeans Nombre del archivo Excel de K-Means (default: "kmeans_resultados.xlsx")
#' @param nombre_pam    Nombre del archivo Excel de PAM   (default: "pam_resultados.xlsx")
#' @param nombre_clara  Nombre del archivo Excel de CLARA (default: "clara_resultados.xlsx")
#' @param k_extra       Vector de k adicionales a leer (default: ninguno)
#' @return Lista con tres elementos:
#'         $coords_df : dataframe enriquecido con columnas Cluster_KMeans, Cluster_PAM, Cluster_CLARA
#'                      y columnas adicionales como Cluster_KMeans_K10, Cluster_CLARA_K15, etc.
#'         $k_optimos : named vector con el k usado por cada método (para subtítulos de gráficos)
#'         $k_extra   : vector de k adicionales efectivamente leídos

unir_etiquetas_clustering <- function(coords_df,
                                      dir_results,
                                      nombre_kmeans = "kmeans_resultados.xlsx",
                                      nombre_pam    = "pam_resultados.xlsx",
                                      nombre_clara  = "clara_resultados.xlsx",
                                      k_extra       = c()) {
  
  cat("\n=== UNIENDO ETIQUETAS DE CLUSTERING ===\n")
  
  if (!"Arbol" %in% colnames(coords_df))
    stop("coords_df debe contener una columna llamada 'Arbol'.")
  
  archivos_metodos <- list(
    KMeans = file.path(dir_results, nombre_kmeans),
    PAM    = file.path(dir_results, nombre_pam),
    CLARA  = file.path(dir_results, nombre_clara),
    MSTKNN = file.path(dir_results, "mstknn_resultados.xlsx") # Asumiendo este nombre para base
  )
  
  # --- K ÓPTIMO ---
  kmeans_asig <- leer_asignaciones_xlsx(archivos_metodos[["KMeans"]], "K-Means")
  pam_asig    <- leer_asignaciones_xlsx(archivos_metodos[["PAM"]],    "PAM")
  clara_asig  <- leer_asignaciones_xlsx(archivos_metodos[["CLARA"]],  "CLARA")
  mstknn_asig <- leer_asignaciones_xlsx(archivos_metodos[["MSTKNN"]], "MST-kNN", nombre_hoja = "Asignaciones")
  
  if (!is.null(kmeans_asig)) {
    coords_df <- merge(coords_df, setNames(kmeans_asig, c("Arbol", "Cluster_KMeans")),
                       by = "Arbol", all.x = TRUE)
  }
  if (!is.null(pam_asig)) {
    coords_df <- merge(coords_df, setNames(pam_asig, c("Arbol", "Cluster_PAM")),
                       by = "Arbol", all.x = TRUE)
  }
  if (!is.null(clara_asig)) {
    coords_df <- merge(coords_df, setNames(clara_asig, c("Arbol", "Cluster_CLARA")),
                       by = "Arbol", all.x = TRUE)
  }
  if (!is.null(mstknn_asig)) {
    coords_df <- merge(coords_df, setNames(mstknn_asig, c("Arbol", "Cluster_MST-kNN")),
                       by = "Arbol", all.x = TRUE)
  }
  
  # --- K EXTRA ---
  if (length(k_extra) > 0) {
    cat("\n--- Leyendo asignaciones para k extra:", paste(k_extra, collapse = ", "), "---\n")
    
    for (ke in k_extra) {
      nombre_hoja_extra <- paste0("Asignaciones_K_", ke)
      
      km_extra <- leer_asignaciones_xlsx(archivos_metodos[["KMeans"]], "K-Means",
                                         nombre_hoja = nombre_hoja_extra)
      if (!is.null(km_extra)) {
        coords_df <- merge(coords_df,
                           setNames(km_extra, c("Arbol", paste0("Cluster_KMeans_K", ke))),
                           by = "Arbol", all.x = TRUE)
      }
      
      pam_extra <- leer_asignaciones_xlsx(archivos_metodos[["PAM"]], "PAM",
                                          nombre_hoja = nombre_hoja_extra)
      if (!is.null(pam_extra)) {
        coords_df <- merge(coords_df,
                           setNames(pam_extra, c("Arbol", paste0("Cluster_PAM_K", ke))),
                           by = "Arbol", all.x = TRUE)
      }
      
      cl_extra <- leer_asignaciones_xlsx(archivos_metodos[["CLARA"]], "CLARA",
                                         nombre_hoja = nombre_hoja_extra)
      if (!is.null(cl_extra)) {
        coords_df <- merge(coords_df,
                           setNames(cl_extra, c("Arbol", paste0("Cluster_CLARA_K", ke))),
                           by = "Arbol", all.x = TRUE)
      }
    }
  }
  
  # --- K-MEANS SUBDIVISIÓN ITERATIVA --- (fuera del loop, se lee una sola vez)
  ruta_sub_iter_k <- file.path(dir_results, "kmeans_subdivision_iterativa.xlsx")
  if (file.exists(ruta_sub_iter_k)) {
    hojas_sub <- getSheetNames(ruta_sub_iter_k)
    if ("Asignaciones_K_Optimo" %in% hojas_sub) {
      sub_iter_df <- read.xlsx(ruta_sub_iter_k,
                               sheet    = "Asignaciones_K_Optimo",
                               startRow = 2,
                               colNames = TRUE)
      sub_iter_df$Arbol         <- as.character(sub_iter_df$Arbol)
      sub_iter_df$Cluster_Final <- as.factor(sub_iter_df$Cluster_Final)
      coords_df <- merge(coords_df,
                         setNames(sub_iter_df[, c("Arbol", "Cluster_Final")],
                                  c("Arbol", "Cluster_KMeans_Iter")),
                         by = "Arbol", all.x = TRUE)
      cat(sprintf("  [KMEANS iterativa] %d árboles leídos\n", nrow(sub_iter_df)))
    }
  }
  
  # --- CLARA SUBDIVISIÓN ITERATIVA --- (fuera del loop, se lee una sola vez)
  ruta_sub_iter_c <- file.path(dir_results, "clara_subdivision_iterativa.xlsx")
  if (file.exists(ruta_sub_iter_c)) {
    hojas_sub <- getSheetNames(ruta_sub_iter_c)
    if ("Asignaciones_K_Optimo" %in% hojas_sub) {
      sub_iter_df <- read.xlsx(ruta_sub_iter_c,
                               sheet    = "Asignaciones_K_Optimo",
                               startRow = 2,
                               colNames = TRUE)
      sub_iter_df$Arbol         <- as.character(sub_iter_df$Arbol)
      sub_iter_df$Cluster_Final <- as.factor(sub_iter_df$Cluster_Final)
      coords_df <- merge(coords_df,
                         setNames(sub_iter_df[, c("Arbol", "Cluster_Final")],
                                  c("Arbol", "Cluster_CLARA_Iter")),
                         by = "Arbol", all.x = TRUE)
      cat(sprintf("  [CLARA iterativa] %d árboles leídos\n", nrow(sub_iter_df)))
    }
  }
  
  # --- MSTKNN SUBDIVISIÓN ITERATIVA --- (fuera del loop, se lee una sola vez)
  ruta_sub_iter_m <- file.path(dir_results, "mstknn_subdivision_iterativa.xlsx")
  if (file.exists(ruta_sub_iter_m)) {
    hojas_sub <- getSheetNames(ruta_sub_iter_m)
    if ("Asignaciones_Finales" %in% hojas_sub) {
      sub_iter_df <- read.xlsx(ruta_sub_iter_m,
                               sheet    = "Asignaciones_Finales",
                               startRow = 2,
                               colNames = TRUE)
      sub_iter_df$Arbol         <- as.character(sub_iter_df$Arbol)
      sub_iter_df$Cluster_Final <- as.factor(sub_iter_df$Cluster_Final)
      coords_df <- merge(coords_df,
                         setNames(sub_iter_df[, c("Arbol", "Cluster_Final")],
                                  c("Arbol", "Cluster_MSTKNN_Iter")),
                         by = "Arbol", all.x = TRUE)
      cat(sprintf("  [MSTKNN iterativa] %d árboles leídos\n", nrow(sub_iter_df)))
    }
  }
  
  # --- k_optimos ---
  k_optimos <- c(
    KMeans      = if ("Cluster_KMeans"      %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_KMeans)))      else NA,
    PAM         = if ("Cluster_PAM"         %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_PAM)))         else NA,
    CLARA       = if ("Cluster_CLARA"       %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_CLARA)))       else NA,
    MSTKNN      = if ("Cluster_MST-kNN"     %in% colnames(coords_df))
      length(unique(na.omit(coords_df$`Cluster_MST-kNN`)))   else NA,
    CLARA_Iter  = if ("Cluster_CLARA_Iter"  %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_CLARA_Iter)))  else NA,
    KMeans_Iter = if ("Cluster_KMeans_Iter" %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_KMeans_Iter))) else NA,
    MSTKNN_Iter = if ("Cluster_MSTKNN_Iter" %in% colnames(coords_df))
      length(unique(na.omit(coords_df$Cluster_MSTKNN_Iter))) else NA
  )
  
  cat("\nColumnas del dataframe enriquecido:\n")
  print(colnames(coords_df))
  cat("Primeras filas:\n")
  print(head(coords_df, 5))
  
  return(list(coords_df = coords_df, k_optimos = k_optimos, k_extra = k_extra))
}

# ==============================================================================
# FUNCIÓN 5: Obtener uso de memoria (cross-platform: Linux/Windows)
# ==============================================================================
#' Retorna métricas de memoria en MB.
#' @return Named list: ram_r_mb, ram_sistema_mb, ram_total_mb, pct_uso
obtener_memoria_mb <- function() {
  
  # RAM usada por el proceso R (siempre disponible)
  gc_info   <- gc(verbose = FALSE, reset = FALSE)
  ram_r_mb  <- sum(gc_info[, 2]) # La columna 2 siempre es 'used (Mb)'
  
  
  # RAM del sistema operativo
  ram_sistema_mb <- NA_real_
  ram_total_mb   <- NA_real_
  
  if (.Platform$OS.type == "unix" && file.exists("/proc/meminfo")) {
    # --- Linux (servidor) ---
    meminfo <- readLines("/proc/meminfo", n = 10)
    
    total_line <- grep("^MemTotal:", meminfo, value = TRUE)
    avail_line <- grep("^MemAvailable:", meminfo, value = TRUE)
    
    if (length(total_line) > 0) {
      ram_total_mb <- as.numeric(gsub("[^0-9]", "", total_line)) / 1024
    }
    if (length(avail_line) > 0) {
      ram_libre_mb   <- as.numeric(gsub("[^0-9]", "", avail_line)) / 1024
      ram_sistema_mb <- ram_total_mb - ram_libre_mb
    }
    
  } else if (.Platform$OS.type == "windows") {
    # --- Windows (local) ---
    tryCatch({
      wmic <- system2("wmic", c("OS", "get",
                                "FreePhysicalMemory,TotalVisibleMemorySize",
                                "/value"),
                      stdout = TRUE, stderr = TRUE)
      wmic <- wmic[nchar(trimws(wmic)) > 0]
      
      free_line  <- grep("^FreePhysicalMemory=", wmic, value = TRUE)
      total_line <- grep("^TotalVisibleMemorySize=", wmic, value = TRUE)
      
      if (length(total_line) > 0) {
        ram_total_mb <- as.numeric(gsub("[^0-9]", "", total_line)) / 1024
      }
      if (length(free_line) > 0) {
        ram_libre_mb   <- as.numeric(gsub("[^0-9]", "", free_line)) / 1024
        ram_sistema_mb <- ram_total_mb - ram_libre_mb
      }
    }, error = function(e) NULL)
  }
  
  pct_uso <- if (!is.na(ram_sistema_mb) && !is.na(ram_total_mb) && ram_total_mb > 0) {
    round(ram_sistema_mb / ram_total_mb * 100, 1)
  } else {
    NA_real_
  }
  
  list(
    ram_r_mb       = round(ram_r_mb, 1),
    ram_sistema_mb = round(ram_sistema_mb, 1),
    ram_total_mb   = round(ram_total_mb, 1),
    pct_uso        = pct_uso
  )
}

# ==============================================================================
# FUNCIÓN 6: Limpiar memoria con reporte
# ==============================================================================
#' Ejecuta gc() y reporta cuánta RAM se liberó.
#' @param silencioso Si TRUE, no imprime nada en consola
#' @return Lista con ram_antes y ram_despues (en MB)
limpiar_memoria <- function(silencioso = FALSE) {
  
  antes <- obtener_memoria_mb()
  gc(verbose = FALSE, reset = TRUE)
  gc(verbose = FALSE)  # doble gc para liberar objetos de finalizer
  despues <- obtener_memoria_mb()
  
  liberado <- round(antes$ram_r_mb - despues$ram_r_mb, 1)
  
  if (!silencioso) {
    cat(sprintf("  [gc] R: %.1f MB -> %.1f MB (liberados: %.1f MB)\n",
                antes$ram_r_mb, despues$ram_r_mb, liberado))
  }
  
  invisible(list(antes = antes, despues = despues, liberado_mb = liberado))
}

# ==============================================================================
# FUNCIÓN 7: Registrar memoria en log dataframe
# ==============================================================================
#' Agrega una fila al dataframe de log de memoria.
#' @param log_df    Dataframe de log existente (o NULL para inicializar)
#' @param paso      Nombre del paso (ej. "06a — UMAP")
#' @param momento   "ANTES" o "DESPUÉS"
#' @param imprimir  Si TRUE, imprime en consola
#' @return Dataframe actualizado con la nueva fila
registrar_memoria <- function(log_df = NULL, paso, momento, imprimir = TRUE) {
  
  mem <- obtener_memoria_mb()
  
  # Top 5 objetos más pesados en el entorno global
  objetos <- ls(envir = globalenv())
  if (length(objetos) > 0) {
    tamanios <- sapply(objetos, function(x) {
      tryCatch(object.size(get(x, envir = globalenv())),
               error = function(e) 0)
    })
    top5 <- head(sort(tamanios, decreasing = TRUE), 5)
    top5_txt <- paste(
      sprintf("%s(%.0fMB)", names(top5), top5 / 1024^2),
      collapse = ", "
    )
  } else {
    top5_txt <- ""
  }
  
  nueva_fila <- data.frame(
    Timestamp      = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    Paso           = paso,
    Momento        = momento,
    RAM_R_MB       = mem$ram_r_mb,
    RAM_Sistema_MB = ifelse(is.na(mem$ram_sistema_mb), NA, mem$ram_sistema_mb),
    RAM_Total_MB   = ifelse(is.na(mem$ram_total_mb), NA, mem$ram_total_mb),
    Pct_Uso        = ifelse(is.na(mem$pct_uso), NA, mem$pct_uso),
    Objetos_Pesados = top5_txt,
    stringsAsFactors = FALSE
  )
  
  if (imprimir) {
    sistema_txt <- if (!is.na(mem$ram_sistema_mb)) {
      sprintf(" | Sistema: %.0f / %.0f MB (%.1f%%)",
              mem$ram_sistema_mb, mem$ram_total_mb, mem$pct_uso)
    } else {
      ""
    }
    cat(sprintf("  [RAM] %-8s | R: %7.1f MB%s\n",
                momento, mem$ram_r_mb, sistema_txt))
  }
  
  if (is.null(log_df)) {
    return(nueva_fila)
  }
  rbind(log_df, nueva_fila)
}

# ==============================================================================
# FUNCIÓN 8: Clústeres MST-kNN con enriquecimiento funcional (para destacar)
# ==============================================================================
#' Devuelve los identificadores de los clústeres que obtuvieron términos GO
#' significativos, leídos desde el Excel del script 09. Si el Excel aún no
#' existe (p. ej. primera ejecución del pipeline antes de 09_enriquecimiento.R),
#' devuelve character(0) para que las proyecciones destaquen los top N clústeres
#' por tamaño en su lugar.
#'
#' @param dir_results       Directorio del Excel de enriquecimiento (DIR_EVALUACION)
#' @param nombre_bdd        Nombre de la base de datos (NOMBRE_BDD)
#' @param algoritmo_archivo Sufijo del Excel de enriquecimiento ("mstknn")
#' @param columna_conteo    Columna de la hoja Resumen para filtrar/ordenar:
#'                          "N_Terminos_Sig" (GO general) o "N_GO_BP" (solo GO:BP)
#' @param max_n             Máximo de clústeres a destacar (por defecto 10)
#' @return Vector character con los IDs de clúster a destacar (o character(0))

obtener_clusters_destacados <- function(dir_results, nombre_bdd,
                                        algoritmo_archivo = "mstknn",
                                        columna_conteo    = "N_Terminos_Sig",
                                        max_n             = 10) {
  
  ruta <- file.path(dir_results, paste0("enrichment_funcional_", algoritmo_archivo,
                                        "_", nombre_bdd, ".xlsx"))
  destacados <- character(0)
  
  if (file.exists(ruta) && "Resumen" %in% openxlsx::getSheetNames(ruta)) {
    resumen <- openxlsx::read.xlsx(ruta, sheet = "Resumen",
                                   startRow = 2, colNames = TRUE)
    if (all(c("Cluster", columna_conteo) %in% colnames(resumen))) {
      conteo     <- suppressWarnings(as.numeric(resumen[[columna_conteo]]))
      validos    <- !is.na(conteo) & conteo > 0
      resumen    <- resumen[validos, , drop = FALSE]
      conteo     <- conteo[validos]
      resumen    <- resumen[order(-conteo), , drop = FALSE]
      destacados <- as.character(resumen$Cluster)
      cat(sprintf("[destacados:%s] %d clústeres significativos leídos desde %s\n",
                  columna_conteo, length(destacados), basename(ruta)))
    }
  } else {
    cat(sprintf("[destacados:%s] Aún no existe %s (enriquecimiento pendiente).\n",
                columna_conteo, basename(ruta)))
    return(character(0))
  }
  
  if (length(destacados) > max_n) {
    cat(sprintf("[destacados:%s] Se grafican los %d clústeres con más términos (de %d).\n",
                columna_conteo, max_n, length(destacados)))
    destacados <- destacados[seq_len(max_n)]
  }
  
  if (length(destacados) > 0) {
    cat(sprintf("[destacados:%s] Clústeres: %s\n",
                columna_conteo, paste(destacados, collapse = ", ")))
  }
  destacados
}

# ==============================================================================
# FUNCIÓN 9: Gráfico de proyección con clústeres destacados (resto en gris)
# ==============================================================================
#' Con cientos de clústeres, una paleta de un color por clúster no es legible.
#' Esta función colorea solo los clústeres indicados y deja el resto en gris,
#' dibujando los destacados encima para que no queden ocultos.
#'
#' @param df          Dataframe con coordenadas y etiquetas
#' @param col_x,col_y Nombres de las columnas de coordenadas
#' @param col_cluster Columna con la etiqueta de clúster
#' @param destacados  Vector de IDs de clúster a colorear
#' @param titulo,subtitulo,lab_x,lab_y Textos del gráfico
#' @param base_size   Tamaño base de fuente (13 = legible en diapositiva)
#' @return Objeto ggplot o NULL si no hay coincidencias

PALETA_DESTACADOS <- c("#1F77B4", "#D62728", "#2CA02C", "#9467BD", "#FF7F0E",
                       "#8C564B", "#E377C2", "#17BECF", "#BCBD22", "#393B79",
                       "#AD494A", "#006D2C")

graficar_clusters_destacados <- function(df, col_x, col_y, col_cluster, destacados,
                                         titulo, subtitulo = NULL,
                                         lab_x = col_x, lab_y = col_y,
                                         base_size = 13) {
  
  if (!col_cluster %in% colnames(df)) {
    warning(sprintf("Columna '%s' no encontrada. Saltando gráfico destacado.", col_cluster))
    return(NULL)
  }
  
  etiqueta  <- as.character(df[[col_cluster]])
  presentes <- destacados[destacados %in% etiqueta]
  
  if (length(presentes) == 0) {
    warning(sprintf(paste0("Ninguno de los clústeres destacados (%s) aparece en '%s'. ",
                           "Revisa que los IDs coincidan con las etiquetas."),
                    paste(destacados, collapse = ", "), col_cluster))
    return(NULL)
  }
  if (length(presentes) < length(destacados)) {
    cat(sprintf("[destacados] Aviso: no se encontraron en '%s': %s\n", col_cluster,
                paste(setdiff(destacados, presentes), collapse = ", ")))
  }
  
  presentes  <- presentes[seq_len(min(length(presentes), length(PALETA_DESTACADOS)))]
  etq_otros  <- "Otros clústeres"
  niveles    <- c(paste("Clúster", presentes), etq_otros)
  df$Grupo   <- factor(ifelse(etiqueta %in% presentes,
                              paste("Clúster", etiqueta), etq_otros),
                       levels = niveles)
  colores    <- c(setNames(PALETA_DESTACADOS[seq_along(presentes)],
                           paste("Clúster", presentes)),
                  setNames("grey85", etq_otros))
  
  df_otros <- df[df$Grupo == etq_otros, ]
  df_dest  <- df[df$Grupo != etq_otros, ]
  n_total  <- length(unique(na.omit(etiqueta)))
  
  if (is.null(subtitulo)) {
    subtitulo <- sprintf("En color: %d clústeres con enriquecimiento GO (%d árboles)  |  %d clústeres en total",
                         length(presentes), nrow(df_dest), n_total)
  }
  
  ggplot2::ggplot(mapping = ggplot2::aes(x = .data[[col_x]], y = .data[[col_y]],
                                         color = Grupo)) +
    ggplot2::geom_point(data = df_otros, size = 0.6, alpha = 0.5) +
    ggplot2::geom_point(data = df_dest,  size = 1.4, alpha = 0.9) +
    ggplot2::scale_color_manual(values = colores, name = NULL, drop = FALSE) +
    ggplot2::labs(title = titulo, subtitle = subtitulo, x = lab_x, y = lab_y) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold"),
      plot.subtitle   = ggplot2::element_text(color = "gray40", size = base_size - 3),
      legend.position = "bottom",
      legend.text     = ggplot2::element_text(size = base_size - 3)
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(
      override.aes = list(size = 3.5, alpha = 1), nrow = 2))
}

# ==============================================================================
# FUNCIÓN 10: Gráfico simple de una partición con pocos clústeres (ej. K-Means)
# ==============================================================================
graficar_particion_simple <- function(df, col_x, col_y, col_cluster,
                                      titulo, subtitulo = NULL,
                                      lab_x = col_x, lab_y = col_y,
                                      base_size = 13) {
  
  if (!col_cluster %in% colnames(df)) {
    warning(sprintf("Columna '%s' no encontrada. Saltando gráfico.", col_cluster))
    return(NULL)
  }
  
  df$Grupo <- factor(df[[col_cluster]])
  niveles  <- levels(df$Grupo)
  paleta   <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
                "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62")
  if (length(niveles) > length(paleta)) paleta <- hcl.colors(length(niveles), "Dynamic")
  
  ggplot2::ggplot(df, ggplot2::aes(x = .data[[col_x]], y = .data[[col_y]], color = Grupo)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.6) +
    ggplot2::scale_color_manual(values = setNames(paleta[seq_along(niveles)], niveles),
                                name = "Clúster", na.value = "grey80") +
    ggplot2::labs(title = titulo, subtitle = subtitulo, x = lab_x, y = lab_y) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold"),
      plot.subtitle   = ggplot2::element_text(color = "gray40", size = base_size - 3),
      legend.position = "bottom",
      legend.text     = ggplot2::element_text(size = base_size - 3)
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(
      override.aes = list(size = 3.5, alpha = 1), nrow = 2))
}

# ==============================================================================
# FUNCIÓN 11: Figuras para la defensa (MST-kNN destacado + comparativo K-Means)
# ==============================================================================
#' Genera y guarda figuras destacadas para una proyección (PCA, UMAP o t-SNE):
#'   1) <prefijo>_mstknn_top10_tamano_<BDD>.png
#'      Top N clústeres más grandes por tamaño en color y el resto en gris
#'      (misma lógica que 07_iterar_mstknn.R; útil antes del enriquecimiento).
#'   2) Si ya existen resultados de enriquecimiento (script 09):
#'      a) <prefijo>_mstknn_destacados_<BDD>.png
#'         Clústeres con términos GO significativos (todas las ontologías).
#'      b) <prefijo>_mstknn_destacados_GOBP_<BDD>.png
#'         Clústeres con términos GO:BP específicamente.
#'   3) <prefijo>_comparativo_kmeans_mstknn_<BDD>.png
#'      Panel doble: K-Means (k óptimo) | MST-kNN destacado.
#' Se ejecuta siempre, independiente de ALGORITMO_DOWNSTREAM.
#' Las figuras 1 y 3 se guardan en `dir_results` (Minería de datos) y las 2a y
#' 2b, que dependen del enriquecimiento, en `dir_evaluacion` (Evaluación).

generar_figuras_destacadas <- function(df, col_x, col_y, lab_x, lab_y,
                                       nombre_proyeccion, prefijo,
                                       dir_results, nombre_bdd,
                                       dir_evaluacion  = dir_results,
                                       destacados      = NULL,
                                       destacados_gobp = NULL,
                                       top_n_tamano    = 10,
                                       nota            = NULL) {
  
  cat(sprintf("\n=== FIGURAS DESTACADAS — %s ===\n", nombre_proyeccion))
  
  if (!"Cluster_MSTKNN_Iter" %in% colnames(df)) {
    cat("Columna 'Cluster_MSTKNN_Iter' no encontrada. Saltando figuras destacadas.\n")
    return(invisible(NULL))
  }
  
  # 1) Top N clústeres por tamaño (como en 07_iterar_mstknn.R: N en color, resto gris)
  etq_all   <- as.character(df$Cluster_MSTKNN_Iter)
  tam_clu   <- sort(table(etq_all[!is.na(etq_all)]), decreasing = TRUE)
  top_tam   <- head(tam_clu, top_n_tamano)
  ids_tam   <- names(top_tam)
  n_tot_clu <- length(tam_clu)
  
  p_tam <- NULL
  if (length(ids_tam) > 0) {
    sub_tam <- sprintf("En color: top %d clústeres por tamaño (%d árboles)  |  %d clústeres en total",
                       length(ids_tam), sum(as.integer(top_tam)), n_tot_clu)
    p_tam <- graficar_clusters_destacados(
      df          = df,
      col_x       = col_x,
      col_y       = col_y,
      col_cluster = "Cluster_MSTKNN_Iter",
      destacados  = ids_tam,
      titulo      = paste0("MST-kNN iterativo — ", nombre_proyeccion),
      subtitulo   = sub_tam,
      lab_x       = lab_x,
      lab_y       = lab_y
    )
    if (!is.null(p_tam)) {
      ruta_tam <- file.path(dir_results,
                            paste0(prefijo, "_mstknn_top", top_n_tamano,
                                   "_tamano_", nombre_bdd, ".png"))
      ggplot2::ggsave(ruta_tam, plot = p_tam + ggplot2::labs(caption = nota),
                      width = 9, height = 7.5, dpi = 300, bg = "white")
      cat("Figura (top por tamaño) guardada:", ruta_tam, "\n")
    }
  }
  
  # 2a) Clústeres con enriquecimiento GO general (si 09_enriquecimiento.R ya corrió)
  p_dest <- NULL
  if (!is.null(destacados) && length(destacados) > 0) {
    p_dest <- graficar_clusters_destacados(
      df          = df,
      col_x       = col_x,
      col_y       = col_y,
      col_cluster = "Cluster_MSTKNN_Iter",
      destacados  = destacados,
      titulo      = paste0("MST-kNN iterativo — ", nombre_proyeccion),
      lab_x       = lab_x,
      lab_y       = lab_y
    )
    if (!is.null(p_dest)) {
      ruta_dest <- file.path(dir_evaluacion,
                             paste0(prefijo, "_mstknn_destacados_", nombre_bdd, ".png"))
      ggplot2::ggsave(ruta_dest, plot = p_dest + ggplot2::labs(caption = nota),
                      width = 9, height = 7.5, dpi = 300, bg = "white")
      cat("Figura (enriquecimiento GO general) guardada:", ruta_dest, "\n")
    }
  }
  
  # 2b) Clústeres con enriquecimiento GO:BP específicamente
  p_gobp <- NULL
  if (!is.null(destacados_gobp) && length(destacados_gobp) > 0) {
    n_arb_bp <- sum(etq_all %in% destacados_gobp, na.rm = TRUE)
    sub_bp   <- sprintf("En color: %d clústeres con enriquecimiento GO:BP (%d árboles)  |  %d clústeres en total",
                        length(destacados_gobp), n_arb_bp, n_tot_clu)
    p_gobp <- graficar_clusters_destacados(
      df          = df,
      col_x       = col_x,
      col_y       = col_y,
      col_cluster = "Cluster_MSTKNN_Iter",
      destacados  = destacados_gobp,
      titulo      = paste0("MST-kNN iterativo (GO:BP) — ", nombre_proyeccion),
      subtitulo   = sub_bp,
      lab_x       = lab_x,
      lab_y       = lab_y
    )
    if (!is.null(p_gobp)) {
      ruta_gobp <- file.path(dir_evaluacion,
                             paste0(prefijo, "_mstknn_destacados_GOBP_", nombre_bdd, ".png"))
      ggplot2::ggsave(ruta_gobp, plot = p_gobp + ggplot2::labs(caption = nota),
                      width = 9, height = 7.5, dpi = 300, bg = "white")
      cat("Figura (enriquecimiento GO:BP) guardada:", ruta_gobp, "\n")
    }
  }
  
  # 3) Panel comparativo K-Means vs MST-kNN (usa GO general si existe, sino top por tamaño)
  p_panel_mst <- if (!is.null(p_dest)) p_dest else p_tam
  if (!is.null(p_panel_mst) && "Cluster_KMeans" %in% colnames(df)) {
    k_km <- length(unique(na.omit(df$Cluster_KMeans)))
    p_km <- graficar_particion_simple(
      df          = df,
      col_x       = col_x,
      col_y       = col_y,
      col_cluster = "Cluster_KMeans",
      titulo      = paste0("K-Means — ", nombre_proyeccion),
      subtitulo   = sprintf("k = %d (k óptimo por Silhouette)  |  n = %d árboles",
                            k_km, nrow(df)),
      lab_x       = lab_x,
      lab_y       = lab_y
    )
    p_comp <- patchwork::wrap_plots(p_km, p_panel_mst, ncol = 2) +
      patchwork::plot_annotation(caption = nota)
    ruta_comp <- file.path(dir_results,
                           paste0(prefijo, "_comparativo_kmeans_mstknn_", nombre_bdd, ".png"))
    ggplot2::ggsave(ruta_comp, plot = p_comp, width = 15, height = 7.5, dpi = 300, bg = "white")
    cat("Figura comparativa guardada:", ruta_comp, "\n")
  } else if (!"Cluster_KMeans" %in% colnames(df)) {
    cat("Columna 'Cluster_KMeans' no encontrada. Se omite el panel comparativo.\n")
  }
  
  invisible(list(tamano = p_tam, destacado = p_dest, gobp = p_gobp))
}

# ==============================================================================
# FUNCIÓN 12: Resolución única de algoritmo y columna de clúster (hallazgo C6)
# ==============================================================================
#' Todos los scripts downstream (08, 09, 12, 18, ...) deben obtener el algoritmo
#' y la columna de clúster desde aquí, para que el valor por defecto sea el
#' mismo dentro y fuera del pipeline y para que una columna ausente detenga
#' la ejecución en vez de sustituirse en silencio por otra.
#'
#' PAM no tiene script de subdivisión iterativa (07_iterar_pam.R no existe),
#' por lo que no es una opción válida de downstream.

COLUMNAS_CLUSTER <- c("MST-kNN" = "Cluster_MSTKNN_Iter",
                      "K-Means" = "Cluster_KMeans_Iter",
                      "CLARA"   = "Cluster_CLARA_Iter")

ALGORITMO_POR_DEFECTO <- "MST-kNN"

resolver_algoritmo <- function() {
  alg <- if (exists("ALGORITMO_DOWNSTREAM", envir = globalenv())) {
    get("ALGORITMO_DOWNSTREAM", envir = globalenv())
  } else {
    "AUTO"
  }

  if (toupper(alg) == "AUTO") {
    cat(sprintf(paste0("[algoritmo] ALGORITMO_DOWNSTREAM no está resuelto ",
                       "(ejecución fuera del pipeline). Se usa '%s'.\n"),
                ALGORITMO_POR_DEFECTO))
    alg <- ALGORITMO_POR_DEFECTO
  }

  if (!alg %in% names(COLUMNAS_CLUSTER)) {
    stop(sprintf("Algoritmo de downstream no soportado: '%s'. Opciones: %s",
                 alg, paste(names(COLUMNAS_CLUSTER), collapse = ", ")))
  }
  alg
}

resolver_columna_cluster <- function(columnas_disponibles,
                                     algoritmo = resolver_algoritmo()) {
  col <- COLUMNAS_CLUSTER[[algoritmo]]
  if (!col %in% columnas_disponibles) {
    stop(sprintf(paste0("La columna '%s' (algoritmo %s) no existe en la tabla de genes. ",
                        "Columnas de clúster disponibles: %s. ",
                        "Ejecuta primero los pasos 07 y 08 para ese algoritmo."),
                 col, algoritmo,
                 paste(grep("^Cluster_", columnas_disponibles, value = TRUE),
                       collapse = ", ")))
  }
  cat(sprintf("[algoritmo] %s -> columna %s\n", algoritmo, col))
  col
}

# ==============================================================================
# FUNCIÓN 13: Enriquecimiento funcional común (hallazgos C1, C2, C3, C5)
# ==============================================================================
#' Parámetros ÚNICOS del enriquecimiento. Los scripts 09 (resultado reportado),
#' 12 (modelo nulo) y 15 (control) deben usar esta misma lista: si el nulo se
#' calcula con filtros distintos a los del resultado real, la comparación no
#' es válida.

PARAMS_ENRIQUECIMIENTO <- list(
  organismo         = if (exists("TAXON_GPROFILER")) TAXON_GPROFILER else "hsapiens",
  fuentes           = c("GO:BP", "GO:MF", "GO:CC"),
  metodo_correccion = "fdr",   # Benjamini-Hochberg dentro de cada consulta
  umbral_fdr        = 0.05,
  min_interseccion  = 3,       # mínimo de genes del clúster en el término
  min_genes_cluster = 15       # mínimo de genes con símbolo para analizar un clúster
)

#' Versión de la base de g:Profiler. Se registra en cada corrida y forma parte
#' de la clave del caché: si g:Profiler actualiza sus anotaciones, los términos
#' pueden cambiar sin que cambie el código.
obtener_version_gprofiler <- function(organismo = PARAMS_ENRIQUECIMIENTO$organismo) {
  tryCatch({
    info <- gprofiler2::get_version_info(organism = organismo)
    v    <- info$gprofiler_version
    if (is.null(v) || length(v) == 0) "desconocida" else as.character(v)[1]
  }, error = function(e) "desconocida")
}

#' Listas de genes por clúster, con el mismo criterio de inclusión para el
#' resultado real y para las permutaciones del modelo nulo.
#' @return Lista nombrada (id de clúster -> vector de símbolos) solo con los
#'         clústeres que tienen al menos `min_genes` símbolos válidos.
construir_listas_cluster <- function(simbolos, clusters,
                                     min_genes = PARAMS_ENRIQUECIMIENTO$min_genes_cluster) {
  simbolos <- as.character(simbolos)
  ok       <- !is.na(clusters) & !is.na(simbolos) & simbolos != ""
  listas   <- split(simbolos[ok], as.character(clusters[ok]))
  listas[vapply(listas, length, integer(1)) >= min_genes]
}

#' Consulta a g:Profiler con reintentos.
#'
#' Diferencia clave con la versión anterior: un error de red o de la API NO se
#' convierte en "0 términos". Se reintenta con espera creciente y, si sigue
#' fallando, la función se detiene con error. "Sin términos significativos"
#' (gost devuelve NULL) sí es un resultado válido y se devuelve como tabla vacía.
#'
#' @param query    Vector de símbolos (una consulta) o lista nombrada (varias).
#' @param universo Vector de símbolos usado como fondo (custom_bg).
#' @return data.frame con las columnas de gost()$result, ya filtrado por
#'         `min_interseccion`. Cero filas si no hay términos.
consultar_gost <- function(query, universo,
                           params       = PARAMS_ENRIQUECIMIENTO,
                           evcodes      = FALSE,
                           max_intentos = 5,
                           espera_base  = 10) {

  respuesta <- NULL

  # Límite de espera por petición HTTP. gprofiler2 usa RCurl sin timeout, por lo
  # que una conexión que no responde deja el script detenido indefinidamente.
  # Va dentro de la función para que también aplique en los procesos en paralelo.
  opciones_previas <- options(RCurlOptions = list(connecttimeout = 30, timeout = 300))
  on.exit(options(opciones_previas), add = TRUE)

  for (intento in seq_len(max_intentos)) {
    respuesta <- tryCatch(
      list(ok = TRUE,
           valor = gprofiler2::gost(
             query                       = query,
             organism                    = params$organismo,
             sources                     = params$fuentes,
             correction_method           = params$metodo_correccion,
             user_threshold              = params$umbral_fdr,
             significant                 = TRUE,
             measure_underrepresentation = FALSE,
             evcodes                     = evcodes,
             custom_bg                   = universo
           )),
      error = function(e) list(ok = FALSE, mensaje = conditionMessage(e))
    )

    if (respuesta$ok) break

    cat(sprintf("    [gost] intento %d/%d falló: %s\n",
                intento, max_intentos, respuesta$mensaje))
    if (intento < max_intentos) Sys.sleep(espera_base * intento)
  }

  if (!respuesta$ok) {
    stop(sprintf("g:Profiler no respondió tras %d intentos. Último error: %s",
                 max_intentos, respuesta$mensaje))
  }

  res <- respuesta$valor
  if (is.null(res) || is.null(res$result) || nrow(res$result) == 0) {
    return(data.frame())
  }

  df <- res$result
  df <- df[df$intersection_size >= params$min_interseccion, , drop = FALSE]
  rownames(df) <- NULL
  df
}

#' Comprueba que un resultado de enriquecimiento corresponde a la lista de
#' genes con la que se va a asociar. Detecta el fallo que produjo los 762
#' términos falsos del control (consulta de 169 genes pegada a un clúster de 285).
validar_resultado_enriquecimiento <- function(res, n_genes, etiqueta = "") {
  if (!is.data.frame(res)) {
    stop(sprintf("Resultado de enriquecimiento inválido (%s): no es una tabla.", etiqueta))
  }
  if (nrow(res) > 0 && "query_size" %in% colnames(res) &&
      any(res$query_size > n_genes)) {
    stop(sprintf(paste0("Inconsistencia en %s: query_size = %d pero la lista tiene %d genes. ",
                        "El resultado no corresponde a esta lista de genes."),
                 etiqueta, max(res$query_size), n_genes))
  }
  invisible(TRUE)
}

#' Enriquecimiento de UNA lista de genes con caché direccionado por contenido.
#'
#' El nombre del archivo de caché es un hash de: los genes de la lista, el
#' universo de fondo, los parámetros y la versión de g:Profiler. Ya no depende
#' del número de clúster, así que un cambio en la partición nunca puede
#' reutilizar el resultado de otra agrupación.
#'
#' @return data.frame (cero filas si no hay términos) con atributo "origen"
#'         = "cache" o "api".
enriquecer_con_cache <- function(genes, universo, dir_cache,
                                 params     = PARAMS_ENRIQUECIMIENTO,
                                 version_gp = "desconocida",
                                 evcodes    = TRUE,
                                 etiqueta   = "") {

  genes <- as.character(genes)
  genes <- genes[!is.na(genes) & genes != ""]
  n_genes <- length(unique(genes))

  if (!dir.exists(dir_cache)) dir.create(dir_cache, recursive = TRUE)

  clave <- digest::digest(list(
    genes    = sort(unique(genes)),
    universo = digest::digest(sort(unique(as.character(universo)))),
    params   = params,
    version  = version_gp,
    evcodes  = evcodes
  ))
  ruta <- file.path(dir_cache, paste0("enrich_", clave, ".rds"))

  if (file.exists(ruta)) {
    res    <- readRDS(ruta)$resultado
    origen <- "cache"
  } else {
    res <- consultar_gost(genes, universo, params = params, evcodes = evcodes)
    saveRDS(list(resultado  = res,
                 n_genes    = n_genes,
                 params     = params,
                 version_gp = version_gp,
                 etiqueta   = etiqueta,
                 fecha      = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
            ruta)
    origen <- "api"
    Sys.sleep(0.3)  # pausa para no saturar la API
  }

  validar_resultado_enriquecimiento(res, n_genes, etiqueta)
  attr(res, "origen") <- origen
  res
}

#' Registro del entorno de ejecución (hallazgo I1): versión de R, paquetes
#' cargados y versión de g:Profiler. Se guarda un archivo por corrida.
registrar_entorno <- function(dir_results, etiqueta = "pipeline") {
  marca <- format(Sys.time(), "%Y%m%d_%H%M%S")
  ruta  <- file.path(dir_results, paste0("entorno_", etiqueta, "_", marca, ".txt"))

  version_gp <- if (requireNamespace("gprofiler2", quietly = TRUE)) {
    obtener_version_gprofiler()
  } else {
    "gprofiler2 no instalado"
  }

  lineas <- c(
    paste("Fecha            :", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("Version g:Profiler:", version_gp),
    "",
    "--- sessionInfo() ---",
    capture.output(print(sessionInfo()))
  )
  writeLines(lineas, ruta)
  cat("  Entorno registrado en:", ruta, "\n")
  invisible(ruta)
}

# ==============================================================================
# FUNCIÓN 14: Injerto por especie ancla (hallazgo I3)
# ==============================================================================
#' Definición ÚNICA del injerto. Antes estaba copiada en los scripts 03, 13 y
#' 16; ahora los tres llaman a esta función, de modo que el pipeline, la prueba
#' de escalabilidad y el análisis de sensibilidad injertan exactamente igual.
#'
#' Procedimiento: se toma como ancla la primera especie común entre el árbol
#' de referencia (tree1, el medoide) y el árbol del gen (tree2); se eliminan
#' del medoide las demás especies comunes y el árbol del gen completo se une
#' en la posición del ancla.
#'
#' @return list(arbol, n_comunes, ancla, error); arbol = NULL si falla.
unir_por_ancla <- function(tree1, tree2) {
  especies_comunes <- intersect(tree1$tip.label, tree2$tip.label)
  if (length(especies_comunes) < 2) {
    return(list(arbol = NULL,
                n_comunes = length(especies_comunes),
                ancla = NA,
                error = "Menos de 2 especies comunes"))
  }
  especie_ancla <- especies_comunes[1]
  otras_comunes <- especies_comunes[especies_comunes != especie_ancla]
  tree1_preparado <- ape::drop.tip(tree1, otras_comunes)
  posicion_final  <- which(tree1_preparado$tip.label == especie_ancla)
  arbol_final <- tryCatch({
    resultado <- ape::bind.tree(tree1_preparado, tree2, where = posicion_final)
    ape::collapse.singles(resultado)
  }, error = function(e) {
    return(NULL)
  })
  return(list(
    arbol     = arbol_final,
    n_comunes = length(especies_comunes),
    ancla     = especie_ancla,
    error     = ifelse(is.null(arbol_final), "Error en bind.tree", NA)
  ))
}

# ==============================================================================
# FUNCIÓN 15: Subdivisión iterativa con PAM (hallazgos I3, M6, M7)
# ==============================================================================
#' Parámetros ÚNICOS de la subdivisión. Los usan el pipeline (07), el control
#' de 324 árboles (15, 17) y el análisis de sensibilidad (16).
#'
#' delta_sil = -999 significa que el criterio de Silhouette está DESACTIVADO:
#' todo clúster mayor que tamano_max se divide en dos con PAM, sin exigir
#' ganancia de Silhouette. El proceso termina cuando no quedan clústeres
#' grandes o cuando se alcanza max_iteraciones.
PARAMS_SUBDIVISION <- list(
  tamano_max      = 200,    # clústeres con más árboles se intentan dividir
  tamano_min_duro = 15,     # clústeres con menos árboles no se subdividen
  delta_sil       = -999,   # umbral de Silhouette para aceptar un corte (-999 = desactivado)
  k_subdivision   = 2,      # cortes binarios
  max_iteraciones = 30,     # tope de iteraciones
  seed            = 2
)

#' Divide un conjunto de árboles en k grupos con PAM sobre su submatriz de
#' distancias. Devuelve list(asig, sil_avg, razon); sil_avg = NA si no se pudo.
subdividir_con_pam <- function(ids_arboles, matriz_completa,
                               k = 2, seed = 2, min_n = 3) {

  n <- length(ids_arboles)

  if (n < max(k + 1, min_n)) {
    return(list(asig = setNames(rep(1L, n), ids_arboles), sil_avg = NA,
                razon = "n_insuficiente"))
  }

  ids_validos <- ids_arboles[ids_arboles %in% rownames(matriz_completa)]
  if (length(ids_validos) < k + 1) {
    return(list(asig = setNames(rep(1L, n), ids_arboles), sil_avg = NA,
                razon = "ids_no_en_matriz"))
  }

  submatriz <- matriz_completa[ids_validos, ids_validos]
  dist_sub  <- as.dist(submatriz)

  set.seed(seed)
  pam_res <- tryCatch(
    cluster::pam(dist_sub, k = k, diss = TRUE),
    error = function(e) {
      cat(sprintf("    ERROR pam: %s\n", e$message))
      NULL
    }
  )

  if (is.null(pam_res)) {
    return(list(asig = setNames(rep(1L, n), ids_arboles), sil_avg = NA,
                razon = "pam_error"))
  }

  sil_obj <- cluster::silhouette(pam_res$clustering, dist_sub)
  sil_avg <- mean(sil_obj[, 3])

  list(
    asig    = setNames(as.integer(pam_res$clustering), ids_validos),
    sil_avg = round(sil_avg, 4),
    razon   = "ok"
  )
}

#' Bucle de subdivisión iterativa. Es el mismo bucle que tenía el script 07,
#' convertido en función para que 15, 16 y 17 apliquen el procedimiento idéntico.
#'
#' @param estado_inicial  Vector entero con nombres (árbol -> clúster inicial).
#' @param matriz_completa Matriz de distancias con nombres de fila y columna.
#' @param params          Lista con la forma de PARAMS_SUBDIVISION.
#' @return list(estado, log_subdivisiones, clusters_rechazados, iteraciones,
#'              tope_alcanzado). `estado` conserva los identificadores de
#'         trabajo; usar renumerar_clusters() para obtener 1..K.
subdividir_iterativo <- function(estado_inicial, matriz_completa,
                                 params = PARAMS_SUBDIVISION, verbose = TRUE) {

  decir <- function(...) if (verbose) cat(sprintf(...))

  estado_actual       <- estado_inicial
  log_subdivisiones   <- data.frame()
  clusters_rechazados <- data.frame()
  iteracion           <- 0L
  tope_alcanzado      <- FALSE
  # Un clúster rechazado conserva su identificador y sus árboles, y PAM con la
  # misma semilla daría el mismo corte: no se vuelve a evaluar. Con
  # delta_sil = -999 (pipeline) no hay rechazos y el resultado no cambia.
  ids_rechazados      <- integer(0)

  repeat {
    iteracion <- iteracion + 1L

    if (iteracion > params$max_iteraciones) {
      decir("AVISO: Se alcanzó el límite de %d iteraciones.\n", params$max_iteraciones)
      tope_alcanzado <- TRUE
      break
    }

    tamanos_actuales <- table(estado_actual)
    clusters_grandes <- as.integer(names(tamanos_actuales[
      tamanos_actuales > params$tamano_max & tamanos_actuales >= params$tamano_min_duro
    ]))
    clusters_grandes <- setdiff(clusters_grandes, ids_rechazados)

    if (length(clusters_grandes) == 0) {
      decir("Iteración %d: no quedan clusters por encima de TAMANO_MAX = %d que se puedan dividir. Finalizado.\n",
            iteracion, params$tamano_max)
      break
    }

    decir("--- Iteración %d: %d cluster(s) candidatos a subdividir ---\n",
          iteracion, length(clusters_grandes))

    proximo_id   <- max(estado_actual) + 1L
    nuevo_estado <- estado_actual
    hubo_cambio  <- FALSE

    for (cid in clusters_grandes) {
      arboles_cid <- names(estado_actual[estado_actual == cid])
      n_cid       <- length(arboles_cid)

      decir("  Cluster %d (n=%d):\n", cid, n_cid)

      resultado_sub <- subdividir_con_pam(
        ids_arboles     = arboles_cid,
        matriz_completa = matriz_completa,
        k               = params$k_subdivision,
        seed            = params$seed,
        min_n           = params$tamano_min_duro
      )

      if (is.na(resultado_sub$sil_avg) || resultado_sub$razon != "ok") {
        decir("    -> No subdividible (%s). Conservando.\n", resultado_sub$razon)
        clusters_rechazados <- rbind(clusters_rechazados, data.frame(
          Iteracion      = iteracion,
          Cluster        = cid,
          N              = n_cid,
          Sil_Propuesta  = NA,
          Decision       = resultado_sub$razon
        ))
        ids_rechazados <- c(ids_rechazados, cid)
        next
      }

      sil_propuesta <- resultado_sub$sil_avg

      if (sil_propuesta < params$delta_sil) {
        decir("    -> Silhouette del corte = %.4f < umbral %.3f. Conservando.\n",
              sil_propuesta, params$delta_sil)
        clusters_rechazados <- rbind(clusters_rechazados, data.frame(
          Iteracion      = iteracion,
          Cluster        = cid,
          N              = n_cid,
          Sil_Propuesta  = sil_propuesta,
          Decision       = "sil_insuficiente"
        ))
        ids_rechazados <- c(ids_rechazados, cid)
        next
      }

      decir("    -> Corte aplicado (Silhouette del corte = %.4f).\n", sil_propuesta)

      asig_nueva <- resultado_sub$asig
      sub_ids    <- sort(unique(asig_nueva))

      mapa_ids <- setNames(
        c(cid, seq(proximo_id, proximo_id + length(sub_ids) - 2L)),
        sub_ids
      )
      asig_reetiquetada <- mapa_ids[as.character(asig_nueva)]

      tamanos_nuevos <- table(asig_reetiquetada)
      decir("    -> %d sub-clusters: %s\n",
            length(tamanos_nuevos),
            paste(paste0("n=", sort(as.integer(tamanos_nuevos), decreasing = TRUE)),
                  collapse = ", "))

      ids_validos_cid <- names(asig_nueva)
      nuevo_estado[ids_validos_cid] <- asig_reetiquetada
      proximo_id  <- proximo_id + length(sub_ids) - 1L
      hubo_cambio <- TRUE

      log_subdivisiones <- rbind(log_subdivisiones, data.frame(
        Iteracion           = iteracion,
        Cluster_Original    = cid,
        N_Original          = n_cid,
        Sil_Sub             = round(sil_propuesta, 4),
        N_SubClusters       = length(tamanos_nuevos),
        Tamanos_SubClusters = paste(sort(as.integer(tamanos_nuevos), decreasing = TRUE),
                                    collapse = " | ")
      ))
    }

    estado_actual <- nuevo_estado

    if (!hubo_cambio) {
      decir("Iteración %d: ningún cluster se subdividió. Finalizando.\n", iteracion)
      break
    }
  }

  list(estado              = estado_actual,
       log_subdivisiones   = log_subdivisiones,
       clusters_rechazados = clusters_rechazados,
       iteraciones         = iteracion - 1L,
       tope_alcanzado      = tope_alcanzado)
}

#' Reetiqueta los clústeres como 1..K conservando el orden de los
#' identificadores de trabajo (mismo criterio que usaba el script 07).
renumerar_clusters <- function(estado) {
  ids_originales <- sort(unique(estado))
  mapa_final     <- setNames(seq_along(ids_originales), ids_originales)
  setNames(as.integer(mapa_final[as.character(estado)]), names(estado))
}

#' Índice de Rand ajustado entre dos particiones (antes definido en el script 16).
adjusted_rand_index <- function(x, y) {
  x <- as.vector(x)
  y <- as.vector(y)
  tab <- table(x, y)
  if (all(dim(tab) == c(1, 1))) return(1)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2)) - a
  c <- sum(choose(colSums(tab), 2)) - a
  d <- choose(sum(tab), 2) - a - b - c
  ARI <- (a - (a + b) * (a + c) / (a + b + c + d)) /
    ((a + b + a + c) / 2 - (a + b) * (a + c) / (a + b + c + d))
  return(ARI)
}

# ==============================================================================
# FUNCIÓN 16: Tabla canónica de genes y clústeres (hallazgo I4)
# ==============================================================================
#' El script 08 guarda la tabla gen -> símbolo -> clúster como .rds. Los scripts
#' 09, 12, 18 y evaluacion_sesgo la leen desde ahí; el Excel de PCA queda como
#' reporte para lectura humana y ya no es el canal de datos entre pasos.
#'
#' Las columnas de clúster se guardan como enteros, igual que se leían del Excel.

ruta_genes_clusters <- function() file.path(DIR_CACHE, "genes_clusters.rds")

#' Exporta la tabla de conversión NCBI Gene ID -> símbolo HGNC a la carpeta de
#' la etapa de Transformación. Es independiente de los clústeres.
exportar_conversion_hgnc <- function(hgnc_df) {
  resumen <- data.frame(
    Indicador = c("Gene IDs consultados", "Con símbolo HGNC", "Sin símbolo", "Símbolos repetidos"),
    Valor     = c(nrow(hgnc_df),
                  sum(!is.na(hgnc_df$HGNC_Symbol)),
                  sum(is.na(hgnc_df$HGNC_Symbol)),
                  sum(duplicated(na.omit(hgnc_df$HGNC_Symbol)))),
    stringsAsFactors = FALSE
  )
  wb <- openxlsx::createWorkbook()
  agregar_hoja_formateada(wb, "Conversion_HGNC",
                          paste0("Conversión NCBI Gene ID a símbolo HGNC — ", NOMBRE_BDD),
                          hgnc_df, anchos_col = "auto")
  agregar_hoja_formateada(wb, "Resumen", "Resumen de la conversión",
                          resumen, anchos_col = c(28, 14))
  ruta <- file.path(DIR_TRANSFORMACION, paste0("conversion_hgnc_", NOMBRE_BDD, ".xlsx"))
  openxlsx::saveWorkbook(wb, ruta, overwrite = TRUE)
  cat("Tabla de conversión HGNC guardada en:", ruta, "\n")
  invisible(ruta)
}

guardar_genes_clusters <- function(genes_df) {
  cols_cl <- grep("^Cluster_", colnames(genes_df), value = TRUE)
  for (cc in cols_cl) {
    genes_df[[cc]] <- suppressWarnings(as.integer(as.character(genes_df[[cc]])))
  }
  genes_df$Arbol       <- as.character(genes_df$Arbol)
  genes_df$HGNC_Symbol <- as.character(genes_df$HGNC_Symbol)
  rownames(genes_df)   <- NULL
  saveRDS(genes_df, ruta_genes_clusters())
  cat("Tabla canónica de genes y clústeres guardada en:", ruta_genes_clusters(), "\n")
  invisible(genes_df)
}

cargar_genes_clusters <- function() {
  ruta <- ruta_genes_clusters()
  if (file.exists(ruta)) {
    df <- readRDS(ruta)
    cat(sprintf("[genes] %d genes leídos desde %s\n", nrow(df), basename(ruta)))
    return(df)
  }

  # Respaldo: Excel de PCA (corridas anteriores a la existencia del .rds)
  ruta_xlsx <- file.path(DIR_MINERIA, paste0("pca_coordenadas_", NOMBRE_BDD, ".xlsx"))
  if (!file.exists(ruta_xlsx) ||
      !"Genes_Agrupados" %in% openxlsx::getSheetNames(ruta_xlsx)) {
    stop("No existe ", ruta, " ni la hoja 'Genes_Agrupados' en ", ruta_xlsx,
         ". Ejecuta primero 08_etiquetas.R")
  }
  cat(sprintf("[genes] %s no existe; se lee la hoja 'Genes_Agrupados' del Excel de PCA.\n",
              basename(ruta)))
  df <- openxlsx::read.xlsx(ruta_xlsx, sheet = "Genes_Agrupados",
                            startRow = 2, colNames = TRUE)
  df$Arbol       <- as.character(df$Arbol)
  df$HGNC_Symbol <- as.character(df$HGNC_Symbol)
  df
}
