# =============================================================================
# COMPARACIÓN MEDIOIDE VS TODOS LOS ÁRBOLES
# =============================================================================
# Recibe como insumo:
#   - rf_matrix_normalizada.rds  (matriz de distancias precomputada)
#   - ranking_medioide.xlsx      (para identificar el nombre del medioide)
#   - los archivos ZIP originales (para releer los árboles)
# =============================================================================

library(ape)
library(TreeDist)
library(openxlsx)

# --- Cargar configuración y funciones globales ---
source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# Recuperar el árbol medioide desde los resultados anteriores
# =============================================================================
cat("=== CARGANDO MEDIOIDE ===\n")

# -- Leer el ranking para obtener el nombre del medioide
ranking <- read.xlsx(file.path(DIR_PREPROCESAMIENTO, paste0("ranking_medioide_", NOMBRE_BDD, ".xlsx")), sheet = "Ranking_Medioide", startRow = 2)
nombre_medioide <- ranking$nombre_arbol[ranking$posicion == 1]
cat("Árbol medioide identificado:", nombre_medioide, "\n")

# -- Releer todos los árboles desde los ZIP
arboles <- leer_bosque_zip(directorio = file.path(DIR_INPUT, CARPETA_ARBOLES),
                           ext_interna = EXTENSION_ARBOLES,
                           dir_cache   = DIR_CACHE
) 

# -- Extraer el medioide como tree1 (fijo para todas las comparaciones)
tree1 <- arboles[[nombre_medioide]]
cat("Tips en medioide:", length(tree1$tip.label), "\n")

# =============================================================================
# Función de unión por especie ancla
# =============================================================================
# unir_por_ancla() está definida en 00_funciones_globales.R (definición única,
# compartida con los scripts 13 y 16). Se conserva la variable de tiempo para
# no alterar la tabla de tiempos de este script.
tiempo_funcion_ancla <- system.time(invisible(NULL))

# =============================================================================
# Comparación medioide vs todos los árboles
# =============================================================================
cat("\n=== COMPARACIÓN MEDIOIDE VS TODOS LOS ÁRBOLES ===\n")

nombres_arboles <- names(arboles)
n_arboles       <- length(arboles)

# Estructuras para guardar resultados
arboles_unidos  <- vector("list", n_arboles)
names(arboles_unidos) <- nombres_arboles

log_resultados <- data.frame(
  posicion       = seq_len(n_arboles),
  nombre         = nombres_arboles,
  es_medioide    = nombres_arboles == nombre_medioide,
  n_tips_tree2   = NA_integer_,
  n_comunes      = NA_integer_,
  ancla          = NA_character_,
  tips_union     = NA_integer_,
  estado         = NA_character_,
  stringsAsFactors = FALSE
)

tiempo_comparacion <- system.time({
  for (i in seq_len(n_arboles)) {
    
    tree2       <- arboles[[i]]
    nombre_tree2 <- nombres_arboles[i]
    
    # El medioide comparado consigo mismo se registra pero no se une
    if (nombre_tree2 == nombre_medioide) {
      log_resultados$n_tips_tree2[i] <- length(tree2$tip.label)
      log_resultados$n_comunes[i]    <- length(tree2$tip.label)
      log_resultados$estado[i]       <- "MEDIOIDE (referencia)"
      arboles_unidos[[i]]            <- tree1
      cat(" [", i, "/", n_arboles, "]", nombre_tree2, "→ es el medioide (referencia)\n")
      next
    }
    
    resultado <- unir_por_ancla(tree1, tree2)
    
    log_resultados$n_tips_tree2[i] <- length(tree2$tip.label)
    log_resultados$n_comunes[i]    <- resultado$n_comunes
    log_resultados$ancla[i]        <- resultado$ancla
    log_resultados$estado[i]       <- ifelse(is.na(resultado$error), "OK", resultado$error)
    
    if (!is.null(resultado$arbol)) {
      arboles_unidos[[i]]          <- resultado$arbol
      log_resultados$tips_union[i] <- length(resultado$arbol$tip.label)
    } else {
      cat(" [", i, "/", n_arboles, "]", nombre_tree2,
          "→ ERROR:", resultado$error, "\n")
    }
  }
})

# =============================================================================
# Resumen y validación
# =============================================================================
cat("\n=== RESUMEN ===\n")

n_ok     <- sum(log_resultados$estado == "OK", na.rm = TRUE)
n_error  <- sum(!log_resultados$estado %in% c("OK", "MEDIOIDE (referencia)"))

cat("Comparaciones exitosas :", n_ok, "\n")
cat("Comparaciones con error:", n_error, "\n")
cat("Tips promedio en unión  :",
    round(mean(log_resultados$tips_union, na.rm = TRUE), 1), "\n")
cat("Tips mínimo en unión    :", min(log_resultados$tips_union, na.rm = TRUE), "\n")
cat("Tips máximo en unión    :", max(log_resultados$tips_union, na.rm = TRUE), "\n")


# =============================================================================
# Guardar cada árbol unido como .rootree.zip individual
# =============================================================================

cat("\n=== GUARDANDO ÁRBOLES INJERTADOS ===\n")

dir_arboles <- file.path(DIR_PROCESSED, "arboles_injertados")
if (!dir.exists(dir_arboles)) {
  dir.create(dir_arboles, recursive = TRUE)
  cat("Carpeta creada:", dir_arboles, "\n")
}

guardados <- 0
fallidos_guardado <- c()

tiempo_guardado <- system.time({
  for (i in seq_len(n_arboles)) {
    
    if (is.null(arboles_unidos[[i]])) next
    
    nombre_base <- nombres_arboles[i]
    arbol_actual <- arboles_unidos[[i]]
    
    # Ruta del .rootree temporal y del .zip final
    ruta_rootree <- file.path(dir_arboles, paste0(nombre_base))
    ruta_zip     <- file.path(dir_arboles, paste0(nombre_base, ".zip"))
    
    exito <- tryCatch({
      # Escribir árbol en formato Newick como .rootree
      write.tree(arbol_actual, file = ruta_rootree)
      
      # Comprimir en ZIP manteniendo el nombre interno como .rootree
      zip(zipfile = ruta_zip,
          files   = ruta_rootree,
          flags   = "-j")  # -j: no incluir rutas, solo el archivo
      
      # Eliminar el .rootree temporal (ya está dentro del ZIP)
      file.remove(ruta_rootree)
      
      TRUE
    }, error = function(e) {
      message("  Error guardando ", nombre_base, ": ", e$message)
      FALSE
    })
    
    if (exito) {
      guardados <- guardados + 1
    } else {
      fallidos_guardado <- c(fallidos_guardado, nombre_base)
    }
  }
})


cat("\n=== RESUMEN GUARDADO ===\n")
cat("Árboles guardados :", guardados, "\n")
cat("Fallos            :", length(fallidos_guardado), "\n")
cat("Carpeta           :", dir_arboles, "\n")

if (length(fallidos_guardado) > 0) {
  cat("No guardados:\n")
  cat(paste(" ", fallidos_guardado, collapse = "\n"), "\n")
}

# =============================================================================
# Guardar resultados en Excel
# =============================================================================
cat("\n=== GUARDANDO RESULTADOS ===\n")

# ── Hoja para Tiempos ───────────────────────

# Preparar el dataframe base
t_ancla <- as.numeric(tiempo_funcion_ancla)
t_comp  <- as.numeric(tiempo_comparacion)
t_guardado <- as.numeric(tiempo_guardado)

tiempos_df <- data.frame(
  Proceso          = c("2. Definición función ancla",
                       "3. Comparación medioide vs todos",
                       "4. Guardado de árboles podados"),
  Tiempo_Usuario_s = c(t_ancla[1], t_comp[1], t_guardado[1]),
  Tiempo_Sistema_s = c(t_ancla[2], t_comp[2], t_guardado[2]),
  Tiempo_Total_s   = c(t_ancla[3], t_comp[3], t_guardado[3])
)

# Añadir la fila de totales directamente en R para que la función global la formatee
fila_total <- data.frame(
  Proceso          = "TOTAL",
  Tiempo_Usuario_s = sum(tiempos_df$Tiempo_Usuario_s),
  Tiempo_Sistema_s = sum(tiempos_df$Tiempo_Sistema_s),
  Tiempo_Total_s   = sum(tiempos_df$Tiempo_Total_s)
)
tiempos_df <- rbind(tiempos_df, fila_total)

# ── Hoja para Log de Comparaciones ──────────────────────────
# (Asumiendo que el libro se crea aquí en el entorno, si es un archivo
# físico existente que se quiere leer, cambiar createWorkbook() por 
# loadWorkbook("ruta/al/archivo.xlsx"))

wb <- createWorkbook()

# Aplicar la función global
agregar_hoja_formateada(wb, "Log_Comparaciones",
                        paste("Log de Comparaciones Medioide -", NOMBRE_BDD),
                        log_resultados
)

agregar_hoja_formateada(wb, "Tiempos_Ejecucion",
                        paste("Tiempos de Ejecución Script 03 -", NOMBRE_BDD),
                        tiempos_df
)

ruta_comparaciones_output <- file.path(DIR_PREPROCESAMIENTO, paste0("comparaciones_medioide_", NOMBRE_BDD, ".xlsx"))
saveWorkbook(wb, ruta_comparaciones_output, overwrite = TRUE)

cat("Log de comparaciones guardado en:", ruta_comparaciones_output, "\n")

cat("\n=== COMPLETADA ===\n")

# La visualización de un injerto de ejemplo (antes al final de este script,
# con un árbol fijo que se ejecutaba en cada corrida) está ahora en
# Scripts/visualizar_injerto.R y se ejecuta solo cuando se necesita.
