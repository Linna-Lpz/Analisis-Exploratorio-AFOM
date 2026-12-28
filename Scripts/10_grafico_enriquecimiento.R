# =============================================================================
# GRÁFICO DE BURBUJAS: TÉRMINOS GO:BP MÁS SIGNIFICATIVOS POR CLÚSTER
# Muestra en qué clúster resultó significativo cada término. Un término puede
# aparecer en uno o más clústeres; el gráfico no supone que sean compartidos.
# =============================================================================
library(openxlsx)
library(ggplot2)
library(dplyr)
library(stringr)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

algoritmo <- resolver_algoritmo()

# 1. Cargar los datos
ruta_excel <- file.path(DIR_EVALUACION,
                            paste0("enrichment_funcional_", gsub("-","",tolower(algoritmo)), "_", NOMBRE_BDD, ".xlsx"))
df_todos <- read.xlsx(ruta_excel, sheet = "Todos_los_Terminos", startRow = 2)

# 2. Parámetros de filtrado
FUENTE_ANALIZAR <- "GO:BP" # Nos enfocamos en Procesos Biológicos
MIN_CLUSTERS    <- 1       # Mínimo de clústeres en que debe aparecer el término (1 = incluir todos;
                         # usar 2 o más para ver solo los términos compartidos)
TOP_N_TERMINOS  <- 25      # Máximo de términos a graficar (para que no colapse el gráfico)

# 3. Filtrar y procesar datos
df_filtrado <- df_todos %>%
  filter(Fuente == FUENTE_ANALIZAR) %>%
  mutate(log10_FDR = -log10(as.numeric(FDR)))

# Seleccionar los términos presentes en >= MIN_CLUSTERS clústeres
terminos_seleccionados <- df_filtrado %>%
  group_by(Termino) %>%
  summarise(
    N_Clusters = n_distinct(Cluster),
    FDR_Medio  = mean(log10_FDR, na.rm = TRUE)
  ) %>%
  filter(N_Clusters >= MIN_CLUSTERS) %>%
  arrange(desc(N_Clusters), desc(FDR_Medio)) %>%
  slice_head(n = TOP_N_TERMINOS) # Primero los presentes en más clústeres y luego los de menor FDR

if (nrow(terminos_seleccionados) == 0) {
  cat(sprintf("\nNo hay términos significativos presentes en %d o más clústeres para la ontología %s.\n", MIN_CLUSTERS, FUENTE_ANALIZAR))
  cat("No se genera el gráfico de burbujas.\n")
} else {
  # Quedarnos solo con los datos de esos términos top
  df_plot <- df_filtrado %>%
    filter(Termino %in% terminos_seleccionados$Termino)
  
  # Acortar nombres muy largos para el gráfico
  df_plot$Termino_Corto <- str_trunc(df_plot$Termino, width = 60, side = "right")
  
  # Ordenar los términos alfabéticamente
  niveles_alfa <- sort(unique(str_trunc(df_plot$Termino, width = 60, side = "right")), 
                       decreasing = TRUE)
  df_plot$Termino_Corto <- factor(df_plot$Termino_Corto, levels = niveles_alfa)
  
  # Asegurar que los clústeres se grafiquen como factores discretos (1, 2, 3...)
  df_plot$Cluster <- factor(df_plot$Cluster, levels = sort(unique(as.numeric(df_plot$Cluster))))
  
  # 4. Generar el Gráfico de Burbujas
  p_cruzado <- ggplot(df_plot, aes(x = Cluster, y = Termino_Corto)) +
    geom_point(aes(size = as.numeric(N_Genes_en_Termino), fill = log10_FDR), 
               shape = 21, alpha = 0.8, color = "black") +
    scale_fill_viridis_c(option = "plasma", name = "-log10(FDR)",
                         labels = function(x) format(x, decimal.mark = ",", nsmall = 1)) +
    scale_size_continuous(range = c(2, 8), name = "Genes del clúster\nen el término") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.x = element_line(color = "gray90", linetype = "dashed"),
      panel.grid.major.y = element_line(color = "gray80", linetype = "dotted"),
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(size = 10, color = "black")
    ) +
    labs(
      x = "Clúster",
      y = paste0("Proceso biológico (", FUENTE_ANALIZAR, ")")
    )
  
  # 5. Mostrar y guardar
  ruta_plot <- file.path(DIR_EVALUACION, paste0("Grafico_Burbujas_Cruzado_", gsub("-","",tolower(algoritmo)), "_", NOMBRE_BDD, ".png"))
  ggsave(ruta_plot, plot = p_cruzado, width = 11, height = 7.2, dpi = 300, bg = "white")
}
