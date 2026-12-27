# =============================================================================
# 21_experimento_E2_injerto.R
# EXPERIMENTO E2 (hallazgo M3): ¿qué mide la distancia RF entre árboles
# injertados?
#
# El injerto (script 03) completa cada árbol con las especies que le faltan,
# tomadas del medoide. Dos genes con la misma topología pero distintas
# especies ausentes quedan a RF > 0, porque las especies injertadas ocupan
# posiciones distintas. Si eso domina, la matriz RF mide en parte el patrón de
# ausencias y no solo la topología.
#
# Para una muestra aleatoria de pares de árboles se comparan tres cantidades:
#   RF_injerto : distancia RF normalizada entre los árboles injertados
#                (la que usa el pipeline; leída de matriz_rf.rds)
#   RF_podado  : distancia RF normalizada entre los árboles ORIGINALES podados
#                a sus especies comunes (topología pura, sin injerto)
#   Jaccard    : distancia de Jaccard entre los conjuntos de especies AUSENTES
#                (0 = les faltan las mismas especies; 1 = ninguna en común)
#
# Se reporta la correlación de Spearman de RF_injerto con cada una y la
# proporción de varianza (R²) que explican, solas y juntas.
#
# Escribe en Resultados/Evaluación/experimentos/. No modifica ningún insumo.
# =============================================================================

library(ape)
library(TreeDist)
library(ggplot2)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

N_PARES     <- 2000
SEMILLA     <- 42
MIN_COMUNES <- 4     # RF no está definida con menos de 4 especies comunes

dir_exp <- DIR_EXPERIMENTOS
if (!dir.exists(dir_exp)) dir.create(dir_exp, recursive = TRUE)

# =============================================================================
# 1. INSUMOS
# =============================================================================
cat("=== E2: CARGANDO INSUMOS ===\n")
bosque <- leer_bosque_zip(directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
                          ext_interna = EXTENSION_ARBOLES,
                          dir_cache   = DIR_CACHE)
matriz_cuadrada <- readRDS(file.path(DIR_CACHE, "matriz_rf.rds"))

especies_todas <- sort(unique(unlist(lapply(bosque, function(t) t$tip.label))))
nombres <- intersect(rownames(matriz_cuadrada), names(bosque))
cat(sprintf("Árboles en matriz y bosque: %d | especies totales: %d\n",
            length(nombres), length(especies_todas)))

# =============================================================================
# 2. MUESTRA DE PARES
# =============================================================================
set.seed(SEMILLA)
i <- sample(length(nombres), N_PARES * 2, replace = TRUE)
j <- sample(length(nombres), N_PARES * 2, replace = TRUE)
ok <- i != j
pares <- unique(data.frame(a = nombres[i[ok]], b = nombres[j[ok]], stringsAsFactors = FALSE))
pares <- head(pares, N_PARES)

jaccard <- function(x, y) {
  u <- length(union(x, y))
  if (u == 0) return(0)                 # a ninguno le falta nada
  1 - length(intersect(x, y)) / u
}

cat(sprintf("Calculando %d pares...\n", nrow(pares)))
res <- vector("list", nrow(pares))
for (p in seq_len(nrow(pares))) {
  ta <- bosque[[pares$a[p]]]; tb <- bosque[[pares$b[p]]]
  comunes <- intersect(ta$tip.label, tb$tip.label)
  aus_a <- setdiff(especies_todas, ta$tip.label)
  aus_b <- setdiff(especies_todas, tb$tip.label)

  rf_pod <- NA_real_
  if (length(comunes) >= MIN_COMUNES) {
    rf_pod <- tryCatch(
      as.numeric(RobinsonFoulds(keep.tip(ta, comunes), keep.tip(tb, comunes),
                                normalize = TRUE)),
      error = function(e) NA_real_)
  }

  res[[p]] <- data.frame(
    a = pares$a[p], b = pares$b[p],
    N_Comunes      = length(comunes),
    N_Ausentes_a   = length(aus_a),
    N_Ausentes_b   = length(aus_b),
    RF_Injerto     = matriz_cuadrada[pares$a[p], pares$b[p]],
    RF_Podado      = rf_pod,
    Jaccard_Ausentes = jaccard(aus_a, aus_b),
    stringsAsFactors = FALSE
  )
  if (p %% 500 == 0) cat(sprintf("  %d / %d\n", p, nrow(pares)))
}
df <- do.call(rbind, res)
rm(bosque, matriz_cuadrada); gc(verbose = FALSE)

df_ok <- df[!is.na(df$RF_Podado), ]
cat(sprintf("Pares válidos (>= %d especies comunes): %d de %d\n",
            MIN_COMUNES, nrow(df_ok), nrow(df)))

# =============================================================================
# 3. ANÁLISIS
# =============================================================================
sp <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
c_pod <- sp(df_ok$RF_Injerto, df_ok$RF_Podado)
c_jac <- sp(df_ok$RF_Injerto, df_ok$Jaccard_Ausentes)
c_pj  <- sp(df_ok$RF_Podado,  df_ok$Jaccard_Ausentes)

r2 <- function(f) summary(lm(f, data = df_ok))$r.squared
r2_pod   <- r2(RF_Injerto ~ RF_Podado)
r2_jac   <- r2(RF_Injerto ~ Jaccard_Ausentes)
r2_ambos <- r2(RF_Injerto ~ RF_Podado + Jaccard_Ausentes)

# Número de especies injertadas en el par (ausentes en uno u otro árbol).
# Es la variable que se reporta en el informe (Sección "Robustez", experimento E2).
df_ok$N_Injertadas_Par <- df_ok$N_Ausentes_a + df_ok$N_Ausentes_b
c_inj     <- sp(df_ok$RF_Injerto, df_ok$N_Injertadas_Par)
c_pod_inj <- sp(df_ok$RF_Podado,  df_ok$N_Injertadas_Par)
r2_inj        <- r2(RF_Injerto ~ N_Injertadas_Par)
r2_pod_y_inj  <- r2(RF_Injerto ~ RF_Podado + N_Injertadas_Par)
pocos  <- df_ok[df_ok$N_Injertadas_Par <= 10, ]
muchos <- df_ok[df_ok$N_Injertadas_Par >= 40, ]

# Aporte del injerto y de la topología en los dos órdenes de entrada (Tabla
# "Aporte del injerto y de la topología..." del informe). La variable que entra
# primero recibe toda la variación que comparte con la otra; la que entra
# después, solo la que agrega. Se calcula con los valores originales (relación
# lineal) y con los rangos (la escala de la correlación de Spearman).
aporte_por_orden <- function(y, topologia, injerto) {
  r2_t  <- summary(lm(y ~ topologia))$r.squared
  r2_i  <- summary(lm(y ~ injerto))$r.squared
  r2_ti <- summary(lm(y ~ topologia + injerto))$r.squared
  c(R2_solo_topologia              = r2_t,
    R2_solo_injerto                = r2_i,
    R2_ambas                       = r2_ti,
    Aporte_injerto_entra_despues   = (r2_ti - r2_t) / r2_ti,
    Aporte_injerto_entra_primero   = r2_i / r2_ti,
    Aporte_topologia_entra_despues = (r2_ti - r2_i) / r2_ti,
    Aporte_topologia_entra_primero = r2_t / r2_ti)
}
ap_valores <- with(df_ok, aporte_por_orden(RF_Injerto, RF_Podado, N_Injertadas_Par))
ap_rangos  <- with(df_ok, aporte_por_orden(rank(RF_Injerto), rank(RF_Podado),
                                           rank(N_Injertadas_Par)))
tabla_ordenes <- data.frame(
  Indicador          = names(ap_valores),
  Valores_originales = round(unname(ap_valores), 4),
  Rangos             = round(unname(ap_rangos), 4),
  stringsAsFactors   = FALSE
)

# Subconjunto donde la topología común es casi idéntica (RF_podado <= 0,1):
# cualquier distancia que quede ahí la introduce el injerto.
casi_iguales <- df_ok[df_ok$RF_Podado <= 0.1, ]

resumen <- data.frame(
  Metrica = c("pares_validos",
              "spearman_RFinjerto_RFpodado", "p_RFinjerto_RFpodado",
              "spearman_RFinjerto_Jaccard", "p_RFinjerto_Jaccard",
              "spearman_RFpodado_Jaccard",
              "R2_solo_RFpodado", "R2_solo_Jaccard", "R2_ambos",
              "pares_con_RFpodado_menor_igual_0.1",
              "RFinjerto_mediana_en_esos_pares",
              "RFinjerto_mediana_todos",
              "N_comunes_mediana",
              "spearman_RFinjerto_NInjertadas", "spearman_RFpodado_NInjertadas",
              "R2_solo_NInjertadas", "R2_RFpodado_y_NInjertadas",
              "pares_injertadas_menor_igual_10", "RFinjerto_mediana_injertadas_menor_igual_10",
              "RFpodado_mediana_injertadas_menor_igual_10",
              "pares_injertadas_mayor_igual_40", "RFinjerto_mediana_injertadas_mayor_igual_40",
              "RFpodado_mediana_injertadas_mayor_igual_40"),
  Valor = c(nrow(df_ok),
            round(unname(c_pod$estimate), 4), signif(c_pod$p.value, 3),
            round(unname(c_jac$estimate), 4), signif(c_jac$p.value, 3),
            round(unname(c_pj$estimate), 4),
            round(r2_pod, 4), round(r2_jac, 4), round(r2_ambos, 4),
            nrow(casi_iguales),
            if (nrow(casi_iguales) > 0) round(median(casi_iguales$RF_Injerto), 4) else NA,
            round(median(df_ok$RF_Injerto), 4),
            median(df_ok$N_Comunes),
            round(unname(c_inj$estimate), 4), round(unname(c_pod_inj$estimate), 4),
            round(r2_inj, 4), round(r2_pod_y_inj, 4),
            nrow(pocos),  round(median(pocos$RF_Injerto), 4),  round(median(pocos$RF_Podado), 4),
            nrow(muchos), round(median(muchos$RF_Injerto), 4), round(median(muchos$RF_Podado), 4)),
  stringsAsFactors = FALSE
)

cat("\n=== RESULTADO E2 ===\n")
print(resumen, row.names = FALSE)

cat("\n=== APORTE DEL INJERTO SEGÚN EL ORDEN DE ENTRADA ===\n")
print(tabla_ordenes, row.names = FALSE)

write.csv(df,      file.path(dir_exp, "E2_pares.csv"),   row.names = FALSE)
write.csv(resumen, file.path(dir_exp, "E2_resumen.csv"), row.names = FALSE)
write.csv(tabla_ordenes, file.path(dir_exp, "E2_aporte_por_orden.csv"), row.names = FALSE)

# =============================================================================
# 4. FIGURA
# =============================================================================
largo <- rbind(
  data.frame(x = df_ok$RF_Podado,        y = df_ok$RF_Injerto,
             Panel = sprintf("Topología común (RF podado)  |  rho = %.2f", c_pod$estimate)),
  data.frame(x = df_ok$N_Injertadas_Par, y = df_ok$RF_Injerto,
             Panel = sprintf("Especies injertadas en el par  |  rho = %.2f", c_inj$estimate))
)
p <- ggplot(largo, aes(x, y)) +
  geom_point(alpha = 0.25, size = 0.8, color = "#2E4057") +
  geom_smooth(method = "loess", se = FALSE, color = "#C0392B", linewidth = 0.8) +
  facet_wrap(~ Panel, scales = "free_x") +
  labs(title = "E2 — ¿Qué explica la distancia RF entre árboles injertados?",
       subtitle = sprintf("%d pares aleatorios | R² topología = %.2f | R² injertadas = %.2f | R² ambos = %.2f",
                          nrow(df_ok), r2_pod, r2_inj, r2_pod_y_inj),
       x = NULL, y = "RF entre árboles injertados (pipeline)") +
  theme_minimal(base_size = 12)
ggsave(file.path(dir_exp, "E2_rf_injerto_vs_topologia_y_ausencias.png"), p,
       width = 11, height = 5.5, dpi = 300, bg = "white")
cat("Guardado en:", dir_exp, "\n")
