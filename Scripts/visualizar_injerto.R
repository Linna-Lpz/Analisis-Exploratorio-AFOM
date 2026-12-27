# =============================================================================
# visualizar_injerto.R
# Figura de ejemplo del injerto filogenético: árbol original de un gen y el
# mismo árbol después del injerto sobre el medoide.
# Script auxiliar de ejecución manual (no forma parte del pipeline).
#
# Paneles de la figura:
#   A. Árbol original del gen (solo sus especies, con nombres).
#   B. Árbol injertado completo (190 especies): en naranjo, las ramas del árbol
#      original; en azul, las especies aportadas por el medoide.
#   C. Detalle legible del árbol injertado: las especies originales y las
#      N_INJERTADAS_DETALLE especies injertadas más cercanas al punto de
#      inserción. Se obtiene podando el árbol del panel B, por lo que las
#      relaciones que muestra son exactamente las del árbol injertado.
#
# Los paneles se dibujan como cladogramas (sin longitudes de rama), porque la
# distancia Robinson-Foulds solo considera la topología.
#
# Salida: Resultados/Pre-procesamiento/figura_injerto_<árbol>.png
# =============================================================================
library(ape)
library(openxlsx)

source(here::here("Scripts", "config.R"))
source(here::here("Scripts", "00_funciones_globales.R"))

# =============================================================================
# PARÁMETROS
# =============================================================================
# Árbol a mostrar. NULL = elección automática del árbol cuya cobertura original
# está más cerca de N_ESPECIES_OBJETIVO (un caso con pocas especies, donde el
# injerto se aprecia con claridad). También se puede indicar un nombre, p. ej.:
#   "56139_NT_AL.rootree"   (protocadherina alfa, 4 especies originales: caso
#                            extremo en que el árbol injertado es casi el medoide)
ARBOL_A_VER          <- NULL
N_ESPECIES_OBJETIVO  <- 12
N_INJERTADAS_DETALLE <- 12      # especies injertadas que se muestran en el panel C
COLOR_ORIGINAL       <- "darkorange"
COLOR_INJERTADO      <- "steelblue"

# =============================================================================
# DATOS
# =============================================================================
ranking <- read.xlsx(file.path(DIR_PREPROCESAMIENTO, paste0("ranking_medioide_", NOMBRE_BDD, ".xlsx")),
                     sheet = "Ranking_Medioide", startRow = 2)
nombre_medioide <- ranking$nombre_arbol[ranking$posicion == 1]

arboles <- leer_bosque_zip(directorio  = file.path(DIR_INPUT, CARPETA_ARBOLES),
                           ext_interna = EXTENSION_ARBOLES,
                           dir_cache   = DIR_CACHE)
medioide <- arboles[[nombre_medioide]]

if (is.null(ARBOL_A_VER)) {
  n_tips <- vapply(arboles, function(a) length(a$tip.label), integer(1))
  candidatos <- n_tips[n_tips >= 6 & names(n_tips) != nombre_medioide]
  dif <- abs(candidatos - N_ESPECIES_OBJETIVO)
  ARBOL_A_VER <- sort(names(candidatos)[dif == min(dif)])[1]
}
if (!ARBOL_A_VER %in% names(arboles)) stop("No existe el árbol: ", ARBOL_A_VER)

original <- arboles[[ARBOL_A_VER]]

# Los árboles se identifican por su nombre original en OrthoMaM
# (p. ej. "245932_NT_AL.rootree"); no se usa el símbolo del gen.
etiqueta_arbol <- ARBOL_A_VER
id_archivo     <- sub(paste0(EXTENSION_ARBOLES, "$"), "", ARBOL_A_VER)

# =============================================================================
# INJERTO (misma función que usa el pipeline)
# =============================================================================
res <- unir_por_ancla(medioide, original)
if (is.null(res$arbol)) stop("El injerto falló: ", res$error)
injertado <- res$arbol

tips_orig <- original$tip.label
tips_inj  <- setdiff(injertado$tip.label, tips_orig)
n_total   <- length(injertado$tip.label)

# =============================================================================
# FUNCIONES AUXILIARES
# =============================================================================
# Colores de rama: naranjo para el clado que contiene las especies originales
# (el árbol del gen se inserta completo como un subárbol), azul para el resto.
colores_ramas <- function(arbol, tips_originales) {
  tips_presentes <- intersect(tips_originales, arbol$tip.label)
  nodo <- if (length(tips_presentes) == 1) {
    which(arbol$tip.label == tips_presentes)
  } else {
    getMRCA(arbol, tips_presentes)
  }
  desc <- c(nodo, phangorn_descendientes(arbol, nodo))
  ifelse(arbol$edge[, 2] %in% desc, COLOR_ORIGINAL, COLOR_INJERTADO)
}

# Todos los nodos descendientes de un nodo (sin depender de phangorn)
phangorn_descendientes <- function(arbol, nodo) {
  hijos_de <- split(arbol$edge[, 2], arbol$edge[, 1])
  pila <- hijos_de[[as.character(nodo)]]
  out <- integer(0)
  while (length(pila) > 0) {
    actual <- pila[1]; pila <- pila[-1]
    out <- c(out, actual)
    pila <- c(pila, hijos_de[[as.character(actual)]])
  }
  out
}

# Especies injertadas más cercanas al punto de inserción (en número de nodos)
injertadas_cercanas <- function(arbol, tips_originales, tips_injertadas, n) {
  if (length(tips_injertadas) <= n) return(tips_injertadas)
  a <- arbol
  a$edge.length <- rep(1, nrow(a$edge))
  d <- dist.nodes(a)
  nodo <- if (length(tips_originales) == 1) which(a$tip.label == tips_originales) else
    getMRCA(a, tips_originales)
  idx <- match(tips_injertadas, a$tip.label)
  orden <- order(d[nodo, idx], tips_injertadas)
  tips_injertadas[orden[seq_len(n)]]
}

nombre_legible <- function(x) gsub("_", " ", x)

# =============================================================================
# FIGURA
# =============================================================================
detalle_inj <- injertadas_cercanas(injertado, tips_orig, tips_inj, N_INJERTADAS_DETALLE)
detalle     <- keep.tip(injertado, c(tips_orig, detalle_inj))

ruta_png <- file.path(DIR_PREPROCESAMIENTO, paste0("figura_injerto_", id_archivo, ".png"))
png(ruta_png, width = 15, height = 8, units = "in", res = 200, type = "cairo")
layout(matrix(1:3, nrow = 1), widths = c(1, 1.15, 1.25))
par(mar = c(1, 1, 4.5, 1), oma = c(3, 0, 0, 0))

# Panel A: árbol original
plot(original, use.edge.length = FALSE, edge.color = COLOR_ORIGINAL, edge.width = 2,
     tip.color = COLOR_ORIGINAL, cex = 1.45, label.offset = 0.3, no.margin = FALSE,
     x.lim = c(0, max(node.depth(original)) * 2.4))
title(main = sprintf("A. Árbol original %s\n%d de %d especies",
                     etiqueta_arbol, length(tips_orig), n_total), cex.main = 1.45)

# Panel B: árbol injertado completo
plot(injertado, type = "fan", use.edge.length = FALSE, show.tip.label = FALSE,
     edge.color = colores_ramas(injertado, tips_orig), edge.width = 1.2)
title(main = sprintf("B. Árbol injertado completo\n%d especies (%d originales + %d del medoide)",
                     n_total, length(tips_orig), length(tips_inj)), cex.main = 1.45)

# Panel C: detalle legible del árbol injertado
plot(detalle, use.edge.length = FALSE,
     edge.color = colores_ramas(detalle, tips_orig), edge.width = 2,
     tip.color = ifelse(detalle$tip.label %in% tips_orig, COLOR_ORIGINAL, COLOR_INJERTADO),
     cex = 1.3, label.offset = 0.3, no.margin = FALSE,
     x.lim = c(0, max(node.depth(detalle)) * 2.4))
title(main = sprintf("C. Detalle del árbol injertado\nespecies originales + %d injertadas más cercanas",
                     length(detalle_inj)), cex.main = 1.45)

# Leyenda común
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom", horiz = TRUE, bty = "n", lwd = 3, cex = 1.4,
       col = c(COLOR_ORIGINAL, COLOR_INJERTADO),
       legend = c("Especies y ramas del árbol original del gen",
                  sprintf("Especies injertadas desde el medoide (%s)", nombre_medioide)))
dev.off()

# =============================================================================
# RESUMEN
# =============================================================================
cat("=== FIGURA DE INJERTO ===\n")
cat("Árbol            :", etiqueta_arbol, "\n")
cat("Medoide          :", nombre_medioide, "\n")
cat("Especies         :", length(tips_orig), "originales +", length(tips_inj),
    "injertadas =", n_total, sprintf("(%.1f %% injertado)\n", 100 * length(tips_inj) / n_total))
cat("Especie ancla    :", res$ancla, "\n")
cat("Panel C          :", length(tips_orig), "originales +", length(detalle_inj), "injertadas\n")
cat("Figura guardada  :", ruta_png, "\n")
cat("\nTexto sugerido para el pie de figura:\n")
cat(sprintf(paste0(
  "Ejemplo del injerto filogenético para el árbol %s. (A) Árbol original, con %d de las %d especies. ",
  "(B) Árbol tras el injerto sobre el medoide: en naranjo, las ramas del árbol original, ",
  "que se inserta completo en la posición de la especie ancla (%s); en azul, las %d especies ",
  "aportadas por el medoide. (C) Detalle de B, podado a las especies originales y las %d especies ",
  "injertadas más cercanas al punto de inserción. Los árboles se muestran como cladogramas.\n"),
  etiqueta_arbol, length(tips_orig), n_total, nombre_legible(res$ancla), length(tips_inj),
  length(detalle_inj)))
