# Ejecución del Pipeline Analítico

Este documento detalla las instrucciones y condiciones necesarias para ejecutar el pipeline completo de análisis filogenómico a través del script maestro `run_pipeline.R`.

## PIPELINE MAESTRO — Ejecuta todos los scripts en orden secuencial

### USO
Puedes ejecutar el pipeline de dos maneras:
- **Opción A (RStudio Server/Desktop):** Abre el archivo `run_pipeline.R` en el IDE y pulsa el botón **"Source"**.
- **Opción B (Terminal/Línea de comandos):** Ejecuta el siguiente comando:
  ```bash
  Rscript Scripts/run_pipeline.R
  ```

### REQUISITOS PREVIOS
- El proyecto debe abrirse **estrictamente desde el archivo `.Rproj`** (para garantizar que el paquete `here()` resuelva las rutas relativas correctamente).
- Los datos originales (el corpus de árboles filogenéticos) deben estar descomprimidos y ubicados en:
  `Datos/Original/archiveTreesV12/`
- Todos los paquetes de R requeridos deben estar instalados. Puedes verificar o instalar dependencias corriendo el script auxiliar:
  `Scripts/instalar_paquetes.R`

- Para instalar las mismas versiones de paquetes usadas en este trabajo, abrir el proyecto en R y ejecutar renv::restore(). Requiere R 4.5.2.

### CONTROL DE EJECUCIÓN
El script está diseñado de manera modular y se divide en dos fases: los **Pasos Base** (reducción dimensional y clustering general) y los **Pasos Downstream** (enriquecimiento funcional y validación).
En la sección de configuración al inicio de `run_pipeline.R` puedes ajustar:

1. **Pasos a ejecutar (`PASOS_EJECUTAR`)**: Una lista booleana (`TRUE`/`FALSE`). Cambia a `FALSE` los pasos que **NO** quieras re-ejecutar (útil si ya procesaste esa etapa y cuentas con los archivos en caché).
2. **Selección Dinámica (`ALGORITMO_DOWNSTREAM`)**: 
   - `"AUTO"`: El pipeline evalúa empíricamente todos los agrupamientos base y escoge automáticamente el mejor (el de mayor índice Silhouette) para continuar con el enriquecimiento.
   - `"MST-kNN"`, `"CLARA"`, etc.: Fuerza la ejecución del downstream para un algoritmo específico.
3. **Manejo de Errores (`DETENER_EN_ERROR`)**: Si está en `TRUE` y un script falla por cualquier motivo, la orquestación se detiene de inmediato y se imprime un informe del error para facilitar la depuración, protegiendo así los resultados previos.

### GESTIÓN DE MEMORIA
El pipeline está optimizado para el manejo de memoria:
- Se registra de manera automatizada el uso de RAM antes y después de cada paso.
- El log completo de consumo de memoria y tiempos de ejecución se exporta automáticamente en formatos Excel y CSV dentro de la carpeta `Resultados/`.

### ORGANIZACIÓN DE LOS RESULTADOS
Cada script guarda sus resultados en la carpeta de su etapa de la metodología KDD. Las rutas se definen en `Scripts/config.R` y las carpetas se crean automáticamente.

| Carpeta en `Resultados/` | Scripts que escriben en ella |
|---|---|
| `Selección/` | `01` |
| `Pre-procesamiento/` | `02`, `03`, `visualizar_injerto` |
| `Transformación/` | `04` y la tabla de conversión a símbolos HGNC de `08` |
| `Minería de datos/` | `05a`–`05e`, `06a`–`06d`, `07`, las listas de genes por clúster de `08`, `29` |
| `Evaluación/` | `09`–`19`, `evaluacion_sesgo`, `analisis_nodos_aislados` y las figuras `*_destacados_*` que `06a`–`06c` generan tras el enriquecimiento |
| `Evaluación/experimentos/` | `20`–`28` (experimentos E1 a E9) |
| `cache/` | Resultados intermedios compartidos por todas las etapas |

Los registros de cada corrida (`pipeline_log_*`, `pipeline_memoria_*`, `pipeline_tiempos_y_memoria_final.xlsx` y `entorno_pipeline_*`) quedan en la raíz de `Resultados/`, porque abarcan todas las etapas.

## 4. Descripción de los Scripts (Pipeline)

A continuación se detalla la función de cada script del directorio `Scripts/`, junto con sus insumos clave (datos de entrada) y artefactos generados (datos de salida).

| Script | Descripción | Datos de Entrada | Datos de Salida |
|--------|-------------|------------------|-----------------|
| `00_funciones_globales.R` | Funciones utilitarias (exportar a excel, RAM, logs). | N/A | Funciones globales en entorno |
| `01_analisis_por_arbol.R` | Lee, preprocesa y filtra los árboles filogenéticos. | Archivos Newick originales | Metadatos y variables de árboles |
| `02_generar_arbol_medioide.R` | Calcula el árbol medioide como centroide global. | Árboles preprocesados | Árbol Medioide |
| `03_comparar_medioide_vs_arboles.R`| Cuantifica distancias de cada árbol al medioide. | Árboles y Medioide | Ranking y distancias al medioide |
| `04_calcular_matriz_rf.R` | Computa la matriz densa de distancias Robinson-Foulds. | Árboles injertados | Matriz RF, caché local (`.rds`) |
| `05a_clustering_kmeans.R` | Agrupamiento particional K-Means sobre PCA/MDS. | Coordenadas reducidas | Resultados de partición (K-Means) |
| `05b_clustering_pam.R` | Agrupamiento PAM directo sobre distancias métricas. | Matriz RF | Resultados de partición (PAM) |
| `05c_clustering_clara.R` | Agrupamiento escalable CLARA sobre MDS/PCA. | Coordenadas reducidas | Resultados de partición (CLARA) |
| `05d_clustering_mstknn.R` | Agrupamiento topológico en grafos (MST-kNN). | Matriz RF | Red y particiones MST-kNN |
| `05e_comparativa_silhouette_rf.R` | Re-evalúa Silueta y Dunn de algoritmos previos. | Clústeres y Matriz RF | Tabla comparativa de métricas |
| `06a_reduccion_dimensional_umap.R` | Proyección no lineal UMAP del espacio topológico. | Matriz RF o Coordenadas PCA | Coordenadas UMAP, Visualización |
| `06b_reduccion_dimensional_tSNE.R` | Proyección no lineal t-SNE del espacio. | Matriz RF o Coordenadas PCA | Coordenadas t-SNE, Visualización |
| `06c_reduccion_dimensional_PCA.R` | Análisis de Componentes Principales clásico (PCA). | Matriz RF | Coordenadas PCA, Scree Plot |
| `07_iterar_[algoritmo].R` | Ejecuta subdivisión recursiva de clústeres. | Clústeres base | Clústeres finales e iterados |
| `08_etiquetas.R` / `08b_mstknn.R` | Convierte los identificadores NCBI a símbolos HGNC (Transformación) y arma las listas de genes por clúster (Minería de datos). | Nombres de los árboles y clústeres finales | Tabla de conversión y archivos de genes por clúster |
| `09_enriquecimiento.R` (`09b`) | Análisis funcional biológico frente a Gene Ontology. | Listas HGNC | Tabla de términos enriquecidos |
| `10_grafico_enriquecimiento.R` (`10b`)| Visualización de términos GO más significativos. | Tabla de enriquecimiento | Gráfico de burbujas GO |
| `11_mapa_de_calor.R` | Visualización integradora funcional (Heatmap). | Tabla de enriquecimiento | Heatmap cruzado de clústeres |
| `12_validacion_nula_GO.R` | Modelo nulo para validación estocástica. | Listas HGNC de genes | Tabla y p-valor empírico, Histograma |
| `evaluacion_sesgo.R` | Analiza el impacto analítico del injerto en árboles. | Topologías pre y post injerto | Gráfico de caja (sesgo evaluado) |
| `run_pipeline.R` | Orquestador principal del KDD y dependencias. | `config.R`, Scripts | Pipeline completo procesado |

![Diagrama del Pipeline](Diagrama%20run_pipeline.drawio.png)

---

## 5. Scripts de Validación y Análisis Complementario (Ejecución Manual)

Los scripts listados a continuación **no forman parte del flujo orquestado por `run_pipeline.R`**. Deben ejecutarse de forma independiente desde RStudio (botón **Source** o `source(...)` en consola), una vez que el pipeline principal haya completado las etapas de las que dependen.

| Script | Cuándo ejecutarlo | Propósito |
|--------|------------------|-----------|
| `13_escalabilidad_subconjuntos.R` | Tras completar los pasos base (matriz RF). | Mide tiempos de ejecución y consumo de RAM para subconjuntos de 1.000 a 15.868 árboles, evaluando la escalabilidad del pipeline. |
| `14_verificacion_PC1_vs_hojas.R` | Tras el PCA (`06c`). | Calcula la correlación entre el score del PC1 y la cobertura taxonómica original, para cuantificar el sesgo de imputación en el espacio de varianza. |
| `15_control_324_arboles_completos.R` | Tras completar el pipeline sobre el corpus completo. | Grupo de control: re-ejecuta clustering y enriquecimiento GO exclusivamente sobre los 324 árboles con 190 especies sin injerto, para evaluar la partición en ausencia de injerto. El control no presenta estructura de clústeres, por lo que no permite confirmar ni descartar que la señal funcional sea intrínseca a la topología. |
| `16_analisis_sensibilidad.R` | Tras el injerto filogenético. | Repite el injerto con el segundo mejor medoide y compara la partición resultante mediante ARI para cuantificar la dependencia del andamiaje elegido. |
| `17_comparacion_ari_smith.R` | Tras el análisis de control de 324 árboles. | Calcula el ARI entre la partición obtenida con la distancia de Robinson-Foulds y la basada en la distancia de información de clúster (Smith, 2020) para el grupo de control. |
| `18_calcular_BHI.R` | Tras el enriquecimiento funcional (`09`). | Calcula el Índice de Homogeneidad Biológica (BHI) de la partición final, cuantificando qué proporción de pares en un mismo clúster comparten al menos una categoría GO. |
| `evaluacion_sesgo.R` | Tras el enriquecimiento funcional (`09`). | Contrasta la cobertura taxonómica original entre clústeres con y sin enriquecimiento biológico (Wilcoxon) para evaluar si el injerto sesga el resultado funcional. |
| `analisis_nodos_aislados.R` | Tras completar el clustering MST-kNN iterativo (`07`). | Identifica los árboles excluidos como nodos aislados del grafo MST-kNN, caracteriza su distribución de cobertura original y evalúa si su exclusión introduce sesgo en el análisis funcional. |

> **Nota:** estos scripts leen desde los archivos en caché generados por el pipeline (`Resultados/cache/`) y escriben sus resultados en `Resultados/Evaluación/`. No modifican ningún insumo del pipeline principal.

---

## 6. Scripts de Verificación y Experimentos (Ejecución Manual)

Los scripts `19` a `30` tampoco forman parte de `run_pipeline.R`. Comprueban que los pasos del pipeline funcionan correctamente y miden cuánto dependen los resultados de las decisiones tomadas. Se ejecutan después del pipeline principal y son independientes entre sí: su número no indica un orden.

```bash
Rscript Scripts/21_experimento_E2_injerto.R
```

| Script | Requiere | Qué hace | Resultados |
|--------|----------|----------|------------|
| `19_verificacion_estructural.R` | `03`, `04`, `08` | Verifica los supuestos sobre el corpus: árboles binarios, soporte de ramas, etiquetas de especies, árboles idénticos y unicidad de los Gene ID y símbolos HGNC. | `verificacion_estructural/` |
| `20_experimento_E1_subdivision.R` (E1) | `05d`, `07`, `08` | Repite la subdivisión con cinco reglas distintas y compara las particiones y los términos GO que produce cada una. Usa g:Profiler. | `E1_subdivision_variantes.xlsx` |
| `21_experimento_E2_injerto.R` (E2) | `03`, `04` | Mide, en 2.000 pares de árboles, cuánto de la distancia Robinson-Foulds viene de la topología y cuánto de las especies injertadas. | `E2_resumen.csv`, `E2_aporte_por_orden.csv` |
| `22_experimento_E3_embedding.R` (E3) | `04`, `05a`, `06c` | Evalúa cuánta información de la matriz de distancias conservan el MDS y el PCA. | `E3_resumen.csv`, `E3_preservacion.csv` |
| `23_experimento_E4_injerto_alto.R` (E4) | `03`–`09` | Excluye los árboles con mucho injerto y repite el agrupamiento, el enriquecimiento y el modelo nulo. El umbral se indica al ejecutarlo: `0.50`, `0.25` o `0.10`. Usa g:Profiler. | `E4_injerto_alto_*.xlsx`, `E4_resumen_*.csv` |
| `24_experimento_E5_kendall_colijn.R` (E5) | `02` | Compara Robinson-Foulds con las distancias de Kendall-Colijn y de información de clúster (CID) en los 324 árboles completos, y mide el costo de cálculo. | `E5_kendall_colijn.xlsx` |
| `26_experimento_E7_validacion_injerto.R` (E7) | `03` | Quita las especies injertadas de cada árbol y comprueba que se recupera la topología original (distancia igual a 0). | `E7_validacion_injerto.xlsx` |
| `27_experimento_E8_validacion_distancia.R` (E8) | `03`, `04` | Revisa la simetría, la diagonal y el rango de la matriz de distancias, y la contrasta con una implementación independiente (`phangorn`) en 10.000 pares. | `E8_validacion_distancia.xlsx` |
| `28_experimento_E9_control_positivo_enriquecimiento.R` (E9) | `08` | Control positivo: enriquece una lista de genes ribosomales y comprueba que aparecen los términos esperados de traducción. Usa g:Profiler. | `E9_control_positivo_enriquecimiento.xlsx` |
| `29_figuras_clara.R` | `05c`, `06a`–`06c` | Dibuja la partición de CLARA sobre las proyecciones UMAP, t-SNE y PCA, sin recalcular el agrupamiento. | `umap_clara_*.png`, `tsne_clara_*.png`, `pca_clara_*.png` |
| `30_verificacion_cambio_valor_p.R` | `08` | Explica por qué el valor p del modelo nulo cambió entre versiones: aplica los cambios de a uno y repite las permutaciones con y sin el mínimo de 3 genes por término (esta última con `--paso3`, unas 2 horas). Usa g:Profiler. | `verificacion_cambio_p_*.csv` |

Los experimentos E1 a E9 guardan sus resultados en `Resultados/Evaluación/experimentos/`; los scripts `19` y `30`, en `Resultados/Evaluación/`, y el `29`, en `Resultados/Minería de datos/`. La numeración salta el `25` (E6), que no existe en esta versión. Los scripts que usan g:Profiler necesitan conexión a internet.

![Diagrama de los experimentos](Diagrama_experimentos.drawio.png)
