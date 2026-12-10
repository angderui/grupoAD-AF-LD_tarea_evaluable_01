# Tarea Evaluable 01 - Estabilidad del análisis diferencial con Snakemake  
*Bioinformática y Análisis Genómico - Grado en Bioquímica, 4º curso (2026/2027)*

Flujo de trabajo en Snakemake que compara tejido tumoral y normal de mama (TCGA-BRCA) con la cohorte completa (20 normales y 55 tumorales) y repite el análisis diferencial sobre submuestras aleatorias y balanceadas de 3, 5, 10 y 20 muestras por grupo, para estudiar cuánto de la firma completa se recupera con menos réplicas.

## Grupo
| Miembro | Cuenta de GitHub |
|---|---|
| Ángela del Rocío De La Rosa Ruiz | @angderui |
| Lucía Domínguez García | @Lusipu  |
| Ana Elena Fernández Fernández | @anaelenaff |

## Lenguaje y software utilizado

Todo el flujo está escrito en **Python**. Cada regla declara su propio entorno Conda en `workflow/envs/`:

| Entorno | Reglas | Paquetes principales |
|---|---|---|
| `python.yaml` | preparación de muestras, filtrado de genes DE, figuras, métricas | pandas, numpy, scipy, matplotlib, seaborn |
| `pydeseq2.yaml` | ajuste del modelo de expresión diferencial | PyDESeq2 |
| `gseapy.yaml` | enriquecimiento con Enrichr | gseapy |

Las versiones concretas de cada herramienta quedan registradas al crear los entornos y se citan en la sección de métodos del informe. El entorno mínimo para lanzar Snakemake está en `environment.yml`.

Datos

Los datos son los mismos de la Tarea 02 y se descargan del aula virtual. **No se suben a GitHub**: `data/raw/` está en el `.gitignore`.

Hay que colocar estos dos ficheros, sin descomprimir, en la carpeta `data/raw/` en la raíz del proyecto:

```
data/raw/counts.csv.gz      # conteos crudos: 20502 genes x 75 muestras
data/raw/metadata.csv.gz    # columnas site (tumor/normal) y plate (placa de secuenciación)
```

## Instrucciones de ejecución del flujo
Se necesita Conda y conexión a internet: el enriquecimiento consulta Enrichr y Snakemake descarga los entornos de cada regla la primera vez. La figura del grafo de reglas necesita además Graphviz (`dot`).

```bash
# 1. Clonar el repositorio y entrar en la carpeta
git clone https://github.com/ORGANIZACION/REPOSITORIO.git    # [COMPLETAR]
cd grupoXX_tarea_evaluable_01                                 # [COMPLETAR]

# 2. Colocar los datos (ver apartado anterior)
mkdir -p data/raw
cp /ruta/a/counts.csv.gz /ruta/a/metadata.csv.gz data/raw/

# 3. Crear y activar el entorno mínimo con Snakemake
conda env create -p ./.venv -f environment.yml
conda activate ./.venv

# 4. Ejecutar el flujo desde la raíz del proyecto
snakemake -n                                   # dry-run: qué se va a ejecutar
snakemake                                      # ejecutar
snakemake --rulegraph | dot -Tpng > results/rulegraph.png
snakemake --lint                               # revisar buenas prácticas
```

Desde la raíz del proyecto (el perfil `workflow/profiles/default` activa Conda y 4 núcleos):

```bash
snakemake -n        # dry-run
snakemake           # ejecutar
snakemake --lint    # revisar buenas prácticas
```

El perfil `workflow/profiles/default/config.yaml` activa Conda y fija el número de núcleos, así que basta con lanzar `snakemake`. La primera ejecución tarda más porque Snakemake crea los entornos de cada regla. Si algún análisis se quiere repetir desde cero, se puede forzar con `snakemake --forcerun nombre_de_regla`.

## Configuración

Todos los parámetros del análisis están en `config/config.yaml`; los scripts no contienen rutas ni umbrales fijos.

| Sección | Parámetro | Significado |
|---|---|---|
| `design` | `condition_column`, `test`, `reference` | variable `site`, tumor frente a normal |
| `design` | `covariates` | covariables del modelo (por defecto, `plate`) |
| `design` | `min_residual_df` | grados de libertad residuales mínimos para conservar la covariable `plate` (ver «Decisiones metodológicas») |
| `filter` | `min_count` | un gen se conserva si tiene al menos `min_count` lecturas en tantas muestras como tenga el grupo más pequeño |
| `deseq2` | `alpha`, `lfc_threshold` | un gen es DE si `padj < alpha` y `abs(log2FC) > lfc_threshold` |
| `subsampling` | `sizes`, `seeds` | muestras **por grupo** y semillas de las submuestras |
| `enrichment` | `libraries`, `subsets`, `top_terms` | librerías de Enrichr, análisis sobre los que se hace el enriquecimiento y términos que se dibujan |

Para probar el flujo rápidamente basta con dejar una sola entrada en `sizes` y en `seeds`; el código no cambia.

## Reglas del flujo

| Bloque | Regla | Qué hace |
|---|---|---|
| A | `prepare_full` | alinea los metadatos con la matriz de conteos de la cohorte completa |
| A | `run_deseq2` | filtra genes, ajusta el modelo y exporta la tabla completa de resultados (**la misma regla** sirve para `full` y para todas las submuestras mediante el comodín `{subset}`) |
| A | `filter_de_genes` | selecciona los genes DE |
| A | `plot_volcano`, `plot_ma` | volcano plot y MA plot |
| B | `run_enrichment` | enriquecimiento con Enrichr para cada `{library}` y `{direction}` (up, down) y su figura |
| C | **[COMPLETAR: nombre de la regla de submuestreo]** | genera la tabla de muestras de cada submuestra balanceada con su semilla |
| C | **[COMPLETAR: regla de agregación]** | reúne el número de genes DE de todas las submuestras |
| D | `summary_metrics` | compara los genes DE de cada submuestra con los de la cohorte completa |
| D | `plot_metrics` | figura de cada métrica frente a `n` |
| D | `plot_benchmark` | figura del tiempo de ejecución de DESeq2 frente a `n` |

El grafo de reglas se genera con `snakemake --rulegraph` y aparece en el informe.

## Dónde quedan los resultados

Todo lo que genera el flujo está en `results/`, `logs/` y `benchmarks/`. Las rutas llevan el nombre del análisis: `full` para la cohorte completa y `n{n}_s{seed}` para cada submuestra (por ejemplo, `n5_s3` son 5 tumorales y 5 normales con la semilla 3).

| Qué | Ruta |
|---|---|
| Tabla de muestras de cada análisis | `results/{subset}/samples.tsv` |
| Tabla completa de DESeq2 | `results/{subset}/deseq2/results.tsv` |
| Genes diferencialmente expresados | `results/{subset}/deseq2/de_genes.tsv` |
| Volcano plot y MA plot | `results/{subset}/plots/volcano.png`, `results/{subset}/plots/ma.png` |
| Enriquecimiento (tabla y figura) | `results/{subset}/enrichment/{library}_{direction}.tsv` y `.png` |
| Número de genes DE por submuestra | `results/summary/n_de.tsv` **[COMPLETAR si cambia la ruta]** |
| Métricas frente a la cohorte completa | `results/summary/metrics.tsv` y `results/summary/metrics.png` |
| Tiempo de ejecución frente a `n` | `results/summary/benchmark.png` |
| Grafo de reglas | `results/rulegraph.png` |
| Registro de cada regla | `logs/` |
| Medidas de tiempo y memoria de DESeq2 | `benchmarks/{subset}/deseq2.tsv` |
| Informe | `informe.pdf` |

El enriquecimiento solo se hace sobre los análisis indicados en `enrichment.subsets` del config, porque Enrichr limita el número de peticiones.

## Decisiones metodológicas

- **Filtro de genes:** se calcula de nuevo en cada análisis. Un gen se conserva si tiene al menos `min_count` lecturas en tantas muestras como tenga el grupo más pequeño de ese análisis, no con el criterio de la cohorte completa.
- **Placa de secuenciación (`plate`):** el diseño completo es `~ site + plate`. Con pocas muestras puede ocurrir que una placa se quede sin muestras de un grupo, o que solo aparezca una placa, y entonces el modelo no se puede estimar. `run_deseq2` conserva `plate` solo si la covariable tiene al menos dos niveles y quedan al menos `design.min_residual_df` grados de libertad residuales; en caso contrario ajusta `~ site` y lo registra en el log. El umbral se cambia desde el config. **[COMPLETAR: justificación y, si se estratifica el muestreo por placa, explicarlo aquí]**
- **Métricas:** `n_de`, `sensitivity`, `fdp`, `jaccard` y `spearman_lfc`, definidas en la sección 7 del enunciado. Si una submuestra no detecta ningún gen DE, `fdp` se guarda como `NA`. La correlación de Spearman se calcula sobre los genes con log2FC definido en ambos análisis.

## Contribuciones

El reparto de ramas y tareas es el siguiente. Cada persona ha hecho sus commits desde su propia cuenta de GitHub, con el flujo `develop` y `feature/*` de la Unidad 02.

### Nombre Apellido (@usuario) **[COMPLETAR]**

- **[COMPLETAR]** Preparación de las muestras y regla de DESeq2 para la cohorte completa, tablas de genes DE, volcano plot y MA plot (bloque A).
- **[COMPLETAR]** Enriquecimiento con comodines `{direction}` y `{library}` (bloque B).
- **[COMPLETAR]** Submuestreo con semillas, filtro por submuestra, decisión sobre la placa y tabla agregada (bloque C).
- **[COMPLETAR]** Secciones del informe.
- Ramas: **[COMPLETAR]** (por ejemplo, `feature/submuestreo`)

### Nombre Apellido (@usuario) **[COMPLETAR]**

- Métricas de cada submuestra frente a la cohorte completa (`results/summary/metrics.tsv`): regla `summary_metrics` y script `compute_metrics.py` (bloque D).
- Figura de las métricas frente a `n` con la media y la desviación típica entre semillas (`results/summary/metrics.png`): regla `plot_metrics` y script `plot_metrics.py` (bloque D).
- Directiva `benchmark:` en la regla `run_deseq2` y figura del tiempo de ejecución frente a `n` (`results/summary/benchmark.png`): regla `plot_benchmark` y script `plot_benchmark.py` (bloque D).
- Secciones del informe: **[COMPLETAR]**
- README: **[COMPLETAR]**
- Ramas: `feature/summary-metrics`, `feature/metrics-plot`, `feature/deseq2-benchmark`








## Estructura del proyecto

```
grupoAD-AF-LD_tarea_evaluable01
├── README.md  
├── GITHUB.txt                     # enlace al repositorio
├── informe.pdf
├── environment.yaml               # .yaml del entorno de Conda con Snakemake
├── .gitignore    
├── benchmarks/                    # Rendimiento: un fichero por cada submuestreo y full (benchmarks/{subset}/deseq2.tsv)
├── config/
│   └── config.yaml
├── data/raw                       # Datos crudos: counts.csv.gz y metadata.csv.gz
├── logs/{subset}/                 # un log por regla para cada submuestreo y full
├── results/{subset}/
│   ├── deseq2/                    # de_genes.tsv, results.tsv
│   ├── enrichment/                # enrichment/{library}_{direction}.tsv y enrichment/{library}_{direction}.png
│   ├── plots/                     # volcano, ma
│   ├── summary/                   # metrics.tsv, metrics.png, benchmark.png y /n_de.tsv
│   └── samples.tsv                 
├── workflow/
│   ├── Snakefile                  # rule all + include
│   ├── envs/                      # entornos Conda (gseapy, pydeseq2, python)
│   ├── profiles/default/          # opciones de ejecución por defecto (Conda, 1 núcleo).
│   ├── rules/                     # common, samples, deseq2, plots, enrichment, summary                 
│   └── scripts/                   # un script por regla

Las carpetas benchmarks/, logs/ y results/ son generadas por el flujo.
Los datos crudos no se suben a GitHub, se descargan de la Enseñanza Virtual.