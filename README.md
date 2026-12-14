# Tarea Evaluable 01 - Estabilidad del análisis diferencial con Snakemake  
*Bioinformática y Análisis Genómico - Grado en Bioquímica, 4º curso (2026/2027)*

Flujo de trabajo en Snakemake que compara tejido tumoral y normal de mama (TCGA-BRCA) con la cohorte completa (20 muestras normales y 55 tumorales) y repite el análisis diferencial sobre submuestras aleatorias y balanceadas de 3, 5, 10 y 20 muestras por grupo, para estudiar cuánto de la firma completa se recupera con menos réplicas.

## Grupo
| Miembro | Cuenta de GitHub |
|---|---|
| Ángela del Rocío De La Rosa Ruiz | @angderui |
| Lucía Domínguez García | @Lusipu  |
| Ana Elena Fernández Fernández | @anaelenaff |

## Lenguaje y software utilizado
Todos los scripts del flujo están escritos en **Python**, utilizando **Snakemake** como gestor de flujos de trabajo y **Conda** como gestor de paquetes y entornos virtuales.


## Instrucciones de ejecución del flujo
Se necesita Conda y conexión a internet: el enriquecimiento consulta Enrichr y Snakemake descarga los entornos de cada regla la primera vez. La figura del grafo de reglas necesita además Graphviz (`dot`).

### 1. Clonar el repositorio de GitHub y entrar en la carpeta

```bash
git clone https://github.com/angderui/grupoAD-AF-LD_tarea_evaluable_01.git     
cd grupoAD-AF-LD_tarea_evaluable_01                              
```

### 2. Colocar los datos crudos
Los datos crudos son los mismos de la Tarea 02 y se descargan del aula virtual. Se trata de dos ficheros, que deberán colocarse en la carpeta `data/raw/` en la raíz del proyecto, sin descomprimir.

```
data/raw/counts.csv.gz      # conteos crudos: 20502 genes x 75 muestras
data/raw/metadata.csv.gz    # columnas site (tumor/normal) y plate (placa de secuenciación)
```

### 3. Crear y activar el entorno mínimo con Snakemake

```bash
conda env create -p ./.venv -f environment.yaml
conda activate ./.venv
```

### 4. Ejecutar el flujo desde la raíz del proyecto
El perfil `workflow/profiles/default/config.yaml` activa Conda y fija el número de núcleos en 4, así que basta con lanzar `snakemake` para la ejecución del proyecto. 

```bash
snakemake -n                                                 # dry-run: qué se va a ejecutar
snakemake                                                    # ejecutar
snakemake --rulegraph | dot -Tpng > results/rulegraph.png    # grafo de reglas
snakemake --lint                                             # revisar buenas prácticas
```

## Estructura del proyecto

```
grupoAD-AF-LD_tarea_evaluable_01
├── README.md  
├── GITHUB.txt                     # enlace al repositorio
├── informe.pdf
├── environment.yaml               # .yaml del entorno de Conda mínimo para lanzar Snakemake
├── .gitignore    
├── benchmarks/                    # Rendimiento: un fichero por cada submuestreo y full (benchmarks/{subset}/deseq2.tsv)
├── config/
│   └── config.yaml                # configuración (parámetros del análisis)
├── data/raw                       # datos crudos: counts.csv.gz y metadata.csv.gz
├── logs/                          # un log por regla para cada submuestreo y full
├── results/                       # generado por el flujo
├── workflow/
│   ├── Snakefile                  # rule all + include
│   ├── envs/                      # entornos Conda (gseapy, pydeseq2, python)
│   ├── profiles/default/          # opciones de ejecución por defecto (Conda, 4 núcleos).
│   ├── rules/                     # common, samples, deseq2, plots, enrichment, summary                 
│   └── scripts/                   # un script por regla
```

## Dónde quedan los resultados
Todo lo que genera el flujo está en `results/`, `logs/` y `benchmarks/`. Las rutas llevan el nombre del análisis: `full` para la cohorte completa y `n{n}_s{seed}` para cada submuestra (por ejemplo, `n5_s3` son 5 muestras tumorales y 5 normales con la semilla 3).

| Resultado | Ruta |
|---|---|
| Tabla de muestras de cada análisis | `results/{subset}/samples.tsv` |
| Tabla completa de DESeq2 | `results/{subset}/deseq2/results.tsv` |
| Genes diferencialmente expresados | `results/{subset}/deseq2/de_genes.tsv` |
| Volcano plot y MA plot para full | `results/full/plots/volcano.png`, `results/full/plots/ma.png` |
| Enriquecimiento (tabla y figura) | `results/{subset}/enrichment/{library}_{direction}.tsv` y `.png` |
| Número de genes DE por submuestra | `results/summary/n_de.tsv` |
| Métricas frente a la cohorte completa | `results/summary/metrics.tsv` y `results/summary/metrics.png` |
| Tiempo de ejecución frente a `n` | `results/summary/benchmark.png` |
| Grafo de reglas | `results/rulegraph.png` |
| Registro de cada regla | `logs/{subset}/` y `logs/summary` |
| Medidas de tiempo y memoria de DESeq2 | `benchmarks/{subset}/deseq2.tsv` |

El enriquecimiento solo se hace sobre los análisis indicados en `enrichment.subsets` del config, porque Enrichr limita el número de peticiones.

## Decisiones metodológicas

- **Filtro de genes:** se calcula de nuevo en cada análisis. Un gen se conserva si tiene al menos `min_count` lecturas en tantas muestras como tenga el grupo más pequeño de ese análisis. En este caso, se elige un umbral de 10 lecturas mínimas para eliminar genes con pocas lecturas, pues suelen deberse a errores de secuenciación o alineamiento y aportan poca información biológica fiable.

- **Placa de secuenciación (`plate`):** el diseño completo es `~ site + plate`. Con pocas muestras puede ocurrir que una placa se quede sin muestras de un grupo, o que solo aparezca una placa, y entonces el modelo no se puede estimar. `run_deseq2` conserva `plate` solo si la covariable tiene al menos dos niveles y quedan al menos `design.min_residual_df` grados de libertad residuales; en caso contrario ajusta `~ site` y lo registra en el log. En este caso, se elige un umbral de tres grados de libertad (`design.min_residual_df = 3`), con la finalidad de asegurar una buena estimación de la dispersión génica con tamaños muestrales reducidos. En consecuencia, el submuestreo se aplica de forma adaptativa: en tamaños muestrales mayores donde se supera este umbral, el muestreo se estratifica por `site` y `plate` para preservar la representación de los lotes; mientras que, en submuestreos pequeños con pocos grados de libertad, se estratifica únicamente por `site` (sin restringir por placa) para garantizar réplicas suficientes en la comparación principal.


## Contribuciones
El reparto de tareas entre los miembros del grupo es el siguiente: 

### Ángela del Rocío De La Rosa Ruiz (@angderui) 
- Estructura inicial del proyecto y conversión del análisis de la Tarea 02 en un flujo de Snakemake para la cohorte completa: `Snakefile`, `common.smk`, `deseq2.smk`, `enrichment.smk` y `plots.smk`, junto con sus scripts asociados (Bloque A y B).
- Lógica de selección de covariable y grados de libertad residuales (`design.min_residual_df`) en el ajuste de expresión diferencial (Bloque C).
- Secciones del informe (Bloque D): Introducción, Materiales y métodos (datos, filtro de genes, diseño del modelo, decisión sobre `plate` y esquema de submuestreo), Resultados y Discusión sobre la expresión diferencial en la cohorte completa y en los submuestreos.

### Lucía Domínguez García (@Lusipu) 
- Generación de submuestras aleatorias y balanceadas por semilla: `prepare_samples` y su script asociado (Bloque C).
- Regla y script de agregación del número de genes diferencialmente expresados en todas las submuestras: `aggregate_n_de` en `summary.smk`y `results/summary/n_de.tsv` (Bloque C)
- Generación del grafo de reglas (Bloque B)
- Secciones del informe (Bloque D): Materiales y métodos (métricas, enriquecimiento, versiones de software y grafo de reglas), además de Resultados y Discusión sobre el enriquecimiento funcional en los subconjuntos seleccionados.

### Ana Elena Fernández Fernández (@anaelenaff) 
- Cálculo de métricas de cada submuestra frente a la cohorte completa (`results/summary/metrics.tsv`): regla `summary_metrics` en  `summary.smk` y script `compute_metrics.py` (Bloque D).
- Figura de las métricas frente a `n` con la media y la desviación típica entre semillas (`results/summary/metrics.png`): regla `plot_metrics` en  `summary.smk` y script `plot_metrics.py` (Bloque D).
- Integración de la directiva `benchmark:` en la regla `run_deseq2` y figura del tiempo de ejecución frente a `n` (`results/summary/benchmark.png`): regla `plot_benchmark` en  `summary.smk` y script `plot_benchmark.py` (Bloque D).
- README.md completo (Bloque A)
- Creación de `GITHUB.txt` con el enlace al repositorio de GitHub.
- Secciones del informe (Bloque D): Resumen, Conclusión, Resultados y Discusión sobre las métricas frente a la cohorte completa, la proporción de falsos descubrimientos y el coste computacional según el tamaño muestral.
