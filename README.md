# Modelado de distribución de especies con sesgo de muestreo

Este repositorio contiene el código y las figuras del trabajo final de maestría en Gestión de Datos y Explotación del Conocimiento. El trabajo estudia cómo el sesgo de muestreo de los registros de ciencia ciudadana afecta a los modelos de distribución de especies (SDM), tomando como caso una especie de hongo en la Argentina, *Coprinus comatus*, con registros de GBIF.

El problema de fondo es que las presencias de GBIF no son una muestra aleatoria del territorio: se concentran donde hay gente. Un modelo que aprende de esas presencias puede terminar prediciendo "dónde hay observadores" en lugar de "dónde hay hongo". El trabajo compara distintas formas de tratar ese sesgo y mide qué tan bien funciona cada una con validación cruzada espacial.

## Qué hace el pipeline

1. **Descarga y limpieza de presencias** desde GBIF (filtro por fecha, incertidumbre de coordenadas, recorte a la Argentina, tests de `CoordinateCleaner`).
2. **Capas ambientales** armonizadas a una grilla única de 2,5 minutos de arco (~4,6 km): clima (WorldClim), vegetación (ESA WorldCover, MODIS NDVI, altura de dosel INTA), topografía (Geomorpho90m), suelo (SoilGrids) y antropización (accesibilidad a ciudades e índice de modificación humana).
3. **Selección de variables** por colinealidad (|r| > 0,7) dentro de cada familia de predictores.
4. **Construcción de datasets** presencia-fondo. Se comparan cinco estrategias de generación de puntos de fondo (aleatorio, espacialmente restringido, ambientalmente disímil, tres etapas y *target-group* ponderado por accesibilidad) y tres niveles de rarefacción espacial de las presencias.
5. **Entrenamiento** con tres algoritmos (MaxEnt, Random Forest, XGBoost) bajo validación cruzada por bloques espaciales, con tuneo de hiperparámetros por CV interna.
6. **Evaluación** con TSS, tasa de falsos negativos e índice de Boyce. Como el TSS no es comparable entre estrategias de fondo, se elige un ganador por grupo de estrategias y se usa Boyce como árbitro.
7. **Mapas de predicción**, ensamble por *bootstrap*, explicabilidad con SHAP (global y local) y diagnóstico de autocorrelación espacial de los residuos (I de Moran).

## Estructura del repositorio

```
mcd_tf/
├── r/
│   ├── mcd_trabajo_final.Rproj
│   └── src/                  código del pipeline (R)
├── figuras/                  figuras del informe (PNG/JPG) y los scripts que las generan
├── data/                     datos de entrada y salidas (NO está en el repositorio, ver abajo)
├── mcd_trabajo_final.Rproj
└── README.md
```

### `r/src/`

Cada etapa tiene un script de funciones puras y un *pipeline* que orquesta y escribe en el disco.

| Etapa | Pipeline | Funciones |
|---|---|---|
| Capas ambientales | `prepare_env_layers.R` | `env_layers.R` |
| Presencias y datasets | `dataset_pipeline.R` | `download_gbif.R`, `preprocessing.R`, `utils.R`, `grid_thinning.R`, `build_parallel_sdm_datasets.R` |
| Selección de variables | `env_selection_pipeline.R` | `select_env_vars.R` |
| Entrenamiento | `train_pipeline.R` | `train_models.R`, `evaluate_model.R`, `spatial_cv.R` |
| Tuneo de hiperparámetros | `tune_pipeline.R` | `tune_models.R` |
| Mapas de predicción | `predict_pipeline.R` | `predict_distribution_map.R` |
| Ensamble | `ensemble_pipeline.R` | `ensemble_models.R` |
| Explicabilidad (SHAP) | `xai_pipeline.R` | `xai_shap.R`, `xai_predict.R` |
| Residuos espaciales | `residual_autocorr_pipeline.R` | `residual_autocorrelation.R` |
| Tablas y diagnósticos | `build_final_manifest.R`, `report_algo_summary.R`, `fn_geography.R`, `plot_bg_strategies_map.R` | |

Las etapas se comunican a través de archivos `manifest.csv`: el pipeline de datasets escribe uno, el de entrenamiento lo lee y escribe el suyo con las métricas, y así sucesivamente.

### `figuras/`

Las figuras finales del informe, numeradas como en el texto (`fig_<capítulo>-<n>_<nombre>.png`), junto con los scripts `make_fig*.R` que las producen a partir de `data/outputs/`. El script `stamp_xai_model_titles.py` agrega el título del modelo a las figuras de SHAP.

## Sobre la carpeta `data/`

**`data/` no está subida al repositorio.** Pesa unos 41 GB, sobre todo por las capas ambientales crudas, y está excluida en `.gitignore`. Su estructura es:

```
data/
├── ocurrences/
│   ├── raw/                  descarga de GBIF (la genera dataset_pipeline.R)
│   └── processed/            presencias limpias
├── features/
│   ├── worldclim/            WorldClim 2.1 bioclim 2,5 arc-min (grilla de referencia)
│   ├── vegetation_raw/       ESA WorldCover, MODIS NDVI, altura de dosel INTA
│   ├── topography_raw/       Geomorpho90m (cti, slope, tpi, tri)
│   ├── soil_raw/             SoilGrids 0-5 cm
│   ├── anthropic_raw/        accesibilidad a ciudades y Global Human Modification
│   └── env_2.5m_ar/          capas armonizadas a la grilla (las que usa el modelado)
├── shp/argentina/            límite nacional y provincias (GADM)
└── outputs/
    ├── sdm_parallel/         un directorio por configuración de dataset + manifest.csv
    ├── env_selection/        matrices de correlación y variables seleccionadas
    ├── sdm_models/           modelos, predicciones y métricas por run × algoritmo
    ├── sdm_maps/             mapas de idoneidad y binarios, ganadores
    ├── sdm_ensemble/         media y desvío del ensamble bootstrap
    ├── sdm_xai/              valores SHAP globales y locales
    ├── sdm_residuals/        I de Moran y correlogramas de residuos
    └── occ_eda/              embudo de limpieza y descriptivos de las presencias
```

Para reproducir el trabajo hay que conseguir los insumos crudos y ubicarlos en las rutas de arriba. Las presencias se descargan solas desde GBIF al correr `dataset_pipeline.R`. Las capas ambientales se bajan de sus fuentes (WorldClim, ESA, NASA AppEEARS para MODIS, INTA, y Google Earth Engine para Geomorpho90m, SoilGrids y las capas antrópicas) y `prepare_env_layers.R` las lleva a la grilla común. Todo lo que está en `outputs/` se regenera corriendo el pipeline.

## Cómo correr

Todo se ejecuta desde la raíz del repositorio, porque los scripts usan rutas relativas (`r/src/...`, `data/...`). Orden:

```r
source("r/src/prepare_env_layers.R")     # una sola vez, con los insumos crudos en su lugar
source("r/src/dataset_pipeline.R")       # descarga, limpieza y datasets
source("r/src/env_selection_pipeline.R") # selección de variables
source("r/src/dataset_pipeline.R")       # segunda pasada: materializa los env_sets *_reduced
source("r/src/train_pipeline.R")         # entrenamiento con CV espacial
```

```bash
Rscript r/src/tune_pipeline.R            # tuneo; después re-entrenar con SDM_FORCE=1
Rscript r/src/predict_pipeline.R
Rscript r/src/ensemble_pipeline.R
Rscript r/src/xai_pipeline.R
Rscript r/src/residual_autocorr_pipeline.R
Rscript r/src/build_final_manifest.R
```

Los scripts de la segunda lista deben correrse con `Rscript` directamente (no con `source()`), porque ejecutan su bloque principal solo cuando se invocan como programa.

Los pipelines son idempotentes: si un artefacto ya existe en disco, se saltea. Para forzar el recálculo se usa la variable de entorno `SDM_FORCE=1`. La especie se puede restringir con `SDM_SPECIES="Coprinus comatus"`.

## Dependencias

R (>= 4.2) con: `rgbif`, `CoordinateCleaner`, `sf`, `terra`, `tidyterra`, `blockCV`, `spdep`, `e1071`, `maxnet`, `ranger`, `xgboost`, `pROC`, `fastshap`, `dplyr`, `tidyr`, `purrr`, `readr`, `tibble`, `stringr`, `ggplot2`, `ggbeeswarm`, `patchwork`. GDAL disponible para `sf::gdal_utils`. El script de estampado de figuras usa Python 3 con `Pillow`.
