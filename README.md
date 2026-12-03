# Pipeline de Clasificación Taxonómica y Análisis Estadístico de Microbioma

## 1. Descripción general

Este repositorio contiene un pipeline bioinformático automatizado para la clasificación taxonómica de lecturas metagenómicas procedentes de archivos FASTQ mediante **Kraken2**, seguido de la generación de matrices de abundancia, análisis estadísticos diferenciales y ecológicos en R y elaboración de un informe interactivo en formato HTML.

El flujo de trabajo está orquestado mediante el script `launcher.sh`, que permite automatizar las distintas etapas del procesamiento de datos, desde la clasificación taxonómica hasta la interpretación estadística de los resultados.

El pipeline admite datos de secuenciación *single-end* y *paired-end*, y permite obtener perfiles de abundancia a diferentes niveles taxonómicos:

- Especie (`species`).
- Género (`genus`).
- Familia (`family`).

Además, incorpora módulos estadísticos especializados para evaluar diferencias en la composición microbiana, diversidad y metabolitos asociados entre distintas condiciones experimentales, como cohortes de pacientes con enfermedad de Parkinson o modelos murinos de enfermedad de Alzheimer.

## 2. Objetivos del proyecto

Los principales objetivos del pipeline son:

1. Automatizar la clasificación taxonómica de lecturas metagenómicas mediante Kraken2.
2. Obtener tablas de conteos individuales y matrices consolidadas de abundancia microbiana.
3. Evaluar diferencias en la composición taxonómica entre grupos experimentales.
4. Identificar géneros bacterianos diferencialmente abundantes mediante métodos estadísticos.
5. Analizar la diversidad microbiana alfa y beta.
6. Relacionar los géneros significativamente aumentados con metabolitos asociados.
7. Generar representaciones gráficas que faciliten la interpretación de los resultados.
8. Elaborar un informe HTML interactivo que integre los resultados y las visualizaciones del análisis.

## 3. Entrada de datos

El pipeline requiere distintos archivos y parámetros de entrada, dependiendo de las etapas que se deseen ejecutar.

### 3.1. Archivos FASTQ

El directorio de secuencias se proporciona mediante el parámetro `-i` o `--input`.

Se admiten archivos con las siguientes extensiones:

- `.fastq`
- `.fastq.gz`

Se contemplan dos modalidades de secuenciación:

**Single-end**

Cada muestra está representada por un único archivo FASTQ.

**Paired-end**

Cada muestra está representada por dos archivos correspondientes a las lecturas forward y reverse, identificados mediante la nomenclatura `_R1` y `_R2`.

El identificador de muestra se obtiene tomando el texto anterior al primer guion bajo (`_`).

### 3.2. Base de datos de Kraken2

La base de datos taxonómica indexada de Kraken2 se especifica mediante el parámetro `-d` o `--database`.

Se debe proporcionar la ruta absoluta al directorio que contiene la base de datos.

Este parámetro es obligatorio, salvo cuando se utiliza la opción `--skip-kraken`, que permite omitir la clasificación taxonómica y trabajar directamente con resultados previamente generados.

### 3.3. Archivo de metadatos

Cuando se activa el análisis estadístico mediante `--statistics`, se solicita un archivo de metadatos que relaciona las muestras con sus respectivos grupos experimentales.

El formato requerido depende del módulo estadístico utilizado.

**Formato general / Parkinson**

El archivo debe estar delimitado por tabuladores (TSV) e incluir las siguientes columnas:

| Columna | Descripción |
|---|---|
| `Sample_name` | Identificador de la muestra. |
| `Group` | Grupo experimental al que pertenece la muestra. |

Ejemplos de grupos:

- Healthy control.
- Parkinson's disease.

**Formato alternativo / Alzheimer**

El módulo `statistics_alzheimer.R` utiliza un formato de metadatos específico que requiere las siguientes columnas:

| Columna | Descripción |
|---|---|
| `analysis_accession` | Identificador de la serie o análisis. |
| `sample_accession` | Identificador de acceso de la muestra. |
| `group_time` | Variable que representa el grupo y/o tiempo experimental. |
| `samplename` | Nombre de la muestra utilizado en el análisis. |
| `version` | Versión o identificador del conjunto de datos. |
| `group` | Grupo experimental. |

### 3.4. Archivo de metabolitos

El pipeline permite incorporar un archivo tabular de metabolitos, en formato TSV o CSV, que relaciona determinados géneros microbianos con sus metabolitos asociados.

Este archivo se utiliza para cruzar los géneros que presentan un incremento significativo de abundancia con sus metabolitos correspondientes.

## 4. Funcionamiento del pipeline

El flujo de trabajo se organiza en varias etapas consecutivas, gestionadas desde el script principal `launcher.sh`.

### 4.1. Clasificación taxonómica mediante Kraken2

En primer lugar, se procesan los archivos FASTQ mediante Kraken2 para asignar las lecturas metagenómicas a los diferentes grupos taxonómicos.

La clasificación se realiza utilizando la base de datos proporcionada por el usuario y teniendo en cuenta la modalidad de secuenciación seleccionada.

Como resultado, se generan archivos individuales de clasificación taxonómica en formato MPA (*MetaPhlAn-style*).

### 4.2. Extracción y consolidación de conteos

A partir de los resultados de Kraken2, el pipeline extrae los conteos correspondientes al nivel taxonómico seleccionado:

- Especie.
- Género.
- Familia.

Posteriormente, se generan archivos individuales de conteos para cada muestra y se consolidan en una única matriz.

El archivo resultante es `merged_counts.tsv`, que contiene todos los taxones identificados en las filas y las muestras en las columnas.

### 4.3. Análisis estadístico en R

Cuando se activa la opción `--statistics`, el pipeline ejecuta el módulo estadístico correspondiente.

Se dispone de dos módulos especializados:

- `statistics_parkinson.R`: análisis de abundancia diferencial y diversidad microbiana, orientado a comparaciones entre grupos.
- `statistics_alzheimer.R`: análisis estadístico adaptado a diseños longitudinales y multifactoriales.

Estos módulos permiten evaluar cambios en la composición microbiana, identificar taxones diferencialmente abundantes y estudiar patrones de diversidad.

### 4.4. Generación del informe HTML

Finalmente, mediante la opción `--report`, se ejecuta el proceso de renderizado del documento `report.Rmd`.

El informe integra los principales resultados obtenidos durante el análisis, incluyendo tablas interactivas mediante el paquete `DT` y las visualizaciones generadas por los módulos estadísticos.

El resultado final es un documento `report.html` que permite explorar e interpretar los resultados de forma estructurada.

## 5. Análisis estadísticos implementados

### 5.1. Análisis de abundancia diferencial

El módulo `statistics_parkinson.R` implementa un análisis de abundancia diferencial basado en:

1. Filtrado de taxones según su prevalencia.
2. Transformación de los datos mediante *Centered Log-Ratio* (CLR).
3. Comparación entre grupos mediante el test de Wilcoxon.
4. Corrección por comparaciones múltiples mediante el procedimiento Benjamini-Hochberg (BH-FDR).

Este procedimiento permite identificar géneros con diferencias significativas de abundancia entre las condiciones experimentales.

Los resultados incluyen estimaciones de las diferencias en abundancia transformada, intervalos de confianza y valores de significación ajustados.

### 5.2. Análisis de diversidad alfa

Se calculan distintos índices ecológicos para caracterizar la diversidad microbiana dentro de cada muestra:

| Índice | Descripción |
|---|---|
| Riqueza observada (*Observed richness*) | Número de taxones detectados. |
| Chao1 | Estimación de la riqueza taxonómica, considerando los taxones poco frecuentes. |
| Shannon | Índice que combina riqueza y equidad de abundancias. |
| Simpson | Medida de diversidad que considera la dominancia relativa de los taxones. |

Los índices se comparan entre grupos experimentales para evaluar posibles diferencias en la estructura de las comunidades microbianas.

### 5.3. Análisis de diversidad beta

El módulo `statistics_alzheimer.R` incorpora análisis adicionales para estudiar las diferencias en composición microbiana entre muestras.

Las principales técnicas implementadas son:

- **Distancia de Bray-Curtis:** cuantificación de las diferencias en composición y abundancia entre comunidades microbianas.
- **PCoA (Principal Coordinates Analysis):** representación de las relaciones de similitud y disimilitud entre muestras en un espacio de menor dimensionalidad.
- **PERMANOVA:** evaluación de diferencias globales en la composición microbiana entre grupos experimentales.
- **Análisis de dispersión:** evaluación de la homogeneidad de la dispersión intragrupo, necesaria para interpretar adecuadamente los resultados de PERMANOVA.

### 5.4. Análisis de metabolitos asociados

El pipeline permite relacionar los géneros significativamente aumentados con los metabolitos asociados descritos en el archivo de entrada.

El resultado es un archivo que contiene las correspondencias entre los taxones identificados como diferencialmente abundantes y sus metabolitos asociados.

Este análisis facilita la exploración de posibles relaciones entre la composición microbiana y los perfiles metabólicos de las condiciones experimentales.

## 6. Estructura de las salidas

Todos los resultados se almacenan en el directorio especificado mediante el parámetro `-o` o `--output`.

### 6.1. Archivos de clasificación y conteos

En el directorio principal se generan los siguientes archivos:

| Archivo | Descripción |
|---|---|
| `*.tsv` | Resultados individuales de clasificación taxonómica en formato MPA. |
| `*_counts.tsv` | Conteos taxonómicos individuales y depurados según el nivel seleccionado. |
| `merged_counts.tsv` | Matriz consolidada de conteos de todas las muestras. |

### 6.2. Resultados estadísticos

Cuando se ejecuta el pipeline con `--statistics`, se genera el directorio `STATS/`, organizado en dos subdirectorios principales:

```text
STATS/
├── resultados/
└── imagenes/
```

#### Directorio `STATS/resultados/`

Contiene las matrices procesadas, tablas estadísticas y resultados de los análisis.

| Archivo | Descripción |
|---|---|
| `*.rds` | Objetos de R con matrices y resultados intermedios del análisis. |
| `*.csv` | Tablas de resultados y matrices procesadas. |
| `abundancia_relativa_por_grupo.csv` | Abundancias relativas de los taxones agrupadas por condición experimental. |
| `prevalencia_generos_por_grupo.csv` | Prevalencia de los géneros en los distintos grupos. |
| `resultados_diferencial_completos.csv` | Resultados completos del análisis diferencial. |
| `tabla_final_generos_robustos.csv` | Tabla de géneros identificados como diferencialmente abundantes y robustos según los criterios del análisis. |
| `indices_diversidad_alfa.csv` | Valores de los índices de diversidad alfa por muestra. |
| `estadistica_diversidad_alfa.csv` | Resultados estadísticos de las comparaciones de diversidad alfa. |
| `metabolitos_aumentados.tsv` | Correspondencias entre géneros significativamente aumentados y metabolitos asociados. |

En el caso del módulo de Alzheimer, también se generan resultados adicionales relacionados con la diversidad beta, las distancias de Bray-Curtis, la ordenación PCoA, PERMANOVA y el análisis de dispersión.

#### Directorio `STATS/imagenes/`

Contiene las representaciones gráficas generadas durante el análisis:

| Archivo | Descripción |
|---|---|
| `forest_plot_diferencial.png` | Gráfico de bosque con las diferencias CLR e intervalos de confianza. |
| `abundancia_relativa_generos_significativos.png` | Diagramas de cajas que comparan la abundancia relativa de los géneros significativos entre grupos. |
| `heatmap_generos_significativos.png` | Mapa de calor de los géneros identificados como significativos. |
| `heatmap_top50_generos.png` | Mapa de calor de los 50 géneros principales. |
| `diversidad_alfa.png` | Representación gráfica de los índices de diversidad alfa entre grupos. |

Los mapas de calor se generan utilizando valores escalados mediante Z-score, lo que facilita la comparación de los patrones de abundancia entre muestras.

### 6.3. Informe final

Cuando se activa la opción `--report`, se generan los siguientes archivos:

| Archivo | Descripción |
|---|---|
| `report.Rmd` | Documento fuente en R Markdown que integra los resultados del análisis. |
| `report.html` | Informe final interactivo en formato HTML. |

El informe permite consultar los principales resultados, visualizar los gráficos generados y explorar tablas mediante herramientas interactivas y filtrables de `DT`.

## 7. Dependencias y requisitos del sistema

Para ejecutar correctamente el pipeline es necesario disponer de un entorno Unix/Linux con las herramientas bioinformáticas y estadísticas correspondientes.

### 7.1. Herramientas de sistema

| Dependencia | Requisito |
|---|---|
| Bash | Intérprete de comandos para ejecutar `launcher.sh`. |
| AWK | Procesamiento y manipulación de archivos tabulares. |
| sed | Edición y transformación de texto. |
| grep | Búsqueda y filtrado de patrones. |
| paste | Unión de archivos por columnas. |
| cut | Extracción de campos y columnas. |

### 7.2. Herramientas bioinformáticas

**Kraken2**

Clasificador taxonómico utilizado para asignar las lecturas metagenómicas a los diferentes taxones.

Debe estar disponible en el `PATH` del sistema o mediante una ruta accesible desde el entorno de ejecución.

### 7.3. Entorno R

Se requiere:

- R versión 4.0 o superior.
- `Rscript` disponible en el sistema.

Los siguientes paquetes de R son necesarios para ejecutar los análisis estadísticos y generar los informes:

| Paquete | Funcionalidad |
|---|---|
| `ggplot2` | Generación de gráficos estadísticos. |
| `pheatmap` | Elaboración de mapas de calor. |
| `vegan` | Análisis de diversidad alfa y beta, distancias ecológicas y PERMANOVA. |
| `DT` | Generación de tablas interactivas en HTML. |
| `rmarkdown` | Renderizado de documentos R Markdown. |

La instalación de las dependencias se puede realizar desde una sesión de R mediante:

```r
install.packages(c(
  "ggplot2",
  "pheatmap",
  "vegan",
  "DT",
  "rmarkdown"
))
```

## 8. Ejemplos de ejecución

### 8.1. Ejecución completa: paired-end, nivel de especie, estadísticas y reporte

```bash
bash launcher.sh \
  -i /ruta/datos_fastq/ \
  -o resultados_estudio/ \
  -t paired-end \
  -d /ruta/kraken2_db/ \
  --taxon species \
  --statistics \
  --report
```

Esta ejecución realiza el procesamiento completo de las muestras, incluyendo:

1. Clasificación taxonómica mediante Kraken2.
2. Extracción de conteos a nivel de especie.
3. Consolidación de las matrices de conteos.
4. Análisis estadístico.
5. Generación de gráficos.
6. Elaboración del informe HTML.

### 8.2. Ejecución single-end a nivel de familia sin análisis estadístico

```bash
bash launcher.sh \
  --input /ruta/muestras_se/ \
  --output resultados_familia/ \
  --technology single-end \
  --database /ruta/kraken2_db/ \
  --taxon family
```

Esta modalidad permite obtener los perfiles taxonómicos y las matrices de conteos a nivel de familia, sin ejecutar los módulos estadísticos ni generar el informe final.

### 8.3. Reanudación del análisis omitiendo Kraken2

```bash
bash launcher.sh \
  --input /parkinson_dataset/ \
  --output parkinson_results/ \
  --taxon genus \
  --skip-kraken \
  --statistics \
  --report
```

Esta opción permite continuar el procesamiento a partir de resultados de clasificación previamente generados.

Se omite la ejecución de Kraken2 y se realizan las etapas posteriores de consolidación de conteos, análisis estadístico y generación del informe.

### 8.4. Ejecución directa del módulo estadístico para Alzheimer

```bash
Rscript statistics_alzheimer.R \
  --input resultados_estudio/merged_counts.tsv \
  --sample-info metadatos_alzheimer.tsv \
  --output resultados_alzheimer_stats/
```

Esta modalidad permite ejecutar directamente el módulo estadístico especializado para el modelo de Alzheimer, utilizando una matriz de conteos previamente generada y un archivo de metadatos específico.

## 9. Estructura del repositorio

El repositorio se organiza en torno a un script principal de orquestación y dos módulos estadísticos especializados.

```text
repository/
│
├── launcher.sh
│
├── statistics_parkinson.R
│
├── statistics_alzheimer.R
│
├── report.Rmd
│
├── datos_fastq/
│   ├── sample1_R1.fastq.gz
│   ├── sample1_R2.fastq.gz
│   ├── sample2_R1.fastq.gz
│   └── sample2_R2.fastq.gz
│
└── resultados/
    ├── merged_counts.tsv
    │
    ├── STATS/
    │   ├── resultados/
    │   └── imagenes/
    │
    └── report.html
```

### Descripción de los principales scripts

**`launcher.sh`**

Script principal encargado de gestionar la ejecución del pipeline. Sus principales responsabilidades son:

- Interpretación de los parámetros de línea de comandos.
- Validación de los directorios y dependencias.
- Ejecución de Kraken2.
- Extracción y consolidación de conteos taxonómicos.
- Invocación de los módulos estadísticos en R.
- Generación del informe HTML.

**`statistics_parkinson.R`**

Módulo estadístico orientado al análisis de microbiomas en estudios de Parkinson. Incluye:

- Control de calidad y filtrado por prevalencia.
- Normalización y transformación CLR.
- Análisis diferencial mediante Wilcoxon.
- Corrección de significación mediante BH-FDR.
- Análisis de diversidad alfa.
- Generación de gráficos estadísticos.
- Asociación de géneros aumentados con metabolitos.

**`statistics_alzheimer.R`**

Módulo estadístico especializado en diseños longitudinales y multifactoriales aplicados a modelos de Alzheimer. Incluye:

- Análisis de abundancia diferencial mediante modelos lineales sobre datos transformados con CLR.
- Evaluación de efectos de grupo y edad.
- Análisis de diversidad alfa.
- Cálculo de distancias de Bray-Curtis.
- Ordenación mediante PCoA.
- Evaluación de diferencias entre grupos mediante PERMANOVA.
- Análisis de dispersión intragrupo.

**`report.Rmd`**

Documento fuente utilizado para integrar los resultados del pipeline y generar el informe final en formato HTML.

## 10. Consideraciones metodológicas

El pipeline integra diferentes estrategias de procesamiento y análisis estadístico que deben interpretarse teniendo en cuenta las características de los datos metagenómicos.

- **Datos composicionales:** las abundancias relativas de microbiomas presentan una naturaleza composicional. Por ello, se incorpora la transformación CLR para determinados análisis diferenciales.
- **Filtrado por prevalencia:** permite reducir la influencia de taxones poco frecuentes y mejorar la robustez de las comparaciones.
- **Comparaciones múltiples:** se aplica la corrección BH-FDR para controlar la tasa de falsos descubrimientos.
- **Diversidad microbiana:** los índices alfa y las distancias beta permiten estudiar diferentes dimensiones de la estructura de las comunidades.
- **Diseños experimentales:** la selección del módulo estadístico debe corresponderse con la estructura de los metadatos y el diseño del estudio.
- **Interpretación biológica:** la identificación de asociaciones entre géneros y metabolitos permite generar hipótesis sobre posibles relaciones funcionales, pero no demuestra por sí misma causalidad ni actividad metabólica.

## 11. Resumen del flujo de trabajo

El funcionamiento general del pipeline puede resumirse mediante el siguiente esquema:

```text
              ARCHIVOS FASTQ
                     |
                     v
             CONTROL DE ENTRADA
                     |
                     v
             CLASIFICACIÓN KRAKEN2
                     |
                     v
          EXTRACCIÓN DE CONTEOS TAXONÓMICOS
                     |
                     v
             MERGE DE LAS MUESTRAS
                     |
                     v
              merged_counts.tsv
                     |
                     v
             ANÁLISIS ESTADÍSTICO
                     |
          +----------+----------+
          |                     |
          v                     v
  statistics_parkinson.R  statistics_alzheimer.R
          |                     |
          v                     v
   Abundancia diferencial  Modelos multifactoriales
   Diversidad alfa         Diversidad alfa y beta
   Metabolitos             PCoA y PERMANOVA
          |                     |
          +----------+----------+
                     |
                     v
             RESULTADOS Y FIGURAS
                     |
                     v
                REPORT.RMD
                     |
                     v
                REPORT.HTML
```

## 12. Conclusión

Este proyecto proporciona una solución automatizada e integradora para el procesamiento y análisis estadístico de datos metagenómicos, combinando herramientas de clasificación taxonómica, análisis ecológico y estadística diferencial.

La integración de Kraken2 con módulos especializados en R permite pasar de las lecturas de secuenciación originales a la identificación de patrones de composición microbiana y diferencias entre condiciones experimentales.

La disponibilidad de dos módulos estadísticos diferenciados facilita su aplicación a diseños experimentales de distinta naturaleza, incluyendo estudios de comparación entre cohortes y modelos longitudinales o multifactoriales.

Finalmente, la generación automática de gráficos y de un informe HTML interactivo facilita la exploración, interpretación y comunicación de los resultados.

En conjunto, el pipeline constituye una herramienta reproducible y modular para el análisis de microbiomas, con potencial aplicación en estudios de enfermedades neurodegenerativas, como Parkinson y Alzheimer, y en otros contextos de investigación metagenómica.

---

> **Nota:** Esta documentación describe las funcionalidades indicadas para el repositorio. Los nombres de parámetros, archivos y resultados deben corresponderse con la implementación efectiva de los scripts.
