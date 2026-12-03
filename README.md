Pipeline de Clasificación Taxonómica y Análisis Estadístico de Microbioma
1. Objetivo
Este repositorio contiene un pipeline bioinformático automatizado (launcher.sh) diseñado para la clasificación taxonómica de lecturas metagenómicas (archivos FASTQ) mediante Kraken2, seguido de la agregación de matrices de conteo, análisis estadístico diferencial/ecológico en R y generación de un reporte interactivo final en formato HTML.
El flujo de trabajo permite procesar datos de secuenciación single-end o paired-end, extraer abundancias a distintos niveles taxonómicos (especie, género o familia) y evaluar diferencias significativas en la composición microbiana y metabolitos asociados entre condiciones experimentales (como cohortes de Enfermedad de Parkinson o modelos murinos de Alzheimer).

2. Entrada de datos
El pipeline requiere los siguientes archivos y parámetros de entrada según las opciones activadas:
Archivos principales
Directorio de secuencias (-i / --input): Carpeta que contiene los archivos en formato .fastq o .fastq.gz.
Single-end: Un archivo por muestra.
Paired-end: Dos archivos por muestra siguiendo la nomenclatura <SampleID>_R1... y <SampleID>_R2... (el identificador se extrae tomando el texto previo al primer guion bajo _).
Base de datos de Kraken2 (-d / --database): Ruta absoluta al directorio de la base de datos taxonómica indexada para Kraken2 (obligatorio salvo si se utiliza --skip-kraken).
Archivos solicitados de forma interactiva (si se usa --statistics)
Archivo de metadatos (sample-info): Archivo en formato TSV (separado por tabuladores) que relaciona cada muestra con su grupo experimental.
Formato general / Parkinson: Debe incluir las columnas Sample_name y Group (ej. healthy control, Parkinson's disease).
Formato alternativo (modelo Alzheimer en statistics_alzheimer.R): Requiere analysis_accession, sample_accession, group_time, samplename, version, group.
Archivo de metabolitos (metabolite): Archivo tabular (TSV/CSV) que mapea taxones (géneros) con metabolitos asociados para cruzar aquellos que resulten significativamente aumentados.

3. Salidas generadas
Todos los resultados se almacenan en el directorio especificado mediante -o / --output:
Archivos de clasificación y conteos (Bash)
<SampleID>.tsv: Reporte taxonómico individual generado por Kraken2 en formato MPA (MetaPhlAn-style).
<SampleID>_counts.tsv: Conteos extraídos y limpios para el nivel taxonómico seleccionado (species, genus o family).
merged_counts.tsv: Matriz consolidada de conteos con todos los taxones en filas (ID) y las muestras en columnas.
Resultados estadísticos y gráficos (STATS/)
Al ejecutar con --statistics (vía statistics_parkinson.R), se generan dos subcarpetas: * STATS/resultados/: * Matrices filtradas y normalizadas (.rds, .csv). * abundancia_relativa_por_grupo.csv y prevalencia_generos_por_grupo.csv. * resultados_diferencial_completos.csv y tabla_final_generos_robustos.csv (análisis diferencial mediante transformación CLR + test de Wilcoxon con corrección BH-FDR). * indices_diversidad_alfa.csv y estadistica_diversidad_alfa.csv (riqueza observada, Chao1, Shannon y Simpson). * metabolitos_aumentados.tsv: Cruce de géneros con mayor abundancia significativa y sus metabolitos asociados. * STATS/imagenes/: * forest_plot_diferencial.png: Gráfico de bosque con intervalos de confianza de las diferencias CLR. * abundancia_relativa_generos_significativos.png: Diagramas de cajas (boxplots) comparativos por grupo. * heatmap_generos_significativos.png y heatmap_top50_generos.png: Mapas de calor escalados (Z-score). * diversidad_alfa.png: Comparación gráfica de índices de diversidad alfa.
(Nota: El script auxiliar statistics_alzheimer.R genera adicionalmente análisis de diversidad beta con distancias de Bray-Curtis, gráficos PCoA, pruebas PERMANOVA y análisis de dispersión en el directorio de salida).
Reporte final (--report)
report.Rmd y report.html: Documento dinámico compilado en HTML que integra el resumen de ejecución, tablas interactivas filtrables (DT) y las visualizaciones generadas.

4. Dependencias
Herramientas de sistema y bioinformática
Bash (entorno Unix/Linux) con utilidades estándar (awk, sed, grep, paste, cut).
Kraken2: Clasificador taxonómico accesible en el $PATH o mediante ruta manual.
R (≥4.0) con Rscript disponible en el sistema.
Paquetes de R requeridos
ggplot2 (visualización de datos)
pheatmap (generación de mapas de calor)
vegan (cálculo de índices de diversidad alfa y beta, PERMANOVA)
DT (tablas interactivas en HTML)
rmarkdown (renderizado del reporte final report.html)
Puedes instalar las dependencias de R ejecutando en consola:
install.packages(c("ggplot2", "pheatmap", "vegan", "DT", "rmarkdown"))

5. Ejemplos de ejecución
Ejecución completa (Paired-end, nivel de especie, estadística y reporte)
bash launcher.sh \
  -i /ruta/datos_fastq/ \
  -o resultados_estudio/ \
  -t paired-end \
  -d /ruta/kraken2_db/ \
  --taxon species \
  --statistics \
  --report
Ejecución para lecturas Single-end a nivel de familia (sin estadística)
bash launcher.sh \
  --input /ruta/muestras_se/ \
  --output resultados_familia/ \
  --technology single-end \
  --database /ruta/kraken2_db/ \
  --taxon family
Reanudar flujo omitiendo Kraken2 (solo fusión de conteos, estadística y reporte)
bash launcher.sh \
  --input /parkinson_dataset/ \
  --output parkinson_results/ \
  --taxon genus \
  --skip-kraken \
  --statistics \
  --report
Ejecución directa del módulo estadístico alternativo (Modelo Alzheimer)
Rscript statistics_alzheimer.R \
  --input resultados_estudio/merged_counts.tsv \
  --sample-info metadatos_alzheimer.tsv \
  --output resultados_alzheimer_stats/

6. Estructura del código
El repositorio se organiza en torno al script orquestador en Bash y los módulos de análisis estadístico en R:
launcher.sh: Script principal que gestiona los parámetros CLI, valida directorios/dependencias, ejecuta Kraken2, unifica las tablas de conteo, invoca el análisis en R y compila el informe HTML.
statistics_parkinson.R: Módulo estadístico invocado por launcher.sh para control de calidad, filtrado por prevalencia, análisis diferencial (CLR + Wilcoxon), diversidad alfa y generación de figuras.
statistics_alzheimer.R: Módulo estadístico especializado para diseños longitudinales/multifactoriales (group * edad), incluyendo modelos lineales sobre datos CLR, diversidad alfa, ordenación PCoA (Bray-Curtis) y PERMANOVA.

