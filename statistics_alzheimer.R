rm(list = ls())

# ============================================================
# PARSEO DE ARGUMENTOS DE LÍNEA DE COMANDOS
# ============================================================

parse_cli_args <- function(args) {
  res <- list(
    input = NULL,
    sample_info = NULL,
    output = NULL
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]

    if (arg == "--input" && i < length(args)) {
      res$input <- args[i + 1L]
      i <- i + 2L
    } else if (grepl("^--input=", arg)) {
      res$input <- sub("^--input=", "", arg)
      i <- i + 1L
    } else if (arg == "--sample-info" && i < length(args)) {
      res$sample_info <- args[i + 1L]
      i <- i + 2L
    } else if (grepl("^--sample-info=", arg)) {
      res$sample_info <- sub("^--sample-info=", "", arg)
      i <- i + 1L
    } else if (arg == "--output" && i < length(args)) {
      res$output <- args[i + 1L]
      i <- i + 2L
    } else if (grepl("^--output=", arg)) {
      res$output <- sub("^--output=", "", arg)
      i <- i + 1L
    } else {
      stop(paste0("Argumento no reconocido o incompleto: ", arg))
    }
  }

  if (is.null(res$input) || !nzchar(res$input)) {
    stop("Falta el argumento obligatorio --input <ruta_counts.tsv>")
  }
  if (is.null(res$sample_info) || !nzchar(res$sample_info)) {
    stop("Falta el argumento obligatorio --sample-info <ruta_sampleinfo.tsv>")
  }
  if (is.null(res$output) || !nzchar(res$output)) {
    stop("Falta el argumento obligatorio --output <directorio_salida>")
  }

  res
}

opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))

ruta_counts <- opts$input
ruta_metadata <- opts$sample_info
output_dir <- opts$output

stopifnot(file.exists(ruta_counts))
stopifnot(file.exists(ruta_metadata))

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

out_path <- function(...) {
  file.path(output_dir, ...)
}

# ============================================================
# TFM: microbiota intestinal de ratones WT vs ADLP
# BLOQUE 1.1: entorno
# ============================================================

set.seed(123)

cat("R version:", R.version.string, "\n")
cat("Directorio de salida:", normalizePath(output_dir, mustWork = FALSE), "\n")

# ============================================================
# BLOQUE 1.2: importar los datos
# ============================================================

counts_df <- read.delim(
  ruta_counts,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- read.delim(
  ruta_metadata,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# ============================================================
# BLOQUE 1.3: revisión de los datos
# ============================================================

dim(counts_df)
dim(metadata)

names(counts_df)
names(metadata)

stopifnot("ID" %in% names(counts_df))

columnas_metadata <- c(
  "analysis_accession", "sample_accession",
  "group_time", "samplename", "version", "group"
)

stopifnot(all(columnas_metadata %in% names(metadata)))
stopifnot(!anyDuplicated(names(counts_df)[-1]))
stopifnot(!anyDuplicated(metadata$samplename))
stopifnot(!anyDuplicated(counts_df$ID))

matriz_df <- counts_df[, -1, drop = FALSE]
stopifnot(all(vapply(matriz_df, is.numeric, logical(1))))

matriz_original <- as.matrix(matriz_df)
storage.mode(matriz_original) <- "numeric"

stopifnot(all(is.finite(matriz_original)))
stopifnot(all(matriz_original >= 0))
stopifnot(all(matriz_original == floor(matriz_original)))

sum(is.na(counts_df))
sum(is.na(metadata))

table(metadata$group, useNA = "ifany")

# ============================================================
# BLOQUE 1.4: comprobar correspondencia entre muestras
# ============================================================

muestras_counts <- names(counts_df)[-1]
muestras_metadata <- metadata$samplename

setdiff(muestras_counts, muestras_metadata)
setdiff(muestras_metadata, muestras_counts)
setequal(muestras_counts, muestras_metadata)
identical(muestras_counts, muestras_metadata)

# ============================================================
# BLOQUE 1.5: crear y alinear la matriz de conteos
# ============================================================

counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- counts_df$ID
storage.mode(counts) <- "integer"

counts <- counts[, metadata$samplename, drop = FALSE]

stopifnot(identical(colnames(counts), metadata$samplename))
dim(counts)
head(colnames(counts))
head(metadata$samplename)
counts[1:5, 1:5]

# ============================================================
# BLOQUE 1.6A: inspeccionar la matriz original
# ============================================================

cat("Número de géneros:", nrow(counts), "\n")
cat("Número de muestras:", ncol(counts), "\n")

total_ceros <- sum(counts == 0)
total_valores <- length(counts)

cat("Total de ceros:", total_ceros, "\n")
cat("Porcentaje de ceros:",
    round(100 * total_ceros / total_valores, 2), "%\n")

# ============================================================
# BLOQUE 1.6B: abundancia y prevalencia
# ============================================================

abundancia_total <- rowSums(counts)
prevalencia <- rowSums(counts > 0)
prevalencia_pct <- 100 * prevalencia / ncol(counts)

tabla_generos <- data.frame(
  genero = rownames(counts),
  abundancia_total = abundancia_total,
  muestras_detectado = prevalencia,
  prevalencia_pct = round(prevalencia_pct, 2),
  stringsAsFactors = FALSE
)

head(tabla_generos[order(-tabla_generos$abundancia_total), ], 15)
head(tabla_generos[order(tabla_generos$abundancia_total), ], 15)

summary(tabla_generos$abundancia_total)
summary(tabla_generos$prevalencia_pct)

# ============================================================
# BLOQUE 1.6C: distribución de abundancia y prevalencia
# ============================================================

library(ggplot2)

p_abundancia <- ggplot(
  tabla_generos,
  aes(x = log10(abundancia_total + 1))
) +
  geom_histogram(bins = 40, color = "white") +
  labs(
    title = "Distribución de la abundancia total por género",
    x = "log10(conteos totales + 1)",
    y = "Número de géneros"
  ) +
  theme_bw(base_size = 12)

print(p_abundancia)

p_prevalencia <- ggplot(
  tabla_generos,
  aes(x = prevalencia)
) +
  geom_histogram(
    binwidth = 1,
    boundary = -0.5,
    color = "white"
  ) +
  scale_x_continuous(breaks = seq(0, ncol(counts), by = 4)) +
  labs(
    title = "Prevalencia de los géneros bacterianos",
    x = "Número de muestras con conteo > 0",
    y = "Número de géneros"
  ) +
  theme_bw(base_size = 12)

print(p_prevalencia)

ggsave(
  out_path("QC_distribucion_abundancia.png"),
  p_abundancia, width = 7, height = 5, dpi = 300
)

ggsave(
  out_path("QC_distribucion_prevalencia.png"),
  p_prevalencia, width = 7, height = 5, dpi = 300
)

# ============================================================
# BLOQUE 1.6D: identificar filas con abundancia total cero
# ============================================================

ids_sospechosos <- rownames(counts)[rowSums(counts) == 0]

cat("Número de filas con abundancia total cero:", length(ids_sospechosos), "\n")

if (length(ids_sospechosos) > 0) {
  cat("Identificadores detectados:\n")
  print(ids_sospechosos)
} else {
  cat("No se han encontrado filas con abundancia total cero.\n")
}

# ============================================================
# BLOQUE 1.7: excluir identificadores sospechosos
# ============================================================

if (!exists("ids_sospechosos")) {
  stop("No existe ids_sospechosos. Ejecuta primero el bloque 1.6D.")
}

ids_presentes <- intersect(ids_sospechosos, rownames(counts))

counts_qc <- counts[
  !rownames(counts) %in% ids_presentes,
  ,
  drop = FALSE
]

cat("Número de filas originales:", nrow(counts), "\n")
cat("Número de filas excluidas:", length(ids_presentes), "\n")
cat("Número de filas tras el control de calidad:", nrow(counts_qc), "\n")

stopifnot(!any(rownames(counts_qc) %in% ids_presentes))
stopifnot(identical(colnames(counts_qc), colnames(counts)))
stopifnot(nrow(counts_qc) == nrow(counts) - length(ids_presentes))

dim(counts_qc)

# ============================================================
# BLOQUE 1.8: filtrar géneros de baja abundancia
# ============================================================

stopifnot(exists("counts_qc"))

abundancia_total_qc <- rowSums(counts_qc)
prevalencia_qc <- rowSums(counts_qc > 0)

min_muestras <- 4
min_conteos <- 20

mantener <- (
  prevalencia_qc >= min_muestras &
    abundancia_total_qc >= min_conteos
)

counts_filt <- counts_qc[mantener, , drop = FALSE]

cat("Géneros antes del filtrado:", nrow(counts_qc), "\n")
cat("Géneros conservados:", nrow(counts_filt), "\n")
cat("Géneros eliminados:", sum(!mantener), "\n")
cat(
  "Porcentaje conservado:",
  round(100 * nrow(counts_filt) / nrow(counts_qc), 2),
  "%\n"
)

stopifnot(ncol(counts_filt) == ncol(counts_qc))
stopifnot(identical(colnames(counts_filt), colnames(counts_qc)))
stopifnot(all(rowSums(counts_filt > 0) >= min_muestras))
stopifnot(all(rowSums(counts_filt) >= min_conteos))

# ============================================================
# BLOQUE 1.8B: exportar la matriz filtrada
# ============================================================

tabla_exportar <- data.frame(
  ID = rownames(counts_filt),
  counts_filt,
  check.names = FALSE
)

write.table(
  tabla_exportar,
  file = out_path("merged_counts_filtrados.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

saveRDS(counts_filt, out_path("counts_filtrados.rds"))
file.exists(out_path("merged_counts_filtrados.tsv"))

# ============================================================
# BLOQUE 1.9: control de calidad tras el filtrado
# ============================================================

qc_profundidad <- data.frame(
  muestra = colnames(counts_qc),
  antes = colSums(counts_qc),
  despues = colSums(counts_filt),
  stringsAsFactors = FALSE
)

qc_profundidad$porcentaje_retenido <- 100 * qc_profundidad$despues / qc_profundidad$antes

summary(qc_profundidad$antes)
summary(qc_profundidad$despues)
summary(qc_profundidad$porcentaje_retenido)

qc_profundidad$muestra[qc_profundidad$despues == 0]

qc_profundidad_orden <- qc_profundidad[order(qc_profundidad$porcentaje_retenido), ]
head(qc_profundidad_orden, 10)

write.csv(
  qc_profundidad,
  out_path("QC_profundidad_antes_despues.csv"),
  row.names = FALSE
)

# ============================================================
# BLOQUE 1.10: preparar edad y comprobar el diseño
# ============================================================

extraer_edad <- function(x) {
  m <- regexpr("^[246](?=-mo)", x, perl = TRUE)
  out <- rep(NA_character_, length(x))
  idx <- which(m > 0)
  out[idx] <- regmatches(x, m)
  out
}

metadata$edad <- factor(
  extraer_edad(metadata$group_time),
  levels = c("2", "4", "6")
)

metadata$group <- factor(
  metadata$group,
  levels = c("WT", "ADLP")
)

stopifnot(!anyNA(metadata$edad))
stopifnot(!anyNA(metadata$group))

tabla_diseno <- with(metadata, table(edad, group))
print(tabla_diseno)

stopifnot(identical(colnames(counts_filt), metadata$samplename))
head(metadata[, c("samplename", "group_time", "edad", "group")])

# ============================================================
# BLOQUE 1.11: identificar los géneros más frecuentes
# ============================================================

stopifnot(identical(colnames(counts_filt), metadata$samplename))

abund_rel_frec <- sweep(
  counts_filt,
  MARGIN = 2,
  STATS = colSums(counts_filt),
  FUN = "/"
)

abundancia_rel_media <- rowMeans(abund_rel_frec)

top_n <- min(100, nrow(counts_filt))

generos_top100 <- names(
  sort(abundancia_rel_media, decreasing = TRUE)
)[seq_len(top_n)]

counts_top100 <- counts_filt[generos_top100, , drop = FALSE]
abund_rel_top100 <- abund_rel_frec[generos_top100, , drop = FALSE]

cat("Géneros analizados:", nrow(counts_top100), "\n")

prevalencia_top100 <- rowSums(counts_top100 > 0)
prevalencia_pct_top100 <- 100 * prevalencia_top100 / ncol(counts_top100)

tabla_top100 <- data.frame(
  genero = rownames(counts_top100),
  abundancia_total = rowSums(counts_top100),
  abundancia_relativa_media = rowMeans(abund_rel_top100),
  muestras_detectado = prevalencia_top100,
  prevalencia_pct = prevalencia_pct_top100,
  stringsAsFactors = FALSE
)

tabla_top100 <- tabla_top100[
  order(-tabla_top100$abundancia_relativa_media),
  ,
  drop = FALSE
]

print(head(tabla_top100, 20))

umbral_prevalencia <- 80
min_muestras_80 <- ceiling(ncol(counts_top100) * umbral_prevalencia / 100)

generos_frecuentes <- tabla_top100[
  tabla_top100$muestras_detectado >= min_muestras_80,
  ,
  drop = FALSE
]

cat("Umbral mínimo de muestras:", min_muestras_80, "\n")
cat("Géneros del top 100 presentes en >= 80 %:", nrow(generos_frecuentes), "\n")

print(generos_frecuentes)

det_mat <- (counts_top100 > 0) * 1L
tabla_deteccion <- expand.grid(
  genero = rownames(det_mat),
  samplename = colnames(det_mat),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
tabla_deteccion$detectado <- as.integer(det_mat)

tabla_deteccion <- merge(
  tabla_deteccion,
  metadata[, c("samplename", "group", "edad")],
  by = "samplename",
  all.x = TRUE,
  sort = FALSE
)

agg_n <- aggregate(
  detectado ~ genero + edad + group,
  data = tabla_deteccion,
  FUN = length
)
names(agg_n)[names(agg_n) == "detectado"] <- "n_muestras"

agg_det <- aggregate(
  detectado ~ genero + edad + group,
  data = tabla_deteccion,
  FUN = sum
)
names(agg_det)[names(agg_det) == "detectado"] <- "n_detectado"

tabla_frecuencia_grupos <- merge(
  agg_n,
  agg_det,
  by = c("genero", "edad", "group"),
  sort = FALSE
)
tabla_frecuencia_grupos$prevalencia_pct <- 100 *
  tabla_frecuencia_grupos$n_detectado /
  tabla_frecuencia_grupos$n_muestras

tabla_frecuencia_frecuentes <- tabla_frecuencia_grupos[
  tabla_frecuencia_grupos$genero %in% generos_frecuentes$genero,
  ,
  drop = FALSE
]
tabla_frecuencia_frecuentes <- tabla_frecuencia_frecuentes[
  order(
    tabla_frecuencia_frecuentes$genero,
    tabla_frecuencia_frecuentes$edad,
    tabla_frecuencia_frecuentes$group
  ),
  ,
  drop = FALSE
]

print(tabla_frecuencia_frecuentes)

write.csv(
  tabla_top100,
  out_path("top100_generos_abundancia_prevalencia.csv"),
  row.names = FALSE
)

write.csv(
  generos_frecuentes,
  out_path("generos_top100_prevalencia_80.csv"),
  row.names = FALSE
)

write.csv(
  tabla_frecuencia_grupos,
  out_path("frecuencia_generos_por_edad_genotipo.csv"),
  row.names = FALSE
)

write.csv(
  tabla_frecuencia_frecuentes,
  out_path("frecuencia_generos_frecuentes_por_grupo.csv"),
  row.names = FALSE
)

cat("Tablas exportadas correctamente.\n")

# ============================================================
# BLOQUE 1.12–1.15: ANÁLISIS DIFERENCIAL EN R BASE (SIN ANCOMBC)
# ============================================================

stopifnot(exists("counts_filt"), exists("metadata"))
stopifnot(identical(colnames(counts_filt), metadata$samplename))

# Transformación CLR con pseudoconteo sobre filas = taxones, columnas = muestras
calc_clr <- function(mat_counts, pseudocount = 0.5) {
  log_mat <- log(mat_counts + pseudocount)
  sweep(log_mat, MARGIN = 2, STATS = colMeans(log_mat), FUN = "-")
}

clr_mat <- calc_clr(counts_filt, pseudocount = 0.5)

# Modelo conjunto: ~ group * edad por cada género
coef_names <- c("groupADLP", "edad4", "edad6", "groupADLP:edad4", "groupADLP:edad6")

filas_global <- lapply(rownames(clr_mat), function(tax) {
  y <- as.numeric(clr_mat[tax, ])
  fit <- stats::lm(y ~ group * edad, data = metadata)
  sm <- summary(fit)$coefficients

  get_val <- function(term, col) {
    if (term %in% rownames(sm)) sm[term, col] else NA_real_
  }

  data.frame(
    taxon = tax,
    est_groupADLP = get_val("groupADLP", "Estimate"),
    p_groupADLP = get_val("groupADLP", "Pr(>|t|)"),
    est_edad4 = get_val("edad4", "Estimate"),
    p_edad4 = get_val("edad4", "Pr(>|t|)"),
    est_edad6 = get_val("edad6", "Estimate"),
    p_edad6 = get_val("edad6", "Pr(>|t|)"),
    est_int4 = get_val("groupADLP:edad4", "Estimate"),
    p_int4 = get_val("groupADLP:edad4", "Pr(>|t|)"),
    est_int6 = get_val("groupADLP:edad6", "Estimate"),
    p_int6 = get_val("groupADLP:edad6", "Pr(>|t|)"),
    stringsAsFactors = FALSE
  )
})

resultados_coeficientes <- do.call(rbind, filas_global)
resultados_coeficientes$q_groupADLP <- stats::p.adjust(resultados_coeficientes$p_groupADLP, method = "BH")
resultados_coeficientes$q_edad4 <- stats::p.adjust(resultados_coeficientes$p_edad4, method = "BH")
resultados_coeficientes$q_edad6 <- stats::p.adjust(resultados_coeficientes$p_edad6, method = "BH")
resultados_coeficientes$q_int4 <- stats::p.adjust(resultados_coeficientes$p_int4, method = "BH")
resultados_coeficientes$q_int6 <- stats::p.adjust(resultados_coeficientes$p_int6, method = "BH")

q_cols <- grep("^q_", names(resultados_coeficientes), value = TRUE)
resultados_coeficientes$diff_fdr <- apply(
  resultados_coeficientes[, q_cols, drop = FALSE],
  1,
  function(qvals) any(!is.na(qvals) & qvals < 0.05)
)

generos_significativos <- resultados_coeficientes[
  resultados_coeficientes$diff_fdr,
  ,
  drop = FALSE
]

print(head(resultados_coeficientes))
print(generos_significativos)

# Comparación por edad (ADLP vs WT) mediante prueba de Wilcoxon + BH
analisis_por_edad <- function(edad_val) {
  idx <- which(metadata$edad == edad_val)
  sub_counts <- counts_filt[, idx, drop = FALSE]
  sub_clr <- clr_mat[, idx, drop = FALSE]
  sub_group <- metadata$group[idx]

  # Mantener taxones presentes en al menos una muestra de esa edad
  keep_tax <- rowSums(sub_counts) > 0
  sub_clr <- sub_clr[keep_tax, , drop = FALSE]

  filas <- lapply(rownames(sub_clr), function(tax) {
    vals <- as.numeric(sub_clr[tax, ])
    wt_vals <- vals[sub_group == "WT"]
    adlp_vals <- vals[sub_group == "ADLP"]

    wt_test <- stats::wilcox.test(adlp_vals, wt_vals, exact = FALSE)
    diff_clr <- mean(adlp_vals, na.rm = TRUE) - mean(wt_vals, na.rm = TRUE)

    data.frame(
      taxon = tax,
      diff_clr_ADLP_vs_WT = diff_clr,
      p_val = wt_test$p.value,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, filas)
  out$q_val <- stats::p.adjust(out$p_val, method = "BH")
  out$diff_fdr <- !is.na(out$q_val) & out$q_val < 0.05
  out$edad <- paste0(edad_val, " meses")
  out <- out[order(out$q_val, out$p_val), , drop = FALSE]
  rownames(out) <- NULL
  out
}

resultados_2m <- analisis_por_edad("2")
resultados_4m <- analisis_por_edad("4")
resultados_6m <- analisis_por_edad("6")

generos_2m <- resultados_2m[resultados_2m$diff_fdr, , drop = FALSE]
generos_4m <- resultados_4m[resultados_4m$diff_fdr, , drop = FALSE]
generos_6m <- resultados_6m[resultados_6m$diff_fdr, , drop = FALSE]

resumen_diferencial <- do.call(
  rbind,
  list(generos_2m, generos_4m, generos_6m)
)
rownames(resumen_diferencial) <- NULL

print(resumen_diferencial)

write.csv(
  resumen_diferencial,
  out_path("resultados_diferenciales_por_edad.csv"),
  row.names = FALSE
)

# ============================================================
# BLOQUE 2.1: calcular diversidad alfa
# ============================================================

library(vegan)

stopifnot(identical(colnames(counts_filt), metadata$samplename))

matriz_alfa <- t(counts_filt)

riqueza <- rowSums(matriz_alfa > 0)
shannon <- vegan::diversity(matriz_alfa, index = "shannon")
simpson <- vegan::diversity(matriz_alfa, index = "simpson")

alfa <- metadata
alfa$riqueza <- as.numeric(riqueza[alfa$samplename])
alfa$shannon <- as.numeric(shannon[alfa$samplename])
alfa$simpson <- as.numeric(simpson[alfa$samplename])

head(
  alfa[, c("samplename", "edad", "group", "riqueza", "shannon", "simpson")]
)

resumen_alfa_consola <- do.call(
  rbind,
  lapply(split(alfa, list(alfa$edad, alfa$group), drop = TRUE), function(sub_df) {
    data.frame(
      edad = sub_df$edad[1],
      group = sub_df$group[1],
      n = nrow(sub_df),
      riqueza_media = mean(sub_df$riqueza),
      riqueza_sd = sd(sub_df$riqueza),
      shannon_medio = mean(sub_df$shannon),
      shannon_sd = sd(sub_df$shannon),
      simpson_medio = mean(sub_df$simpson),
      simpson_sd = sd(sub_df$simpson),
      stringsAsFactors = FALSE
    )
  })
)
rownames(resumen_alfa_consola) <- NULL
print(resumen_alfa_consola)

write.csv(
  alfa,
  out_path("resultados_diversidad_alfa.csv"),
  row.names = FALSE
)

# ============================================================
# BLOQUE 2.2: visualizar diversidad alfa
# ============================================================

crear_grafico_alfa <- function(datos, variable, etiqueta) {
  ggplot(
    datos,
    aes(x = edad, y = .data[[variable]], fill = group)
  ) +
    geom_boxplot(
      position = position_dodge(width = 0.75),
      alpha = 0.65,
      outlier.shape = NA
    ) +
    geom_point(
      aes(color = group),
      position = position_jitterdodge(
        jitter.width = 0.08,
        dodge.width = 0.75
      ),
      size = 2,
      alpha = 0.85
    ) +
    labs(
      title = paste("Diversidad alfa:", etiqueta),
      x = "Edad del ratón",
      y = etiqueta,
      fill = "Genotipo",
      color = "Genotipo"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )
}

p_riqueza <- crear_grafico_alfa(alfa, "riqueza", "Riqueza observada")
p_shannon <- crear_grafico_alfa(alfa, "shannon", "Índice de Shannon")
p_simpson <- crear_grafico_alfa(alfa, "simpson", "Índice de Simpson (1-D)")

print(p_riqueza)
print(p_shannon)
print(p_simpson)

ggsave(out_path("alfa_riqueza.png"), p_riqueza, width = 7, height = 5, dpi = 300)
ggsave(out_path("alfa_riqueza.pdf"), p_riqueza, width = 7, height = 5)

ggsave(out_path("alfa_shannon.png"), p_shannon, width = 7, height = 5, dpi = 300)
ggsave(out_path("alfa_shannon.pdf"), p_shannon, width = 7, height = 5)

ggsave(out_path("alfa_simpson.png"), p_simpson, width = 7, height = 5, dpi = 300)
ggsave(out_path("alfa_simpson.pdf"), p_simpson, width = 7, height = 5)

# ============================================================
# BLOQUE 2.3A–B: heatmap
# ============================================================

library(pheatmap)

stopifnot(identical(colnames(counts_filt), metadata$samplename))

abund_rel <- sweep(
  counts_filt,
  MARGIN = 2,
  STATS = colSums(counts_filt),
  FUN = "/"
)

abundancia_media <- rowMeans(abund_rel)
top_n <- 50

generos_top <- names(
  sort(abundancia_media, decreasing = TRUE)
)[seq_len(min(top_n, nrow(abund_rel)))]

matriz_heatmap <- abund_rel[generos_top, , drop = FALSE]
matriz_log <- log10(matriz_heatmap + 1e-6)
matriz_z <- t(scale(t(matriz_log)))

stopifnot(all(is.finite(matriz_z)))

anotaciones <- data.frame(
  Genotipo = metadata$group,
  Edad = metadata$edad,
  row.names = metadata$samplename
)

dim(matriz_z)
head(anotaciones)

orden_muestras <- order(metadata$edad, metadata$group)
matriz_z <- matriz_z[, orden_muestras, drop = FALSE]
anotaciones <- anotaciones[orden_muestras, , drop = FALSE]

pheatmap(
  matriz_z,
  annotation_col = anotaciones,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  angle_col = 90,
  border_color = NA,
  main = "Géneros bacterianos más abundantes"
)

pheatmap(
  matriz_z,
  annotation_col = anotaciones,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  angle_col = 90,
  border_color = NA,
  main = "Géneros bacterianos más abundantes",
  filename = out_path("heatmap_generos_top30.png"),
  width = 12,
  height = 9
)

pheatmap(
  matriz_z,
  annotation_col = anotaciones,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  angle_col = 90,
  border_color = NA,
  main = "Géneros bacterianos más abundantes",
  filename = out_path("heatmap_generos_top30.pdf"),
  width = 12,
  height = 9
)

# ============================================================
# BLOQUE 3.1: distancia de Bray-Curtis
# ============================================================

stopifnot(identical(colnames(counts_filt), metadata$samplename))

matriz_beta <- t(counts_filt)
abund_rel_beta <- sweep(
  matriz_beta,
  MARGIN = 1,
  STATS = rowSums(matriz_beta),
  FUN = "/"
)

dist_bray <- vegan::vegdist(abund_rel_beta, method = "bray")
dist_bray

matriz_dist_bray <- as.matrix(dist_bray)
dim(matriz_dist_bray)
range(matriz_dist_bray)

stopifnot(isTRUE(all.equal(matriz_dist_bray, t(matriz_dist_bray))))
stopifnot(all(diag(matriz_dist_bray) == 0))
stopifnot(all(is.finite(matriz_dist_bray)))

write.csv(matriz_dist_bray, out_path("distancias_bray_curtis.csv"))

# ============================================================
# BLOQUE 3.2: PCoA de Bray-Curtis
# ============================================================

pcoa <- cmdscale(dist_bray, k = 2, eig = TRUE, add = TRUE)

coordenadas <- as.data.frame(pcoa$points, stringsAsFactors = FALSE)
colnames(coordenadas) <- c("PCoA1", "PCoA2")
coordenadas$samplename <- rownames(pcoa$points)

coordenadas <- merge(
  coordenadas,
  metadata,
  by = "samplename",
  all.x = TRUE,
  sort = FALSE
)

autovalores <- pcoa$eig
autovalores_positivos <- autovalores[autovalores > 0]

porcentaje_eje1 <- 100 * autovalores[1] / sum(autovalores_positivos)
porcentaje_eje2 <- 100 * autovalores[2] / sum(autovalores_positivos)

p_pcoa <- ggplot(
  coordenadas,
  aes(x = PCoA1, y = PCoA2, color = group, shape = edad)
) +
  geom_point(size = 3.5, alpha = 0.9) +
  labs(
    title = "PCoA de la microbiota intestinal",
    subtitle = "Distancia de Bray-Curtis",
    x = paste0("PCoA1 (", round(porcentaje_eje1, 1), "%)"),
    y = paste0("PCoA2 (", round(porcentaje_eje2, 1), "%)"),
    color = "Genotipo",
    shape = "Edad"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

print(p_pcoa)

ggsave(out_path("PCoA_BrayCurtis.png"), p_pcoa, width = 8, height = 6, dpi = 300)
ggsave(out_path("PCoA_BrayCurtis.pdf"), p_pcoa, width = 8, height = 6)

write.csv(coordenadas, out_path("coordenadas_PCoA.csv"), row.names = FALSE)

# ============================================================
# BLOQUE 3.3: PERMANOVA
# ============================================================

stopifnot(identical(rownames(matriz_dist_bray), metadata$samplename))

set.seed(123)
permanova <- vegan::adonis2(
  dist_bray ~ group * edad,
  data = metadata,
  permutations = 9999,
  by = "margin"
)

print(permanova)

permanova_df <- as.data.frame(permanova)
permanova_df$termino <- rownames(permanova_df)

write.csv(permanova_df, out_path("resultados_PERMANOVA.csv"), row.names = FALSE)

# ============================================================
# BLOQUE 3.4: homogeneidad de dispersión por genotipo
# ============================================================

disp_genotipo <- vegan::betadisper(dist_bray, group = metadata$group)

set.seed(123)
test_disp_genotipo <- vegan::permutest(disp_genotipo, permutations = 9999)

print(test_disp_genotipo)

boxplot(
  disp_genotipo,
  xlab = "Genotipo",
  ylab = "Distancia al centroide",
  main = "Dispersión de la microbiota por genotipo"
)

capture.output(
  test_disp_genotipo,
  file = out_path("resultados_dispersion_genotipo.txt")
)

png(out_path("dispersion_genotipo.png"), width = 1800, height = 1400, res = 200)
boxplot(
  disp_genotipo,
  xlab = "Genotipo",
  ylab = "Distancia al centroide",
  main = "Dispersión de la microbiota por genotipo"
)
dev.off()

print(permanova)
print(test_disp_genotipo)

# ============================================================
# BLOQUE 3.5: evaluar los efectos principales
# ============================================================

set.seed(123)
permanova_principales <- vegan::adonis2(
  dist_bray ~ group + edad,
  data = metadata,
  permutations = 9999,
  by = "margin"
)

print(permanova_principales)

write.csv(
  as.data.frame(permanova_principales),
  out_path("PERMANOVA_efectos_principales.csv")
)

set.seed(123)
permanova_secuencial <- vegan::adonis2(
  dist_bray ~ group * edad,
  data = metadata,
  permutations = 9999,
  by = "terms"
)

print(permanova_secuencial)

write.csv(
  as.data.frame(permanova_secuencial),
  out_path("PERMANOVA_secuencial.csv")
)

# ============================================================
# BLOQUE 3.6: homogeneidad de dispersión por edad
# ============================================================

disp_edad <- vegan::betadisper(dist_bray, group = metadata$edad)

set.seed(123)
test_disp_edad <- vegan::permutest(disp_edad, permutations = 9999)

print(test_disp_edad)

png(out_path("dispersion_por_edad.png"), width = 1800, height = 1400, res = 200)
boxplot(
  disp_edad,
  xlab = "Edad (meses)",
  ylab = "Distancia al centroide",
  main = "Dispersión de la microbiota por edad"
)
dev.off()

capture.output(
  test_disp_edad,
  file = out_path("resultados_dispersion_edad.txt")
)

# ============================================================
# BLOQUE FINAL: EXPORTACIÓN DE RESULTADOS ADICIONALES
# ============================================================

carpeta_exportacion <- out_path("tablas_adicionales")
if (!dir.exists(carpeta_exportacion)) {
  dir.create(carpeta_exportacion, recursive = TRUE)
}

cat("\n========================================\n")
cat("EXPORTACIÓN DE RESULTADOS ADICIONALES\n")
cat("========================================\n")

if (exists("resultados_coeficientes")) {
  write.csv(
    resultados_coeficientes,
    file.path(carpeta_exportacion, "diferencial_resultados_completos_modelo_conjunto.csv"),
    row.names = FALSE
  )
  cat("Guardado: resultados completos modelo conjunto\n")
}

if (exists("generos_significativos")) {
  write.csv(
    generos_significativos,
    file.path(carpeta_exportacion, "diferencial_significativos_modelo_conjunto.csv"),
    row.names = FALSE
  )
  cat("Guardado: taxones significativos modelo conjunto\n")
}

exportar_edad_base <- function(tabla_full, tabla_sig, edad_num) {
  if (exists(tabla_full, inherits = TRUE)) {
    df_full <- get(tabla_full, inherits = TRUE)
    write.csv(
      df_full,
      file.path(carpeta_exportacion, paste0("diferencial_resultados_completos_", edad_num, "m.csv")),
      row.names = FALSE
    )
  }
  if (exists(tabla_sig, inherits = TRUE)) {
    df_sig <- get(tabla_sig, inherits = TRUE)
    write.csv(
      df_sig,
      file.path(carpeta_exportacion, paste0("diferencial_significativos_", edad_num, "m.csv")),
      row.names = FALSE
    )
    cat("Guardado diferencial de", edad_num, "meses. Significativos:", nrow(df_sig), "\n")
  }
}

exportar_edad_base("resultados_2m", "generos_2m", 2)
exportar_edad_base("resultados_4m", "generos_4m", 4)
exportar_edad_base("resultados_6m", "generos_6m", 6)

if (exists("alfa")) {
  resumen_alfa <- do.call(
    rbind,
    lapply(split(alfa, list(alfa$edad, alfa$group), drop = TRUE), function(sub_df) {
      data.frame(
        edad = sub_df$edad[1],
        group = sub_df$group[1],
        n = nrow(sub_df),
        riqueza_media = mean(sub_df$riqueza, na.rm = TRUE),
        riqueza_sd = sd(sub_df$riqueza, na.rm = TRUE),
        shannon_medio = mean(sub_df$shannon, na.rm = TRUE),
        shannon_sd = sd(sub_df$shannon, na.rm = TRUE),
        simpson_medio = mean(sub_df$simpson, na.rm = TRUE),
        simpson_sd = sd(sub_df$simpson, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })
  )
  rownames(resumen_alfa) <- NULL

  write.csv(
    resumen_alfa,
    file.path(carpeta_exportacion, "resumen_diversidad_alfa_por_grupo.csv"),
    row.names = FALSE
  )
  cat("Guardado: resumen de diversidad alfa\n")
}

if (exists("metadata")) {
  tabla_diseno <- as.data.frame(
    table(edad = metadata$edad, genotipo = metadata$group),
    stringsAsFactors = FALSE
  )
  names(tabla_diseno)[3] <- "numero_muestras"

  write.csv(
    tabla_diseno,
    file.path(carpeta_exportacion, "tabla_diseno_experimental.csv"),
    row.names = FALSE
  )
  cat("Guardado: diseño experimental\n")
}

guardar_dispersion <- function(objeto, nombre) {
  if (exists(nombre, inherits = TRUE)) {
    objeto <- get(nombre, inherits = TRUE)

    capture.output(
      print(objeto),
      file = file.path(carpeta_exportacion, paste0(nombre, ".txt"))
    )

    if (!is.null(objeto$tab)) {
      write.csv(
        as.data.frame(objeto$tab),
        file.path(carpeta_exportacion, paste0(nombre, ".csv")),
        row.names = TRUE
      )
    }

    cat("Guardado:", nombre, "\n")
  }
}

guardar_dispersion(test_disp_genotipo, "test_disp_genotipo")
guardar_dispersion(test_disp_edad, "test_disp_edad")

capture.output(
  sessionInfo(),
  file = file.path(carpeta_exportacion, "informacion_sesion_R.txt")
)

cat("\n========================================\n")
cat("EXPORTACIÓN FINALIZADA\n")
cat("========================================\n")
cat("Carpeta de resultados:\n", carpeta_exportacion, "\n\n")
print(list.files(carpeta_exportacion, full.names = FALSE))
cat("\nNúmero de archivos guardados:", length(list.files(carpeta_exportacion)), "\n")
