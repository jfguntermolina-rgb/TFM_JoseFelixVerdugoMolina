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
    stop("Falta el argumento obligatorio --sample-info <ruta_sample_info.tsv>")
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

dir_resultados <- file.path(output_dir, "resultados")
dir_imagenes <- file.path(output_dir, "imagenes")

dir.create(dir_resultados, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_imagenes, showWarnings = FALSE, recursive = TRUE)

res_path <- function(...) file.path(dir_resultados, ...)
img_path <- function(...) file.path(dir_imagenes, ...)

# ============================================================
# TFM - PARKINSON DATASET 1 (PD1)
# BLOQUE 1.1: entorno
# ============================================================

set.seed(123)

cat("R version:", R.version.string, "\n")
cat("Directorio de salida:", normalizePath(output_dir, mustWork = FALSE), "\n")

# ============================================================
# BLOQUE 1.2: importar los datos de Parkinson PD1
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

# Eliminar columnas completamente vacías de los metadatos
cols_no_vacias <- vapply(metadata, function(x) !all(is.na(x)), logical(1))
metadata <- metadata[, cols_no_vacias, drop = FALSE]

# Eliminar espacios sobrantes en los campos de texto
for (col in names(metadata)) {
  if (is.character(metadata[[col]])) {
    metadata[[col]] <- trimws(metadata[[col]])
  }
}

dim(counts_df)
dim(metadata)

names(counts_df)
names(metadata)

head(counts_df[, 1:min(6, ncol(counts_df)), drop = FALSE])
head(metadata)

# ============================================================
# BLOQUE 1.3. REVISION INICIAL DE LOS DATOS
# ============================================================

cat("\n--- DIMENSIONES DE LOS DATOS ---\n")
cat("Matriz de conteos:", dim(counts_df), "\n")
cat("Metadatos:", dim(metadata), "\n")

cat("\n--- NOMBRES DE LAS COLUMNAS ---\n")
cat("Primeras columnas de la matriz de conteos:\n")
print(head(names(counts_df), 10))
cat("\nColumnas de los metadatos:\n")
print(names(metadata))

cat("\n--- PRIMERAS FILAS DE LOS DATOS ---\n")
print(head(counts_df[, 1:min(6, ncol(counts_df)), drop = FALSE]))
print(head(metadata))

cat("\n--- ESTRUCTURA DE LA MATRIZ DE CONTEOS ---\n")
str(counts_df)

cat("\n--- ESTRUCTURA DE LOS METADATOS ---\n")
str(metadata)

cat("\n--- VALORES AUSENTES ---\n")
cat("NAs en la matriz de conteos:", sum(is.na(counts_df)), "\n")
cat("NAs en los metadatos:", sum(is.na(metadata)), "\n")

cat("\n--- IDENTIFICADORES DUPLICADOS ---\n")
cat("IDs duplicados en la matriz de conteos:", sum(duplicated(counts_df$ID)), "\n")
cat("Muestras duplicadas en los metadatos:", sum(duplicated(metadata$Sample_name)), "\n")

cat("\n--- DISTRIBUCION DE LOS GRUPOS ---\n")
print(table(metadata$Group, useNA = "ifany"))

cat("\n--- RESUMEN DE LOS CONTEOS ---\n")
matriz_revision <- counts_df[, setdiff(names(counts_df), "ID"), drop = FALSE]
mat_rev_num <- as.matrix(matriz_revision)
storage.mode(mat_rev_num) <- "numeric"

print(summary(as.vector(mat_rev_num)))
cat("\nNúmero de valores iguales a cero:", sum(mat_rev_num == 0), "\n")
cat("\nNúmero de valores negativos:", sum(mat_rev_num < 0), "\n")

# ============================================================
# BLOQUE 1.4. CORRESPONDENCIA ENTRE MUESTRAS Y METADATOS
# ============================================================

muestras_counts <- names(counts_df)[-1]
muestras_metadata <- metadata$Sample_name

muestras_comunes <- intersect(muestras_counts, muestras_metadata)
muestras_sin_metadata <- setdiff(muestras_counts, muestras_metadata)
muestras_sin_counts <- setdiff(muestras_metadata, muestras_counts)

cat("\n--- CORRESPONDENCIA ENTRE ARCHIVOS ---\n")
cat("Muestras en matriz de conteos:", length(muestras_counts), "\n")
cat("Muestras en metadatos:", length(muestras_metadata), "\n")
cat("Muestras comunes:", length(muestras_comunes), "\n")
cat("Muestras sin metadatos:", length(muestras_sin_metadata), "\n")
cat("Muestras sin matriz de conteos:", length(muestras_sin_counts), "\n")

cat("\n--- MUESTRAS SIN METADATOS ---\n")
print(muestras_sin_metadata)

cat("\n--- MUESTRAS SIN CONTEOS ---\n")
print(muestras_sin_counts)

sin_grupo_idx <- is.na(metadata$Group) | metadata$Group == ""
metadata_sin_grupo <- metadata[sin_grupo_idx, , drop = FALSE]

cat("\n--- MUESTRAS SIN GRUPO ---\n")
print(metadata_sin_grupo)

write.csv(
  data.frame(Sample_name = muestras_sin_metadata, stringsAsFactors = FALSE),
  res_path("muestras_sin_metadata.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Sample_name = muestras_sin_counts, stringsAsFactors = FALSE),
  res_path("muestras_sin_counts.csv"),
  row.names = FALSE
)

write.csv(
  metadata_sin_grupo,
  res_path("muestras_sin_grupo.csv"),
  row.names = FALSE
)

# ============================================================
# BLOQUE 1.5. PREPARACION Y ALINEACION DE LOS DATOS
# ============================================================

keep_meta <- (metadata$Sample_name %in% muestras_comunes) &
  !is.na(metadata$Group) &
  (metadata$Group != "")

metadata_filtrado <- metadata[keep_meta, , drop = FALSE]

counts <- counts_df[, c("ID", metadata_filtrado$Sample_name), drop = FALSE]

matriz_counts <- as.matrix(counts[, -1, drop = FALSE])
rownames(matriz_counts) <- counts$ID
storage.mode(matriz_counts) <- "numeric"

orden_match <- match(colnames(matriz_counts), metadata_filtrado$Sample_name)
metadata_filtrado <- metadata_filtrado[orden_match, , drop = FALSE]

metadata_filtrado$Group <- factor(
  metadata_filtrado$Group,
  levels = c("healthy control", "Parkinson's disease")
)

cat("\n--- DIMENSIONES DE LOS DATOS PREPARADOS ---\n")
cat("Matriz de conteos:", dim(matriz_counts), "\n")
cat("Metadatos:", dim(metadata_filtrado), "\n")

cat("\n--- COMPROBACION DE ALINEACION ---\n")
cat("¿Coinciden los identificadores y el orden?",
    identical(colnames(matriz_counts), metadata_filtrado$Sample_name), "\n")

cat("\n--- DISTRIBUCION FINAL DE LOS GRUPOS ---\n")
print(table(metadata_filtrado$Group))

saveRDS(matriz_counts, res_path("matriz_counts_inicial.rds"))
saveRDS(metadata_filtrado, res_path("metadata_filtrado_inicial.rds"))
write.csv(metadata_filtrado, res_path("metadata_filtrado_inicial.csv"), row.names = FALSE)

# ============================================================
# BLOQUE 1.6. INSPECCION DE LA MATRIZ DE ABUNDANCIAS
# ============================================================

abundancia_generos <- rowSums(matriz_counts)
frecuencia_generos <- rowSums(matriz_counts > 0)
prevalencia_generos <- (frecuencia_generos / ncol(matriz_counts)) * 100

resumen_generos <- data.frame(
  Genero = rownames(matriz_counts),
  Abundancia_total = abundancia_generos,
  Muestras_detectado = frecuencia_generos,
  Prevalencia_porcentaje = prevalencia_generos,
  stringsAsFactors = FALSE
)

resumen_generos <- resumen_generos[
  order(-resumen_generos$Abundancia_total),
  ,
  drop = FALSE
]

abundancia_muestras <- colSums(matriz_counts)
generos_por_muestra <- colSums(matriz_counts > 0)

resumen_muestras <- data.frame(
  Sample_name = colnames(matriz_counts),
  Group = metadata_filtrado$Group,
  Abundancia_total = abundancia_muestras,
  Generos_detectados = generos_por_muestra,
  stringsAsFactors = FALSE
)

cat("\n--- RESUMEN DE LA MATRIZ ---\n")
cat("Número de géneros:", nrow(matriz_counts), "\n")
cat("Número de muestras:", ncol(matriz_counts), "\n")
cat("Géneros con abundancia total cero:", sum(abundancia_generos == 0), "\n")
cat("Muestras con abundancia total cero:", sum(abundancia_muestras == 0), "\n")
cat("Géneros detectados en toda la matriz:", sum(abundancia_generos > 0), "\n")

cat("\n--- RESUMEN DE GENEROS ---\n")
print(summary(resumen_generos))

cat("\n--- 10 GENEROS CON MAYOR ABUNDANCIA TOTAL ---\n")
print(head(resumen_generos, 10))

cat("\n--- RESUMEN DE MUESTRAS ---\n")
print(summary(resumen_muestras[, c("Abundancia_total", "Generos_detectados")]))

write.csv(resumen_generos, res_path("resumen_generos_inicial.csv"), row.names = FALSE)
write.csv(resumen_muestras, res_path("resumen_muestras_inicial.csv"), row.names = FALSE)
saveRDS(resumen_generos, res_path("resumen_generos_inicial.rds"))
saveRDS(resumen_muestras, res_path("resumen_muestras_inicial.rds"))

# ============================================================
# BLOQUE 1.7. IDENTIFICACION DE GENEROS SIN ABUNDANCIA
# ============================================================

generos_cero <- resumen_generos[
  resumen_generos$Abundancia_total == 0,
  ,
  drop = FALSE
]

cat("\n--- GENEROS SIN ABUNDANCIA ---\n")
cat("Número de géneros:", nrow(generos_cero), "\n")
print(generos_cero)

identificadores_sospechosos <- resumen_generos[
  grepl("^ERR[0-9]+$", resumen_generos$Genero),
  ,
  drop = FALSE
]

cat("\n--- IDENTIFICADORES SOSPECHOSOS ---\n")
print(identificadores_sospechosos)

cat("\n--- REVISION DE ERR3046640 ---\n")
print(resumen_generos[resumen_generos$Genero == "ERR3046640", , drop = FALSE])

write.csv(generos_cero, res_path("generos_sin_abundancia.csv"), row.names = FALSE)
write.csv(identificadores_sospechosos, res_path("identificadores_sospechosos.csv"), row.names = FALSE)

# ============================================================
# BLOQUE 1.8. ELIMINACION DE GENEROS SIN ABUNDANCIA
# ============================================================

matriz_counts_filtrada <- matriz_counts[
  rowSums(matriz_counts) > 0,
  ,
  drop = FALSE
]

cat("\n--- DIMENSIONES DESPUES DEL FILTRADO ---\n")
cat("Matriz original:", dim(matriz_counts), "\n")
cat("Matriz filtrada:", dim(matriz_counts_filtrada), "\n")
cat("Géneros eliminados:", nrow(matriz_counts) - nrow(matriz_counts_filtrada), "\n")

cat("\n--- CONTROL DEL FILTRADO ---\n")
cat("Géneros con abundancia total cero:", sum(rowSums(matriz_counts_filtrada) == 0), "\n")

saveRDS(matriz_counts_filtrada, res_path("matriz_counts_sin_generos_cero.rds"))

write.csv(
  data.frame(
    Genero = rownames(matriz_counts_filtrada),
    matriz_counts_filtrada,
    check.names = FALSE
  ),
  res_path("matriz_counts_sin_generos_cero.csv"),
  row.names = FALSE
)

# ============================================================
# BLOQUE 1.9. PREVALENCIA Y ABUNDANCIA RELATIVA POR GRUPO
# ============================================================

grupos <- levels(metadata_filtrado$Group)

prevalencia_por_grupo <- do.call(
  rbind,
  lapply(grupos, function(grupo) {
    muestras_grupo <- metadata_filtrado$Sample_name[
      metadata_filtrado$Group == grupo
    ]
    matriz_grupo <- matriz_counts_filtrada[, muestras_grupo, drop = FALSE]

    data.frame(
      Genero = rownames(matriz_grupo),
      Grupo = grupo,
      Muestras_detectado = rowSums(matriz_grupo > 0),
      Prevalencia_porcentaje = rowMeans(matriz_grupo > 0) * 100,
      stringsAsFactors = FALSE
    )
  })
)
rownames(prevalencia_por_grupo) <- NULL

abundancia_relativa <- sweep(
  matriz_counts_filtrada,
  2,
  colSums(matriz_counts_filtrada),
  FUN = "/"
) * 100

abundancia_relativa_por_grupo <- do.call(
  rbind,
  lapply(grupos, function(grupo) {
    muestras_grupo <- metadata_filtrado$Sample_name[
      metadata_filtrado$Group == grupo
    ]
    matriz_grupo <- abundancia_relativa[, muestras_grupo, drop = FALSE]

    data.frame(
      Genero = rownames(matriz_grupo),
      Grupo = grupo,
      Abundancia_relativa_media = rowMeans(matriz_grupo),
      stringsAsFactors = FALSE
    )
  })
)
rownames(abundancia_relativa_por_grupo) <- NULL

generos_frecuentes <- prevalencia_por_grupo[
  prevalencia_por_grupo$Prevalencia_porcentaje >= 80,
  ,
  drop = FALSE
]

cat("\n--- GENEROS CON PREVALENCIA >= 80 % ---\n")
print(as.data.frame(table(Grupo = generos_frecuentes$Grupo), responseName = "Numero_generos"))

cat("\n--- RESUMEN DE PREVALENCIA POR GRUPO ---\n")
resumen_prev_grupo <- do.call(
  rbind,
  lapply(split(prevalencia_por_grupo, prevalencia_por_grupo$Grupo), function(df_g) {
    data.frame(
      Grupo = df_g$Grupo[1],
      Media_prevalencia = mean(df_g$Prevalencia_porcentaje),
      Mediana_prevalencia = median(df_g$Prevalencia_porcentaje),
      stringsAsFactors = FALSE
    )
  })
)
rownames(resumen_prev_grupo) <- NULL
print(resumen_prev_grupo)

cat("\n--- 10 GENEROS MAS ABUNDANTES POR GRUPO ---\n")
top10_por_grupo <- do.call(
  rbind,
  lapply(split(abundancia_relativa_por_grupo, abundancia_relativa_por_grupo$Grupo), function(df_g) {
    df_ord <- df_g[order(-df_g$Abundancia_relativa_media), , drop = FALSE]
    head(df_ord, min(10L, nrow(df_ord)))
  })
)
rownames(top10_por_grupo) <- NULL
top10_por_grupo <- top10_por_grupo[
  order(top10_por_grupo$Grupo, -top10_por_grupo$Abundancia_relativa_media),
  ,
  drop = FALSE
]
print(top10_por_grupo)

write.csv(prevalencia_por_grupo, res_path("prevalencia_generos_por_grupo.csv"), row.names = FALSE)
write.csv(abundancia_relativa_por_grupo, res_path("abundancia_relativa_por_grupo.csv"), row.names = FALSE)
write.csv(generos_frecuentes, res_path("generos_prevalencia_80.csv"), row.names = FALSE)
write.csv(top10_por_grupo, res_path("top10_generos_por_grupo.csv"), row.names = FALSE)
saveRDS(abundancia_relativa, res_path("matriz_abundancia_relativa.rds"))

# ============================================================
# 1.10. FILTRADO DE GENEROS SEGUN SU PREVALENCIA
# ============================================================

umbral_principal <- 10
umbral_sensibilidad <- 5

prevalencia_maxima <- do.call(
  rbind,
  lapply(split(prevalencia_por_grupo, prevalencia_por_grupo$Genero), function(df_tax) {
    idx_max <- which.max(df_tax$Prevalencia_porcentaje)
    data.frame(
      Genero = df_tax$Genero[1],
      prevalencia_maxima = df_tax$Prevalencia_porcentaje[idx_max],
      grupo_mayor_prevalencia = df_tax$Grupo[idx_max],
      stringsAsFactors = FALSE
    )
  })
)
rownames(prevalencia_maxima) <- NULL

generos_conservar <- prevalencia_maxima$Genero[
  prevalencia_maxima$prevalencia_maxima >= umbral_principal
]

generos_excluidos <- prevalencia_maxima[
  prevalencia_maxima$prevalencia_maxima < umbral_principal,
  ,
  drop = FALSE
]

matriz_counts_principal <- matriz_counts_filtrada[
  rownames(matriz_counts_filtrada) %in% generos_conservar,
  ,
  drop = FALSE
]

generos_conservar_5 <- prevalencia_maxima$Genero[
  prevalencia_maxima$prevalencia_maxima >= umbral_sensibilidad
]

matriz_counts_5 <- matriz_counts_filtrada[
  rownames(matriz_counts_filtrada) %in% generos_conservar_5,
  ,
  drop = FALSE
]

cat("Generos antes del filtrado:", nrow(matriz_counts_filtrada), "\n")
cat("Generos conservados (10 %):", nrow(matriz_counts_principal), "\n")
cat("Generos excluidos (10 %):", nrow(generos_excluidos), "\n")
cat("Generos conservados (5 %):", nrow(matriz_counts_5), "\n")

write.csv(prevalencia_maxima, res_path("prevalencia_maxima_por_genero.csv"), row.names = FALSE)
write.csv(generos_excluidos, res_path("generos_excluidos_filtrado_10.csv"), row.names = FALSE)
saveRDS(matriz_counts_principal, res_path("matriz_counts_filtrado_10.rds"))
write.csv(matriz_counts_principal, res_path("matriz_counts_filtrado_10.csv"))
saveRDS(matriz_counts_5, res_path("matriz_counts_filtrado_5.rds"))
write.csv(matriz_counts_5, res_path("matriz_counts_filtrado_5.csv"))

# ============================================================
# 1.11. IDENTIFICACION DE LOS 100 GENEROS MAS ABUNDANTES
# ============================================================

abundancia_generos <- data.frame(
  Genero = rownames(matriz_counts_filtrada),
  Abundancia_total = rowSums(matriz_counts_filtrada),
  Muestras_detectado = rowSums(matriz_counts_filtrada > 0),
  Prevalencia_porcentaje = rowSums(matriz_counts_filtrada > 0) / ncol(matriz_counts_filtrada) * 100,
  stringsAsFactors = FALSE
)

abundancia_relativa <- sweep(
  matriz_counts_filtrada,
  2,
  colSums(matriz_counts_filtrada),
  FUN = "/"
) * 100

abundancia_generos$Abundancia_relativa_media <- rowMeans(abundancia_relativa)

abundancia_generos <- abundancia_generos[
  order(-abundancia_generos$Abundancia_total),
  ,
  drop = FALSE
]

top100_generos <- head(abundancia_generos, min(100L, nrow(abundancia_generos)))

cat("RESUMEN DE LOS 100 GENEROS MAS ABUNDANTES\n")
cat("----------------------------------------\n")
cat("Total de generos analizados:", nrow(abundancia_generos), "\n")
cat("Generos incluidos en el Top 100:", nrow(top100_generos), "\n")

cat("\nPrimeros 10 generos por abundancia total:\n")
print(head(
  top100_generos[, c(
    "Genero",
    "Abundancia_total",
    "Muestras_detectado",
    "Prevalencia_porcentaje",
    "Abundancia_relativa_media"
  )],
  10
))

write.csv(abundancia_generos, res_path("abundancia_todos_generos.csv"), row.names = FALSE)
write.csv(top100_generos, res_path("top100_generos.csv"), row.names = FALSE)
saveRDS(top100_generos, res_path("top100_generos.rds"))

# ============================================================
# 1.12–1.15. ANALISIS DIFERENCIAL EN R BASE (SIN ANCOMBC)
# ============================================================

counts_diff <- as.matrix(matriz_counts_principal)
storage.mode(counts_diff) <- "numeric"

metadata_diff <- as.data.frame(metadata_filtrado, stringsAsFactors = FALSE)
rownames(metadata_diff) <- metadata_diff$Sample_name
metadata_diff$Group <- factor(
  metadata_diff$Group,
  levels = c("healthy control", "Parkinson's disease")
)
metadata_diff <- metadata_diff[colnames(counts_diff), , drop = FALSE]

stopifnot(identical(colnames(counts_diff), rownames(metadata_diff)))

calc_clr <- function(mat_counts, pseudocount = 0.5) {
  log_mat <- log(mat_counts + pseudocount)
  sweep(log_mat, MARGIN = 2, STATS = colMeans(log_mat), FUN = "-")
}

clr_diff <- calc_clr(counts_diff, pseudocount = 0.5)

idx_hc <- which(metadata_diff$Group == "healthy control")
idx_pd <- which(metadata_diff$Group == "Parkinson's disease")

filas_diff <- lapply(rownames(clr_diff), function(tax) {
  vals <- as.numeric(clr_diff[tax, ])
  hc_vals <- vals[idx_hc]
  pd_vals <- vals[idx_pd]

  wt <- stats::wilcox.test(pd_vals, hc_vals, exact = FALSE)
  diff_clr <- mean(pd_vals, na.rm = TRUE) - mean(hc_vals, na.rm = TRUE)

  # Error estándar aproximado de la diferencia de medias CLR entre grupos
  se_clr <- sqrt(
    stats::var(pd_vals, na.rm = TRUE) / length(pd_vals) +
      stats::var(hc_vals, na.rm = TRUE) / length(hc_vals)
  )

  data.frame(
    taxon = tax,
    diff_clr_PD_vs_HC = diff_clr,
    se_clr = se_clr,
    p_val = wt$p.value,
    stringsAsFactors = FALSE
  )
})

tabla_diferencial <- do.call(rbind, filas_diff)
tabla_diferencial$q_val <- stats::p.adjust(tabla_diferencial$p_val, method = "BH")
tabla_diferencial$diff_fdr <- !is.na(tabla_diferencial$q_val) & tabla_diferencial$q_val < 0.05
tabla_diferencial$robust_fdr <- tabla_diferencial$diff_fdr

tabla_diferencial <- tabla_diferencial[
  order(tabla_diferencial$q_val, tabla_diferencial$p_val),
  ,
  drop = FALSE
]
rownames(tabla_diferencial) <- NULL

generos_significativos <- tabla_diferencial[
  tabla_diferencial$diff_fdr,
  ,
  drop = FALSE
]

generos_robustos <- tabla_diferencial[
  tabla_diferencial$robust_fdr,
  ,
  drop = FALSE
]

cat("\nRESUMEN DE ABUNDANCIA DIFERENCIAL (R BASE CLR + WILCOXON)\n")
cat("----------------------------------------------------------\n")
cat("Generos evaluados:", nrow(tabla_diferencial), "\n")
cat("Generos significativos (FDR < 0.05):", nrow(generos_significativos), "\n")

tabla_final_robustos <- data.frame(
  Genero = generos_robustos$taxon,
  LFC = generos_robustos$diff_clr_PD_vs_HC,
  SE = generos_robustos$se_clr,
  Valor_p = generos_robustos$p_val,
  Valor_q = generos_robustos$q_val,
  Direccion = ifelse(
    generos_robustos$diff_clr_PD_vs_HC > 0,
    "Mayor en Parkinson",
    "Menor en Parkinson"
  ),
  Significativo_FDR = generos_robustos$diff_fdr,
  Robusto = generos_robustos$robust_fdr,
  stringsAsFactors = FALSE
)

if (nrow(tabla_final_robustos) > 0) {
  tabla_final_robustos <- tabla_final_robustos[
    order(tabla_final_robustos$Valor_q, tabla_final_robustos$Valor_p),
    ,
    drop = FALSE
  ]
  rownames(tabla_final_robustos) <- NULL
}

cat("\nRESUMEN FINAL\n")
cat("-------------\n")
cat("Generos significativos:", nrow(tabla_final_robustos), "\n")
cat("Mayor abundancia en Parkinson:", sum(tabla_final_robustos$LFC > 0), "\n")
cat("Menor abundancia en Parkinson:", sum(tabla_final_robustos$LFC < 0), "\n")

print(tabla_final_robustos)

write.csv(tabla_diferencial, res_path("resultados_diferencial_completos.csv"), row.names = FALSE)
write.csv(generos_significativos, res_path("generos_significativos_diferencial.csv"), row.names = FALSE)
write.csv(generos_robustos, res_path("generos_robustos_diferencial.csv"), row.names = FALSE)
write.csv(tabla_final_robustos, res_path("tabla_final_generos_robustos.csv"), row.names = FALSE)
saveRDS(tabla_final_robustos, res_path("tabla_final_generos_robustos.rds"))

# ============================================================
# 1.16. REPRESENTACIONES GRAFICAS DEL ANALISIS DIFERENCIAL
# ============================================================

library(ggplot2)

if (nrow(tabla_final_robustos) > 0) {
  tabla_forest <- tabla_final_robustos
  tabla_forest$IC_inferior <- tabla_forest$LFC - 1.96 * tabla_forest$SE
  tabla_forest$IC_superior <- tabla_forest$LFC + 1.96 * tabla_forest$SE
  tabla_forest$Genero <- factor(
    tabla_forest$Genero,
    levels = tabla_forest$Genero[order(tabla_forest$LFC)]
  )

  grafico_forest <- ggplot(tabla_forest, aes(x = LFC, y = Genero)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_segment(
      aes(x = IC_inferior, xend = IC_superior, y = Genero, yend = Genero),
      linewidth = 0.7
    ) +
    geom_point(aes(color = Direccion), size = 2.8) +
    scale_color_manual(
      values = c(
        "Mayor en Parkinson" = "#C44E52",
        "Menor en Parkinson" = "#4C72B0"
      )
    ) +
    labs(
      title = "Géneros diferencialmente abundantes",
      subtitle = "CLR + Wilcoxon (FDR < 0.05)",
      x = "Diferencia media CLR (Parkinson vs Control)",
      y = NULL,
      color = "Dirección"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      axis.text.y = element_text(size = 9),
      legend.position = "bottom"
    )

  print(grafico_forest)

  ggsave(
    img_path("forest_plot_diferencial.png"),
    plot = grafico_forest,
    width = 10,
    height = 9,
    dpi = 300
  )

  matriz_relativa_robustos <- abundancia_relativa[
    tabla_final_robustos$Genero,
    rownames(metadata_diff),
    drop = FALSE
  ]

  datos_relativos <- expand.grid(
    Genero = rownames(matriz_relativa_robustos),
    Sample_name = colnames(matriz_relativa_robustos),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  datos_relativos$Abundancia_relativa <- as.numeric(matriz_relativa_robustos)

  datos_relativos <- merge(
    datos_relativos,
    metadata_diff[, c("Sample_name", "Group"), drop = FALSE],
    by = "Sample_name",
    all.x = TRUE,
    sort = FALSE
  )

  datos_relativos$Group <- factor(
    datos_relativos$Group,
    levels = c("healthy control", "Parkinson's disease")
  )
  datos_relativos$Genero <- factor(
    datos_relativos$Genero,
    levels = tabla_final_robustos$Genero
  )

  grafico_abundancia <- ggplot(
    datos_relativos,
    aes(x = Group, y = Abundancia_relativa, fill = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
    geom_jitter(width = 0.15, alpha = 0.25, size = 0.6) +
    facet_wrap(~ Genero, scales = "free_y", ncol = 5) +
    scale_fill_manual(
      values = c(
        "healthy control" = "#4C72B0",
        "Parkinson's disease" = "#C44E52"
      )
    ) +
    labs(
      title = "Abundancia relativa de los géneros significativos",
      subtitle = "Comparación entre controles sanos y Parkinson",
      x = "Grupo",
      y = "Abundancia relativa (%)",
      fill = "Grupo"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(face = "bold", size = 8),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
      legend.position = "bottom"
    )

  print(grafico_abundancia)

  ggsave(
    img_path("abundancia_relativa_generos_significativos.png"),
    plot = grafico_abundancia,
    width = 15,
    height = 13,
    dpi = 300
  )
} else {
  cat("\nNo se encontraron géneros significativos (FDR < 0.05) para generar forest plot ni boxplots.\n")
}

# ============================================================
# 1.17. HEATMAP DE LOS GENEROS SIGNIFICATIVOS
# ============================================================

library(pheatmap)

colores_grupos <- list(
  Grupo = c(
    "healthy control" = "#4C72B0",
    "Parkinson's disease" = "#C44E52"
  )
)

orden_muestras <- rownames(metadata_diff)[order(metadata_diff$Group)]

if (nrow(tabla_final_robustos) > 0) {
  matriz_heatmap <- abundancia_relativa[
    tabla_final_robustos$Genero,
    orden_muestras,
    drop = FALSE
  ]

  matriz_log <- log10(matriz_heatmap + 0.01)
  matriz_zscore <- t(scale(t(matriz_log)))

  filas_validas <- apply(matriz_zscore, 1, function(x) all(is.finite(x)))
  matriz_zscore <- matriz_zscore[filas_validas, , drop = FALSE]

  if (nrow(matriz_zscore) > 0) {
    anotacion_muestras <- data.frame(
      Grupo = metadata_diff[orden_muestras, "Group"],
      row.names = orden_muestras
    )

    pheatmap(
      matriz_zscore,
      cluster_rows = nrow(matriz_zscore) > 1,
      cluster_cols = FALSE,
      annotation_col = anotacion_muestras,
      annotation_colors = colores_grupos,
      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
      breaks = seq(-2.5, 2.5, length.out = 101),
      border_color = NA,
      fontsize_row = 9,
      fontsize_col = 5,
      angle_col = 90,
      main = "Patrones de abundancia de los géneros significativos",
      filename = img_path("heatmap_generos_significativos.png"),
      width = 16,
      height = 10
    )

    cat("\nHeatmap de géneros significativos guardado correctamente.\n")
  }
}

# ============================================================
# 1.18. HEATMAP DE LOS 50 GENEROS MAS ABUNDANTES
# ============================================================

top50_generos <- head(top100_generos, min(50L, nrow(top100_generos)))

matriz_heatmap50 <- abundancia_relativa[
  top50_generos$Genero,
  orden_muestras,
  drop = FALSE
]

matriz_log50 <- log10(matriz_heatmap50 + 0.01)
matriz_zscore50 <- t(scale(t(matriz_log50)))

filas_validas50 <- apply(matriz_zscore50, 1, function(x) all(is.finite(x)))
matriz_zscore50 <- matriz_zscore50[filas_validas50, , drop = FALSE]

anotacion_muestras50 <- data.frame(
  Grupo = metadata_diff[orden_muestras, "Group"],
  row.names = orden_muestras
)

pheatmap(
  matriz_zscore50,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = anotacion_muestras50,
  annotation_colors = colores_grupos,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-2.5, 2.5, length.out = 101),
  border_color = NA,
  show_colnames = FALSE,
  fontsize_row = 8,
  angle_col = 90,
  main = "Heatmap de los 50 géneros más abundantes",
  filename = img_path("heatmap_top50_generos.png"),
  width = 16,
  height = 11
)

cat("\nHeatmap de los 50 generos generado correctamente.\n")
cat("Archivo:", img_path("heatmap_top50_generos.png"), "\n")

# ============================================================
# 1.19. ANALISIS DE DIVERSIDAD ALFA (SIN PHYLOSEQ / TIDYVERSE)
# ============================================================

library(vegan)

counts_alpha <- as.matrix(matriz_counts_filtrada)
storage.mode(counts_alpha) <- "numeric"

metadata_alpha <- as.data.frame(metadata_diff, stringsAsFactors = FALSE)
metadata_alpha <- metadata_alpha[colnames(counts_alpha), , drop = FALSE]

# vegan espera filas = muestras, columnas = taxones
mat_alfa_muestras <- t(counts_alpha)

calc_chao1_fila <- function(x) {
  obs <- sum(x > 0)
  s1 <- sum(x == 1)
  s2 <- sum(x == 2)
  if (obs == 0) return(0)
  if (s2 > 0) {
    obs + (s1 * (s1 - 1)) / (2 * (s2 + 1))
  } else {
    obs + s1 * (s1 - 1) / 2
  }
}

observed_vec <- rowSums(mat_alfa_muestras > 0)
chao1_vec <- apply(mat_alfa_muestras, 1, calc_chao1_fila)
shannon_vec <- vegan::diversity(mat_alfa_muestras, index = "shannon")
simpson_vec <- vegan::diversity(mat_alfa_muestras, index = "simpson")

indices_alpha <- data.frame(
  Sample_name = colnames(counts_alpha),
  Observed = as.numeric(observed_vec[colnames(counts_alpha)]),
  Chao1 = as.numeric(chao1_vec[colnames(counts_alpha)]),
  Shannon = as.numeric(shannon_vec[colnames(counts_alpha)]),
  Simpson = as.numeric(simpson_vec[colnames(counts_alpha)]),
  Group = metadata_alpha$Group,
  Profundidad = as.numeric(colSums(counts_alpha)[colnames(counts_alpha)]),
  stringsAsFactors = FALSE
)

indices <- c("Observed", "Chao1", "Shannon", "Simpson")

resultados_alpha <- do.call(
  rbind,
  lapply(indices, function(indice) {
    vals <- indices_alpha[[indice]]
    grps <- indices_alpha$Group

    prueba <- stats::wilcox.test(vals ~ grps, exact = FALSE)
    med_hc <- median(vals[grps == "healthy control"], na.rm = TRUE)
    med_pd <- median(vals[grps == "Parkinson's disease"], na.rm = TRUE)

    data.frame(
      Indice = indice,
      p_valor = prueba$p.value,
      Mediana_control = med_hc,
      Mediana_Parkinson = med_pd,
      stringsAsFactors = FALSE
    )
  })
)
rownames(resultados_alpha) <- NULL
resultados_alpha$q_valor <- stats::p.adjust(resultados_alpha$p_valor, method = "BH")
resultados_alpha$Significativo <- !is.na(resultados_alpha$q_valor) & resultados_alpha$q_valor < 0.05

correlaciones_profundidad <- do.call(
  rbind,
  lapply(indices, function(indice) {
    prueba <- stats::cor.test(
      indices_alpha$Profundidad,
      indices_alpha[[indice]],
      method = "spearman",
      exact = FALSE
    )
    data.frame(
      Indice = indice,
      Correlacion_Spearman = unname(prueba$estimate),
      p_valor = prueba$p.value,
      stringsAsFactors = FALSE
    )
  })
)
rownames(correlaciones_profundidad) <- NULL
correlaciones_profundidad$q_valor <- stats::p.adjust(correlaciones_profundidad$p_valor, method = "BH")

datos_graficos_alpha <- do.call(
  rbind,
  lapply(indices, function(ind) {
    data.frame(
      Sample_name = indices_alpha$Sample_name,
      Group = indices_alpha$Group,
      Indice_raw = ind,
      Valor = indices_alpha[[ind]],
      stringsAsFactors = FALSE
    )
  })
)
rownames(datos_graficos_alpha) <- NULL

datos_graficos_alpha$Indice <- factor(
  datos_graficos_alpha$Indice_raw,
  levels = indices,
  labels = c("Riqueza observada", "Chao1", "Shannon", "Simpson")
)

grafico_alpha <- ggplot(
  datos_graficos_alpha,
  aes(x = Group, y = Valor, fill = Group)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 0.8) +
  facet_wrap(~ Indice, scales = "free_y", ncol = 2) +
  scale_fill_manual(
    values = c(
      "healthy control" = "#4C72B0",
      "Parkinson's disease" = "#C44E52"
    )
  ) +
  labs(
    title = "Diversidad alfa del microbioma intestinal",
    subtitle = "Comparacion entre controles sanos y Parkinson",
    x = "Grupo",
    y = "Valor del indice",
    fill = "Grupo"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "bottom"
  )

print(grafico_alpha)

cat("\nRESULTADOS DE DIVERSIDAD ALFA\n")
cat("-----------------------------\n")
print(resultados_alpha)

cat("\nCORRELACION CON PROFUNDIDAD DE SECUENCIACION\n")
cat("--------------------------------------------\n")
print(correlaciones_profundidad)

write.csv(indices_alpha, res_path("indices_diversidad_alfa.csv"), row.names = FALSE)
write.csv(resultados_alpha, res_path("estadistica_diversidad_alfa.csv"), row.names = FALSE)
write.csv(correlaciones_profundidad, res_path("correlacion_profundidad_alfa.csv"), row.names = FALSE)

ggsave(
  img_path("diversidad_alfa.png"),
  plot = grafico_alpha,
  width = 12,
  height = 9,
  dpi = 300
)

cat("\nANALISIS DE DIVERSIDAD ALFA COMPLETADO.\n")
cat("Resultados y grafico guardados correctamente.\n")

