#================================================
# 1. Cargar Librerías
#================================================

library(DESeq2)
library(tidyverse)
library(pheatmap)
library(ggplot2)



#================================================
# 2. Importación de datos
#================================================

raw_count_matrix_url <- "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE110947&format=file&file=GSE110947_raw_counts_GRCh38.p13_NCBI.tsv.gz"
raw_metadata_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE110nnn/GSE110947/matrix/GSE110947_series_matrix.txt.gz"

#Descarga de raw counts
if(!file.exists("data/raw_data/GSE110947_raw_counts_GRCh38.p13_NCBI.tsv.gz")) {
  download.file(raw_count_matrix_url,
                destfile = "data/raw_data/GSE110947_raw_counts_GRCh38.p13_NCBI.tsv.gz",
                mode = "wb")
}

#Inspección de la data
raw_count_matrix <- read.delim("data/raw_data/GSE110947_raw_counts_GRCh38.p13_NCBI.tsv.gz")

dim(raw_count_matrix)
head(raw_count_matrix)
colnames(raw_count_matrix)[1:10]

#Descarga de metadata del experimento
if(!file.exists("data/raw_data/GSE110947_series_matrix.txt.gz")) {
  download.file(raw_metadata_url,
                destfile = "data/raw_data/GSE110947_series_matrix.txt.gz",
                mode = "wb")
}

#Inspección de la data
raw_metadata <- readLines("data/raw_data/GSE110947_series_matrix.txt.gz")

head(raw_metadata)
  

#================================================
# 3. Construcción de matriz de conteo
#================================================

#Almacenar los GeneID
gene_ids <- raw_count_matrix$GeneID

#Eliminar columna GeneID de la matrix
raw_count_matrix <- raw_count_matrix[ , -1]

#Convertir a matrix
count_matrix <- as.matrix(raw_count_matrix)
rownames(count_matrix) <- gene_ids
dim(count_matrix)


#================================================
# 4. Parsing del metadata
#================================================

#Extraer Sample_title
sample_title_lines <- raw_metadata[grep("!Sample_title",raw_metadata)]

#Separar por tabulaciones
sample_titles <- strsplit(sample_title_lines, "\t")[[1]]

#Eliminar etiqueta
sample_titles <- sample_titles[-1]

#Eliminar comillas
sample_titles <- gsub("\"", "", sample_titles)

#Inspección de Sample_titles
head(sample_titles)
length(sample_titles)
  

#================================================
# 5. Construcción de metadata base
#================================================

metadata_matrix <- data.frame(
  SampleID = colnames(count_matrix)
)

rownames(metadata_matrix) <- metadata_matrix$SampleID

all(rownames(metadata_matrix) == colnames(count_matrix))


#================================================
# 6. Extracción de variables experimentales
#================================================

#Agregar Sample_title a la matriz
metadata_matrix$SampleTitle <- sample_titles

#Agregar Donor a la matriz
metadata_matrix$Donor <- str_extract(metadata_matrix$SampleTitle, "HD[0-9]+")

#Agregar variable Condition a la matriz
metadata_matrix$Condition <- str_remove(metadata_matrix$SampleTitle, "_RNA-seq")
metadata_matrix$Condition <- str_remove(metadata_matrix$Condition, "HD[0-9]+_")

#Inspección de la matriz
head(metadata_matrix)
colnames(metadata_matrix)
unique(metadata_matrix$Condition)


#================================================
# 7. Filtrado de las matrices de metadata y count
#================================================

#Condiciones deseadas para el análisis
conditions_keep <- c(
  "T0",
  "BG_4h",
  "BG_24h",
  "RPMI_d6_4h",
  "RPMI_d6_LPS_4h"
)

metadata_filtered <- metadata_matrix %>%
  filter(Condition %in% conditions_keep)

count_filtered <- count_matrix[ , metadata_filtered$SampleID]

#Inspección de las matrices
table(metadata_filtered$Condition)

all(colnames(count_filtered) == rownames(metadata_filtered))

#Pre-filtrado de genes de baja expresión
genes_before <- nrow(count_filtered)

genes_keep <- rowSums(count_filtered >= 10) >= 3

count_filtered <- count_filtered[genes_keep, ]

genes_after <- nrow(count_filtered)

#Porcentaje de genes eliminados
porcentage_genes_eliminated <- (genes_before - genes_after) / genes_before * 100

paste0(porcentage_genes_eliminated, "%")


#================================================
# 8. Construcción del modelo
#================================================

#Preparación de medatada para el modelo
metadata_filtered$Donor <- factor(metadata_filtered$Donor)
metadata_filtered$Condition <- factor(metadata_filtered$Condition)

levels(metadata_filtered$Condition)

#Definir referencia
metadata_filtered$Condition <- relevel(metadata_filtered$Condition, ref = "T0")

#Construcción del objeto DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData = metadata_filtered,
  design = ~ Donor + Condition
)

#Ajuste del modelo
dds <- DESeq(dds)


#================================================
# 9. PCA
#================================================

#Variance Stabilizing Transformation
vsd <- vst(dds, blind = FALSE)

plotPCA(vsd, intgroup = "Condition")
plotPCA(vsd, intgroup = "Donor")

percentVar <- round(100 * attr(plotPCA(vsd, intgroup = "Condition", returnData = TRUE), "percentVar"))
percentVar


#================================================
# 10. Análisis diferencial | MA PLOTS
#================================================

#BG_4h vs T0
res_BG4h <- results(dds, contrast = c("Condition", "BG_4h", "T0"))

#Plot
plotMA(res_BG4h, ylim = c(-5, 5))

  # Conteo de genes 
  sum(res_BG4h$padj < 0.05 & res_BG4h$log2FoldChange > 1, na.rm = TRUE)
  sum(res_BG4h$padj < 0.05 & res_BG4h$log2FoldChange < -1, na.rm = TRUE)


#BG_24h vs T0
res_BG24h <- results(dds, contrast = c("Condition", "BG_24h", "T0"))

#Plot
plotMA(res_BG24h, ylim = c(-5, 5))

# Conteo de genes 
sum(res_BG24h$padj < 0.05 & res_BG24h$log2FoldChange > 1, na.rm = TRUE)
sum(res_BG24h$padj < 0.05 & res_BG24h$log2FoldChange < -1, na.rm = TRUE)

#RPMI_d6_LPS_4h vs RPMI_d6_4h
res_LPS <- results(dds, contrast = c("Condition", "RPMI_d6_LPS_4h", "RPMI_d6_4h"))

#Plot
plotMA(res_LPS, ylim = c(-5, 5))

# Conteo de genes 
sum(res_LPS$padj < 0.05 & res_LPS$log2FoldChange > 1, na.rm = TRUE)
sum(res_LPS$padj < 0.05 & res_LPS$log2FoldChange < -1, na.rm = TRUE)


#================================================
# 11. VOLCANO PLOTS
#================================================

volcano_plot <- function(res_object, title){
  
  # Convertir a dataframe
  res_df <- as.data.frame(res_object)
  
  # Eliminar NA
  res_df <- res_df[!is.na(res_df$padj), ]
  
  # Crear variable de significancia
  res_df$Significant <- "No"
  res_df$Significant[
    res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1
  ] <- "Yes"
  
  ggplot(res_df, aes(x = log2FoldChange,
                     y = -log10(padj),
                     color = Significant)) +
    geom_point(alpha = 0.6) +
    scale_color_manual(values = c("grey70", "pink")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(title = title,
         x = "Log2 Fold Change",
         y = "-Log10 adjusted p-value") +
    theme_minimal()
}

#Volcano Plots de las comparaciones
volcano_plot(res_BG4h, "BG 4h vs T0")
volcano_plot(res_BG24h, "BG 24h vs T0")
volcano_plot(res_LPS, "RPMI d6 LPS 4h vs RPMI d6 4h")

#================================================
# 12. HEAT MAPS
#================================================

# Función para generar heatmap por contraste
heatmap_DE <- function(top_genes, title){
  
  # Extraer matriz VST
  mat <- assay(vsd)[top_genes, ]
  
  # Escalar por gen
  mat_scaled <- t(scale(t(mat)))
  
  # Generar heatmap
  pheatmap(mat_scaled,
           annotation_col = metadata_filtered[, c("Condition", "Donor")],
           show_rownames = TRUE,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           main = title)
}

# Top 10 genes más significativos (eliminando NA)
top_BG4h  <- rownames(res_BG4h[order(res_BG4h$padj), ])[1:10]
top_BG24h <- rownames(res_BG24h[order(res_BG24h$padj), ])[1:10]
top_LPS   <- rownames(res_LPS[order(res_LPS$padj), ])[1:10]

# Generar heatmaps separados

heatmap_DE(top_BG4h,  "Top DE Genes: BG 4h vs T0")

heatmap_DE(top_BG24h, "Top DE Genes: BG 24h vs T0")

heatmap_DE(top_LPS,   "Top DE Genes: LPS d6 4h vs RPMI d6 4h")