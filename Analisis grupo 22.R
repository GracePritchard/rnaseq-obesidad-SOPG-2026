if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c("tximport", "DESeq2"), ask = FALSE, update = FALSE)
library(tximport)
library(DESeq2)

setwd("C:/Users/usuario/Documents/DeSeq2_Grupo22")

design <- read.csv("Design.csv", stringsAsFactors = FALSE)
tx2gene <- read.delim("Transcrito_a_Gen.tsv", header = FALSE, stringsAsFactors = FALSE)

muestras_objetivo <- c(
  "AbrahamSimpson",
  "HomerSimpson",
  "MargeSimpson",
  "PattyBouvier",
  "SelmaBouvier"
)

sub_design <- subset(design, Sample %in% muestras_objetivo)
sub_design$Condition <- factor(
  sub_design$Condition,
  levels = c("Sobrepeso/Obeso1", "Sobrepeso/Obeso2")
)

# Ajusta esta ruta si los quant.sf vienen en subcarpetas (ej. "quant. sf/AbrahamSimpson/quant.sf")
files <- file.path("quant. sf", sub_design$Sample, "quant.sf")
names(files) <- sub_design$Sample

print(file.exists(files))

# Descomenta desde aqui cuando esten los archivos de cuantificacion:
tx2gene[, 1] <- sub("\\..*$", "", tx2gene[, 1])
 txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)
 dds <- DESeqDataSetFromTximport(txi, colData = sub_design, design = ~ Condition)
 dds <- dds[rowSums(counts(dds)) >= 10, ]
 dds <- DESeq(dds)
 res <- results(dds, contrast = c("Condition", "Sobrepeso/Obeso2", "Sobrepeso/Obeso1"))
 res_ordenado <- res[order(res$padj), ]
 write.csv(as.data.frame(res_ordenado), "DESeq2_Obeso2_vs_Obeso1.csv")
 print(head(res_ordenado, 10))