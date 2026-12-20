suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
})

# Argumentos desde 0_RNAseq.sh: carpeta de datos, carpeta de salida, grupo problema y grupo de referencia
args <- commandArgs(TRUE)
dirdata <- args[1]
dir <- args[2]
grupoA <- args[3]
grupoB <- args[4]

design <- read.csv(file.path(dirdata, "Design.csv"), stringsAsFactors = FALSE)
tx2gene <- read.delim(file.path(dirdata, "Transcrito_a_Gen.tsv"), header = FALSE, stringsAsFactors = FALSE)

sub_design <- subset(design, Condition %in% c(grupoA, grupoB))
sub_design$Condition <- factor(
  sub_design$Condition,
  levels = c(grupoB, grupoA)
)

files <- file.path(dir, "2_Cuantificacion", sub_design$Sample, "quant.sf")
names(files) <- sub_design$Sample

tx2gene[, 1] <- sub("\\..*$", "", tx2gene[, 1])
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)
dds <- suppressMessages(DESeqDataSetFromTximport(txi, colData = sub_design, design = ~ Condition))
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- suppressMessages(DESeq(dds, quiet=TRUE))
# grupoA frente a grupoB (log2FC positivo = mayor expresión en grupoA, como en edgeR)
res <- results(dds, contrast = c("Condition", grupoA, grupoB))
res_ordenado <- res[order(res$padj), ]

# Resultados para 5_Comparativa.R (mismas columnas gene y DE que en edgeR)
dir_res <- file.path(dir, "3_ExpresionDiferencial")
dir.create(dir_res, showWarnings = FALSE)
tabla <- as.data.frame(res_ordenado)
tabla$gene <- row.names(tabla)
# Usamos los mismos umbrales que en edgeR:
tabla$DE <- "No DE"
tabla$DE[which(tabla$pvalue<0.05 & tabla$log2FoldChange>=1)] <- "Sobreexpresado"
tabla$DE[which(tabla$pvalue<0.05 & tabla$log2FoldChange<=-1)] <- "Infraexpresado"
cat("\nTabla DESeq2:\n")
tabla[tabla$DE!="No DE", c("log2FoldChange", "pvalue", "DE")]
write.table(tabla, file.path(dir_res, "DESeq2_resultados.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
