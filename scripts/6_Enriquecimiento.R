rm(list=ls(all=TRUE))
options(stringsAsFactors = FALSE)
#------------------------------------------------------------------
#------------------------------------------------------------------
# Análisis de enriquecimiento GO con clusterProfiler, siguiendo el ejemplo del Tema 6 (p. 31).
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db) # Base de datos para Homo sapiens
  library(ggplot2)
})
#------------------------------------------------------------------
## Lectura de datos:
args <- commandArgs(TRUE)
dirdata <- args[1]
dir <- args[2]
grupoA <- args[3]	# Grupo problema
grupoB <- args[4]	# Grupo de referencia
## Directorios:
diroutput <- paste0(dir, "/3_ExpresionDiferencial")
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 1. Enriquecimiento funcional (Tema 6 de los apuntes):
# Lista de genes diferencialmente expresados (DEGs, edgeR) y los convertimos a IDs de Entrez:
te <- read.table(paste0(diroutput, "/edgeR_resultados.txt"), header=T, sep="\t")
genes <- te$gene[te$DE!="No DE"]
entrez_ids <- suppressMessages(bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db))
# Realizamos el análisis de enriquecimiento GO:
ego <- enrichGO(gene = entrez_ids$ENTREZID,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "BP", # Biological Process
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                readable = TRUE)
# Principales categorías enriquecidas:
cat("\nEnriquecimiento:\n")
head(ego)
write.table(as.data.frame(ego), paste0(diroutput, "/Enriquecimiento_GO.txt"), sep="\t", quote=F, row.names=F)
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 2. Barplot de términos enriquecidos:
grafico <- suppressWarnings(barplot(ego, showCategory=10))
ggsave(paste0(diroutput, "/Enriquecimiento_GO.png"), grafico, width=9, height=6, dpi=400, bg="white")
#------------------------------------------------------------------
#------------------------------------------------------------------