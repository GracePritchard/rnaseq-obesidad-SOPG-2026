rm(list=ls(all=TRUE))
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(ggplot2))
#------------------------------------------------------------------
#------------------------------------------------------------------
# Comparativa de los resultados de edgeR y DESeq2.
#------------------------------------------------------------------
## Lectura de datos:
args <- commandArgs(TRUE)
dirdata <- args[1]
dir <- args[2]
grupoA <- args[3]	# Grupo problema
grupoB <- args[4]	# Grupo de referencia
## Directorios:
dirsalmon <- paste0(dir, "/2_Cuantificacion")
diroutput <- paste0(dir, "/3_ExpresionDiferencial")
## Resultados de cada método:
te <- read.table(paste0(diroutput, "/edgeR_resultados.txt"), header=T, sep="\t")
td <- read.table(paste0(diroutput, "/DESeq2_resultados.txt"), header=T, sep="\t")
## Muestras (grupoA primero) y relación transcrito-gen:
design <- read.csv(paste0(dirdata, "/Design.csv"))
muestras <- c(design$Sample[design$Condition==grupoA], design$Sample[design$Condition==grupoB])
tx2gene <- read.table(paste0(dirdata, "/Transcrito_a_Gen.tsv"), header=F, sep="\t", col.names=c("TXNAME", "GENEID"))
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 1. Conteos por gen de cada individuo:
# Suma de las lecturas estimadas por Salmon (NumReads) de los transcritos de cada gen (como hace tximport):
conteos <- sapply(muestras, function(m){
  q <- read.table(paste0(dirsalmon, "/", m, "/quant.sf"), header=T, sep="\t")
  tapply(q$NumReads, tx2gene$GENEID[match(q$Name, tx2gene$TXNAME)], sum)
})
colnames(conteos) <- gsub("Simpson|Bouvier", "", muestras)
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 2. Tabla comparativa:
# Genes analizados por los dos métodos, en el orden de edgeR (de menor a mayor p):
genes <- te$gene[te$gene%in%td$gene]
e <- te[match(genes, te$gene),]
d <- td[match(genes, td$gene),]
tabla <- data.frame(
  Gen=genes,
  round(conteos[genes,]),
  log2FC_edgeR=round(e$logFC, 2),
  p_edgeR=signif(e$PValue, 3),
  DE_edgeR=e$DE,
  log2FC_DESeq2=round(d$log2FoldChange, 2),
  p_DESeq2=signif(d$pvalue, 3),
  DE_DESeq2=d$DE)
tabla$Coinciden <- ifelse(tabla$DE_edgeR==tabla$DE_DESeq2, "Sí", "No")
write.table(tabla, paste0(diroutput, "/Comparativa_edgeR_DESeq2.txt"), sep="\t", quote=F, row.names=F)
# Figura:
datos <- tabla[tabla$p_edgeR<0.05,]
datos$"log2FC(edgeR/DESeq2)" <- paste(datos$log2FC_edgeR, "/",datos$log2FC_DESeq2)
datos$"pvalue(edgeR/DESeq2)" <- paste(datos$p_edgeR, "/",datos$p_DESeq2)
datos <- datos[,c("Gen", colnames(conteos), "log2FC(edgeR/DESeq2)", "pvalue(edgeR/DESeq2)", "DE_edgeR", "DE_DESeq2")]
write.table(datos, paste0(diroutput, "/Tabla.txt"), sep="\t", quote=F, row.names=F)
# Tabla como imagen (ggplot2), del tamaño del hueco del póster (7.4 pulgadas de ancho):
# log2FC de edgeR / DESeq2 y, para los genes DE, grupo con mayor expresión según cada método
etq <- c("Sobreexpresado"=paste0("↑", gsub("Sobrepeso/", "", grupoA)), "Infraexpresado"=paste0("↑",gsub("Sobrepeso/", "", grupoB)), "No DE"="No DE")
fig <- data.frame(datos[, c("Gen", colnames(conteos))], log2FC=datos$"log2FC(edgeR/DESeq2)", edgeR=etq[datos$DE_edgeR], DESeq2=etq[datos$DE_DESeq2], check.names=F)
anchos <- c(0.75, rep(0.75, ncol(conteos)), 1.25, 0.85, 0.85)	# ancho de cada columna (pulgadas)
celdas <- data.frame(fila=rep(0:nrow(fig), each=ncol(fig)), col=rep(1:ncol(fig), nrow(fig)+1), texto=trimws(c(colnames(fig), t(fig))))
celdas$color <- ifelse(celdas$texto==etq["Sobreexpresado"], "#d64a2a", ifelse(celdas$texto==etq["Infraexpresado"], "#2a78d6", "black"))
tabla_fig <- ggplot(celdas, aes(x=cumsum(anchos)[col]-anchos[col]/2, y=-fila)) +
  geom_tile(aes(width=anchos[col], fill=factor(fila%%2)), height=1, colour="white") +
  geom_text(aes(label=texto, colour=color, fontface=ifelse(fila==0 | color!="black", "bold", "plain")), size=4) +
  scale_fill_manual(values=c("grey85", "grey95"), guide="none") + scale_colour_identity() +
  scale_x_continuous(expand=c(0, 0)) + scale_y_continuous(expand=c(0, 0)) +
  theme_void()
ggsave(paste0(diroutput, "/Comparativa_edgeR_DESeq2.png"), tabla_fig, width=sum(anchos), height=0.32*(nrow(fig)+1), dpi=400, bg="white")
#------------------------------------------------------------------
#------------------------------------------------------------------
## 3. Resumen:
# Genes DE con cada método y concordancia:
de_edger <- tabla$Gen[tabla$DE_edgeR!="No DE"]
de_deseq2 <- tabla$Gen[tabla$DE_DESeq2!="No DE"]
cat("\nGenes DE con edgeR:", length(de_edger), "-", de_edger, "\n")
cat("Genes DE con DESeq2:", length(de_deseq2), "-", de_deseq2, "\n")
cat("Genes DE con los dos métodos:", length(intersect(de_edger, de_deseq2)), "\n")
cat("Genes con distinta clasificación:", length(which(tabla$Coinciden=="No")), "-", tabla$Gen[tabla$Coinciden=="No"], "\n")
cat("Correlación de los log2FC (Pearson):", cor(tabla$log2FC_edgeR, tabla$log2FC_DESeq2), "\n\n")
#------------------------------------------------------------------
#------------------------------------------------------------------
