rm(list=ls(all=TRUE))
options(stringsAsFactors = FALSE)
#------------------------------------------------------------------
#------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tximport)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})
#------------------------------------------------------------------
## Lectura de datos:
args <- commandArgs(TRUE)
dirdata <- args[1]
dir <- args[2]
grupoA <- args[3]	# Grupo problema
grupoB <- args[4]	# Grupo de referencia
## Umbrales (p sin corregir):
alpha <- 0.05 # nivel de significación
lfc <- 1 # log2 fold change mínimo
## Directorios:
dirsalmon <- paste0(dir, "/2_Cuantificacion")
diroutput <- paste0(dir, "/3_ExpresionDiferencial")
dir.create(diroutput, showWarnings=F)
## Diseño y relación transcrito-gen:
design <- read.csv(paste0(dirdata, "/Design.csv"))
design <- design[design$Condition%in%c(grupoA, grupoB),]
tx2gene <- read.table(paste0(dirdata, "/Transcrito_a_Gen.tsv"), header=F, sep="\t", col.names=c("TXNAME", "GENEID"))
files <- paste0(dirsalmon, "/", design$Sample, "/quant.sf")
names(files) <- design$Sample
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 1. Conteos por gen (tximport) y objeto de edgeR:
# tximport lee el quant.sf de Salmon de cada muestra y suma los conteos de los transcritos de cada gen:
txi.salmon <- tximport(files, type="salmon", tx2gene=tx2gene)
# Factor con los grupos; el primer nivel (grupoB) es la referencia de la comparación:
grupo <- factor(design$Condition, levels=c(grupoB, grupoA))
# DGEListFromTximport crea el objeto de edgeR (DGEList) con los conteos por gen:
dge <- suppressMessages(DGEListFromTximport(txi.salmon, group=grupo))
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 2. Expresión diferencial 
# edgeRUsersGuide.pdf (1.4 Quick Start):
keep <- filterByExpr(dge, group=grupo)
dge <- dge[keep, , keep.lib.sizes=F]
dge <- normLibSizes(dge)
mm <- model.matrix(~grupo)
fit <- glmQLFit(dge, mm)
qlf <- glmQLFTest(fit, coef=2)
# Extraemos todos los genes:
tt <- topTags(qlf, n=Inf)$table
tt$gene <- rownames(tt)
# Clasificación de los genes (p sin corregir):
tt$DE <- "No DE"
tt$DE[which(tt$PValue<alpha & tt$logFC>=lfc)] <- "Sobreexpresado"
tt$DE[which(tt$PValue<alpha & tt$logFC<=-lfc)] <- "Infraexpresado"
cat("\nTabla edgeR:\n")
tt[tt$DE!="No DE", c("logFC", "PValue", "DE")]
write.table(tt, paste0(diroutput, "/edgeR_resultados.txt"), sep="\t", quote=F, row.names=F)
#------------------------------------------------------------------
#------------------------------------------------------------------

#------------------------------------------------------------------
#------------------------------------------------------------------
## 3. Gráficos :
## Orden de las muestras (grupoA primero), nombres cortos y colores:
orden <- c(design$Sample[design$Condition==grupoA], design$Sample[design$Condition==grupoB])
nombres <- gsub("Simpson|Bouvier", "", orden)
etqA <- gsub("Sobrepeso/", "", grupoA)
etqB <- gsub("Sobrepeso/", "", grupoB)
colores <- c("Sobreexpresado"="#d64a2a", "Infraexpresado"="#2a78d6", "No DE"="#9a9a9a")	# Mayor en grupoA / mayor en grupoB / no DE
## Tema común (texto grande porque las figuras se reducen en el póster):
tema <- theme_classic(base_size=22) + theme(axis.text=element_text(size=18, colour="black"), legend.text=element_text(size=18), legend.title=element_blank(), plot.title=element_text(size=22, hjust=0), plot.title.position="plot")
#---------------------------------
# Volcano plot (p sin corregir; DE = p < alpha y |log2FC| >= lfc):
tt$DE <- factor(tt$DE, levels=c("Sobreexpresado", "Infraexpresado", "No DE"))
volcano <- ggplot(tt, aes(x=logFC, y=-log10(PValue))) +
  geom_hline(yintercept=-log10(alpha), linetype="dashed", colour="grey40") +
  geom_vline(xintercept=c(-lfc, lfc), linetype="dashed", colour="grey40") +
  geom_point(aes(fill=DE), shape=21, colour="white", size=5) +
  geom_text_repel(data=subset(tt, PValue<alpha), aes(label=gene), fontface="italic", size=20/.pt, box.padding=0.5, seed=1) +
  scale_fill_manual(values=colores, labels=c(paste("Mayor en", etqA), paste("Mayor en", etqB), "No DE")) +
  labs(x=bquote(log[2]~"fold change ("*.(etqA)*" / "*.(etqB)*")"), y=expression(-log[10]~p),
       title=paste(sum(tt$DE!="No DE"), "de", nrow(tt), "genes cambian entre los dos grupos")) +
  tema + theme(legend.position=c(0.99, 0.99), legend.justification=c(1, 1))
ggsave(paste0(diroutput, "/edgeR_volcano.png"), volcano, width=7.4, height=5.6, dpi=400, bg="white")
#---------------------------------
# Heatmap: expresión relativa de los genes DE en cada muestra.
genes_de <- tt$gene[tt$DE!="No DE"]
expr_data <- cpm(dge)[genes_de, ]
# Normalizamos con log2:
expr_data <- log2(expr_data + 1)
# z-score por gen y límite simétrico de la escala (blanco en 0):
z <- t(scale(t(expr_data)))
lim <- max(abs(z))
pheatmap(z, color=colorRampPalette(c("blue", "white", "red"))(100), breaks=seq(-lim, lim, length.out=101),
         annotation_col=data.frame(Grupo=factor(gsub("Sobrepeso/", "", grupo), levels=c(etqA, etqB)), row.names=colnames(z)),
         annotation_colors=list(Grupo=setNames(c("#FF9289", "#00DAE0"), c(etqA, etqB))), annotation_names_col=FALSE,
         labels_row=as.expression(lapply(rownames(z), function(x) bquote(italic(.(x))))), labels_col=nombres[match(colnames(z), orden)], angle_col=45,
         fontsize=30, border_color="white", main="z-score (log2 CPM)", legend_breaks=c(-1, 0, 1),
         cellwidth=110, cellheight=70, treeheight_row=60, treeheight_col=60,
         filename=paste0(diroutput, "/edgeR_heatmap.png"), width=15.5, height=9)
#------------------------------------------------------------------
#------------------------------------------------------------------


