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
# edgeRUsersGuide.pdf (2.14 Differential expression above a fold-change threshold):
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
nA <- length(which(design$Condition==grupoA))
etqA <- gsub("Sobrepeso/", "", grupoA)
etqB <- gsub("Sobrepeso/", "", grupoB)
colores <- c("Sobreexpresado"="#d64a2a", "Infraexpresado"="#2a78d6", "No DE"="#9a9a9a")	# Mayor en grupoA / mayor en grupoB / no DE
g1 <- "#1f7a5c"	# grupoA
g2 <- "#7a4fb5"	# grupoB
## Tema común (texto grande porque las figuras se reducen en el póster):
tema <- theme_classic(base_size=22) + theme(axis.text=element_text(size=18, colour="black"), legend.text=element_text(size=18), legend.title=element_blank(), plot.title=element_text(size=22, hjust=0), plot.title.position="plot")
# Volcano plot (p sin corregir; DE = p < alpha y |log2FC| >= lfc):
tt$nlp <- -log10(tt$PValue)
tt$DEf <- factor(tt$DE, levels=c("Sobreexpresado", "Infraexpresado", "No DE"))
# Etiquetamos los genes DE y los que tienen p < alpha sin llegar a |log2FC| >= lfc:
etiq <- tt[which(tt$PValue<alpha),]
ndif <- length(which(tt$DE!="No DE"))
xmax <- ceiling(max(abs(tt$logFC)))+0.6
volcano <- ggplot(tt, aes(x=logFC, y=nlp)) +
	geom_hline(yintercept=-log10(alpha), linetype="dashed", colour="grey40") +
	geom_vline(xintercept=c(-lfc, lfc), linetype="dashed", colour="grey40") +
	geom_point(aes(fill=DEf), shape=21, colour="white", size=5, stroke=0.8) +
	geom_text_repel(data=etiq, aes(label=gene), fontface="italic", size=20/.pt, min.segment.length=0.3, box.padding=0.5, point.padding=0.3, force=2, seed=1) +
	annotate("text", x=xmax-0.1, y=-log10(alpha)+0.08, label=paste0("p = ", gsub("\\.", ",", alpha)), hjust=1, vjust=0, size=18/.pt, colour="grey35") +
	scale_fill_manual(values=colores, labels=c(paste("Mayor en", etqA), paste("Mayor en", etqB), "No DE"), drop=F) +
	scale_x_continuous(limits=c(-xmax, xmax)) +
	scale_y_continuous(limits=c(0, max(tt$nlp)*1.12), expand=c(0, 0)) +
	labs(x=bquote(log[2]~"fold change ("*.(etqA)*" / "*.(etqB)*")"), y=expression(-log[10]~p), title=paste(ndif, "de", nrow(tt), "genes cambian entre los dos grupos")) +
	tema + theme(legend.position=c(0.99, 0.99), legend.justification=c(1, 1), legend.key.size=unit(0.6, "cm"))
ggsave(paste0(diroutput, "/edgeR_volcano.png"), volcano, width=7.4, height=5.6, dpi=400, bg="white")

# Heatmap: expresión relativa de los genes DE en cada muestra.
genes_de <- tt$gene[tt$DE!="No DE"]
expr_data <- cpm(dge)[genes_de, ]
# Normalizamos con log2:
expr_data <- log2(expr_data + 1)
# Nombre corto de los grupos para la anotación (sin "Sobrepeso/"), con Obeso1 primero:
grupo_corto <- factor(gsub("Sobrepeso/", "", grupo), levels=gsub("Sobrepeso/", "", levels(grupo)))
anotacion <- data.frame(Grupo=grupo_corto, row.names=colnames(dge))
# Colores de los grupos (distintos del rojo/azul del z-score):
colores_hm <- colorRampPalette(c("blue", "white", "red"))(100)
zmax <- max(abs(t(scale(t(expr_data)))))
cortes <- seq(-zmax, zmax, length.out=101)
# Nombres de los genes en cursiva:
genes_cursiva <- lapply(rownames(expr_data), function(x) bquote(italic(.(x))))
hm <- pheatmap(expr_data, scale="row", color=colores_hm, breaks=cortes, annotation_col=anotacion,
               labels_row=as.expression(genes_cursiva), labels_col=gsub("Simpson|Bouvier", "", colnames(expr_data)), angle_col=45,
               fontsize=30, border_color="white", main="Obeso 1 vs Obeso 2",
               cellwidth=85, cellheight=55, legend_breaks=c(-1, 0, 1), silent=TRUE)
png(paste0(diroutput, "/edgeR_heatmap.png"), width=13.5, height=8, units="in", res=250)
grid::grid.newpage()
grid::grid.draw(hm$gtable)
dev.off()
#------------------------------------------------------------------
#------------------------------------------------------------------

