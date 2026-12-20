# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq (Obeso1 vs Obeso2)

![Datos](https://img.shields.io/badge/datos-RNA--seq%20paired--end-green)
[![Entorno](https://img.shields.io/badge/ejecutar%20con-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![Scripts](https://img.shields.io/badge/scripts-Bash-4EAA25?logo=gnubash&logoColor=white)](scripts/)
[![Scripts R](https://img.shields.io/badge/scripts-R-276DC3?logo=r&logoColor=white)](scripts/)
[![Licencia: GPL v3](https://img.shields.io/badge/licencia-GPLv3-yellow.svg)](LICENSE)
[![Genes: información detallada](https://img.shields.io/badge/genes-informaci%C3%B3n%20detallada-8A2BE2)](Genes%20mas%20relevantes)

Este repositorio contiene un pipeline de análisis de expresión diferencial a partir de datos de RNA-seq, aplicado a un panel de 37 genes relacionados con la obesidad. 
Se comparan dos grupos de individuos con sobrepeso/obesidad: **Obeso1** (AbrahamSimpson, HomerSimpson) y **Obeso2** (MargeSimpson, PattyBouvier, SelmaBouvier).

## Objetivo

Identificar los genes del panel con expresión diferencial entre los grupos Obeso1 y Obeso2, y comparar los resultados de dos métodos (edgeR y DESeq2).

## Pipeline

El análisis sigue las etapas y herramientas recomendadas en la actividad. Todo el pipeline se lanza con el script principal `0_RNAseq.sh`, que ejecuta en orden el control de calidad, la cuantificación, la expresión diferencial con edgeR y DESeq2, y la comparativa entre ambos métodos:

| Etapa del análisis | Herramientas utilizadas | Script |
| :--- | :--- | :--- |
| **Control de calidad, reparación del emparejamiento y filtrado** | FastQC, fastp, MultiQC | `1_QC.sh` |
| **Pseudoalineamiento y cuantificación** | Salmon | `2_Cuantificacion.sh` |
| **Análisis de expresión diferencial y gráficos** | tximport, edgeR, DESeq2, ggplot2, pheatmap | `3_edgeR.R` , `4_DESeq2.R` |
| **Comparativa edgeR / DESeq2** | ggplot2 | `5_Comparativa.R` |

## Instalación
 
### Requisitos
 
- [Conda](https://docs.conda.io/) (o [Miniconda](https://docs.conda.io/en/latest/miniconda.html))
- Sistema Linux, macOS o Windows con WSL (los scripts se ejecutan en Bash)
 
### Pasos
 
1. Clona el repositorio:
 
   ```bash
   git clone https://github.com/GracePritchard/rnaseq-obesidad-SOPG-2026.git
   cd rnaseq-obesidad-SOPG-2026
   ```
 
2. Crea el entorno con todas las herramientas (FastQC, fastp, MultiQC, Salmon, R 4.5.3 y los paquetes de R):
 
   ```bash
   conda env create -f environment.yml
   ```
 
3. Actívalo:
 
   ```bash
   conda activate mubio03-rnaseq_Grupo22
   ```
 
4. Comprueba que las herramientas están disponibles:
 
   ```bash
   fastqc --version
   fastp --version
   multiqc --version
   salmon --version
   Rscript -e 'packageVersion("edgeR"); packageVersion("DESeq2"); packageVersion("tximport")'
   ```
 
## Preparación de los datos
 
Los datos no se incluyen en el repositorio. El pipeline usa la carpeta `TallerGrupal_Ficheros` proporcionada en la actividad, que debe contener:
 
```
TallerGrupal_Ficheros/
├── Fastqs/                 # <muestra>_R1.fastq.gz y <muestra>_R2.fastq.gz
├── Referencia.fasta        # secuencias de los 706 transcritos de los 37 genes
├── Transcrito_a_Gen.tsv    # relación transcrito-gen (sin cabecera)
└── Design.csv              # Sample, Condition, Edad, Sexo
```
  
> [!NOTE]
> Los FASTQ originales contienen en el fichero R1 copias de lecturas del mate 2 (y en el R2, del mate 1), que desemparejan los ficheros. El script `1_QC.sh` las elimina antes del filtrado y comprueba que R1 y R2 quedan emparejados.
 
## Instrucciones de uso
 
Todo el pipeline se ejecuta con el script principal `0_RNAseq.sh`, indicando la carpeta de datos, la carpeta de salida y los dos grupos a comparar (el segundo es el grupo de referencia):
 
```bash
bash scripts/0_RNAseq.sh "ruta/a/TallerGrupal_Ficheros" output "Sobrepeso/Obeso1" "Sobrepeso/Obeso2"
```
 
Las muestras de la comparativa se toman de `Design.csv` según los grupos indicados. Si la ruta tiene espacios, debe ir entre comillas.
 
El script ejecuta en orden:
 
1. **Control de calidad, reparación del emparejamiento y filtrado (FastQC, fastp, MultiQC):** `1_QC.sh`
2. **Pseudoalineamiento y cuantificación (Salmon):** `2_Cuantificacion.sh`
3. **Expresión diferencial con edgeR (tximport, edgeR), volcano plot y heatmap:** `3_edgeR.R`
4. **Expresión diferencial con DESeq2 (tximport, DESeq2):** `4_DESeq2.R`
5. **Comparativa entre edgeR y DESeq2:** `5_Comparativa.R`
 
## Resultados
 
```
output/
├── muestras.txt                      # muestras de la comparativa
├── 1_QC/
│   ├── Raw/ y Filtered/              # informes de FastQC antes y después del filtrado
│   ├── Limpios/                      # FASTQ con el emparejamiento reparado
│   ├── Trimmed/                      # FASTQ filtrados con fastp
│   ├── fastp/                        # informes de fastp
│   └── MultiQC/multiqc_report.html   # informe conjunto
├── 2_Cuantificacion/
│   └── <muestra>/quant.sf            # cuantificación de Salmon por muestra
└── 3_ExpresionDiferencial/
    ├── edgeR_resultados.txt          # resultados de edgeR (todos los genes)
    ├── edgeR_volcano.png             # volcano plot
    ├── edgeR_heatmap.png             # heatmap de los genes DE
    ├── DESeq2_resultados.txt         # resultados de DESeq2 (todos los genes)
    ├── Comparativa_edgeR_DESeq2.txt  # conteos por persona y resultados de ambos métodos
    ├── Tabla.txt                     # genes con p < 0,05
    └── Comparativa_edgeR_DESeq2.png  # tabla comparativa como imagen
```
En el repositorio se incluyen solo los resultados finales de la comparativa Obeso1 vs Obeso2: el informe de MultiQC y la carpeta [`output/3_ExpresionDiferencial/`](output/3_ExpresionDiferencial/). El resto se genera al ejecutar el pipeline.

> [!NOTE]
> Se consideran diferencialmente expresados los genes con p < 0,05 (sin corregir, por el reducido tamaño muestral) y |log2FC| ≥ 1.

## Lista de genes

El análisis se centra en un panel de 37 genes relacionados con la obesidad. Según la solidez de su relación con el peso corporal,
se agrupan en tres niveles (información en el fichero "Genes mas relevantes"):

- **Nivel 1 – Obesidad monogénica.** Una mutación basta para causar obesidad grave.
  La mayoría forman la vía leptina–melanocortina, el circuito del hipotálamo
  que regula el apetito y el gasto energético.
  `LEP` `LEPR` `POMC` `PCSK1` `MC4R` `MRAP2` `SIM1` `SH2B1` `NTRK2` `BDNF` `ADCY3` `KSR2`
- **Nivel 2 – Asociación poblacional robusta.** Variantes identificadas en estudios
  GWAS y de secuenciación de exomas con efecto claro sobre el IMC.
  `FTO` `TMEM18` `GPR75` `UBR2` `ANO4` `CALCR` `GIPR` `GPR151` `CREBRF` `PHIP` `CADM2`
- **Nivel 3 – Relación indirecta o de efecto pequeño.**
  `AGRP` `CNR1` `PPARG` `NRP1` `NRP2` `CADM1` `KIAA1109` `ROBO1` `PDE3B` `SPARC` `ANKRD27` `DPP9` `UHMK1` `KIAA0586`

En la mayoría de estos genes, la pérdida de función favorece la obesidad; en
`GPR75`, `GIPR` y `GPR151`, en cambio, es protectora.

**Genes diferencialmente expresados (Obeso1 vs Obeso2):** `LEPR` y `SH2B1` más
expresados en Obeso1; `MC4R`, `FTO` y `UBR2` más expresados en Obeso2.


## Autores
 
Este proyecto ha sido desarrollado de forma colaborativa para la asignatura *Secuenciación y Ómicas de Próxima Generación* (Máster en Bioinformática, UNIR):
 
- **Grace Zara Pritchard Nieves** - [GracePritchard](https://github.com/GracePritchard)
- **Iria Roca Otero** - [iriaRoca-UNIR](https://github.com/iriaRoca-UNIR)
- **Francisco de Borja Gómez Álvarez** - [franciscogomezalvarez2014-byte](https://github.com/franciscogomezalvarez2014-byte)
- **Iván Serrano González**-[ivansgq](https://github.com/ivansgq)


## Licencia
Este proyecto se distribuye bajo la licencia GNU General Public License v3.0 (GPL-3.0). Esto quiere decir que se puede utilizar, modificar y redistribuir libremente, siempre que las versiones derivadas se distribuyan también bajo esta misma licencia. El texto completo se puede consultar en el fichero [LICENSE](LICENSE).
 

