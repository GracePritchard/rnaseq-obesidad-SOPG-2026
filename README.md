# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq (Obeso1 vs Obeso2)

![Datos](https://img.shields.io/badge/datos-RNA--seq%20paired--end-green)
[![Entorno](https://img.shields.io/badge/ejecutar%20con-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![Scripts](https://img.shields.io/badge/scripts-Bash-4EAA25?logo=gnubash&logoColor=white)](scripts/)
[![Scripts R](https://img.shields.io/badge/scripts-R-276DC3?logo=r&logoColor=white)](scripts/)
[![Licencia: GPL v3](https://img.shields.io/badge/licencia-GPLv3-yellow.svg)](LICENSE)

Este repositorio contiene un pipeline de análisis de expresión diferencial a partir de datos de RNA-seq, aplicado a un panel de 37 genes relacionados con la obesidad. 
Se comparan dos grupos de individuos con sobrepeso/obesidad: **Obeso1** (AbrahamSimpson, HomerSimpson) y **Obeso2** (MargeSimpson, PattyBouvier, SelmaBouvier).

## Objetivo

El análisis sigue las etapas y herramientas recomendadas en la actividad. Las etapas de terminal (control de calidad, alineamiento y cuantificación) se lanzan juntas con el script principal 0_RNAseq.sh, y el análisis en R se ejecuta después con 3_edgeR.R 

## Pipeline

El análisis sigue las etapas y herramientas recomendadas en la actividad. Las etapas de terminal (control de calidad, alineamiento y cuantificación) se lanzan juntas con el script principal 0_RNAseq.sh, y el análisis de expresión diferencial se ejecuta después en R con uno de los dos métodos disponibles: 3_edgeR.R (edgeR) o 3_DESeq2.R (DESeq2):

 Etapa del análisis | Herramientas utilizadas | Script |
| :--- | :--- | :--- |
| **Control de calidad** | FastQC, fastp, MultiQC | `1_QC.sh` |
| **Alineamiento** | Salmon (pseudoalineamiento) | `2_Cuantificacion.sh` |
| **Cuantificación** | Salmon, tximport | `2_Cuantificacion.sh`, `3_edgeR.R` / `3_DESeq2.R` |
| **Análisis de expresión diferencial** | edgeR o DESeq2 | `3_edgeR.R` / `3_DESeq2.R` |
| **Visualización** | ggplot2, pheatmap | `3_edgeR.R` / `3_DESeq2.R` |

## Lista de genes

El análisis se centra en un panel de 37 genes relacionados con la obesidad. Según la solidez de su relación con el peso corporal,
se agrupan en tres niveles:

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

Esta información se recoge en el fichero: "Genes mas relevantes"

## Autores
 
Este proyecto ha sido desarrollado de forma colaborativa para la asignatura *Secuenciación y Ómicas de Próxima Generación* (Máster en Bioinformática, UNIR):
 
- **Grace Zara Pritchard Nieves** - [GracePritchard](https://github.com/GracePritchard)
- **Iria Roca Otero** - [iriaRoca-UNIR](https://github.com/iriaRoca-UNIR)
- **Francisco de Borja Gómez Álvarez** - [franciscogomezalvarez2014-byte](https://github.com/franciscogomezalvarez2014-byte)
- **Ivan Serrano Gonzalez**
  
## Licencia
Este proyecto se distribuye bajo la licencia GNU General Public License v3.0 (GPL-3.0). Esto quiere decir que se puede utilizar, modificar y redistribuir libremente, siempre que las versiones derivadas se distribuyan también bajo esta misma licencia. El texto completo se puede consultar en el fichero [LICENSE](LICENSE).
 

