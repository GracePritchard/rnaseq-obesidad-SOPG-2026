#!/bin/bash
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 0. Variables:

  DIRdata="$1" # Carpeta con los ficheros del taller: Fastqs/, Referencia.fasta, Transcrito_a_Gen.tsv y Design.csv
  DIR="$2" # Carpeta de salida
  GRUPO_A="$3" # Grupo problema (p.ej. "Sobrepeso/Obeso1")
  GRUPO_B="$4" # Grupo de referencia (p.ej. "Sobrepeso/Obeso2")

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------

  DIRscripts=$(dirname "$(readlink -f "$0")")
  DIRdata=$(readlink -f "$DIRdata")
  mkdir -p "$DIR"
  DIR=$(readlink -f "$DIR")
  MUESTRAS="$DIR"/muestras.txt

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 0. Muestras de la comparativa:
  grep -P "$GRUPO_A|$GRUPO_B" "$DIRdata"/Design.csv | cut -d, -f1 > "$MUESTRAS"

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 1. Control de calidad y filtrado:
  bash "$DIRscripts"/1_QC.sh "$DIRdata" "$DIR" "$MUESTRAS"

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 2. Pseudoalineamiento y cuantificación:
  bash "$DIRscripts"/2_Cuantificacion.sh "$DIRdata" "$DIR" "$MUESTRAS"

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 3. Expresión diferencial:
  Rscript "$DIRscripts"/3_edgeR.R "$DIRdata" "$DIR" "$GRUPO_A" "$GRUPO_B"
  Rscript "$DIRscripts"/4_DESeq2.R "$DIRdata" "$DIR" "$GRUPO_A" "$GRUPO_B"
  # Comparativa entre edgeR y DESeq2:
  Rscript "$DIRscripts"/5_Comparativa.R "$DIRdata" "$DIR" "$GRUPO_A" "$GRUPO_B"

#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
