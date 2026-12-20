#!/bin/bash
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 0. Variables:
  DIRdata="$1"
  DIR="$2"
  MUESTRAS="$3" # Archivo con el nombre de las muestras, una por línea
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
  DIRfq="$DIR"/"1_QC/Trimmed"
  DIRoutput="$DIR"/"2_Cuantificacion"
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
  mkdir -p "$DIRoutput"
  cd "$DIRoutput"
#---------------------------------------------------------------------------
# 1. Índice del transcriptoma de referencia:
  salmon index -t "$DIRdata"/Referencia.fasta -i index -p 2 > index.log 2>&1
#---------------------------------------------------------------------------
# 2. Pseudoalineamiento y cuantificación de cada muestra:
  # Tipo de librería detectado automáticamente (-l A) y corrección del sesgo de secuencia (--seqBias):
  for SAMPLE in $(cat "$MUESTRAS"); do
    salmon quant -i index -l A -1 "$DIRfq"/"$SAMPLE"_R1_filtered.fastq.gz -2 "$DIRfq"/"$SAMPLE"_R2_filtered.fastq.gz --seqBias -p 2 -o "$SAMPLE" > "$SAMPLE".log 2>&1
  done
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
