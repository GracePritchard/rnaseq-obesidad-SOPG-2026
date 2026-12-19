#!/bin/bash
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
# 0. Variables:
  DIRdata="$1"
  DIR="$2"
  MUESTRAS="$3"  # Archivo con el nombre de las muestras, una por línea
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
  DIRoutput="$DIR"/"1_QC"
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
  mkdir -p "$DIRoutput"/Raw "$DIRoutput"/Limpios "$DIRoutput"/Filtered "$DIRoutput"/Trimmed "$DIRoutput"/fastp
  cd "$DIRoutput"
#---------------------------------------------------------------------------
# 1. QC de los fastq de partida:
  for SAMPLE in $(cat "$MUESTRAS"); do
    fastqc -q -t 2 --outdir Raw "$DIRdata"/Fastqs/"$SAMPLE"_R1.fastq.gz "$DIRdata"/Fastqs/"$SAMPLE"_R2.fastq.gz
  done
#---------------------------------------------------------------------------
# 2. Reparación del emparejamiento de R1 y R2:
  # Los fastq originales traen copias de lecturas /2 en el R1 y de lecturas /1 en el R2, que desemparejan los ficheros.
  # Nos quedamos con las lecturas /1 en el R1 y con las /2 en el R2:
  for SAMPLE in $(cat "$MUESTRAS"); do
    for LECTURA in 1 2; do
      zcat "$DIRdata"/Fastqs/"$SAMPLE"_R"$LECTURA".fastq.gz | awk -v l="/$LECTURA" 'NR%4==1{ok=(substr($1, length($1)-1)==l)} ok' | gzip > Limpios/"$SAMPLE"_R"$LECTURA".fastq.gz
    done
    # Comprobamos que los nombres de R1 y R2 coinciden en el mismo orden:
    if [ "$(zcat Limpios/"$SAMPLE"_R1.fastq.gz | awk 'NR%4==1{sub(/\/1$/, ""); print}' | md5sum)" != "$(zcat Limpios/"$SAMPLE"_R2.fastq.gz | awk 'NR%4==1{sub(/\/2$/, ""); print}' | md5sum)" ]; then
      echo "$SAMPLE: ERROR, R1 y R2 siguen desemparejados" >&2
      exit 1
    fi
  done
#---------------------------------------------------------------------------
# 3. Filtrado por calidad y longitud:
  # Detección de adaptadores en lecturas pareadas, recorte por calidad en ventana deslizante (Q20, ventana de 4 pb) por ambos extremos y descarte de lecturas <50 pb:
  for SAMPLE in $(cat "$MUESTRAS"); do
    fastp -i Limpios/"$SAMPLE"_R1.fastq.gz -I Limpios/"$SAMPLE"_R2.fastq.gz -o Trimmed/"$SAMPLE"_R1_filtered.fastq.gz -O Trimmed/"$SAMPLE"_R2_filtered.fastq.gz --detect_adapter_for_pe --cut_front --cut_tail --length_required 50 --thread 2 --json fastp/"$SAMPLE".json --html fastp/"$SAMPLE".html 2> fastp/"$SAMPLE".log
  done
#---------------------------------------------------------------------------
# 4. QC después del filtrado:
  fastqc -q -t 2 --outdir Filtered Trimmed/*_filtered.fastq.gz
#---------------------------------------------------------------------------
# 5. Informe conjunto:
  multiqc -q -f -o MultiQC Raw fastp Filtered
#---------------------------------------------------------------------------
#---------------------------------------------------------------------------
