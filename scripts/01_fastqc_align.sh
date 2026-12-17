#!/usr/bin/env bash
# FastQC, lane concatenation, Bowtie2 alignment to GRCm39, sorting and indexing.
# Usage: bash scripts/01_fastqc_align.sh [sample_id]
# Finds all lanes of a sample as <fastq_prefix>_*R1*.fastq.gz and <fastq_prefix>_*R2*.fastq.gz in FASTQ_DIR.
source scripts/common.sh
mkdir -p "$OUT"/{fastqc,fastq_merged,bam,logs}

for s in $(select_samples "${1:-}"); do
  p=$(sample_field "$s" 4)
  shopt -s nullglob
  r1=("$FASTQ_DIR/${p}"_*R1*.fastq.gz)
  r2=("$FASTQ_DIR/${p}"_*R2*.fastq.gz)
  shopt -u nullglob
  if [[ ${#r1[@]} -eq 0 || ${#r1[@]} -ne ${#r2[@]} ]]; then
    echo "ERROR: $s: found ${#r1[@]} R1 and ${#r2[@]} R2 files for prefix $p in $FASTQ_DIR" >&2
    exit 1
  fi

  fastqc -t "$THREADS" -o "$OUT/fastqc" "${r1[@]}" "${r2[@]}"
  cat "${r1[@]}" > "$OUT/fastq_merged/${s}_R1.fastq.gz"
  cat "${r2[@]}" > "$OUT/fastq_merged/${s}_R2.fastq.gz"

  bowtie2 --very-sensitive-local --no-mixed --no-discordant --dovetail --phred33 -I 10 -X 700 \
      -p "$THREADS" -x "$BOWTIE2_INDEX" \
      -1 "$OUT/fastq_merged/${s}_R1.fastq.gz" -2 "$OUT/fastq_merged/${s}_R2.fastq.gz" \
      2> "$OUT/logs/${s}_bowtie2.log" \
    | samtools view -Sb -F 4 -f 3 - \
    | samtools sort -@ "$THREADS" -o "$OUT/bam/${s}_sorted.bam" -
  samtools index -@ "$THREADS" "$OUT/bam/${s}_sorted.bam"
done
