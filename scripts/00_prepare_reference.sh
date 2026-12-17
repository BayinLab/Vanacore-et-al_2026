#!/usr/bin/env bash
# Download the NCBI RefSeq GRCm39 genome and annotation and build the Bowtie2 index.
source scripts/common.sh
mkdir -p reference

for ext in fna gtf; do
  f="reference/${GENOME_NAME}.${ext}"
  if [[ ! -s "$f" ]]; then
    curl -fL "${GENOME_URL}/${GENOME_NAME}.${ext}.gz" -o "${f}.gz"
    gunzip "${f}.gz"
  fi
done
bowtie2-build --threads "$THREADS" "reference/${GENOME_NAME}.fna" "$BOWTIE2_INDEX"
