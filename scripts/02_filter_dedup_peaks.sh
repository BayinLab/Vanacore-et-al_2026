#!/usr/bin/env bash
# MAPQ/chromosome filtering, duplicate removal, blacklist filtering and peak calling.
# Usage: bash scripts/02_filter_dedup_peaks.sh [sample_id]
source scripts/common.sh
mkdir -p "$OUT"/{bam,peaks,logs}

for s in $(select_samples "${1:-}"); do
  b="$OUT/bam/${s}"

  # MAPQ >= 30; drop mitochondrial reads (NC_005089.1) and unplaced scaffolds (NT_, NW_)
  samtools view -b -h -q 30 -e 'rname != "NC_005089.1" && rname !~ "NT_" && rname !~ "NW_"' \
      -@ "$THREADS" "${b}_sorted.bam" -o "${b}_filtered.bam"

  # Picard MarkDuplicates needs a read group
  picard AddOrReplaceReadGroups I="${b}_filtered.bam" O="${b}_rg.bam" \
      RGID=1 RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM="$s"
  picard MarkDuplicates I="${b}_rg.bam" O="${b}_dedup.bam" \
      M="$OUT/logs/${s}_dup_metrics.txt" REMOVE_DUPLICATES=true

  bedtools intersect -v -abam "${b}_dedup.bam" -b "$BLACKLIST" > "${b}_final.bam"
  samtools index -@ "$THREADS" "${b}_final.bam"

  macs2 callpeak -t "${b}_final.bam" -f BAMPE -g mm --keep-dup all -q 0.05 \
      -n "$s" --outdir "$OUT/peaks"
  bedtools intersect -v -a "$OUT/peaks/${s}_peaks.narrowPeak" -b "$BLACKLIST" \
      > "$OUT/peaks/${s}_peaks.filtered.narrowPeak"

  rm "${b}_filtered.bam" "${b}_rg.bam"
done
