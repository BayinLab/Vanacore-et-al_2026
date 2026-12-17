#!/usr/bin/env bash
# Size-factor-scaled bigWigs, PCA and Pearson correlation.
# All plots use tracks scaled by 1 / DESeq2 size factor. Run after 04_differential_accessibility.R.
source scripts/common.sh
mkdir -p "$OUT"/{bigwig,qc}

# deepTools rejects blacklists with overlapping intervals
sort -k1,1 -k2,2n "$BLACKLIST" | bedtools merge > "$OUT/bigwig/blacklist.merged.bed"

bw=(); labels=()
for s in $(sample_ids); do
  sf=$(awk -F'\t' -v s="$s" '$1==s {print $2}' "$OUT/differential/size_factors.tsv")
  scale=$(awk -v f="$sf" 'BEGIN {printf "%.8f", 1/f}')
  bamCoverage -b "$OUT/bam/${s}_final.bam" -o "$OUT/bigwig/${s}.bw" \
      --binSize 10 --extendReads --scaleFactor "$scale" \
      --blackListFileName "$OUT/bigwig/blacklist.merged.bed" -p "$THREADS"
  bw+=("$OUT/bigwig/${s}.bw")
  cond=$(sample_field "$s" 2); sign="+"; [[ "$cond" == "CCNT1_Neg" ]] && sign="-"
  labels+=("CCNT1${sign} R$(sample_field "$s" 3)")
done

multiBigwigSummary BED-file --BED "$OUT/peaks/consensus_peaks.bed" -b "${bw[@]}" \
    --labels "${labels[@]}" -o "$OUT/qc/consensus_signal.npz" -p "$THREADS"
plotPCA -in "$OUT/qc/consensus_signal.npz" -o "$OUT/qc/pca.pdf"
plotCorrelation -in "$OUT/qc/consensus_signal.npz" --corMethod pearson \
    --whatToPlot heatmap --plotNumbers -o "$OUT/qc/pearson_correlation.pdf"
