#!/usr/bin/env bash
# Consensus peak set: union (bedtools merge) of the filtered peaks of all samples.
source scripts/common.sh
files=()
for s in $(sample_ids); do files+=("$OUT/peaks/${s}_peaks.filtered.narrowPeak"); done
cat "${files[@]}" | sort -k1,1 -k2,2n | bedtools merge > "$OUT/peaks/consensus_peaks.bed"
echo "Consensus peaks: $(wc -l < "$OUT/peaks/consensus_peaks.bed")"
