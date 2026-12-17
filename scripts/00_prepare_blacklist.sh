#!/usr/bin/env bash
# ENCODE mm10 blacklist v2 (ENCFF547MET) -> mm39 (UCSC liftOver) -> NCBI RefSeq names.
# The output is already provided in resources/; run this only to regenerate it.
# Requires: curl, rsync, liftOver.
source scripts/common.sh
tmp=$(mktemp -d)

curl -fL "https://www.encodeproject.org/files/ENCFF547MET/@@download/ENCFF547MET.bed.gz" -o "$tmp/mm10.bed.gz"
gunzip -c "$tmp/mm10.bed.gz" | awk 'BEGIN{OFS="\t"} {print $1,$2,$3,"blacklist","1000","."}' > "$tmp/mm10.bed6"
rsync -a rsync://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz "$tmp/"
liftOver "$tmp/mm10.bed6" "$tmp/mm10ToMm39.over.chain.gz" "$tmp/mm39.bed6" "$tmp/unmapped.bed"

awk 'BEGIN {
  OFS="\t"
  split("67.7 68.8 69.7 70.7 71.7 72.7 73.7 74.7 75.7 76.7 77.7 78.7 79.7 80.7 81.7 82.7 83.7 84.7 85.7", a, " ")
  for (i=1; i<=19; i++) map["chr" i] = "NC_0000" a[i]
  map["chrX"]="NC_000086.8"; map["chrY"]="NC_000087.8"; map["chrM"]="NC_005089.1"
}
($1 in map) {print map[$1], $2, $3}' "$tmp/mm39.bed6" | sort -k1,1 -k2,2n > "$BLACKLIST"
echo "Wrote $(wc -l < "$BLACKLIST") regions to $BLACKLIST"
