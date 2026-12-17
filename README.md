# Bulk ATAC-seq analysis: CCNT1+ vs CCNT1-

Analysis code for bulk CATS-ATAC-seq of CCNT1+ (n = 3) and CCNT1- (n = 3) cerebellar nestin-expressıng progenitors mouse samples,
aligned to GRCm39.

## Data

- Raw reads: accession to be added.
- Genome and annotation: NCBI RefSeq `GCF_000001635.27` (GRCm39), downloaded and indexed by
  `scripts/00_prepare_reference.sh`.
- Blacklist: ENCODE mm10 v2 lifted over to mm39, provided in `resources/`.

## Setup

    conda env create -f envs/tools.yml
    conda env create -f envs/r.yml

Edit `config/config.sh` (paths) and `config/samples.tsv` (sample sheet).

## Run

Run from the repository root.

| Step | Command | Environment |
|---|---|---|
| Reference download and index | `bash scripts/00_prepare_reference.sh` | tools |
| Blacklist (optional, output provided) | `bash scripts/00_prepare_blacklist.sh` | tools |
| QC and alignment | `bash scripts/01_fastqc_align.sh` | tools |
| Filtering, deduplication, peaks | `bash scripts/02_filter_dedup_peaks.sh` | tools |
| Consensus peaks | `bash scripts/03_consensus_peaks.sh` | tools |
| Differential accessibility | `Rscript scripts/04_differential_accessibility.R` | r |
| Tracks, PCA, correlation | `bash scripts/05_tracks_qc.sh` | tools |
| Clustering | `Rscript scripts/06_cluster_differential_peaks.R` | r |
| Annotation and GO | `Rscript scripts/07_annotate_and_go.R` | r |

Steps 01 and 02 also accept a sample ID, or run as a SLURM array (`sbatch --array=1-6 ...`;
add your partition and resource options).

Optional QC and summary plots are in `scripts/optional/`.

FASTQ files are matched as `<fastq_prefix>_*R1*.fastq.gz` / `*R2*`, with any number of lanes.

The reference, alignment, consensus peak and track/QC scripts are generic implementations of the
parameters described in the paper's methods.

## Key parameters

- Alignment: `--very-sensitive-local --no-mixed --no-discordant --dovetail --phred33 -I 10 -X 700`
- Filtering: proper pairs, MAPQ >= 30, no mitochondrial or unplaced-scaffold reads,
  duplicates and blacklisted reads removed
- Peaks: MACS2 `-f BAMPE -g mm --keep-dup all -q 0.05`
- Differential accessibility: DESeq2 `~ condition`, apeglm shrinkage, peaks with >= 10 reads;
  adjusted p < 0.1 and |log2 fold change| > 0.5
- Tracks, PCA and correlation: 10 bp bigWigs scaled by 1 / DESeq2 size factor

## Citation

If you use this code, please cite:

Vanacore et al. (2026). Harnessing MYC and cyclin T1 to promote astroglia proliferation and
regenerative potential. https://www.biorxiv.org/content/10.64898/2026.12.10.772897v1

