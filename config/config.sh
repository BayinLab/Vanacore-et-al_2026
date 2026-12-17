# Edit these paths, then run every script from the repository root.
FASTQ_DIR="data/fastq"
BOWTIE2_INDEX="reference/GRCm39"          # built from GCF_000001635.27_GRCm39_genomic.fna
GTF="reference/GCF_000001635.27_GRCm39_genomic.gtf"
GENOME_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39"
GENOME_NAME="GCF_000001635.27_GRCm39_genomic"
BLACKLIST="resources/mm39-blacklist-NCBI.bed"
SAMPLES="config/samples.tsv"
OUT="results"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
