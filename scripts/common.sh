# Shared setup for the shell scripts.
set -euo pipefail
source config/config.sh
sample_ids() { awk -F'\t' 'NR>1 {print $1}' "$SAMPLES"; }
sample_field() { awk -F'\t' -v s="$1" -v c="$2" 'NR>1 && $1==s {print $c}' "$SAMPLES"; }
# Samples to process: the argument, else the SLURM array task, else all samples.
select_samples() {
  if [[ -n "${1:-}" ]]; then echo "$1"
  elif [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then sample_ids | sed -n "${SLURM_ARRAY_TASK_ID}p"
  else sample_ids; fi
}
