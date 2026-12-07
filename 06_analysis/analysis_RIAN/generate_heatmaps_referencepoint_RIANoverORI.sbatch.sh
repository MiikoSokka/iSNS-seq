#!/usr/bin/env bash

#SBATCH -t 06:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH -o oscar_logs/RIANoverORI_%j.out
#SBATCH -e oscar_logs/RIANoverORI_%j.err

set -euo pipefail

mkdir -p oscar_logs

# Activate environment (adjust module names/versions to what Oscar actually has -
# run `module spider deeptools` / `module spider bedtools` first to check).
# If no module exists, fall back to a conda/mamba env instead:
#   module load miniconda3
#   conda activate deeptools_env   # env with deeptools + bedtools installed

module load bedtools2/2.31.1-i526

module load miniforge3/25.3.0
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate deeptools


# Resolve project root
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  true
else
  echo "Warning: not in git repo, falling back to pwd" >&2
  PROJECT_ROOT="$(pwd)"
fi

# Reuse the existing analysis script - it already uses `--numberOfProcessors max`,
# which will automatically pick up however many cores Slurm grants via --cpus-per-task.
bash "$PROJECT_ROOT/06_analysis/analysis_RIAN/generate_heatmaps_referencepoint_RIANoverORI.sh"
