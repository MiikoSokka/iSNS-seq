#!/usr/bin/env bash

#SBATCH -t 04:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH -o oscar_logs/correlation_RIAN_mouse_spikein_%j.out
#SBATCH -e oscar_logs/correlation_RIAN_mouse_spikein_%j.err

set -euo pipefail

mkdir -p oscar_logs

# Activate environment (adjust module names/versions to what Oscar actually has -
# run `module spider deeptools` first to check).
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

bash "$PROJECT_ROOT/06_analysis/analysis_RIAN_mouse_spikein/01_average_replicates.sh"
bash "$PROJECT_ROOT/06_analysis/analysis_RIAN_mouse_spikein/02_correlation_individual.sh"
bash "$PROJECT_ROOT/06_analysis/analysis_RIAN_mouse_spikein/03_correlation_averaged.sh"
