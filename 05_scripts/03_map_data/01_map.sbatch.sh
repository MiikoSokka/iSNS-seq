#!/usr/bin/env bash

#SBATCH -J map
#SBATCH -p batch               # or 'gpu', 'largemem' etc. depending on Oscar partition
#SBATCH -t 24:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH -o mapping_logs/map_%j.out
#SBATCH -e mapping_logs/map_%j.err

set -euo pipefail

# Activate environment (module or conda)
module purge
module load bowtie2/2.5.3-qgscc2u samtools/1.16.1-txuglks

# Resolve project root
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  true
else
  echo "Warning: not in git repo, falling back to pwd" >&2
  PROJECT_ROOT="$(pwd)"
fi

# Reuse your existing mapping script
bash "$PROJECT_ROOT/06_scripts/03_map_data/01_map.sh"
