#!/usr/bin/env bash
set -euo pipefail

# Run this from the local iSNS-seq project root (PROJECT_ROOT).
# Copies everything generate_heatmaps_referencepoint_RIANoverORI.sh and its
# sbatch wrapper need in order to run on Oscar.

REMOTE_USER=msokka
REMOTE_HOST=ssh.ccv.brown.edu
REMOTE_ROOT=/users/msokka/nneretti/msokka/iSNS-seq

# Resolve the local project root and cd into it, so the relative source paths
# below work no matter where this script is invoked from.
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi
cd "$PROJECT_ROOT"

# rsync won't create missing parent directories on the remote side, so make
# sure they all exist on Oscar first.
ssh "$REMOTE_USER@$REMOTE_HOST" "mkdir -p \
  $REMOTE_ROOT/00_raw/ref/hg38/genomes \
  $REMOTE_ROOT/00_raw/ref/hg38/annotations \
  $REMOTE_ROOT/00_raw/ref/hg38/published/GSE254471_RAW \
  $REMOTE_ROOT/00_raw/ref/hg38/published/GSE128477_RAW \
  $REMOTE_ROOT/05_scripts/tools \
  $REMOTE_ROOT/06_analysis/analysis_RIAN"

# --- hg38 reference: chrom sizes + ENCODE blacklist ---
rsync -azvp --progress 00_raw/ref/hg38/genomes/     "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/00_raw/ref/hg38/genomes
rsync -azvp --progress 00_raw/ref/hg38/annotations/ "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/00_raw/ref/hg38/annotations

# --- published input data (RIAN-seq bigWigs + NS-seq origin peaks) ---
rsync -azvp --progress 00_raw/ref/hg38/published/GSE254471_RAW/ "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/00_raw/ref/hg38/published/GSE254471_RAW
rsync -azvp --progress 00_raw/ref/hg38/published/GSE128477_RAW/ "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/00_raw/ref/hg38/published/GSE128477_RAW

# --- shared tools used by the script (midpoint calc + provenance logging) ---
rsync -azvp --progress 05_scripts/tools/log_bash.sh      "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/05_scripts/tools/
rsync -azvp --progress 05_scripts/tools/get_midpoints.sh "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/05_scripts/tools/

# --- the analysis script itself + its sbatch wrapper ---
rsync -azvp --progress 06_analysis/analysis_RIAN/generate_heatmaps_referencepoint_RIANoverORI.sh        "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/06_analysis/analysis_RIAN/
rsync -azvp --progress 06_analysis/analysis_RIAN/generate_heatmaps_referencepoint_RIANoverORI.sbatch.sh "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/06_analysis/analysis_RIAN/

echo "Done syncing to Oscar."
echo "Next: ssh $REMOTE_USER@$REMOTE_HOST, then:"
echo "  cd $REMOTE_ROOT/06_analysis/analysis_RIAN && sbatch generate_heatmaps_referencepoint_RIANoverORI.sbatch.sh"

# --- once the Slurm job finishes, pull the results back down ---
# (run these from the local project root, after the job completes)
# rsync -azvp --progress "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/02_intermediate/matrices_RIANoverORI/ 02_intermediate/matrices_RIANoverORI/
# rsync -azvp --progress "$REMOTE_USER"@"$REMOTE_HOST":"$REMOTE_ROOT"/04_figures/heatmap_RIANoverORI/     04_figures/heatmap_RIANoverORI/
