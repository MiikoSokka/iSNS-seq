#!/usr/bin/env bash
set -euo pipefail

# Determine project root (prefer Git root, fallback to current directory)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  echo "Project root detected: $PROJECT_ROOT"
else
  echo "Warning: not inside a Git repository; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

# Create the full iSNS-seq project directory structure
mkdir -p \
  "$PROJECT_ROOT"/00_raw/fastq/{MSL3_02,MSL3_03,MSL3_08,MSL3_09} \
  "$PROJECT_ROOT"/00_raw/ref/sacCer1/{annotations/{G4,oridb},genomes,published} \
  "$PROJECT_ROOT"/00_raw/ref/sacCer3/{annotations,genomes/{indexes,spikeins},published} \
  "$PROJECT_ROOT"/01_config \
  "$PROJECT_ROOT"/02_intermediate/{bam_raw,bam_dedup,bam_dedup_noSpikeinChrM,bam_MSL} \
  "$PROJECT_ROOT"/03_results/peaks/{lanceotron_T1_C0.1_W400,lanceotron_T1_C0.5_W400,lanceotron_T1.5_C0.1_W400,lanceotron_T1.7_C0.1_W400,lanceotron_T2_C0.01_W400,lanceotron_T2_C0.1_W400} \
  "$PROJECT_ROOT"/03_results/tracks \
  "$PROJECT_ROOT"/04_figures \
  "$PROJECT_ROOT"/05_scripts/{00_QC_fasta,01_fetch_ref,02_preprocess_ref,03_map_data/mapping_logs,04_peak_calling,tools} \
  "$PROJECT_ROOT"/06_analysis/analysis_findPeakCallingThresholds/notebooks/exploratory/{plots_plusminus500_T1.5_C0.1,plots_plusminus500_T1.7_C0.1} \
  "$PROJECT_ROOT"/07_workflows \
  "$PROJECT_ROOT"/99_cache

# Add .gitkeep to every subdirectory except .git
find "$PROJECT_ROOT" -type d -not -path "$PROJECT_ROOT/.git/*" \
    -exec touch {}/.gitkeep \;

echo "✅ Directory structure created under: $PROJECT_ROOT"



