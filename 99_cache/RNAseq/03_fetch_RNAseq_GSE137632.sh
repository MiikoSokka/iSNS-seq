#!/usr/bin/env bash
set -euo pipefail

# ------------------- Define git root -------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Define target location -------------------
TARGET_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/bigwigs"
mkdir -p "$TARGET_DIR"

# ------------------- Define dataset info -------------------
# Mapped to Genome_build: R64 (saccer3)
GSE="GSE137632"
BASE_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/${GSE}/suppl"
TARFILE="${GSE}_RAW.tar"

# ------------------- Set logging -------------------
SCRIPT="$0"
RUNLOG="${TARGET_DIR}/${GSE}.fetch.log"
echo "$RUNLOG"
source "$PROJECT_ROOT/05_scripts/tools/log_bash.sh"
exec > >(tee -a "$RUNLOG") 2>&1

# ------------------- Download the full supp archive -------------------
echo "Downloading ${TARFILE} from GEO FTP..."
wget --continue --show-progress "${BASE_URL}/${TARFILE}"

# Extract only the BigWig files we need
echo "Extracting GSM4083546_wt_plus.bw and GSM4083546_wt_minus.bw..."
tar -xvf "${TARFILE}" \
    -C "$TARGET_DIR" \
    "GSM4083546_wt_plus.bw" \
    "GSM4083546_wt_minus.bw" \
    || {
        echo "Warning: BigWig files may be inside compressed subfiles (.gz)."
        echo "List contents with: tar -tvf ${TARFILE}"
    }

# Remove the tarfile that contain unrelevant files
rm "$TARFILE"

echo "Done."