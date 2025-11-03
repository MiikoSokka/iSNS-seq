#!/usr/bin/env bash
set -euo pipefail

# ------------------- Define git root -------------------
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

# ------------------- Define target location -------------------
TARGET_DIR="$PROJECT_ROOT/00_raw/ref/sacCer3/published/RNAseq"
mkdir -p "$TARGET_DIR"

# ------------------- Define dataset info -------------------
# Mapped to Genome_build: R64 (saccer3)
GSE="GSE162197"
BASE_URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE162nnn/${GSE}/suppl"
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
echo "Extracting the WT files..."
tar -xvf "${TARFILE}" \
    -C "$TARGET_DIR" \
    "GSM4946300_EV1_WT-1.txt.gz" \
    "GSM4946301_EV1_WT-2.txt.gz" \
    "GSM4946302_EV1_WT-3.txt.gz" \
    "GSM4946312_EV1_WT-4.txt.gz" \
    "GSM4946313_EV1_WT-5.txt.gz" \
    "GSM4946314_EV1_WT-6.txt.gz" \
    || {
        echo "Warning: BigWig files may be inside compressed subfiles (.gz)."
        echo "List contents with: tar -tvf ${TARFILE}"
    }

# Extract the gzipped files
shopt -s nullglob
for f in "$TARGET_DIR"/*.gz; do
  [ -f "$f" ] || continue
  echo "Decompressing: $f"
  gunzip "$f"
done


# Remove the tarfile that contain unrelevant files
rm "$TARFILE"

echo "Done."