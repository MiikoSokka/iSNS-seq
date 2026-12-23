#!/usr/bin/env bash
set -euo pipefail

# Downloads the iSNS-seq and tSNS-seq reads from ENA project PRJEB95115
# (public since 2025-12-04) into 00_raw/fastq/<sample_id>/, under the file names
# Novogene delivered and 01_config/samples.tsv uses. ENA's "submitted files"
# are fetched rather than ENA's re-generated fastq, so the bytes match the
# Novogene MD5s, which are checked below.
#
#   sample_id  sample_name  ENA run      ENA library
#   MSL3_02    tSNS_rep1    ERR15973900  tSNSseq_rep1_lib
#   MSL3_03    iSNS_rep1    ERR15973898  iSNSseq_rep1_lib
#   MSL3_08    tSNS_rep2    ERR15973921  tSNSseq_rep2_lib
#   MSL3_09    iSNS_rep2    ERR15973899  iSNSseq_rep2_lib
#
# Usage: 06_fetch_fastq_ENA.sh [--verify]   (--verify: only check MD5s)
# About 1.3 GB in total; at ENA FTP speeds expect about 40 minutes.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

MODE="fetch"
[[ "${1:-}" == "--verify" ]] && MODE="verify"

# FTP is used because ENA's HTTPS endpoint returned 403 after a stalled transfer
# (2026-12-23); ENA FTP is slow (~0.6 MB/s here), so downloads resume on retry.
ENA=ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR159

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  else md5 -q "$1"; fi
}

# Columns: md5 (Novogene MD5.txt) <TAB> destination (relative to project root) <TAB> ENA URL
MANIFEST=$(cat <<EOF
553d9cfe2804834470b3d56f34e45e83	00_raw/fastq/MSL3_02/MSL3_02_CKDL210021095-1a-15_HMH2MDSX2_L3_1.fq.gz	$ENA/ERR15973900/tSNS_rep1_R1.fastq.gz
4d6fb9a5ef82f22b44735c452c0ee59d	00_raw/fastq/MSL3_02/MSL3_02_CKDL210021095-1a-15_HMH2MDSX2_L3_2.fq.gz	$ENA/ERR15973900/tSNS_rep1_R2.fastq.gz
9817339a1b052c3c80af62090a314dfa	00_raw/fastq/MSL3_03/MSL3_03_CKDL210021095-1a-3_HMH2MDSX2_L3_1.fq.gz	$ENA/ERR15973898/iSNS_rep1_R1.fastq.gz
3bd5ed7aa882894d429565bc60d06c29	00_raw/fastq/MSL3_03/MSL3_03_CKDL210021095-1a-3_HMH2MDSX2_L3_2.fq.gz	$ENA/ERR15973898/iSNS_rep1_R2.fastq.gz
b608352d021b9761128c2caf7122f135	00_raw/fastq/MSL3_08/MSL3_08_CKDL210021095-1a-18_HMH2MDSX2_L3_1.fq.gz	$ENA/ERR15973921/tSNS_rep2_R1.fastq.gz
98ec7b397a6b197e5ce80daa0d5a500f	00_raw/fastq/MSL3_08/MSL3_08_CKDL210021095-1a-18_HMH2MDSX2_L3_2.fq.gz	$ENA/ERR15973921/tSNS_rep2_R2.fastq.gz
5079c21328c82641adc999f4c253cca1	00_raw/fastq/MSL3_09/MSL3_09_CKDL210021095-1a-6_HMH2MDSX2_L3_1.fq.gz	$ENA/ERR15973899/iSNS_rep2_R1.fastq.gz
194cee03c7dee33aa3e16511b94374da	00_raw/fastq/MSL3_09/MSL3_09_CKDL210021095-1a-6_HMH2MDSX2_L3_2.fq.gz	$ENA/ERR15973899/iSNS_rep2_R2.fastq.gz
EOF
)

n_ok=0; n_fail=0
while IFS=$'\t' read -r md5 rel url; do
  [[ -z "$md5" ]] && continue
  dest="$PROJECT_ROOT/$rel"
  if [[ "$MODE" == "fetch" && ! -s "$dest" ]]; then
    echo "Downloading $rel"
    mkdir -p "$(dirname "$dest")"
    got=0
    for attempt in 1 2 3 4 5; do
      if curl -f -C - --progress-bar -o "$dest.part" "$url"; then got=1; break; fi
      echo "  transfer interrupted, resuming (attempt $attempt)" >&2
      sleep 10
    done
    # Leave an incomplete download as .part, so the next run resumes it
    (( got == 1 )) && mv "$dest.part" "$dest"
  fi
  if [[ -s "$dest" && "$(md5_of "$dest")" == "$md5" ]]; then
    echo "OK      $rel"; n_ok=$((n_ok+1))
  else
    echo "FAILED  $rel"; n_fail=$((n_fail+1))
  fi
done <<< "$MANIFEST"

echo "Done: $n_ok OK, $n_fail problem(s)."
(( n_fail == 0 ))
