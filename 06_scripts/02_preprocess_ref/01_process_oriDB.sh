#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT=$(git rev-parse --show-toplevel)

IN_TSV="$PROJECT_ROOT/00_raw/ref/sacCer1/annotations/oridb/sacCer1_ARS_oridb.tsv"
OUTDIR="$PROJECT_ROOT/00_raw/ref/sacCer1/annotations/"

base="$(basename "${IN_TSV%.*}")"
OUT_CONF="$OUTDIR/${base}_confirmed.bed"
OUT_LIK="$OUTDIR/${base}_likely.bed"
OUT_DUB="$OUTDIR/${base}_dubious.bed"

# Empty/initialize outputs
: > "$OUT_CONF"
: > "$OUT_LIK"
: > "$OUT_DUB"

awk -F'\t' -v OFS='\t' \
    -v OUT_CONF="$OUT_CONF" -v OUT_LIK="$OUT_LIK" -v OUT_DUB="$OUT_DUB" '
NR==1 {
  # detect column indices
  for (i=1; i<=NF; i++) {
    hdr = tolower($i)
    if (hdr=="chr" || hdr=="chrom" || hdr=="chromosome") C=i
    else if (hdr=="start" || hdr=="chromstart") S=i
    else if (hdr=="end"   || hdr=="chromend")   E=i
    else if (hdr=="name"  || hdr=="id")         N=i
    else if (hdr=="status")                     T=i
  }
  if (!C || !S || !E || !N || !T) {
    print "ERROR: Missing one of required headers: chr/start/end/name/status" > "/dev/stderr"
    exit 1
  }
  next
}
{
  chr = $C
  # Just prefix "chr" to number if not already present
  if (chr !~ /^chr/) chr = "chr" chr

  status = tolower($T)
  line = chr OFS $S OFS $E OFS $N  # BED4

  if (status=="confirmed")      print line >> OUT_CONF
  else if (status=="likely")    print line >> OUT_LIK
  else if (status=="dubious")   print line >> OUT_DUB
}
END {
  # done
}
' "$IN_TSV"

# Simple counts
conf_n=$(wc -l < "$OUT_CONF" || echo 0)
lik_n=$(wc -l < "$OUT_LIK"   || echo 0)
dub_n=$(wc -l < "$OUT_DUB"   || echo 0)
echo "[OK] Wrote:
  $OUT_CONF ($conf_n lines)
  $OUT_LIK   ($lik_n lines)
  $OUT_DUB   ($dub_n lines)"
