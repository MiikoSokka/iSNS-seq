#!/usr/bin/env bash
set -euo pipefail

# Resolve project root (fallback to current dir if not in a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

INDIR="$PROJECT_ROOT/02_intermediate/bam_raw"
OUTDIR="$PROJECT_ROOT/02_intermediate/bam_dedup"
mkdir -p "$OUTDIR"

THREADS="${THREADS:-4}"   # override: THREADS=8 ./02_dedup.sh
MAPQ="${MAPQ:-2}"         # min MAPQ to keep in the cleaned BAM

set -- "$INDIR"/*.bam
[ -e "${1:-}" ] || { echo "No BAMs in $INDIR"; exit 0; }

for bam in "$@"; do
  base="$(basename "${bam%.bam}")"
  markdup="$OUTDIR/$base.markdup.bam"
  dedup="$OUTDIR/$base.dedup.bam"

  echo "[$base] markdup with samtools..."
  # samtools pipeline (doesn't need read groups):
  # name-sort → fixmate → coord-sort → markdup
  tmpn="$(mktemp "$OUTDIR/$base.nsort.XXXXXX.bam")"
  tmpf="$(mktemp "$OUTDIR/$base.fixmate.XXXXXX.bam")"
  tmps="$(mktemp "$OUTDIR/$base.sort.XXXXXX.bam")"

  samtools sort   -@ "$THREADS" -n -o "$tmpn" "$bam"
  samtools fixmate -@ "$THREADS" -m "$tmpn" "$tmpf"
  samtools sort   -@ "$THREADS" -o "$tmps" "$tmpf"
  samtools markdup -@ "$THREADS" "$tmps" "$markdup"

  echo "[$base] dedup (drop unmapped/secondary/supplementary/duplicates/QC-fail; MAPQ>=$MAPQ), sort+index..."
  # -F 0xF04 filters: 0x4(unmapped) 0x100(secondary) 0x200(QCfail) 0x400(duplicate) 0x800(supplementary)
  samtools view -@ "$THREADS" -b -F1028 -f3  -q"$MAPQ" "$markdup" \
    | samtools sort -@ "$THREADS" -o "$dedup" -
  samtools index -@ "$THREADS" "$dedup"

  rm -f "$tmpn" "$tmpf" "$tmps"
  echo "[$base] done → $dedup  and  $dedup.bai"
done

echo "All done. Results in: $OUTDIR"