#!/usr/bin/env sh
# Build per-class BED6 from a GTF(.gz), one BED6 line per transcript.
# Output files: <basename>.<CLASS>.bed (e.g., sacCer3.ensGene.mRNA.bed)
# Uses only POSIX sh + gzip + awk + sort (BSD/macOS safe).

set -eu

# --- Resolve PROJECT_ROOT (prefer git, fallback to script dir) ---
if git rev-parse --show-toplevel >/dev/null 2>&1; then
  PROJECT_ROOT=$(git rev-parse --show-toplevel)
else
  # Fallback: directory of this script
  case "$0" in
    /*) script_dir=$(dirname "$0");;
    */*) script_dir=$(cd "$(dirname "$0")" && pwd);;
    *)   script_dir=$(pwd);;
  esac
  PROJECT_ROOT="$script_dir"
fi

in="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations/sacCer3.ensGene.gtf.gz"
outdir="$PROJECT_ROOT/00_raw/ref/sacCer3/annotations/"
mkdir -p "$outdir"

# --- Basic checks ---
if [ ! -r "$in" ]; then
  echo "ERROR: Input not readable: $in" >&2
  exit 2
fi

# Strip directory and extension(s) from input file to build base prefix
base=$(basename "$in")
base=${base%".gz"}
base=${base%".gtf"}

# Choose reader (no redirection inside command substitution)
lower_in=$(printf '%s' "$in" | tr 'A-Z' 'a-z')
case "$lower_in" in
  *.gz)
    if ! command -v gzip >/dev/null 2>&1; then
      echo "ERROR: gzip not found; needed for .gz input." >&2
      exit 3
    fi
    reader='gzip -dc'
    ;;
  *)
    reader='cat'
    ;;
esac

# Temp area (BSD/macOS-safe mktemp)
tmpdir=$(mktemp -d 2>/dev/null || mktemp -d -t gtf2classbed6)
cleanup() { rm -rf "$tmpdir"; }
trap cleanup EXIT INT HUP

# --- Parse GTF and emit per-class BED6 temp files ---
# BED6: chrom, start(0-based), end, name, score, strand
# Class is inferred from transcript_id suffix after last "_" (e.g., *_mRNA),
# else tries biotype keys, else "unknown".

$reader "$in" | awk -v out="$tmpdir" '
  BEGIN { FS = "\t" }

  function trim(s){ sub(/^[[:space:]]+/,"",s); sub(/[[:space:]]+$/,"",s); return s }

  function get_attr(a, key,   i,n,kv,t) {
    n = split(a, kv, ";")
    for (i=1; i<=n; i++) {
      t = trim(kv[i])
      if (t ~ "^" key "[[:space:]]+") {
        sub("^" key "[[:space:]]+", "", t)
        if (t ~ /^".*"$/) { sub(/^"/, "", t); sub(/"$/, "", t) }
        return t
      }
    }
    return ""
  }

  function infer_class(attr, tid,   cls, ks, i, v) {
    cls=""
    if (tid != "" && tid ~ /_/) { cls = tid; sub(/^.*_/, "", cls) }
    if (cls != "") return cls
    split("transcript_biotype transcript_type gene_biotype gene_type", ks, " ")
    for (i in ks) { v = get_attr(attr, ks[i]); if (v != "") return v }
    return "unknown"
  }

  /^#/ { next }

  $3 == "transcript" && NF >= 9 {
    chrom=$1; txStart=$4+0; txEnd=$5+0; strand=$7; attr=$9
    if (txStart < 1 || txEnd < txStart) next

    tid=get_attr(attr,"transcript_id")
    gname=get_attr(attr,"gene_name")
    name=(tid!=""?tid:(gname!=""?gname:"NA"))

    cls=infer_class(attr, tid)
    gsub(/[^A-Za-z0-9_.-]/, "_", cls)   # sanitize for filename

    bedStart = txStart - 1  # GTF 1-based -> BED 0-based
    score="."

    fn = out "/" cls ".bed.tmp"
    print chrom "\t" bedStart "\t" txEnd "\t" name "\t" score "\t" strand >> fn
    next
  }
' || {
  echo "ERROR: awk parsing failed." >&2
  exit 4
}

# --- Sort and finalize outputs with <basename>.<CLASS>.bed ---
found_any=0
# Iterate safely even if glob doesn’t match
set +e
for f in "$tmpdir"/*.bed.tmp; do
  [ -e "$f" ] || continue
  set -e
  found_any=1
  cls=$(basename "$f" .bed.tmp)
  LC_ALL=C sort -k1,1 -k2,2n "$f" > "$outdir/${base}.${cls}.bed"
done
set -e

if [ "$found_any" -eq 0 ]; then
  echo "WARNING: No transcript records found; no BED files written." >&2
else
  echo "Done. Wrote per-class BED6 files to: $outdir"
fi


# Process the mRNA beds to get TSS and TES
awk 'OFS="\t" { print $1, $2, $2+1, $4"_TSS", $5, $6 }' "${outdir}/sacCer3.ensGene.mRNA.bed" > "${outdir}/sacCer3.ensGene.mRNA_TSS.bed"
awk 'OFS="\t" { print $1, $3, $3+1, $4"_TES", $5, $6 }' "${outdir}/sacCer3.ensGene.mRNA.bed" > "${outdir}/sacCer3.ensGene.mRNA_TES.bed"

