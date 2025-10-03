#!/usr/bin/env bash
set -euo pipefail

# Resolve project root (fallback to current dir if not a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

GENOMEDIR="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes"

# ---- config ----
if command -v getconf >/dev/null 2>&1; then
  _ncpu="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)"
else
  _ncpu=1
fi
THREADS="${THREADS:-${_ncpu}}"

if ! command -v bowtie2-build >/dev/null 2>&1; then
  echo "Error: bowtie2-build not found in PATH." >&2
  exit 1
fi

INDEXDIR="${GENOMEDIR}/indexes"
mkdir -p "$INDEXDIR"

echo "Using THREADS=${THREADS}"
echo "Writing indexes to: $INDEXDIR"
echo

have_full_index() {
  local prefix="$1"
  local small=( "${prefix}.1.bt2" "${prefix}.2.bt2" "${prefix}.3.bt2" "${prefix}.4.bt2" "${prefix}.rev.1.bt2" "${prefix}.rev.2.bt2" )
  local large=( "${prefix}.1.bt2l" "${prefix}.2.bt2l" "${prefix}.3.bt2l" "${prefix}.4.bt2l" "${prefix}.rev.1.bt2l" "${prefix}.rev.2.bt2l" )

  for f in "${small[@]}"; do [ -s "$f" ] || { small_complete=false; break; }; done 2>/dev/null || true
  if [ "${small_complete:-true}" = true ]; then return 0; fi

  for f in "${large[@]}"; do [ -s "$f" ] || { large_complete=false; break; }; done 2>/dev/null || true
  if [ "${large_complete:-true}" = true ]; then return 0; fi

  return 1
}

# ---- main loop: only .fa files directly under GENOMEDIR ----
shopt -s nullglob
for fa in "$GENOMEDIR"/*.fa; do
  [ -r "$fa" ] || { echo "Skipping unreadable: $fa" >&2; continue; }

  base="$(basename "$fa")"
  name="${base%.fa}"
  prefix="${INDEXDIR}/${name}"

  if have_full_index "$prefix"; then
    echo "[SKIP] Index exists for: $base"
    continue
  fi

  echo "[BUILD] $base -> ${prefix}.*"
  bowtie2-build -q --threads "$THREADS" "$fa" "$prefix"
  echo "[DONE ] $base"
  echo
done
shopt -u nullglob

echo "All done."
