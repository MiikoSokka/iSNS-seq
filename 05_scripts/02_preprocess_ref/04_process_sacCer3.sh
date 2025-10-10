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
SPIKEDIR="$GENOMEDIR/spikeins"

in_gz="$GENOMEDIR/sacCer3.fa.gz"
spike1="$SPIKEDIR/SNSmimic.fa"
spike2="$SPIKEDIR/BKGmimic.fa"
out_gz="$GENOMEDIR/sacCer3_spikeins.fa.gz"

# Sanity checks
for f in "$in_gz" "$spike1" "$spike2"; do
  [[ -f "$f" ]] || { echo "Missing file: $f" >&2; exit 1; }
done

# Helper: print stream/file and ensure it ends with exactly one newline
ensure_trailing_nl() {
  # If given a filename, read it; if no args, read stdin.
  # -0777 slurps whole input so we can test the final byte reliably.
  # We *only* add a newline if the input did not already end with one.
  if [ $# -gt 0 ]; then
    perl -0777 -pe 'END { print "\n" unless /\n\z/ }' -- "$1"
  else
    perl -0777 -pe 'END { print "\n" unless /\n\z/ }'
  fi
}

# Decompress + newline-sanitize each part + recompress
{
  # genome (gzipped)
  gzip -dc -- "$in_gz" | ensure_trailing_nl
  # spikes (plain FASTA)
  ensure_trailing_nl "$spike1"
  ensure_trailing_nl "$spike2"
} | gzip > "$out_gz"

echo "Wrote: $out_gz"
