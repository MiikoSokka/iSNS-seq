#!/usr/bin/env bash
# Map paired-end FASTQs listed in 01_config/samples.tsv with Bowtie2, sort & index BAMs.
# BAMs saved under 02_intermediate/bam_raw/, named by sample_name with "_raw" suffix.
# Always use sacCer3_spikeins index under $PROJECT_ROOT/00_raw/ref/sacCer3/indexes/.

set -euo pipefail

# --------------------------- setup ---------------------------

# Resolve project root (fallback to current dir if not in a git repo)
if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then
  :
else
  echo "Warning: not inside a git repo; using current directory as PROJECT_ROOT." >&2
  PROJECT_ROOT="$(pwd)"
fi

CONFIG_TSV="$PROJECT_ROOT/01_config/samples.tsv"

# Output dirs
OUTDIR="${OUTDIR:-$PROJECT_ROOT/02_intermediate}"
SAMDIR="$OUTDIR/bam_raw"
mkdir -p "$SAMDIR"

# Threads
detect_cpus() {
  if command -v nproc >/dev/null 2>&1; then
    nproc
  elif [ "$(uname -s)" = "Darwin" ]; then
    sysctl -n hw.ncpu
  else
    getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1
  fi
}
CPUS_AVAIL="$(detect_cpus)"
THREADS="${THREADS_OVERRIDE:-$(( CPUS_AVAIL<100 ? CPUS_AVAIL : 100 ))}"

command -v bowtie2 >/dev/null 2>&1 || { echo "Error: bowtie2 not found." >&2; exit 1; }
command -v samtools >/dev/null 2>&1 || { echo "Error: samtools not found." >&2; exit 1; }

# Fixed Bowtie2 index base
GENOMEINDEX="$PROJECT_ROOT/00_raw/ref/sacCer3/genomes/indexes/sacCer3_spikeins"
if [ ! -e "${GENOMEINDEX}.1.bt2" ] && [ ! -e "${GENOMEINDEX}.1.bt2l" ]; then
  echo "Error: Bowtie2 index not found at $GENOMEINDEX.*bt2[l]" >&2
  exit 1
fi

say() { printf "%b" "$*"; }

# --------------------------- mapping loop ---------------------------

# Parse: sample_id, sample_name, fastq1, fastq2
awk -v OFS='\t' '
  BEGIN{FS="\t"}
  /^[[:space:]]*#/ {next}
  NF==0 {next}
  NR==1 && $1 ~ /^sample_id$/ {next}
  {print $1, $2, $3, $4}
' "$CONFIG_TSV" | while IFS=$'\t' read -r sample_id sample_name fastq1 fastq2; do
  READ1="$PROJECT_ROOT/$fastq1"
  READ2="$PROJECT_ROOT/$fastq2"

  if [ ! -f "$READ1" ] || [ ! -f "$READ2" ]; then
    echo "Error: FASTQ files not found for $sample_name ($sample_id)" >&2
    exit 1
  fi

  say "\nWorking on ${sample_name}:\n$READ1\n$READ2\n"
  say "\nMapping sample ${sample_name}..."

  SORTTMP="${TMPDIR:-$OUTDIR/tmp}/samtools_sort_${sample_name}"
  mkdir -p "$SORTTMP"

  bowtie2 \
    --threads "$THREADS" \
    -x "$GENOMEINDEX" \
    -1 "$READ1" \
    -2 "$READ2" \
    --maxins 1000 \
    --local \
    --dovetail \
    --soft-clipped-unmapped-tlen \
    -D 500 \
    -R 3 \
    -N 0 \
    -L 19 \
    -i C,1,0 \
    --score-min C,40,0 \
  | samtools sort -T "$SORTTMP/srt" -o "$SAMDIR/${sample_name}_raw.bam" -

  say "\nDone.\n"
done

# --------------------------- index BAMs ---------------------------

say "\nPrepare bam index..."
find "$SAMDIR" -type f -name "*.bam" -print0 \
  | while IFS= read -r -d '' bam; do
      samtools index "$bam"
    done
say "\nDone.\n"
