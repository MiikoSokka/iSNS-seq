#!/usr/bin/env bash
set -euo pipefail

# Downloads the OK-seq and FORK-seq reference files used by the analyses from
# John Urban's companion repository (https://github.com/JohnUrban/iSNS-seq),
# pinned to one commit so the content cannot change, and checks each file
# against the MD5 of the copy used for the paper (recorded 2026-12-22).
#
#   OK_02_OEM_summits/  OK-seq OEM summits (Smith & Whitehouse 2012 data,
#                       SRR364781/2), read by analysis_RecallPrecision
#   clusteredFORK/      FORK-seq initiation events, clustered initiation zones
#                       and weighted centres
#
# The ORC summits are kept in git instead (ORC/04-control-k1-q001/README.txt).
# OK_01-OEM-signal/ and ORC/{bam,bigwig,other peak folders} are not used by any
# analysis and are not fetched; see 00_raw/ref/sacCer3/published/README.txt.
#
# Usage: 07_fetch_JohnUrban_files.sh [--verify]   (--verify: only check MD5s)

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

MODE="fetch"
[[ "${1:-}" == "--verify" ]] && MODE="verify"

JOHN_COMMIT=ad4b5dd1d5389ede4888c3b216a6d8d3af9e8e80
BASE_URL="https://raw.githubusercontent.com/JohnUrban/iSNS-seq/${JOHN_COMMIT}/code/analyses"
DEST_ROOT="$PROJECT_ROOT/00_raw/ref/sacCer3/published"

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  else md5 -q "$1"; fi
}

# Columns: md5 <TAB> destination (under 00_raw/ref/sacCer3/published) <TAB> path in John's repo (under code/analyses)
MANIFEST=$(cat <<'END_MANIFEST'
47fe7d25ac22a2dd94f130ef811fa94a	clusteredFORK/drive-download-20260717T063411Z-1-001/FORKseq.inits.midpoints.plusminus500bp.roman.sorted.bed	fork/FORKseq.inits.midpoints.plusminus500bp.roman.sorted.bed
5457b12b9304dd6d7be07e9f846209ae	clusteredFORK/drive-download-20260717T063411Z-1-001/FORKseq.inits.midpoints.roman.sorted.bed	fork/FORKseq.inits.midpoints.roman.sorted.bed
de568feb3b9c592c64864e7d59cf7284	clusteredFORK/drive-download-20260717T063411Z-1-001/FORKseq.inits.range.roman.sorted.bed	fork/FORKseq.inits.range.roman.sorted.bed
b2bf650161bd6a644950acb7129f933d	clusteredFORK/fork-spacing.txt	fork/clusteredFORK/fork-spacing.txt
7f094b93c596edd13e8c8650dd7ac81a	clusteredFORK/FORK.inits.midpoints.clustered-initiationzones.bed	fork/clusteredFORK/FORK.inits.midpoints.clustered-initiationzones.bed
33baaef5464ff75c80e786a05554ee72	clusteredFORK/FORK.inits.midpoints.clustered-initiationzones.midpoints.bed	fork/clusteredFORK/FORK.inits.midpoints.clustered-initiationzones.midpoints.bed
829e424e7b29ed1bde13e1b9e6d266d3	clusteredFORK/FORK.inits.midpoints.rankedByClusterAndDistance.bed	fork/clusteredFORK/FORK.inits.midpoints.rankedByClusterAndDistance.bed
7e931ccae95c3f4984dc95679fe56843	clusteredFORK/random/random-sort-order-01.txt	fork/clusteredFORK/random/random-sort-order-01.txt
419dc0d20e4085c3b9f4a352aa5bc237	clusteredFORK/random/random-sort-order-02.txt	fork/clusteredFORK/random/random-sort-order-02.txt
1379724ea13e92ecc9a961c6382214f3	clusteredFORK/random/random-sort-order-03.txt	fork/clusteredFORK/random/random-sort-order-03.txt
50cce208ddab032af464b5348966d8e6	clusteredFORK/random/random-sort-order-04.txt	fork/clusteredFORK/random/random-sort-order-04.txt
5401b60fef962e7f247e8b30673e6a66	clusteredFORK/random/random-sort-order-05.txt	fork/clusteredFORK/random/random-sort-order-05.txt
c4646662394db4cdecbb933734d6e735	clusteredFORK/random/random-sort-order-06.txt	fork/clusteredFORK/random/random-sort-order-06.txt
6025455324fb883144828a227c63f494	clusteredFORK/random/random-sort-order-07.txt	fork/clusteredFORK/random/random-sort-order-07.txt
5e0e8e6155aa90de6a966e594052f0b7	clusteredFORK/random/random-sort-order-08.txt	fork/clusteredFORK/random/random-sort-order-08.txt
c812ce2fcf7ca4d1e2560f41fe2ab364	clusteredFORK/random/random-sort-order-09.txt	fork/clusteredFORK/random/random-sort-order-09.txt
ba3384084c9c5d0864c95c1b50463a6b	clusteredFORK/random/random-sort-order-10.txt	fork/clusteredFORK/random/random-sort-order-10.txt
9a8ac1a7120ceb37312c893de50ff534	clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.mean.bed	fork/clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.mean.bed
d3364494bd00eec1339e2ecd578519dc	clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.median.bed	fork/clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.median.bed
94967d91088d1883ecadef54a69aba95	OK_02_OEM_summits/whitehouse-2013-okseq-wt-yeast-pe-very-sensitive-local-q2-mergedreps-fragcov-swOEM.ranksorted.bed	okseq/peakcalls/whitehouse-2013-okseq-wt-yeast-pe-very-sensitive-local-q2-mergedreps-fragcov-swOEM.ranksorted.bed
0c140ba27d0d12f449eedece8a51ae2d	OK_02_OEM_summits/whitehouse-2013-okseq-wt-yeast-rep1-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed	okseq/peakcalls/whitehouse-2013-okseq-wt-yeast-rep1-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed
df5e019a1ecae3c8c018b812babf08d1	OK_02_OEM_summits/whitehouse-2013-okseq-wt-yeast-rep2-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed	okseq/peakcalls/whitehouse-2013-okseq-wt-yeast-rep2-very-sensitive-local-pe-q2-fragcov-swOEM.ranksorted.bed
END_MANIFEST
)

n_ok=0; n_fail=0
while IFS=$'\t' read -r md5 rel src; do
  [[ -z "$md5" ]] && continue
  dest="$DEST_ROOT/$rel"
  if [[ "$MODE" == "fetch" && ! -s "$dest" ]]; then
    mkdir -p "$(dirname "$dest")"
    curl -fsSL --retry 3 -o "$dest.part" "$BASE_URL/$src"
    mv "$dest.part" "$dest"
  fi
  if [[ -s "$dest" && "$(md5_of "$dest")" == "$md5" ]]; then
    echo "OK      $rel"; n_ok=$((n_ok+1))
  else
    echo "FAILED  $rel"; n_fail=$((n_fail+1))
  fi
done <<< "$MANIFEST"

echo "Done: $n_ok OK, $n_fail problem(s)."
(( n_fail == 0 ))
