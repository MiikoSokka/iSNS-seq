#!/usr/bin/env bash
set -euo pipefail

# Re-downloads every public reference file in 00_raw/ that was originally
# fetched by hand (browser / GEO web page) rather than by 01-04_fetch_*.sh or
# the 02_preprocess_ref scripts. Each file is checked against the MD5 of the
# copy used for the paper (recorded 2026-12-22), so a successful run means the
# inputs are byte-identical to the originals.
#
# Usage:
#   05_fetch_manual_downloads.sh            # download missing files, verify all
#   05_fetch_manual_downloads.sh --check    # only check that every URL still answers
#   05_fetch_manual_downloads.sh --verify   # only verify MD5 of files already on disk
#
# Needs: curl, gunzip, and md5sum (Linux/Oscar) or md5 (macOS).
#
# Not covered here:
#   00_raw/fastq/                     06_fetch_fastq_ENA.sh (ENA PRJEB95115)
#   00_raw/ref/sacCer3/published/     07_fetch_JohnUrban_files.sh, plus ORC summits in git
#   sacCer1_ARS_oridb.tsv, mmc2.xlsx  kept in git (no scriptable download); their
#                                     MD5s are also checked below, under MANUAL_ONLY.

if PROJECT_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)"; then :; else PROJECT_ROOT="$(pwd)"; fi

MODE="fetch"
case "${1:-}" in
  --check)  MODE="check" ;;
  --verify) MODE="verify" ;;
  "")       ;;
  *) echo "Unknown option: $1" >&2; exit 1 ;;
esac

RUNLOG="$PROJECT_ROOT/00_raw/ref/manual_downloads.fetch.log"
mkdir -p "$(dirname "$RUNLOG")"
exec > >(tee -a "$RUNLOG") 2>&1
echo "=== $(date -u +'%Y-%m-%dT%H:%M:%SZ')  mode=$MODE  root=$PROJECT_ROOT"

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  else md5 -q "$1"; fi
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath

# Columns: md5 <TAB> action <TAB> destination (relative to project root) <TAB> URL
#   action = plain   save as is
#            gunzip  URL is .gz; save decompressed
#            hg38main  keep only chr1-22, X, Y (as used for the RIANoverORI heatmaps)
MANIFEST=$(cat <<EOF
# --- hg38: Li et al. RIAN-seq, HEK293T (GSE254471) ---
d381faa6d787872ff24620758f8820f8	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042853_HEK293T_WT_rep1_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042853/suppl/GSM8042853_HEK293T_WT_rep1_pe_redup.bw
1dacb79147fd17a1f9590a037e1adb87	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042854_HEK293T_WT_rep2_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042854/suppl/GSM8042854_HEK293T_WT_rep2_pe_redup.bw
07957630ae13abad8349d414c343d24d	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042857_HEK293T-100U-RNASEH_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042857/suppl/GSM8042857_HEK293T-100U-RNASEH_pe_redup.bw
13fc95d7b772386f252f7f80b0783cdf	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042858_HEK293T_Spike-in_Ctrl_rep1_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042858/suppl/GSM8042858_HEK293T_Spike-in_Ctrl_rep1_pe_redup.bw
80ceeb5208dd43e5261186d1cc4f08e5	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042859_HEK293T_Spike-in_Ctrl_rep2_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042859/suppl/GSM8042859_HEK293T_Spike-in_Ctrl_rep2_pe_redup.bw
be7cd1cc15d3d15f98d91bb9e3986bec	plain	00_raw/ref/hg38/published/GSE254471_RAW/GSM8042860_HEK293T_Spike-in_RNASEH_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042860/suppl/GSM8042860_HEK293T_Spike-in_RNASEH_pe_redup.bw
# --- hg38: Akerman et al. core/stochastic origins (GSE128477) ---
b26cc572d0db239f7bbdf2d39bf14648	gunzip	00_raw/ref/hg38/published/GSE128477_RAW/GSE128477_Core_origins_hg38.bed	$GEO/series/GSE128nnn/GSE128477/suppl/GSE128477_Core_origins_hg38.bed.gz
209fc3db137bafa69f1f6a61b7266b5f	gunzip	00_raw/ref/hg38/published/GSE128477_RAW/GSE128477_Stochastic_origins_hg38.bed	$GEO/series/GSE128nnn/GSE128477/suppl/GSE128477_Stochastic_origins_hg38.bed.gz
# --- hg38: genome sizes and ENCODE blacklist v2 (Boyle lab) ---
dcd0298067316f3e86db6bc9b1d0a086	hg38main	00_raw/ref/hg38/genomes/hg38.chrom.sizes	$UCSC/hg38/bigZips/hg38.chrom.sizes
766848c2a632d1b9dd12fac98ce02bd3	gunzip	00_raw/ref/hg38/annotations/hg38-blacklist.v2.bed	https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
# --- mm10 genome (UCSC; used for GC content in analysis_RNaseH_specificity) ---
7e329b2bf419a9f5a7dc42c625c884ac	gunzip	00_raw/ref/mm10/genomes/mm10.fa	$UCSC/mm10/bigZips/mm10.fa.gz
5a103c9a15dd660c295a089ef5035672	plain	00_raw/ref/mm10/genomes/mm10.chrom.sizes	$UCSC/mm10/bigZips/mm10.chrom.sizes
# --- mm10: Li et al. RIAN-seq, mESC (GSE254469, part of GSE254471) ---
41136b7285ec854138a4849319d21363	plain	00_raw/ref/mm10/published/li_RIAN/GSM8042848_mESC_WT_rep1_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042848/suppl/GSM8042848_mESC_WT_rep1_pe_redup.bw
0e38008ebf6661608df0a8c2a8383823	plain	00_raw/ref/mm10/published/li_RIAN/GSM8042849_mESC_WT_rep2_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042849/suppl/GSM8042849_mESC_WT_rep2_pe_redup.bw
a1cff891466e733918b3ad7302b3814a	plain	00_raw/ref/mm10/published/li_RIAN/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042850/suppl/GSM8042850_mESC_Spike-in_Ctrl_rep1_pe_redup.bw
2276573f467bf2c3c3f9890a5571ddc0	plain	00_raw/ref/mm10/published/li_RIAN/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042851/suppl/GSM8042851_mESC_Spike-in_Ctrl_rep2_pe_redup.bw
e7b6ad191a094b717ca55fd0047a6e2c	plain	00_raw/ref/mm10/published/li_RIAN/GSM8042852_mESC_Spike-in_RNASEH_pe_redup.bw	$GEO/samples/GSM8042nnn/GSM8042852/suppl/GSM8042852_mESC_Spike-in_RNASEH_pe_redup.bw
# --- mm10: Pratto et al. OriSSDS (GSE148327) ---
79f0582c52a1462855f9ef1c81eed2fa	plain	00_raw/ref/mm10/published/pratto/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460454/suppl/GSM4460454_mm10_wt_Rep1.ALL.frags.RPKM.bigwig
a7126a4cd6ea7f598b8853e2c1dea44c	plain	00_raw/ref/mm10/published/pratto/GSM4460454_mm10_wt_Rep1.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460454/suppl/GSM4460454_mm10_wt_Rep1.NEG.frags.RPKM.bigwig
94ea1d2b1494d791b8a117d573b5c80e	plain	00_raw/ref/mm10/published/pratto/GSM4460454_mm10_wt_Rep1.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460454/suppl/GSM4460454_mm10_wt_Rep1.POS.frags.RPKM.bigwig
483472afa219536cf9810e264374e245	plain	00_raw/ref/mm10/published/pratto/GSM4460454_WT_Rep1.OriSSDS_Peaks.bedgraph.gz	$GEO/samples/GSM4460nnn/GSM4460454/suppl/GSM4460454_WT_Rep1.OriSSDS_Peaks.bedgraph.gz
afd80f00acf85ee0c290a83801a547c4	plain	00_raw/ref/mm10/published/pratto/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460455/suppl/GSM4460455_mm10_wt_Rep2.ALL.frags.RPKM.bigwig
78cd7b90b79af534cd3ea09a52f9af6c	plain	00_raw/ref/mm10/published/pratto/GSM4460455_mm10_wt_Rep2.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460455/suppl/GSM4460455_mm10_wt_Rep2.NEG.frags.RPKM.bigwig
97f995d923645aaff0b526070bad340c	plain	00_raw/ref/mm10/published/pratto/GSM4460455_mm10_wt_Rep2.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460455/suppl/GSM4460455_mm10_wt_Rep2.POS.frags.RPKM.bigwig
0b16189d7e7316488317ef25a60f7863	plain	00_raw/ref/mm10/published/pratto/GSM4460455_WT_Rep2.OriSSDS_Peaks.bedgraph.gz	$GEO/samples/GSM4460nnn/GSM4460455/suppl/GSM4460455_WT_Rep2.OriSSDS_Peaks.bedgraph.gz
b8b412c9c0e991fa1387b5d887741743	plain	00_raw/ref/mm10/published/pratto/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460456/suppl/GSM4460456_mm10_wt_Rep3.ALL.frags.RPKM.bigwig
d689d02cef90f38f23db78033d68c4c4	plain	00_raw/ref/mm10/published/pratto/GSM4460456_mm10_wt_Rep3.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460456/suppl/GSM4460456_mm10_wt_Rep3.NEG.frags.RPKM.bigwig
b19c21e7e68ab1e4ff14b37d5c0c890e	plain	00_raw/ref/mm10/published/pratto/GSM4460456_mm10_wt_Rep3.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460456/suppl/GSM4460456_mm10_wt_Rep3.POS.frags.RPKM.bigwig
ce7e09780b8201c4957692ba0bb64f95	plain	00_raw/ref/mm10/published/pratto/GSM4460456_WT_Rep3.OriSSDS_Peaks.bedgraph.gz	$GEO/samples/GSM4460nnn/GSM4460456/suppl/GSM4460456_WT_Rep3.OriSSDS_Peaks.bedgraph.gz
c8d2d7a227f989c54e6f235b744b7278	plain	00_raw/ref/mm10/published/pratto/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460457/suppl/GSM4460457_mm10_wt_Rep4.ALL.frags.RPKM.bigwig
9ef171909e495d9b13755b980bd44d48	plain	00_raw/ref/mm10/published/pratto/GSM4460457_mm10_wt_Rep4.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460457/suppl/GSM4460457_mm10_wt_Rep4.NEG.frags.RPKM.bigwig
12e7045b00ebdccc65e7204511c7adb9	plain	00_raw/ref/mm10/published/pratto/GSM4460457_mm10_wt_Rep4.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460457/suppl/GSM4460457_mm10_wt_Rep4.POS.frags.RPKM.bigwig
32d179271c2b7ec7e98b38ade5bac999	plain	00_raw/ref/mm10/published/pratto/GSM4460457_WT_Rep4.OriSSDS_Peaks.bedgraph.gz	$GEO/samples/GSM4460nnn/GSM4460457/suppl/GSM4460457_WT_Rep4.OriSSDS_Peaks.bedgraph.gz
025ca81f20834ae9146fd68c001e0b1f	plain	00_raw/ref/mm10/published/pratto/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460458/suppl/GSM4460458_mm10_wt_Rep5.ALL.frags.RPKM.bigwig
901a88587e5ca525d7f6b06641df70f0	plain	00_raw/ref/mm10/published/pratto/GSM4460458_mm10_wt_Rep5.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460458/suppl/GSM4460458_mm10_wt_Rep5.NEG.frags.RPKM.bigwig
83a0c65e2d42f6555977f829d143bc2c	plain	00_raw/ref/mm10/published/pratto/GSM4460458_mm10_wt_Rep5.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460458/suppl/GSM4460458_mm10_wt_Rep5.POS.frags.RPKM.bigwig
0b53b4744967df777530b5152d085087	plain	00_raw/ref/mm10/published/pratto/GSM4460458_WT_Rep5.OriSSDS_Peaks.bedgraph.gz	$GEO/samples/GSM4460nnn/GSM4460458/suppl/GSM4460458_WT_Rep5.OriSSDS_Peaks.bedgraph.gz
bee51f0cddf80012617fb6be2872173f	plain	00_raw/ref/mm10/published/pratto/GSM4460459_mm10_RNasewt_Rep4.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460459/suppl/GSM4460459_mm10_RNasewt_Rep4.NEG.frags.RPKM.bigwig
13ade590dd4d178953c51994a854c9bd	plain	00_raw/ref/mm10/published/pratto/GSM4460459_mm10_RNasewt_Rep4.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460459/suppl/GSM4460459_mm10_RNasewt_Rep4.POS.frags.RPKM.bigwig
a980fb8dd951f13185852ae838dd22b4	plain	00_raw/ref/mm10/published/pratto/GSM4460460_mm10_RNasewt_Rep5.NEG.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460460/suppl/GSM4460460_mm10_RNasewt_Rep5.NEG.frags.RPKM.bigwig
eaf40c391dfc27bdeec5682f3d17485f	plain	00_raw/ref/mm10/published/pratto/GSM4460460_mm10_RNasewt_Rep5.POS.frags.RPKM.bigwig	$GEO/samples/GSM4460nnn/GSM4460460/suppl/GSM4460460_mm10_RNasewt_Rep5.POS.frags.RPKM.bigwig
# --- mm9: Cayrou et al. SNS-seq (GSE68347); lifted to mm10 by 02_preprocess_ref/11_liftover_mm9_to_mm10_cayrou.sh ---
27af87eecfdb2af7f7011755603c37f6	gunzip	00_raw/ref/mm9/published/cayrou/GSM1668878_replicate_1.wig	$GEO/samples/GSM1668nnn/GSM1668878/suppl/GSM1668878_replicate_1.wig.gz
b0835161d5ae6c1f7fe7cb0bdf82633f	gunzip	00_raw/ref/mm9/published/cayrou/GSM1668879_replicate_2.wig	$GEO/samples/GSM1668nnn/GSM1668879/suppl/GSM1668879_replicate_2.wig.gz
9253be2fabc2b1f3e92debf8150c2e1c	gunzip	00_raw/ref/mm9/published/cayrou/GSM1668880_replicate_3.wig	$GEO/samples/GSM1668nnn/GSM1668880/suppl/GSM1668880_replicate_3.wig.gz
01a703a09d1e593b5aead166f95531f3	gunzip	00_raw/ref/mm9/published/cayrou/GSM1668882_Control_RNAseA.wig	$GEO/samples/GSM1668nnn/GSM1668882/suppl/GSM1668882_Control_RNAseA.wig.gz
# --- sacCer1: G4 motifs, Capra et al. 2010 PLoS Comput Biol, Dataset S1 ---
b28c80c17aa9141c304edb61f8b11454	plain	00_raw/ref/sacCer1/annotations/G4/DatasetS1.TXT	https://journals.plos.org/ploscompbiol/article/file?type=supplementary&id=10.1371/journal.pcbi.1000861.s001
EOF
)

# MD5s of the files that must be restored from an archive (see header).
MANUAL_ONLY=$(cat <<'EOF'
c44e2582c4bac19a50ba62e2ecb4d1a9	00_raw/ref/sacCer1/annotations/oridb/sacCer1_ARS_oridb.tsv
38cc052485eb9736f0d3ce91423d928f	00_raw/ref/sacCer1/published/2013_hawkins/mmc2.xlsx
EOF
)

n_ok=0; n_fail=0; failed=()

while IFS=$'\t' read -r md5 action rel url; do
  [[ -z "$md5" || "$md5" == \#* ]] && continue
  dest="$PROJECT_ROOT/$rel"

  if [[ "$MODE" == "check" ]]; then
    if curl -fsIL -o /dev/null "$url"; then echo "OK      $url"; n_ok=$((n_ok+1))
    else echo "MISSING $url"; n_fail=$((n_fail+1)); failed+=("$rel"); fi
    continue
  fi

  if [[ "$MODE" == "fetch" && ! -s "$dest" ]]; then
    echo "Downloading $rel"
    mkdir -p "$(dirname "$dest")"
    # Download to $dl with resume (-C -), so a dropped connection (curl error
    # 56 on GEO, 2026-12-23) picks up where it stopped, both on retry and on
    # the next run. Decompress/filter only after the download is complete.
    dl="$dest.download"; tmp="$dest.part"
    if ! curl -fL -C - --retry 5 --retry-all-errors --retry-delay 10 --progress-bar -o "$dl" "$url"; then
      echo "DOWNLOAD FAILED  $rel (rerun to resume)"
      n_fail=$((n_fail+1)); failed+=("$rel"); continue
    fi
    case "$action" in
      plain)    mv "$dl" "$tmp" ;;
      gunzip)   gunzip -c "$dl" > "$tmp" && rm -f "$dl" ;;
      hg38main) awk -F'\t' '$1 ~ /^chr([0-9]+|X|Y)$/' "$dl" | sort -k1,1 > "$tmp" && rm -f "$dl" ;;
      *) echo "Unknown action $action" >&2; exit 1 ;;
    esac
    mv "$tmp" "$dest"
  fi

  if [[ ! -s "$dest" ]]; then
    echo "ABSENT  $rel"; n_fail=$((n_fail+1)); failed+=("$rel"); continue
  fi
  got=$(md5_of "$dest")
  if [[ "$got" == "$md5" ]]; then echo "OK      $rel"; n_ok=$((n_ok+1))
  else echo "MD5 MISMATCH  $rel (expected $md5, got $got)"; n_fail=$((n_fail+1)); failed+=("$rel"); fi
done <<< "$MANIFEST"

if [[ "$MODE" != "check" ]]; then
  echo
  echo "Files kept in git (no scriptable download):"
  while IFS=$'\t' read -r md5 rel; do
    [[ -z "$rel" ]] && continue
    dest="$PROJECT_ROOT/$rel"
    if [[ ! -s "$dest" ]]; then echo "ABSENT  $rel"
    elif [[ "$(md5_of "$dest")" == "$md5" ]]; then echo "OK      $rel"
    else echo "MD5 MISMATCH  $rel"; fi
  done <<< "$MANUAL_ONLY"
fi

echo
echo "Done: $n_ok OK, $n_fail problem(s)."
if (( n_fail > 0 )); then printf '  %s\n' "${failed[@]}"; exit 1; fi
