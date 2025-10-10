#!/usr/bin/env bash
set -euo pipefail

# Minimal, CR/LF-hardened version that builds:
#   full_dest = $PROJECT_ROOT / rel_dest / name
# from a TSV manifest with headers: name, source_path, rel_dest (or dest_path)

PROJECT_ROOT=$(git rev-parse --show-toplevel)
MANIFEST="$PROJECT_ROOT/01_config/annotations.manifest.tsv"

echo "Project root: $PROJECT_ROOT"
echo "Manifest:     $MANIFEST"

# Parse manifest -> (name, url, rel_dest) triples.
# We aggressively strip CRs and trim whitespace from headers and fields.
awk '
BEGIN{FS="\t"}
# Skip comments & blank lines
$0 ~ /^[[:space:]]*#/ {next}
NF==0 {next}

# Utility: trim leading/trailing spaces and remove CR
function cleanse(s,   t){
  t = s
  gsub(/\r/,"",t)                                  # remove CR
  sub(/^[[:space:]]+/,"",t)                        # ltrim
  sub(/[[:space:]]+$/,"",t)                        # rtrim
  return t
}

NR==1 {
  for(i=1;i<=NF;i++){
    k = cleanse($i)
    k = tolower(k)
    h[k]=i
  }
  has_reldest = ("rel_dest" in h) ? 1 : (("dest_path" in h) ? 2 : 0)
  if (!("name" in h) || !("source_path" in h) || has_reldest==0) {
    print "ERROR: headers required: name, source_path, and rel_dest (or dest_path)" > "/dev/stderr"
    exit 1
  }
  nm=h["name"]; sp=h["source_path"]; dp=(has_reldest==1 ? h["rel_dest"] : h["dest_path"])
  next
}

{
  n  = cleanse($nm)
  u  = cleanse($sp)
  rd = cleanse($dp)
  if (n=="" || u=="" || rd=="") next
  print n "\t" u "\t" rd
}
' "$MANIFEST" | while IFS=$'\t' read -r name url rel_dest; do
  # Build "$full_dir" and "$full_dest" safely (preserve spaces)
  case "$rel_dest" in
    /*)  full_dir="$rel_dest" ;;
    *)   full_dir="${PROJECT_ROOT%/}/$rel_dest" ;;
  esac
  full_dest="$full_dir/$name"

  if [[ -s "$full_dest" ]]; then
    echo "Exists, skipping: $full_dest"
    continue
  fi

  echo "Downloading: $url"
  echo "     -> $full_dest"
  mkdir -p "$full_dir"
  wget -q --show-progress -O "$full_dest" "$url"
done

echo "Done."
