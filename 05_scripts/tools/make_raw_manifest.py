"""Write 00_raw/MANIFEST.md5 and 00_raw/MANIFEST_unused.md5 (md5sum -c format, paths relative to project root).

Usage: python3 05_scripts/tools/make_raw_manifest.py "$(git rev-parse --show-toplevel)"
Takes about 15 min on the analysis Mac (hashes ~15 GB).
Skips MSL3_01/MSL3_07 (never deposited), *.log, .DS_Store and .gitkeep.
MANIFEST_unused.md5 gets the files no analysis reads (see
00_raw/ref/sacCer3/published/README.txt); MANIFEST.md5 gets everything else.

Run on the original analysis copy, this writes the October 2025 checksums of
sacCer3_spikeins.fa, .fa.gz and .fa.fai. On 2026-12-23 those three lines in
MANIFEST.md5 were replaced by hand with the checksums of the files a clone
rebuilds (see RUN_ORDER.md, step 2). Rerunning this script there would undo that.
"""
import hashlib, os, re, sys

root = sys.argv[1]
raw = os.path.join(root, "00_raw")
pub = "00_raw/ref/sacCer3/published/"

skip_name = {".DS_Store", ".gitkeep"}
skip_re = [re.compile(r"^00_raw/fastq/MSL3_0[17]/"), re.compile(r"\.log$"),
           re.compile(r"^00_raw/MANIFEST")]


def unused(rel):
    if rel.startswith(pub + "OK_01-OEM-signal/"):
        return True
    if rel.endswith("FORKseq.inits.midpoints.roman.density.bedGraph"):
        return True
    if rel.startswith(pub + "ORC/"):
        if rel.startswith(pub + "ORC/04-control-k1-q001/") and rel.endswith("_summits.bed.gz"):
            return False
        if rel == pub + "ORC/04-control-k1-q001/README.txt":
            return False
        if rel.startswith(pub + "ORC/upper_directoryLevel_files/") and not rel.endswith(".gz"):
            return False
        return True
    if re.match(r"^00_raw/fastq/MSL3_\d+/MD5\.txt$", rel):
        return True
    return False


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


used, notused = [], []
for d, dirs, files in os.walk(raw):
    dirs.sort()
    for fn in sorted(files):
        if fn in skip_name:
            continue
        rel = os.path.relpath(os.path.join(d, fn), root)
        if any(r.search(rel) for r in skip_re):
            continue
        (notused if unused(rel) else used).append(rel)

for name, lst in (("MANIFEST.md5", used), ("MANIFEST_unused.md5", notused)):
    with open(os.path.join(raw, name), "w") as out:
        for rel in sorted(lst):
            out.write(f"{md5(os.path.join(root, rel))}  {rel}\n")
    print(name, len(lst))
