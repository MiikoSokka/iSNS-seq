#!/usr/bin/env python3
"""
Split a BED into 6 files with equal counts by region size (end-start).
Output files are named with the size range of each class, e.g.:
  input.size_100-145.bed

Notes:
- Skips BED header-like lines starting with 'track' or 'browser'.
- Treats length as max(0, end-start). Lines with unparsable coords are skipped.
- Splits by equal counts (as equal as possible), not by numeric quantiles
  (ties are preserved; boundaries may be the same when many identical lengths).
"""

from __future__ import annotations
import argparse
import gzip
import os
from typing import List, Tuple, TextIO

NUM_CLASSES = 6

def smart_open(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def parse_bed_line(line: str) -> Tuple[str, int, int]:
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 3:
        raise ValueError("Less than 3 columns")
    chrom = parts[0]
    start = int(parts[1])
    end   = int(parts[2])
    return chrom, start, end

def chunk_sizes(n: int, k: int) -> List[int]:
    """Return list of chunk sizes (length k) that sum to n and differ by <=1."""
    base = n // k
    rem  = n % k
    return [base + (1 if i < rem else 0) for i in range(k)]

def main():
    ap = argparse.ArgumentParser(
        description="Split BED into 6 equal-count size classes (by end-start).")
    ap.add_argument("bed", help="Input BED file (.bed or .bed.gz)")
    ap.add_argument("-o", "--outdir", default=".",
                    help="Output directory (default: current dir)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    base = os.path.splitext(os.path.basename(args.bed))[0]
    if base.endswith(".bed"):
        base = base[:-4]

    # Read & collect rows with lengths
    rows: List[Tuple[int, str]] = []  # (length, original_line)
    total = 0
    skipped = 0
    with smart_open(args.bed) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("track") or line.startswith("browser"):
                # Skip header-like lines
                continue
            total += 1
            try:
                chrom, start, end = parse_bed_line(line)
                length = max(0, end - start)
                rows.append((length, line))
            except Exception:
                skipped += 1
                continue

    if not rows:
        raise SystemExit("No valid BED entries found.")

    # Sort by length ascending
    rows.sort(key=lambda x: x[0])

    # Split into k chunks (as equal in count as possible)
    sizes = chunk_sizes(len(rows), NUM_CLASSES)
    # Build index ranges
    cuts = []
    i = 0
    for s in sizes:
        cuts.append((i, i + s))
        i += s

    # Emit each chunk
    for idx, (a, b) in enumerate(cuts, start=1):
        if a == b:  # empty class (possible for tiny files)
            continue
        chunk = rows[a:b]
        min_len = chunk[0][0]
        max_len = chunk[-1][0]
        outname = f"{base}.size_{min_len}-{max_len}.bed"
        outpath = os.path.join(args.outdir, outname)
        with open(outpath, "w") as out:
            for _, line in chunk:
                out.write(line)

    # Simple report to stderr
    import sys
    print(f"Processed {total} lines; wrote {NUM_CLASSES} classes "
          f"(valid={len(rows)}, skipped={skipped}).", file=sys.stderr)

if __name__ == "__main__":
    main()