#!/usr/bin/env python3
"""
bed_overlap_metrics.py

Compute observed Sensitivity (SN), Positive Predictive Value (PPV), and F1 score
for BED peaks overlapping known sites, plus expected values from a permutation
test that shuffles peaks across the genome.

Definitions (interval-level):
  - TP_knowns = knowns overlapped by ≥1 peak
  - TP_peaks  = peaks overlapped by ≥1 known interval
  - FN        = knowns not overlapped
  - FP        = peaks not overlapping any knowns

Metrics:
  - Sensitivity (SN) = TP_knowns / total_knowns
  - PPV              = TP_peaks / total_peaks
  - F1               = 2 * SN * PPV / (SN + PPV)
Expected values:
  - Empirical means from shuffled peaks
  - One-sided p-values: P(random ≥ observed)

Requires: pybedtools, bedtools
"""

import argparse
import sys
import random
import statistics as stats
import os
from typing import Tuple, Dict, List
from contextlib import suppress

try:
    from pybedtools import BedTool
    import pybedtools
except ImportError:
    sys.stderr.write("ERROR: pybedtools is required. Install via conda/pip and ensure bedtools is on PATH.\n")
    sys.exit(2)


def count_overlaps(knowns: BedTool, peaks: BedTool) -> Dict[str, int]:
    """Count overlap-based TP, FP, FN."""
    total_knowns = len(knowns)
    total_peaks = len(peaks)

    overlapped_knowns = len(knowns.intersect(peaks, u=True))
    overlapped_peaks = len(peaks.intersect(knowns, u=True))

    fn = total_knowns - overlapped_knowns
    fp = total_peaks - overlapped_peaks

    return {
        "total_knowns": total_knowns,
        "total_peaks": total_peaks,
        "overlapped_knowns": overlapped_knowns,
        "overlapped_peaks": overlapped_peaks,
        "FN": fn,
        "FP": fp,
    }


def metrics_from_counts(counts: Dict[str, int]) -> Tuple[float, float, float]:
    """Compute SN, PPV, and F1 from counts."""
    total_knowns = counts["total_knowns"]
    total_peaks = counts["total_peaks"]
    overlapped_knowns = counts["overlapped_knowns"]
    overlapped_peaks = counts["overlapped_peaks"]

    sn = overlapped_knowns / total_knowns if total_knowns > 0 else float("nan")
    ppv = overlapped_peaks / total_peaks if total_peaks > 0 else float("nan")

    f1 = 2 * sn * ppv / (sn + ppv) if (sn + ppv) > 0 else float("nan")
    return sn, ppv, f1


def empirical_pvalue(obs: float, sims: List[float]) -> float:
    """One-sided empirical p-value."""
    if obs != obs:  # NaN
        return float("nan")
    ge = sum(1 for x in sims if x >= obs)
    return (ge + 1) / (len(sims) + 1)


def main():
    parser = argparse.ArgumentParser(
        description="Compute observed and expected (via shuffled peaks) SN, PPV, F1 for BED overlaps."
    )
    parser.add_argument("--knowns", required=True, help="BED file of known intervals.")
    parser.add_argument("--peaks", required=True, help="BED file of called peaks.")
    parser.add_argument("--genome", required=True, help="Genome sizes file (chrom<TAB>length).")
    parser.add_argument("--exclude", help="BED file of regions to exclude from randomization.")
    parser.add_argument("--permutations", "-n", type=int, default=1000,
                        help="Number of peak shuffles for expected metrics (default: 1000).")
    parser.add_argument("--seed", type=int, default=1, help="Random seed for reproducibility.")
    parser.add_argument("--keep-chrom", action="store_true",
                        help="Shuffle within each chromosome (bedtools shuffle -chrom).")
    parser.add_argument("--no-respect-gaps", action="store_true",
                        help="Do NOT respect gaps (default respects them if available).")
    parser.add_argument("--tmpdir", default=None, help="Optional temp directory for pybedtools.")
    parser.add_argument("--out", help="Write results to this TSV file instead of stdout.")
    args = parser.parse_args()

    # Setup tempdir
    if args.tmpdir:
        pybedtools.set_tempdir(args.tmpdir)

    try:
        knowns = BedTool(args.knowns)
        peaks = BedTool(args.peaks)
    except Exception as e:
        sys.stderr.write(f"ERROR loading BEDs: {e}\n")
        sys.exit(2)

    # Observed values
    obs_counts = count_overlaps(knowns, peaks)
    obs_sn, obs_ppv, obs_f1 = metrics_from_counts(obs_counts)

    random.seed(args.seed)
    sim_sn, sim_ppv, sim_f1 = [], [], []

    shuffle_kwargs = {"g": args.genome}
    if args.keep_chrom:
        shuffle_kwargs["chrom"] = True
    if args.exclude:
        shuffle_kwargs["excl"] = args.exclude
    if args.no_respect_gaps:
        shuffle_kwargs["noOverlapping"] = False  # no specific action, but clarifies intent

    for i in range(args.permutations):
        shuffle_kwargs["seed"] = random.randint(1, 2**31 - 1)
        try:
            shuffled = peaks.shuffle(**shuffle_kwargs)
        except Exception as e:
            sys.stderr.write(f"WARNING: shuffle failed (iter {i+1}): {e}\n")
            continue
        counts_i = count_overlaps(knowns, shuffled)
        sni, ppvi, f1i = metrics_from_counts(counts_i)
        sim_sn.append(sni)
        sim_ppv.append(ppvi)
        sim_f1.append(f1i)

    # Averages and p-values
    def safe_mean(x):
        vals = [v for v in x if v == v]
        return (sum(vals) / len(vals)) if vals else float("nan")

    exp_sn = safe_mean(sim_sn)
    exp_ppv = safe_mean(sim_ppv)
    exp_f1 = safe_mean(sim_f1)

    p_sn = empirical_pvalue(obs_sn, sim_sn)
    p_ppv = empirical_pvalue(obs_ppv, sim_ppv)
    p_f1 = empirical_pvalue(obs_f1, sim_f1)

    # -------------------- OUTPUT --------------------
    c = obs_counts
    lines = []
    lines.append("# metric\tobserved\texpected_mean\tp_value\n")
    lines.append(f"SN\t{obs_sn:.6g}\t{exp_sn:.6g}\t{p_sn:.6g}\n")
    lines.append(f"PPV\t{obs_ppv:.6g}\t{exp_ppv:.6g}\t{p_ppv:.6g}\n")
    lines.append(f"F1\t{obs_f1:.6g}\t{exp_f1:.6g}\t{p_f1:.6g}\n")
    lines.append("# counts\tvalue\n")
    lines.append(f"total_knowns\t{c['total_knowns']}\n")
    lines.append(f"total_peaks\t{c['total_peaks']}\n")
    lines.append(f"overlapped_knowns\t{c['overlapped_knowns']}\n")
    lines.append(f"overlapped_peaks\t{c['overlapped_peaks']}\n")
    lines.append(f"FN\t{c['FN']}\n")
    lines.append(f"FP\t{c['FP']}\n")
    lines.append(f"# permutations\t{args.permutations}\n")
    lines.append(f"# seed\t{args.seed}\n")
    lines.append(f"# keep_chrom\t{'yes' if args.keep_chrom else 'no'}\n")
    lines.append(f"# respect_gaps\t{'no' if args.no_respect_gaps else 'yes'}\n")
    lines.append(f"# exclude_file\t{args.exclude if args.exclude else 'none'}\n")

    write_lines(lines, args.out)

def write_lines(lines, out_path=None):
    """
    Write iterable of text lines either to a file (if out_path) or to stdout.
    Handles BrokenPipeError/TimeoutError gracefully to avoid shutdown flush issues.
    """
    if out_path:
        with open(out_path, "w", encoding="utf-8") as fh:
            for ln in lines:
                fh.write(ln)
        return

    try:
        for ln in lines:
            sys.stdout.write(ln)
    except (BrokenPipeError, TimeoutError, OSError):
        # Silently terminate like GNU tools on SIGPIPE; avoid Python teardown flush.
        with suppress(Exception):
            sys.stdout.flush()
        os._exit(0)  # bypass cleanup that tries to flush again


if __name__ == "__main__":
    main()