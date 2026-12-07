#!/usr/bin/env python3
"""
STEP 6 - Output / summary.

Combines the STEP 4 group-median stats (1kb only - classification into
sensitive/resistant/background bins was never rerun at coarser resolutions)
with the STEP 5/8 multi-resolution correlation table into a per-dataset
verdict.

Correlation comparison logic (corrected after review - see git history /
conversation for the original, flawed version): comparing raw rho_vs_delta
to raw rho_vs_total is misleading, because delta_signal = max(untreated -
rnaseH, 0) is a clipped, lower-variance derived quantity that will generally
correlate somewhat less than the untreated total regardless of biology. The
informative comparison is instead RELATIVE: what fraction of rho_vs_total
does each candidate explanation preserve?
    fraction_delta = rho_vs_delta / rho_vs_total          (R-loop-sensitivity)
    fraction_gc    = partial_rho_gc_controlled / rho_vs_total   (GC bias)
Whichever fraction is larger is the bigger driver of the raw correlation.
This is computed at every bin size (1kb/10kb/100kb/1Mb) from
rnaseH_specificity_correlations_multires.csv (08_multiresolution_correlation.py).

pratto_POS_rep1/NEG_rep1 are excluded here (see _common.py) - they're just a
strand split of the same Rep1 ALL data already counted once as
pratto_ALL_rep1, so including them would double-count that replicate.

This script does not run any new analysis - it only synthesizes already-saved
CSVs, so it's fast and safe to re-run after tweaking thresholds below.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    PROJECT_ROOT = Path(
        subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    )
except subprocess.CalledProcessError:
    PROJECT_ROOT = Path.cwd()

INTDIR = PROJECT_ROOT / "02_intermediate" / "RNaseH_specificity"
OUTDIR = PROJECT_ROOT / "04_figures" / "RNaseH_specificity"

STEP4_CSV = INTDIR / "step4_group_stats.csv"
MULTIRES_CSV = OUTDIR / "rnaseH_specificity_correlations_multires.csv"
OUT_TXT = OUTDIR / "summary.txt"

MIN_RHO_FOR_RATIO = 0.05  # below this, rho_vs_total is too close to 0 for a fraction to be meaningful
BIN_ORDER = ["1kb", "10kb", "100kb", "1Mb"]


def main():
    if not STEP4_CSV.exists():
        sys.exit(f"Error: {STEP4_CSV} not found - run 04_stratified_boxplots.py first.")
    if not MULTIRES_CSV.exists():
        sys.exit(f"Error: {MULTIRES_CSV} not found - run 08_multiresolution_correlation.py first.")

    step4 = pd.read_csv(STEP4_CSV)
    multires = pd.read_csv(MULTIRES_CSV)
    multires["bin_size_label"] = pd.Categorical(multires["bin_size_label"], categories=BIN_ORDER, ordered=True)
    multires = multires.sort_values(["dataset", "bin_size_label"])

    lines = []
    lines.append("RNase-H specificity summary: does SNS-seq signal track the")
    lines.append("RNase-H-sensitive fraction of RIAN-seq signal, or shared GC bias?")
    lines.append("(pratto_POS_rep1/NEG_rep1 excluded - strand split of pratto_ALL_rep1, would double-count it)")
    lines.append("=" * 78)

    datasets = list(dict.fromkeys(multires["dataset"]))  # preserve first-seen order

    for track in datasets:
        med = step4[step4["track"] == track].set_index("group")["median_signal"] if "track" in step4.columns else pd.Series(dtype=float)
        has_all_groups = all(g in med.index for g in ["sensitive", "resistant", "background"])
        ordered = has_all_groups and (med["sensitive"] > med["resistant"] > med["background"])

        lines.append(f"\n[{track}]")
        if has_all_groups:
            lines.append(
                f"  1kb classification - median signal: sensitive={med['sensitive']:.4g}  "
                f"resistant={med['resistant']:.4g}  background={med['background']:.4g}"
                + ("  (sensitive > resistant > background: YES)" if ordered else "  (expected ordering: NO)")
            )
        else:
            lines.append("  WARNING: missing 1kb group stats for this track.")

        sub = multires[multires["dataset"] == track]
        n_delta_wins = 0
        n_gc_wins = 0
        n_unstable = 0
        for _, row in sub.iterrows():
            rho_total = row["rho_vs_total"]
            if abs(rho_total) < MIN_RHO_FOR_RATIO:
                lines.append(
                    f"  {row['bin_size_label']:>5s}: rho_total={rho_total:+.3f} too close to 0 - "
                    f"fraction comparison unstable/skipped"
                )
                n_unstable += 1
                continue
            frac_delta = row["rho_vs_delta"] / rho_total
            frac_gc = row["partial_rho_gc_controlled"] / rho_total
            driver = "R-loop-sensitive signal (delta)" if frac_delta > frac_gc else "GC content"
            if frac_delta > frac_gc:
                n_delta_wins += 1
            else:
                n_gc_wins += 1
            lines.append(
                f"  {row['bin_size_label']:>5s}: rho_total={rho_total:+.3f}  "
                f"delta retains {frac_delta*100:5.1f}% of it  |  GC-partial retains {frac_gc*100:5.1f}% of it  "
                f"-> {driver} explains more"
            )

        n_tested = n_delta_wins + n_gc_wins
        if n_tested == 0:
            verdict = "inconclusive (rho_total too weak at every resolution tested)"
        elif n_delta_wins == n_tested:
            verdict = f"R-loop-sensitivity (delta) explains more of the correlation than GC at all {n_tested}/{n_tested} resolutions tested"
        elif n_gc_wins == n_tested:
            verdict = f"GC content explains more of the correlation than R-loop-sensitivity at all {n_tested}/{n_tested} resolutions tested"
        else:
            verdict = f"mixed: R-loop-sensitivity dominates at {n_delta_wins}/{n_tested} resolutions, GC at {n_gc_wins}/{n_tested}"
        lines.append(f"  -> {verdict}")

    lines.append("\n" + "=" * 78)
    lines.append(
        "Note: cayrou_rep3 is flagged elsewhere (STEP 4 plot titles) as a likely"
        " lower-quality replicate (weak agreement with rep1/rep2); pratto_ALL_rep4"
        " has rho_vs_total near 0 at every resolution and is likely a low-quality/"
        " anomalous replicate too - weight both rows accordingly."
    )
    lines.append(
        "Note: the 1kb classification (sensitive/resistant/background ordering) was"
        " never rerun at 10kb/100kb/1Mb - only the correlation comparison was."
    )

    summary = "\n".join(lines)
    print(summary)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    OUT_TXT.write_text(summary + "\n")
    print(f"\n[STEP 6] Wrote: {OUT_TXT}")


if __name__ == "__main__":
    main()
