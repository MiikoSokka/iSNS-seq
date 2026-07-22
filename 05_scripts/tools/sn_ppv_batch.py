#!/usr/bin/env python3
"""
sn_ppv_batch_plot.py

Compute and plot Sensitivity (SN) and Positive Predictive Value (PPV)
for overlaps between a known BED file and one or more treatment BED files.

Example usage:
    python sn_ppv_batch_plot.py \
        --known_file ../../00_raw/ref/sacCer3/annotations/sacCer3_ARS_oridb_confirmed.midpoints.bed \
        --treatment_files ../../00_raw/ref/sacCer3/published/clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.mean.bed \
                          ../../00_raw/ref/sacCer3/published/clusteredFORK/weightedCenters/FORK.initiation-zone.weighted-center.median.bed \
                          ../../00_raw/ref/sacCer3/published/clusteredFORK/FORK.inits.midpoints.clustered-initiationzones.midpoints.bed \
        --extension 500 \
        --equalize_lengths False \
        --output_filename ../../04_figures/sensitivity_and_recall/FORK/ConfirmedORImidpoints_ext500bp
"""

import os
import sys
import argparse
import matplotlib.pyplot as plt
import sn_ppv_functions as snppv
import sn_ppv_plotting as spp


def main():
    parser = argparse.ArgumentParser(description="Compute and plot SN and PPV overlap metrics.")
    parser.add_argument("--known_file", required=True,
                        help="Path to known feature BED file (e.g., confirmed ORIs).")
    parser.add_argument("--treatment_files", required=True, nargs="+",
                        help="List of treatment BED files to compare (space-separated).")
    parser.add_argument("--extension", type=int, default=500,
                        help="Number of base pairs to extend known regions on each side (default: 500).")
    parser.add_argument("--equalize_lengths", default="False",
                        help="Equalize lengths: 'False', 'min', or integer (default: False).")
    parser.add_argument("--output_filename", required=True,
                        help="Full output path and filename base (no file extension).")
    args = parser.parse_args()

    # Normalize equalize_lengths argument
    if args.equalize_lengths.lower() == "false":
        equalize_lengths = False
    elif args.equalize_lengths.lower() == "min":
        equalize_lengths = "min"
    else:
        try:
            equalize_lengths = int(args.equalize_lengths)
        except ValueError:
            sys.exit("Error: --equalize_lengths must be False, 'min', or an integer.")

    # Ensure output directory exists
    output_dir = os.path.dirname(os.path.abspath(args.output_filename))
    os.makedirs(output_dir, exist_ok=True)

    print(f"\nKnown file: {args.known_file}")
    print(f"Treatment files: {args.treatment_files}")
    print(f"Extension: {args.extension}")
    print(f"Equalize lengths: {equalize_lengths}")
    print(f"Output base: {args.output_filename}\n")

    # Compute overlap metrics
    sn_results, ppv_results = snppv.process_overlap_counts(
        args.known_file,
        args.treatment_files,
        extension=args.extension,
        equalize_lengths=equalize_lengths
    )

    # Plot Sensitivity
    sn_plot_path = f"{args.output_filename}_SN.pdf"
    spp.plot_sn_curves(sn_results, title="Sensitivity (SN)", outpath=sn_plot_path, legend_ncol=1)
    plt.close()

    # Plot PPV
    ppv_plot_path = f"{args.output_filename}_PPV.pdf"
    spp.plot_ppv_curves(ppv_results, title="Positive Predictive Value (PPV)", outpath=ppv_plot_path, legend_ncol=1)
    plt.close()

    print(f"Plots saved to:\n  {sn_plot_path}\n  {ppv_plot_path}\n")


if __name__ == "__main__":
    main()