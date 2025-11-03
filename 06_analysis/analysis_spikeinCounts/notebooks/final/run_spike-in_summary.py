#!/usr/bin/env python3

import subprocess
import os
from readAndCountBws_functions import get_project_root, summarize_bigwigs

PROJECT_ROOT = get_project_root()
print(f"Project root: {PROJECT_ROOT}")

# Paths
r_script = "plot_spikeins.R"
output_folder = os.path.join(PROJECT_ROOT, '04_figures/spikein_CPMs')
input_tsv = os.path.join(output_folder, "spikein_sums.tsv")
output_filename = "plot_spikeinCPM.png"
os.makedirs(output_folder, exist_ok=True)

# Define folder and files
bw_folder = os.path.join(PROJECT_ROOT, '03_results/tracks/')
bw_files = [
    os.path.join(bw_folder, "iSNS_rep1_raw.bigwig"),
    os.path.join(bw_folder, "iSNS_rep2_raw.bigwig"),
    os.path.join(bw_folder, "tSNS_rep1_raw.bigwig"),
    os.path.join(bw_folder, "tSNS_rep2_raw.bigwig"),
]

# Run summary
df_signal = summarize_bigwigs(bw_files, out_tsv=input_tsv)

# Generate the plot
print(df_signal)

# Run R script
subprocess.run(["Rscript", r_script, input_tsv, os.path.join(output_folder, output_filename)], check=True)

print(f"✅ R script finished and saved plot to {output_folder}")
