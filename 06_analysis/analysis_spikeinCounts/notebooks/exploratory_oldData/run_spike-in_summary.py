#!/usr/bin/env python3

import subprocess
import os
from readAndCountBws_functions import get_project_root, summarize_bigwigs

PROJECT_ROOT = get_project_root()
print(f"Project root: {PROJECT_ROOT}")

# Define folder and files
bw_folder = '/Users/miikosokka/Library/CloudStorage/Dropbox/gerbi/sequencing/lane-3/data/bw_CPM'
bw_files = [
    os.path.join(bw_folder, "iSNS_rep1.coverage.cpm.bw"),
    os.path.join(bw_folder, "iSNS_rep2.coverage.cpm.bw"),
    os.path.join(bw_folder, "tSNS_rep1.coverage.cpm.bw"),
    os.path.join(bw_folder, "tSNS_rep2.coverage.cpm.bw"),
]

# Run summary
df_signal = summarize_bigwigs(bw_files, out_tsv="spikein_sums.tsv")



# Generate the plot

print(df_signal)

# Paths
r_script = "plot_spikeins.R"
input_tsv = "spikein_sums.tsv"
output_folder = "."
output_filename = "plot_spikeinCPM.png"
os.makedirs(output_folder, exist_ok=True)

# Run R script
subprocess.run(["Rscript", r_script, input_tsv, os.path.join(output_folder, output_filename)], check=True)

print(f"✅ R script finished and saved plot to {output_folder}")
