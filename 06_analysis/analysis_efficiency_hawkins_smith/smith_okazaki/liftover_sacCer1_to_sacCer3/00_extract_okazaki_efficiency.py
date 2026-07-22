#!/usr/bin/env python3
"""Extract the Okazaki-fragment-derived efficiency column from the Hawkins
et al. 2013 supplementary table (mmc2.xlsx), which compiled it from Smith
and Whitehouse, Nature 2012 (doi:10.1038/nature10895) for comparison against
their own time-course efficiency values. Writes efficiency_sacCer1.tsv in
the same 3-column format as the Hawkins time-course efficiency.tsv, for
input to 01_liftover_efficiency.sh.
"""
import pathlib
import pandas as pd

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
XLSX = SCRIPT_DIR / "../../../../00_raw/ref/sacCer1/published/2013_hawkins/mmc2.xlsx"
OUT_TSV = SCRIPT_DIR / "efficiency_sacCer1.tsv"

df = pd.read_excel(XLSX, header=0)
df = df.rename(columns={"Okazaki efficiency": "efficiency"})
df = df[["Chromosome", "Position", "efficiency"]].dropna()
df["Chromosome"] = df["Chromosome"].astype(int)
df["Position"] = df["Position"].astype(int)
df["efficiency"] = df["efficiency"].round(3)

df.to_csv(OUT_TSV, sep="\t", header=False, index=False)
print(f"Wrote {len(df)} rows to {OUT_TSV}")
