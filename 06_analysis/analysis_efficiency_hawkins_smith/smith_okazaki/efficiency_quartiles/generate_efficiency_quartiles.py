#!/usr/bin/env python3
"""Split confirmed ARS origins into Okazaki-efficiency quartiles.

Reads sacCer3_ARS_oridb_confirmed_with_origin_efficiencies.bed (produced by
../liftover_sacCer1_to_sacCer3/02_add_efficiencies_to_ARS_bed.sh), drops
origins with no lifted-over efficiency value ("."), and splits the rest into
four equal-count quartiles by Okazaki_efficiency (Q1 = lowest efficiency,
Q4 = highest). Each quartile is written as a single-bp midpoint BED file,
matching the *.midpoints.bed convention used elsewhere in this project so it
can be dropped straight into computeMatrix as an RFILE.
"""
import pandas as pd

SCRIPT_DIR = __import__("pathlib").Path(__file__).resolve().parent
IN_BED = SCRIPT_DIR / "../liftover_sacCer1_to_sacCer3/sacCer3_ARS_oridb_confirmed_with_origin_efficiencies.bed"

df = pd.read_csv(IN_BED, sep="\t", header=0, names=["chrom", "start", "end", "name", "efficiency"])
df = df[df["efficiency"] != "."].copy()
df["efficiency"] = df["efficiency"].astype(float)

df["quartile"] = pd.qcut(df["efficiency"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
df["mid_start"] = (df["start"] + df["end"]) // 2
df["mid_end"] = df["mid_start"] + 1

print(f"{len(df)} origins with efficiency values split into quartiles:")
rows = []
for q in ["Q1", "Q2", "Q3", "Q4"]:
    sub = df[df["quartile"] == q].sort_values(["chrom", "mid_start"])
    out_path = SCRIPT_DIR / f"sacCer3_ARS_oridb_confirmed_efficiency_{q}.midpoints.bed"
    sub[["chrom", "mid_start", "mid_end", "name"]].to_csv(
        out_path, sep="\t", header=False, index=False
    )
    lo, hi = sub["efficiency"].min(), sub["efficiency"].max()
    print(f"  {q}: n={len(sub):3d}  efficiency range=[{lo:.3f}, {hi:.3f}]  -> {out_path.name}")
    rows.append({"Quartile": q, "n": len(sub), "Efficiency_min": lo, "Efficiency_max": hi})

pd.DataFrame(rows).to_csv(SCRIPT_DIR / "efficiency_quartile_ranges.tsv", sep="\t", index=False)
