from pathlib import Path
import pyBigWig
import pandas as pd
import os
import subprocess

def get_project_root():
    try:
        # Try to get git top-level directory
        root = subprocess.check_output(
            ["git", "rev-parse", "--show-toplevel"],
            stderr=subprocess.DEVNULL,
            text=True
        ).strip()
    except subprocess.CalledProcessError:
        # Fallback to current working directory
        root = os.getcwd()
    return root

def bigwig_chrom_sums(bw_path) -> dict:
    """Return {chrom: sum_of_signal} for all chromosomes in a BigWig."""
    with pyBigWig.open(str(bw_path)) as bw:
        chrom_lengths = bw.chroms()
        sums = {}
        for chrom, length in chrom_lengths.items():
            s = bw.stats(chrom, 0, length, type='sum')[0]
            sums[chrom] = 0.0 if s is None else float(s)
    return sums

def compute_signal_sums_for_keywords(bw_path, keywords=("SNSmimic", "BKGmimic")) -> pd.DataFrame:
    """
    For each chromosome whose name contains one of the keywords,
    compute total signal sum and return a DataFrame with columns:
    filename, chromosome, sum_signal.
    """
    chrom_sums = bigwig_chrom_sums(bw_path)
    data = []
    for chrom, s in chrom_sums.items():
        for kw in keywords:
            if kw in chrom:
                data.append([Path(bw_path).name, chrom, s])
                break
    return pd.DataFrame(data, columns=["filename", "chromosome", "sum_signal"])

def summarize_bigwigs(file_list, out_tsv="bigwig_spikein_sums.tsv", keywords=("SNSmimic", "BKGmimic")):
    """
    Takes a list of BigWig file paths (strings), extracts total signal
    for SNSmimic / BKGmimic chromosomes, and saves a TSV file with no header.
    """
    all_rows = []
    for f in file_list:
        try:
            df_one = compute_signal_sums_for_keywords(f, keywords=keywords)
            all_rows.append(df_one)
        except Exception as e:
            print(f"[WARN] Skipping {f}: {e}")

    if not all_rows:
        print("[WARN] No data collected — check file paths or keywords.")
        return

    df = pd.concat(all_rows, ignore_index=True)
    df.to_csv(out_tsv, sep="\t", index=False, header=False)
    print(f"[OK] Saved table: {out_tsv} ({len(df)} rows)")
    return df

