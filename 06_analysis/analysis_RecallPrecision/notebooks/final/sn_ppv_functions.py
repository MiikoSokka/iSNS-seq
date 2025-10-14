import pandas as pd
import pybedtools
import matplotlib.pyplot as plt
import os
import gzip
import io

def extend_bed_ranges(bed_file, extension):
    """
    Reads a BED file (optionally gzipped), extends ranges by a given number of bases,
    and ensures start coordinates are non-negative.

    Parameters
    ----------
    bed_file : str
        Path to BED file. Can be plain text or gzipped (.gz).
    extension : int
        Number of bases to extend upstream and downstream.

    Returns
    -------
    df : pandas.DataFrame
        BED-like DataFrame with extended coordinates.
    """
    # Read file (supports .gz)
    if bed_file.endswith(".gz"):
        with gzip.open(bed_file, "rt") as f:
            df = pd.read_csv(f, sep="\t", header=None)
    else:
        df = pd.read_csv(bed_file, sep="\t", header=None)

    # Extend upstream and downstream
    df[1] = df[1] - extension
    df[2] = df[2] + extension

    # Ensure start coordinate is not negative
    df[1] = df[1].clip(lower=0)

    return df



def compute_sn_ppv(
    known_ORIs: pd.DataFrame,
    treatment_peaks: pd.DataFrame
) -> pd.DataFrame:
    """
    Compute cumulative Sensitivity (SN) and PPV over ranked peaks.

    SN(k)  = unique known origins hit among top-k peaks / total known origins
    PPV(k) = peaks among top-k that hit ≥1 known origin / k
    """
    import pandas as pd
    import pybedtools

    # Copy to avoid mutating caller's DataFrames
    treatment = treatment_peaks.copy().reset_index(drop=True)
    known = known_ORIs.copy().reset_index(drop=True)

    # Ensure stable IDs we can recover from the intersect output
    treatment["_row_id"] = treatment.index        # must be LAST A column
    known["_known_id"] = known.index              # must be LAST B column

    # Record column counts so we can compute indices dynamically
    nA = treatment.shape[1]  # all A columns including _row_id
    nB = known.shape[1]      # all B columns including _known_id

    bt_treat = pybedtools.BedTool.from_dataframe(treatment)
    bt_known = pybedtools.BedTool.from_dataframe(known)

    # Intersect once; 'wb=True' appends ALL B fields after A fields
    inter = bt_treat.intersect(bt_known, wb=True)


    # Build: peak_row_id -> set(known_ids it overlaps)
    row_to_known = {}
    if len(inter) > 0:
        # In the flattened fields: [A0, A1, ..., A_{nA-1}, B0, B1, ..., B_{nB-1}]
        idx_row_id   = nA - 1            # _row_id is last A col
        idx_known_id = nA + (nB - 1)     # _known_id is last B col

        for iv in inter:
            # pybedtools.Interval is indexable; fields are strings
            row_id_str = iv[idx_row_id]
            known_id_str = iv[idx_known_id]

            # _row_id and _known_id were created from .index, so they are numeric strings
            row_id = int(row_id_str)
            known_id = int(known_id_str)

            row_to_known.setdefault(row_id, set()).add(known_id)

    total_known = len(known)
    found_known_ids = set()
    cum_peaks_with_hit = 0

    total_counts = []
    cum_overlap_counts = []   # unique knowns found so far (for SN)
    sn_pct = []
    ppv_pct = []

    for i in range(len(treatment)):
        total_count = i + 1
        total_counts.append(total_count)

        hit_knowns = row_to_known.get(i, set())
        if hit_knowns:
            cum_peaks_with_hit += 1
            # add any newly discovered known IDs (for SN)
            if hit_knowns - found_known_ids:
                found_known_ids |= hit_knowns

        cum_overlap = len(found_known_ids)
        cum_overlap_counts.append(cum_overlap)

        sn = (100.0 * cum_overlap / total_known) if total_known > 0 else 0.0
        ppv = (100.0 * cum_peaks_with_hit / total_count) if total_count > 0 else 0.0

        sn_pct.append(sn)
        ppv_pct.append(ppv)

    return pd.DataFrame({
        "Total_Count": total_counts,
        "Cumulative_Overlap_Count": cum_overlap_counts,  # for SN (unique knowns)
        "SN_Percentage": sn_pct,
        "PPV_Percentage": ppv_pct
    })




def process_overlap_counts(
    known_ori_bed,
    treatment_files,
    extension=500,
    equalize_lengths=False,
):
    """
    Driver that computes cumulative SN and PPV for each treatment file.

    Parameters
    ----------
    known_ori_bed : str
        Path to known ORIs BED (no header).
    treatment_files : list[str]
        Paths to treatment BED-like files to be extended and evaluated.
    extension : int, default=500
        How much to extend each BED range on both sides.
    equalize_lengths : bool | str | int, default=False
        - False: no truncation
        - 'min': truncate all treatment sets to the minimum number of rows observed
        - int: truncate all treatment sets to this specific number of rows (from head)

    Returns
    -------
    sn_results_dict : dict[str, pd.DataFrame]
    ppv_results_dict : dict[str, pd.DataFrame]
    """

    # Load known ORIs once
    known_ORIs = pd.read_csv(known_ori_bed, sep='\t', header=None)

    # First pass: load, extend, sort each treatment; record lengths
    prepared = {}   # filename -> sorted DataFrame
    lengths = {}    # filename -> row count

    for treatment_file in treatment_files:
        tp = extend_bed_ranges(treatment_file, extension)
        # Sort by score column (5th col → index 4), highest first
        tp_sorted = tp.sort_values(by=4, ascending=False).reset_index(drop=True)
        prepared[treatment_file] = tp_sorted
        lengths[treatment_file] = len(tp_sorted)

    # Determine truncation length if requested
    if equalize_lengths:
        if isinstance(equalize_lengths, str) and equalize_lengths.lower() == "min":
            target_len = min(lengths.values()) if lengths else 0
        elif isinstance(equalize_lengths, int):
            target_len = equalize_lengths
        else:
            raise ValueError(
                "equalize_lengths must be either False, 'min', or an integer (e.g. 600)"
            )

        # Truncate all datasets to the target length
        for k in prepared:
            prepared[k] = prepared[k].head(target_len).reset_index(drop=True)

    # Second pass: compute metrics
    sn_results_dict = {}
    ppv_results_dict = {}

    for treatment_file, treatment_peaks_sorted in prepared.items():

        combined = compute_sn_ppv(known_ORIs, treatment_peaks_sorted)

        # Split into the shapes your plotting expects
        SN_df = combined[['Total_Count', 'Cumulative_Overlap_Count', 'SN_Percentage']].rename(
            columns={'SN_Percentage': 'Overlap_Percentage'}
        )
        PPV_df = combined[['Total_Count', 'Cumulative_Overlap_Count', 'PPV_Percentage']].rename(
            columns={'PPV_Percentage': 'Overlap_Percentage'}
        )

        sn_results_dict[treatment_file] = SN_df
        ppv_results_dict[treatment_file] = PPV_df

    return sn_results_dict, ppv_results_dict
