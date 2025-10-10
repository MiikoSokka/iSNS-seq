import pandas as pd
import pybedtools
import matplotlib.pyplot as plt
import os

# Function to extend the genomic ranges by x bp in both directions
def extend_bed_ranges(bed_file, extension=500):
    df = pd.read_csv(bed_file, sep='\t', header=None)
    df[1] = df[1] - extension  # Extend upstream
    df[2] = df[2] + extension  # Extend downstream
    df[1] = df[1].apply(lambda x: max(0, x))  # Ensure no negative coordinates
    return df


def count_SN(known_ORIs, treatment_peaks):
    # Convert known ORIs DataFrame to BedTool object
    known_oris_bed = pybedtools.BedTool.from_dataframe(known_ORIs)

    # Initialize cumulative counts and a set to track found overlaps
    cumulative_overlap_count = 0
    cumulative_count = 0
    found_overlaps = set()

    # Create a new DataFrame to store results
    results_df = pd.DataFrame(columns=['Total_Count', 'Cumulative_Overlap_Count', 'Overlap_Percentage'])

    # Get total number of known ORIs for percentage calculation
    total_known_ORIs = len(known_ORIs)

    # Iterate over each row in treatment peaks
    for index, row in treatment_peaks.iterrows():
        # Create BedTool object for the current row
        current_row_bed = pybedtools.BedTool.from_dataframe(pd.DataFrame([row]))

        # Check for intersections with known ORIs
        intersected = known_oris_bed.intersect(current_row_bed, wa=True)

        # Increment total peaks processed
        cumulative_count += 1

        # Track total counts in the results DataFrame
        results_df.loc[index] = [cumulative_count, cumulative_overlap_count, 0.0]  # Initialize Overlap_Percentage to 0

        if intersected.count() > 0:  # If an overlap is found
            for intersecting_row in intersected:
                # Create an overlap key using the 4th column value of known ORIs
                overlap_key = intersecting_row[3]  # Assuming the 4th column corresponds to index 3

                # Check if this overlap key is already in the found_overlaps set
                if overlap_key not in found_overlaps:
                    cumulative_overlap_count += 1  # Increment overlap count
                    found_overlaps.add(overlap_key)  # Add the overlap key to the set

        # Update the cumulative overlap count and calculate percentage
        results_df.at[index, 'Cumulative_Overlap_Count'] = cumulative_overlap_count
        results_df.at[index, 'Overlap_Percentage'] = (cumulative_overlap_count / total_known_ORIs) * 100 if total_known_ORIs > 0 else 0.0

    return results_df

def count_PPV(known_ORIs, treatment_peaks):
    # Convert known ORIs DataFrame to BedTool object
    known_oris_bed = pybedtools.BedTool.from_dataframe(known_ORIs)

    # Initialize cumulative counts and a set to track found overlaps
    cumulative_overlap_count = 0
    cumulative_count = 0
    found_overlaps = set()

    # Create a new DataFrame to store results
    results_df = pd.DataFrame(columns=['Total_Count', 'Cumulative_Overlap_Count', 'Overlap_Percentage'])

    # Iterate over each row in treatment peaks
    for index, row in treatment_peaks.iterrows():
        # Create BedTool object for the current row
        current_row_bed = pybedtools.BedTool.from_dataframe(pd.DataFrame([row]))

        # Check for intersections with known ORIs
        intersected = current_row_bed.intersect(known_oris_bed, wb=True)

        # Increment total peaks processed
        cumulative_count += 1

        # Track total counts in the results DataFrame
        results_df.loc[index] = [cumulative_count, cumulative_overlap_count, 0.0]  # Initialize Overlap_Percentage to 0

        if intersected.count() > 0:  # If an overlap is found
            for intersecting_row in intersected:
                # Create an overlap key using the 4th column value of known ORIs
                overlap_key = intersecting_row[7]  # Intersecting row shows pasted treatments + knowns

                # Check if this overlap key is already in the found_overlaps set
                if overlap_key not in found_overlaps:
                    cumulative_overlap_count += 1  # Increment overlap count
                    found_overlaps.add(overlap_key)  # Add the overlap key to the set

        # Update the cumulative overlap count and calculate percentage
        results_df.at[index, 'Cumulative_Overlap_Count'] = cumulative_overlap_count
        results_df.at[index, 'Overlap_Percentage'] = (cumulative_overlap_count / cumulative_count) * 100

    return results_df

import pandas as pd

# Function to process and calculate SN and PPV
def process_overlap_counts(known_ori_bed, treatment_files):
    known_ORIs = pd.read_csv(known_ori_bed, sep='\t', header=None)
    
    # Initialize dictionaries to hold SN and PPV results
    sn_results_dict = {}
    ppv_results_dict = {}

    for treatment_file in treatment_files:
        treatment_peaks = extend_bed_ranges(treatment_file)
        treatment_peaks_sorted = treatment_peaks.sort_values(by=3, ascending=False) # Sort the treatment_bed files by column 4 (score)

        # Calculate Sensitivity (SN) and Positive Predictive Value (PPV)
        SN_df = count_SN(known_ORIs, treatment_peaks_sorted)
        PPV_df = count_PPV(known_ORIs, treatment_peaks_sorted)

        # Store the results in the respective dictionaries
        sn_results_dict[treatment_file] = SN_df
        ppv_results_dict[treatment_file] = PPV_df

    return sn_results_dict, ppv_results_dict
