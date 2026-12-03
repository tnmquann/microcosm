import argparse
import os
import sys

import pandas as pd

# yacht_representative.py is staged next to this script (Nextflow task dir) or lives beside it in bin/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from yacht_representative import AUDIT_COLUMNS, configure_logging, merge_with_representatives  # noqa: E402

# --- Functions ---

def process_and_save(df, output_basename, output_dir, final_cols):
    """
    Normalizes the relative_abundance column, selects final columns, and saves the result.

    Args:
        df (pd.DataFrame): The input, filtered DataFrame.
        output_basename (str): The base name for the output files (without extension).
        output_dir (str): The directory to save the output files.
        final_cols (list): The list of columns to keep in the final output.
    """
    # Check if the DataFrame is empty after filtering
    if df.empty:
        print(f"Warning: DataFrame is empty after filtering. No output file '{output_basename}' will be created.")
        return

    # (2) Normalize the relative_abundance column for each WGS_ID
    # Calculate the sum of 'relative_abundance' for each 'WGS_ID' group
    group_sums = df.groupby('WGS_ID')['relative_abundance'].transform('sum')
    # Normalize by dividing by the group sum
    df['relative_abundance'] = df['relative_abundance'] / group_sums

    # (3) Keep only the required columns
    final_df = df[final_cols]

    # (4) Export the result files
    csv_path = os.path.join(output_dir, f"{output_basename}.csv")
    xlsx_path = os.path.join(output_dir, f"{output_basename}.xlsx")

    final_df.to_csv(csv_path, index=False)
    final_df.to_excel(xlsx_path, index=False)
    print(f"Generated filtered file: {csv_path}")
    print(f"Generated filtered file: {xlsx_path}")


# --- Main Script ---

# Final columns of the YACHT-filtered outputs. relative_abundance is the gather row's own sourmash
# share (process_sourmash_results.py), never a value copied from a YACHT representative, so a row kept
# through a representative adds only its own reads: nothing is counted twice when it is renormalised.
FINAL_COLS = [
    'organism_name', 'WGS_ID', 'relative_abundance', 'p_vals',
    'actual_confidence_with_coverage', 'alt_confidence_mut_rate_with_coverage', 'file_name',
] + AUDIT_COLUMNS


def main(argv=None):
    parser = argparse.ArgumentParser(description='Merge Sourmash and Yacht results.')
    parser.add_argument('-d1', '--directory', type=str, help='Output directory for the merged files', required=True)
    parser.add_argument('-d2', '--sourmash_dir', type=str, help='Directory where Sourmash CSV files are stored', required=True)
    parser.add_argument('-d3', '--yacht_dir', type=str, help='Directory where Yacht CSV files are stored', required=True)
    parser.add_argument('--remove_unclassified', action='store_true', help='Remove unclassified rows and normalize abundance.')
    parser.add_argument('--min_coverage', type=float, help='Filter by a specific min_coverage value, remove unclassified, and normalize.')
    parser.add_argument('--representative_min_ani', type=float, default=None,
                        help='Minimum max-containment ANI between a gather genome and its YACHT representative '
                             '(default: ani_thresh of the YACHT config)')
    parser.add_argument('--yacht_config', type=str, default=None,
                        help='YACHT database *_config.json. Gather matches whose genome YACHT dereplicated away are mapped '
                             'to the closest YACHT genome of the same sample (max containment ANI >= ani_thresh).')
    args = parser.parse_args(argv)
    configure_logging()

    directory = args.directory
    try:
        sourmash_csv = pd.read_csv(os.path.join(args.sourmash_dir, 'sourmash_mergedresults.csv'))
        yacht_csv = pd.read_csv(os.path.join(args.yacht_dir, 'yacht_merged_processed.csv'))
    except FileNotFoundError as e:
        print(f"Error: Could not find input file. {e}")
        return 1

    # Merge on 'organism_name' + 'WGS_ID', then map unmatched gather genomes to their YACHT representative
    merged = merge_with_representatives(sourmash_csv, yacht_csv, args.yacht_config, args.representative_min_ani)

    merged.to_csv(os.path.join(directory, 'merged_sourmash_yacht.csv'), index=False)
    merged.to_excel(os.path.join(directory, 'merged_sourmash_yacht.xlsx'), index=False)
    print(f"Saved initial merged file to {os.path.join(directory, 'merged_sourmash_yacht.csv')}")

    # The --min_coverage option is more specific and includes the filtering of --remove_unclassified
    if args.min_coverage is not None:
        print(f"Processing with --min_coverage {args.min_coverage}...")
        # (1) Remove rows where 'relative_abundance' or 'file_name' are empty
        filtered_df = merged.dropna(subset=['relative_abundance', 'file_name']).copy()
        # (2) Keep only rows containing the specified min_coverage string
        coverage_str = f"min_coverage{args.min_coverage}"
        filtered_df = filtered_df[filtered_df['file_name'].astype(str).str.contains(coverage_str, na=False)]
        # (3 & 4) Normalize and save
        output_basename = f"merged_sourmash_yacht_removeuncl_mincoverage{args.min_coverage}"
        process_and_save(filtered_df, output_basename, directory, FINAL_COLS)

    elif args.remove_unclassified:
        print("Processing with --remove_unclassified...")
        filtered_df = merged.dropna(subset=['relative_abundance', 'file_name']).copy()
        output_basename = "merged_sourmash_yacht_removeuncl"
        process_and_save(filtered_df, output_basename, directory, FINAL_COLS)
    return 0


if __name__ == '__main__':
    sys.exit(main())
