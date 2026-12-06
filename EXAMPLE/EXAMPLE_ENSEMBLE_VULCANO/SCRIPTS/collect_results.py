# -*- coding: utf-8 -*-
"""
Aggregates scalar results from all individual ensemble simulation directories.

This script is a key post-processing step in the ensemble workflow. Its main
purpose is to gather the output data from each simulation run and combine it
into a single, tidy CSV file for further analysis.

The script performs the following actions:
1.  Identifies all individual simulation directories (e.g., 'ensemble.00000')
    located within the main `ENSEMBLE_RUNS/` folder.
2.  For each directory, it attempts to read a source data file with a
    pre-defined name (e.g., 'output.csv').
3.  It extracts the unique numerical ID from each directory's name
    (e.g., 0 from 'ensemble.00000').
4.  To each DataFrame read from a source file, it adds a new column named
    'sample_id', populating it with the extracted ID. This ensures that every
    row of data is traceable back to its specific simulation run.
5.  It handles cases where a source file is missing or empty by printing a
    warning and skipping that directory.
6.  Finally, it concatenates all the individual DataFrames into one large
    master DataFrame and saves it to `CSV/results.csv`.
"""

import pandas as pd
import numpy as np
from sobol_design import OUTPUT_COLUMNS
from pathlib import Path
import sys
import re
from typing import List, Optional, Tuple

# --- PATH AND SCRIPT CONFIGURATION ---
# The script is in 'SCRIPTS/', so the project root is one level up.
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Parent directory where all individual simulation folders are located.
ENSEMBLE_PARENT_DIR = PROJECT_ROOT / 'ENSEMBLE_RUNS'

# The name of the output file expected inside each ensemble directory.
SOURCE_FILENAME = 'output.csv'

# The destination folder and filename for the aggregated results.
OUTPUT_DIR = PROJECT_ROOT / 'CSV'
OUTPUT_FILENAME = 'results.csv'

# The regex pattern to match ensemble directories.
# It looks for 'ensemble.' followed by any number of digits.
ENSEMBLE_DIR_PATTERN = r'ensemble\.(\d+)'


def extract_sample_id(directory_name: str) -> Optional[int]:
    """
    Extracts the numerical ID from an ensemble directory name.

    Uses a regular expression to find the digits following 'ensemble.'.

    Args:
        directory_name (str): The name of the directory (e.g., 'ensemble.00123').

    Returns:
        Optional[int]: The extracted integer ID if the name matches the pattern,
                       otherwise None.
    """
    match = re.match(ENSEMBLE_DIR_PATTERN, directory_name)
    if match:
        # Return the first captured group (the digits) as an integer.
        return int(match.group(1))
    return None


def read_ensemble_output(file_path: Path) -> Optional[pd.DataFrame]:
    """
    Reads a CSV file from an ensemble directory into a pandas DataFrame.

    This function attempts to read the specified file. If the file does not
    exist, is empty, or cannot be parsed, it prints a warning and returns None.

    Args:
        file_path (Path): The full path to the CSV file to be read.

    Returns:
        Optional[pd.DataFrame]: The loaded data as a DataFrame, or None if
                                the file could not be read or was empty.
    """
    if not file_path.is_file():
        print(f"    Warning: File not found at '{file_path}'. Skipping.")
        return None

    try:
        # Read the CSV, assuming a standard format with a header.
        df = pd.read_csv(file_path)
        values = df.loc[:, list(OUTPUT_COLUMNS)].astype(float)
        if len(values) != 1 or not np.isfinite(values.to_numpy()).all():
            print(f"    Warning: Expected one valid result in '{file_path}'. Skipping.")
            return None
        return values
    except Exception as e:
        print(f"    Error reading '{file_path}': {e}. Skipping.")
        return None


def main():
    """
    Main script to discover, read, and aggregate results from all ensemble runs.
    """
    print(f"Starting result aggregation process.")
    print(
        f"Looking for ensemble runs in: {ENSEMBLE_PARENT_DIR.relative_to(PROJECT_ROOT)}/\n"
    )

    # 1. Find and sort all matching ensemble directories
    if not ENSEMBLE_PARENT_DIR.is_dir():
        print(
            f"Error: Ensemble directory '{ENSEMBLE_PARENT_DIR.relative_to(PROJECT_ROOT)}' not found."
        )
        print("Please ensure simulations have been generated and run.")
        sys.exit(1)

    all_dirs_in_parent = [
        d for d in ENSEMBLE_PARENT_DIR.iterdir() if d.is_dir()
    ]

    ensemble_dirs: List[Tuple[int, Path]] = []
    for d in all_dirs_in_parent:
        sample_id = extract_sample_id(d.name)
        if sample_id is not None:
            # Store a tuple of (ID, Path) for easy sorting.
            ensemble_dirs.append((sample_id, d))

    # Sort by the numerical ID to maintain a logical order in the final file.
    ensemble_dirs.sort(key=lambda x: x[0])

    if not ensemble_dirs:
        print(
            f"Error: No directories matching the pattern '{ENSEMBLE_DIR_PATTERN}' found in {ENSEMBLE_PARENT_DIR.relative_to(PROJECT_ROOT)}."
        )
        sys.exit(1)

    print(f"Found {len(ensemble_dirs)} ensemble directories to process.")

    # 2. Process each directory
    print("\n--- Processing Directories ---")
    data_frames: List[pd.DataFrame] = []
    successful_reads = 0

    for sample_id, directory in ensemble_dirs:
        print(f"  Processing ID {sample_id} ({directory.name})...")
        if not (directory / "_SUCCESS").is_file():
            print("    Skipping member without a completion marker.")
            continue
        file_path = directory / SOURCE_FILENAME

        df = read_ensemble_output(file_path)

        if df is not None:
            # 3. Add the sample_id as the first column for traceability.
            # Using the same column name as in 'samples.csv' facilitates later merges.
            df.insert(0, 'sample_id', sample_id)
            data_frames.append(df)
            successful_reads += 1

    # 4. Aggregate all data and save to a single file
    print("\n--- Aggregation and Saving ---")
    if not data_frames:
        print("Error: No valid data could be read from any directory.")
        print(f"Could not create '{OUTPUT_FILENAME}'.")
        sys.exit(1)

    # Concatenate all individual DataFrames into one master DataFrame.
    # ignore_index=True creates a fresh index for the new DataFrame.
    aggregated_df = pd.concat(data_frames, ignore_index=True)

    # Ensure the output directory exists.
    OUTPUT_DIR.mkdir(exist_ok=True)
    output_file_path = OUTPUT_DIR / OUTPUT_FILENAME

    # Save to CSV without the pandas index column.
    aggregated_df.to_csv(output_file_path, index=False)

    print(
        f"Successfully processed {successful_reads} out of {len(ensemble_dirs)} directories."
    )
    print(
        f"Aggregated data saved to: '{output_file_path.relative_to(PROJECT_ROOT)}'"
    )
    print(f"Total records aggregated: {len(aggregated_df)}")
    print("Script finished.")


if __name__ == '__main__':
    main()
