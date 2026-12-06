# -*- coding: utf-8 -*-
"""
Processes one or more ESRI ASCII (.asc) raster files based on a JSON configuration.

This script reads a `config.json` file that defines a list of processing jobs.
For each job, it performs the following steps:
1.  Reads a source .asc raster file.
2.  Creates a new data grid where all values greater than 0 are *multiplied*
    by a specified factor (multiplier).
3.  Writes the resulting grid to a new .asc output file, preserving the
    original header information.

Example: If the raster pixel is 5 and the multiplier is 0.2, the resulting
pixel value will be 1.0.

The script is designed to run in a batch, processing all files defined in the
configuration file. If an error occurs with one file, the script will report it
and continue to the next file in the list.
"""

import numpy as np
import json
from pathlib import Path

# --- CONFIGURATION ---
CONFIG_FILENAME = "config.json"


def read_config(config_filepath: Path) -> list:
    """
    Reads and validates the JSON configuration file.

    Args:
        config_filepath (Path): The path to the 'config.json' file.

    Returns:
        list: A list of dictionaries, where each dictionary represents a
              single processing job with 'source_file', 'output_file',
              and 'multiplier'.

    Raises:
        FileNotFoundError: If the configuration file is not found.
        ValueError: If the configuration is malformed or missing required keys.
    """
    if not config_filepath.is_file():
        raise FileNotFoundError(f"Configuration file not found: {config_filepath}")

    with open(config_filepath, 'r') as f:
        config = json.load(f)

    jobs = config.get('processing_jobs')
    if not isinstance(jobs, list):
        raise ValueError("Configuration error: 'processing_jobs' key must contain a list of jobs.")

    # Validate each job in the list
    for i, job in enumerate(jobs):
        # We now check for 'multiplier' instead of 'new_value'
        if not all(k in job for k in ['source_file', 'output_file', 'multiplier']):
            raise ValueError(f"Job #{i+1} in config is missing a required key "
                             "('source_file', 'output_file', or 'multiplier').")
        try:
            # Ensure multiplier is a number
            float(job['multiplier'])
        except (ValueError, TypeError):
            raise ValueError(f"Job #{i+1}: 'multiplier' must be a number, but found '{job['multiplier']}'.")

    return jobs


def read_asc_file(filepath: Path) -> tuple:
    """
    Reads an ESRI .asc file, separating the header from the data.

    Args:
        filepath (Path): The path to the source .asc file.

    Returns:
        A tuple containing:
        - header (dict): A dictionary with header keys (e.g., 'NCOLS', 'NROWS').
        - data (np.ndarray): A 2D NumPy array with the raster data.

    Raises:
        FileNotFoundError: If the raster file is not found.
        ValueError: If the header or data format is invalid.
    """
    if not filepath.is_file():
        raise FileNotFoundError(f"Source raster file not found: {filepath}")

    header = {}
    with open(filepath, 'r') as f:
        for _ in range(6):
            line = f.readline().strip()
            parts = line.split()
            if len(parts) >= 2:
                header[parts[0].upper()] = parts[1]
            else:
                 raise ValueError(f"Invalid header format in {filepath}: {line}")

    # Convert header values to numbers
    for key in ['NCOLS', 'NROWS']:
        header[key] = int(header[key])
    for key in ['XLLCORNER', 'YLLCORNER', 'CELLSIZE']:
        header[key] = float(header[key])
    for key in ['NODATA_VALUE']:
        header[key] = int(header[key])

    data = np.loadtxt(filepath, skiprows=6, dtype=np.float32, ndmin=2)

    if data.shape != (header['NROWS'], header['NCOLS']):
        raise ValueError(f"Data shape {data.shape} does not match header dimensions "
                         f"({header['NROWS']}, {header['NCOLS']}) in {filepath}")

    return header, data


def write_asc_file(filepath: Path, header: dict, data_array: np.ndarray):
    """
    Writes a 2D NumPy array and header to a new ESRI .asc file.

    Args:
        filepath (Path): The path to the output .asc file.
        header (dict): The dictionary containing the header information.
        data_array (np.ndarray): The 2D NumPy array of data to write.
    """
    # Ensure the output directory exists
    filepath.parent.mkdir(parents=True, exist_ok=True)
    
    header_text = (
        f"ncols        {header['NCOLS']}\n"
        f"nrows        {header['NROWS']}\n"
        f"xllcorner    {header['XLLCORNER']}\n"
        f"yllcorner    {header['YLLCORNER']}\n"
        f"cellsize     {header['CELLSIZE']}\n"
        f"NODATA_value {header['NODATA_VALUE']}\n"
    )

    with open(filepath, 'w') as f:
        f.write(header_text)
        # Use '%g' for a compact float/int representation.
        np.savetxt(f, data_array, fmt='%g', delimiter=' ')


def process_single_raster(source_path: Path, output_path: Path, multiplier: float):
    """
    Reads, processes, and saves a single raster file.

    Args:
        source_path (Path): Path to the source raster.
        output_path (Path): Path to save the processed raster.
        multiplier (float): The factor to multiply pixels where the original value > 0.
    """
    print(f"--- Processing: {source_path.name} ---")
    
    header, data = read_asc_file(source_path)
    
    processed_data = data.copy()
    
    # Create a boolean mask for the values > 0
    # Note: If NODATA_VALUE is also > 0, additional filtering might be required.
    # Assuming NODATA is handled appropriately or is negative/excluded.
    mask = processed_data > 0
    
    # Perform multiplication instead of replacement
    processed_data[mask] *= multiplier
    
    print(f"  - Multiplied {np.sum(mask)} pixels by factor {multiplier}.")

    write_asc_file(output_path, header, processed_data)
    print(f"  - Successfully saved processed file to: {output_path}")
    print("-" * (len(source_path.name) + 18))


def main():
    """
    Main function to orchestrate the batch processing of raster files.
    """
    try:
        config_path = Path(CONFIG_FILENAME)
        jobs = read_config(config_path)
        print(f"Found {len(jobs)} processing job(s) in '{CONFIG_FILENAME}'.\n")
    except (FileNotFoundError, ValueError, json.JSONDecodeError) as e:
        print(f"Error reading configuration: {e}")
        return 1

    success_count = 0
    error_count = 0
    
    for job in jobs:
        try:
            source_p = Path(job['source_file'])
            output_p = Path(job['output_file'])
            # Retrieve 'multiplier' instead of 'new_value'
            multiplier_val = float(job['multiplier'])
            
            process_single_raster(source_p, output_p, multiplier_val)
            success_count += 1
            
        except (FileNotFoundError, ValueError) as e:
            print(f"--- ERROR processing: {job['source_file']} ---")
            print(f"  - Reason: {e}")
            print("-" * (len(job['source_file']) + 21))
            error_count += 1
        except Exception as e:
            print(f"--- UNEXPECTED ERROR processing: {job['source_file']} ---")
            print(f"  - Reason: {e}")
            print("-" * (len(job['source_file']) + 32))
            error_count += 1
            
    print(f"\nBatch processing complete.")
    print(f"  - Successful: {success_count}")
    print(f"  - Failed:     {error_count}")
    return int(error_count > 0)


if __name__ == "__main__":
    raise SystemExit(main())
