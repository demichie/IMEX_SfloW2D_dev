# -*- coding: utf-8 -*-
"""
Aggregates spatial raster outputs from individual ensemble runs.

This script serves as a primary post-processing step for spatial data. It is
driven by a JSON configuration file (`CONFIG/maps_to_process.json`) and can
handle two main types of raster data:

1.  **Scalar Maps**: Continuous-value rasters (e.g., flow depth, pressure). For
    these, the script aggregates all individual 2D maps into a single 3D NumPy
    array and saves it to a compressed HDF5 file. This is ideal for detailed
    statistical analysis in the reporting stage.

2.  **Binary Maps**: Rasters containing only 0s and 1s (e.g., a mask of areas
    exceeding a threshold). For these, the script calculates a "probability map"
    where each pixel's value is the frequency (0.0 to 1.0) with which that
    pixel was equal to 1 across the entire ensemble. The resulting probability
    map is saved as an ESRI ASCII (.asc) file.

The script reads the `CSV/samples.csv` file to ensure that runs are processed
in the correct order and robustly handles missing or inconsistent files.
"""

import numpy as np
import pandas as pd
from pathlib import Path
import json
import sys
import h5py
import linecache as lc
from typing import Dict, Any, Tuple, Optional, List

# --- Optional Dependency for GeoTIFF ---
try:
    import rasterio
    RASTERIO_AVAILABLE = True
except ImportError:
    RASTERIO_AVAILABLE = False


# --- PATH AND SCRIPT CONFIGURATION ---
PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = PROJECT_ROOT / 'CONFIG'
CSV_DIR = PROJECT_ROOT / 'CSV'
ENSEMBLE_PARENT_DIR = PROJECT_ROOT / 'ENSEMBLE_RUNS'
MAP_CONFIG_FILE = CONFIG_DIR / 'maps_to_process.json'
SAMPLES_FILE = CSV_DIR / 'samples.csv'
OUTPUT_DIR = PROJECT_ROOT / 'ENSEMBLE_MAPS'
LOG_FILE = OUTPUT_DIR / 'map_processing_log.txt'


# --- RASTER I/O FUNCTIONS ---

def read_asc_file(file_path: Path, nodata_as_zero: bool = False, dtype=np.float32) -> Optional[Tuple[np.ndarray, Dict[str, Any]]]:
    """
    Reads data and metadata from an ESRI ASCII (.asc) grid file.

    If nodata_as_zero is True, it replaces all NODATA values with 0.
    Otherwise, it replaces them with np.nan.
    """
    if not file_path.is_file():
        return None, None
    try:
        header_lines = [lc.getline(str(file_path), i) for i in range(1, 7)]
        lc.clearcache()
        values = [float(line.split()[-1].strip()) for line in header_lines]
        ncols, nrows, xllcorner, yllcorner, cellsize, nodata_value = values
        header = {
            'ncols': int(ncols), 'nrows': int(nrows), 'xllcorner': xllcorner,
            'yllcorner': yllcorner, 'cellsize': cellsize, 'nodata_value': nodata_value
        }
        data = pd.read_csv(
            file_path, sep=r'\s+', skiprows=6, header=None,
            nrows=header['nrows']
        ).to_numpy(dtype=dtype)
        
        if data.shape != (header['nrows'], header['ncols']):
            raise ValueError(f"Raster dimensions do not match the header: {data.shape}")
        nodata_mask = (data == header['nodata_value'])
        if np.any(nodata_mask):
            if nodata_as_zero:
                data[nodata_mask] = 0.0
            else:
                data[nodata_mask] = np.nan
        
        return data, header
    except Exception as e:
        print(f"  Warning: Could not read or parse ASC file {file_path}. Error: {e}")
        return None, None

def read_raster_file(file_path: Path, nodata_as_zero: bool = False) -> Optional[Tuple[np.ndarray, Dict[str, Any]]]:
    """
    Reads a generic raster file, with an option to treat NODATA as zero.
    """
    suffix = file_path.suffix.lower()
    if suffix == '.asc':
        return read_asc_file(file_path, nodata_as_zero=nodata_as_zero)
    elif suffix in ['.tif', '.tiff']:
        if not RASTERIO_AVAILABLE:
            print("  - Warning: GeoTIFF file detected, but 'rasterio' not installed. Skipping.")
            return None, None
        try:
            with rasterio.open(file_path) as src:
                if nodata_as_zero:
                    data = src.read(1, masked=False) # Read without masking
                    nodata_val = src.nodata
                    if nodata_val is not None:
                        data[data == nodata_val] = 0.0
                    data = data.astype(np.float32)
                else: # Default behavior: NODATA -> NaN
                    data = src.read(1, masked=True).filled(np.nan).astype(np.float32)

                header = {
                    'ncols': src.width, 'nrows': src.height,
                    'xllcorner': src.bounds.left, 'yllcorner': src.bounds.bottom,
                    'cellsize': src.res[0], 'nodata_value': src.nodata
                }
                return data, header
        except Exception as e:
            print(f"  - Warning: Error reading GeoTIFF file {file_path}: {e}")
            return None, None
    else:
        print(f"  - Warning: Unsupported file format: {file_path.suffix}")
        return None, None
def write_asc_file(file_path: Path, data: np.ndarray, header: Dict[str, Any], fmt: str = '%.6f'):
    """
    Writes a NumPy array to an ESRI ASCII (.asc) grid file.
    """
    file_path.parent.mkdir(parents=True, exist_ok=True)
    header_text = (
        f"ncols        {header['ncols']}\n"
        f"nrows        {header['nrows']}\n"
        f"xllcorner    {header['xllcorner']}\n"
        f"yllcorner    {header['yllcorner']}\n"
        f"cellsize     {header['cellsize']}\n"
        f"NODATA_value {header.get('nodata_value', -9999)}\n"
    )
    with open(file_path, 'w') as f:
        f.write(header_text)
        np.savetxt(f, data, fmt=fmt, delimiter=' ')


# --- PROCESSING FUNCTIONS ---

def same_grid(header, reference):
    return (
        header['ncols'] == reference['ncols'] and header['nrows'] == reference['nrows']
        and all(np.isclose(header[key], reference[key], rtol=0, atol=1e-6)
                for key in ('xllcorner', 'yllcorner', 'cellsize'))
    )


def process_scalar_maps(map_name: str, map_info: Dict, ensemble_dirs: List[Path], log_handle):
    """
    Aggregates a set of scalar maps into a single HDF5 file.
    """
    print(f"\n--- Processing Scalar Map Type: '{map_name}' ---")
    log_handle.write(f"\n--- Processing Scalar Map Type: '{map_name}' ---\n")

    if not map_info.get("save_3d_array", False):
        print("  - 'save_3d_array' is false. Skipping aggregation.")
        return

    relative_path = Path(map_info['path'])
    ref_header: Optional[Dict[str, Any]] = None
    
    # Find first valid map to determine grid dimensions and pre-allocate array
    for dir_path in ensemble_dirs:
        if not (dir_path / "_SUCCESS").is_file():
            continue
        _, temp_header = read_raster_file(dir_path / relative_path)
        if temp_header:
            ref_header = temp_header
            break
            
    if ref_header is None:
        msg = "Error: Could not find any valid map to determine grid dimensions. Aborting."
        print(f"  - {msg}")
        log_handle.write(f"  - {msg}\n")
        return

    n_rows, n_cols = ref_header['nrows'], ref_header['ncols']
    full_3d_array = np.full((len(ensemble_dirs), n_rows, n_cols), np.nan, dtype=np.float32)
    print(f"  - Initialized 3D array with shape: {full_3d_array.shape}")
    
    missing_count = 0
    inconsistent_header_count = 0
    valid_maps = 0

    # Main Processing Loop to fill the 3D array
    for i, dir_path in enumerate(ensemble_dirs):
        if not (dir_path / "_SUCCESS").is_file():
            continue
        map_path = dir_path / relative_path
        data, header = read_raster_file(map_path)

        if data is None:
            missing_count += 1
            log_handle.write(f"  - Missing/unreadable for sample_id {i}: {map_path}\n")
            continue

        if not same_grid(header, ref_header):
            inconsistent_header_count += 1
            log_handle.write(f"  - Inconsistent header for sample_id {i}: {map_path}. Skipping.\n")
            continue
            
        full_3d_array[i, :, :] = data
        valid_maps += 1
    
    print(f"  - Total directories scanned: {len(ensemble_dirs)}")
    print(f"  - Valid maps aggregated: {valid_maps}")
    print(f"  - Missing or unreadable maps: {missing_count}")
    print(f"  - Inconsistent header maps: {inconsistent_header_count}")

    # Save the aggregated array to HDF5
    h5_path = OUTPUT_DIR / f'ensemble_data_{map_name}.h5'
    with h5py.File(h5_path, 'w') as hf:
        dset = hf.create_dataset('maps', data=full_3d_array, compression="gzip")
        dset.attrs['description'] = map_info.get('description', 'N/A')
        for key, val in ref_header.items():
            dset.attrs[key] = val
    print(f"  - 3D data array saved to: {h5_path.relative_to(PROJECT_ROOT)}")


def process_binary_maps(map_name: str, map_info: Dict, ensemble_dirs: List[Path], log_handle, df_samples: pd.DataFrame, parameter_list: List[Dict]):
    """
    Calculates probability maps from binary maps, both globally and stratified by discrete groups.
    """
    print(f"\n--- Processing Binary Map Type: '{map_name}' ---")
    log_handle.write(f"\n--- Processing Binary Map Type: '{map_name}' ---\n")
    
    relative_path = Path(map_info['path'])
    
    # --- NEW: Identify grouping variable ---
    discrete_groups = [p['name'] for p in parameter_list if p['type'] == 'discrete_group']
    grouping_variable = discrete_groups[0] if discrete_groups else None
    
    # --- Data Loading ---
    all_maps_data = {} # Dict to store data keyed by sample_id
    ref_header = None
    for i, dir_path in enumerate(ensemble_dirs):
        if not (dir_path / "_SUCCESS").is_file():
            continue
        map_path = dir_path / relative_path
        data, header = read_raster_file(map_path, nodata_as_zero=True)
        if data is not None:
            if ref_header is None: ref_header = header
            if same_grid(header, ref_header) and np.isin(data, (0, 1)).all():
                sample_id = df_samples.iloc[i]['sample_id']
                all_maps_data[sample_id] = data
    
    if not all_maps_data:
        print("  - No valid binary maps found. Skipping.")
        return

    # --- Calculation Logic ---
    # Define which analyses to run
    analyses_to_run = {'global': df_samples['sample_id'].tolist()}
    if grouping_variable:
        for group_value in df_samples[grouping_variable].unique():
            key = f"{grouping_variable}_{group_value}"
            analyses_to_run[key] = df_samples[df_samples[grouping_variable] == group_value]['sample_id'].tolist()
            
    # --- Loop through analyses ---
    for analysis_name, sample_ids in analyses_to_run.items():
        print(f"  - Calculating probability map for group: '{analysis_name}'")
        
        # Select the maps for the current group
        group_maps = [all_maps_data[sid] for sid in sample_ids if sid in all_maps_data]
        if not group_maps:
            print(f"    - No valid maps for group '{analysis_name}'. Skipping.")
            continue
            
        print(f"    - Averaging {len(group_maps)} of {len(sample_ids)} requested members.")
        prob_map = sum(group_maps) / len(group_maps)
        
        # --- Filename and Saving ---
        base_name = Path(map_info['path']).stem
        if analysis_name == 'global':
            output_filename = f"{base_name}_prob_global.asc"
        else:
            output_filename = f"{base_name}_prob_{analysis_name}.asc"
        
        output_path = OUTPUT_DIR / output_filename
        write_asc_file(output_path, prob_map, ref_header, fmt='%.6f')
        print(f"    - Saved: {output_path.relative_to(PROJECT_ROOT)}")
    
    
def main():
    """
    Main function to orchestrate the processing of all configured ensemble maps.
    """
    params_json = json.loads((PROJECT_ROOT / 'CONFIG' / 'parameters.json').read_text())
    if isinstance(params_json, dict) and 'parameters' in params_json:
        parameter_list = params_json['parameters']
    else:
        parameter_list = params_json    
        
    try:
        with open(MAP_CONFIG_FILE, 'r') as f:
            maps_config = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError) as e:
        print(f"Error reading config file '{MAP_CONFIG_FILE}': {e}")
        sys.exit(1)

    if not SAMPLES_FILE.is_file():
        print(f"Error: Samples file '{SAMPLES_FILE.relative_to(PROJECT_ROOT)}' not found.")
        sys.exit(1)

    OUTPUT_DIR.mkdir(exist_ok=True)
    
    df_samples = pd.read_csv(SAMPLES_FILE)
    if 'sample_id' not in df_samples.columns or df_samples['sample_id'].duplicated().any():
        print(f"Error: unique 'sample_id' values required in '{SAMPLES_FILE}'.")
        sys.exit(1)
        
    ensemble_dirs = [ENSEMBLE_PARENT_DIR / f"ensemble.{sid:05d}" for sid in df_samples['sample_id']]
    print(f"Ordered {len(ensemble_dirs)} ensemble directories based on '{SAMPLES_FILE.name}'.")

    with open(LOG_FILE, 'w') as log_handle:
        log_handle.write(f"--- Map Processing Log ---\n")
        log_handle.write(f"Total directories to process: {len(ensemble_dirs)}\n")
        
        # Process scalar maps
        scalar_maps = maps_config.get('scalar_maps', {})
        for map_name, map_info in scalar_maps.items():
            process_scalar_maps(map_name, map_info, ensemble_dirs, log_handle)
            
        # --- NEW: Process binary maps ---
        binary_maps = maps_config.get('binary_maps', {})
        for map_name, map_info in binary_maps.items():
            # Pass the extra data to the function
            process_binary_maps(map_name, map_info, ensemble_dirs, log_handle, df_samples, parameter_list)

    print("\nMap processing finished successfully.")

if __name__ == '__main__':
    main()
