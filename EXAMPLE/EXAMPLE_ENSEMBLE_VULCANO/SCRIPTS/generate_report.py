# -*- coding: utf-8 -*-
"""
Generates a comprehensive Markdown report from an ensemble simulation workflow.

This script acts as an automated analyst, reading all configuration files,
raw results, and pre-computed plots to generate a detailed scientific and
technical report in Markdown format. It synthesizes information about the
experimental design, execution diagnostics, scalar and spatial results,
sensitivity analysis, and advanced pattern discovery using machine learning.

The script is designed to be model-agnostic, dynamically adapting its analysis
and output to the variables and map types defined in the project's
configuration files.
"""

import pandas as pd
import numpy as np
import json
from pathlib import Path
import sys
import datetime
import seaborn as sns
import matplotlib.pyplot as plt
import h5py
from jinja2 import Environment, FileSystemLoader
import warnings
import linecache as lc
import argparse

# --- Optional Dependency Imports ---
try:
    from matplotlib.colors import LightSource
    MPL_COLORS_AVAILABLE = True
except ImportError:
    MPL_COLORS_AVAILABLE = False

try:
    from sklearn.cluster import KMeans
    from sklearn.preprocessing import StandardScaler
    from sklearn.tree import DecisionTreeClassifier, plot_tree
    from sklearn.mixture import GaussianMixture
    from pandas.plotting import parallel_coordinates
    SKLEARN_AVAILABLE = True
except ImportError:
    SKLEARN_AVAILABLE = False

try:
    import rasterio
    RASTERIO_AVAILABLE = True
except ImportError:
    RASTERIO_AVAILABLE = False

from SALib.analyze import sobol
from bayesian_inversion import run_inversion
from sobol_design import complete_sobol_results, completed_sample_ids, expected_sample_count, sobol_problem

# --- Path Definitions ---
PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = PROJECT_ROOT / 'CONFIG'
CSV_DIR = PROJECT_ROOT / 'CSV'
ENSEMBLE_RUNS_DIR = PROJECT_ROOT / 'ENSEMBLE_RUNS'
PLOTS_DIR = PROJECT_ROOT / 'ENSEMBLE_PLOTS'
MAPS_DIR = PROJECT_ROOT / 'ENSEMBLE_MAPS'
SCRIPTS_DIR = PROJECT_ROOT / 'SCRIPTS'
REPORT_FILE = PROJECT_ROOT / 'REPORT.md'

# --- Helper Functions ---
# (All helper functions from your script remain unchanged)
def save_figure(fig, filename_base, subdirectory=""):
    """Saves a matplotlib figure and returns its relative path for Markdown."""
    save_dir = PLOTS_DIR / subdirectory
    save_dir.mkdir(exist_ok=True, parents=True)
    path = save_dir / f"{filename_base}.png"
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    return path.relative_to(PROJECT_ROOT).as_posix()

def df_to_markdown(df, **kwargs):
    """Converts a pandas DataFrame to a markdown table."""
    return df.to_markdown(index=False, **kwargs)

def generate_hillshade(dem_array: np.ndarray, altitude: int = 45, azimuth: int = 315) -> np.ndarray:
    """Generates a hillshade array from a DEM array using matplotlib."""
    if not MPL_COLORS_AVAILABLE:
        print("  - Warning: matplotlib.colors.LightSource not available. Cannot generate hillshade.")
        return None
    ls = LightSource(azdeg=azimuth, altdeg=altitude)
    intensity = ls.hillshade(dem_array, vert_exag=1.0)
    return intensity

def calculate_extent_from_header(header: dict) -> tuple:
    """Calculates the matplotlib imshow extent from a raster header dict."""
    if not header: return None
    left = header['xllcorner']
    right = header['xllcorner'] + (header['ncols'] * header['cellsize'])
    bottom = header['yllcorner']
    top = header['yllcorner'] + (header['nrows'] * header['cellsize'])
    return (left, right, bottom, top)

def read_asc_file(file_path: Path) -> tuple:
    """Reads an ESRI ASCII grid file, converting NODATA to NaN."""
    if not file_path.is_file(): return None, None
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
            file_path, sep=r'\s+', skiprows=6,
            header=None, nrows=header['nrows']
        ).to_numpy(dtype=np.float32)
        nodata_mask = (data == header['nodata_value'])
        if np.any(nodata_mask): data[nodata_mask] = np.nan
        return data, header
    except Exception as e:
        print(f"  - Warning: Could not read or parse ASC {file_path}. Error: {e}")
        return None, None

def read_raster(file_path: Path) -> tuple:
    """
    Reads a generic raster file (supports .asc and .tif/.tiff) and returns its
    data array (with NaNs for NODATA) and a simplified header dictionary.
    """
    file_path = Path(file_path)
    if not file_path.is_file():
        print(f"  - Warning: Raster file not found at {file_path}")
        return None, None
    suffix = file_path.suffix.lower()
    if suffix == '.asc':
        return read_asc_file(file_path)
    elif suffix in ['.tif', '.tiff']:
        if not RASTERIO_AVAILABLE:
            print("  - Warning: GeoTIFF file detected, but 'rasterio' is not installed. Skipping.")
            return None, None
        try:
            with rasterio.open(file_path) as src:
                data = src.read(1, masked=True).filled(np.nan).astype(np.float32)
                header = {
                    'ncols': src.width, 'nrows': src.height,
                    'xllcorner': src.bounds.left, 'yllcorner': src.bounds.bottom,
                    'cellsize': src.res[0], 'nodata_value': src.nodata
                }
                return data, header
        except Exception as e:
            print(f"  - Warning: Error reading GeoTIFF {file_path}: {e}")
            return None, None
    else:
        print(f"  - Warning: Unsupported raster format '{suffix}'. Skipping.")
        return None, None

# --- Report Section Generators ---

def load_and_prepare_data():
    """Loads all data and configurations and returns a populated context dict."""
    print("Loading and preparing data...")
    context = {}
    
    # Read raw JSON configs
    params_json = json.loads((CONFIG_DIR / 'parameters.json').read_text())
    maps_json = json.loads((CONFIG_DIR / 'maps_to_process.json').read_text())
    context['report_config'] = json.loads((CONFIG_DIR / 'report_config.json').read_text())
    
    context['params_config'] = params_json
    context['maps_config'] = maps_json

    # --- KEY FIX: Create and use a unified, flat dictionary of all map definitions ---
    all_map_definitions = {}
    # .get() safely handles cases where 'scalar_maps' or 'binary_maps' might be missing
    all_map_definitions.update(maps_json.get('scalar_maps', {}))
    all_map_definitions.update(maps_json.get('binary_maps', {}))
    context['all_map_definitions'] = all_map_definitions
    
    # The actual list of parameter definitions is extracted here
    if isinstance(params_json, dict) and 'parameters' in params_json:
        context['parameter_list'] = params_json['parameters']
    else:
        context['parameter_list'] = params_json

    df_samples = pd.read_csv(CSV_DIR / 'samples.csv')
    df_results = pd.read_csv(CSV_DIR / 'results.csv')
    context['merged_df'] = pd.merge(df_samples, df_results, on='sample_id', how='left', validate='one_to_one')
    expected_count = expected_sample_count(context['parameter_list'])
    context['sobol_expected_samples'] = expected_count
    context['has_full_sobol_sample'] = set(df_samples['sample_id']) == set(range(expected_count))
    context['completed_ids'] = completed_sample_ids(ENSEMBLE_RUNS_DIR)
    ordered, reason = complete_sobol_results(
        df_samples, df_results, context['parameter_list'], context['completed_ids']
    )
    context['sobol_responses'] = ordered
    context['sobol_skip_reason'] = reason
    
    context['input_cols'] = [p['name'] for p in context['parameter_list'] if p['type'] in ['continuous', 'discrete_group']]
    context['continuous_cols'] = [p['name'] for p in context['parameter_list'] if p['type'] == 'continuous']
    context['output_cols'] = [col for col in df_results.columns if col != 'sample_id']
    context['scalar_outputs'] = context.get('output_cols', [])
    # `spatial_outputs` now correctly refers to all maps from the unified dictionary
    context['spatial_outputs'] = list(all_map_definitions.keys())

    return context

def generate_parameter_section(context):
    """Generates tables and plots for the parameter space section."""
    print("Generating parameter space section...")
    df = context['merged_df']
    config = context['parameter_list'] # Use the corrected parameter list

    continuous_params = [p for p in config if p['type'] == 'continuous']
    # Show both simple discrete and discrete groups in the same table
    discrete_params = [p for p in config if p['type'] in ['discrete', 'discrete_group']]
    
    context['param_table_continuous'] = df_to_markdown(pd.DataFrame(continuous_params))
    context['param_table_discrete'] = df_to_markdown(pd.DataFrame(discrete_params))

    # Use only continuous columns for the correlation matrix
    corr = df[context['continuous_cols']].corr(method='spearman')
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.heatmap(corr, annot=True, cmap='vlag', fmt=".2f", ax=ax)
    ax.set_title("Spearman Correlation of Input Parameters")
    context['input_corr_plot_path'] = save_figure(fig,
                                                  "input_correlation_heatmap")
    pair_plot = PLOTS_DIR / "samples_plot.png"
    if pair_plot.is_file():
        context['pair_plot_path'] = pair_plot.relative_to(PROJECT_ROOT).as_posix()
    return context

def generate_diagnostics_section(context):
    """
    Generates diagnostics for execution status, failures, and run times,
    using appropriate plot types for all input parameters.
    """
    print("Generating diagnostics section...")
    df = context['merged_df']
    context['total_planned_sims'] = len(df)
    
    # --- Completion Status ---
    completed_ids = context['completed_ids']
    df['status'] = df['sample_id'].apply(lambda x: 'Success' if x in completed_ids else 'Failed')
    
    context['completed_sims'] = df['status'].value_counts().get('Success', 0)
    context['failed_sims'] = len(df) - context['completed_sims']
    context['completion_percentage'] = round(100 * context['completed_sims'] / len(df) if len(df) > 0 else 0, 1)

    # --- Analysis of Failed Runs ---
    if context['failed_sims'] > 0 and context['completed_sims'] > 0:
        plot_paths = []
        for col in context['input_cols']:
            fig, ax = plt.subplots(figsize=(8, 5))
            if pd.api.types.is_numeric_dtype(df[col]):
                sns.boxplot(data=df, x='status', y=col, ax=ax)
            else:
                # For string-based discrete vars, countplot is better
                sns.countplot(data=df, x=col, hue='status', ax=ax)
            ax.set_title(f"Distribution of '{col}' for Success vs. Failure")
            plot_paths.append(save_figure(fig, f'failure_analysis_{col}'))
        context['failure_analysis_plots'] = plot_paths
        
    # --- Execution Time Analysis ---
    timing_file = CSV_DIR / 'simulation_times.csv'
    timing_analysis_context = {'enabled': False}
    
    if timing_file.is_file():
        print("  - Analyzing execution times...")
        try:
            # (Robust CSV reading remains the same)
            # ...
            with open(timing_file, 'r') as f: lines = f.readlines()
            header_row_index = -1
            for i, line in enumerate(lines):
                if 'sample_id' in line and 'execution_time_seconds' in line:
                    header_row_index = i; break
            if header_row_index == -1: raise ValueError("Header row not found in timing file.")
            timing_df = pd.read_csv(timing_file, header=None, names=['sample_id', 'execution_time_seconds'], skiprows=header_row_index + 1)
            timing_df.dropna(inplace=True)
            timing_df = timing_df[pd.to_numeric(timing_df['sample_id'], errors='coerce').notna()]
            timing_df = timing_df[pd.to_numeric(timing_df['execution_time_seconds'], errors='coerce').notna()]
            if not timing_df.empty: timing_df = timing_df.astype({'sample_id': int, 'execution_time_seconds': float})
            
            if not timing_df.empty:
                timing_analysis_context['enabled'] = True
                
                # (Stats table and histogram logic remains the same)
                # ...
                stats_df = timing_df['execution_time_seconds'].describe().to_frame().reset_index()
                stats_df.columns = ['Statistic', 'Value']; stats_df['Value'] = stats_df['Value'].apply(lambda x: f"{x:.2f}")
                timing_analysis_context['stats_table'] = df_to_markdown(stats_df)
                fig, ax = plt.subplots(figsize=(8, 5))
                sns.histplot(data=timing_df, x='execution_time_seconds', kde=True, ax=ax)
                ax.set_title("Distribution of Simulation Execution Times")
                ax.set_xlabel("Execution Time (seconds)"); ax.set_ylabel("Frequency (Count)")
                timing_analysis_context['histogram_path'] = save_figure(fig, 'execution_time_histogram')

                # --- KEY CHANGE: Hybrid plotting for Time vs. Inputs ---
                time_input_df = pd.merge(df, timing_df, on='sample_id')
                
                # Separate input types for plotting
                all_params = context.get('parameter_list', context['params_config'])
                continuous_inputs = [p['name'] for p in all_params if p['type'] == 'continuous']
                discrete_inputs = [p['name'] for p in all_params if p['type'] in ['discrete', 'discrete_group']]
                all_plot_inputs = continuous_inputs + discrete_inputs
                
                log_params = {p['name'] for p in all_params if p.get('distribution') == 'log'}
                
                n_inputs = len(all_plot_inputs)
                n_cols_plot = 3
                n_rows_plot = (n_inputs + n_cols_plot - 1) // n_cols_plot
                
                fig, axes = plt.subplots(n_rows_plot, n_cols_plot, figsize=(n_cols_plot * 5, n_rows_plot * 4.5), constrained_layout=True)
                fig.suptitle("Execution Time vs. Input Parameters", fontsize=16)
                axes = np.atleast_1d(axes).flatten()
                
                for i, param in enumerate(all_plot_inputs):
                    ax = axes[i]
                    if param in continuous_inputs:
                        sns.regplot(data=time_input_df, x=param, y='execution_time_seconds', ax=ax,
                                    scatter_kws={'alpha': 0.5}, line_kws={'color': 'red'})
                        if param in log_params:
                            ax.set_xscale('log')
                            ax.set_title(f"Time vs. {param} (log scale)")
                        else:
                            ax.set_title(f"Time vs. {param}")
                    elif param in discrete_inputs:
                        # Use a boxplot to show the distribution of times for each category
                        sns.stripplot(data=time_input_df, x=param, y='execution_time_seconds', ax=ax, jitter=0.2, alpha=0.6)
                        # sns.boxplot(data=time_input_df, x=param, y='execution_time_seconds', ax=ax)
                        ax.set_title(f"Time vs. {param}")
                        ax.tick_params(axis='x', rotation=30)

                    ax.set_ylabel("Time (s)")

                for i in range(n_inputs, len(axes)):
                    axes[i].set_visible(False)
                
                timing_analysis_context['scatter_plot_path'] = save_figure(fig, 'execution_time_vs_inputs')
        
        except Exception as e:
            print(f"    - Warning: Could not process timing file '{timing_file}'. Error: {e}")
            timing_analysis_context['enabled'] = False
    else:
        print("  - Timing file not found. Skipping execution time analysis.")

    context['timing_analysis'] = timing_analysis_context
    return context

def generate_poi_analysis(context):
    """
    Generates summary tables, location maps, exceedance curves for scalar maps,
    and a probability table for binary maps for specified points of interest.
    """
    print("Generating Point of Interest (POI) analysis...")
    poi_config = context['maps_config'].get('points_of_interest')
    
    if not poi_config:
        print("  - No points of interest defined in config. Skipping.")
        context['poi_analysis'] = []
        context['poi_summary'] = {}
        return context

    # --- KEY FIX: Initialize the poi_summary dictionary at the beginning ---
    poi_summary = {}
    
    # 1. Create and save the coordinates table
    poi_df = pd.DataFrame(poi_config)
    poi_summary['coordinates_table'] = df_to_markdown(poi_df)

    # 2. Create and save the location map if a DEM is available
    if 'hillshade' in context and 'dem_extent' in context:
        print("  - Creating POI location map...")
        fig, ax = plt.subplots(figsize=(10, 8))
        ax.set_title("Location of Points of Interest")
        ax.imshow(context['hillshade'], cmap='gray', extent=context.get('dem_extent'))
        poi_x, poi_y, poi_names = [p['x'] for p in poi_config], [p['y'] for p in poi_config], [p['name'] for p in poi_config]
        ax.scatter(poi_x, poi_y, c='red', edgecolor='white', s=80, zorder=10, label='POI')
        for i, name in enumerate(poi_names):
            ax.text(poi_x[i] + 50, poi_y[i] + 50, name, color='white', fontsize=9,
                    bbox=dict(facecolor='black', alpha=0.5, boxstyle='round,pad=0.3'))
        left, right, bottom, top = context['dem_extent']
        ax.set_xlim(left, right); ax.set_ylim(bottom, top)
        ax.set_aspect('equal'); ax.set_xlabel("X Coordinate"); ax.set_ylabel("Y Coordinate")
        poi_summary['location_map_path'] = save_figure(fig, 'poi_location_map')
    
    # 3. Generate summary table for BINARY maps
    binary_map_names = context['maps_config'].get('binary_maps', {}).keys()
    poi_summary['binary_stats_table_global'] = "" # Initialize
    poi_summary['binary_stats_tables_grouped'] = [] # Initialize

    if binary_map_names:
        print("  - Extracting POI probabilities for binary maps...")
        
        all_params = context.get('parameter_list', [])
        discrete_groups = [p['name'] for p in all_params if p['type'] == 'discrete_group']
        grouping_variable = discrete_groups[0] if discrete_groups else None
        
        analyses_to_build = {'global': "Global Probability"}
        if grouping_variable:
            poi_summary['grouping_variable'] = grouping_variable
            for group_value in sorted(context['merged_df'][grouping_variable].unique()):
                analyses_to_build[f"{grouping_variable}_{group_value}"] = f"Group: {grouping_variable} = {group_value}"
        
        grouped_tables = []
        for analysis_key, table_title in analyses_to_build.items():
            stats_data = {}
            has_data = False
            for map_name in binary_map_names:
                map_info = context['all_map_definitions'].get(map_name)
                if not map_info: continue
                
                prob_map_filename = f"{Path(map_info['path']).stem}_prob_{analysis_key}.asc"
                prob_map_path = MAPS_DIR / prob_map_filename
                
                if not prob_map_path.is_file(): continue
                
                data, header = read_raster(prob_map_path)
                if data is None: continue
                
                has_data = True
                col_name = f"Prob. of `{map_name}`"
                stats_data[col_name] = []
                
                for poi in poi_config:
                    point_x, point_y = poi['x'], poi['y']
                    col = int((point_x - header['xllcorner']) / header['cellsize'])
                    row = int(header['nrows'] - 1 - (point_y - header['yllcorner']) / header['cellsize'])
                    if not (0 <= row < header['nrows'] and 0 <= col < header['ncols']):
                        stats_data[col_name].append('Out of Bounds')
                    else:
                        value = data[row, col]
                        stats_data[col_name].append(value if value != header.get('nodata_value') else 0.0)

            if has_data:
                stats_df = pd.DataFrame(stats_data)
                stats_df.insert(0, 'Point of Interest', [p['name'] for p in poi_config])
                
                if analysis_key == 'global':
                    poi_summary['binary_stats_table_global'] = df_to_markdown(stats_df, floatfmt=".2f")
                else:
                    grouped_tables.append({'group_name': table_title, 'table': df_to_markdown(stats_df, floatfmt=".2f")})

        if grouped_tables:
            poi_summary['binary_stats_tables_grouped'] = grouped_tables
    
    context['poi_summary'] = poi_summary

    # 4. Generate detailed analysis for SCALAR maps (curves and stats)
    poi_analysis_results = []
    scalar_map_names = context['maps_config'].get('scalar_maps', {}).keys()
    
    for map_name in scalar_map_names:
        # (The rest of the function for scalar maps remains the same)
        print(f"  - Analyzing POIs for scalar map type '{map_name}'...")
        res = {'map_name': map_name}
        h5_path = MAPS_DIR / f'ensemble_data_{map_name}.h5'
        if not h5_path.exists(): continue
        with h5py.File(h5_path, 'r') as hf:
            maps_3d = hf['maps'][:]; h5_header = dict(hf['maps'].attrs)
        if not h5_header: continue
        stats_data = {}
        n_pois = len(poi_config)
        n_cols_plot = min(3, n_pois); n_rows_plot = (n_pois + n_cols_plot - 1) // n_cols_plot
        fig, axes = plt.subplots(n_rows_plot, n_cols_plot, figsize=(n_cols_plot * 5, n_rows_plot * 4.5), constrained_layout=True)
        fig.suptitle(f"Exceedance Probability for '{map_name}'", fontsize=16)
        axes = np.atleast_1d(axes).flatten()
        for i, poi in enumerate(poi_config):
            ax = axes[i]
            point_name, point_x, point_y = poi['name'], poi['x'], poi['y']
            col = int((point_x - h5_header['xllcorner']) / h5_header['cellsize'])
            row = int(h5_header['nrows'] - 1 - (point_y - h5_header['yllcorner']) / h5_header['cellsize'])
            if not (0 <= row < h5_header['nrows'] and 0 <= col < h5_header['ncols']):
                ax.text(0.5, 0.5, 'Point Outside\nMap Extent', ha='center', va='center', color='red')
                ax.set_title(f"{point_name}\n(Out of Bounds)")
                stats_data[point_name] = ['Out of Bounds'] * 7
            else:
                point_values = maps_3d[:, row, col]
                point_values = point_values[~np.isnan(point_values)]
                if len(point_values) == 0:
                    ax.text(0.5, 0.5, 'No Valid Data\nAt This Point', ha='center', va='center')
                    ax.set_title(f"{point_name}\n(No Data)")
                    stats_data[point_name] = ['No Data'] * 7
                else:
                    stats_data[point_name] = [np.mean(point_values), np.median(point_values), np.std(point_values), np.min(point_values), np.max(point_values), np.quantile(point_values, 0.05), np.quantile(point_values, 0.95)]
                    sorted_values = np.sort(point_values)
                    exceedance_prob = 1.0 - (np.arange(1, len(sorted_values) + 1) / len(sorted_values))
                    ax.plot(sorted_values, exceedance_prob, marker='.', linestyle='-')
                    ax.set_title(point_name); ax.set_xlabel(f"Threshold ({map_name})"); ax.set_ylabel("Probability of Exceedance")
                    ax.grid(True, linestyle='--', alpha=0.6); ax.set_ylim(0, 1)
                    if sorted_values.max() > 0: ax.set_xlim(left=0)
        for i in range(n_pois, len(axes)): axes[i].set_visible(False)
        res['plot_path'] = save_figure(fig, f"poi_exceedance_{map_name}")
        if stats_data:
            stats_df = pd.DataFrame.from_dict(stats_data, orient='index')
            stats_df.columns = ['Mean', 'Median', 'Std Dev', 'Min', 'Max', '5th Percentile', '95th Percentile']
            stats_df.index.name = 'Point of Interest'
            res['stats_table'] = df_to_markdown(stats_df.reset_index(), floatfmt=".2f")
        poi_analysis_results.append(res)
            
    context['poi_analysis'] = poi_analysis_results
    return context
        
def generate_binary_maps_analysis(context):
    """
    Generates plots for pre-computed binary probability maps, including global
    and group-stratified maps if available.
    """
    print("Generating binary map analysis section...")
    binary_map_config = context['maps_config'].get('binary_maps', {})
    if not binary_map_config:
        print("  - No binary maps defined in config. Skipping.")
        context['binary_map_analysis'] = []
        return context

    binary_analysis_results = []
    
    # --- NUOVO: Identifica la variabile di raggruppamento, come in POI ---
    parameter_list = context.get('parameter_list', [])
    discrete_groups = [p['name'] for p in parameter_list if p.get('type') == 'discrete_group']
    grouping_variable = discrete_groups[0] if discrete_groups else None

    for map_name, map_info in binary_map_config.items():
        if map_name.startswith("_"): continue
        
        print(f"  - Plotting probability maps for '{map_name}'...")
        # Il risultato ora conterrà una lista di plot per ogni tipo di mappa
        res = {
            'map_name': map_name, 
            'description': map_info.get('description', map_name),
            'plots': [] # Lista per contenere i plot (globale e per gruppo)
        }
        
        # --- NUOVO: Costruisci la lista di analisi da cercare ---
        analyses_to_run = {'global': 'Global Probability'}
        if grouping_variable:
            # Assicurati che il dataframe sia disponibile nel contesto
            df_samples = context.get('merged_df')
            if df_samples is not None and grouping_variable in df_samples.columns:
                for group_value in sorted(df_samples[grouping_variable].unique()):
                    key = f"{grouping_variable}_{group_value}"
                    analyses_to_run[key] = f"Group: {grouping_variable} = {group_value}"

        # --- NUOVO: Cicla attraverso le analisi (globale e per gruppo) ---
        for analysis_key, display_name in analyses_to_run.items():
            base_name = Path(map_info['path']).stem
            # Costruisce il nome del file dinamicamente (es. ..._prob_global.asc, ..._prob_sources_A.asc)
            prob_map_filename = f"{base_name}_prob_{analysis_key}.asc"
            prob_map_path = MAPS_DIR / prob_map_filename
            
            if not prob_map_path.is_file():
                # Non è un errore, la mappa per un gruppo potrebbe non esistere
                # print(f"    - Info: Probability map file not found at {prob_map_path}. Skipping this group.")
                continue
                
            data, header = read_raster(prob_map_path)
            
            if data is not None:
                # --- La logica di plotting rimane la stessa ---
                map_extent = calculate_extent_from_header(header)
                fig, ax = plt.subplots(figsize=(10, 8))
                # Titolo dinamico per mostrare il gruppo
                ax.set_title(f"Probability Map for: {map_name}\n({display_name})")
                
                cmap = plt.get_cmap('viridis').copy()
                cmap.set_bad(alpha=0)
                data_masked = np.ma.masked_where(data <= 0, data)
                
                if 'hillshade' in context:
                    ax.imshow(context['hillshade'], cmap='gray', alpha=0.7, extent=context.get('dem_extent'))
                    im = ax.imshow(data_masked, cmap=cmap, alpha=0.7, extent=map_extent, vmin=0, vmax=1)
                else:
                    im = ax.imshow(data_masked, cmap=cmap, extent=map_extent, vmin=0, vmax=1)

                if map_extent:
                    left, right, bottom, top = map_extent
                    ax.set_xlim(left, right); ax.set_ylim(bottom, top)
                    ax.set_xticks([left, right], labels=[f'{left:.1f}', f'{right:.1f}'])
                    ax.set_yticks([bottom, top], labels=[f'{bottom:.1f}', f'{top:.1f}'])
                    ax.tick_params(axis='x', rotation=30, labelsize=9)
                    ax.tick_params(axis='y', labelsize=9)

                ax.set_aspect('equal')
                ax.set_xlabel("X Coordinate"); ax.set_ylabel("Y Coordinate")
                cbar = fig.colorbar(im, ax=ax, shrink=0.8)
                cbar.set_label("Probability of Occurrence")
                
                # Salva il plot e aggiungilo alla lista dei plot per questa mappa
                plot_path = save_figure(fig, f"binary_prob_map_{map_name}_{analysis_key}")
                res['plots'].append({'group_name': display_name, 'path': plot_path})

        # Aggiungi il risultato solo se abbiamo trovato almeno un plot
        if res['plots']:
            binary_analysis_results.append(res)
            
    context['binary_map_analysis'] = binary_analysis_results
    return context

def generate_representative_runs_analysis(context):
    """
    Finds representative "median" runs. If a discrete_group parameter exists,
    it finds one median run for each category. Otherwise, it finds a single
    median run for the entire ensemble.
    """
    print("Generating representative run analysis...")
    df = context['merged_df'][context['merged_df']['status'] == 'Success']
    if df.empty:
        context['representative_runs'] = {'runs': []}
        return context

    all_params = context.get('parameter_list', context['params_config'])
    continuous_cols = [p['name'] for p in all_params if p['type'] == 'continuous']
    
    discrete_groups = [p['name'] for p in all_params if p['type'] == 'discrete_group']
    grouping_variable = discrete_groups[0] if discrete_groups else None
    
    runs_to_analyze = []
    rep_runs_context = {'runs': []}
    if grouping_variable:
        rep_runs_context.update({'is_grouped': True, 'grouping_variable': grouping_variable})
        print(f"  - Finding representative runs grouped by '{grouping_variable}'...")
        for group_value in sorted(df[grouping_variable].unique()):
            group_df = df[df[grouping_variable] == group_value]
            runs_to_analyze.append((f"{grouping_variable} = {group_value}", group_df))
    else:
        rep_runs_context.update({'is_grouped': False})
        print("  - Finding a single representative run for the entire ensemble...")
        runs_to_analyze.append(("Entire Ensemble", df))
        
    for group_name, group_df in runs_to_analyze:
        if group_df.empty or not continuous_cols: continue

        median_params = group_df[continuous_cols].median()
        normalized_df = (group_df[continuous_cols] - group_df[continuous_cols].min()) / (group_df[continuous_cols].max() - group_df[continuous_cols].min())
        normalized_median = (median_params - group_df[continuous_cols].min()) / (group_df[continuous_cols].max() - group_df[continuous_cols].min())
        distances = np.linalg.norm(normalized_df.values - normalized_median.values, axis=1)
        
        if np.isnan(distances).all(): median_run_idx = group_df.index[0]
        else: median_run_idx = group_df.index[np.nanargmin(distances)]
        
        median_run_series = df.loc[median_run_idx]
        median_run_id = int(median_run_series['sample_id'])
        
        run_context = {'id': f"{median_run_id:05d}", 'group_name': group_name, 'hillshade_enabled': 'hillshade' in context}
        
        params_comp_df = pd.DataFrame({'Parameter': continuous_cols, 'Group Median': median_params.values, 'Run Value': median_run_series[continuous_cols].values})
        run_context['params_table'] = df_to_markdown(params_comp_df, floatfmt=".3f")

        scalar_df = median_run_series[context['output_cols']].to_frame(name='Value')
        run_context['scalar_outputs_table'] = df_to_markdown(scalar_df.reset_index().rename(columns={'index': 'Variable'}), floatfmt=".2f")
        
        spatial_plots = []
        median_run_dir = ENSEMBLE_RUNS_DIR / f"ensemble.{median_run_id:05d}"
        
        # --- FIX: Use the unified all_map_definitions ---
        all_map_definitions = context['all_map_definitions']

        for map_name in context['spatial_outputs']:
            map_info = all_map_definitions.get(map_name) # Use .get() for safe access
            if not map_info: continue

            map_path = median_run_dir / map_info['path']
            data, header = read_raster(map_path)
            if data is not None:
                # (Plotting logic remains the same)
                map_extent = calculate_extent_from_header(header)
                fig, ax = plt.subplots(figsize=(8, 7))
                ax.set_title(f"{map_name}\n(Representative for {group_name})")
                if 'hillshade' in context:
                    ax.imshow(context['hillshade'], cmap='gray', alpha=0.7, extent=context.get('dem_extent'))
                    cmap = plt.get_cmap('viridis').copy(); cmap.set_bad(alpha=0) 
                    im = ax.imshow(data, cmap=cmap, alpha=0.6, extent=map_extent)
                else:
                    im = ax.imshow(data, cmap='viridis', extent=map_extent)
                if map_extent:
                    left, right, bottom, top = map_extent
                    ax.set_xlim(left, right); ax.set_ylim(bottom, top)
                    ax.set_xticks([left, right], labels=[f'{left:.1f}', f'{right:.1f}'])
                    ax.set_yticks([bottom, top], labels=[f'{bottom:.1f}', f'{top:.1f}'])
                    ax.tick_params(axis='x', rotation=30, labelsize=9)
                    ax.tick_params(axis='y', labelsize=9)
                ax.set_aspect('equal'); ax.set_xlabel("X Coordinate"); ax.set_ylabel("Y Coordinate")
                fig.colorbar(im, ax=ax, label=map_name, shrink=0.8)

                description = map_info.get('description') 
                if not description:
                    description = map_name
                plot_info = {
                    'name': map_name, 
                    'description': description, 
                    'path': save_figure(fig, f"representative_run_{group_name}_{map_name}".replace(" ", "").replace("=", ""))
                }
                spatial_plots.append(plot_info)
        
        run_context['spatial_plots'] = spatial_plots
        rep_runs_context['runs'].append(run_context)

    context['representative_runs'] = rep_runs_context
    return context
    
def generate_median_run_analysis(context):
    # ... (code from your file)
    print("Generating median run analysis...")
    df = context['merged_df'][context['merged_df']['status'] == 'Success']
    if df.empty:
        context['median_run'] = {'id': 'N/A', 'scalar_outputs_table': 'No successful runs found.'}
        return context
    input_cols = context['continuous_cols'] # Use continuous for median calculation
    median_params = df[input_cols].median()
    normalized_df = (df[input_cols] - df[input_cols].min()) / (df[input_cols].max() - df[input_cols].min())
    normalized_median = (median_params - df[input_cols].min()) / (df[input_cols].max() - df[input_cols].min())
    distances = np.linalg.norm(normalized_df.values - normalized_median.values, axis=1)
    if np.isnan(distances).all(): median_run_idx = 0
    else: median_run_idx = np.nanargmin(distances)
    median_run_series = df.iloc[median_run_idx]
    median_run_id = int(median_run_series['sample_id'])
    res = {'id': f"{median_run_id:05d}", 'hillshade_enabled': 'hillshade' in context}
    params_comparison_df = pd.DataFrame({'Parameter': input_cols, 'Ensemble Median': median_params.values, 'Median Run Value': median_run_series[input_cols].values})
    res['params_table'] = df_to_markdown(params_comparison_df)
    scalar_df = median_run_series[context['output_cols']].to_frame(name='Value')
    res['scalar_outputs_table'] = df_to_markdown(scalar_df.reset_index().rename(columns={'index': 'Variable'}))
    spatial_plots = []
    median_run_dir = ENSEMBLE_RUNS_DIR / f"ensemble.{median_run_id:05d}"
    for map_name in context['spatial_outputs']:
        map_info = context['maps_config'][map_name]
        map_path = median_run_dir / map_info['path']
        data, header = read_raster(map_path)
        if data is not None:
            map_extent = calculate_extent_from_header(header)
            fig, ax = plt.subplots(figsize=(8, 7))
            ax.set_title(f"{map_name} (Run {median_run_id:05d})")
            if 'hillshade' in context:
                ax.imshow(context['hillshade'], cmap='gray', alpha=0.7, extent=context.get('dem_extent'))
                cmap = plt.get_cmap('viridis').copy()
                cmap.set_bad(alpha=0)
                im = ax.imshow(data, cmap=cmap, alpha=0.6, extent=map_extent)
            else:
                im = ax.imshow(data, cmap='viridis', extent=map_extent)
            if map_extent:
                left, right, bottom, top = map_extent
                ax.set_xlim(left, right); ax.set_ylim(bottom, top)
                ax.set_xticks([left, right], labels=[f'{left:.1f}', f'{right:.1f}'])
                ax.set_yticks([bottom, top], labels=[f'{bottom:.1f}', f'{top:.1f}'])
                ax.tick_params(axis='x', rotation=30, labelsize=9)
                ax.tick_params(axis='y', labelsize=9)
            ax.set_aspect('equal')
            ax.set_xlabel("X Coordinate"); ax.set_ylabel("Y Coordinate")
            fig.colorbar(im, ax=ax, label=map_name, shrink=0.8)
            plot_info = {'name': map_name, 'path': save_figure(fig, f"median_run_{map_name}")}
            spatial_plots.append(plot_info)
    res['spatial_plots'] = spatial_plots
    context['median_run'] = res
    return context

def generate_scalar_analysis(context):
    """
    Generates analysis for scalar outputs, ensuring correct alignment
    between parameter names and Sobol analysis results.
    """
    print("Generating scalar output analysis...")
    df = context['merged_df']
    scalar_analysis_results = []
    sobol_summary_data = {}
    sobol_dataframes = {}
    
    problem_def = sobol_problem(context['parameter_list'])
    unique_group_names = list(dict.fromkeys(problem_def['groups']))
    context['sobol_problem_def'] = problem_def
    analysis_df = df[df['status'] == 'Success']
    responses = context['sobol_responses']
    if responses is None:
        print(f"Sobol skipped. {context['sobol_skip_reason']}")

    summary_st_df = pd.DataFrame(index=unique_group_names)

    for output_name in context['output_cols']:
        print(f"  - Analyzing '{output_name}'...")
        res = {'name': output_name, 'sobol_enabled': False}
        Y_values = analysis_df[output_name].dropna().to_numpy()
        
        fig, ax = plt.subplots()
        sns.histplot(Y_values, ax=ax, kde=len(Y_values) > 2)
        ax.set_title(f"Distribution of {output_name}")
        res['histogram_path'] = save_figure(fig, f"histogram_{output_name}")
        safe_name = "".join(c for c in output_name if c.isalnum() or c in (' ', '_')).rstrip().replace(' ', '_')
        scatter_path = PLOTS_DIR / f"correlations_for_{safe_name}.png"
        if scatter_path.is_file():
            res['scatter_plot_path'] = scatter_path.relative_to(PROJECT_ROOT).as_posix()

        if responses is not None and responses[output_name].nunique() > 1:
            res['sobol_enabled'] = True
            Si = sobol.analyze(problem_def, responses[output_name].to_numpy(dtype=float), calc_second_order=True)
            sobol_summary_data[output_name] = Si
            
            # --- The result arrays from Si are ordered alphabetically by group name ---
            # 'unique_group_names' is already sorted alphabetically, so it matches.
            df_si = pd.DataFrame({
                'S1': Si['S1'], 
                'ST': Si['ST']
            }, index=unique_group_names).sort_values('ST', ascending=False)
            
            sobol_dataframes[output_name] = df_si
            summary_st_df[f'ST for `{output_name}`'] = df_si['ST']
            
            errors = pd.DataFrame({
                'S1': Si['S1_conf'], 
                'ST': Si['ST_conf']
            }, index=unique_group_names).reindex(df_si.index)

            fig, ax = plt.subplots(figsize=(10, 6))
            df_si.plot(kind='bar', y=['S1', 'ST'], ax=ax, yerr=errors, capsize=4)
            ax.set_title(f"Sobol Indices for {output_name}")
            ax.set_ylabel("Sensitivity Index"); ax.grid(axis='y', linestyle='--', alpha=0.7)
            plt.xticks(rotation=45, ha='right'); plt.tight_layout()
            res['sobol_plot_path'] = save_figure(fig, f"sobol_indices_{output_name}")
            
            s2_values = Si['S2'].copy()
            np.fill_diagonal(s2_values, np.nan)
            s2_df = pd.DataFrame(s2_values, index=unique_group_names, columns=unique_group_names)
            s2_df = s2_df.dropna(how='all', axis=0).dropna(how='all', axis=1)
            if not s2_df.empty:
                fig, ax = plt.subplots(figsize=(8, 6))
                sns.heatmap(s2_df, annot=True, fmt=".2f", cmap="viridis", ax=ax)
                ax.set_title(f"Sobol Second-Order Indices (S2) for {output_name}")
                plt.xticks(rotation=45, ha='right'); plt.yticks(rotation=0); plt.tight_layout()
                res['sobol_s2_plot_path'] = save_figure(fig, f"sobol_s2_heatmap_{output_name}")
            else:
                res['sobol_s2_plot_path'] = ""
            
        scalar_analysis_results.append(res)
    
    if sobol_summary_data:
        context['sobol_summary_table'] = df_to_markdown(summary_st_df.reset_index().rename(columns={'index': 'Parameter'}), floatfmt=".3f")
    
    context['is_sobol_performed'] = bool(sobol_summary_data)
    if responses is not None and not sobol_summary_data:
        context['sobol_skip_reason'] = "The scalar outputs are constant."
    context['scalar_analysis'] = scalar_analysis_results
    context['sobol_summary_data'] = sobol_summary_data
    context['sobol_dataframes'] = sobol_dataframes
    return context

def generate_spatial_analysis(context):
    """
    Generates statistical maps for scalar outputs. If a discrete group variable
    exists, it generates maps for the entire ensemble and for each subgroup.
    """
    print("Generating spatial analysis...")
    spatial_results = []
    
    # --- NUOVO: Identifica la variabile di raggruppamento ---
    parameter_list = context.get('parameter_list', [])
    df_samples = context.get('merged_df')
    discrete_groups = [p['name'] for p in parameter_list if p.get('type') == 'discrete_group']
    grouping_variable = discrete_groups[0] if discrete_groups else None

    for map_name in context['spatial_outputs']:
        # Salta le mappe binarie in questa analisi, dato che hanno la loro sezione
        if map_name in context['maps_config'].get('binary_maps', {}):
            continue

        print(f"  - Analyzing map type '{map_name}'...")
        res = {'name': map_name, 'stat_map_plots': []} # Ora una lista di plot
        h5_path = MAPS_DIR / f'ensemble_data_{map_name}.h5'
        
        if not h5_path.exists():
            print(f"    - Warning: HDF5 file not found for {map_name}. Skipping.")
            continue
            
        map_extent = None
        with h5py.File(h5_path, 'r') as hf:
            maps_3d_full = hf['maps'][:] # Carica tutti i dati una sola volta
            h5_header = dict(hf['maps'].attrs)
            map_extent = calculate_extent_from_header(h5_header)
        
        # --- NUOVO: Definisci i gruppi di analisi ---
        analyses_to_run = {'global': ('Global Ensemble', df_samples['sample_id'].tolist())}
        if grouping_variable and df_samples is not None:
            # Assicurati che gli ID dei campioni siano allineati con l'ordine dei dati in HDF5
            # L'assunzione è che l'HDF5 sia stato creato usando le simulazioni in ordine
            # df_samples è già ordinato per sample_id implicitamente
            
            for group_value in sorted(df_samples[grouping_variable].unique()):
                key = f"{grouping_variable}_{group_value}"
                display_name = f"Group: {grouping_variable} = {group_value}"
                
                # Trova gli INDICI (0, 1, 2...) delle simulazioni per questo gruppo
                group_indices = df_samples.index[df_samples[grouping_variable] == group_value].tolist()
                analyses_to_run[key] = (display_name, group_indices)

        # --- NUOVO: Cicla attraverso globale e sottogruppi ---
        for analysis_key, (display_name, indices_or_ids) in analyses_to_run.items():
            
            # Se stiamo facendo l'analisi globale, usiamo tutti i dati
            if analysis_key == 'global':
                maps_3d_group = maps_3d_full
            else:
                # Altrimenti, selezioniamo solo le mappe del gruppo usando gli indici
                maps_3d_group = maps_3d_full[indices_or_ids, :, :]

            maps_3d_group = maps_3d_group[np.isfinite(maps_3d_group).any(axis=(1, 2))]
            if maps_3d_group.shape[0] == 0:
                print(f"    - No data for group '{display_name}'. Skipping.")
                continue

            print(f"    - Calculating stats for: {display_name}")

            # --- Il codice di calcolo e plotting è quasi identico a prima ---
            fig, axes = plt.subplots(2, 2, figsize=(12, 11), constrained_layout=True)
            # Titolo dinamico
            fig.suptitle(f"Statistical Maps for {map_name}\n({display_name})", fontsize=16)
            axes = axes.flatten()
            
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                maps_3d_no_nan = np.nan_to_num(maps_3d_group, nan=0.0)
                stats = {
                    'Mean': np.mean(maps_3d_no_nan, axis=0),
                    'Std Dev (Uncertainty)': np.std(maps_3d_no_nan, axis=0),
                    '90th Percentile': np.quantile(maps_3d_no_nan, 0.9, axis=0),
                    'Probability > 0': np.mean((maps_3d_no_nan > 0).astype(float), axis=0)
                }

            for ax, (title, data) in zip(axes, stats.items()):
                ax.set_title(title)
                cmap = plt.get_cmap('viridis').copy()
                cmap.set_bad(alpha=0)
                data_masked = np.ma.masked_where(data <= 0, data)
                
                if 'hillshade' in context:
                    ax.imshow(context['hillshade'], cmap='gray', alpha=0.7, extent=context.get('dem_extent'))
                    im = ax.imshow(data_masked, cmap=cmap, alpha=0.6, extent=map_extent)
                else:
                    im = ax.imshow(data_masked, cmap=cmap, extent=map_extent)
                
                if title == 'Probability > 0': im.set_clim(0.0, 1.0)
                
                if map_extent:
                    left, right, bottom, top = map_extent
                    ax.set_xlim(left, right); ax.set_ylim(bottom, top)
                    ax.set_xticks([left, right], labels=[f'{left:.1f}', f'{right:.1f}'])
                    ax.set_yticks([bottom, top], labels=[f'{bottom:.1f}', f'{top:.1f}'])
                    ax.tick_params(axis='x', labelsize=8, rotation=30)
                    ax.tick_params(axis='y', labelsize=8)
                else: ax.axis('off')
                
                ax.set_aspect('equal')
                fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

            plot_path = save_figure(fig, f"statistical_maps_{map_name}_{analysis_key}")
            res['stat_map_plots'].append({'group_name': display_name, 'path': plot_path})
        
        if res['stat_map_plots']:
            spatial_results.append(res)
            
    context['spatial_analysis'] = spatial_results
    return context

def generate_clustering_analysis(context):
    # ... (code from your file)
    print("Generating clustering analysis...")
    cfg = context['report_config']['clustering_analysis']
    if not (SKLEARN_AVAILABLE and cfg.get("enabled")):
        print("  - Clustering disabled or scikit-learn not available. Skipping.")
        context['clustering_analysis'] = {'enabled': False}
        return context
    df = context['merged_df'][context['merged_df']['status'] == 'Success']
    output_vars = cfg['output_variables_for_clustering']
    missing_cols = [col for col in output_vars if col not in df.columns]
    if missing_cols:
        print(f"  - Warning: Clustering output variables {missing_cols} not found. Skipping.")
        context['clustering_analysis'] = {'enabled': False}
        return context
    cluster_data = df[output_vars].dropna()
    if len(cluster_data) < 3:
        print(f"  - Not enough data ({len(cluster_data)} points) for clustering. Skipping.")
        context['clustering_analysis'] = {'enabled': False}
        return context
    X_scaled = StandardScaler().fit_transform(cluster_data)
    res = {'enabled': True, 'variables': output_vars, 'algorithm': cfg.get('algorithm', 'gmm')}
    if res['algorithm'] == 'gmm':
        max_k = cfg.get('gmm_max_k', 8)
        k_range = range(1, min(max_k + 1, len(cluster_data)))
        bics = [GaussianMixture(n_components=k, random_state=42, n_init=10).fit(X_scaled).bic(X_scaled) for k in k_range]
        optimal_k = np.argmin(bics) + 1
        res.update({'k_optimal': optimal_k, 'gmm_max_k': max_k})
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.plot(k_range, bics, marker='o'); ax.set_title("GMM: Bayesian Information Criterion (BIC)")
        ax.set_xlabel("Number of Clusters (k)"); ax.set_ylabel("BIC Score (lower is better)")
        ax.axvline(optimal_k, color='r', linestyle='--', label=f'Optimal k = {optimal_k}'); ax.legend()
        res['bic_plot_path'] = save_figure(fig, 'gmm_bic_plot')
        gmm = GaussianMixture(n_components=optimal_k, random_state=42, n_init=10)
        cluster_labels = gmm.fit_predict(X_scaled)
    else: # kmeans
        optimal_k = cfg.get('kmeans_k', 3)
        res.update({'k_optimal': optimal_k, 'kmeans_diag_plot_path': ""})
        kmeans = KMeans(n_clusters=optimal_k, random_state=42, n_init='auto')
        cluster_labels = kmeans.fit_predict(X_scaled)
    cluster_data['cluster'] = cluster_labels
    if optimal_k > 1:
        unique_clusters = sorted(cluster_data['cluster'].unique())
        palette = sns.color_palette('viridis', n_colors=len(unique_clusters))
        color_map = dict(zip(unique_clusters, palette))
        fig, ax = plt.subplots(figsize=(8, 6))
        sns.scatterplot(data=cluster_data, x=output_vars[0], y=output_vars[1] if len(output_vars) > 1 else None, hue='cluster', palette=color_map, ax=ax)
        ax.set_title(f"{optimal_k} Clusters in Output Space")
        res['cluster_plot_path'] = save_figure(fig, 'output_space_clusters')
        profile_df = df.loc[cluster_data.index][context['input_cols']].copy()
        profile_df['cluster'] = cluster_data['cluster']
        normalized_df = profile_df.copy()
        for col in context['input_cols']:
            min_val, max_val = profile_df[col].min(), profile_df[col].max()
            if (max_val - min_val) > 0: normalized_df[col] = (profile_df[col] - min_val) / (max_val - min_val)
            else: normalized_df[col] = 0.5
        fig, ax = plt.subplots(figsize=(12, 7))
        for cluster_id, color in color_map.items():
            subset_df = normalized_df[normalized_df['cluster'] == cluster_id]
            parallel_coordinates(subset_df, 'cluster', ax=ax, color=[color], alpha=0.5, axvlines=False)
        for i, col in enumerate(normalized_df.columns.drop('cluster')): ax.axvline(i, color='black', alpha=0.5, linestyle='--')
        ax.set_title("Input Parameter Profiles by Cluster"); ax.set_ylabel("Normalized Value (0=min, 1=max)")
        plt.xticks(rotation=45, ha='right')
        legend_elements = [plt.Line2D([0], [0], color=color, lw=4, label=f'Cluster {cluster_id}') for cluster_id, color in color_map.items()]
        ax.legend(handles=legend_elements, title='Cluster'); plt.tight_layout()
        res['profile_plot_path'] = save_figure(fig, 'cluster_input_profiles')
        tree_df = df.loc[cluster_data.index]
        dt = DecisionTreeClassifier(max_depth=cfg.get('decision_tree_max_depth', 3), random_state=42).fit(tree_df[context['input_cols']], cluster_data['cluster'])
        fig, ax = plt.subplots(figsize=(min(40, 4 * 2**dt.max_depth), 12))
        plot_tree(dt, feature_names=context['input_cols'], class_names=[f"Cluster {i}" for i in range(optimal_k)], filled=True, rounded=True, ax=ax, fontsize=20)
        ax.set_title("Decision Tree for Cluster Classification")
        res['tree_plot_path'] = save_figure(fig, 'decision_tree')
    context['clustering_analysis'] = res
    return context

def main():
    """Main function to orchestrate report generation."""

    parser = argparse.ArgumentParser(description="Generates a comprehensive Markdown report from an ensemble simulation workflow.")
    parser.add_argument(
        '--lang', 
        type=str, 
        default='en', 
        choices=['en', 'it', 'fr', 'es', 'jp'],
        help="Language for the report. 'en' (default), 'it', 'fr', 'es', 'jp'."
    )

    args = parser.parse_args()

    lang_config = {
        'en': {
            'template_file': 'report_template.md',
            'output_file': 'REPORT.md'
        },
        'it': {
            'template_file': 'report_template_it.md',
            'output_file': 'REPORT_IT.md'
        },
        'fr': {
            'template_file': 'report_template_fr.md',
            'output_file': 'REPORT_FR.md'
        },
        'es': {
            'template_file': 'report_template_es.md',
            'output_file': 'REPORT_ES.md'
        },
        'jp': {
            'template_file': 'report_template_jp.md',
            'output_file': 'REPORT_JP.md'
        }
    }
    
    selected_config = lang_config[args.lang]
    template_name = selected_config['template_file']
    report_path = PROJECT_ROOT / selected_config['output_file']

    print(f"--- Starting Automated Report Generation (Language: {args.lang.upper()}) ---")
    
    context = load_and_prepare_data()
    env = Environment(loader=FileSystemLoader(SCRIPTS_DIR), autoescape=False)
    template = env.get_template(template_name)
    
    context['generation_date'] = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    try:
        context['execution_date'] = datetime.datetime.fromtimestamp(CSV_DIR.stat().st_mtime).strftime("%Y-%m-%d")
    except FileNotFoundError:
        context['execution_date'] = "N/A"

    dem_path_str = context['maps_config'].get('background_dem_path')
    if dem_path_str:
        dem_path = PROJECT_ROOT / dem_path_str
        print(f"Loading background DEM from: {dem_path}")
        dem_data, dem_header = read_raster(dem_path)
        if dem_data is not None:
            context['hillshade'] = generate_hillshade(dem_data)
            context['dem_extent'] = calculate_extent_from_header(dem_header)
            print("  - Hillshade and DEM extent generated successfully.")
        else:
            print(f"  - Warning: Could not read DEM file at {dem_path}.")
    
    context = generate_parameter_section(context)
    context = generate_diagnostics_section(context)
    context = generate_representative_runs_analysis(context)
    # context = generate_median_run_analysis(context)
    context = generate_scalar_analysis(context)
    context = generate_spatial_analysis(context)
    
    context = generate_binary_maps_analysis(context)
    
    context = generate_clustering_analysis(context)
    context = generate_poi_analysis(context)

    inversion_config = context['maps_config'].get('bayesian_inversion')
    if inversion_config is not None:
        try:
            context['bayesian_inversion'] = run_inversion(
                inversion_config, context['merged_df'], context['parameter_list'],
                context['completed_ids'], PROJECT_ROOT, PLOTS_DIR, save_figure,
                background=(context['hillshade'], context['dem_extent'])
                if context.get('hillshade') is not None else None
            )
        except (ValueError, KeyError, TypeError, OSError, IndexError) as error:
            sys.exit(f"Bayesian inversion: {error}")

    key_findings = []
    # Get the dictionary of processed DataFrames
    sobol_dataframes = context.get('sobol_dataframes', {})

    for output_name, st_df in sobol_dataframes.items():
        # The DataFrame st_df is already sorted by ST, and its index has the correct names
        top_params = [
            f"`{idx}` (ST={val:.2f})" 
            for idx, val in st_df.head(3)['ST'].items()
        ]
        key_findings.append({'output': output_name, 'params': ", ".join(top_params)})
    
    context['key_findings'] = key_findings
    
    if context.get('clustering_analysis', {}).get('enabled') and 'k_optimal' in context.get('clustering_analysis', {}):
        k = context['clustering_analysis']['k_optimal']
        algo = context['clustering_analysis']['algorithm'].upper()
        context['clustering_summary'] = f"{k} optimal cluster{'s' if k > 1 else ''} identified via {algo}."
    else:
        context['clustering_summary'] = "Not performed or failed."
    
    print("Rendering final Markdown report...")
    with open(report_path, 'w', encoding='utf-8') as f: # <-- Usa la variabile report_path
        f.write(template.render(context))

    print(f"\nReport generation complete. See '{report_path.name}' for the full report.")        

if __name__ == "__main__":
    main()
