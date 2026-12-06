# -*- coding: utf-8 -*-
"""
Generates a parameter sample set for an ensemble of simulations.

This script is the first step in the ensemble workflow. It performs the
following actions:
1.  Reads the parameter space definition from a configuration file
    (`CONFIG/parameters.json`). This file specifies parameter names, types
    (continuous, discrete, or discrete_group), distributions, and ranges.
2.  Uses the Saltelli sampling method from the SALib library to generate a
    sample set suitable for a Sobol sensitivity analysis. This method ensures
    an efficient exploration of the parameter space. The total number of
    samples generated is N * (2*D + 2), where N is the base number of samples
    and D is the effective dimension of the input space (including dummy variables).
3.  Transforms the generated samples from a unit hypercube [0,1] to their
    specified target distributions (e.g., linear, log, truncated normal) using
    the inverse transform sampling method.
4.  Handles 'discrete_group' parameters by converting them into grouped dummy
    variables for Sobol analysis, allowing sensitivity indices to be calculated
    for categorical choices.
5.  Handles simple 'discrete' parameters by random choice (outside Sobol analysis).
6.  Saves the final sample set to a CSV file (`CSV/samples.csv`), including a
    unique 'sample_id' for each row.
7.  Optionally, generates diagnostic plots to visualize the distribution of
    the generated samples.
"""

import pandas as pd
import numpy as np
from pathlib import Path
import json
from typing import List, Tuple, Dict, Any, Set
from scipy.stats import truncnorm
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from SALib.sample import sobol
from sobol_design import N_BASE_SAMPLES, sobol_problem

# --- PATH DEFINITIONS ---
# The script is in 'SCRIPTS/', so the project root is one level up.
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Build all paths relative to the project root
CONFIG_FILE = PROJECT_ROOT / 'CONFIG' / 'parameters.json'
CSV_FOLDER = PROJECT_ROOT / 'CSV'
OUTPUT_CSV_FILE = CSV_FOLDER / 'samples.csv'
OUTPUT_PLOT_FOLDER = PROJECT_ROOT / 'ENSEMBLE_PLOTS'
OUTPUT_PLOT_BASE_FILENAME = 'samples_plot'

# --- CONFIGURATION CONSTANTS ---
# N is the base number of samples for the Saltelli sampler.
# The total number of samples will be N * (2*D_eff + 2), where D_eff is the
# effective number of parameters (continuous + discrete dummy variables).
GENERATE_PLOTS = True


def plot_pair_grid(df: pd.DataFrame, axis_vars: List[str],
                   category_vars: List[str], log_scale_vars: Set[str],
                   axis_limits: Dict, config: Dict):
    """
    Generates the main pair plot with unified histograms and a manual legend.

    Args:
        df (pd.DataFrame): The DataFrame containing the sample data.
        axis_vars (List[str]): A list of column names for the plot axes.
        category_vars (List[str]): A list of column names for styling (hue/style).
        log_scale_vars (Set[str]): A set of column names requiring a log scale.
        axis_limits (Dict): A dictionary mapping variable names to their
                            [min, max] plot limits.
        config (Dict): A dictionary with plot configuration, like
                       'base_folder' and 'base_filename'.
    """
    plot_df = df.copy()

    # Initialize all style-related variables at the beginning of the function.
    hue_var, style_var = None, None
    ordered_cat_vars: List[str] = []

    if category_vars:
        # Assign hue to the category with most unique values, style to the second most.
        cat_uniqueness = sorted([(var, plot_df[var].nunique())
                                 for var in category_vars],
                                key=lambda x: x[1],
                                reverse=True)
        hue_var = cat_uniqueness[0][0]
        ordered_cat_vars.append(hue_var)
        if len(cat_uniqueness) > 1:
            style_var = cat_uniqueness[1][0]
            ordered_cat_vars.append(style_var)

    print("\n--- Generating Main Pair Plot ---")
    print(f"Plotting axes: {axis_vars}")
    if hue_var:
        print(
            f"Variable for color (hue): '{hue_var}' ({plot_df[hue_var].nunique()} unique values)"
        )
    if style_var:
        print(
            f"Variable for marker (style): '{style_var}' ({plot_df[style_var].nunique()} unique values)"
        )

    # Define color and marker maps for consistent plotting
    hue_map, marker_map = None, None
    if hue_var:
        hue_categories = sorted(plot_df[hue_var].unique())
        palette = sns.color_palette("viridis", n_colors=len(hue_categories))
        hue_map = {cat: color for cat, color in zip(hue_categories, palette)}
    if style_var:
        style_categories = sorted(plot_df[style_var].unique())
        markers = ['o', 'X', 's', '^', 'P', 'D'][:len(style_categories)]
        marker_map = {
            cat: marker
            for cat, marker in zip(style_categories, markers)
        }

    n_vars = len(axis_vars)
    fig, axes = plt.subplots(n_vars,
                             n_vars,
                             figsize=(n_vars * 3.7, n_vars * 2.5))

    # Handle the case of a single variable, where `axes` is not a numpy array
    if n_vars == 1:
        axes = np.array([[axes]])

    for i, j in np.ndindex(axes.shape):
        ax = axes[i, j]
        x_var, y_var = axis_vars[j], axis_vars[i]

        # Diagonal: Histograms
        if i == j:
            sns.histplot(data=plot_df,
                         x=x_var,
                         ax=ax,
                         legend=False,
                         log_scale=(x_var in log_scale_vars),
                         color="#555555")
        # Off-diagonal: Scatter plots
        else:
            sns.scatterplot(data=plot_df,
                            x=x_var,
                            y=y_var,
                            hue=hue_var,
                            style=style_var,
                            ax=ax,
                            legend=False,
                            alpha=0.8,
                            s=40,
                            palette=hue_map,
                            markers=marker_map)

        # Set axis limits and scales
        if x_var in axis_limits:
            ax.set_xlim(axis_limits[x_var])
        if y_var in axis_limits and i != j:
            ax.set_ylim(axis_limits[y_var])

        if i != j and x_var in log_scale_vars:
            ax.set_xscale('log')
        if i != j and y_var in log_scale_vars:
            ax.set_yscale('log')

        # Set labels only on the outer edges
        ax.set_ylabel(y_var if j == 0 else '')
        ax.set_xlabel(x_var if i == n_vars - 1 else '')

    # Create a custom legend
    legend_elements = []
    if ordered_cat_vars:
        legend_title = ", ".join(ordered_cat_vars)
        if hue_var and style_var:
            for style_cat, marker in marker_map.items():
                for hue_cat, color in hue_map.items():
                    label = f"{str(hue_cat)}, {str(style_cat)}"
                    legend_elements.append(
                        Line2D([0], [0],
                               marker=marker,
                               color='w',
                               label=label,
                               markerfacecolor=color,
                               markersize=8))
        elif hue_var:
            for cat, color in hue_map.items():
                legend_elements.append(
                    Line2D([0], [0],
                           marker='o',
                           color='w',
                           label=cat,
                           markerfacecolor=color,
                           markersize=8))

    fig.subplots_adjust(right=0.85)
    if legend_elements:
        fig.legend(handles=legend_elements,
                   loc='center left',
                   bbox_to_anchor=(0.88, 0.5),
                   title=legend_title)

    fig.suptitle('Pair Plot of Sampled Parameters', fontsize=16)

    # Save the plot
    base_folder = config['base_folder']
    base_filename = config['base_filename']
    base_folder.mkdir(parents=True, exist_ok=True)

    base_path = base_folder / base_filename
    png_path = base_path.with_suffix('.png')
    pdf_path = base_path.with_suffix('.pdf')
    plt.savefig(png_path, dpi=150, bbox_inches='tight')
    plt.savefig(pdf_path, bbox_inches='tight')
    print(
        f"Main pair plot successfully saved to '{png_path}' and '{pdf_path}'")
    plt.close()


def plot_category_counts(df: pd.DataFrame, category_vars: List[str],
                         config: Dict):
    """
    Generates and saves a frequency bar chart for each categorical variable.

    Args:
        df (pd.DataFrame): The DataFrame containing the sample data.
        category_vars (List[str]): The names of the categorical columns to plot.
        config (Dict): A dictionary with plot configuration, like 'base_folder'.
    """
    if not category_vars:
        return
    print("\n--- Generating Category Frequency Plots ---")
    for cat_var in category_vars:
        plt.figure(figsize=(8, 5))
        ax = sns.countplot(data=df,
                           x=cat_var,
                           palette="viridis",
                           order=sorted(df[cat_var].unique()))
        ax.set_title(f"Frequency of Categories for '{cat_var}'")
        ax.set_ylabel("Count")
        ax.set_xlabel("Category")
        plt.xticks(rotation=15, ha='right')
        plt.tight_layout()

        safe_cat_var = "".join(c for c in cat_var
                               if c.isalnum() or c in (' ', '_')).rstrip()
        base_folder = config['base_folder']
        base_filename = f"counts_of_{safe_cat_var.replace(' ', '_')}"
        base_folder.mkdir(parents=True, exist_ok=True)

        base_path = base_folder / base_filename
        png_path = base_path.with_suffix('.png')
        pdf_path = base_path.with_suffix('.pdf')
        plt.savefig(png_path, dpi=150)
        plt.savefig(pdf_path)
        print(f"Category count plot saved to '{png_path}' and '{pdf_path}'")
        plt.close()


def generate_samples_for_sobol(parameter_config: List[Dict],
                               n_base_samples: int) -> Dict[str, Any]:
    """
    Generates a sample set using the Saltelli method for Sobol analysis.

    This function handles both continuous parameters and 'discrete_group'
    parameters. Discrete groups are converted into sets of dummy variables
    so they can be included in the Sobol sensitivity analysis.

    Args:
        parameter_config (List[Dict]): The parameter space definition.
        n_base_samples (int): The base number of samples (N).

    Returns:
        Dict[str, Any]: A dictionary of the generated samples, where keys are
                        parameter names and values are lists/arrays of samples.
    """
    # 1. Construct the 'problem' dictionary for SALib.
    # We use 'groups' to handle both individual continuous parameters and
    # discrete variables that are represented by multiple dummy variables.
    problem = sobol_problem(parameter_config)
    continuous_params = [p for p in parameter_config if p['type'] == 'continuous']
    group_metadata = {}
    for parameter in parameter_config:
        if parameter['type'] == 'discrete_group':
            name = parameter['name']
            group_metadata[name] = {
                'values': parameter['values'],
                'weights': parameter.get('weights'),
                'indices': [i for i, group in enumerate(problem['groups']) if group == name],
            }

    # 2. Generate the Saltelli sample matrix in the unit hypercube [0,1]
    print(f"Saltelli sampling with N={n_base_samples} for {problem['num_vars']} effective variables ({len(set(problem['groups']))} groups).")
    unit_samples = sobol.sample(problem,
                                n_base_samples,
                                calc_second_order=True)
    total_samples_required = len(unit_samples)
    print(f"Total samples generated: {total_samples_required}")

    samples = {}

    # 3. Transform Continuous Parameters (Inverse Transform Sampling)
    for i, name in enumerate([p['name'] for p in continuous_params]):
        # Continuous params are at the beginning of unit_samples
        param = next(p for p in continuous_params if p['name'] == name)
        distribution = param.get('distribution', 'linear')
        y = unit_samples[:, i]

        if distribution == 'linear':
            min_val, max_val = param['range']
            samples[name] = min_val + y * (max_val - min_val)
        elif distribution == 'log':
            min_val, max_val = param['range']
            samples[name] = np.exp(
                np.log(min_val) + y * (np.log(max_val) - np.log(min_val)))
        elif distribution == 'truncnorm':
            mean, std_dev, (min_val, max_val) = param['mean'], param['std_dev'], param['range']
            a, b = (min_val - mean) / std_dev, (max_val - mean) / std_dev
            dist = truncnorm(a, b, loc=mean, scale=std_dev)
            samples[name] = dist.ppf(y)
        else:
            raise ValueError(f"Unsupported distribution '{distribution}' for parameter '{name}'")

    # 4. Transform Discrete Groups (Decode Dummy Variables)
    for group_name, meta in group_metadata.items():
        # Extract the columns corresponding to this group's dummy variables
        dummy_cols = unit_samples[:, meta['indices']]
        
        # Apply weights if they exist
        if meta['weights']:
            # Multiply each dummy column by its corresponding weight.
            # Higher weight -> higher chance of being the maximum value.
            weighted_dummies = dummy_cols * np.array(meta['weights'])
            chosen_indices = np.argmax(weighted_dummies, axis=1)
        else:
            # If no weights, just take the max (all have equal chance)
            chosen_indices = np.argmax(dummy_cols, axis=1)
            
        # Map indices back to the actual discrete values
        samples[group_name] = [meta['values'][idx] for idx in chosen_indices]

    # 5. Handle simple 'discrete' parameters (NOT included in Sobol analysis)
    simple_discrete = [p for p in parameter_config if p['type'] == 'discrete']
    for param in simple_discrete:
        values = param['values']
        weights = param.get('weights', None)
        probabilities = np.array(weights) / sum(weights) if weights else None

        sampled_indices = np.random.choice(len(values),
                                           size=total_samples_required,
                                           p=probabilities)

        if param.get('unpack', False):
            for i, col_name in enumerate(param['names']):
                samples[col_name] = [values[idx][i] for idx in sampled_indices]
        else:
            samples[param['name']] = [values[idx] for idx in sampled_indices]

    return samples


def main():
    """Main script to generate, save, and visualize a parameter set."""
    try:
        with open(CONFIG_FILE, 'r') as f:
            parameter_config = json.load(f)
        print(
            f"Parameter configuration successfully loaded from '{CONFIG_FILE}'"
        )
    except FileNotFoundError:
        print(f"ERROR: Configuration file '{CONFIG_FILE}' not found.")
        sys.exit(1)
    except json.JSONDecodeError:
        print(
            f"ERROR: Could not decode JSON from '{CONFIG_FILE}'. Check for syntax errors."
        )
        sys.exit(1)

    # Save a copy of the parameter configuration for the analysis script
    CSV_FOLDER.mkdir(exist_ok=True)
    config_copy_path = CSV_FOLDER / 'parameters.json'
    with config_copy_path.open('w') as f:
        json.dump(parameter_config, f, indent=4)
    print(f"Parameter configuration copy saved to '{config_copy_path}'")

    # Generate samples and create a DataFrame
    samples = generate_samples_for_sobol(parameter_config, N_BASE_SAMPLES)
    df = pd.DataFrame(samples)
    df.insert(0, 'sample_id', df.index)

    # Save samples to CSV
    df.to_csv(OUTPUT_CSV_FILE, index=False)
    print(
        f"\nSuccessfully generated '{OUTPUT_CSV_FILE}' with {len(df)} samples."
    )

    if GENERATE_PLOTS:
        # Prepare data for plotting
        plot_df = df.copy()
        axis_vars, category_vars = [], []
        log_scale_vars = set()
        axis_limits = {}

        for param in parameter_config:
            # Handle 'discrete_group' same as 'category' for plotting purposes
            if param.get('plot_as') == 'category' or param['type'] in ['discrete', 'discrete_group']:
                if param.get('unpack'):
                    # Create a combined categorical variable from unpacked values
                    source_name = f"({','.join(param['names'])})"
                    plot_df[source_name] = plot_df.apply(
                        lambda r:
                        f"({','.join([str(r[name]) for name in param['names']])})",
                        axis=1)
                    category_vars.append(source_name)
                else:
                    category_vars.append(param['name'])

            elif param['type'] == 'continuous':
                axis_vars.append(param['name'])
                if 'range' in param:
                    axis_limits[param['name']] = param['range']
                if param.get('distribution') in ['log']:
                    log_scale_vars.add(param['name'])

        # Configure and generate plots
        plot_config = {
            'base_filename': OUTPUT_PLOT_BASE_FILENAME,
            'base_folder': OUTPUT_PLOT_FOLDER
        }
        # Only plot pair grid if we have continuous variables
        if axis_vars:
            plot_pair_grid(plot_df, axis_vars, category_vars, log_scale_vars,
                           axis_limits, plot_config)
        # Plot category counts for all discrete types
        plot_category_counts(plot_df, category_vars, plot_config)

    print("\nScript finished.")


if __name__ == '__main__':
    main()
