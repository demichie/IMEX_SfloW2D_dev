import pandas as pd
import numpy as np
import json
from pathlib import Path
import sys
import seaborn as sns
import matplotlib.pyplot as plt
from SALib.analyze import sobol
from sobol_design import complete_sobol_results, completed_sample_ids, sobol_problem
from typing import Tuple, Dict, List
import os


def load_data(
        samples_file: Path, results_file: Path,
        config_file: Path) -> Tuple[pd.DataFrame, pd.DataFrame, List[Dict]]:
    """Loads and merges input samples and output results, ensuring alignment."""
    print("--- Loading and Merging Data ---")
    # ... controlli sui file ...

    # Carica entrambi i file
    df_samples = pd.read_csv(samples_file)
    df_results = pd.read_csv(results_file)

    # Controlla che la colonna chiave esista in entrambi
    if 'sample_id' not in df_samples.columns or 'sample_id' not in df_results.columns:
        print(
            "Error: 'sample_id' column missing in samples.csv or results.csv.")
        sys.exit(1)

    print(
        f"  - Found {len(df_samples)} samples and {len(df_results)} results.")

    # Esegui un 'inner merge' per tenere solo i campioni che hanno un risultato
    merged_df = pd.merge(df_samples, df_results, on='sample_id', how='inner', validate='one_to_one')

    if len(merged_df) < len(df_samples):
        print(
            f"  - Warning: {len(df_samples) - len(merged_df)} samples did not have a matching result and were dropped."
        )

    print(
        f"Successfully loaded and aligned {len(merged_df)} sample/result pairs."
    )

    # Carica la configurazione
    with config_file.open('r') as f:
        param_config = json.load(f)

    # Separa di nuovo in X e Y, ora perfettamente allineati
    # Ottieni i nomi dei parametri di input dalla configurazione (più robusto)
    input_param_names = [
        p['name'] for p in param_config if p['type'] in ('continuous', 'discrete_group')
    ]
    for p in param_config:
        if p['type'] == 'discrete':
            if p.get('unpack'):
                input_param_names.extend(p['names'])
            else:
                input_param_names.append(p['name'])

    # Le colonne di output sono tutte le colonne in df_results eccetto 'sample_id'
    output_col_names = [
        col for col in df_results.columns if col != 'sample_id'
    ]

    merged_df = merged_df.set_index('sample_id')
    X = merged_df[input_param_names]
    Y = merged_df[output_col_names]

    return X, Y, param_config


def plot_input_output_correlations(X: pd.DataFrame, Y: pd.DataFrame):
    """Generates scatter plots for each output vs. each input parameter.

    It assumes that any necessary log transformations have already been applied to the DataFrames
    and their column names have been updated accordingly.

    Args:
        X (pd.DataFrame): The (potentially transformed) input parameter samples.
        Y (pd.DataFrame): The (potentially transformed) simulation results.
    """
    print("\n--- Generating Input vs. Output Correlation Plots ---")
    numeric_inputs = X.select_dtypes(include=np.number).columns.tolist()

    for output_name in Y.columns:
        n_inputs = len(numeric_inputs)
        n_cols = 3
        n_rows = (n_inputs + n_cols - 1) // n_cols
        fig, axes = plt.subplots(n_rows,
                                 n_cols,
                                 figsize=(n_cols * 5, n_rows * 4),
                                 constrained_layout=True)
        axes = axes.flatten()

        for i, input_name in enumerate(numeric_inputs):
            ax = axes[i]
            # The regression is now calculated correctly on the (potentially log-transformed) data.
            sns.regplot(x=X[input_name],
                        y=Y[output_name],
                        ax=ax,
                        scatter_kws={'alpha': 0.6},
                        line_kws={'color': 'red'})
            ax.set_title(f"{output_name} vs. {input_name}")
            ax.set_xlabel(input_name)
            ax.set_ylabel(output_name)

        # Hide any unused subplots
        for i in range(n_inputs, len(axes)):
            axes[i].set_visible(False)

        fig.suptitle(f'Correlation Plots for Output: {output_name}',
                     fontsize=16)
        # Sanitize filename for robustness
        safe_output_name = "".join(c for c in output_name
                                   if c.isalnum() or c in (' ', '_')).rstrip()
        filename = f"ENSEMBLE_PLOTS/correlations_for_{safe_output_name.replace(' ', '_')}.png"
        plt.savefig(filename, dpi=150)
        filename = f"ENSEMBLE_PLOTS/correlations_for_{safe_output_name.replace(' ', '_')}.pdf"
        plt.savefig(filename)
        print(f"Saved correlation plot: {filename}")
        plt.close()


def perform_sobol_analysis(Y: pd.DataFrame, parameters: List[Dict]) -> Tuple[Dict, Dict]:
    problem = sobol_problem(parameters)
    analysis_results = {
        name: sobol.analyze(problem, Y[name].to_numpy(dtype=float), calc_second_order=True)
        for name in Y.columns if Y[name].nunique() > 1
    }
    plot_problem = {**problem, 'names': list(dict.fromkeys(problem['groups']))}
    return analysis_results, plot_problem


def plot_sobol_indices(analysis_results: Dict, problem: Dict):
    """Plots the calculated Sobol indices as bar charts with confidence intervals."""
    print("\n--- Generating Sobol Indices Plots ---")
    param_names = problem['names']
    for output_name, Si in analysis_results.items():
        df_sobol = pd.DataFrame({
            'S1': Si['S1'],
            'ST': Si['ST']
        },
                                index=param_names)
        errors = pd.DataFrame({
            'S1': Si['S1_conf'],
            'ST': Si['ST_conf']
        },
                              index=param_names)
        df_sobol.sort_values(by='ST', ascending=False, inplace=True)
        errors = errors.reindex(df_sobol.index)
        ax = df_sobol.plot(kind='bar',
                           y=['S1', 'ST'],
                           figsize=(12, 7),
                           yerr=errors,
                           capsize=4,
                           color=sns.color_palette("viridis", 2))
        ax.set_title(f'Sobol Indices for Output: {output_name}')
        ax.set_ylabel('Sensitivity Index')
        ax.set_xlabel('Parameter')
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')
        ax.grid(axis='y', linestyle='--', alpha=0.7)
        ax.axhline(0, color='black', linewidth=0.8)
        plt.tight_layout()
        safe_output_name = "".join(c for c in output_name
                                   if c.isalnum() or c in (' ', '_')).rstrip()
        filename = f"ENSEMBLE_PLOTS/sobol_indices_for_{safe_output_name.replace(' ', '_')}.png"
        plt.savefig(filename, dpi=150)
        filename = f"ENSEMBLE_PLOTS/sobol_indices_for_{safe_output_name.replace(' ', '_')}.pdf"
        plt.savefig(filename)
        print(
            f"Saved Sobol indices plot with confidence intervals: {filename}")
        plt.close()


def main():
    """Main script for sensitivity analysis post-processing."""

    csv_folder = 'CSV'

    samples_file = Path(os.path.join(csv_folder, 'samples.csv'))
    results_file = Path(os.path.join(csv_folder, 'results.csv'))
    config_file = Path(os.path.join(csv_folder, 'parameters.json'))

    samples = pd.read_csv(samples_file)
    results = pd.read_csv(results_file)
    parameters = json.loads(config_file.read_text())
    ordered, reason = complete_sobol_results(
        samples, results, parameters, completed_sample_ids(Path('ENSEMBLE_RUNS'))
    )
    if ordered is None:
        print(f"Sobol skipped. {reason}")

    LOG_TRANSFORM_THRESHOLD = 1000

    # 1. Load raw data
    X_raw, Y_raw, param_config = load_data(samples_file, results_file,
                                           config_file)

    # 2. Create transformed copies of the data for both plotting and analysis
    X_plot_transformed = X_raw.copy()
    Y_plot_transformed = Y_raw.copy()

    # 3. Identify and transform input variables for plotting
    log_scale_inputs = {
        p['name']
        for p in param_config
        if p.get('distribution') in ['log', 'powerlaw', 'trunclognorm']
    }
    print("\n--- Transforming Input Variables for Plotting ---")
    for col_name in X_raw.columns:
        if col_name in log_scale_inputs:
            new_name = f"{col_name} (log10)"
            X_plot_transformed[new_name] = np.log10(
                X_plot_transformed[col_name])
            X_plot_transformed = X_plot_transformed.drop(columns=[col_name])
            print(f"  - Input '{col_name}' transformed to '{new_name}'.")

    # 4. Identify and transform output variables for both plotting and analysis
    print("\n--- Transforming Output Variables for Plotting and Analysis ---")
    for col_name in Y_raw.columns:
        min_val, max_val = Y_raw[col_name].min(), Y_raw[col_name].max()
        if min_val > 0 and (max_val / min_val) > LOG_TRANSFORM_THRESHOLD:
            new_name = f"{col_name} (log10)"
            print(
                f"  - Output '{col_name}' spans > {LOG_TRANSFORM_THRESHOLD}x range. Transforming to '{new_name}'."
            )
            Y_plot_transformed[new_name] = np.log10(
                Y_plot_transformed[col_name])
            Y_plot_transformed = Y_plot_transformed.drop(columns=[col_name])
        else:
            if min_val <= 0:
                print(
                    f"  - Output '{col_name}' contains non-positive values. Keeping linear scale."
                )
            else:
                print(
                    f"  - Output '{col_name}' has a small dynamic range. Keeping linear scale."
                )

    # 5. Perform analyses
    # For plotting, use the fully transformed dataframes
    Path('ENSEMBLE_PLOTS').mkdir(exist_ok=True)
    plot_input_output_correlations(X_plot_transformed, Y_plot_transformed)

    # For Sobol, use the raw X (it handles its own transformation) and the transformed Y
    if ordered is not None:
        sobol_results, problem_def = perform_sobol_analysis(Y_plot_transformed.loc[ordered.index], param_config)
        plot_sobol_indices(sobol_results, problem_def)

    print("\nSensitivity analysis finished successfully.")


if __name__ == '__main__':
    main()
