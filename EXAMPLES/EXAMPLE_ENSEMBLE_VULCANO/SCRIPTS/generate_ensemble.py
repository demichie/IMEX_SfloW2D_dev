import pandas as pd
import numpy as np
from pathlib import Path
import shutil
import sys

# --- PATH DEFINITIONS ---
PROJECT_ROOT = Path(__file__).resolve().parent.parent
SAMPLES_FILE = PROJECT_ROOT / 'CSV' / 'samples.csv'
TEMPLATE_DIR = PROJECT_ROOT / 'templatedir'

# --- NUOVA DEFINIZIONE ---
# Define the parent directory for all individual simulation runs
ENSEMBLE_PARENT_DIR = PROJECT_ROOT / 'ENSEMBLE_RUNS'


def replace_placeholders_in_directory(working_dir: Path, row_data: pd.Series):
    """Recursively finds files, replaces placeholders, and reports unused parameters.

    This function walks through the directory tree, replacing placeholders
    (e.g., 'ENSEMBLE_Volume') with values from the provided data row. It logs
    all successful replacements. After processing all files, it prints a
    warning if any parameters from the data row were not found in any file.

    Args:
        working_dir (Path):
            The path to the target directory whose files will be processed.
        row_data (pd.Series):
            A Pandas Series representing one row of the samples.csv. The index
            contains parameter names and values are the sample values.

    Returns:
        None. Files are modified in place and results are printed to the console.
    """
    print(f"  Processing directory: {working_dir.relative_to(PROJECT_ROOT)}")

    # A set to keep track of all parameters that are successfully found and replaced.
    found_parameters = set()

    # First pass: iterate through files to perform replacements
    for path in working_dir.rglob('*'):
        # --- MODIFICA INIZIO ---
        # Salta i link simbolici per evitare di modificarli o di processarli.
        # is_file() può restituire True per un symlink che punta a un file,
        # quindi questo controllo è necessario e va fatto prima.
        if path.is_symlink():
            continue
        # --- MODIFICA FINE ---

        if path.is_file():
            try:
                content = path.read_text(encoding='utf-8')
                replacements_made_in_file = []

                for param_name, value in row_data.items():
                    placeholder = f"ENSEMBLE_{param_name}"

                    if placeholder in content:

                        str_value = ""
                        # Check if the value is numeric
                        if isinstance(value, (int, float, np.number)):
                            # Check if it's a float that can be cleanly represented as an integer
                            if isinstance(value, (float, np.floating)) and value.is_integer():
                                str_value = str(int(value))
                            else:
                                str_value = str(value)
                        else:
                            # For non-numeric types (like strings), just convert to string
                            str_value = str(value)

                        content = content.replace(placeholder, str_value)
                        replacements_made_in_file.append(
                            f"Replaced '{placeholder}' with '{str(value)}'")
                        # Add the used parameter to our tracking set
                        found_parameters.add(param_name)

                if replacements_made_in_file:
                    # Use relative_to for cleaner output paths
                    print(f"    -> In file '{path.relative_to(working_dir)}':")
                    for replacement_log in replacements_made_in_file:
                        print(f"         - {replacement_log}")
                    path.write_text(content, encoding='utf-8')

            except UnicodeDecodeError:
                # Salta silenziosamente i file binari che non possono essere decodificati
                # come testo. Questa è la gestione per i file binari.
                continue
            except Exception as e:
                print(
                    f"    -> An unexpected error occurred with file {path}: {e}"
                )

    # Second pass (after all files are processed) to check for unused parameters.
    all_parameters = set(row_data.index)
    unused_parameters = all_parameters - found_parameters

    if unused_parameters:
        print(
            f"  Warning: The following parameters were defined in the CSV but not found in any template files:"
        )
        # Sort for consistent output order
        for param in sorted(list(unused_parameters)):
            print(f"    - {param}")


def main():
    """Main script to generate an ensemble of simulation directories.

    This script performs the following steps:
    1. Reads the `samples.csv` file from the `CSV/` directory.
    2. For each row (each set of parameters) in the CSV:
        a. Creates a new uniquely named directory (e.g., 'ensemble.00000') in the project root.
        b. Checks for existence and stops to prevent accidental data loss.
        c. Copies the entire contents of `templatedir/` into the new directory.
        d. Scans all files within the new directory, replaces placeholder
           strings, and reports unused parameters.
    """
    # --- Pre-run Checks ---
    if not SAMPLES_FILE.is_file():
        print(
            f"Error: Input file '{SAMPLES_FILE.relative_to(PROJECT_ROOT)}' not found. Please run the sampling script first."
        )
        sys.exit(1)

    if not TEMPLATE_DIR.is_dir():
        print(
            f"Error: Template directory '{TEMPLATE_DIR.relative_to(PROJECT_ROOT)}' not found. Please create it."
        )
        sys.exit(1)

    # --- Load Data ---
    df = pd.read_csv(SAMPLES_FILE)
    print(
        f"Loaded {len(df)} samples from '{SAMPLES_FILE.relative_to(PROJECT_ROOT)}'.\n"
    )

    # --- Check for 'sample_id' column ---
    if 'sample_id' not in df.columns:
        print(
            f"Error: The required 'sample_id' column was not found in '{SAMPLES_FILE.relative_to(PROJECT_ROOT)}'."
        )
        print(
            "Please re-run the sampling script to include this identifier column."
        )
        sys.exit(1)

    # Create the main ensemble directory if it doesn't exist
    ENSEMBLE_PARENT_DIR.mkdir(exist_ok=True)

    # --- Main Loop ---
    # Using the robust approach of iterating with sample_id from the CSV
    for _, row in df.iterrows():
        sample_id = int(row['sample_id'])
        working_dir_name = f"ensemble.{sample_id:05d}"
        # The new ensemble directories will be created in the project root
        working_dir = ENSEMBLE_PARENT_DIR / working_dir_name

        print(
            f"Preparing ensemble member {sample_id}: {working_dir.relative_to(PROJECT_ROOT)}"
        )

        # --- Safe Directory Handling ---
        if working_dir.exists():
            print(f"\nError: Directory '{working_dir_name}' already exists.")
            print(
                "Please remove or back up the existing ensemble directories before running again."
            )
            sys.exit(1)

        shutil.copytree(TEMPLATE_DIR, working_dir, symlinks=True)

        # Drop the ID column before passing parameters for replacement
        params_to_replace = row.drop('sample_id')

        # --- Placeholder Replacement ---
        replace_placeholders_in_directory(working_dir, params_to_replace)
        print("-" * 20)

    print("\nScript finished successfully.")


if __name__ == '__main__':
    main()
