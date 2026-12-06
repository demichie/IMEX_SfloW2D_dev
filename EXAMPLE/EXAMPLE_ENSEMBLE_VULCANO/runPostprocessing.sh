#!/bin/bash
# Postprocessing workflow: Collect results and perform analysis.
set -e
cd "$(dirname "$0")"

# --- SCRIPT LOGIC ---

run_sensitivity_analysis() {
    echo -e "\n--- COLLECTING SCALAR RESULTS ---"
    python3 SCRIPTS/collect_results.py > log.collect_results        
    echo -e "\n--- RUNNING SENSITIVITY ANALYSIS ---"
    python3 SCRIPTS/sensitivity_analysis.py > log.sensitivity_analysis
}

run_map_analysis() {
    echo -e "\n--- RUNNING SPATIAL MAP ANALYSIS ---"
    python3 SCRIPTS/process_maps.py  > log.process_maps
}

# --- MAIN EXECUTION ---

# Check if a choice was passed as a command-line argument.
if [ -n "${1:-}" ]; then
    # Use the first argument as the choice.
    choice=$1
    echo -e "\nAnalysis choice '$choice' provided via command line."
else
    # If no argument is provided, show the interactive menu.
    echo -e "\nPostprocessing Menu:"
    echo "--------------------"
    echo "Select the analysis to perform:"
    echo "  1) Sensitivity Analysis (for scalar CSV results)"
    echo "  2) Spatial Map Analysis (for raster .asc results)"
    echo "  3) Both"
    read -p "Enter your choice [1, 2, or 3]: " choice
fi

# Process the choice.
case $choice in
    1)
        run_sensitivity_analysis
        ;;
    2)
        run_map_analysis
        ;;
    3)
        run_sensitivity_analysis
        run_map_analysis
        ;;
    *)
        echo "Invalid choice: '$choice'. Please provide 1, 2, or 3."
        exit 1
        ;;
esac

echo -e "\nPostprocessing complete."
