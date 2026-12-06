#!/bin/bash
# Preprocessing workflow: Sample parameters and generate ensemble directories.
set -e # Exit immediately if a command exits with a non-zero status.
cd "$(dirname "$0")"

if [ -e ENSEMBLE_RUNS ] || [ -e CSV/samples.csv ]; then
    echo 'An existing ensemble or sample design is present. Back it up before generating a new design.' >&2
    exit 1
fi

./prepareRasters.sh

echo "--- STEP 1: SAMPLING PARAMETERS ---"
python3 SCRIPTS/sampling_script.py > log.sampling_script

echo -e "\n--- STEP 2: GENERATING ENSEMBLE DIRECTORIES ---"
python3 SCRIPTS/generate_ensemble.py > log.generate_ensemble

echo -e "\nPreprocessing complete. Ready to run simulations."
