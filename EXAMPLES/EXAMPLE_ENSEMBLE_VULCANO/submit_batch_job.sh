#!/bin/bash

set -e
if [ "$#" -lt 2 ] || [ "$#" -gt 4 ]; then
    echo "Usage: $0 START END [JOBS [THREADS]]" >&2
    exit 2
fi

first_id=$1
last_id=$2
jobs=${3:-9}
threads=${4:-8}
if ! [[ "$first_id" =~ ^[0-9]{1,9}$ && "$last_id" =~ ^[0-9]{1,9}$ &&
        "$jobs" =~ ^[1-9][0-9]{0,5}$ && "$threads" =~ ^[1-9][0-9]{0,5}$ ]] ||
        (( 10#$first_id > 10#$last_id )); then
    echo "Use an increasing range and positive JOBS and THREADS counts." >&2
    exit 2
fi
cd "$(dirname "$0")"
sbatch --cpus-per-task="$((jobs * threads))" SCRIPTS/run_simulations_parallel.sh "$jobs" "$threads" "$first_id" "$last_id"
