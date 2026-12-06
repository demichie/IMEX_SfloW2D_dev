#!/bin/bash
#SBATCH --job-name=vulcano_batch
#SBATCH -e batch-%j.err
#SBATCH -o batch-%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=72
#SBATCH -p SMALL
#SBATCH --time=12:00:00

set -e

usage() {
    echo "Usage: $0 [JOBS [THREADS [START [END]]]]"
    echo "Run up to JOBS members concurrently, with THREADS OpenMP threads each."
    echo "Defaults: 4 jobs, 8 threads, all prepared members. START and END are inclusive sample IDs."
}

if [ "${1:-}" = "--help" ]; then
    usage
    exit 0
fi
if [ "$#" -gt 4 ]; then
    usage >&2
    exit 2
fi

max_jobs=${1:-4}
threads=${2:-8}
first_id=${3:-0}
last_id=${4:-}
if ! [[ "$max_jobs" =~ ^[1-9][0-9]{0,5}$ && "$threads" =~ ^[1-9][0-9]{0,5}$ &&
        "$first_id" =~ ^[0-9]{1,9}$ && ( -z "$last_id" || "$last_id" =~ ^[0-9]{1,9}$ ) ]]; then
    usage >&2
    exit 2
fi
first_id=$((10#$first_id))
if [ -n "$last_id" ]; then
    last_id=$((10#$last_id))
    if [ "$first_id" -gt "$last_id" ]; then
        echo "START must be less than or equal to END." >&2
        exit 2
    fi
fi
if [ -n "${SLURM_CPUS_PER_TASK:-}" ] && (( max_jobs * threads > SLURM_CPUS_PER_TASK )); then
    echo "Requested $((max_jobs * threads)) CPUs but SLURM allocated $SLURM_CPUS_PER_TASK." >&2
    exit 2
fi

cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
if [ ! -f DEM/vulcano_sea0.asc ]; then
    echo "Missing DEM/vulcano_sea0.asc; extract DEM/vulcano_sea0.zip before running members." >&2
    exit 1
fi
export OMP_NUM_THREADS="$threads"
export OMP_DYNAMIC=FALSE

run_member() {
    local member_dir=$1 sample_id=$2 status=0 timing
    echo "==> Starting ${member_dir##*/} with $OMP_NUM_THREADS threads"
    { time -p (cd "$member_dir" && ./Allrun > launch.log 2>&1); } 2> "$member_dir/_TIMING.tmp" || status=$?
    if [ "$status" -ne 0 ]; then
        echo "==> Failed ${member_dir##*/} (exit $status). See $member_dir/launch.log and run.log." >&2
        return "$status"
    fi
    timing=$(awk '$1 == "real" {print $2}' "$member_dir/_TIMING.tmp")
    if ! [[ "$timing" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
        echo "==> Could not read timing for ${member_dir##*/}." >&2
        return 1
    fi
    echo "$sample_id,$timing" > "$member_dir/_TIMING.tmp"
    mv "$member_dir/_TIMING.tmp" "$member_dir/_TIMING"
    touch "$member_dir/_SUCCESS"
    echo "==> Completed ${member_dir##*/} in ${timing}s"
}

failed=0
active=()
reap_members() {
    local pid remaining=()
    for pid in "${active[@]}"; do
        if kill -0 "$pid" 2>/dev/null; then
            remaining+=("$pid")
        else
            wait "$pid" || failed=1
        fi
    done
    active=("${remaining[@]}")
}

echo "Running up to $max_jobs members concurrently with $threads OpenMP threads each."
matched=0
for member_dir in ENSEMBLE_RUNS/ensemble.*; do
    [ -d "$member_dir" ] || continue
    sample_id=${member_dir##*.}
    [[ "$sample_id" =~ ^[0-9]{1,9}$ ]] || continue
    sample_id=$((10#$sample_id))
    (( sample_id >= first_id )) || continue
    if [ -n "$last_id" ] && (( sample_id > last_id )); then
        continue
    fi
    matched=1
    if [ -f "$member_dir/_SUCCESS" ]; then
        echo "==> Skipping ${member_dir##*/} (already completed)"
        continue
    fi
    while (( ${#active[@]} >= max_jobs )); do
        reap_members
        if (( ${#active[@]} >= max_jobs )); then
            sleep 0.2
        fi
    done
    run_member "$member_dir" "$sample_id" &
    active+=("$!")
done

if [ "$matched" -eq 0 ]; then
    echo "No prepared members match the requested range." >&2
    exit 1
fi
for pid in "${active[@]}"; do
    wait "$pid" || failed=1
done

mkdir -p CSV
timing_csv=CSV/simulation_times.csv
timing_tmp=$(mktemp "${timing_csv}.XXXXXX")
{
    echo 'sample_id,execution_time_seconds'
    {
        if [ -f "$timing_csv" ]; then
            tail -n +2 "$timing_csv"
        fi
        for member_dir in ENSEMBLE_RUNS/ensemble.*; do
            if [ -f "$member_dir/_SUCCESS" ] && [ -f "$member_dir/_TIMING" ]; then
                cat "$member_dir/_TIMING"
            fi
        done
    } | awk -F, '{ rows[$1] = $0 } END { for (id in rows) print rows[id] }' | sort -t, -k1,1n
} > "$timing_tmp"
mv "$timing_tmp" "$timing_csv"

if [ "$failed" -ne 0 ]; then
    echo "One or more simulations failed." >&2
    exit 1
fi
echo "All selected simulations completed."
