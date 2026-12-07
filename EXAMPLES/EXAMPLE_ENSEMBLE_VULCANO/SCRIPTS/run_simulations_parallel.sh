#!/bin/bash
#SBATCH --job-name=vulcano_batch
#SBATCH -e batch-%j.err
#SBATCH -o batch-%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=72
#SBATCH -p SMALL
#SBATCH --time=12:00:00
set -eo pipefail
# Bash 4.2 treats empty arrays as unset under nounset.
usage() { echo "Usage: $0 [JOBS [THREADS [START [END]]]]"; }
if [[ ${1:-} == --help ]]; then usage; exit 0; fi
max_jobs=${1:-4}; threads=${2:-8}; first_id=${3:-0}; last_id=${4:-}
if [[ $# -gt 4 || ! $max_jobs =~ ^[1-9][0-9]{0,5}$ || ! $threads =~ ^[1-9][0-9]{0,5}$ || ! $first_id =~ ^[0-9]{1,9}$ || ( -n $last_id && ! $last_id =~ ^[0-9]{1,9}$ ) ]]; then usage >&2; exit 2; fi
first_id=$((10#$first_id)); if [[ -n $last_id ]]; then last_id=$((10#$last_id)); (( first_id <= last_id )) || exit 2; fi
if [[ -n ${SLURM_CPUS_PER_TASK:-} ]] && (( max_jobs * threads > SLURM_CPUS_PER_TASK )); then echo 'Insufficient allocated CPUs' >&2; exit 2; fi
if (( BASH_VERSINFO[0] < 4 || (BASH_VERSINFO[0] == 4 && BASH_VERSINFO[1] < 2) )); then echo 'Bash 4.2 or newer required' >&2; exit 2; fi
cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"
# Serialize launchers for this ensemble, including local invocations.
exec 9>.ensemble-launch.lock
flock -n 9 || { echo 'Another launcher holds the ensemble lock' >&2; exit 1; }
./prepareRasters.sh
export OMP_NUM_THREADS="$threads" OMP_DYNAMIC=FALSE OMP_PLACES=cores OMP_PROC_BIND=close
# Use the actual inherited affinity, not assumed CPU numbering.
command -v taskset >/dev/null || { echo 'taskset required' >&2; exit 2; }
allowed=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/self/status)
cpus=(); IFS=, read -ra ranges <<< "$allowed"
# Select one logical CPU per physical core, using Linux topology.
declare -A seen_core=()
for range in "${ranges[@]}"; do
    lo=${range%-*}; hi=${range#*-}
    for (( cpu=lo; cpu<=hi; cpu++ )); do
        topo=/sys/devices/system/cpu/cpu${cpu}/topology
        key=$(cat "$topo/physical_package_id"):$(cat "$topo/core_id")
        if [[ -z ${seen_core[$key]:-} ]]; then
            seen_core[$key]=1; cpus+=("$cpu")
        fi
    done
done
if (( ${#cpus[@]} < max_jobs * threads )); then
    echo "Need $((max_jobs * threads)) distinct physical cores; found ${#cpus[@]} in affinity $allowed" >&2
    exit 2
fi
# Refuse an apparently unrestricted mask larger than the SLURM allocation.
if [[ -n ${SLURM_CPUS_PER_TASK:-} ]] && (( ${#cpus[@]} > SLURM_CPUS_PER_TASK )); then
    echo 'Inherited affinity exceeds SLURM allocation; cannot safely select cores' >&2; exit 2
fi
slot_cpus=(); slot_pid=()
for (( slot=0; slot<max_jobs; slot++ )); do
    mask=$(IFS=,; echo "${cpus[*]:slot*threads:threads}")
    slot_cpus+=("$mask"); slot_pid+=("")
    echo "CPU slot $slot: $mask"
done
run_member() {
    local member_dir=$1 sample_id=$2 status=0 timing backup mask=$3
    cd "$member_dir" || return 1
    if [[ -e OUTPUT/Vulcano_11 || -L OUTPUT/Vulcano_11 ]]; then
        backup=$(mktemp -d ./retry-backup.XXXXXXXX) || return 1
        mv OUTPUT/Vulcano_11 "$backup/" || return 1
        for f in launch.log run.log output.csv _TIMING _TIMING.tmp _FAILED _RUNNING; do
            if [[ -e $f ]]; then mv "$f" "$backup/" || return 1; fi
        done
        echo "==> Archived $member_dir in $backup"
    fi
    rm -f _FAILED
    printf 'job=%s started=%s\n' "${SLURM_JOB_ID:-local}" "$(date -Is)" > _RUNNING
    echo "==> Starting ${member_dir##*/} with $threads threads"
    { time -p taskset -c "$mask" ./Allrun > launch.log 2>&1; } 2> _TIMING.tmp || status=$?
    timing=$(awk '$1 == "real" {print $2}' _TIMING.tmp)
    if (( status != 0 )) || [[ ! $timing =~ ^[0-9]+([.][0-9]+)?$ ]]; then
        printf 'exit=%s\n' "$status" > _FAILED; rm -f _RUNNING
        echo "==> Failed $member_dir; see launch.log" >&2; return 1
    fi
    printf '%s,%s\n' "$sample_id" "$timing" > _TIMING.tmp
    mv _TIMING.tmp _TIMING; touch _SUCCESS; rm -f _RUNNING
    echo "==> Completed ${member_dir##*/} in ${timing}s"
}
update_csv() {
    local tmp d
    mkdir -p CSV
    tmp=$(mktemp CSV/simulation_times.csv.XXXXXX)
    { echo 'sample_id,execution_time_seconds'; { for d in ENSEMBLE_RUNS/ensemble.*; do
        if [[ -f $d/_SUCCESS && -f $d/_TIMING ]]; then cat "$d/_TIMING"; fi
    done; } | sort -t, -k1,1n; } > "$tmp"
    mv "$tmp" CSV/simulation_times.csv
}
selected=(); pending=(); done_count=0; failed=0; finished=0
for d in ENSEMBLE_RUNS/ensemble.*; do
    [[ -d $d ]] || continue
    id=${d##*.}; [[ $id =~ ^[0-9]{1,9}$ ]] || continue; id=$((10#$id))
    (( id >= first_id )) || continue
    if [[ -n $last_id ]] && (( id > last_id )); then continue; fi
    selected+=("$d")
    if [[ -f $d/_SUCCESS ]]; then done_count=$((done_count+1)); else pending+=("$d"); fi
done
(( ${#selected[@]} > 0 )) || { echo 'No prepared members match range' >&2; exit 1; }
total=${#selected[@]}; start=$SECONDS; next=0
declare -A active=()
progress() {
    local elapsed=$((SECONDS-start)) eta=unknown
    if (( finished > 0 )); then eta="$((elapsed * (${#pending[@]}-finished) / finished))s"; fi
    printf 'Progress: %d/%d successful; %d running; %d queued; %d failed; elapsed=%ss; ETA=%s\n' "$done_count" "$total" "${#active[@]}" "$((${#pending[@]}-next))" "$failed" "$elapsed" "$eta"
}
update_csv
while (( next < ${#pending[@]} || ${#active[@]} > 0 )); do
    while (( next < ${#pending[@]} && ${#active[@]} < max_jobs )); do
        d=${pending[next]}; id=${d##*.}; id=$((10#$id))
        for (( slot=0; slot<max_jobs; slot++ )); do
            [[ -z ${slot_pid[slot]} ]] && break
        done
        run_member "$d" "$id" "${slot_cpus[slot]}" &
        pid=$!; active[$pid]=$slot; slot_pid[slot]=$pid
        next=$((next+1))
    done
    if (( ${#active[@]} > 0 )); then
        reaped=0
        for pid in "${!active[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then continue; fi
            if wait "$pid"; then status=0; else status=$?; fi
            slot=${active[$pid]}; slot_pid[slot]=''
            unset 'active[$pid]'
            finished=$((finished+1))
            if (( status == 0 )); then done_count=$((done_count+1)); else failed=$((failed+1)); fi
            reaped=1
        done
        if (( reaped )); then update_csv; progress; else sleep 0.2; fi
    fi
done
progress
(( failed == 0 )) || exit 1
echo 'All selected simulations completed.'
