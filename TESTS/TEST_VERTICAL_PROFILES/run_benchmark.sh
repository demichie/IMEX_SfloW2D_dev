#!/bin/sh
set -eu

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 SCIENTIFIC_EVIDENCE_DIRECTORY RESULTS_DIRECTORY" >&2
    exit 2
fi
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$test_dir/../.." && pwd)
evidence=$(CDPATH= cd -- "$1" && pwd)
mkdir -p "$2"
output=$(CDPATH= cd -- "$2" && pwd)
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
FC=${FC:-gfortran}
FCFLAGS=${FCFLAGS:--O2 -g}
FCFLAGS="$FCFLAGS -Werror=implicit-interface"
export FC FCFLAGS
netcdf_prefix=${NETCDF_PREFIX:-$(nf-config --prefix)}
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1
{
    uname -a
    if command -v lscpu >/dev/null 2>&1; then lscpu; fi
    "$FC" --version
    nf-config --all
    printf 'FCFLAGS=%s\nOPENMP_FCFLAGS=%s\nNETCDF_PREFIX=%s\n' \
        "$FCFLAGS" "${OPENMP_FCFLAGS:--fopenmp}" "$netcdf_prefix"
    git -C "$repo_dir" rev-parse HEAD || true
} > "$output/environment.txt" 2>&1

(cd "$repo_dir" && autoreconf -fi)
cd "$build_dir"
"$repo_dir/configure" --with-netcdf="$netcdf_prefix"
make -C src -j${PROFILE_BUILD_JOBS:-2} vertical_profile_generator vertical_profile_runtime_test
# Word splitting is intentional for the space-separated thread/class lists.
"${PROFILE_VALIDATION_PYTHON:-python3}" "$test_dir/benchmark_runtime.py" \
    "$build_dir/src/vertical_profile_runtime_test" "$build_dir/src/vertical_profile_generator" \
    "$evidence" "$output" --calls "${PROFILE_BENCHMARK_CALLS:-1000000}" \
    --repeats "${PROFILE_BENCHMARK_REPEATS:-3}" \
    --threads ${PROFILE_BENCHMARK_THREADS:-1 2 4 8} --classes ${PROFILE_BENCHMARK_CLASSES:-2 4 8}
