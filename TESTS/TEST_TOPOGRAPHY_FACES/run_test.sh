#!/bin/sh
set -eu

test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$test_dir/../.." && pwd)
build_dir=$(mktemp -d /tmp/imex-topography-faces.XXXXXX)
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM

cd "$build_dir"

for profile in strict optimized; do
    case "$profile" in
        strict) flags='-O0 -g -fcheck=all -fbacktrace' ;;
        optimized) flags='-Ofast -funroll-all-loops' ;;
    esac
    echo "Testing topography faces ($profile)"
    gfortran $flags -fopenmp -c \
        "$repo_dir/src/core/parameters_2d.f90" \
        "$repo_dir/src/physics/mass_exchange/mass_exchange_parameters_2d.f90" \
        "$repo_dir/src/geometry/geometry_2d.f90" \
        "$test_dir/test_topography_faces.f90"

    gfortran $flags -fopenmp \
        parameters_2d.o mass_exchange_parameters_2d.o geometry_2d.o test_topography_faces.o \
        -llapack -o test_topography_faces

    OMP_NUM_THREADS=1 ./test_topography_faces
    OMP_NUM_THREADS=4 ./test_topography_faces
done
