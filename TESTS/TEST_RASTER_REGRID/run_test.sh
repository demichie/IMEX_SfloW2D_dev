#!/bin/sh
set -eu

test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$test_dir/../.." && pwd)
build_dir=$(mktemp -d /tmp/imex-raster-regrid.XXXXXX)
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
for profile in strict optimized; do
    mkdir "$build_dir/$profile"
    cd "$build_dir/$profile"
    case "$profile" in
        strict) flags='-O0 -g -fcheck=all' ;;
        optimized) flags='-Ofast -funroll-all-loops' ;;
    esac
    gfortran $flags -fopenmp -fbacktrace -ffpe-trap=invalid,zero,overflow -c \
        "$repo_dir/src/core/parameters_2d.f90" \
        "$repo_dir/src/physics/mass_exchange/mass_exchange_parameters_2d.f90" \
        "$repo_dir/src/geometry/geometry_2d.f90" \
        "$test_dir/test_raster_regrid.f90"
    gfortran $flags -fopenmp -fbacktrace -ffpe-trap=invalid,zero,overflow \
        parameters_2d.o mass_exchange_parameters_2d.o geometry_2d.o test_raster_regrid.o \
        -llapack -o test_raster_regrid
    ./test_raster_regrid
done
