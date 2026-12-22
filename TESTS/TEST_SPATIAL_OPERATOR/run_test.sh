#!/bin/sh
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$test_dir/../.." && pwd)
# A frozen-state eigenvalue audit accompanies the compiled spatial regressions.
PYTHONDONTWRITEBYTECODE=1 "${PYTHON:-python3}" "$test_dir/coupled_characteristic_audit.py"
build_dir=$(mktemp -d /tmp/imex-spatial-operator.XXXXXX)
if [ "${KEEP_TEST_WORKDIR:-0}" = 1 ]; then
    echo "Keeping test work directory: $build_dir"
else
    trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
fi
sources=$(awk '
    /^IMEX_SfloW2D_SOURCES =/ { in_sources=1; next }
    in_sources && /^[[:space:]]*$/ { exit }
    in_sources { gsub(/\\/, ""); if ($1 != "IMEX_SfloW2D.f90") print $1 }
' "$repo_dir/src/Makefile.am")
netcdf_fflags=$(nf-config --fflags)
netcdf_flibs=$(nf-config --flibs)
netcdf_clibs=$(nc-config --libs)
for profile in strict optimized; do
    mkdir "$build_dir/$profile"
    cd "$build_dir/$profile"
    case "$profile" in
        strict) flags='-O0 -g -fcheck=all' ;;
        optimized) flags='-Ofast -funroll-all-loops' ;;
    esac
    for source in $sources; do
        case "$source" in
            *.c)
                object=${source##*/}
                cc -c "$repo_dir/src/$source" -o "$object.o"
                ;;
            *)
                gfortran $flags -fopenmp -fbacktrace -ffpe-trap=invalid,zero,overflow \
                    -I"$repo_dir/src/state" -I"$repo_dir/src/physics/rheology_laws/common" \
                    $netcdf_fflags -c "$repo_dir/src/$source"
                ;;
        esac
    done
    gfortran -O0 -g -fcheck=all -fopenmp -fbacktrace -ffpe-trap=invalid,zero,overflow \
        $netcdf_fflags -c "$test_dir/test_spatial_operator.f90"
    gfortran $flags -fopenmp -fbacktrace -ffpe-trap=invalid,zero,overflow \
        ./*.o -llapack $netcdf_flibs $netcdf_clibs -o test_spatial_operator
    for threads in 1 4; do
        OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE ./test_spatial_operator column-boundary
    done
    PYTHONDONTWRITEBYTECODE=1 "${PYTHON:-python3}" "$test_dir/compare_reference.py" \
        "$build_dir/$profile/test_spatial_operator" "$profile"
    PYTHONDONTWRITEBYTECODE=1 python3 "$test_dir/check_cfl_axes.py" \
        "$build_dir/$profile/test_spatial_operator" "$profile"
done
