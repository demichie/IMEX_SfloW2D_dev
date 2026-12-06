#!/bin/sh
set -eu

test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
repo_dir=$(CDPATH= cd -- "$test_dir/../.." && pwd)
build_dir=$(mktemp -d /tmp/imex-test-vertical-profiles.XXXXXX)
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
FC=${FC:-gfortran}
export FC

case "${PROFILE:-debug}" in
    optimized)
        FCFLAGS='-O2 -g'
        configure_profile=''
        ;;
    debug)
        FCFLAGS='-O0 -g -Wall -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow'
        configure_profile='--enable-strict-debug'
        ;;
    *)
        echo 'PROFILE must be optimized or debug' >&2
        exit 1
        ;;
esac
# Missing USE imports must fail at compilation, not at link time.
FCFLAGS="$FCFLAGS -Werror=implicit-interface"
export FCFLAGS
(cd "$repo_dir" && autoreconf -fi)
cd "$build_dir"
"$repo_dir/configure" --with-netcdf=/usr $configure_profile
make -C src -j2 vertical_profile_generator vertical_profile_runtime_test
test -x src/vertical_profile_generator
test ! -e src/IMEX_SfloW2D

# Use the same objects as the actual generator target, without its main program.
objects=$(awk '
    /^vertical_profile_generator_SOURCES =/ { inside=1; next }
    inside && /^[[:space:]]*$/ { exit }
    inside {
        if ($1 ~ /\.f90$/ && $1 != "vertical_profiles/table_generator.f90") {
            sub(/\.f90$/, ".o", $1)
            print $1
        }
    }
' "$repo_dir/src/Makefile.am")
test -n "$objects"
cd src
# Link the retained development kernel only into the local test executables.
objects="$objects vertical_profiles/cerminara/cerminara_profiles.o vertical_profiles/cerminara/cerminara_generator.o"
for test in test_profiles test_netcdf; do
    "$FC" $FCFLAGS -fopenmp $(nf-config --fflags) -I. \
        "$test_dir/$test.f90" $objects $(nf-config --flibs) -llapack -lblas -lm -o "$test"
done
./test_profiles

mkdir generated
cd generated
for family in uniform biagioli keim; do
    ../vertical_profile_generator "$test_dir/$family.nml" "$family.nc"
    ncdump -h "$family.nc" > "$family.header.txt"
done
for case in keim_h2o keim_co2 keim_ternary keim_constant; do
    ../vertical_profile_generator "$test_dir/$case.nml" "$case.nc"
    ncdump -h "$case.nc" > "$case.header.txt"
done
../test_netcdf "$test_dir/cerminara.nml"
rm -f rank3_writer.nc
../vertical_profile_runtime_test
"${PROFILE_VALIDATION_PYTHON:-python3}" "$test_dir/check_mixed_lookup.py" \
    keim_h2o.nc keim_co2.nc keim_ternary.nc keim_constant.nc

# Exercise the exact production configuration reader on real generated files.
printf '%s\n' '! no profile group' > profiles-absent.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_table_file=''" '/' > profiles-empty.nml
for family in uniform biagioli keim; do
    printf '%s\n' '&vertical_profiles_parameters' " profile_table_file='$family.nc'" '/' > "profiles-$family.nml"
done
printf '%s\n' '&vertical_profiles_parameters' " profile_table_file='keim_ternary.nc'" '/' > profiles-ternary.nml
printf '%s\n' '&vertical_profiles_parameters_l2' " profile_table_file='keim.nc'" '/' > profiles-mixed.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_table_file='cerminara.nc'" '/' > profiles-cerminara.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_model='cerminara'" '/' > profiles-cerminara-model.nml
printf '%s\n' '&vertical_profiles_parameters_l1' " profile_table_file='keim.nc'" '/' \
    '&vertical_profiles_parameters_l2' " profile_table_file='keim.nc'" '/' > profiles-both-gas.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_table_file='uniform.nc'" '/' \
    '&vertical_profiles_parameters' " profile_table_file='keim.nc'" '/' > profiles-duplicate.nml
printf '%s\n' '&vertical_profiles_parameters' " unknown_key='keim.nc'" '/' > profiles-malformed.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_table_file='missing.nc'" '/' > profiles-missing.nml
printf '%s\n' '&vertical_profiles_parameters' " profile_model='biagioli'" \
    ' profile_h_min=0.1, profile_h_max=10.0' '/' > profiles-analytic.nml
sed "s/profile_model='biagioli'/profile_model='biagioli', profile_table_file='biagioli.nc'/" \
    profiles-analytic.nml > profiles-analytic-conflict.nml
sed 's/profile_h_max=10.0/profile_h_max=0.15/' profiles-analytic.nml > profiles-analytic-domain.nml

check_config() {
    ../vertical_profile_runtime_test configuration "profiles-$1.nml" "$2"
}
reject_config() {
    if check_config "$1" "$2" > "config-$1-$2.log" 2>&1; then
        echo "Unexpected configuration acceptance: $1 / $2" >&2
        exit 1
    fi
    grep -q "$3" "config-$1-$2.log"
}

check_config absent absent
check_config empty empty
check_config uniform uniform
check_config biagioli lava
check_config analytic analytic
reject_config analytic gas 'analytic Biagioli requires single-layer pure lava'
reject_config analytic analytic_particles 'analytic Biagioli requires single-layer pure lava'
reject_config analytic analytic_bad_conductivity 'invalid analytic lava thermal properties'
reject_config analytic analytic_bad_ratio 'invalid analytic lava thermal thickness ratios'
reject_config analytic-conflict analytic 'analytic Biagioli cannot select a table file'
reject_config analytic-domain analytic 'invalid analytic profile domain'
reject_config cerminara gas 'Cerminara profiles are under development and cannot be activated'
reject_config cerminara extra_gas 'Cerminara profiles are under development and cannot be activated'
reject_config cerminara-model gas 'Cerminara profiles are under development and cannot be activated'
check_config keim gas
check_config ternary gas_ternary
reject_config ternary gas_ternary_bad_r 'incompatible settling gas constant'
reject_config ternary gas_ternary_bad_model 'incompatible settling viscosity model'
reject_config ternary gas 'incompatible settling gas count'
check_config mixed mixed
check_config both-gas both_gas
reject_config keim liquid 'air profile requires GAS_FLAG'
reject_config keim lava 'air profile requires GAS_FLAG'
reject_config cerminara liquid 'Cerminara profiles are under development and cannot be activated'
reject_config cerminara lava 'Cerminara profiles are under development and cannot be activated'
reject_config biagioli gas 'lava profile requires LAVA_FLAG'
reject_config biagioli liquid 'lava profile requires LAVA_FLAG'
reject_config keim extra_gas 'air profile does not support additional gases'
reject_config keim bad_density 'incompatible profile physical parameter'
reject_config keim bad_viscosity 'incompatible profile physical parameter'
reject_config biagioli bad_soil 'incompatible profile physical parameter'
reject_config keim bad_packing 'profile solid limit exceeds canonical packing limit'
reject_config mixed gas 'layer-qualified profiles require N_LAYERS=2'
reject_config keim wrong_two_layer 'two layers require layer-qualified profile namelists'
reject_config duplicate gas 'duplicate vertical profile namelist'
reject_config malformed gas 'invalid vertical profile namelist'
reject_config missing gas 'profile table NetCDF operation failed'

check_config uniform rheology_disabled
check_config keim rheology_keim
check_config mixed rheology_l2
check_config biagioli rheology_lava
reject_config keim rheology_disabled 'Keim profiles require active quadratic basal resistance'
reject_config keim rheology_wrong 'Keim profiles require active quadratic basal resistance'
reject_config keim rheology_cf 'Keim friction coefficient differs from layer rheology'
reject_config keim rheology_stochastic 'Keim profiles require a fixed friction coefficient'
reject_config mixed rheology_l2_cf 'Keim friction coefficient differs from layer rheology'
reject_config biagioli rheology_yield 'Biagioli profiles require active viscous lava rheology with zero yield stress'
reject_config cerminara rheology_cerminara 'Cerminara profiles are under development and cannot be activated'

echo 'PASS: accepted and rejected canonical per-layer profile configurations and rheology pairings'

for case in wrong_carrier wrong_basal wrong_parameter missing_parameter; do
    if ../vertical_profile_runtime_test "$case" > "runtime-$case.log" 2>&1; then
        echo "Unexpected runtime acceptance: $case" >&2
        exit 1
    fi
done
grep -q 'incompatible profile carrier' runtime-wrong_carrier.log
grep -q 'incompatible profile basal condition' runtime-wrong_basal.log
grep -q 'incompatible profile physical parameter' runtime-wrong_parameter.log
grep -q 'incomplete profile compatibility check' runtime-missing_parameter.log

# Exercise the reader's rejection of malformed files, not only caller errors.
"${PROFILE_VALIDATION_PYTHON:-python3}" - <<'PY'
import shutil
import numpy as np
from scipy.io import netcdf_file

for case in ("incomplete", "version", "axis", "units", "diffusivity", "missing-diffusivity"):
    path = "invalid-runtime-" + case + ".nc"
    shutil.copyfile("keim.nc", path)
    with netcdf_file(path, "a") as table:
        if case == "incomplete":
            table.validation_status = b"incomplete"
        elif case == "version":
            table.schema_version = np.int32(99)
        elif case == "axis":
            table.variables["temperature"][1] = table.variables["temperature"][0]
        elif case == "units":
            table.variables["temperature"].units = b"m"
        elif case == "diffusivity":
            table.sediment_diffusivity = b"published_shear_velocity"
        elif case == "missing-diffusivity":
            del table._attributes["sediment_diffusivity"]
PY
for case in incomplete version axis units diffusivity missing-diffusivity; do
    if ../vertical_profile_runtime_test invalid_file "invalid-runtime-$case.nc" > "runtime-file-$case.log" 2>&1; then
        echo "Unexpected acceptance of malformed runtime table: $case" >&2
        exit 1
    fi
    rm "invalid-runtime-$case.nc"
done
grep -q 'incomplete profile table' runtime-file-incomplete.log
grep -q 'unsupported profile schema version' runtime-file-version.log
grep -q 'nonmonotone profile axis' runtime-file-axis.log
grep -q 'invalid temperature units' runtime-file-units.log
grep -q 'Keim table requires corrected sediment diffusivity' runtime-file-diffusivity.log
grep -q 'Keim table requires corrected sediment diffusivity' runtime-file-missing-diffusivity.log

# The public generator must reject the suspended family before creating any file.
if ../vertical_profile_generator "$test_dir/cerminara.nml" disabled-cerminara.nc > disabled-cerminara.log 2>&1; then
    echo 'Unexpected Cerminara generator acceptance' >&2
    exit 1
fi
grep -q 'Cerminara profiles are under development and cannot be activated' disabled-cerminara.log
test ! -e disabled-cerminara.nc

# Preserve the original excessive-basal-concentration test in the internal kernel path.
mkdir invalid-cerminara
if (cd invalid-cerminara && ../../test_netcdf "$test_dir/invalid-domain.nml") > invalid-domain.log 2>&1; then
    echo 'Unexpected internal Cerminara domain acceptance' >&2
    exit 1
fi
grep -q 'Cerminara domain includes excessive basal concentration' invalid-domain.log
rm -rf invalid-cerminara
rm -f cerminara.nc

# Invalid domains and insufficient interpolation resolution must fail explicitly.
for case in invalid-resolution invalid-keim-resolution \
    invalid-adaptive-limit invalid-adaptive-axis invalid-adaptive-storage; do
    if ../vertical_profile_generator "$test_dir/$case.nml" "$case.nc" > "$case.log" 2>&1; then
        echo "Unexpected acceptance of $case" >&2
        exit 1
    fi
    cat "$case.log"
done
grep -q 'table resolution insufficient' invalid-resolution.log
grep -q 'table resolution insufficient' invalid-keim-resolution.log
grep -q 'adaptive refinement pass limit exceeded' invalid-adaptive-limit.log
grep -q 'adaptive axis node limit exceeded' invalid-adaptive-axis.log
grep -q 'adaptive tensor value limit exceeded' invalid-adaptive-storage.log
rm -f invalid-resolution.nc invalid-keim-resolution.nc \
    invalid-adaptive-limit.nc invalid-adaptive-axis.nc invalid-adaptive-storage.nc

# A physical key belongs only to its family group; no legacy flat input is accepted.
printf '%s\n' '&table' " family='biagioli', t_min=900.0" '/' > misplaced-parameter.nml
printf '%s\n' '&table' " family='biagioli'" '/' > missing-family-group.nml
printf '%s\n' '&table' " family='keim'" '/' '&keim_parameters' " n_solid=1" '/' > missing-particles.nml
for case in misplaced-parameter missing-family-group missing-particles; do
    if ../vertical_profile_generator "$case.nml" "$case.nc" > "$case.log" 2>&1; then
        echo "Unexpected acceptance of $case" >&2
        exit 1
    fi
    test ! -e "$case.nc"
done
grep -q 'invalid table namelist' misplaced-parameter.log
grep -q 'invalid biagioli_parameters namelist' missing-family-group.log
grep -q 'invalid particles namelist' missing-particles.log

# A thickness transition must fit inside the validated interval.
sed 's/h_max=500.0/h_max=0.0015/' "$test_dir/biagioli.nml" > invalid-thickness.nml
if ../vertical_profile_generator invalid-thickness.nml invalid-thickness.nc > invalid-thickness.log 2>&1; then
    echo 'Unexpected acceptance of invalid thickness domain' >&2
    exit 1
fi
grep -q 'invalid profile thickness domain' invalid-thickness.log
rm -f invalid-thickness.nc

if [ -n "${EVIDENCE_DIR:-}" ]; then
    mkdir -p "$EVIDENCE_DIR"
    cp ./*.nc ./*.header.txt ./*.log "$EVIDENCE_DIR/"
fi
# Exercise the published user-facing namelists, without writing into the source tree.
example_dir="$repo_dir/EXAMPLES/EXAMPLE_VERTICAL_PROFILES"
example_output="$PWD/example"
if [ -n "${EVIDENCE_DIR:-}" ]; then
    example_output="$EVIDENCE_DIR/example"
fi
mkdir -p "$example_output"
for family in uniform biagioli keim; do
    ../vertical_profile_generator "$example_dir/$family.nml" "$example_output/$family.nc"
    ncdump -h "$example_output/$family.nc" > "$example_output/$family.header.txt"
    grep -q ':validation_status = "reference_sampled"' "$example_output/$family.header.txt"
    grep -q ":family = \"$family\"" "$example_output/$family.header.txt"
done
echo 'PASS: standalone vertical-profile example inputs'

validation_output="$PWD/offgrid"
if [ -n "${EVIDENCE_DIR:-}" ]; then
    validation_output="$EVIDENCE_DIR/offgrid"
fi
"${PROFILE_VALIDATION_PYTHON:-python3}" "$test_dir/validate_offgrid.py" \
    ../vertical_profile_generator "$test_dir" "$validation_output"
../vertical_profile_runtime_test full_range "$validation_output/keim_full_range_0.nc"
"${PROFILE_VALIDATION_PYTHON:-python3}" "$test_dir/validate_inverse.py" \
    ../vertical_profile_runtime_test "$validation_output"
echo 'PASS: all vertical-profile generator, REAL/COMPLEX runtime and configuration regressions'
