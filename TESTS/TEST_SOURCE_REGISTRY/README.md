# Source registry and cell-local physical configuration

Run the registry tests from the repository root with GNU Fortran and NetCDF-Fortran:

```sh
SOURCE_REGISTRY_TEST_WORK_DIR="$PWD/build-local/source-registry" sh TESTS/TEST_SOURCE_REGISTRY/run_test.sh
```

The runner checks the canonical physical source catalog, layer-local source
activation, METHOD/GROUP validation, equation partitions and unsupported
physical treatments in strict and optimized builds. The logs and compiled
objects are retained under `SOURCE_REGISTRY_TEST_WORK_DIR` (or a temporary
directory).

`source_catalog_2d` declares the supported physical sources and interfaces.
`source_configuration_2d` builds the configured Lie groups and equation
partitions. The simulation owns the resulting `source_registry_type`.
The lava Newton regression checks conservative-coordinate solves and
complex-step consistency against independent reference cases.
The gas transport regression checks Sutherland and IAPWS reference points,
Wilke ternary viscosity, pure-component limits, mass-scale and permutation
invariance, REAL/COMPLEX temperature and trace-species derivatives,
constant viscosity, terminal drag balance, basal and interlayer settling,
and wet/dry Rouse filtering using the configured local viscosity.
The terminal-speed tangent is exercised on 5,904 states with and without
collective drag, using centered finite differences and an independent
complex force-balance residual on both Reynolds-number branches.

## Optional gas transport sensitivity sweep

Enable the offline study with the same production compilation and link
closure in both profiles:

```sh
GAS_TRANSPORT_SWEEP=1 SOURCE_REGISTRY_TEST_WORK_DIR="$PWD/build-local/gas-sweep" \
    sh TESTS/TEST_SOURCE_REGISTRY/run_test.sh
```

Use a new work directory. Each profile writes `gas-transport-sweep.csv`
with 381,546 rows. Columns are temperature [K], water and CO2 gas-phase
mass fractions, diameter [m], solid/carrier density [kg/m3], dynamic
viscosity [Pa s], kinematic viscosity [m2/s], and four terminal speeds
[m/s]: full mixture (`ws`), air reference (`wa`), density-only change
(`wr`), dynamic-viscosity-only change (`wm`), particle Reynolds number
and relative drag-force residual. The latter is evaluated independently
from the solver's root-finding loop. The study is opt-in, not a new
routine CI gate. The mathematical grid includes supersaturated gas
compositions and very fine particles; those rows are not physically
validated cases. See the [verification record](../../docs/VERIFICATION_AND_VALIDATION.md).

The gas-transport unit test also checks the analytic density and viscosity
enclosures over 16,500 gas states and the resulting terminal-speed bounds
over 82,500 particle states per compiler profile, including constant
viscosity. This does not activate the mixed-gas Keim runtime.

## Optional Keim settling lookup benchmark

Compare the existing direct transport/settling kernels with a test-only
candidate lookup on a packed triangular gas-composition mesh and a
temperature axis:

```sh
GAS_TRANSPORT_LOOKUP_BENCHMARK=1 \
SOURCE_REGISTRY_TEST_WORK_DIR="$PWD/build-local/settling-lookup" \
    sh TESTS/TEST_SOURCE_REGISTRY/run_test.sh
```

Use a new work directory. Each build profile writes
`settling-lookup-benchmark.csv` with 164 records (four serial build rows
and 160 measured rows). The driver includes 32,768 deterministic off-grid
ternary gas states, two particle classes, four resolutions, and a
separate 4,096-state conservative inversion workload. The latter uses
the existing generic Gauss--Seidel/Aitken inverse and moment assembly
with a common reduced Keim moment grid generated offline. Both routes
start from identical direct-map targets and uniform momentum seeds.
The shared reduced grid is a benchmark fixture, not a production NetCDF
table or a certification of the basal domain. The driver accepts only
a restricted dilute test region and measures direct-map residuals at
the recovered primitives.

Five timed repetitions follow a warm-up, with alternating path order;
one and four OpenMP threads are requested and actual team sizes recorded.
Each repetition contains four sweeps of the corresponding sample set.
Table creation, derivative checks, reference targets, serial preflight
and output are excluded from evaluation timings. Each timed result and
inverse work count is checked against its serial counterpart. The
derivative and value paths may differ by a few floating-point ulps
under optimization, which is checked separately. Memory refers only
to the packed terminal-speed table, not a prospective upper envelope,
axes, file metadata or the common moment grid. Error columns include
maximum and RMS speed errors, dimensionless slope errors normalized
by speed (temperature slope additionally multiplied by T), maximum
recovered primitive error and direct-map residual. Timing rows include
call and inverse map-evaluation counts.

The benchmark is optional and does not change the production solver,
the enabled Keim domain or the NetCDF schema. See the
[verification record](../../docs/VERIFICATION_AND_VALIDATION.md) for
the extracted-kernel measurements and their limitations.

## Paired interlayer sources

The same runner builds and executes `test_interlayer_mass_exchange`,
`test_interlayer_lie_transaction`, and `test_interlayer_momentum_exchange`
with strict and optimized profiles.

The cell-local mass-exchange test covers the four layer-presence cases,
two simultaneous gross solid streams, both carrier modes, distinct
settling/elutriation limit factors, independent upward-carrier limiting
in `ALLOW_CONCENTRATED`, and different donor/recipient carrier densities.
It checks both final packing constraints, per-class donor caps,
antisymmetric mass, momentum and thermal energy, and additional gas
species transport. The joint-selection regression additionally checks
max-min retention at an almost coincident packing boundary, unequal
solid rates in both density-contrast directions, and a restricted gross
carrier cap for both parcel modes over 32 orders of inventory magnitude.

The transaction test exercises the actual Lie-group entry point with
group-zero snapshots and later-group candidates, verifies atomic rejection,
then applies analytic Chezy drag to the accepted mass-exchange candidates.
It also checks that optional Darcy and OU conservative components remain
local to their respective layers. Integrated spatial and OpenMP coverage
is separate from these cell-local tests.

See [Verification and validation](../../docs/VERIFICATION_AND_VALIDATION.md)
for the current scientific coverage and its limits.
