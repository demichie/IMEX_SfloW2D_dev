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
