# Offline vertical-profile generator

The generator is an explicit standalone build target, not part of the default
IMEX executable. It writes compact NetCDF reference tables for uniform,
Keim, Cerminara and Biagioli profiles. These tables are not yet enabled in
the simulation. See [the roadmap](../../docs/VERTICAL_PROFILES_ROADMAP.md)
for the remaining scientific and runtime acceptance gates.

## Profile formulations

- [Keim and de' Michieli Vitturi](keim/README.md): logarithmic velocity and
  class-dependent exponential solid volume fractions.
- [Cerminara, Brosch and Lube](cerminara/README.md): power-Gaussian velocity
  and generalized exponential solid mass fraction.
- [Biagioli et al.](biagioli/README.md): parabolic velocity and basal
  thermal boundary layer.

Each family document describes the equations, normalizations, physical
parameters, boundary values, tabulated moments and applicability.
The uniform reference is defined by the common contract below and
requires no separate physical kernel.

## Build and run

In a clean checkout with gfortran, Autotools and NetCDF Fortran installed:

```sh
autoreconf -fi
FCFLAGS="-O2" ./configure --with-netcdf=/usr
make -C src -j2 vertical_profile_generator
src/vertical_profile_generator TESTS/TEST_VERTICAL_PROFILES/keim.nml keim.nc
ncdump -h keim.nc
```

Use a NetCDF installation path appropriate to your system. For strict debug
compilation use the existing configure option `--enable-strict-debug`.
Use ordinary optimization rather than fast-math for the finite-value checks.
The program expects an input namelist followed by a new output file name;
it refuses to overwrite an existing file.

The examples in `TESTS/TEST_VERTICAL_PROFILES` are numerical regression
fixtures, not calibrated field configurations. Start from the relevant
fixture and choose physically justified ranges and closure parameters.
Axis ranges are inclusive, and sample counts must be at least two for
each variable axis. Ranges and material data use SI units.

| Family | Required inputs | Independent datasets |
| --- | --- | --- |
| uniform | family | Scalars |
| biagioli | temperature range; soil temperature, relative thermal thicknesses and conductivities | Scalars and temperature |
| cerminara | total integrated solid mass-fraction and density-contrast ranges; prescribed shapes; local dilute-volume limit | Scalars and (total solid mass fraction, density contrast) |
| keim | thickness, speed and temperature ranges; air properties, friction, roughness, diffusivity and particle catalog; local dilute-volume limit | Scalars, thickness, and (thickness, speed, temperature) per class |

The Keim fixture shows the separate `particles` group, allocated from
`n_solid`. The current reference closure uses air, no collective drag,
and either the existing constant kinematic viscosity or its Sutherland
law. The latter and terminal settling are shared with the existing
deposition module. The thin velocity profile is renormalized while the
diffusivity uses the published shear-velocity expression. Reference
equivalence with the original Keim implementation remains to be verified.
No time-step or deposition-rate limiting is involved in the generator.

The Cerminara implementation uses the velocity and mass-fraction shapes
of equations (1) and (3), with the prescribed truncation
`h = (1 + chi) * zu`, constant temperature and uniform relative
grain-size and carrier-gas composition. The prescribed-shape adaptation
is not a universal state-dependent closure. Biagioli uses the published
parabolic speed and thermal-interface profile, not new cooling sources.

## Common NetCDF reference contract

The schema identifier is `imex_vertical_volume_moments`, version 1.
Coordinate variables identify each dataset's own independent axes. A
dimensionless moment variable carries a `provides` attribute listing the
canonical fields it supplies. A scalar or an array may supply several
identical fields without duplicating data. The `solid_layout` attribute
is `shared` for one normalized dataset applicable to all solid classes,
or `per_class` for class-indexed keys with a one-based numeric suffix.
The family name is provenance, not a runtime dispatch key.

For these closures the individual material densities are constant along
a given vertical column (not necessarily constant across cells).
Consequently normalized solid volume moments equal normalized solid
partial-mass moments. Let the angle brackets denote unweighted depth
averaging, `f` the normalized speed, and `theta = T/Tmean`.

| Canonical key | Meaning |
| --- | --- |
| bulk_f1, bulk_f2 | <f>, <f^2> |
| bulk_t, bulk_ft | <theta>, <f theta> |
| solid_f1, solid_f2 | <alpha_i f>/<alpha_i>, <alpha_i f^2>/<alpha_i> |
| solid_t, solid_ft | <alpha_i theta>/<alpha_i>, <alpha_i f theta>/<alpha_i> |
| f_bottom, f_top | One-sided normalized speed |
| temperature_bottom, temperature_top | One-sided temperature divided by the mean |
| solid_bottom_factor, solid_top_factor | One-sided solid volume fraction divided by its mean |

Using the canonical integrated mass fractions X and constant material
densities rho, the common identities are

```text
rho_m = 1 / sum(X_j/rho_j)
alpha_mean_j = rho_m * X_j/rho_j
<alpha_carrier * a> = <a> - sum_i(alpha_mean_i * normalized_solid_moment_i(a))
alpha_i(boundary) = alpha_mean_i * solid_boundary_factor_i
```

for the four fields a = f, f^2, theta, f theta. The residual carrier is
derived by closure, not independently interpolated. The mean density
identity is exact under this constant-material-density assumption only.
`table_moments.f90` assembles mass, momentum magnitude, sensible energy
and constituent inventories and advective fluxes. The boundary function
returns local **volume fractions**, with closure on the remaining carrier.
A zero constituent inventory contributes zero; no division by its mass
is required. For the Cerminara reduced coordinate, use
`b = 1 - rho_carrier * sum_i(X_i/X_s/rho_i)` when the total solid
fraction is nonzero. No solid query or undefined class ratio is necessary
in a solid-free state.

For a carrier with several gas constituents of constant relative
composition, aggregation and splitting of the carrier inventories and
fluxes must be performed consistently when the runtime is integrated.
That solver-side compatibility and conversion path is not yet implemented.

## Domain and accuracy

The header records fixed closure properties, axis ranges through the
coordinates, a domain kind and numerical sampling tolerances. The
`composition_simplex` kind requires nonnegative integrated mass fractions
summing to one. The `rectangular_reduced` kind also requires both reduced
coordinates in range; the Cerminara corner at the highest total mass
fraction and lowest density contrast bounds the maximum local solid
volume fraction. The `bounded_basal_volume` kind additionally requires
the combined basal upper bound to be no larger than the declared
`max_solid_volume_fraction`:

```text
sum_i(alpha_mean_i * basal_bound_i) <= max_solid_volume_fraction
```

For Keim, the conservative bound is computed offline from the input
ranges and the monotone terminal-speed closure, using the roughness term
as a lower bound on diffusivity and the inequality
`basal_factor <= 1 + dimensionless_decay`. It can be restrictive;
it is an initial conservative domain representation, not a universal
physical threshold. Wet zero-speed Keim states are outside the current
domain; no automatic switch to uniform profiles is performed.

Numerical integrals use graded composite Gaussian quadrature, subdivided
at a profile transition. The generator compares two quadrature
resolutions, then compares midpoint multilinear interpolation with
separately evaluated reference states in each sampled cell. The error
metric is max(abs(interpolated-reference)/max(1,abs(reference))) across
stored fields. A failed tolerance stops generation; increase sampling
resolution or choose a physically relevant narrower range. A uniform
grid crossing the Keim branch transition may require much finer
resolution. No unrequested profile fields are needed at runtime.

An incomplete file has `validation_status=incomplete`. On successful
sampling and midpoint checks it is marked `reference_sampled`.
This status does **not** certify production accuracy throughout the
continuous domain, reference equivalence with the original models,
compatibility at mobile interfaces or solver activation. A runtime
reader, full domain validation, independent off-grid conservative
validation and sequential inversion with Aitken remain future acceptance
work. No current IMEX input selects these datasets.

## Regression suite

On a clean checkout with the dependencies installed, run:

```sh
PROFILE=optimized sh TESTS/TEST_VERTICAL_PROFILES/run_test.sh
PROFILE=debug sh TESTS/TEST_VERTICAL_PROFILES/run_test.sh
```

The manual GitHub Actions workflow **Vertical profile generator** runs
both profiles. The suite compiles the explicit generator target in an
isolated build directory, compares analytic and independent column
integrals, generates all four reference files, reads scalar and rank-one,
rank-two and rank-three NetCDF data, and requires rejection of invalid
domains and inadequate table resolution. The generated reference tables
and their headers are saved as evidence by the workflow.
