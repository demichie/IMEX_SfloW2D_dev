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
cd EXAMPLES/EXAMPLE_VERTICAL_PROFILES
mkdir -p OUTPUT
../../src/vertical_profile_generator keim.nml OUTPUT/keim.nc
ncdump -h OUTPUT/keim.nc
```

Use a NetCDF installation path appropriate to your system. For strict debug
compilation use the existing configure option `--enable-strict-debug`.
Use ordinary optimization rather than fast-math for the finite-value checks.
The program expects an input namelist followed by a new output file name;
it refuses to overwrite an existing file.

The [standalone example](../../EXAMPLES/EXAMPLE_VERTICAL_PROFILES/README.md) provides inputs for all four
profile families, with adaptive sampling for the nonuniform closures.
Start from the appropriate example and choose physically justified
ranges and closure parameters. The separate files in
`TESTS/TEST_VERTICAL_PROFILES` are numerical regression fixtures.
Axis ranges are inclusive. By default adaptive sampling starts with three
nodes on each variable axis; explicit counts of at least two override the
initial grid. Ranges and material data use SI units.

### Configuration groups

The common `&table` group selects the family and contains only numerical
options: `family`, `panels`, `quadrature_tolerance`,
`interpolation_tolerance`, `adaptive`, `max_axis_nodes`,
`max_table_values` and `max_refinement_passes`.
The physical ranges, initial axis counts and closure parameters belong
to the selected family group, which follows `&table`:

| Family | Family-specific group |
| --- | --- |
| uniform | None |
| biagioli | `&biagioli_parameters` |
| cerminara | `&cerminara_parameters` |
| keim | `&keim_parameters`, followed by `&particles` |

For example:

```fortran
&table
 family='biagioli'
 adaptive=.true.
 interpolation_tolerance=0.002
/
&biagioli_parameters
 h_min=0.001, h_max=500.0
 n_t=0, t_min=900.0, t_max=1500.0
 soil_temperature=300.0, thermal_n=2.0, thermal_m=2.0
 k_fl=2.0, k_soil=0.83
/
```

All example and regression inputs use this layout. A physical parameter
in the common group is an input error. Each nonuniform family requires
`h_min` and `h_max` (m). Its optional `transition_ratio` defaults to 2;
require `h_min > 0`, `h_max > h_min`, and
`h_min < h_min*transition_ratio <= h_max`. In Keim, the thickness
axis begins at exactly `h_min`. The uniform family needs no such inputs.
Regenerate nonuniform tables produced before these required attributes
were introduced; the raw moment values and their dataset layout are unchanged.

| Family | Required inputs | Independent datasets |
| --- | --- | --- |
| uniform | family | Scalars |
| biagioli | temperature range; soil temperature, relative thermal thicknesses and conductivities | Scalars and temperature |
| cerminara | total integrated solid mass-fraction and density-contrast ranges; prescribed shapes; local dilute-volume limit | Scalars and (total solid mass fraction, density contrast) |
| keim | thickness, speed and temperature ranges; air properties, friction, roughness, diffusivity and particle catalog; local dilute-volume limit | Scalars, thickness, and (thickness, speed, temperature) per class |

The Keim example shows the separate `particles` group, allocated from
`n_solid`. The current reference closure uses air, no collective drag,
and either the existing constant kinematic viscosity or its Sutherland
law. The latter and terminal settling are shared with the existing
deposition module. The thin velocity profile is renormalized while the
diffusivity uses the published shear-velocity expression. Reference
equivalence with the original Keim implementation is not claimed because
its terminal-settling prefactor and high-Reynolds-number drag convention
differ from the shared IMEX kernel; see the family README.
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

## Thin-layer regularization

The three thickness parameters are common NetCDF metadata for nonuniform
families. The stored profiles and moments are the **original**, unblended
reference data. For wet thickness at or below h_min, the future common
runtime will bypass table interpolation and use exact uniform conversion.
Above h_min, the original table's coordinate and coupled composition
domain still applies, as does h_max. There is no out-of-domain fallback.

Between h_min and h_tr = h_min*transition_ratio, the weight is
omega = s*s*(3-2*s), with s = (h-h_min)/(h_tr-h_min). Above h_tr,
omega is exactly one. Blend each physical normalized profile as
(1-omega)+omega*profile, preserving the depth means and volume closure
under the supported constant-material-density assumption. This relaxes
the original pointwise boundary conditions in the transition band.

The common routines in `table_moments.f90` evaluate the activation weight,
transform the moments with exact quadratic/cubic polynomials in omega
and blend endpoint factors. See the [roadmap](../../docs/VERTICAL_PROFILES_ROADMAP.md#thin-layer-regularization-agreed-closure)
for the full algebra. No additional thickness axis is necessary for
Biagioli or Cerminara. The generator checks the metadata; independent
Fortran tests compare the blending algebra with direct integration.
The existing off-grid table studies continue to evaluate raw family
moments. Runtime interpolation, complex-step consistency and inversion
across the thresholds are subsequent acceptance gates.

## Domain and accuracy

The header records fixed closure properties, axis ranges through the
coordinates, a domain kind and numerical sampling tolerances. The
`composition_simplex` kind requires nonnegative integrated mass fractions
summing to one. The `rectangular_reduced` kind also requires both reduced
coordinates in range; the Cerminara corner at the highest total mass
fraction and lowest density contrast bounds the maximum local solid
volume fraction. The `local_basal_volume_bound` kind additionally requires
the combined basal upper bound to be no larger than the declared
`max_solid_volume_fraction`:

```text
sum_i(alpha_mean_i * basal_bound_i(h, speed, Tmean)) <= max_solid_volume_fraction
```

For Keim, the generator bounds the terminal settling speed and the
dimensionless concentration decay on each rectangular cell of the
final grid. It uses the nonincreasing logarithmic-layer fraction
with thickness, the maximum physical logarithmic-layer thickness at
an endpoint or the transition, and the decreasing exponential
normalization integral. Independently bounding the decay and its
saturated value above the log layer avoids an unnecessarily large
bound in thick currents. Numerical margins are
included in the computed bounds. The bound is assigned to all eight
cell vertices by taking the maximum over adjacent cells. Ordinary
multilinear interpolation of this nodal envelope is therefore no
smaller than the cell bound. Each class has a dimensionless
`basal_bound_i` dataset on the existing moment axes, independent of
the interpolated physical `solid_bottom_factor_i`. No global bound
is stored and no profile equation is needed at runtime.

The mathematical enclosure is conservative in exact arithmetic;
the floating-point implementation is checked against reference
states and all raw nodal values. It need not give the largest
possible admissible composition. In particular it still excludes
states whose original, unblended profile is inadmissible. For
thickness at or below h_min the separately prescribed uniform
closure will apply. Wet zero-speed Keim states above h_min remain
outside the current domain. Regenerate older Keim tables.

Numerical integrals use graded composite Gaussian quadrature, subdivided
at a profile transition. The generator compares two quadrature
resolutions, then compares multilinear interpolation at midpoint probes with
separately evaluated reference states. Adaptive sampling uses directional,
face and cell midpoint probes; fixed sampling uses cell centers. The
default error metric is max(abs(interpolated-reference)/max(1,abs(reference))) across
stored fields. Keim uses a relative denominator for its strictly positive
first and second solid velocity moments, even when they are much smaller
than one. Its exponential concentration normalization is analytic;
quadrature is subdivided at 32 decay lengths when necessary, and the
upper constant region is integrated analytically. Both quadrature
resolutions must agree relatively for the solid velocity moments.
Adaptive sampling inserts midpoints of the intervals responsible for
large directional errors. A remaining mixed error marks the participating
intervals if no direction is already marked for refinement. The Keim
transition is inserted as an initial thickness node. Fixed sampling
rejects a failed tolerance. Adaptive sampling rejects a failed tolerance
when the configured refinement or storage limit is reached. No unrequested profile fields are needed at runtime.

An incomplete file has `validation_status=incomplete`. On successful
sampling and midpoint checks it is marked `reference_sampled`.
This status does **not** certify production accuracy throughout the
continuous domain, reference equivalence with the original models,
compatibility at mobile interfaces or solver activation. A runtime
reader, full domain validation and sequential inversion with Aitken
remain future acceptance work. The independent off-grid validation suite
is described below. No current IMEX input selects these datasets.

## Adding a profile family

The executable entry point `table_generator.f90` only reads the common
settings, dispatches to the selected family and reports the result.
`table_generation.f90` owns the common options and reference-table
lifecycle. `table_sampling.f90` owns the adaptive tensor sampler;
`table_quadrature.f90`, `table_moments.f90`, `table_validation.f90` and
`table_io.f90` provide the shared numerical and data-contract operations.

Each nonuniform family keeps its physical kernels in
`<family>/<family>_profiles.f90` and its offline configuration, domain
checks, sampling callback and dataset layout in
`<family>/<family>_generator.f90`. The latter exports one entry point,
`generate_<family>(unit,path,options)`, which reads its own
`&<family>_parameters` group (and any required subsequent groups),
uses the common reference-file lifecycle and writes the canonical
moments. Its callback is local to the generation procedure; no
family-specific configuration is stored in the common modules.

To add a compatible family, implement these two responsibilities in
its subdirectory, document and validate its physical assumptions,
register the entry point in the dispatcher and add the source files
and direct USE prerequisites to `src/Makefile.am`. Add a user example
and independent reference tests. Reuse the common sampler and writer
rather than duplicating their algorithms. The current tensor sampler
supports one to three independent coordinates per dataset. A new
family must satisfy the current moment, coordinate, compatibility and
domain contract; a new physical state or a different contract requires
separate scientific and runtime design.

## Regression suite

On a clean checkout with the dependencies installed, including Python 3,
NumPy and SciPy for independent offline validation, run:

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

### Adaptive sampling configuration

Adaptive sampling is the normal generator mode. Specify the physical
ranges and interpolation_tolerance in the table namelist. The following
options control offline resources, not the physical closure:

| Option | Default | Meaning |
| --- | --- | --- |
| adaptive | .true. | Refine the independent axes automatically |
| n_h, n_u, n_t, n_x, n_b | 0 | Three initial nodes on an active axis; explicit counts >= 2 override this |
| max_axis_nodes | 257 | Maximum number of nodes per independent axis |
| max_table_values | 10000000 | Maximum number of real values in the working sampling tensor |
| max_refinement_passes | 20 | Maximum number of midpoint-insertion passes |

Set adaptive=.false. and explicit axis counts for fixed-grid studies.
Keim accepts optional `log_h` and `log_u` (default false) in its
family-specific group to initialize positive axes logarithmically.
These settings do not change the stored physical coordinates,
midpoint subdivision or multilinear interpolation. The temperature
axis remains linear initially.
The existing regression fixtures use this mode to preserve the fixed-grid
comparison. For normal use, remove the fixed counts or set them to zero
and enable adaptive mode. A resource limit is an explicit generation
failure: no tolerance is relaxed and no table is marked reference_sampled
on failure.

The common sampler first checks single-direction midpoint errors against
interpolation_tolerance divided by the number of active axes, then checks
mixed midpoints against the full tolerance. Only marked intervals are
bisected. The final coordinates are strictly increasing, potentially
nonuniform, and the original physical endpoints are retained exactly.
Keim shares the refined thickness coordinate between its rank-one
velocity data and all rank-three particle data, including the local
basal envelope. The physical moment aliases and interpolation method
are unchanged.

The error estimate is a sampled criterion, not a mathematical bound
on every possible off-grid point or every assembled physical flux.
The separate independent off-grid study remains necessary.

### Quantitative off-grid accuracy study

The regression suite also invokes
[validate_offgrid.py](../../TESTS/TEST_VERTICAL_PROFILES/validate_offgrid.py).
It generates nested grids over the same physical ranges, reads the actual
NetCDF files using their declared axes and aliases, and compares multilinear
interpolation plus conservative assembly against independent local-profile
integration. The Python reader and reference closures are test-only code;
they are not linked to IMEX or its future runtime.

| Study | Domain | Grid counts (coarse to fine) |
| --- | --- | --- |
| Biagioli | 900–1500 K | 9, 17, 33 |
| Cerminara | Xs = 0–0.75; b = 0.998–0.9995 | 33×5, 65×9, 129×17 |
| Keim full-depth | h = 0.10–0.35 m; speed = 12–36 m/s; T = 350–750 K | 9×9×5, 17×17×9 |
| Keim split | h = 0.6–2.4 m; speed = 12–36 m/s; T = 350–750 K | 17×17×9, 33×33×17 |
| Keim transition | h = 0.4–0.6 m; speed = 15–20 m/s; T = 400–500 K | 9×5×5, 65×9×9 |
| Keim wide depth | h = 0.001–500 m; speed = 100–110 m/s; T = 400–500 K | Adaptive only |
| Keim wide speed | h = 0.01–0.02 m; speed = 0.001–300 m/s; T = 400–500 K | Adaptive only |
| Keim wide stratification | h = 100–500 m; speed = 0.001–0.002 m/s; T = 250–1500 K | Adaptive only |

These are numerical study domains for fixed closure parameters and
particle properties, not universal physical validity ranges. Each study generates an adaptive grid with a moment sampling tolerance
of 0.002. The wide studies use the explicit logarithmic initial axes
and resource limits in the user-facing examples. The three wide boxes
are separate tests, not validation of the full Cartesian product.
A full-range tensor can be prohibitively expensive at this accuracy. The transition study includes
independent samples on both sides of and at the critical depth; its
uniform grids are diagnostic and need not meet the common physical
accuracy gate. Each resolution uses the same 96
deterministic states, including boundaries, near-boundary and interior
points, polydisperse compositions and absent classes. Keim mixtures are
sampled within the intersection of the conservative local basal domains
of all resolutions in each study. Wide samples are distributed across
logarithmic axes, and some compositions approach the local limit.
The interpolated envelope is compared with independently calculated
raw basal factors, including absent classes.

Independent references use graded Gauss–Legendre integration, checked
at 256 and 512 nodes per interval, and independent root solvers for the
settling balance and concentration/velocity normalization. The study
compares conservative components, advective fluxes, nonzero advective
coefficients, one-sided velocities, temperatures and volume fractions.
Errors are relative for nonzero conservative quantities, fluxes and
coefficients, with a roundoff scale for absent species; endpoint velocity
and temperature errors are scaled by mean speed and temperature, and
volume fraction errors by the larger of the local reference and mean
fraction (with a small absolute floor).

The uniform refinement studies (apart from the diagnostic transition
study) require each non-negligible maximum error to decrease with
refinement. The finest uniform and the adaptive grids must meet a
common physical off-grid limit of 0.008 (0.8%) across the error categories.
The transition adaptive grid must additionally contain the critical
thickness and have nonuniform thickness spacing. This is a regression-study
threshold, not an accepted tolerance for production simulations.
Mass and flux closure and invalid-coordinate/coupled-domain rejection
are tested separately. The output directory contains the generated
configurations, tables and logs, a per-state samples.csv (physical mean
temperature in temperature_mean and error columns prefixed with error_)
and a summary.csv with maximum, 95th percentile and RMS scaled errors, file
size, generation time, grid counts and the largest sampled ratio of
local envelope to the true basal factor for Keim. comparison.csv identifies the
smallest tested uniform table meeting the same off-grid limit as the
adaptive table (or records that no tested uniform grid met it). It reports
actual errors, bytes, node counts and generation times, without assuming
that adaptive generation always saves time or storage. The source
comparison is recorded in source_comparison.json. Reports are updated after
each completed resolution so failures preserve the available evidence.
Use a fresh evidence directory for each run, because the generator
refuses to overwrite NetCDF files. Set PROFILE_VALIDATION_PYTHON to
select the Python interpreter if needed.

Passing these studies establishes sampled interpolation accuracy for the
implemented closures on the chosen domains only. It does not establish
equivalence to the original published implementations, continuous-domain
certification, or the accuracy of the future Fortran runtime.
