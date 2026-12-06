# Offline vertical-profile generator

The implemented dynamic analytic lava closure is specified in the
[analytic lava contract](../../docs/CURRENT_ARCHITECTURE.md#5-biagioli-analytic-lava-and-immobile-deposit-thermal-model).
The Biagioli tables described here are fixed-ground offline references;
the production analytic closure evaluates local ground/deposit contact
without loading a table. See the
[runnable lava example](../../EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/README.md).
The supported configuration and physical/numerical contracts are
specified in the consolidated architecture reference.

The generator is an explicit standalone build target, not part of the default
IMEX executable. It writes compact NetCDF reference tables for uniform,
Keim and Biagioli profiles. Runnable Keim and uniform flow examples are documented in
[EXAMPLE_BW_VERTICAL_PROFILES](../../EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md).
The [scientific acceptance record](../../docs/VERIFICATION_AND_VALIDATION.md#keim)
summarizes the completed restricted Keim validation and its limitations.

## Profile formulations

- [Keim and de' Michieli Vitturi](keim/README.md): logarithmic velocity and
  class-dependent exponential solid volume fractions.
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

The [standalone example](../../EXAMPLES/EXAMPLE_VERTICAL_PROFILES/README.md) provides inputs for the three available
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
Regenerate nonfixed tables produced before these required attributes
were introduced. Older Keim tables must also be regenerated for the
shared reduced-coordinate layout.

| Family | Required inputs | Independent datasets |
| --- | --- | --- |
| uniform | family | Scalars |
| biagioli | temperature range; soil temperature, relative thermal thicknesses and conductivities | Scalars and temperature |
| keim | thickness, speed and temperature ranges; gas catalog, friction, roughness, diffusivity and particle catalog; local dilute-volume limit | Scalars; thickness; temperature and packed gas-composition vertices (settling speed per class); shared (thickness, settling ratio) |

The Keim example shows the separate `particles` group, allocated from
`n_solid`. The current reference closure uses air, no collective drag,
and either the existing constant kinematic viscosity or its Sutherland
law. The latter and terminal settling are shared with the existing
deposition module. The thin velocity profile is renormalized and the diffusivity is derived
from the prescribed stress and actual velocity gradient. This corrects the
published full-depth branch while retaining its split-branch expression.
Keim tables carry `sediment_diffusivity=mean_density_stress_gradient`;
regenerate older tables. Reference
equivalence with the original Keim implementation is not claimed because
its terminal-settling prefactor and high-Reynolds-number drag convention
differ from the shared IMEX kernel; see the family README.
No time-step or deposition-rate limiting is involved in the generator.

Biagioli uses the published
parabolic speed and thermal-interface profile, not new cooling sources.

## Common NetCDF reference contract

The schema identifier is `imex_vertical_volume_moments`, version 1.
Coordinate variables identify each dataset's own independent axes. A
dimensionless moment variable carries a `provides` attribute listing the
canonical fields it supplies. A scalar or an array may supply several
identical fields without duplicating data. The `solid_layout` attribute
is `shared` for one normalized dataset applicable to all solid classes,
or `per_class` for class-indexed keys with a one-based numeric suffix.
The `species_coordinate` layout uses shared normalized moments evaluated
at a derived coordinate for each class. Metadata
`species_coordinate`, `species_coordinate_operation`,
`species_coordinate_numerator` and `species_coordinate_upper_numerator`
identify the ratio axis and class-indexed speed datasets. For Keim,
these are `settling_ratio`, `divide_by_speed`, `settling_speed` and
`settling_speed_upper`. These auxiliary datasets have units m s-1.
The physical speed range is stored separately as `speed_min` and
`speed_max`; temperature and thickness retain their physical axes.
The family name is provenance, not a hot-path runtime dispatch key.

For zero additional gases the auxiliary dataset retains rank one
(temperature). For one or two additional gases it has rank two
(Fortran dimension order composition_vertex, temperature).
The composition axis is a packed discrete vertex index, not a
continuous scalar coordinate. The regular edge subdivisions and
additional-gas count are stored in the required
`settling_composition_subdivisions` and `settling_n_add_gas` attributes.
One-based vertices are ordered by increasing first additional gas
fraction, then increasing second fraction up to their simplex limit.
The remaining air fraction closes the gas-phase mass simplex.
Interpolation is linear in temperature and barycentric within the
selected segment or triangle. REAL and COMPLEX use the same real cell,
retaining complex weights. The local upper-speed envelope has the same
layout. Material constants and, in variable mode, species law names
are checked in the configured gas order. Existing Keim tables must
be regenerated because the composition metadata is now mandatory.
All moment and basal-factor fields retain their existing reduced axes.
Simulation setup checks the physical carrier/basal metadata and requires
compatible active rheology independently for each layer: quadratic with
matching fixed `cf` for Keim, viscous lava with zero yield stress for
Biagioli. These checks do not relax the
separate nonuniform source-integration acceptance gates.

For these closures the individual material densities are constant along
a given vertical column (not necessarily constant across cells).
Consequently normalized solid volume moments equal normalized solid
partial-mass moments. Let the angle brackets denote unweighted depth
averaging, `f` the normalized speed, and `theta = T/Tmean`.

| Canonical key | Meaning |
| --- | --- |
| bulk_f1, bulk_f2 | <f>, <f^2> |
| bulk_f3 (Keim diagnostic) | <f^3> |
| bulk_t, bulk_ft | <theta>, <f theta> |
| solid_f1, solid_f2 | <alpha_i f>/<alpha_i>, <alpha_i f^2>/<alpha_i> |
| solid_f3 (Keim diagnostic) | <alpha_i f^3>/<alpha_i> |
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
composition, the common moment map retains individual conservative
species masses and shares the residual-carrier profile. The packed lookup
supports that partition in the generator, table evaluator and restricted
single-layer simulation.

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
and blend endpoint factors. See the [current architecture](../../docs/CURRENT_ARCHITECTURE.md#4-general-vertical-profile-architecture)
for the full algebra. No additional thickness axis is necessary for
Biagioli. The generator checks the metadata; independent
Fortran tests compare the blending algebra with direct integration.
The existing off-grid table studies continue to evaluate raw family
moments. Runtime interpolation, complex-step consistency and inversion
across the thresholds have been verified in the standalone suite and Keim thin-layer study.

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
sum_i(alpha_mean_i * B(h, q_upper_i)) <= max_solid_volume_fraction
```

Here q_i = w_i(Tmean)/speed. The upper numerator encloses the physical
terminal speed and its linear interpolant over each temperature
interval, including nonmonotone speed curves. Both interval endpoints
receive at least the interval bound, computed using independent extrema
of carrier density and kinematic viscosity in the shared settling kernel.
The reduced ratio axis encloses the ratios of all particle classes for
the declared physical speed and temperature ranges.

For Keim, the generator bounds the dimensionless concentration decay
and its saturated value on each cell of the (thickness, settling ratio)
grid. It uses the nonincreasing logarithmic-layer fraction with thickness,
the maximum physical logarithmic-layer thickness at an endpoint or
transition, and the decreasing exponential normalization integral.
The bound is assigned to all four vertices by taking the maximum over
adjacent cells. Ordinary bilinear interpolation of the resulting shared
`basal_bound` envelope cannot undershoot its cell bound. Evaluate it at
q_upper_i = w_upper_i(Tmean)/speed (and take the maximum with its value
at q_i for the interpolated profile). The raw basal factor is a distinct
physical moment. Since the true basal factor is nondecreasing in q,
the upper coordinate guarantees admissibility of the raw closure as
well as the interpolated profile. No global bound or family-specific
equation is needed at runtime.

The mathematical enclosure is conservative in exact arithmetic;
the floating-point implementation is checked against reference
states and all raw nodal values. It need not give the largest
possible admissible composition. In particular it still excludes
states whose original, unblended profile is inadmissible. For
thickness at or below h_min the separately prescribed uniform
closure will apply. Wet zero-speed Keim states above h_min remain
outside the current domain. Regenerate older Keim tables; the former
three-dimensional per-class
representation is not retained.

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

## Internal development status

The [Cerminara implementation](cerminara/README.md) is under development.
Neither the standalone generator nor solver configuration can activate it.
The existing local regression suite generates an internal table for retained
kernel tests and checks rejection through the public entry points. Historical
results below do not imply that this family is available to users.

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
integrals, generates the three available reference files, reads scalar and rank-one,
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
| n_h, n_ratio, n_t, n_x, n_b | 0 | Three initial nodes on an active axis; explicit counts >= 2 override this |
| max_axis_nodes | 257 | Maximum number of nodes per independent axis |
| max_table_values | 10000000 | Maximum number of real values in the working sampling tensor |
| max_refinement_passes | 20 | Maximum number of midpoint-insertion passes |

Set adaptive=.false. and explicit axis counts for fixed-grid studies.
Keim accepts `log_h` (default false) and `log_ratio` (default true)
in its family-specific group to initialize positive thickness and
settling-ratio axes logarithmically. The ratio limits are derived from
the physical speed and temperature ranges and particle catalog.
These settings do not change the stored physical coordinates,
midpoint subdivision or multilinear interpolation. The temperature
axis remains linear initially.
The regression study uses this mode for fixed-grid comparisons. For normal use, remove the fixed counts or set them to zero
and enable adaptive mode. A resource limit is an explicit generation
failure: no tolerance is relaxed and no table is marked reference_sampled
on failure.

The common sampler first checks single-direction midpoint errors against
interpolation_tolerance divided by the number of active axes, then checks
mixed midpoints against the full tolerance. Only marked intervals are
bisected. The final coordinates are strictly increasing, potentially
nonuniform, and the original physical endpoints are retained exactly.
Keim samples the auxiliary settling lookup and the two-dimensional
common moment table separately. One quarter of the interpolation
tolerance is assigned to settling-speed probes and three quarters
to moment probes. For mixed gases the temperature-axis sampling
uses half the settling budget, and the combined composition/temperature
probes must satisfy the full settling budget. The regular simplex
resolution is doubled when required; temperature intervals with
excessive sampled slope error are bisected. Mixed-gas slope errors are
scaled by T/w_s for temperature and 1/w_s for composition. The
positive `settling_slope_tolerance` input defaults to 0.05. It is
checked at cell centroids and temperature midpoints; no claim of
uniform derivative accuracy or differentiability at drag or
interpolation knots is made. The pure-air temperature refinement
and moment error budgets are unchanged. Generation fails explicitly
if the requested criteria cannot be met within resource limits.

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
| Keim full-depth | h = 0.10–0.35 m; speed = 12–36 m/s; T = 350–750 K | 9×65; T: 9, then 17×129; T: 17 |
| Keim split | h = 0.6–2.4 m; speed = 12–36 m/s; T = 350–750 K | 17×65; T: 9, then 33×129; T: 17 |
| Keim transition | h = 0.4–0.6 m; speed = 15–20 m/s; T = 400–500 K | 9×33; T: 5, then 65×65; T: 9 |
| Keim wide depth | h = 0.001–500 m; speed = 100–110 m/s; T = 400–500 K | Adaptive only |
| Keim wide speed | h = 0.01–0.02 m; speed = 0.001–300 m/s; T = 400–500 K | Adaptive only |
| Keim wide stratification | h = 100–500 m; speed = 0.001–0.002 m/s; T = 250–1500 K | Adaptive only |
| Keim full range | h = 0.001–500 m; speed = 0.001–300 m/s; T = 250–1500 K | Adaptive only |

These are numerical study domains for fixed closure parameters and
particle properties, not universal physical validity ranges. Each study generates an adaptive grid with a moment sampling tolerance
of 0.002. The wide studies use the explicit logarithmic initial axes
and resource limits in the user-facing examples. The wide boxes are
retained as separate tests, and the reduced
full-range example tests their combined physical coverage in one file.
Keim fixed-grid counts refer to thickness × settling ratio, plus the
separate temperature lookup count. The transition study includes
independent samples on both sides of and at the critical depth; its
fixed grids are diagnostic and need not meet the common physical
accuracy gate. Each resolution uses the same 96
deterministic states, including boundaries, near-boundary and interior
points, polydisperse compositions and absent classes. Keim mixtures are
sampled within the intersection of the conservative local basal domains
of all resolutions in each study. Wide samples are distributed across
logarithmic axes, and some compositions approach the local limit.
The interpolated envelope is compared with independently calculated
raw basal factors, including absent classes. The test also checks the independent terminal
speed and its upper envelope. For Keim the physical corners are sampled
explicitly, not the unrelated corners of the derived-ratio axis.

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

The fixed-grid refinement studies (apart from the diagnostic transition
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
size, generation time, grid counts, unique stored values, terminal-speed
error and the largest sampled ratio of
local envelope to the true basal factor for Keim. comparison.csv identifies the
smallest tested fixed table meeting the same off-grid limit as the
adaptive table (or records that no tested fixed grid met it). It reports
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

## Standalone REAL runtime

`table_interpolation.f90` is independent of the physical family kernels.
It loads the reference data into a private `profile_table_type`, resolves
aliases to field indices, checks compatibility and closes the NetCDF file.
The caller subsequently passes the table read-only.

- `load_profile_table(path,table,carrier,basal_condition,n_solid,names,values)`
  checks the file and supplied external physical requirements. The names
  and values describe the authoritative caller configuration; they are not
  retained as a second physical configuration. The derived-coordinate
  layout also requires the settling-law and particle-catalog checks.
- `evaluate_profile(table,h,speed,T,x,rho,bulk,solid,accepted,ends,factors)`
  evaluates normalized REAL moments, with optional boundary factors.
  The caller supplies the material densities at the evaluated state.
  The last composition component is the residual carrier. The routine
  returns false for an inadmissible query; it never extrapolates or
  substitutes a uniform profile outside the prescribed thin-layer region.
  At or below the thickness threshold it returns exact uniform moments.
  The optional `conservative_only=.TRUE.` requests only rows 1 and 3;
  unrequested advective rows 2 and 4 are zero. The same coordinate and
  mixture-domain checks remain active, while advective-moment consistency
  is checked when those moments are requested.
- `assemble_moments` remains the common direct conservative and advective
  assembly, including for the runtime tests. Omitting its optional `flux`
  output reads only rows 1 and 3. The standalone interface
  uses speed magnitude and flux along the mean-velocity direction.
  The production state conversion restores the Cartesian direction and
  preserves the canonical uniform and dry paths.

The runtime checks the conservative rectangular endpoint enclosure at
load time and uses the shared basal envelope and upper settling-ratio
lookup for the derived-coordinate domain. No physical profile formula
is evaluated by the reader. A failed initialization is fatal; rejected
cell queries can be rejected by the safeguarded inverse iteration.

The explicit `vertical_profile_runtime_test` build target exercises
the runtime without building or modifying the simulation executable.
The existing vertical-profile regression script now includes REAL
interpolation of ranks zero through three, direct reference comparisons,
thin-layer and full-range tests, incompatible configuration and malformed
file rejection. Physical reference kernels are linked into this test
executable for comparison only. Run the existing suite in both build
profiles, for example:

```sh
PROFILE=optimized sh TESTS/TEST_VERTICAL_PROFILES/run_test.sh
PROFILE=debug sh TESTS/TEST_VERTICAL_PROFILES/run_test.sh
```

Selective conservative-only evaluation and assembly are implemented;
regressions compare their conservative state exactly with full evaluation.
The optimized and debug jobs of Actions run 46530017928 passed at
commit c075c93.

`table_inversion.f90` implements wet REAL inversion of the same direct
conservative map. The caller supplies its uniform-inversion seed and
material density callback; each trial recomputes densities and moments.
Composition is recovered directly from the target inventories. The
solver applies sequential multiplicative corrections with backtracking,
and optional vector Aitken acceleration after pairs of sweeps, anchored
at the latest iterate. The full-residual safeguard is unchanged; the
original coupled test checks both accepted and rejected candidates, and
a slower coupled test checks reduction of map evaluations. The complete
scaled residual must converge; failure returns false with
iteration evidence. Explicit table coordinate limits restrict only the
initial trial, not the accepted solution. For derived settling-to-speed
coordinates, an inadmissibly slow initial trial is retried at progressively
higher speeds (doubling, bounded by the table maximum). The direct map
must accept the seed before iteration starts. Thickness, temperature,
composition and all final acceptance criteria remain unchanged. A coupled manufactured test
and physical round trips compare accelerated and plain iterations.
The tolerance (1e-10 in the regression) and iteration limits are test
controls, not established production settings. The initial inversion and
Aitken regressions passed optimized and debug in Actions run 46590220172
at commit 34710f0. The production conversion and COMPLEX tangent are described below.
The stand-alone inverse coverage is not a claim of global uniqueness.

### Systematic inverse coverage

The regression suite runs `validate_inverse.py` after the independent
off-grid studies, reusing the 96 physical states from each adaptive table.
It adds thin-layer transition and thickness limits, zero and near-zero
velocities where allowed, and invalid conservative targets. The actual
Fortran full direct map constructs the round-trip targets. Each valid
state is inverted with and without Aitken from the uniform estimate, the
reference state (control), and two perturbed estimates. The reference
seed is a diagnostic control, not a production initialization strategy.

The evidence directory `offgrid/` contains `inverse_samples.csv`,
`inverse_summary.csv` and `inverse_work.csv`, together with individual
study inputs and CSV results. It counts initial-speed retries and distinguishes rejected seeds, iteration
failure, full-map rejection, residual error and distinct recovered roots.
The work comparison uses paired successful runs only. Every study is
processed before the mandatory coverage gate: reference rejection,
invalid acceptance, incorrect recovered states and failures from the
uniform or reference seed fail the study. Perturbed-seed failures are
recorded separately as basin-of-convergence diagnostics. Numerical
failures retain the CSV evidence in the Actions artifact. The new
coverage results identified 76 distinct rejected uniform seeds in the
optimized job of run 46594383646. All 152 mandatory failures occurred
before iteration. The seed recovery passed both optimized and debug
jobs in Actions run 46596967135 at commit 77da2a4. Sampling is not a proof of global uniqueness.

### Standalone REAL performance benchmark

The manually dispatched **Vertical profile benchmark** workflow downloads
the optimized artifact of a successful Vertical profile generator run
(default: 46596967135). It benchmarks the actual Fortran runtime, without
rerunning the expensive independent off-grid study. To run locally,
extract that artifact and execute from the repository root:

```sh
sh TESTS/TEST_VERTICAL_PROFILES/run_benchmark.sh /path/to/evidence /path/to/results
```

The first directory must contain `uniform.nc` and `offgrid/` with the
validated NetCDF tables, sample inputs and inverse results. The second
directory receives all measurements and the toolchain/environment record.
A compatible successful scientific artifact must be used after changes
to the table contract or material configuration.

By default, the benchmark uses complete cycles of the validated sample
set for about one million cell calls per repetition (three repetitions),
with 1, 2, 4 and 8 OpenMP threads and 2, 4 and 8 solid classes.
The uniform reference uses exactly the Biagioli sample states. Full-range
Keim uses its own validated states. Larger catalogs split
each original class mass fraction among identical replicas, retaining
density, diameter and heat capacity; this isolates class-count scaling,
not the effect of introducing different physical settling speeds. Keim
tables for the larger catalogs are generated offline outside the timer.

The five timed operations are the conservative map (including density
evaluation and assembly), uniform-seeded inversion without/with Aitken,
conservative and advective flux assembly, and a conservative-only moment
query with boundary factors. Boundary timing includes that moment query,
not a pure endpoint-only lookup. Inverse timing includes seed construction.
Loading, table generation, serial/parallel per-sample reproducibility
checks and output are outside the timed regions; the timed loop includes
sample selection and checksum accumulation. No timing threshold determines
scientific acceptance.

Use environment variables to adjust the workload, compiler and affinity:

```sh
PROFILE_BENCHMARK_CALLS=100000 PROFILE_BENCHMARK_REPEATS=2 \
PROFILE_BENCHMARK_THREADS="1 2 4" PROFILE_BENCHMARK_CLASSES="2 4" \
sh TESTS/TEST_VERTICAL_PROFILES/run_benchmark.sh /path/to/evidence /path/to/results
```

The script uses optimized compiler flags (`-O2 -g` by default), the
existing standalone build targets, and `nf-config --prefix` (override
with `NETCDF_PREFIX`). `FC`, `FCFLAGS`, `OPENMP_FCFLAGS`,
`PROFILE_VALIDATION_PYTHON`, `OMP_PLACES` and `OMP_PROC_BIND` may be set
for local runs. The benchmark disables dynamic OpenMP teams.

`benchmark_samples.csv` records individual repetitions, actual thread
counts, map evaluation counts and elapsed wall time. `benchmark_summary.csv`
reports median/min/max wall time, ns/call, throughput, speedup and parallel
efficiency relative to the matching one-thread case. Raw per-case reports,
generation logs, input samples and environment metadata are retained.
The Fortran preflight compares every sample result and evaluation count
against serial execution before each operation is timed. GitHub-hosted
runner timings are indicative only, especially when eight threads exceed
the available cores; workstation results and eventual end-to-end solver
profiling are needed to quantify simulation overhead.

### COMPLEX runtime and inverse tangent

The same REAL table storage supports complex-step perturbations through
generic overloads of `evaluate_profile`, `assemble_moments`,
`mean_volume_fractions`, the blend and boundary routines, and
`invert_profile`. Shared INCLUDE kernels avoid duplicate physical
formulas. Interpolation selects a cell on the real coordinate, then
retains the complex interpolation weight. Domain decisions use real
values; at an internal node the right interval defines the derivative,
at the upper endpoint the final interval defines it. The complex path
is for infinitesimal perturbations of physically admissible real states.
The caller supplies a consistent analytic material-density callback
and a composition perturbation satisfying mass-fraction closure.

The complex inverse overload takes both the REAL and COMPLEX material
density callbacks. It first uses the unchanged REAL inverse and then
solves a scaled linear 3-by-3 system for the imaginary primitive
increment, subtracting the known composition contribution. The
existing LAPACK interface is reused. It validates the full imaginary
residual, including species inventories, and the real conservative
state. It does not differentiate the convergence safeguards or iterate
in complex arithmetic. The successful tangent path has five additional
complex map evaluations, reported separately as `tangent_evaluations`.

A reduced-coordinate solid-free state admits fixed-composition
perturbations, but introduction of solids is rejected because the
density-contrast coordinate has no unique limiting value there.
The scalar zero-speed branch does not establish differentiability of
the full horizontal velocity vector at zero momentum. The production state conversion handles dry and uniform-limit states;
active Keim states at zero speed remain outside the table domain.

Standalone regressions compare real parts, centered REAL differences
for interior states, one-sided interpolation slopes at knots, and
inverse round trips of imaginary perturbations. Uniform, Biagioli,
Cerminara and Keim are covered, including the thin-layer blend and
solid-free or zero-speed states where defined. The standalone optimized and debug suite verified these branch-local maps.

### Canonical solver setup and supported activation

The setup module `profile_configuration_2d` owns one configuration and
optional loaded table per layer. For one layer:

```fortran
&vertical_profiles_parameters
    profile_table_file = 'keim.nc'
/
```

An omitted group or empty path keeps the ordinary uniform solver without
allocating a table. Explicit uniform reference files are validated and
retain that path. The current Keim solver path permits only single-layer,
one-dimensional dilute gas-particle flow with zero to two additional
gases matching the table catalog and active quadratic resistance in a
positive Newton group. Slope correction and other optional physical
sources are excluded.

For the supported analytic pure-lava configuration select the local
Biagioli kernel, without loading a table:

```fortran
&vertical_profiles_parameters
    profile_model='biagioli',
    profile_h_min=0.1,
    profile_h_max=5.0,
    profile_transition_ratio=2.0,
/
```

The Biagioli reference tables generated offline are not production
input for the dynamic lava closure. Use active viscous lava rheology
with zero yield stress and the compatible source/exposure rules in the
[current architecture](../../docs/CURRENT_ARCHITECTURE.md#5-biagioli-analytic-lava-and-immobile-deposit-thermal-model).
The two-layer namelist layout is layer-qualified, but nonuniform
coupled-layer activation is not supported. Cerminara is not selectable.

The table reader validates the carrier, basal closure, particle catalogue,
physical parameters and packing bounds against the canonical layer
configuration. The common table modules are linked into the solver;
offline kernels, generation and quadrature remain separate. Configuration
is loaded once at setup. See the runnable
[uniform and Keim examples](../../EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md)
and [analytic lava example](../../EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/README.md).

The standalone test driver exercises the same production reader,
including independent layer selection, backup round trips and rejection
of incompatible configurations. The setup passed optimized/debug profile tests and the full
static, cell and solver integration regressions at d96ada9.

### Profile-aware solver state conversion

The existing `state_conversions` routines take an optional validated
profile table. The uniform and dry paths keep their existing arithmetic.
For wet nonuniform states the common moment map determines mass,
momentum and sensible thermal content; the shared inverse recovers
geometrical thickness, Cartesian velocity and temperature. Individual
gas species retain their conservative masses and share the residual
carrier volume profile. State reconstruction in implicit source
evaluation retains complex-step derivatives, including at zero real
momentum when the closure admits that state.

The production caller paths pass their layer's canonical table. The
standalone runtime suite includes direct and inverse Cartesian tests,
REAL/COMPLEX and finite-difference comparisons, dry/thin recovery,
multi-gas moment closure, and physical-state reconstruction. State conversion
passed the four regression Actions at c4bc9c7.
The direct map now optionally returns the advective corrections from the
same moments, with no division by Cartesian momentum or zero species
inventory. The production physical flux and factored HP-PCCU transport
use C_k times the normal velocity, while the diffusion uses the original
integrated conservative jump. Mass-specific optional scalars share the
mass coefficient under a vertically uniform scalar assumption. Dry and
uniform branches return unity coefficients. Local Cartesian flux,
complex-step and PCCU algebra tests passed the four regression Actions
at a18f648.
The initial characteristic-speed approximation uses locally frozen
mass and momentum coefficients in the reduced mass/normal-momentum
system. Nonuniform layers reuse the stage-local conservative and
advective face map between the speed and flux passes. The existing
total-depth two-layer envelope uses actual-layer moments with total
wave depth; it is not a derivation of the coupled eigenmodes.
The omitted derivatives, coupling and characteristic modes are described in
[Current architecture](../../docs/CURRENT_ARCHITECTURE.md#frozen-coefficient-characteristic-approximation).
Integrated Keim transport, drag, thin-layer and representative wet/dry
verification are complete within the supported restricted domain.
General activation, other source closures and coupled-layer transport
remain outside this acceptance scope.

### Horizontal boundary conditions

The existing HU_BC/HV_BC values prescribe thickness times Favre velocity,
`h*(Q_x,Q_y)/M` (m2/s), where Q_x and Q_y are integrated momenta and M
is integrated mass. XS_BC/XG_BC retain integrated mass fractions; H_BC
and T_BC retain thickness and geometrical mean temperature. The internal
primitive velocity and table speed are still geometrical. Both Cartesian
components are converted together using the mass moment, with the existing
inverse for the speed-dependent isothermal family. Neumann and extrapolated
gradients use the same discharge definition. Uniform closures recover the
original hU/hV interpretation exactly. See the [inlet and closed-domain
comparison](../../EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md).
