# Vertical profiles — implementation roadmap

**Status:** planned. Offline prototypes have been investigated; the production
table generator, runtime and solver integration still require implementation
and validation.

## 1. Scope and physical assumptions

Introduce vertical profiles of horizontal speed, temperature and solid volume
fraction for each particle class, within the existing single- and two-layer
depth-integrated solver.

- Keep the existing conservative state and time integration. Do not introduce
  additional prognostic variables, persistent vertical meshes or duplicate states.
- Use geometrical depth averages for velocity and temperature, and integrated
  mass fractions for composition, as defined below. For each wet layer,
  define the normalized vertical coordinate $\xi=z/h$ measured from its base.
- The horizontal velocity direction is constant throughout each layer:
  $\mathbf u(z)=f_u(\xi)\mathbf U$, where $\mathbf U$ is the mean velocity,
  $f_u\geq0$ and $\int_0^1 f_u\,d\xi=1$. Different layers may have different
  horizontal directions.
- Normalize the profiles consistently with the prescribed primitive state;
  enforce local physical admissibility, including packing limits.
- Profile parameters must be prescribed or determined by an explicit local
  physical closure, not treated as additional unknowns without closure.
- Uniform profiles must recover the existing solver. Handle dry layers,
  vanishing species and zero momentum without singular operations.

The first implementation changes the state conversions and advective fluxes
only, with characteristic-speed corrections if required. Retain the current
hydrostatic formulation, nonconservative terms and physical source laws.
Changes to those laws are outside the scope of this roadmap.

### Canonical primitive state

For a wet layer, retain the existing primitive component layout, with the
following physical definitions:

| Quantity | Definition |
| --- | --- |
| Thickness | $h$ |
| Horizontal velocity | $\mathbf U=h^{-1}\int_0^h\mathbf u(z)\,dz$ |
| Temperature | $\overline T=h^{-1}\int_0^h T(z)\,dz$ |
| Solid composition | $X_{s,i}=Q_{s,i}/M$ |
| Additional-gas composition | $X_{g,j}=Q_{g,j}/M$ |

Here $M=Q_M=\int_0^h\rho(z)\,dz$ is the total mixture mass per unit
horizontal area. The composition primitives are integrated mass fractions,
not geometrical averages of the local mass or volume fractions. In
particular,

$
X_{s,i}=\frac{\int_0^h\rho(z)x_{s,i}(z)\,dz}{M}
\neq \frac{1}{h}\int_0^h x_{s,i}(z)\,dz
$

in general. The same distinction applies to additional gases.
Retain existing definitions for other transported scalars; their transport
must be consistent with the integrated conservative state.

The canonical mean mixture density and mean solid volume fractions follow
directly from the conserved inventories:

$
\overline\rho=\frac{M}{h},\qquad
\overline{\alpha}_{s,i}=\frac{Q_{s,i}}{h\rho_{s,i}}
$

for constant particle material density $\rho_{s,i}$. Do not evaluate the
local mixture equation of state at $(\overline T,\mathbf X_s,\mathbf X_g)$
and identify the result with $\overline\rho$ for nonuniform profiles.
Similarly, do not identify the uniform-profile temperature recovered
from thermal content with the geometrical mean temperature.

The generator may use mean volume fractions or other suitable internal
coordinates to construct the profiles. All conversion to the canonical
composition coordinates and all profile-dependent calculations belong
offline. Do not introduce a second persistent primitive representation
in IMEX. Preserve the existing uniform-profile behavior and dry-state
conventions.

## 2. Conservative quantities and advective fluxes

For a primitive state $\mathbf W$, reconstruct the local conserved density
$q_k(z)$ consistently with the existing mixture constitutive equations.
Define the integrated conservative component and its advective flux by

$$
Q_k=\int_0^h q_k(z)\,dz,
\qquad
F_{k,n}^{\mathrm{adv}}=\int_0^h u_n(z)q_k(z)\,dz.
$$

Examples are total mass $\int\rho\,dz$, momentum
$\int\rho\mathbf u\,dz$, solid mass $\int\rho_s\alpha_s\,dz$, and
sensible thermal energy $\int\rho c_p T\,dz$, all integrated over the
layer thickness. Other transported components must follow their existing
physical definitions.

Define the advective correction relative to the **already integrated**
conservative quantity:

$$
C_k=\frac{\int_0^h f_u(z/h)q_k(z)\,dz}{Q_k},
\qquad
F_{k,n}^{\mathrm{adv}}=C_k U_n Q_k.
$$

For nonzero $U_nQ_k$, this is equivalently
$C_k=F_{k,n}^{\mathrm{adv}}/(U_nQ_k)$.
The common velocity direction allows the momentum correction to be shared
by both horizontal components:

$$
C_P=\frac{\int_0^h\rho f_u^2\,dz}
           {\int_0^h\rho f_u\,dz}.
$$

The conservative quantities already account for correlations between local
primitive fields. **Do not apply these corrections again to the conservative
state or the numerical diffusion.** Treat zero or nearly zero denominators
through physically justified limits; verify that the multiplicative
representation is valid for each transported component.

## 3. Profile families and layer compatibility

The offline generator must support interchangeable physical formulations,
subject to their physical applicability:

| Family | Reference formulation | Initial supported application |
| --- | --- | --- |
| Uniform | Existing depth-averaged closure; exact reference behavior. | All existing configurations. |
| Keim and de' Michieli Vitturi | Logarithmic speed with the applicable upper constant-speed region and stratified solid concentrations; class-dependent settling. | Dilute gas-particle flows. |
| Cerminara, Brosch and Lube | Power-Gaussian speed and generalized exponential concentration profiles, with prescribed shape parameters. | Dilute gas-particle flows. |
| Biagioli et al. | Lava speed and temperature profiles, adapted to the existing sensible-energy equation. | Lava flows consistent with the assumptions of the formulation. |

Use the agreed physical formulations and document all parameters, units,
normalizations, validity ranges and boundary conditions. Distinguish the
prescribed-shape Cerminara configuration from a general state-dependent
closure, which has not been established. Do not treat illustrative prototype
parameters or unvalidated combinations as calibrated physical laws.

Biagioli is not applicable to lahars or gas-particle flows. Keim and
Cerminara are not applicable to concentrated gas-particle flows. Extending
any family to another physical regime requires separate scientific validation;
for example, Keim for a liquid-particle carrier is not initially supported.

### Layer selection and configuration checks

Select profiles independently for each layer. In two-layer simulations,
allow neither, either or both layers to use nonuniform profiles, provided
that each selected closure is compatible with its layer physics and vertical
boundary conditions. In the concentrated/dilute two-layer configuration,
L1 remains uniform and L2 may use Keim or Cerminara within the validated
table domain. A closure derived for a terrain or free-surface boundary
must not automatically be assumed valid at a mobile-layer interface.

At initialization, compare the table's declared physical requirements and
fixed parameters with the existing layer configuration. Reject incompatible
combinations. Use the existing authoritative configuration wherever possible;
the exact compatibility metadata and mapping to existing configuration
fields must be established by the dependency audit. Do not introduce a
redundant flow-regime flag. The check must be generic, not a dispatch on
family names in the solver.

References: [Keim and de' Michieli Vitturi (2025)](https://doi.org/10.1029/2024JB029975),
[Cerminara, Brosch and Lube](https://arxiv.org/abs/2106.14057), and
Biagioli et al., *Benchmarking a new 2.5D shallow water model for lava flows*.

## 4. Vertical boundary values

For each wet layer, provide the bottom and top values of the profiled
primitive fields:

$
a_b=a(0^+),\qquad a_t=a(h^-).
$

The canonical tabulated boundary composition consists of local volume
fractions, not mass fractions. For each boundary $r\in\{b,t\}$, provide
the following data:

$
\mathbf W_r =
(f_{u,r},T_r,\{\alpha_{s,i,r}\},\{\alpha_{g,j,r}\})
$

where $f_{u,r}$ is the dimensionless velocity-profile factor, $T_r$ is
the local temperature, and the volume fractions refer to each solid class
and each additional gas, when present. Recover the local horizontal
velocity as $\mathbf u_r=f_{u,r}\mathbf U$. Derive the remaining carrier
fraction, local mass fractions, densities and heat capacities as needed
using the existing local constitutive relationships. Do not tabulate
both mass and volume fractions independently. Boundary composition is
pointwise, unlike the integrated mass fractions of the canonical
layer primitive state.

These values are layer-local, one-sided limits. At an L1–L2 interface,
the top of L1 and the bottom of L2 need not coincide. The actual exposure
to terrain, atmosphere or another layer follows the existing local layer
geometry, including cells where only one layer is present.

Provide boundary values for future physical consumers: bottom values for
settling and basal exchange, top values for upper-boundary exchange, and
both adjacent values for interlayer interaction. Each physical law must
determine which values are appropriate; do not automatically replace means
in existing source laws. Future paired transfers must use the same accepted
conservative transfer for donor and receiver.

For uniform profiles, both boundary states represent the same physical
state throughout the layer: the velocity factors are unity, the temperatures
equal the mean temperature, and the volume fractions follow from the
existing uniform-state constitutive conversion of the integrated mass
fractions. Handle dry layers without evaluating undefined profiles.

Evaluate vertical boundary values only on demand from the local cell's
layer primitive state, for physical consumers such as future exchange
laws. Do not store persistent boundary-value grid fields. Vertical layer
boundaries are distinct from numerical faces between horizontal grid
cells: do not reconstruct, interpolate or evaluate bottom/top data at
numerical faces or during horizontal flux assembly.

## 5. Offline generation and common table contract

Use one standalone Fortran generator, independent of the simulation
executable. A selected family supplies the local profiles; common integration
and validation routines generate accurate reference data over a sufficiently
wide domain of primitive states and prescribed physical parameters.

The common evaluator is addressed by the canonical primitive coordinates

$
\mathbf W=(h,|\mathbf U|,\overline T,\mathbf X_s,\mathbf X_g,\ldots)
$

with the velocity direction restored separately. A generator that samples
geometrical mean solid volume fractions must obtain the corresponding
integrated mass fractions from the reference conservative integrals and
construct the tabulated representation in the canonical coordinates.
Validate this coordinate transformation and its uniqueness over the
supported domain. Its implementation must not require a family-specific
coordinate conversion at runtime. Reduced-dimensional representations
are permitted only through the common data contract.

For each sampled state compute $\mathbf Q(\mathbf W)$, the integrated
advective fluxes, $\mathbf C(\mathbf W)$ from Section 2, and the bottom and
top data in the volume-fraction representation defined in Section 4. Use analytical
integrals where available and converged numerical quadrature otherwise,
including subdivisions at profile transitions.

Construct a compact, validated tabulated representation of the common map

$$
\mathbf W\longmapsto
\left(\widehat{\mathbf Q}(\mathbf W),
      \widehat{\mathbf C}(\mathbf W),
      \widehat{\mathbf W}_b(\mathbf W),
      \widehat{\mathbf W}_t(\mathbf W)\right).
$$

Exploit analytical factors, dimensionless coordinates and reusable
species-dependent moments where justified. The data layout and interpolation
must not require a separate algorithm for each profile family. Do not impose
a full Cartesian table over all primitive variables when a lower-dimensional
representation is sufficient.

Use one shared file format and reader/writer contract, recording the axes,
units, component definitions, physical compatibility requirements, fixed
physical parameters, validity domain and
accuracy information needed to identify and validate the data. The precise
storage layout, interpolation resolution and error tolerances must be
established by offline tests.

### Validated domain

The ranges used to generate and validate a table define its physical
validity domain. The offline generator is responsible for selecting ranges
consistent with the closure, including local admissibility throughout the
vertical column. If combinations inside the axis ranges are inadmissible,
exclude them from the valid interpolation domain and represent that domain
in the common data contract. Do not interpolate across invalid regions.

The runtime checks membership in the tabulated domain using the common
metadata and coordinates; it does not duplicate physical thresholds or
implement family-specific local regime checks. No automatic transition to
uniform profiles is allowed when a state leaves the domain.

Generate tables before simulations and reuse them across runs. Do not
regenerate tables at every run or perform quadrature in the simulation.
Fit and machine-learning experiments are not required runtime components.

## 6. Common runtime and state inversion

Load and validate each selected table once at initialization, including the
compatibility checks in Section 3, and share it read-only across
OpenMP threads, and keep evaluations cell-local. Uniform configurations
retain the existing analytical conversion without table overhead.

The runtime evaluator is independent of the physical profile formulas.
It provides the integrated conservative state, advective coefficients and
vertical boundary data using the same tabulated representation. Support
selective output evaluation: inversion requests conservative quantities;
horizontal numerical face evaluation requests conservative quantities
and advective coefficients; cell-local physical consumers may request
bottom and/or top data. Do not interpolate unrequested output groups.
The common evaluator and local constitutive conversions must remain
independent of the profile family.

For a nonuniform wet state, recover the composition directly:

$
X_{s,i}=Q_{s,i}/M,\qquad X_{g,j}=Q_{g,j}/M.
$

Recover the velocity direction from the integrated horizontal momentum
$\mathbf P$ when it is nonzero. Use one general inversion algorithm for the
remaining three unknowns, $h$, $|\mathbf U|$ and $\overline T$, with the
composition held fixed. The residual equations are the tabulated total
mass, momentum magnitude and sensible thermal content minus their target
conservative values.

1. Initialize the primitive state with the existing uniform-profile inversion.
2. Update the three unknowns sequentially, using the latest available values
   (Gauss–Seidel-type nonlinear iteration).
3. Evaluate the conservative residual using the same direct tabulated map.
4. Accelerate convergence with safeguarded Aitken extrapolation.
5. Accept only an admissible state satisfying the complete conservative
   residual tolerance, including the species inventories.

Use exact algebraic relations where applicable without introducing
family-specific runtime inversors. Handle zero momentum without a direction
division and preserve the existing dry-state contract. The three-unknown
reduction does not imply a three-dimensional table: composition and other
closure inputs may remain independent table coordinates.

Validate convergence, uniqueness over the supported domain, and robustness
near physical bounds. Distinguish out-of-domain intermediate inversion
trials, which may be corrected by safeguarded iteration, from a final state
for which no admissible solution can be recovered. An unresolved failure or
out-of-domain physical query requires explicit diagnostics and termination;
no silent extrapolation, clipping of the accepted state or substitution of
a uniform profile.

## 7. Integration into the existing solver

Preserve the existing finite-volume reconstruction and HP-PCCU structure.

| Location | Responsibility |
| --- | --- |
| `state/state_conversions.f90` | Common conservative-to-primitive inversion and direct primitive-to-conservative conversion. |
| Cell centers | Recover the canonical primitive state from the evolved conservative state. |
| Spatial reconstruction | Reconstruct canonical primitive components with the existing linear reconstruction and limiters; do not reconstruct the profile coefficients. |
| Numerical face states | Evaluate only $\mathbf Q^\pm$ and $\mathbf C^\pm$ from each reconstructed side; never evaluate vertical bottom/top data here. |
| Cell-local vertical boundaries | Evaluate bottom/top data on demand from the cell's canonical primitive state, independently of numerical face reconstruction. |
| `physics/equation_terms_2d.f90` | Evaluate corrected advective physical fluxes and verify characteristic bounds. |
| `spatial/hyperbolic_2d.f90`, `spatial/pccu_2d.f90` | Assemble the existing numerical flux with corrected physical fluxes and the integrated conservative jump. |

At each horizontal numerical face use

$$
\mathbf F_{n,\mathrm{adv}}^\pm
=\mathbf C^\pm\odot(U_n^\pm\mathbf Q^\pm).
$$

The numerical diffusion uses $\mathbf Q^+-\mathbf Q^-$ without multiplying
it by the coefficients. Keep the hydrostatic and nonconservative contributions
unchanged for this initial model. Use the consistent bulk density M/h,
including at reconstructed wet faces, in the existing hydrostatic and
buoyancy formulation rather than a uniform-profile density inferred from
mean primitives. This is not a new stratified pressure closure.

Audit all state-conversion callers, including initialization, boundary
conditions, source evaluation, diagnostics and REAL/COMPLEX paths. Include
`state_physical.f90` constructors, refresh operations and specialized
property evaluators, composition and mixture helpers, and any direct
recovery of temperature, velocity or density from conservative quantities.
These paths must consume the same canonical conversion contract rather
than independently recover uniform-profile properties. Preserve the
existing layer ownership, input semantics and physical source laws;
review the meaning of each derived property used by those laws.

## 8. Characteristic speeds and numerical consistency

Changing the conservative map and advective fluxes changes the flux Jacobian.
Analyze the modified directional system, using

$$
\frac{\partial\mathbf F_n}{\partial\mathbf Q}
=\frac{\partial\mathbf F_n}{\partial\mathbf W}
 \left(\frac{\partial\mathbf Q}{\partial\mathbf W}\right)^{-1}
$$

where the inverse exists, and include the existing nonconservative coupling
when assessing the complete characteristic system. Verify the HP-PCCU
wave-speed bounds and CFL policy for single- and two-layer states; retain
the current bounds only if justified. Establish an efficient bound evaluation
if corrections are needed. Do not assume hyperbolicity outside its verified
domain.

Ensure consistency between REAL and COMPLEX evaluations wherever used by
the solver, including differentiation through the table and state inversion.
Interpolation, domain checks and convergence safeguards must be compatible
with the required complex-step derivatives.

## 9. Repository organization

Keep the entire new profile functionality under `src/vertical_profiles/`:

```text
src/vertical_profiles/
    keim/
    cerminara/
    biagioli/
    table_generator.f90
    table_quadrature.f90
    table_validation.f90
    table_io.f90
    table_interpolation.f90
    table_inversion.f90
    README.md
```

File names are indicative. The family-specific modules contain the physical
formulations and are compiled for the offline generator only. IMEX links
only the common runtime modules; it must not depend on profile formulas
or quadrature. A new profile family satisfying the existing data contract
must require changes only to the offline generator and its data, not to
IMEX or its compilation. Share the table contract and I/O rather than
creating duplicate implementations. Keep tests under the existing `TESTS/` structure.
Follow the existing Fortran conventions and audit build dependencies.

## 10. Implementation sequence and acceptance

| Block | Deliverable and acceptance gate |
| --- | --- |
| A — Offline generator | Implement the three nonuniform families and uniform reference; define compatible configurations and validated domains; generate and validate conservative, advective and boundary data against independent references. |
| B — Runtime | Implement common I/O, compatibility and domain checks, selective evaluation and inversion; verify independent states, boundary values, full conservative residuals, multidimensional convergence and REAL/COMPLEX consistency. |
| C — Solver integration | Update all conversions and advective fluxes coherently; establish characteristic bounds before activating nonuniform profiles. |
| D — Integrated validation | Verify numerical correctness and performance in representative single- and two-layer simulations. |

Required acceptance tests:

- Exact uniform-profile recovery and analytical/manufactured reference moments.
- Independent off-grid tests of direct conversion, inverse round trips and
  corrected advective fluxes against reference integration.
- Integrated mass-fraction identities, exact solid inventory/volume-fraction
  relations, consistent bulk density, geometrical velocity and temperature
  recovery, and agreement between all state-conversion consumers.
- Dry/thin layers, zero velocity, absent species, multiple particle classes,
  packing limits, strong stratification and profile transition regions.
- Configuration compatibility and rejection of unsupported physical families;
  independent layer selection, including mixed uniform/nonuniform cases.
- Bottom/top velocity factors, temperatures and species volume fractions
  against independent profile evaluations; consistent local constitutive
  conversion, uniform-state recovery, distinct one-sided interlayer limits
  and dry-layer handling.
- Selective output evaluation: conservative-only inversion, conservative
  and advective data at numerical faces, and cell-local bottom/top queries
  without evaluating boundary data in horizontal flux assembly.
- Validated domain boundaries, invalid interior combinations, out-of-domain
  handling and inversion failure detection.
- Conservation, positivity, hydrostatic balance and valid characteristic bounds.
- REAL/COMPLEX consistency, optimized and strict/debug regressions, restart and
  OpenMP reproducibility.
- Fortran benchmarks of offline generation, runtime interpolation and full
  inversion, scaling with species count and thread count, followed by
  end-to-end solver profiling.

Earlier prototype results support the feasibility of the tabulated approach
but do not establish production accuracy or the cost of the full
multidimensional inversion. Final tolerances, table coverage, storage
representation and characteristic bounds remain validation tasks. The exact
initialization compatibility mapping must be resolved during the dependency
audit, without duplicating existing physical configuration.
Do not activate nonuniform profiles until the relevant acceptance gates pass.
