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
- Use geometrical depth averages as primitive variables. For each wet layer,
  define the normalized vertical coordinate $\xi=z/h$ measured from its base.
- The horizontal velocity direction is constant throughout each layer:
  $\mathbf u(z)=f_u(\xi)\mathbf U$, where $\mathbf U$ is the mean velocity,
  $f_u\geq0$ and $\int_0^1 f_u\,d\xi=1$. Different layers may have different
  horizontal directions.
- Normalize temperature and solid profiles consistently with their prescribed
  means and enforce local physical admissibility, including packing limits.
- Profile parameters must be prescribed or determined by an explicit local
  physical closure, not treated as additional unknowns without closure.
- Uniform profiles must recover the existing solver. Handle dry layers,
  vanishing species and zero momentum without singular operations.

The first implementation changes the state conversions and advective fluxes
only, with characteristic-speed corrections if required. Retain the current
hydrostatic formulation, nonconservative terms and physical source laws.
Changes to those laws are outside the scope of this roadmap.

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

## 3. Profile families

The offline generator must support interchangeable physical formulations:

| Family | Reference formulation |
| --- | --- |
| Uniform | Existing depth-averaged closure; exact reference behavior. |
| Keim and de' Michieli Vitturi | Logarithmic speed with the applicable upper constant-speed region and stratified solid concentrations; class-dependent settling. |
| Cerminara, Brosch and Lube | Power-Gaussian speed and generalized exponential concentration profiles, with prescribed shape parameters for the initial dilute-flow configuration. |
| Biagioli et al. | Lava speed and temperature profiles, adapted to the existing sensible-energy equation. |

Use the agreed physical formulations and document all parameters, units,
normalizations, validity ranges and boundary conditions. Distinguish the
prescribed-shape Cerminara configuration from a general state-dependent
closure, which has not been established. Do not treat illustrative prototype
parameters or unvalidated combinations as calibrated physical laws.

References: [Keim and de' Michieli Vitturi (2025)](https://doi.org/10.1029/2024JB029975),
[Cerminara, Brosch and Lube](https://arxiv.org/abs/2106.14057), and
Biagioli et al., *Benchmarking a new 2.5D shallow water model for lava flows*.

## 4. Offline generation and common table contract

Use one standalone Fortran generator, independent of the simulation
executable. A selected family supplies the local profiles; common integration
and validation routines generate accurate reference data over a sufficiently
wide domain of primitive states and prescribed physical parameters.

For each sampled state compute $\mathbf Q(\mathbf W)$, the integrated
advective fluxes, and $\mathbf C(\mathbf W)$ from Section 2. Use analytical
integrals where available and converged numerical quadrature otherwise,
including subdivisions at profile transitions.

Construct a compact, validated tabulated representation of the common map

$$
\mathbf W\longmapsto
\left(\widehat{\mathbf Q}(\mathbf W),
      \widehat{\mathbf C}(\mathbf W)\right).
$$

Exploit analytical factors, dimensionless coordinates and reusable
species-dependent moments where justified. The data layout and interpolation
must not require a separate algorithm for each profile family. Do not impose
a full Cartesian table over all primitive variables when a lower-dimensional
representation is sufficient.

Use one shared file format and reader/writer contract, recording the axes,
units, component definitions, physical parameters, validity domain and
accuracy information needed to identify and validate the data. The precise
storage layout, interpolation resolution and error tolerances must be
established by offline tests.

Generate tables before simulations and reuse them across runs. Do not
regenerate tables at every run or perform quadrature in the simulation.
Fit and machine-learning experiments are not required runtime components.

## 5. Common runtime and state inversion

Each layer selects its own profile configuration and compatible table.
Load and validate tables once at initialization, share them read-only across
OpenMP threads, and keep evaluations cell-local. Uniform configurations
retain the existing analytical conversion without table overhead.

The runtime evaluator is independent of the physical profile formulas.
It returns the integrated conservative state and advective coefficients
using the common tabulated representation.

For nonuniform profiles, use one general conservative-to-primitive
inversion algorithm:

1. Initialize the primitive state with the existing uniform-profile inversion.
2. Update primitive variables sequentially, using the latest available values
   of the other variables (Gauss–Seidel-type nonlinear iteration).
3. Evaluate the conservative residual using the same direct tabulated map.
4. Accelerate convergence with safeguarded Aitken extrapolation.
5. Accept only an admissible state satisfying the complete conservative
   residual tolerance.

Exploit exact algebraic relations where applicable, without introducing
family-specific runtime inversors. The fixed velocity direction permits
recovery of the velocity magnitude separately from its direction.

Validate convergence, uniqueness over the supported domain, and robustness
near physical bounds. Define explicit behavior for invalid tables,
out-of-domain queries and failed inversions before activation; no silent
extrapolation or substitution of a uniform profile.

## 6. Integration into the existing solver

Preserve the existing finite-volume reconstruction and HP-PCCU structure.

| Location | Responsibility |
| --- | --- |
| `state/state_conversions.f90` | Common conservative-to-primitive inversion and direct primitive-to-conservative conversion. |
| Cell centers | Recover the primitive means from the evolved conservative state. |
| Spatial reconstruction | Reconstruct primitive means with the existing linear reconstruction and limiters; do not reconstruct the profile coefficients. |
| Interface states | Evaluate the table separately for each reconstructed side to obtain $\mathbf Q^\pm$ and $\mathbf C^\pm$. |
| `physics/equation_terms_2d.f90` | Evaluate corrected advective physical fluxes and verify characteristic bounds. |
| `spatial/hyperbolic_2d.f90`, `spatial/pccu_2d.f90` | Assemble the existing numerical flux with corrected physical fluxes and the integrated conservative jump. |

At each interface use

$$
\mathbf F_{n,\mathrm{adv}}^\pm
=\mathbf C^\pm\odot(U_n^\pm\mathbf Q^\pm).
$$

The numerical diffusion uses $\mathbf Q^+-\mathbf Q^-$ without multiplying
it by the coefficients. Keep the hydrostatic and nonconservative contributions
unchanged for this initial model.

Audit all state-conversion callers, including initialization, boundary
conditions, source evaluation, diagnostics and REAL/COMPLEX paths. Preserve
the existing layer ownership and input semantics.

## 7. Characteristic speeds and numerical consistency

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

## 8. Repository organization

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
or quadrature. Share the table contract and I/O rather than creating duplicate
implementations. Keep tests under the existing `TESTS/` structure.
Follow the existing Fortran conventions and audit build dependencies.

## 9. Implementation sequence and acceptance

| Block | Deliverable and acceptance gate |
| --- | --- |
| A — Offline generator | Implement the three nonuniform families and uniform reference; generate and validate common tables against independent integrations. |
| B — Runtime | Implement common I/O, interpolation and inversion; verify independent states, full conservative residuals, multidimensional convergence, domain coverage and REAL/COMPLEX consistency. |
| C — Solver integration | Update all conversions and advective fluxes coherently; establish characteristic bounds before activating nonuniform profiles. |
| D — Integrated validation | Verify numerical correctness and performance in representative single- and two-layer simulations. |

Required acceptance tests:

- Exact uniform-profile recovery and analytical/manufactured reference moments.
- Independent off-grid tests of direct conversion, inverse round trips and
  corrected advective fluxes against reference integration.
- Dry/thin layers, zero velocity, absent species, multiple particle classes,
  packing limits, strong stratification and profile transition regions.
- Table compatibility, out-of-domain handling and inversion failure detection.
- Conservation, positivity, hydrostatic balance and valid characteristic bounds.
- REAL/COMPLEX consistency, optimized and strict/debug regressions, restart and
  OpenMP reproducibility.
- Fortran benchmarks of offline generation, runtime interpolation and full
  inversion, scaling with species count and thread count, followed by
  end-to-end solver profiling.

Earlier prototype results support the feasibility of the tabulated approach
but do not establish production accuracy or the cost of the full
multidimensional inversion. Final tolerances, table coverage, storage
representation and characteristic bounds remain validation tasks.
Do not activate nonuniform profiles until the relevant acceptance gates pass.
