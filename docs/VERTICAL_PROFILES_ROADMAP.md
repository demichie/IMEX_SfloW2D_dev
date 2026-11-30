# Vertical-profile architecture — implementation roadmap

**Status:** architecture and conservation contracts planned; profile laws and
their quantitative calibration remain subject to explicit scientific review.
No vertical-profile solver or persistent vertical mesh is implemented yet.
Implement the shared profile architecture **before** the new basal thermal
conduction and deposit-cooling source; see
[LAVA_DEPOSIT_THERMAL_ROADMAP.md](LAVA_DEPOSIT_THERMAL_ROADMAP.md).

## 1. Scope and invariants

- Provide one common, layer-aware and cell-local framework for vertical
  profiles of **horizontal velocity**, **solid concentration for each size
  class**, and **temperature**. Other physical fields may be supported only
  where a specific closure needs them; do not create unused generic fields.
- Keep the governing equations and canonical depth-integrated state
  `q/qp(component,layer,x,y)` unchanged. Profiles are **derived reconstructions**
  of that state, not independent degrees of freedom, stored 3-D arrays,
  additional transported variables or synchronized copies.
- Use `z` measured upward from the base of each mobile layer, with
  `0 <= z <= h`; handle `h=0` without divisions or fictitious profiles.
  The layer's own basal/interface conditions apply; do not assume both
  layers contact terrain or atmosphere.
- Maintain one canonical configuration for each selected physical closure.
  Reconstruct only when needed and pass profiles or their moments through
  existing local physical kernels. Do not extend the Lie workset, alter
  spatial discretization or add a new solver path merely to support profiles.
- **Uniform-profile fallback** is the reference behavior: unless an
  explicitly configured closure is activated, calculations must reproduce
  the current depth-averaged solver, including source ordering and input
  semantics.

## 2. Local reconstruction and mathematical operations

For a field `a(z)`, the profile's reconstruction must reproduce its
authoritative depth average or the appropriate conserved weighted moment:

```text
mean(a) = (1/h) * integral_0^h a(z) dz,  h > 0
integral_0^h rho(z) dz              = conservative mass per area
integral_0^h rho(z)*u(z) dz         = conservative x momentum per area
integral_0^h rho(z)*v(z) dz         = conservative y momentum per area
```

For nonuniform composition and temperature, require consistency with the
**existing mixture constitutive equations and sensible-energy definition**;
do not assume that independently normalized profiles automatically conserve
mass, momentum and energy. Keep each species/class nonnegative, bound total
volume fractions by the physical packing constraints, and preserve the
correct depth-integrated species inventories. A reconstructed temperature
must not change the stored conservative thermal energy simply by being
evaluated.

Expose a small set of cell-local operations, shared among the profile
families: evaluation at a height or interface, integrals over `[z_a,z_b]`,
full-column moments, and physically required interface/basal values.
Use exact integrals for supported analytic/piecewise profiles; use a
validated quadrature only where necessary. Avoid separate, inconsistent
integration formulas in mass exchange, rheology and thermal laws.
REAL/COMPLEX versions are required **where** a selected source enters
Newton/complex-step differentiation.

## 3. Physical consumers and conservation

- **Mass exchange / deposition:** use the donor profile over the actually
  accepted transferred thickness. For basal lava immobilization,
  `Delta_E_deposit = rho_l*c_p_l * integral_0^Delta_h T(z) dz`;
  subtract the identical energy from mobile lava. For full transfer the
  integral must equal the pre-transfer mobile sensible-energy inventory.
- **Interlayer and external exchange:** sample or integrate donor velocity,
  concentration and temperature using the physical exchange location and
  accepted mass amount. Paired exchanges must conserve the relevant
  transferred species, momentum and sensible energy, without mixing layer
  coordinates or spending newly received material twice.
- **Rheology, stresses and source terms:** use reconstructed interface or
  vertical moments only where the chosen physical law explicitly requires
  them. Do not silently substitute a profile evaluation for a depth average.
- **Basal conduction:** use the same mobile temperature profile and its
  depth-average/basal relationship as the thermal roadmap. The deposit
  remains one immobile mean-temperature inventory, not a vertical mesh.
  Implement the existing agreed frozen-deposit source methods only after
  the profile calculations are validated.
- **Spatial operator:** do not change finite-volume fluxes, hydrostatic
  reconstruction or characteristic/CFL bounds without a separately
  justified physical and numerical decision.

## 4. Ownership, implementation and rollout

- Implement local profiles inside a focused `src/physics/vertical_profiles/`
  family (final names to follow existing repository conventions). Keep
  reconstruction/integral kernels independent of grid indices, OpenMP,
  NetCDF and the Lie scheduler. Reuse shared quadrature code only when
  numerical integration is actually necessary.
- The canonical layer configuration selects the profile model and owns
  its coefficients. Cell state supplies its current depth averages,
  thickness, species and thermal information; profiles remain temporary.
  Preserve separate source-specific methods and existing REAL/COMPLEX
  consistency. No permanent 3-D state, duplicate NAMELIST architecture,
  extra restart payload or separate vertical time integrator.
- First implement and test the complete **common framework** for velocity,
  polydisperse concentration and temperature, with uniform reconstruction
  and defined physical/model-specific extensions. Then integrate accepted
  nonuniform laws into the consumers that need them, beginning with
  profile-consistent deposition energy. Only then add basal conduction
  and independent deposit thermal evolution.
- Leave data-driven/ML closures and sub-grid corrections as **future,
  separate scientific extensions**; their existence does not justify
  inference infrastructure or placeholder abstractions now.

## 5. Acceptance and outstanding scientific choices

**Required tests:** uniform-profile identity; exact depth averages and
weighted conservative moments; piecewise/interface values and partial/full
column integrals; dry/thin layers; one/two layers and isolated L1/L2;
admissible polydisperse fractions; deposited mass/momentum/energy budgets;
REAL/COMPLEX equality where needed; reproducibility under OpenMP;
restart/NetCDF unchanged when profiles are disabled; optimized and
strict/debug regressions. Use independent analytic or manufactured
reference profiles rather than self-consistency alone.

**Still requiring a physical specification before activating nonuniform
models:** the exact velocity law(s), class-dependent solid-concentration
law(s), temperature laws beyond the agreed Biagioli-style basal
piecewise-linear layer, and the constitutive assumptions used for mixed
weighted moments. Parameter ranges, boundary/interface conditions and
when each law is valid must be documented and tested individually.
Do not invent empirical formulas or claim those choices were previously
fixed when their exact definitions are unavailable.

**Implementation gate:** common framework and uniform fallback verified,
then scientifically selected profile laws verified, then
[Lava deposit thermal conduction](LAVA_DEPOSIT_THERMAL_ROADMAP.md).
