# Physical-model roadmap — outstanding scientific work

Active outstanding model developments and explicitly suspended research are listed here. See
[Current architecture](CURRENT_ARCHITECTURE.md) for what is implemented.
No proposed physics is enabled by this roadmap.

## Coupled layers

- Evaluate the real/complex characteristic spectrum and density/shear
  states in representative wet/wet simulations. Establish the applicable
  domain of the conditional total-depth bound; do not introduce a
  hyperbolicity repair or an ad hoc density/shear threshold without a
  separate scientific decision.
- Compare mean-donor and prescribed lifted parcel concentration, and the
  two carrier policies, in otherwise identical runs. Quantify upper-layer
  solids, gas inventory, mass flux, packing and runout; calibrate against
  appropriate analytical, laboratory or field evidence.
- Validate downward carrier accompaniment, simultaneous gross settling
  and elutriation and packing-limited transfers in concentrated/dilute
  pairs. Study physical parameter sensitivity, not merely completion.
- Test thermodynamic admissibility of unequal-density carrier transfers,
  ideal-gas density, sensible heat and recipient volume interpretation.
  Source antisymmetry alone is not compressible thermodynamic closure.
- Study group-order and time/grid-refinement sensitivity for external
  deposition, air entrainment, interlayer exchange and buoyancy removal,
  using the integrated conservation diagnostic and appropriate independent
  source integrals. Do not alter source ordering without a decision.
- The accepted no-heating Chézy drag approximation is not a pending task.

## Vertical profiles and gas-particle rheology

- Verify the uniform gas-particle transport implementation for air,
  water vapour and optional CO2: Sutherland for air/CO2, the IAPWS
  dilute-gas term for H2O and Wilke dynamic-viscosity mixing. The
  [gas transport implementation](../src/physics/gas_transport/README.md)
  uses explicit additional-species laws, the existing equation-of-state
  density, and preserves the constant-viscosity mode. Complete strict
  and optimized application verification. The three validation workflows
  passed at 70d7070; the offline sensitivity study quantifies the diameter,
  temperature and composition effects on terminal speed in the
  [verification record](VERIFICATION_AND_VALIDATION.md). Independent
  transport-data comparisons and representative full-solver mixture
  simulations remain outstanding. Other gas species remain outside
  the variable-viscosity validation scope.
- Treat Darcy separately: its current air-specific compressibility
  and density assumptions must be assessed before changing its physics.
- Extend Keim settling dependence to temperature and gas composition,
  retaining shared thickness/settling-ratio moments for vertically
  homogeneous gas composition and temperature. Replace the air-specific
  temperature-only settling lookup and conservative upper envelope.
  The terminal-speed complex-step continuation and analytic gas
  transport enclosures passed all three validation workflows at
  e155d23 and 271470a, respectively. A test-only packed triangular
  composition/temperature lookup substantially outperformed direct
  repeated evaluation in the extracted-kernel study, including
  the generic conservative inverse (see
  [verification record](VERIFICATION_AND_VALIDATION.md)).
  The generalized auxiliary lookup now uses a packed regular simplex
  (one vertex, a segment mesh or a triangular mesh) with a shared
  REAL/COMPLEX stencil and local analytic transport enclosures.
  The generator and runtime reader use the same schema; the moment
  axes remain thickness and settling ratio. Mixed-gas sampling checks
  both speed values and scaled slopes; the slope tolerance is a
  separate numerical input, not a physical uncertainty bound.
  The production-linked table generation, pure/trace gas, composition
  derivatives, Cartesian inversion and off-grid regressions passed
  all three workflows at 081741c. Existing Keim tables require the
  new mandatory composition metadata. The simulation-level additional-
  gas guard is removed; all other source, geometry and packing
  restrictions remain. The full-solver matrix now exercises air,
  binary H2O/CO2 and ternary mixtures, with a matched uniform ternary
  control, closed species and thermal budgets, homogeneous Newton
  drag and 1/4-thread comparisons. Complete and record the results
  of these application regressions and repeat timing measurements
  on a representative local machine before closing this milestone.
  No sampled extrema are used as conservative bounds.
- Establish conditions for low/zero-speed wet Keim states, broader
  multidimensional and wet/dry flows, other source treatments and
  rheologies. No artificial speed floor or automatic uniform fallback.
- Assess missing mechanical-energy closure and full characteristic
  derivatives. Do not change momentum drag to enforce equality of the
  reduced kinetic loss and prescribed stress work. The currently accepted
  limited Keim implementation does not require more parameter sweeps.
- For nonuniform coupled layers, develop validated mobile-interface
  closures before coupling profiles. The prospective configuration with
  uniform L1 and nonuniform L2 is not a current capability. Do not assume
  that a fixed rough-bed or free-surface law applies at a moving interface.

## Lava and immobile deposits

The accepted Biagioli analytic profile, basal contact, deposition and
deposit evolution require no additional scientific acceptance campaign
beyond the defined fixed protocol. The fixed-terrain Etna-Biagioli
application budget has been accepted (see
[verification evidence](VERIFICATION_AND_VALIDATION.md)). The local diagnostic and interlayer performance comparisons concern
separate non-lava workloads and do not establish lava performance.

Separate future developments require explicit scientific decisions:
vertically variable viscosity, latent heat or phase change, deposit
atmospheric cooling, resolved transient ground diffusion, remobilization
or erosion of lava deposits, nonuniform mobile-layer thermal interfaces
and field calibration. Assess thin hot deposit/sequential contact
stability if an actual numerical deficiency is demonstrated; do not
alter the currently accepted integration merely to impose an
unmotivated timestep restriction. Preserve the permanent geometric
source-cell closure and paired conservative transfers.

## Suspended research — Cerminara

Development is suspended until a published scientific work associates
the vertical profiles with a physically consistent friction/resistance
closure. Do not design an ad hoc friction law to enable the existing
profiles. Keep the retained internal source kernels and development
tests (see [family reference](../src/vertical_profiles/cerminara/README.md))
and their Doxygen development status. Neither the public generator nor
the solver may select this family; exclude it from user-facing model
documentation and active development/acceptance milestones.
