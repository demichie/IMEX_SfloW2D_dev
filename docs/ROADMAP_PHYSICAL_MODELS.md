# Physical-model roadmap — outstanding scientific work

Only uncompleted model developments are listed here. See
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
  Use direct local terminal-speed evaluation as the candidate replacement.
  The first-order complex-step terminal-speed continuation passed all
  three validation workflows at e155d23. The shared gas transport kernel
  supplies analytic density and viscosity bounds over the composition
  simplex and temperature intervals; the existing pure-air generator
  uses this same enclosure. Verify the added mixed-gas enclosure tests
  before completing the table migration. Replace the lookup and
  its upper-envelope datasets together with the loader and seed bounds.
  Preserve the analytical reduced-cell basal envelope, reject ratios
  outside the supported axis and retain speed/temperature domain checks.
  Establish certified ratio endpoints for the configured species range,
  rather than treating sampled extrema as bounds. Validate pure-air
  recovery, mixture moments, derivatives, conservative inversion and
  representative simulations, including runtime cost. Additional gases
  remain prohibited until these gates pass.
- Establish conditions for low/zero-speed wet Keim states, broader
  multidimensional and wet/dry flows, other source treatments and
  rheologies. No artificial speed floor or automatic uniform fallback.
- Assess missing mechanical-energy closure and full characteristic
  derivatives. Do not change momentum drag to enforce equality of the
  reduced kinetic loss and prescribed stress work. The currently accepted
  limited Keim implementation does not require more parameter sweeps.
- Cerminara: resolve the physical resistance closure and applicability
  before reactivation. Validate the mass-fraction profile, normalization,
  independent integration, admissible domain, stress/energy consistency
  and benchmark against the reference. The retained internal source
  kernels are described in [the family reference](../src/vertical_profiles/cerminara/README.md).
  Neither the public generator nor the solver may select it yet.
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
