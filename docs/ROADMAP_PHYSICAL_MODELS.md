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

The accepted mixed-gas Keim implementation is recorded in the
[verification record](VERIFICATION_AND_VALIDATION.md#mixed-gas-keim-full-solver-activation).
Its computational optimization is tracked separately in the
[HPC roadmap](ROADMAP_HPC.md#vertical-profile-performance); it is not
an outstanding physical-model acceptance task.

- Compare the implemented gas-transport correlations (Sutherland for
  air/CO2, IAPWS dilute-gas term for H2O and Wilke mixing) against
  independent transport data within their physical domain. The
  numerical mixed-gas application regression, including its uniform
  ternary control, is accepted in the tested domain; see the
  [verification record](VERIFICATION_AND_VALIDATION.md#mixed-gas-keim-full-solver-activation).
  Other gas species remain outside the variable-viscosity validation scope.
- Treat Darcy separately: its current air-specific compressibility
  and density assumptions must be assessed before changing its physics.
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
