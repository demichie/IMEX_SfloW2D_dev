# Scientific naming conventions

This document is the authoritative vocabulary for scientific identifiers in
IMEX-SfloW2D. It complements the mandatory [Fortran style guide](FORTRAN_STYLE.md).
Use the same name for the same quantity throughout the production source,
including local variables, dummy arguments, shared include kernels and REAL
and COMPLEX implementations. A name must retain its meaning, units,
representation and time level wherever it is used.

The vocabulary is normative for new and modified code. The dedicated
source-readability consolidation is recorded in
[Verification and validation](VERIFICATION_AND_VALIDATION.md#scientific-readability-consolidation-2026-12-07).
It does not assert perfect uniformity of every existing identifier and is
not a specification of new physical equations.

## General rules

- Prefer short conventional mathematical symbols for physical quantities
  and descriptive names for algorithms, procedures, workspaces and data
  structures. Long expanded English names must not obscure equations.
- Construct qualified names from the canonical base name and the standard
  suffixes below. Use underscores consistently.
- Give every declaration, including each dummy argument, an individual
  preceding Doxygen comment specifying the physical or numerical meaning,
  units and representation. Retain the corresponding directed `@param`
  entries in procedure headers, as specified in the style guide.
- Use identical names in corresponding REAL and COMPLEX scopes. Do not
  add a type prefix merely to distinguish numerical types. A qualifier such
  as `_unperturbed` is meaningful when the real reference state and its
  complex continuation coexist.
- Fortran is case insensitive. Case alone must never distinguish quantities;
  retain the documented spelling for readability. For example, use
  `mod_vel_hor` and `mod_vel_tot`, not `u` and `U`; use `I_num`
  for inertial number to avoid confusion with loop index `i`.
- Do not silently change a physical meaning to match a preferred name.
  Preserve distinct physical quantities, reference states, signs, units,
  time levels and normalizations.
- Keep established mathematical notation in self-contained analytic kernels
  where it makes the derivation easier to recognize. Explain the symbols
  locally. Do not introduce ambiguous abbreviations in general physics code.
- Preserve NAMELIST compatibility and established external data contracts.
  Existing names in configuration, state and public interfaces require
  a dependency audit before migration. Never maintain redundant state
  or wrapper interfaces solely to accommodate a rename.
- Renaming must preserve formulas, evaluation order, numerical safeguards,
  source splitting, physical admissibility and OpenMP ownership.
- Extend this document when a genuinely new quantity needs a canonical
  name; first check that an equivalent quantity is not already defined here.

## 1. Geometry and fundamental quantities

| Identifier | Meaning | Units |
| --- | --- | --- |
| `h` | Flow thickness | m |
| `h_dep` | Thickness of the immobile deposit | m |
| `B` | Substrate elevation | m |
| `eta` | Free-surface elevation | m |
| `Bprime_x` | First bed-elevation derivative with respect to x | 1 |
| `Bprime_y` | First bed-elevation derivative with respect to y | 1 |
| `Bsecond_xx` | Second bed-elevation derivative with respect to x | 1/m |
| `Bsecond_xy` | Mixed second bed-elevation derivative | 1/m |
| `Bsecond_yy` | Second bed-elevation derivative with respect to y | 1/m |
| `grav_coeff` | Geometrical gravity correction factor | 1 |
| `a_curv` | Curvature acceleration | m/s2 |
| `g` | Gravitational acceleration | m/s2 |
| `g_prime` | Reduced gravity; document the sign convention | m/s2 |
| `dx`, `dy` | Horizontal cell dimensions | m |
| `cell_area` | Horizontal cell area | m2 |
| `cell_fract` | Fraction of the cell covered by bottom circular injection | 1 |
| `cell_fissure_fract` | Cell coverage fractions by fissure | 1 |
| `arc_perim` | Normalized lateral source arc length assigned to a cell | m |
| `arc_n_x`, `arc_n_y` | Cartesian components of the lateral injection direction | 1 |
| `t` | Time | s |
| `dt` | Time interval or time step | s |

## 2. Velocity and wave propagation

| Identifier | Meaning | Units |
| --- | --- | --- |
| `u`, `v` | Cartesian horizontal velocity components | m/s |
| `w` | Vertical velocity component | m/s |
| `vel` | Velocity vector; document its components | m/s |
| `mod_vel_hor` | Horizontal velocity magnitude | m/s |
| `mod_vel_tot` | Total velocity magnitude including the slope-induced vertical component | m/s |
| `mod_vel_hor_sq` | Squared horizontal velocity magnitude | m2/s2 |
| `mod_vel_tot_sq` | Squared total velocity magnitude | m2/s2 |
| `mod_vel_hor_max` | Maximum horizontal velocity magnitude over time | m/s |
| `vel_ratio` | Ratio of total to horizontal velocity magnitude | 1 |
| `vel_normal` | Signed velocity component normal to a cell face | m/s |
| `vel_tangent` | Signed tangential velocity component | m/s |
| `vel_slip` | Magnitude of relative interlayer velocity | m/s |
| `w_s_terminal` | Terminal settling speed from the selected drag law, before concentration-dependent hindrance | m/s |
| `w_s` | Settling speed used by the selected process | m/s |
| `u_star` | Friction velocity | m/s |
| `celerity` | Wave celerity | m/s |
| `lambda_min`, `lambda_max` | Minimum and maximum characteristic speeds | m/s |

Do not confuse horizontal and total speeds, signed components and
magnitudes, or squared speeds and speeds. Use the suffix `_sq` for a
squared magnitude; it is not a second velocity component. The canonical velocity magnitude
names replace ambiguous uses of `mod_vel`, `flow_speed` and
`horizontal_speed` only after their meanings have been checked.

## 3. Density

| Identifier | Meaning | Units |
| --- | --- | --- |
| `rho` | Density when the material is unambiguous | kg/m3 |
| `rho_m` | Bulk mixture density | kg/m3 |
| `rho_c` | Carrier density | kg/m3 |
| `rho_s` | Solid material density, by class if applicable | kg/m3 |
| `rho_g` | Gas density; identify the gas phase or individual species | kg/m3 |
| `rho_l` | Liquid density | kg/m3 |
| `rho_a` | Ambient air density | kg/m3 |
| `rho_fluid_settling` | Effective fluid density in the settling law (carrier or lahar mixture) | kg/m3 |
| `inv_rho_m`, `inv_rho_c` | Reciprocal mixture and carrier densities | m3/kg |
| `delta_rho` | Density difference; document subtraction order | kg/m3 |
| `rho_ratio` | Density ratio; document numerator and denominator | 1 |

## 4. Composition

Use `x` for mass fractions and `alpha` for volume fractions. All
fractions below are dimensionless. Specify the denominator, particularly
when a fraction is normalized within the carrier rather than the whole
mixture. The carrier may include additional gases: its composition must
not be double counted in mixture closure.

| Identifier | Meaning |
| --- | --- |
| `x_s` | Solid mass fractions by class |
| `x_g` | Additional-gas mass fractions by species |
| `x_c` | Carrier mass fraction; identify the carrier represented by the closure |
| `x_l` | Liquid mass fraction |
| `x_s_tot` | Total solid mass fraction |
| `x_g_tot` | Total additional-gas mass fraction |
| `x_explicit_tot` | Sum of all explicitly transported solid and additional-gas mass fractions |
| `x_explicit_tot_complex` | Complex sum retaining the composition-normalization derivative |
| `x_gas_phase` | Total gas-phase mass fraction, including the base gas and all additional gases |
| `x_gas_species` | Mass fractions of all gas species on a common scale, base gas first; not necessarily normalized |
| `alpha_s` | Solid volume fractions by class |
| `alpha_g` | Additional-gas volume fractions by species |
| `alpha_c` | Carrier volume fraction; identify the carrier represented by the closure |
| `alpha_l` | Liquid volume fraction |
| `alpha_s_tot` | Total solid volume fraction |
| `alpha_g_tot` | Total additional-gas volume fraction |
| `alpha_max` | Maximum admissible solid volume fraction |
| `alpha_hindrance` | Solid volume fraction at which the selected hindrance factor vanishes |
| `mole_frac` | Mole fraction |
| `porosity` | Porosity |

Do not use unqualified `solid_fraction` where the mass/volume
representation is ambiguous. For fractions normalized within the carrier,
add a meaningful qualifier when both normalizations occur in the same scope.

The cell-local `physical_state_real` and `physical_state_complex` types
use the canonical component names `x_s`, `x_g`, `alpha_s`, `alpha_g`,
`g_prime`, `p_excess` and `a_curv`. These are internal Fortran identifiers;
input variables and established output field names are not renamed by
this convention. The stochastic scalar retains its existing symbol `Zs`.

## 5. Conservative quantities

| Identifier | Meaning | Units |
| --- | --- | --- |
| `rho_h` | Mixture mass per unit horizontal area | kg/m2 |
| `rho_h_s` | Solid mass per unit horizontal area, by class | kg/m2 |
| `rho_h_g` | Additional-gas mass per unit horizontal area, by species | kg/m2 |
| `rho_h_c` | Total carrier mass per unit horizontal area | kg/m2 |
| `rho_h_c_residual` | Carrier mass inferred after subtracting all explicitly transported solid and gas inventories | kg/m2 |
| `rho_h_c_residual_rate` | Spatial outgoing mass residual for the inferred carrier inventory | kg/(m2 s) |
| `mom_x`, `mom_y` | Cartesian momentum per unit horizontal area | kg/(m s) |
| `energy` | Sensible thermal energy per unit horizontal area | J/m2 |
| `mass` | Mass | kg |
| `volume` | Volume | m3 |

The names do not prescribe uniform-profile relations for momentum or
thermal energy. Use the actual conservative and primitive maps defined
by the selected closure.

## 6. Thermal and thermodynamic quantities

| Identifier | Meaning | Units |
| --- | --- | --- |
| `T` | Mean flow temperature; document the averaging convention | K |
| `T_surf` | Upper-surface temperature | K |
| `T_basal` | Basal temperature | K |
| `T_amb` | Ambient temperature | K |
| `T_ground` | Ground temperature | K |
| `T_dep` | Mean deposit temperature | K |
| `T_contact` | Frozen external temperature at the thermal contact (deposit or ground) | K |
| `T_ref` | Reference temperature | K |
| `T_eq` | Equilibrium temperature | K |
| `cp_m` | Mixture mass-specific heat capacity | J/(kg K) |
| `cp_c` | Carrier mass-specific heat capacity | J/(kg K) |
| `cp_s` | Solid mass-specific heat capacity | J/(kg K) |
| `cp_g` | Gas mass-specific heat capacity | J/(kg K) |
| `cp_l` | Liquid mass-specific heat capacity | J/(kg K) |
| `C_thermal` | Areal thermal capacity | J/(m2 K) |
| `k_thermal` | Thermal conductivity | W/(m K) |
| `R_thermal` | Areal thermal resistance | m2 K/W |
| `flux_atm` | Atmospheric heat flux | W/m2 |
| `flux_basal` | Basal heat flux | W/m2 |
| `emissivity` | Emissivity | 1 |
| `sigma_SB` | Stefan-Boltzmann constant | W/(m2 K4) |
| `L_vap` | Latent heat of vaporization | J/kg |
| `R_gas` | Specific gas constant | J/(kg K) |

Always distinguish mass-specific heat capacity from areal thermal
capacity. Document heat-flux signs and boundary orientation.

## 7. Rheology and stresses

| Identifier | Meaning | Units |
| --- | --- | --- |
| `mu` | Friction coefficient | 1 |
| `mu_dyn` | Dynamic viscosity | Pa s |
| `nu` | Kinematic viscosity | m2/s |
| `inv_nu` | Reciprocal kinematic viscosity | s/m2 |
| `inv_nu_settling` | Reciprocal effective kinematic viscosity in the settling law | s/m2 |
| `tau` | Shear stress | Pa |
| `tau_basal` | Basal shear stress | Pa |
| `tau_yield` | Yield stress | Pa |
| `tau_fric` | Frictional shear stress | Pa |
| `tau_visc` | Viscous shear stress | Pa |
| `tau_turb` | Turbulent shear stress | Pa |
| `tau_inter` | Interfacial shear stress | Pa |
| `sigma_n` | Normal stress | Pa |
| `sigma_v` | Vertical stress | Pa |
| `sigma_n_eff` | Effective normal stress | Pa |
| `sigma_v_eff` | Effective vertical stress | Pa |
| `shear_rate` | Shear strain rate | 1/s |
| `a_normal` | Normal acceleration | m/s2 |
| `constant_drag` | Constant drag coefficient | model dependent |
| `linear_drag` | Linear drag coefficient | model dependent |
| `quadratic_drag` | Quadratic drag coefficient | model dependent |

Reserve `eta` for free-surface elevation, not viscosity.
Distinguish stress from momentum source rates and acceleration.
Specify drag coefficient units according to the particular scalar
evolution equation or constitutive law.

## 8. Particles and dimensionless numbers

| Identifier | Meaning | Units |
| --- | --- | --- |
| `d_s` | Particle diameter | m |
| `d32` | Sauter mean diameter | m |
| `sphericity` | Particle sphericity | 1 |
| `C_drag` | Particle drag coefficient | 1 |
| `settling_factor` | Settling correction factor | 1 |
| `hindered_exponent` | Hindered-settling exponent | 1 |
| `Re` | Reynolds number | 1 |
| `Fr` | Froude number | 1 |
| `Ri` | Richardson number | 1 |
| `I_num` | Inertial number | 1 |
| `St` | Stokes number | 1 |
| `Shields` | Shields parameter | 1 |
| `Rouse` | Rouse number | 1 |

The settling velocity names are defined in Section 2; retain the
distinction between the terminal speed from the selected drag law (which
may include the collective drag correction) and the speed after any
separate concentration-dependent hindrance.
Document the length, velocity and fluid properties used to form each
dimensionless number.

## 9. Pore pressure and Darcy relaxation

| Identifier | Meaning | Units |
| --- | --- | --- |
| `p` | Pressure | Pa |
| `p_excess` | Excess pore pressure | Pa |
| `p_amb` | Ambient atmospheric pressure | Pa |
| `p_hydro` | Hydrostatic pressure | Pa |
| `permeability` | Intrinsic permeability | m2 |
| `D_p` | Pressure diffusivity | m2/s |
| `gas_mobility` | Gas mobility as defined by the particular closure | model dependent |
| `gas_compressibility` | Gas compressibility | 1/Pa |
| `pressure_decay_rate` | Pressure decay coefficient | 1/s |
| `inhibition` | Diffusion inhibition factor | 1 |
| `gas_mass_loss` | Integrated gas mass loss per unit horizontal area | kg/m2 |

Distinguish pressure itself from its conservative inventory and
gas-mass loss from a gas-mass loss rate.

## 10. Mass exchange and sources

| Identifier | Meaning |
| --- | --- |
| `erosion_rate` | Erosion rate |
| `deposition_rate` | Deposition rate |
| `settling_rate` | Settling rate |
| `elutriation_rate` | Elutriation rate |
| `entrainment_rate` | Entrainment rate |
| `injection_rate` | Injection rate |
| `injection_depth_rate` | Cell-area-normalized volumetric injection rate before temporal weighting [m/s] |
| `vaporization_rate` | Vaporization rate |
| `mass_rate` | Mass change rate |
| `energy_rate` | Energy change rate |
| `momentum_rate` | Momentum change rate |
| `dB_dt` | Bed-elevation change rate [m/s] |
| `dh_dt` | Flow-thickness change rate [m/s] |
| `inventory` | Available inventory |
| `transfer` | Paired transfer record |

The suffix `_rate` alone does not determine units. Specify whether the
quantity is a thickness rate, volume rate, areal mass rate, or another
rate; add a material or representation qualifier when distinct rates
coexist. Document transfer directions, signs and donor/recipient
conservation. Never conflate an integrated increment with a rate.

## 11. Vertical profiles

| Identifier | Meaning | Units |
| --- | --- | --- |
| `z` | Vertical coordinate | m |
| `z_norm` | Normalized vertical coordinate | 1 |
| `profile_weight` | Weight blending uniform and nonuniform profiles | 1 |
| `settling_ratio` | Nominal terminal settling speed divided by geometrical mean flow speed | 1 |
| `settling_ratio_upper` | Upper-envelope settling-to-flow speed ratio | 1 |
| `bulk_moments` | Integrated profile moment factors | per definition |
| `boundary_factors` | Profile factors at layer boundaries | 1 |
| `flux_coeff_m` | Total-mass advective flux correction coefficient | 1 |
| `flux_coeff_p` | Momentum advective flux correction coefficient | 1 |
| `flux_coeff_e` | Energy advective flux correction coefficient | 1 |
| `flux_coeff_s` | Solid-species mass flux correction coefficients | 1 |
| `flux_coeff_g` | Gas-species mass flux correction coefficients | 1 |
| `h_min` | Minimum reference thickness for the profile | m |
| `h_max` | Maximum supported profile thickness | m |
| `transition_ratio` | Uniform-to-nonuniform profile transition ratio | 1 |
| `T_integral` | Vertical temperature integral | K m |

Use `flux_coeff_` for advective profile corrections, not the
`C_` prefix. Mathematical documentation may retain the conventional
symbols $C_M$, $C_P$, $C_E$, $C_S$ and $C_G$ with an explicit mapping
to these Fortran identifiers. Use the actual profile definitions from
the [architecture reference](CURRENT_ARCHITECTURE.md); for example, the
mass coefficient can also enter the conservative momentum map.
Do not confuse flux coefficients with intermediate profile moments or
boundary factors.

## 12. Numerical and algorithmic quantities

| Identifier | Meaning |
| --- | --- |
| `q` | Conservative state vector |
| `qp` | Primitive state vector |
| `q_before`, `q_after` | Conservative states before and after the update |
| `q_eval`, `qp_eval` | Conservative and primitive evaluation states |
| `q_recipient` | Conservative recipient of an update |
| `q_preexisting` | Conservative inventory at the start of the time step |
| `q_trial` | Candidate conservative state |
| `q_scale` | Frozen dimensional conservative column scales in Newton |
| `q_normalized` | Dimensionless Newton coordinates obtained by dividing by `q_scale` |
| `q_perturbed` | Conservative state with one complex-step perturbation |
| `flux` | Numerical flux |
| `rate` | Conservative source-rate vector, or local rate when unambiguous |
| `rate_factor` | Common source-rate limiting factor |
| `residual` | Residual; dimensional unless explicitly scaled |
| `residual_scale` | Frozen dimensional Newton row scales |
| `residual_tol` | Componentwise dimensional Newton residual tolerance |
| `jacobian` | Residual Jacobian; distinguish column normalization and row equilibration |
| `correction` | Iterative correction |
| `tol` | Tolerance |
| `eps` | Small numerical parameter; document its role and units |
| `iteration` | Current iteration |
| `max_iterations` | Maximum iteration count |
| `lower`, `upper` | Lower and upper search endpoints |
| `midpoint` | Search midpoint |
| `valid` | Admissibility flag |
| `accepted` | Acceptance flag |
| `converged` | Convergence flag |
| `active` | Activation flag |
| `supported` | Supported-implementation flag |
| `scratch` | Temporary workspace |

Use the same `q` and `qp` roots for qualified states. Do not infer
that their shapes, indexing or storage layouts are interchangeable.
Keep distinct flags when they represent different acceptance contracts.

## 13. Standard qualifiers

Apply the base quantity name first, followed by material or component,
then location/layer and finally state/time qualifier when needed.
The following are standard suffixes, not independent variables.

| Suffix | Meaning | Example |
| --- | --- | --- |
| `_m` | Mixture | `rho_m` |
| `_c` | Carrier | `rho_c` |
| `_s` | Solids | `alpha_s` |
| `_g` | Gas | `x_g` |
| `_l` | Liquid | `cp_l` |
| `_a` | Ambient air material | `rho_a` |
| `_l1`, `_l2` | Lower and upper mobile layers | `h_l1`, `rho_m_l2` |
| `_src` | Injected source material | `T_src`, `x_s_src` |
| `_dep` | Deposit | `h_dep` |
| `_bed` | Substrate | `alpha_s_bed` |
| `_amb` | Ambient environment | `T_amb` |
| `_surf` | Upper surface | `T_surf` |
| `_basal` | Basal boundary | `tau_basal` |
| `_inter` | Interlayer interface | `tau_inter` |
| `_hor` | Horizontal | `mod_vel_hor` |
| `_tot` | Total | `alpha_s_tot`, `mod_vel_tot` |
| `_eff` | Effective | `sigma_n_eff` |
| `_ref` | Reference | `mu_dyn_ref` |
| `_eq` | Equilibrium | `T_eq` |
| `_min`, `_max` | Minimum and maximum | `h_min`, `h_max` |
| `_before`, `_after` | Before and after an update | `T_before`, `T_after` |
| `_eval` | Evaluation state | `rho_m_eval` |
| `_trial` | Trial state | `T_trial` |
| `_donor` | Donor | `h_donor` |
| `_recipient` | Recipient | `h_recipient` |
| `_removed` | Removed amount | `h_removed` |
| `_remaining` | Remaining amount | `h_remaining` |
| `_unperturbed` | Unperturbed reference state | `rho_c_unperturbed` |

Use `inv_` for reciprocals and `delta_` for differences or
increments, with a documented sign convention. Examples of compound
qualifiers are `rho_m_l1`, `mod_vel_hor_before` and
`flux_coeff_p_l2`. Preserve the exact canonical compound names
already listed in this document. Context-specific mathematical
subscripts (such as the momentum `_p` in `flux_coeff_p`) are defined
by the corresponding quantity family, not a universal material suffix.

## 14. Indices and dimensions

| Identifier | Meaning |
| --- | --- |
| `i`, `j` | Generic or spatial indices |
| `k` | Generic or vertical index |
| `i_s` | Solid class index |
| `i_g` | Gas species index |
| `i_layer` | Layer index |
| `i_eqn` | Conservative equation index |
| `i_var` | Variable index |
| `i_group` | Source group index |
| `i_src` | Source index |
| `i_fissure` | Fissure index |
| `i_interval` | Time interval index |
| `n_solid` | Number of solid classes |
| `n_add_gas` | Number of additional gas species |
| `n_layers` | Number of layers |
| `n_eqns` | Number of equations |
| `n_vars` | Number of variables |
| `n_stoch_vars` | Number of stochastic variables |
| `n_pore_vars` | Number of pore-pressure variables |

Preserve the established layout vocabulary and distinguish primitive
indices (`idx_h`, `idx_T`, `idx_u`, `idx_v`) from conservative
equation indices (`idx_totMassEqn`, `idx_uEqn`, `idx_vEqn`,
`idx_engyEqn`). Keep named configurations consistent with their
domain (`rheology`, `thermal`, `pore_pressure`, `mass_exchange`).

## 15. Example

The following fragment illustrates the naming and declaration style,
not a new constitutive law or a replacement for existing profile maps.

```fortran
!> Horizontal velocity magnitude [m/s].
REAL(wp) :: mod_vel_hor

!> Total slope-corrected velocity magnitude [m/s].
REAL(wp) :: mod_vel_tot

!> Total solid volume fraction [-].
REAL(wp) :: alpha_s_tot

!> Mixture mass per unit horizontal area [kg/m2].
REAL(wp) :: rho_h

!> Areal heat capacity for a uniform-temperature mixture [J/(m2 K)].
REAL(wp) :: C_thermal

! Recover total solid concentration from class-wise volume fractions.
alpha_s_tot = SUM(alpha_s)

! Distinguish horizontal transport speed from slope-corrected speed.
mod_vel_hor = SQRT(u**2 + v**2)
mod_vel_tot = SQRT(u**2 + v**2 + (u*Bprime_x + v*Bprime_y)**2)

! Recover areal mass and uniform-mixture thermal capacity.
rho_h = rho_m*h
C_thermal = rho_h*cp_m
```

## 16. Migration and acceptance

Apply this vocabulary by coherent dependency groups when modifying source. Review
actual declarations, formulas, callers, keyword arguments, shared
includes, REAL and COMPLEX branches, tests and documentation before
renaming. Prefer scoped changes to blind global substitutions.

Verify that only intended identifier changes and documentation changes
occur. Run the existing static source and documentation checks, optimized
and strict/debug builds, numerical regressions and affected solver
integration tests. Record the verified revision and remaining migration
work. A successful documentation build does not by itself establish
scientific or naming consistency.
