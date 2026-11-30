# Lava deposit and basal thermal conduction — implementation roadmap

**Status:** agreed physical/numerical design; implementation and validation pending.
The shared [vertical-profile framework](VERTICAL_PROFILES_ROADMAP.md) is a
prerequisite for nonuniform profile-aware deposition and basal conduction.
The current solver already stores lava-deposit thickness and sensible thermal
energy, transfers energy during uniform-temperature deposition, and writes
deposit temperature to NetCDF. It does **not** yet implement basal conduction
or independently cool deposited lava. This document describes the intended
model, not functionality available in released simulations.

## 1. Canonical state and physical assumptions

- The immobile lava inventory is `state%deposit_tot(x,y)` [m] and
  `state%deposit_thermal_energy(x,y)` [J/m2]. No independent stored deposit
  mass or temperature: `T_d = E_d / (rho_l*c_p_l*h_d)` for `h_d > 0`.
- Deposit and mobile lava share density `rho_l`, specific heat `c_p_l`
  and conductivity `k_l`. The original ground has conductivity `k_g`
  and prescribed undisturbed temperature `T_g = substrate%T_ground`.
- Deposition immobilizes lava; it does not imply complete solidification.
  Sensible heat only: no latent heat, phase fraction or enthalpy inversion
  in this phase. Deposit erosion/removal is not modeled.
- Deposit-to-atmosphere radiative/convective cooling is deferred. Existing
  atmospheric cooling of *mobile* lava remains separate and unchanged.
- Geometry update stays under the existing `substrate%topo_change_flag`.
  Thermal presence is defined by `h_d > 0`, irrespective of that flag;
  deposit thickness must never be added twice to the terrain geometry.

## 2. Thermal profiles and basal fluxes

Use the Biagioli-style linear thermal boundary layer in mobile lava and a
single thermal node for the deposit (no vertical deposit mesh). With mobile
thickness `h`, deposit thickness `h_d`, parameters `n >= 1`, `M >= 1`,
and positive conductivities:

```text
delta_l = h/n
delta_g = M*(h+h_d)
R_l_eff = (delta_l/k_l)*(1-delta_l/(2*h))   [h > 0]
R_d_half = h_d/(2*k_l)
R_g = delta_g/k_g
```

The `R_l_eff` correction converts the linear-profile conductive flux
to the *depth-mean* mobile temperature `T_l`.

- Mobile lava, no deposit (`h > 0, h_d = 0`):
  `q_lg = (T_l-T_g)/(R_l_eff+R_g)`.
- Mobile lava above deposit (`h > 0, h_d > 0`):
  `q_ld = (T_l-T_d)/(R_l_eff+R_d_half)` and
  `q_dg = (T_d-T_g)/(R_d_half+R_g)`.
- Deposit without mobile lava (`h = 0, h_d > 0`):
  `q_ld = 0`, `q_dg = (T_d-T_g)/(R_d_half+R_g)`.
- Both absent: skip the thermal operation; do not evaluate vanishing
  resistances. Signed fluxes permit heat transfer in either direction.

The choices `delta_l=h/n` and `delta_g=M*(h+h_d)` are the agreed extension:
`delta_g=M*h` is recovered with no deposit. The extension to thick,
long-lived deposits is an approximation to validate, not a resolved transient
ground-conduction model. Reconstruct the basal temperature from the same
profile used to compute `q_ld` and any vertical energy moments.

## 3. Deposition mass and energy

For the **accepted** thickness increment `Delta_h_d`, immobilize the lower
part of the mobile lava profile `T(z)` (`z=0` at its base):

```text
Delta_h_d = accepted_deposition_rate * dt,    0 <= Delta_h_d <= h
Delta_E_d = rho_l*c_p_l * integral_0^Delta_h_d T(z) dz
Delta_E_l = -Delta_E_d
```

- Uniform temperature: `Delta_E_d=rho_l*c_p_l*T_l*Delta_h_d`,
  preserving current behavior.
- Vertical profile: integrate over the **entire transferred thickness**,
  not just the basal temperature. For full immobilization this transfers
  the whole mobile sensible-energy inventory; for infinitesimal removal
  the mean transfer temperature approaches the basal temperature.
- Use the actual limited/accepted deposition amount, not the requested
  rate. Any source-group ordering must use its appropriate entry state.
  Avoid subtracting the same energy twice if cooling and deposition share
  a timestep.

## 4. Source integration and deposit-only work

**New local law:** `src/physics/thermal_laws/thermal_basal_conduction_2d.f90`,
dispatched by the existing thermal/source registry as a distinct source
from atmospheric cooling. Keep local physics free of grid indices, masks
and OpenMP. Preserve explicit, Newton (REAL/COMPLEX) and analytic treatment
contracts; an analytic rate is the integrated energy change divided by the
source substep duration. For explicit/Newton, retain the actual accepted
discrete mean rate, not an intermediate trial evaluation.

**Flow Lie executor:** unchanged active-cell scope. Its basal source removes
`q_lg` directly to ground if no deposit, or `q_ld` from mobile lava if
a deposit exists. During each basal-source substep, **freeze deposit thickness
and temperature at group entry**, for explicit, Newton and analytic
treatments. The deposited-lava update must receive exactly the **accepted
time-averaged** `q_ld`, so that internal exchange cancels discretely.
No second evaluation of that rate in the deposit loop.

**Deposit thermal update:** after the applicable flow source substeps,
advance the persistent deposit inventory independently of mobile wetness.
Use the same time-averaged flow-to-deposit rate as constant forcing, and
integrate deposit-to-ground conduction analytically with frozen thickness,
conductance and external temperatures over this update. For `h_d>0`:

```text
C_d = rho_l*c_p_l*h_d
G_dg = 1/(h_d/(2*k_l) + M*(h+h_d)/k_g)
q_in = accepted_mean_q_ld    (0 when no covering lava)
T_eq = T_g + q_in/G_dg
T_d_new = T_eq + (T_d_old-T_eq)*exp(-dt*G_dg/C_d)
E_d_new = C_d*T_d_new
```

Evaluate the thermal interval and the fluid/deposit geometry snapshot
consistently with the selected Lie ordering. The integrated ground loss
is `dt*q_in-(E_d_new-E_d_old)`, not simply `dt*q_dg(T_d_old)`.
Avoid numerical cancellation in the small-`dt` limit. The scheme is
sequential, **not** a simultaneous implicit 2x2 lava/deposit solve.
Its positivity and accuracy for thin deposits require explicit testing.

**Worksets/OpenMP:** keep `domain%solve_mask` and the flow Lie workset
unchanged. Maintain a compact, monotone list of cells with actual lava
deposit (`h_d>0`), adding each cell exactly once after accepted deposition;
do not include merely visited cells with zero deposit. Advance deposits in
a separate `!$OMP PARALLEL DO` over this list, with one writer per cell,
no duplicate contributions and no full-grid scan per timestep. Build the
list once from authoritative `deposit_tot` on initialization/restart;
the list is a derived index and is **not** serialized. Coordinate accepted
source rates and deposit publication without changing the general Lie
scheduler or publishing partial state after failed acceptance.

## 5. Implementation sequence and acceptance

1. **Audit:** check source registry, configuration and NAMELIST ownership
   for `n,M,k_l,k_g`; thermal law dispatch, REAL/COMPLEX kernels, Lie group
   rate contracts, energy-equation units, accepted state publication, layer
   contacts, NetCDF, restart and existing tests. Reuse existing parameters
   where semantically identical; do not introduce redundant globals.
2. **Physics:** add the cell-local basal law and its three source treatments,
   with exact no-deposit limit and analytic rate reconstruction. Ensure
   the source acts on the bottom-exposed mobile lava layer only.
3. **Deposition:** switch profile-aware energy withdrawal to the integral
   over accepted immobilized thickness; retain uniform-profile equivalence.
4. **Deposit workset:** add the unique compact deposit-cell index, restart
   reconstruction and OpenMP analytic conduction; preserve transaction
   integrity and avoid flow-workset expansion.
5. **Verification:** strict/debug and optimized builds; REAL/COMPLEX
   consistency; dry, zero/thin/thick deposit cases; full and limited
   deposition; conservation of lava+deposit sensible energy in isolated
   exchange; correct signed ground loss; monotone/positive thermal
   updates; exposed deposits after mobile flow disappears; no duplicated
   list cells or rejected-step commits; restart/NetCDF consistency;
   OpenMP 1/2/4/8-thread reproducibility, performance and representative
   lava examples.

**Acceptance invariant:** the deposition energy lost by mobile lava equals
that gained by the deposit; the basal exchange between them cancels exactly,
while the integrated ground flux is the only basal loss from their combined
sensible-energy budget. No new physics is enabled merely by documenting it.
