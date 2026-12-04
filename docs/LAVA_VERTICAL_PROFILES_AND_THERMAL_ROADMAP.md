# Lava vertical profiles and deposit thermal evolution

**Status:** L1 and L2 implemented; their four ordinary CI checks were reported successful at `966c61b`.
L3 deposition and deposit thermal coupling are implemented in the restricted single-layer
analytic lava configuration. All four ordinary CI checks were reported successful at `5afc431`.
L4 scientific acceptance passed according to the maintainer's reported results at
`3e565be` (Cell physics and numerical regressions and Solver integration and OpenMP
validation). C1, C2 and the seven prescribed S1 trajectories are complete. No additional
scientific cases are required. The user-facing documentation and runnable example are
consolidated; the final four ordinary CI checks on the documentation closure commit
remain to be confirmed. See the [acceptance record](acceptance/BIAGIOLI_LAVA.md).

## 1. Scope and canonical state

Use a depth-integrated incompressible lava layer over stationary ground
and, where present, an immobile lava deposit. Material density $\rho_l$,
specific heat $c_{p,l}$ and conductivity $k_l$ are shared by mobile and
deposited lava. Composition, density and specific heat are uniform
vertically; horizontal velocity direction is independent of height.
The mobile primitives are thickness $h$, geometrical mean velocity
$\mathbf U$ and geometrical mean temperature $\overline T$. Their
conservative quantities are

$$
M=\rho_l h,\quad \mathbf P=M\mathbf U,\quad
E_l=\rho_l c_{p,l}h\overline T.
$$

Temperature is sensible thermal content, not total mechanical energy.
Deposition means immobilization, not necessarily solidification. No
latent heat, phase-fraction inversion, deposit erosion or atmospheric
cooling of exposed deposits is included in this phase.

The only persistent lava-deposit thermal state is the existing
`state%deposit_tot` [m] and `state%deposit_thermal_energy` [J/m2].
Denote these by $h_d,E_d$. For $h_d>0$,

$$
T_d=\frac{E_d}{\rho_l c_{p,l}h_d}.
$$

Do not store an independent deposit mass, temperature, vertical mesh,
boundary-temperature field or duplicate profile state. Ground temperature
$T_g$ is prescribed, with positive conductivity $k_g$. Thermal presence
depends on $h_d>0$, not on the topography-change flag; retain the existing
geometry update and never count deposit thickness twice.

The initial activation is a single mobile pure-lava layer (no separate
solid or gas constituents), with active Newtonian-in-shear viscous
rheology and zero yield stress. This matches the shared lava/deposit
material inventory assumed by this model. Preserve
existing uniform-profile simulations, including their source laws when
new options are absent. Do not activate nonuniform mobile-layer interfaces
or general two-layer lava coupling. Reuse existing terrain/atmosphere
exposure rules. Bottom injection uses the permanent geometric source-cell closure in
Section 9, with compiled and application verification still pending. The
ordinary no-injection configuration and its fixed acceptance protocol
remain unchanged.

## 2. Velocity and thermal closure

Let $\xi=z/h$ for a wet layer and
$\langle a\rangle=\int_0^1 a(\xi)\,d\xi$.
The Biagioli velocity shape is

$$
f(\xi)=\frac32(2\xi-\xi^2),\qquad \mathbf u=f\mathbf U.
$$

It has unit mean, no basal slip, zero top gradient,
$\langle f^2\rangle=6/5$, $f_b=0$ and $f_t=3/2$.
Use the existing effective kinematic viscosity
$\nu(\overline T)=\nu_{\rm ref}\exp[-a(\overline T-T_{\rm ref})]$
and viscous resistance $3\rho_l\nu(\overline T)\mathbf U/h$ with its
existing small-depth regularization. This is consistent with the raw
parabolic shape for vertically uniform effective viscosity; it is not
a solution with local viscosity $\nu(T(z))$. Retain the mean-temperature
constitutive law and do not add viscous heating or alter rheology.

### Thermal resistances and local profile

Use prescribed relative boundary-layer parameters $n,m\ge1$ and
positive material conductivities. For $h>0$ define

$$
\delta_l=h/n,\quad
R_l=\frac{\delta_l}{k_l}\left(1-\frac{\delta_l}{2h}\right),\quad
R_{d/2}=\frac{h_d}{2k_l},\quad
\delta_g=m(h+h_d),\quad R_g=\delta_g/k_g.
$$

Resistances have units m2 K/W. The factor in $R_l$ converts the
conductive flux to a difference from the depth-mean lava temperature.
For a mobile layer define its external temperature and resistance as

| Contact | External temperature | External resistance |
| --- | --- | --- |
| Ground, no deposit | $T_g$ | $R_g=mh/k_g$ |
| Lava deposit | $T_d$ | $R_{d/2}$ |

The signed effective basal flux (positive out of mobile lava) is

$$
q_b=\frac{\overline T-T_{\rm ext}}{R_l+R_{\rm ext}}.
$$

Call it $q_{lg}$ without deposit and $q_{ld}$ with deposit.
For a deposit, the signed ground flux is
$q_{dg}=(T_d-T_g)/(R_{d/2}+R_g)$.
If $h=0,h_d>0$, set $q_{ld}=0$ and use $\delta_g=mh_d$.
If both thicknesses vanish, skip the operation before forming any
resistance or temperature quotient. Fluxes may reverse sign.

Reconstruct the raw profile from this same $q_b$:

$$
T_t=\overline T+\frac{q_bh}{2n^2k_l},\qquad
T_b=\overline T-q_bR_l,\qquad
T(\xi)=T_b+(T_t-T_b)\min(n\xi,1).
$$

Then $\langle T\rangle=\overline T$ and
$k_l(T_t-T_b)/\delta_l=q_b$. Without deposit this recovers the original
Biagioli interface closure exactly: with
$\phi=(1+nm k_l/k_g)^{-1}$ and $\zeta=(1-\phi/(2n))^{-1}$,
$T_t=\zeta\overline T+(1-\zeta)T_g$ and
$T_b=(1-\phi)T_t+\phi T_g$.
The ground penetration depth proportional to total lava thickness is
an effective closure, not a transient heat-diffusion solution.
The deposit branch is a single thermal node with two half-thickness
resistances, not a resolved vertical deposit profile.

### Thin-layer regularization

Reuse the common thickness limits and smooth activation: $h_{\min}>0$,
$h_{\max}>h_{\min}$, $1<r\le h_{\max}/h_{\min}$,
$h_{\rm tr}=rh_{\min}$, default $r=2$.
Set $\omega=0$ below and at $h_{\min}$, $\omega=1$ above and at
$h_{\rm tr}$, otherwise $\omega=s^2(3-2s)$ with
$s=(h-h_{\min})/(h_{\rm tr}-h_{\min})$.
Use the same threshold for the uniform limit, not a second profile
activation thickness. Dry handling precedes all profile operations.

$$
f_\omega=1+\omega(f-1),\qquad
T_\omega=\overline T+\omega(T-\overline T).
$$

This preserves the means and gives exact uniform and full-profile
branches, with zero activation slopes at both thresholds. Boundary
temperatures and velocities for physical consumers are the effective
blended values. Composition remains uniform. The weight does not
disable the configured viscous resistance or basal conduction:
retain their respective effective laws, without a factor $\omega$.
Consequently in the transition band and uniform limit the effective
basal exchange is not the literal gradient of the blended profile.
This is an explicitly accepted regularization of the represented
vertical shape, not a claim of exact pointwise constitutive balance.
No change to the existing viscous depth regularization is implied.

Use ordinary admissibility for uniform/dry transport. Above the lower
threshold enforce the configured valid domain and positive raw and
effective temperatures. Basal exchange, when active, still requires
valid thermal properties below the threshold. No extrapolation or
silent fallback for invalid states. The signed flux model must admit
heating by a warmer deposit; do not inherit an offline temperature
axis restriction that forbids it. Establish the admissible temperature
domain of the analytic closure before activation, including reversed
fluxes and very thin mobile or deposit layers.

### Conservative and advective moments

Uniform density and composition give $C_M=C_i=1$ and the conservative
map above, including the zero-speed limit. The Favre and geometrical
velocities coincide. With $\gamma=(4n-1)/(8n^3)$,

$$
\begin{aligned}
C_{P,\omega}&=1+\omega^2/5,\\
C_{E,\rm raw}&=\frac{(1-\gamma)T_t+\gamma T_b}{\overline T},\\
C_{E,\omega}&=1+\omega^2(C_{E,\rm raw}-1).
\end{aligned}
$$

These expressions follow from products of the actual blended profiles,
not a linear blend of final flux coefficients. The advective momentum
and thermal-content fluxes normal to a face are
$C_{P,\omega}U_n\mathbf P$ and $C_{E,\omega}U_n E_l$.
Retain existing hydrostatic and nonconservative terms and the
uncorrected conservative jump in numerical diffusion.
Use the established frozen-coefficient directional characteristic pair

$$
\lambda^\pm=C_{P,\omega}U_n\pm
\sqrt{C_{P,\omega}(C_{P,\omega}-1)U_n^2+Gg'h}.
$$

Reuse existing face-local moment evaluation and CFL machinery. This
approximation omits coefficient derivatives, thermal/compositional
coupling and other characteristic modes; it is not a full-system
hyperbolicity or mechanical-energy conservation proof.
Boundary discharges remain thickness times Favre velocity; initial
velocities remain geometrical means.

## 3. Shared analytical implementation and configuration

Implement one analytical lava-profile kernel with consistent REAL and
COMPLEX evaluations for profile shape, thermal resistance, raw/effective
moments, one-sided endpoints and partial-depth temperature integrals.
Reuse the existing common activation and moment assembly where applicable.
The standalone Biagioli generator must call the same mathematical kernel
for its fixed-ground reference; its existing reference data remain useful
for regression, not as the authoritative dynamic solver temperature map.
Do not add deposit axes to tables or evaluate quadrature in the solver.
Keep the existing Keim table path and other families unchanged.

Extend the canonical per-layer profile selection/runtime contract to
support the analytic lava closure explicitly at setup. Do not create a
parallel lava state representation or branch on family strings throughout
the solver. The analytic selection uses the existing single-layer profile namelist:
`profile_model='biagioli'`, `profile_h_min`, `profile_h_max`, and
optional `profile_transition_ratio` (default 2). A nonempty
`profile_table_file` is mutually exclusive with this selection.
Offline Biagioli files remain reference data for regression only.
There is one authoritative runtime configuration, no alternative
tabulated temperature path for an active dynamic Biagioli layer.
Do not enable the existing fixed-ground table path as an intermediate
production implementation. Reuse direct uniform-density conservative
conversion; deposit context is needed for thermal advective moments and
boundary/source consumers, not for conservative inversion.

Pass the local thermal contact context explicitly to the consumers that
need it. Horizontal face fluxes require a consistently defined
one-sided donor/contact state associated with the reconstructed mobile
trace; use the existing reconstruction/face ownership and establish the
precise mapping before editing, without inventing independent deposit
face inventories. Each face endpoint uses the frozen canonical deposit inventory of its
adjacent cell; an exterior ghost endpoint uses the adjacent interior
cell. No deposit face state is reconstructed. The selected-depth
conservative and advective map is reused by both CFL and HP-PCCU.
Pure lava uses the uniform conservative map and boundary discharge
conversion. Boundary endpoint values are evaluated on demand in
physical source consumers, not stored across the mesh or calculated
unnecessarily during conservative conversion. Keep the physics kernel
cell-local, free of grid indices, global mutable state and OpenMP.

Use the existing layer thermal settings `thermal%thermal_conductivity`,
`thermal%enne`, and `thermal%emme` for $k_l,n,m$ respectively.
The latter two are relative boundary-layer thickness ratios, not
exponents of the atmospheric cooling law. The shared substrate owns
`substrate%T_ground` and `substrate%thermal_conductivity` for $T_g,k_g$.
The layer profile configuration owns the analytic activation/domain
parameters; tabulated families retain their existing table metadata.
Material heat capacity comes from the constitutive `sp_heat_l`, not
the existing unused `thermal%c_p` input. Do not keep
synonymous coefficients in a profile table and thermal configuration.
Check input parsing, defaults, validation, backup, restart and
initialization; in particular prevent erosion-related initialization
from overriding a configured ground temperature used by lava conduction.
Retain the existing per-layer and shared-substrate ownership conventions.

## 4. Thermal source integration

The shared contact resistance kernel and local basal source treatments
are dispatched by the production source registry.
For frozen geometry the effective surface temperature is affine:
$T_s=\overline T+a(\overline T-T_{\rm ext})$, with
$a=\omega R_{\rm top}/(R_l+R_{\rm ext})$ and
$R_{\rm top}=h/(2n^2k_l)$. The exact atmospheric integrator can therefore
advance $T_s$ with areal capacity $C_l/(1+a)$, then recover the mean.
The local analytic atmospheric treatment implements this transformation.
The registry selects the separate `thermal_basal_conduction` source
through `thermal%basal_conduction_flag` (default false),
`thermal%basal_conduction_method` (default `ANALYTIC` when empty), and
`thermal%basal_conduction_group` (default 3). The canonical source registry
still checks group ordering and method compatibility. Explicit and Newton
thermal groups may combine source rates; analytic groups retain their
single-source contract. Group entry contact data are passed through the
existing cell context, including Newton residual and Jacobian evaluation.
The analytic lava configuration supports viscous lava rheology, atmospheric
cooling, basal conduction and explicit lava immobilization. Bottom circular and fissural
injection are covered by Section 9. Other injection families, curvature, mixed
constituents and two-layer runs remain excluded.
Existing lava deposit inventories must be finite and consistent at initialization
or restart: positive depth requires positive sensible energy and zero depth
requires zero energy.

Add the cell-local basal law
`src/physics/thermal_laws/thermal_basal_conduction_2d.f90`
as a distinct registered source from atmospheric cooling, with explicit,
Newton REAL/COMPLEX and analytic treatments. Preserve source-group
ordering, existing method contracts, and the thermal-only Newton fast
path where possible. Pass only the additional local state required.
Basal cooling acts only on terrain-exposed mobile lava; atmospheric
cooling acts only at the exposed upper surface. No new source scheduler.

The atmospheric radiative/convective law retains its existing
coefficients and functional form, using the effective upper temperature
$T_{t,\omega}$ for the active lava profile instead of $\overline T$.
For uniform profiles it recovers the current temperature argument.
This is the selected design for the lava extension; do not change
atmospheric cooling for other configurations.

Freeze the deposit thickness and temperature at basal group entry for
all treatments. For the analytic basal substep with frozen mobile
thickness, conductance and external temperature, let
$C_l=\rho_lc_{p,l}h$ and $G_b=(R_l+R_{\rm ext})^{-1}$:

$$
\overline T^+=T_{\rm ext}
+(\overline T^--T_{\rm ext})\exp(-\Delta t G_b/C_l).
$$

The accepted mean basal rate is the integrated mobile energy change
divided by the substep duration. For explicit and Newton, use the
actual accepted discrete source contribution, not a rejected trial or
an uncorrected requested rate. When multiple thermal sources share a
group, distinguish the basal contribution from the atmospheric one;
a total energy difference alone cannot identify internal exchange.
Retain the signed, accepted energy transfer to the deposit once,
through the existing local transaction machinery. Explicit assembly carries
the separate basal rate through the same final limiter as the mobile source.
Single-energy-source Newton/analytic groups use their accepted conservative
energy increment; mixed Newton groups evaluate the separate backward-Euler
basal term at the converged state. The remaining nonlinear residual is a
solver error, not another heat transfer. Do not reevaluate internal exchange
in the deposit loop. Ground loss without deposit is external.

## 5. Deposition and energy exchange

Keep the existing explicit immobilization-rate law, including its
temperature/viscosity dependence evaluated at the mean lava
temperature and its resource limits. Do not change the rate law to
use basal temperature. For the actual accepted immobilized thickness
$d=\Delta h_d$ with $0\le d\le h$, use the group-entry effective thermal
profile and transfer

$$
I(d)=\int_0^d T(z)\,dz=
\begin{cases}
T_b d+(T_t-T_b)d^2/(2\delta_l),&d\le\delta_l,\\
(T_b+T_t)\delta_l/2+T_t(d-\delta_l),&d>\delta_l ,
\end{cases}
$$

$$
\Delta E_d=\rho_l c_{p,l}\left[(1-\omega)\overline T d+\omega I(d)\right],
\qquad \Delta E_l=-\Delta E_d .
$$

This is the integral of the blended profile over the entire accepted
lower portion, not the basal point value times thickness. It recovers
the uniform transfer exactly, approaches the effective basal
temperature for infinitesimal removal, and transfers the whole
sensible-energy inventory for complete immobilization. When the accepted
mass update exhausts the recipient, transfer its conservative sensible-energy
inventory directly (including any independently accepted physical energy
contribution in the same group) and return an exactly empty mobile state.
The paired integrated gain avoids a divide/multiply round trip. A mismatch
with the profile integral larger than roundoff is still rejected; partial
withdrawals retain their existing physical limits and integral.

For a positive Lie group containing only analytic lava deposition, the
source snapshot and conservative recipient coincide. If the requested
law saturates the depth bound and the pre-existing mass cap also permits
full removal, commit the integrated full inventory directly; the
generic rate-product safety margin is unnecessary in this case.
For a genuinely partial withdrawal retain the common limiter. When
less than half the mobile mass remains, integrate the complementary
upper portion directly using the same blended profile, avoiding
subtraction of nearly equal thermal inventories. Positive trace
inventories retain positive energy even below the existing dry
primitive threshold; the threshold itself is unchanged. This
distinguishes physical availability limits from roundoff in their
rate representation.

Compute the energy transfer once, using the actual limited mass
transfer; do not simply scale a nonlinear partial-depth integral after
a further mass limiter. Propagate that same accepted value through the
mass-exchange coordinator and Lie transaction to the donor sink and
deposit gain. Remove the current independent reconstruction of deposit
energy from mean temperature in the executor. Preserve accepted
momentum/mass transfer and bed geometry accounting, and avoid double
subtraction when deposition and cooling occur in the same step.

## 6. Independent deposit cooling

After the applicable mobile source substeps, update existing deposits
independently of mobile wetness. Use the already accepted
flow-to-deposit energy as constant forcing over the corresponding
thermal interval; use zero forcing when no mobile exchange occurred.
With frozen geometry, $C_d=\rho_l c_{p,l}h_d$,
$G_{dg}=(R_{d/2}+R_g)^{-1}$, and
$q_{\rm in}=$ accepted internal energy transfer divided by the
deposit-update interval,

$$
T_{\rm eq}=T_g+q_{\rm in}/G_{dg},\qquad
T_d^+=T_{\rm eq}+(T_d^--T_{\rm eq})\exp(-\Delta t G_{dg}/C_d),
\qquad E_d^+=C_dT_d^+.
$$

Use the final accepted mobile depth and post-deposition deposit inventory
at the end of the Lie source sweep, before publishing the timestep. Conductive
heat accepted with a deposit at group entry is the constant forcing over the
full Lie timestep; deposition energy is already in the entry inventory and is
not counted again. Deposit-to-ground evolution is intrinsic to the analytic
lava deposit model, even when the optional mobile basal source is disabled.
Steady mobile runout does not shorten `t_end` when deposition is enabled or an
initial deposit is present.
Integrated ground loss is
$\Delta t q_{\rm in}-(E_d^+-E_d^-)$, not the initial instantaneous
ground flux times the step. Use cancellation-safe exponential
increments for small time steps. The scheme is sequential, not a
simultaneous implicit two-node solve. The choice of geometry snapshot,
forcing interval and acceptance policy must be consistent across
source groups. Check positivity and stability especially for thin
deposits and signed reverse transfers; a frozen-reservoir substep alone
does not guarantee positivity of the other reservoir. Do not clip
energy or silently alter the agreed splitting to obtain acceptance.

Maintain a compact monotone list of cells with actual lava deposit
($h_d>0$), append each cell exactly once after accepted deposition,
and rebuild once from the canonical inventory on initialization/restart.
The list is derived and is not serialized. Use a separate
`!$OMP PARALLEL DO`
with one writer per deposit cell, no duplicate contributions and no
full-grid scan at every timestep. Do not expand
`domain%solve_mask`
or the mobile Lie workset to include deposit-only cells.
The Lie executor owns only the derived index list and unpublished scratch.
It appends new entries in deterministic solve-list order and checks all deposit
thermal candidates before publishing them and the new list count. A source
failure remains fatal, as in the current integrator; no recoverable rollback
mechanism is introduced. Keep the existing binary restart state and NetCDF
deposit temperature derived from canonical inventories.

## 7. Implementation blocks and acceptance

The L1 kernel, canonical selection, face-local moments, and L2 mobile
thermal source dispatch are implemented. The explicit exchange coordinator now carries the
accepted lava deposition energy rate; the final Lie limiter is followed by the partial-depth
profile integral, and the executor consumes the paired rate rather than reconstructing it.
The local forced deposit thermal update returns the new sensible-energy inventory and
integrated ground loss without clipping. The Lie executor retains the separate accepted
internal heat transfer and advances a compact deposit workset independently of mobile
wetness. The standalone generator uses the same kernel at one metre depth with no deposit
and full activation. The solver permits the restricted coupled single-layer lava/deposit
configuration described above. The four ordinary CI checks for L3 were reported successful.

Implement four coherent dependency groups on the established branch.
Before each edit, audit declarations, callers, REAL/COMPLEX includes,
source IDs/masks, configuration and namelist backup, state conversion,
face reconstruction, diagnostics, output/restart, tests and Makefile
dependencies. Preserve existing source-treatment interfaces and
Fortran conventions. No physics is activated simply by adding a kernel.

| Block | Deliverable |
| --- | --- |
| L1 — Analytic profile | Canonical configuration, shared analytic REAL/COMPLEX kernel, effective velocity/thermal moments, endpoints and contact context; offline reference reuse. Keep activation guarded until source integration is coherent. |
| L2 — Mobile thermal physics | Basal source treatments, accepted-rate contract, upper-surface cooling and profile-aware spatial transport; restricted single-layer activation once coherent. Do not enable profile-aware deposition with the old energy transfer. |
| L3 — Deposit coupling | Accepted partial-depth deposition integral, paired internal heat transfer, independent deposit cooling, compact workset, restart and output consistency. |
| L4 — Integrated acceptance | Ordinary optimized/debug regressions, representative lava simulation, OpenMP checks and user/developer documentation. |

Keep verification focused on the following invariants, not open-ended
parameter campaigns:

- Independent analytic/profile integration checks for no-deposit
  Biagioli recovery, full and blended velocity/thermal moments,
  endpoints, uniform limits, zero speed and REAL/COMPLEX derivatives
  within each branch. Verify both activation thresholds and rejection
  of incompatible or inadmissible inputs.
- Basal explicit/Newton/analytic updates against the frozen-contact
  exact solution; signed fluxes, positive temperatures and numerical
  behavior for zero/thin/thick deposits and dry mobile cells.
  Preserve existing uniform, Keim and lava rheology/cooling regressions.
- Partial, limited and full immobilization with exact paired mass and
  sensible-energy transfers. In isolated exchange, mobile loss equals
  deposit gain; internal conduction cancels exactly in the combined
  discrete budget. Only integrated external ground and atmospheric
  fluxes (and separately configured external transport/sources) change
  the combined inventory. No artificial energy correction.
- Deposit cooling after mobile disappearance, unique workset entries,
  no rejected-step publication, binary restart and NetCDF consistency.
  Compare OpenMP 1/2/4/8-thread results and assess the compact workset
  performance without adding a separate performance research campaign.
- One representative integrated lava run with mobile flow, deposition,
  ground cooling and exposed deposits; verify conservation, admissibility,
  front evolution and timestep completion. Use the existing regression
  and integration workflows, not a proliferation of dedicated Actions.

Complete the phase when the finite acceptance protocol below passes and the implementation
and user documentation agree. Full vertically variable viscosity, latent heat, deposit
atmospheric cooling, resolved transient ground diffusion, mobile-layer thermal interfaces
and field calibration remain separate scientific developments.

## 8. Fixed L4 scientific acceptance protocol

This is the complete acceptance scope. The four ordinary CI checks at `5afc431` already
exercise the local profile, signed basal methods, paired deposition, rejected publication,
workset reconstruction and deposit-only cooling. Do not duplicate those as new parameter
campaigns. Rerun the existing checks on the final acceptance commit. No new Actions are
required. Only C1, C2 and S1 below are additional scientific acceptance cases; their
resolutions, quantities and tolerances are fixed before executing the production tests.

### C1 and C2: continuous column reference and temporal convergence

Use the production Lie executor on one spatially homogeneous column with zero velocity,
no geometry update, initial mobile depth 0.15 m, initial deposit depth 0.20 m,
mobile temperature 1200 K, ground and atmosphere 300 K, lava density 2600 kg/m3,
specific heat 1150 J/(kg K), conductivities 2 and 0.83 W/(m K), n=m=2,
h_min=0.1 m and transition ratio 2. Use purely convective atmospheric cooling
(coefficient 10 W/(m2 K), exposure one, emissivity zero). Both thermal sources share
one Newton group, followed by the explicit deposition group.

| Case | Initial deposit temperature | Constant deposition rate | Duration | Steps |
| --- | --- | --- | --- | --- |
| C1 | 850 K | 0 | 4096 s | 16, 32, 64 |
| C2 | 1400 K | 0.04/4096 m/s | 4096 s | 16, 32, 64 |

C2 exercises reverse internal heat exchange and a varying blended profile; the existing
local tests cover the creation of a new deposit, complete removal and dry-cell cooling.
The independent reference integrates the continuous coupled balances in depth and mean
temperature, including cumulative external atmospheric and ground heat losses. For
constant deposition rate r, the continuous energy transfer is rho_l c_p,l r T_b,omega;
the production scheme instead integrates the finite removed depth exactly. This distinction
is intentional and should disappear with time refinement. The reference uses classical
RK4 with 4096 and 8192 steps, whose final components must agree within 1e-9 relative
(with unit absolute scale for components smaller than one). No production source or
profile kernel is called by the reference.

Acceptance (both cases):

- Relative total depth/mass error at every step and final geometry error, normalized
  by initial total thickness, at most 1e-10; finite admissible positive inventories,
  zero momentum, unchanged unique deposit workset and no artificial total heat gain.
- At each refinement, the final maximum absolute temperature error and the external
  heat budget residual must decrease by a factor of at least 1.8 (observed order
  at least log2(1.8), approximately 0.85). This tests first-order Lie convergence,
  not exact agreement with a simultaneous thermal update at finite timestep.
- At 64 steps, the maximum final temperature error is at most 1% of the maximum
  reference temperature change; the absolute residual of the combined energy
  change plus independently integrated external losses is at most 0.2% of those
  external losses. Do not normalize these errors by the large absolute heat inventory.

The tests are part of `TESTS/TEST_SOURCE_REGISTRY/test_lava_newton_numerics.f90`,
run by the existing Cell physics and numerical regressions workflow. The log reports
both errors for every fixed resolution. The reference convergence is checked internally.

### S1: one closed-domain spreading and immobilization experiment

Use a 600 m long, one-row slope (5% downslope in x), no injection, reflecting end
boundaries and no transverse flux. Per unit transverse width, release a compact
cosine-squared thickness distribution of height 0.6 m, centered at x=100 m with
half-width 30 m; cell-average the initial thickness. Set initial mobile temperature
1200 K, zero velocity and no initial deposit. Use the same thermal/material parameters
as C1/C2 with constant Newtonian kinematic viscosity 0.2 m2/s, zero yield stress,
constant explicit deposition rate 0.003 m/s, no bed geometry change, h_max=5 m,
and the same atmospheric/basal mixed Newton group followed by deposition.
Run to 240 s with output every 10 s. Use CFL 0.24 and maximum timesteps
0.25, 0.125 and 0.0625 s for cell sizes 4, 2 and 1 m respectively. Keep the existing
mass positivity limit; these are upper bounds, not forced timesteps. Set runout
stopping off and retain the actual accepted time history.

Run only the following seven solver executions: three grid/time resolutions using
one OpenMP thread, the 2 m case with 2, 4 and 8 threads, and one 2 m restart from
120 s using one thread through 240 s. Use the 2 m one-thread trajectory as the
restart/thread reference. No additional grid, timestep, deposition law, topography,
thermal parameter or field case is required.

Acceptance:

- All executions reach their scheduled end time with positive accepted timesteps,
  finite fields and nonnegative mobile/deposit depths and sensible energies. At each
  output the closed-domain total mass error per unit transverse width is at most
  1e-8 relative to its own initial mass; deposit mass is monotone. No mobile mass
  or deposited mass appears at the reflecting domain ends. Total sensible energy
  is nonincreasing within 1e-8 of its initial value, and must decrease overall.
  The exact discrete internal exchange tests and the independent external loss
  balance in C1/C2 are the quantitative energy-budget gate; S1 is not an instantaneous
  flux quadrature experiment across singular wet/dry interfaces.
- The 95th percentile of the cumulative mobile-plus-deposit thickness integral
  (x95, with piecewise-constant within-cell interpolation) advances by at least 4 m
  from its initial value during the run. At the final time at least one deposited
  cell is mobile-dry, has unchanged positive deposit depth over the last two
  outputs, and exhibits a decrease in deposit temperature during that interval.
- At each common output, conservative aggregation onto the coarser of each pair
  of nested grids gives the thickness-inventory relative L1 discrepancy (integral
  of absolute differences divided by initial integrated thickness). The 2-to-1 m
  maximum discrepancy is at most 5%, and no larger than the 4-to-2 m maximum
  discrepancy plus 0.1 percentage point. The maximum difference in x95 for the
  finer pair is at most 4 m. The maximum difference of total sensible energy
  for the finer pair is at most 1% of the initial sensible energy above the
  300 K baseline. These are engineering acceptance tolerances for the coupled
  wet/dry problem, not an asserted spatial convergence order at the front.
- Compare continuous/restarted and 1/2/4/8-thread results on the same grid at all
  common outputs: canonical conservative fluid fields, deposited thickness and
  deposited energy agree to 1e-10 relative to each field's maximum absolute
  reference magnitude (absolute floor 1e-12 in the corresponding units).
  Compare NetCDF deposit temperature to E_d/(rho_l c_p,l h_d) on positive-depth
  cells at the precision of the stored output. Do not require agreement of timing
  or output filenames. Rebuild the workset on restart, never serialize it.

S1 is implemented in `TESTS/TEST_VERTICAL_PROFILES/run_biagioli_spatial_validation.py`.
The optimized solver integration job executes the seven trajectories once (not twice
across build profiles). The opt-in `IMEX_ARCHIVE_CHECKPOINTS=1` retains the ordinary
binary checkpoint at each output, using the existing writer and unchanged format.
This permits a restart from the uninterrupted 120 s checkpoint and comparison of
canonical mobile and deposit inventories at every common output, independently of
NetCDF. The ordinary rolling restart and default output behavior are unchanged.
Fixed inputs, summaries and logs are retained with the existing integration evidence. No separate performance study is required: record runtime for
the four thread counts and check the existing compact workset invariant, not a
hardware-dependent speedup threshold.

### Closure rule

L4 passes when C1 and C2 satisfy every numerical gate in both builds, S1 satisfies
every gate above, the four existing Actions are green, and the user documentation and
one reproducible example describe only the accepted functionality. Record the commit,
case metrics and pass/fail results in this roadmap (or its linked acceptance record).
A passing case never triggers an extra case. A failure is investigated against its
original criterion; no tolerance is relaxed or fixture substituted solely to make it pass.
A demonstrated new defect may require a focused regression reproducing that defect, not
a new scientific campaign. Any change to scope or acceptance thresholds requires an
explicit decision and rationale before rerunning. Close L4 after these gates, irrespective
of possible further studies outside the agreed physics.

Reference: Biagioli, de' Michieli Vitturi, Di Benedetto and Polacci (2023),
*Benchmarking a new 2.5D shallow water model for lava flows*,
[doi:10.1016/j.jvolgeores.2023.107935](https://doi.org/10.1016/j.jvolgeores.2023.107935),
equations (5), (10)–(18).

## 9. Permanent geometric bottom-source cells

The existing group-zero injection law remains unchanged: a positive bottom
volume flux adds mass and sensible heat at the prescribed mean injection
temperature, but adds no horizontal momentum. Conservative state
conversion is unchanged. For Biagioli lava, any cell with a positive
bottom-source geometric coverage is a source cell for the entire simulation,
irrespective of injection amplitude, pulse, ramp, or cessation. This
replaces the earlier area-weighted, time-dependent thermal closure.

A source cell represents the feeding region rather than a conductive
substrate. Its temperature profile is uniform and its thermal advection
coefficient is one. The blended parabolic velocity profile and momentum
flux coefficient remain unchanged. Atmospheric radiation and convection
use the mean temperature. Mobile basal conduction, mobile-to-deposit
exchange and lava immobilization are disabled throughout the cell.
Any pre-existing immobile inventory in a source cell is retained unchanged
(no deposit-to-ground exchange or remobilization). Ordinary cells use the
existing thermal and deposition closure without modification.

The existing cell_source_fractions geometry identifies the union of
occupied cells by a positive coverage test; the precise area union of
overlapping fissures is not required for this binary decision. The
geometric fractions still determine the injection inventory via the
existing injection kernels. No new persistent mask or input parameter
is introduced, and no time argument is needed by the spatial profile map.
Both face endpoints use their adjacent cell's geometric classification.
The cell-local source context carries the same classification to
explicit, REAL/COMPLEX Newton and analytic evaluations. The analytic
atmospheric integrator uses its existing uniform-temperature law in
source cells; ordinary cells retain the profiled law.

Bottom circular and fissural injection use explicit group zero.
Deposition, when configured with injection, uses a positive explicit
group. Multiple fissures are classified by the existing aggregate
geometric coverage; the existing injection rates are not modified.
The fixed no-injection S1 regression is unchanged. Focused source
checks cover uniform thermal closure and its complex derivative,
disabled basal transfer and deposition, and the unchanged injection
mass/energy budget before and after cessation. The separate Etna
application uses the original DEM and a single finite-duration fissure.
Its successful completion and the ordinary CI checks remain to be
verified. A failure during thermal evolution of thin deposits in
ordinary cells remains a separate issue to diagnose; the geometric
source-cell change does not modify the sequential thermal integration.

## 10. Conservative Newton scaling and attainable residuals

The Etna application on the permanent geometric source-cell closure
reached 13.384667820088502 s before rejecting a thermal Newton group
in an ordinary cell (62,83), with no deposit, mobile thickness
3.602496559666953e-16 m, and temperature near 300 K. The conservative
entry state and interval are retained in the source-registry regression.
The basal thermal relaxation time is approximately 5.63e-24 s, so a
dimensional backward-Euler residual can remain large at the nearest
representable equilibrium.

The common Newton solver retains the conservative unknowns, group-entry
semi-implicit correction, physical backward-Euler residual, typed
REAL/COMPLEX closures and existing linear solvers. Only active columns
are normalized. Their frozen scales are binary powers based on the
group-entry conservative magnitudes, with a common horizontal momentum
scale; at exact rest use mass times a unit reference velocity. TINY is
only an arithmetic bound. The complex-step perturbation affects only
the active imaginary column at the exact represented conservative state.

Freeze positive residual row scales from the initial normalized-column
Jacobian, initial residual and column scale. Apply these scales to the
linear system and Armijo merit, not the physical acceptance test. The
existing absolute/relative tolerance constants are retained, but the
dimensional convergence bounds are capped by the entry inventory so
small states or huge initial forcing cannot yield premature acceptance.
Every Newton step, including the first, uses admissible geometric
backtracking. The row scales remain frozen, but each search evaluates
the old and trial residual norms relative to the largest current scaled
residual. For an exact Newton direction, the Armijo slope of the
squared merit is minus twice that merit (with the step-length cap
included). The equivalent norm bound avoids a vanishing squared merit
or gradient dot product at extreme stiffness. Only a genuinely reduced
trial norm or dimensional convergence permits acceptance. The absolute
normalized-displacement stagnation cutoff and invalid quadratic/cubic
interpolation history remain removed. If backtracking
cannot find an improving represented state, accept only when the local
Newton correction is within four spacings of each active coordinate and
the dimensional residual, expressed in the same row scaling, lies within
the corresponding Jacobian roundoff bound plus the residual tolerance.
Otherwise reject and restore the group input.

For mixed atmospheric/basal Newton groups over an existing deposit,
the accepted basal increment is the actual mobile energy change minus
the external atmospheric backward-Euler increment. This assigns the
finite-precision nonlinear residual to the internal transfer closure
rather than inventing additional combined mobile/deposit energy. No
basal transfer is booked in geometric source cells or where terrain is
not exposed. This does not resolve the distinct stability problem of
sequential mobile/deposit integration for a thin hot deposit.

Focused tests exercise the exact Etna witness, a displaced equilibrium,
a small inventory with a finite temperature change, and production
two-/three-equation Newton solves across disparate scales. Existing
C1/C2/S1 acceptance bounds and physical laws are unchanged. Full
compilation, ordinary regression workflows and application execution
remain required for acceptance.

### Thin-cell viscous regression

The subsequent Etna run reached 327.32565207085798 s before rejecting
rheology group 1 in cell (75,66). The mobile thickness was about
1.82e-15 m, with momenta of order 1e-29 kg/(m s) and temperature
approximately 300 K. At fixed mass and temperature the regularized
viscous law is linear in conservative momentum, and the reference
backward-Euler update is p_after = p_before / (1 + dt*a), where a
includes the existing velocity desingularization and regularized
depth. For this witness dt*a is about 6.19e21.

The shared REAL/COMPLEX viscous kernel no longer tests the computed
speed before evaluating its linear components. A zero speed squared
from arithmetic underflow must not suppress a representable momentum
rate or its complex-step derivative. The semi-implicit momentum sign
limiter compares signs directly rather than forming products that can
underflow. These changes do not introduce a dry cutoff or alter the
constitutive law.

The production source-registry regression contains the exact second
witness, weak and stiff relaxation, an arithmetic-only stiffness
stress of 1e180, nonzero momenta below the speed-squared range, a
single zero component and exact rest. It checks the conservative
backward-Euler root, the dimensional residual and unchanged inactive
coordinates. The failure witness now reports whether the initial
residual, Jacobian, linear solve, represented trial, admissibility,
residual decrease or iteration limit prevented convergence.
Full optimized/debug regressions and completion of the Etna application
remain required; the exact application failure is not yet reproduced
and verified in the production executable.
