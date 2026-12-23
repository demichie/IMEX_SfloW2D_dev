# IMEX-SfloW2D — Implemented architecture and capabilities

This is the consolidated reference for the implemented solver, not a
development diary or a list of future deliverables. The source and tests at
the selected revision define the executable behavior. Scientific scope is
restricted to the configurations described here; implementation and
numerical regression coverage are not universal physical validation.

- [Development roadmap](IMEX_SfloW2D_Development_Roadmap.md): outstanding work only.
- [Verification and validation](VERIFICATION_AND_VALIDATION.md): properties, coverage and acceptance evidence.
- [User manual](website/index.md): supported configuration and operation.

## Source conventions

Production source follows the [Fortran style guide](FORTRAN_STYLE.md) and
[scientific naming conventions](SCIENTIFIC_NAMING_CONVENTIONS.md). The
scientific readability consolidation established the common vocabulary and
individual declaration documentation, including the shared REAL/COMPLEX
kernels. Its acceptance scope and workflow evidence are recorded in
[Verification and validation](VERIFICATION_AND_VALIDATION.md#scientific-readability-consolidation-2026-12-07).
These conventions apply to subsequent development; they are not a separate
solver architecture or a change to the governing equations.

## 1. State, geometry and ownership

The ordinary executable supports `N_LAYERS=1` and `N_LAYERS=2` directly
from the input. One canonical conservative/primitive representation,
`q/qp(component,layer,x,y)`, is owned by the state module. The resolved
model layout owns component indices. No alternate layer storage, synchronized
global physical coefficients or alternate solver is maintained.

| Owner | Implemented responsibilities |
| --- | --- |
| [Core](../src/core/README.md) | Model layout, canonical configuration, lifecycle, runtime and diagnostics |
| [State](../src/state/README.md) | Conservative/primitive storage, mixture thermodynamics, admissibility and conversions |
| [Geometry](../src/geometry/README.md) | Cartesian mesh, authoritative nodal bed, derived centers/faces, least-squares slopes and Hessian, shared active worklists |
| [Spatial operator](../src/spatial/README.md) | Reconstruction, HP-PCCU fluxes, hydrostatic and nonconservative terms, local characteristic bounds |
| [Numerics](../src/numerics/README.md) | Coupled timestep, source catalog, ordered Lie integration, Newton/analytic treatments and accepted-state publication |
| [Physics](../src/physics/README.md) | Cell-local rheology, thermal, pore-pressure, mass injection, substrate and interlayer processes |
| [Vertical profiles](../src/vertical_profiles/README.md) | Standalone generator, common table/runtime and inverse maps, analytic lava profiles |
| [Stochastic forcing](../src/stochastic/README.md) | Configured stochastic fields and reproducible random-state handling |
| [I/O](../src/io/README.md) | Input validation, output directories, native NetCDF fields, checkpoints and diagnostic histories |

Per-layer rheology, thermal, pore-pressure/Darcy, stochastic/OU and external
mass-exchange parameters belong to the layer configuration. Species data,
atmosphere, terrain, geometry, deposition and erodible-substrate inventories
are shared. Contacts are derived from current wetness; the uppermost wet
layer contacts atmosphere and the lowermost contacts terrain. Both layers
use the same OR active workset, with layer-specific boundary data.

The bed is owned by `B_vertex`. Accepted cell-local bed increments are
projected to shared vertices using the existing mass-lumped geometry
operator. Centers, faces, LS slopes/Hessian and metric factors are refreshed
from that authoritative bed. Dry cells may receive geometric contributions
through vertex sharing, not mobile source mass. The computational mesh is
Cartesian and uniform; synthetic unequal-area algebra tests do not activate
nonuniform production meshes. Substrate totals and thermal presence follow
their canonical inventories, not duplicate geometry or primitive fields.

Single-layer unsuffixed NAMELIST groups are intentional input names; explicit
L1/L2 groups define the two-layer case. `INTERLAYER_PARAMETERS` owns the
pair-wide configuration. No obsolete internal interfaces are required to
support single-layer input.

## 2. Spatial and time integration

The default transport-depth reconstruction remains `eta_x`.
For a single layer with uniform profiles, `froude_blend` divides each
horizontal velocity component's magnitude by $\sqrt{Gg'h}$ at the donor
cell. Other profile and layer configurations retain $\sqrt{gh}$.
The isotropic option uses horizontal speed divided by $\sqrt{gh}$.
Both modes use optional `FR_BLEND_LOWER` and `FR_BLEND_UPPER` in
`NUMERIC_PARAMETERS` (defaults 0.95 and 1.50) and retain the independent
hydrostatic path. See [transport-depth reconstruction](website/model/numerics.md#transport-depth-reconstruction).

The default [face curvature discretization](website/model/numerics.md#face-based-curvature)
uses the final inertial mass flux on internal faces for eligible configurations. When active, it
replaces the explicit cell Hessian contribution in group zero.

The hydrostatic path-conservative central-upwind operator is the sole
production spatial backend. It uses admissible reconstructed physical
states, conservative numerical diffusion, hydrostatic pressure paths and
the existing directional speed and positivity constraints. Slope and
curvature corrections follow the canonical terrain geometry; the metric is
$G=1/(1+B_x^2+B_y^2)$. Uniform velocity/composition/temperature profiles
recover the ordinary depth-integrated map.

The common HP trace selector finalizes the transport depth before the
characteristic and conservative face-map evaluations. Selected depths
at or below the existing `dry_thickness_tolerance = 1e-10 m` become
exactly zero; the dry speed inputs also have zero velocity. A wet
opposite endpoint can still generate waves. Independent free-surface
and cell-path geometry remain available for hydrostatic terms.
Prescribed Dirichlet and lateral-source depths are taken directly from
the boundary primitive trace instead of subtracting absolute elevations.
This applies to both layer workspaces, including the upper-layer base,
and preserves the independent boundary-discharge constraint. Lateral
injection uses one shared geometric source segment with one destination
layer (`SOURCE_LAYER`, default 1). The non-fed layer retains its own
boundary conditions. The actual inlet traces and characteristic speeds
are shared by CFL and the spatial residual; the coupled envelope still
supplements the two isolated-layer bounds.

Mass admissibility restricts the common spatial timestep, not individual
component fluxes. For each active cell and layer, let `m_i` denote total
mixture mass, each explicitly transported species inventory, or the
residual carrier mass (total minus all explicit species), and let
`r_i` denote the corresponding outgoing net spatial residual. The
positive bound is the minimum of `m_i/r_i` over positive depletion
rates, the current timestep bound and other active constraints.
The limiting representable bound is rounded toward zero; a zero
inventory with positive depletion cannot support a positive step.

### Observing packing across numerical stages

Set `IMEX_PACKING_DIAGNOSTICS=1` for read-only packing diagnostics of
uniform-profile particulate mixtures. The diagnostic reports the physical
margin `alpha_max - sum(alpha_s)`, independently of the local
non-worsening transfer bound. Its conservative reference evaluates constituent
volumes and sensible thermal content at 30 or more decimal digits when
the compiler supports that kind; the startup record reports the actual
precision. The ordinary uniform solver requires no allocated profile
table. A tabulated state is observed only on its exact uniform branch;
analytic lava and nonuniform table branches are skipped. The diagnostic is
observational, not an assertion that all model classes require this bound.

`PACKING_FACE` records negative margins in the selected primitive and
actual conservative PCCU face traces. `PACKING_DIAG stage=spatial`
compares the pre-update state, the reference-precision expression
`q_before - dt*spatial_rate` using the already stored operands, the actual
rounded candidate and both primitive states. This isolates rounding of
the final conservative update, but not errors already present in the
residual. The first spatial witness per layer also reports the actual
oriented flux/path decomposition. `stage=lie` reports new or worsening
negative margins across each ordered source group, including groups that
exit through specialized paths; `stage=lie_rejected` records the entry and
current cell-local state on rejection, not an uncommitted internal trial.
Group index, time, layer and cell identify the stage even when OpenMP
interleaves the records. The five validity flags match the five printed
margins; the reference-update flag is false for source groups.

The diagnostics never change the conservative representation, numerical
scheme, limiter, admissibility tolerance, accepted timestep or state.
The lateral-inlet integration regression enables the witnesses by
default and includes the earliest records and the rejected cell history
in its failure output. The integration workflow retains the complete
per-case solver logs, inputs and conservation ledgers in the `source-mass-packing-*` artifact,
even on failure. Locally, set `SOURCE_MASS_EVIDENCE_DIR` to retain the
test work directories. The isolated two-layer case compares diagnostics
enabled and disabled with identical initial conditions and thread count,
requiring exact equality of accepted timesteps and conservative outputs.
The environment value can explicitly disable the diagnostics.
The monocomponent path needs only total mass. Invalid inventories or
non-advancing steps are fatal; no component flux clipping or
post-update mass redistribution is introduced. Using the same
central-upwind transport coefficients for mass, species and sensible
energy preserves the linear isothermal mixture identity for uniform
profiles and common temperature (subject to roundoff).

The stationary single-layer material-contact treatment suppresses
conservative numerical transport at exactly resting wet endpoints on a
common bed when their reconstructed hydrostatic pressures agree within
the existing pressure-scaled roundoff comparison. Source traces are
excluded. The hydrostatic path and cell-level cancellation are retained.
This is not a general coupled-layer or nonuniform-profile equilibrium
claim.

One coupled timestep applies the spatial residual followed by ordered
cell-local Lie groups. Group zero evaluates rates on the pre-spatial state
and limits the increments against the actual post-spatial candidate:

```text
q*       = q^n + dt*L(q^n)
R0       = S0(q^n, qp^n, ...)
R0_limit = Limit(R0, q*, dt, inventories)
q^(0)    = q* + dt*R0_limit
```

Positive groups operate on the accepted local state of the preceding group.
The registry validates source IDs, activation, method capabilities, scopes
and ordering at setup. Equal group IDs execute L1, L2, INTERLAYER in that
order. Physical modules retain their standard explicit, semi-implicit,
implicit REAL/COMPLEX and analytic entry points, including intentional
zero and unsupported-method contributions. They do not own grid traversal
or duplicate source formulas.

The source executor owns thread-local scratch and visits ordered groups
inside each cell. Trial arrays hold accepted candidates; the authoritative
fluid arrays are published after successful completion. Invalid spatial or
source candidates are fatal: no recoverable whole-step substrate rollback,
time-step retry or post-update clipping. Geometry-local deferred publication
is distinct from a recoverable whole-step mechanism. Failure diagnostics
identify the rejected state. OpenMP uses shared worklists, disjoint writes,
thread-local scratch and deterministic failure-witness selection.

The runtime accumulates accepted physical step lengths with a compensated
clock. The main loop clips the proposed step at the earliest active output,
runout, probe or final-time event and retains the existing growth and
stability restrictions. A reached event may re-anchor the accumulated
clock within one representable spacing under the existing step-size
condition, without increasing the physical step used for spatial/source
integration. The compensation is part of the binary checkpoint.

### Implemented physical source families

- Rheology: Voellmy, plastic, temperature-dependent lava, lahar,
  empirical, quadratic, Froude-dependent, Lucas, granular mu(I) and
  combined mu(I)/Voellmy resistance. Each law uses the configured
  treatment capabilities, dry handling and physical parameters.
- Thermal: atmospheric radiative and convective cooling is available only
  with `LAVA_FLAG=T`, as is the restricted analytic lava basal-contact and
  deposit model described below. Temperature-dependent constitutive laws
  and sensible heat carried with mass exchange are distinct from cooling.
- Pore pressure: optional Darcy evolution and associated configured gas
  loss/transfer; effective normal stress couples to supported rheologies.
- Stochastic: Ornstein–Uhlenbeck-type transported state and configured
  effective friction fluctuation, with reproducible restart history.
- Material exchange: solid erosion, deposition/settling, ambient
  entrainment, liquid-carrier loss, vaporization and lava immobilization,
  with common donor/packing limits and conservative state transactions.
- Injection: circular and fissural bottom sources, radial source and
  boundary trace injection. Cell-source windows are averaged over the
  actual physical-time interval. Boundary traces are not cell-volume
  injection. The actual catalog and input validation determine availability
  and treatment compatibility in each configuration.
- Interlayer: bidirectional settling/elutriation and analytic Chézy drag,
  with layer contact/exposure determined by wetness.

## 3. Coupled two-layer pressure and physical exchange

The shared terrain is $B$; surfaces are $\eta_1=B+h_1$ and
$\eta_2=B+h_1+h_2$. With $L=\Gamma_2 h_2=\rho_2 g'_2 h_2$,
the additional horizontal pressure terms are

$$
S_{\mathrm{inter},1}=-G h_1\partial_j L,\qquad
S_{\mathrm{inter},2}=-L\partial_j(Gh_1).
$$

The other L2 pressure contribution is already included in the hydrostatic
path. The nonnegative L2 buoyancy-pressure clamp is retained. The geometry
metric and curvature derive from $B$, not the mobile interface. The coupled
operator reuses both layer reconstructions and the shared face worklist.
These pressure terms are spatial, not Lie sources.

The existing total-depth face-speed envelope evaluates the single-layer
bounds at $H=h_1+h_2$. Its real gravitational characteristic bound is
conditional on the assumptions derived in
[Two-layer hyperbolicity](TWO_LAYER_HYPERBOLICITY.md). It is not a full
coupled eigensystem or hyperbolicity detector. Density inversion and
interlayer shear can give complex roots; a smaller timestep does not restore
hyperbolicity.

### Paired material transfer

Settling can populate dry L1; elutriation can populate dry L2. Both
directions share an EXPLICIT Lie group; the paired coordinator evaluates
both donors from one snapshot. Gross solid and carrier withdrawals are
limited against original donor inventories and both final packing states.
Newly received material cannot be spent within the same transaction.

Let `S_i >= 0` denote accepted L2-to-L1 solid-volume settling rates and
`E_i >= 0` accepted L1-to-L2 elutriation rates [m/s]. Let `D_c >= 0`
be the accepted downward L2 carrier-volume rate and `U_c >= 0` the
upward L1 carrier-volume rate. The paired source uses:

```text
solid i, L1:  +rho_s(i) * (S_i - E_i)
solid i, L2:  -rho_s(i) * (S_i - E_i)

carrier, L1: +rho_c,2 * D_c - rho_c,1 * U_c
carrier, L2: -rho_c,2 * D_c + rho_c,1 * U_c
```

The densities multiplying carrier rates are the **source donor**
densities; recipient carrier-volume changes are obtained from transferred
mass using the recipient density. Consequently, carrier **mass** is
antisymmetric, but carrier **volume** need not be the same on the two
sides when densities differ.

For each interlayer source evaluation, L1 and L2 receive opposite
conservative rates for total mass, each solid species, any additional
gas species, x/y momentum and sensible thermal energy. Settling solids
carry an interpolated interfacial velocity and L2 temperature;
elutriated solids carry L1 velocity and temperature. Each gas stream
uses the properties of its own donor.

These equalities are **source-level invariants**, not statements about
the full-system energy including kinetic, gravitational, terrain and
boundary contributions.

The upward carrier request for lifted solid-volume rate $E_i$ is
$U_c=(1-\alpha_{lift})\sum_i E_i/\alpha_{lift}$.
`ELUTRIATION_SOLID_VOLUME_FRACTION=-1` uses current mean L1 donor
composition; a positive prescribed value specifies the transferred stream,
not L2 concentration. `LIMIT_SOLIDS` preserves the requested ratio by
limiting solids; `ALLOW_CONCENTRATED` permits less co-lifted carrier.
The settling rate reuses the basal deposition-volume kernel with L2
properties. The paired limiter supplies the minimum downward carrier
stream needed for L1 packing. Carrier mass, not carrier volume, is
antisymmetric when densities differ.

The current conservative masses own the gross donor budgets; the Lie
evaluation snapshot supplies physical rates and transferred properties.
Each transported gas and residual ambient gas is independently bounded.
A relative finite-precision margin acts on paired increments, never by
clipping the recipient masses. Both states pass the same strict
conservative validation and canonical primitive conversion before commit.

Maximum packing is a mass-exchange constraint, not a global mathematical
admissibility condition. For each recipient, the final solid concentration
must not exceed the larger of its entry concentration and the physical
maximum. In uniform columns this is equivalent to a lower bound on
the carrier/solid volume ratio. The fixed-density paired limiter selects
the two gross solid factors jointly by maximizing their minimum, then
settling, then elutriation over the projected linear mass constraints.
It retains the existing capped parcel request and chooses the largest
feasible co-lift in concentrated mode and the minimum downward carrier.
Zero transfer is always feasible. The final thermodynamic check uses shared
conservative phase volumes in `state_mixture`. For an ideal gas the
shared affine-state residual in `state_mixture` is quadratic,
`E*G/p-beta*Vs*C`; the incompressible case is linear. Its roots delimit
additional carrier intervals. Independent scaling and carrier correction
form a coupled quadratic feasibility problem; gas-solid packing is
not generally convex along conservative mixing paths. The current
bounded common-scale reduction is retained rather than assuming
monotone feasibility. No permissive packing tolerance is used to construct states.
A pre-existing overpacked state is not forced to recover through an
unrelated exchange. Uniform external mass-exchange groups with nonzero exchange also check
the actual recipient with their existing common rate scale. The entire
coupled group's rate is reduced if needed, consistently with the existing
inventory limiter; an inactive exchange does not constrain other sources.
Nonuniform particulate profile branches do not currently support mass
exchange, and analytic pure lava has no dispersed solid packing constraint.
The spatial operator and constitutive laws remain unchanged; the
diagnostic records overpacking independently of acceptance.

Substrate deposition is restricted to L1. Ambient entrainment is external;
L2 settling is interlayer rather than direct substrate deposition. Darcy
gas removed from L1 goes into L2 when the paired transfer is configured,
and otherwise is an external loss. The accepted two-layer pore-pressure
closure assigns zero excess pore pressure to material deposited from L2.
For equal group IDs, L1 deposition and L2 entrainment precede the interlayer
transfer. Newly lifted material in an initially dry L2 cannot be entrained
by an earlier same-ID group until a later timestep.

### Interlayer momentum drag

The positive-ID ANALYTIC Chézy group requires both layers wet. It holds
their masses fixed, conserves total horizontal momentum and relaxes relative
velocity, decreasing relative kinetic energy. **Dissipated mechanical energy
is not added to sensible heat.** This is an accepted physical approximation,
not an incomplete heat source. Paired source antisymmetry is not a proof
of full thermodynamic or mechanical-energy conservation.

## 4. General vertical-profile architecture

No new prognostic variables, persistent vertical meshes or alternate
primitive state are introduced. For $\xi=z/h$, horizontal velocity has a
constant direction and $\mathbf u=f_u(\xi)\mathbf U$,
$\langle f_u\rangle=1$. The primitives $\mathbf U,\overline T$ are
unweighted depth averages, while composition uses integrated mass
fractions $X_j=Q_j/M$ (including the residual carrier). Derived density
and mean solid-volume fractions are $M/h$ and $Q_{s,i}/(h\rho_{s,i})$.
A local EOS evaluated at the mean primitives is not in general the
stratified mean density. Dry states and absent species avoid singular
quotients.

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

### Constituent moments

Let $\langle a\rangle=\int_0^1 a(\xi)\,d\xi$ and
$m_j=\rho_j\alpha_j$ denote the local partial mass density of constituent
$j$, including the residual carrier. Define $X_j=Q_j/M$, with the residual
carrier mass fraction obtained by closure, and use the normalized moments

$
K_{j,1}=\frac{\langle m_j f_u\rangle}{\langle m_j\rangle},
\qquad
K_{j,2}=\frac{\langle m_j f_u^2\rangle}{\langle m_j\rangle},
$

$
E_j^*=\frac{\langle m_jT\rangle}{\langle m_j\rangle},
\qquad
H_j^*=\frac{\langle m_jTf_u\rangle}{\langle m_j\rangle}.
$

With the existing constant constituent specific heats $c_{p,j}$, assemble
the conservative quantities through the common identities

$
M=h\overline\rho,\qquad Q_j=MX_j,\qquad
\mathbf P=M\mathbf U\sum_j X_jK_{j,1},\qquad
Q_E=M\sum_j X_jc_{p,j}E_j^*.
$

The corresponding advective coefficients are

$
C_j=K_{j,1},\qquad C_M=\sum_jX_jK_{j,1},
\qquad
C_P=\frac{\sum_j X_jK_{j,2}}{\sum_j X_jK_{j,1}},
\qquad
C_E=\frac{\sum_j X_jc_{p,j}H_j^*}{\sum_j X_jc_{p,j}E_j^*}.
$

These relations are family-independent. Enforce the identities after
interpolation, in particular $Q_j=MX_j$ and $\mathbf P=M C_M\mathbf U$;
do not independently interpolate redundant conservative components or
coefficients. Absent constituents contribute zero to the sums; normalized
moments with zero denominators require a validated limiting representation
or may be omitted when their contribution is exactly zero. Do not divide
by a vanishing constituent inventory. Other transported scalars retain their supported physical definitions;
a uniform vertical primitive profile alone does not establish a unit
advective correction.

The moments define a mathematical contract, not a requirement to store
every moment independently. Use exact common constitutive identities,
constant datasets and shared moments wherever applicable. Any further
factorization must preserve the same conservative map and advective fluxes.

The standalone Fortran generator uses the common NetCDF moment contract,
adaptive sampling and shared material laws. Uniform, Keim and Biagioli
reference families are selectable. The generic table evaluator uses
per-dataset independent axes, common moment identities and REAL/COMPLEX
interpolation; the family name is provenance, not a hot-path dispatch key.
The state inversion recovers geometrical primitives from the conservative
inventories, respecting sampled domain and basal concentration constraints.
The analytic lava branch uses its common local kernel instead of a table.

Thin-layer activation is $\omega=0$ at and below $h_{min}$,
$\omega=1$ at and above $r h_{min}$, and $s^2(3-2s)$ between the
thresholds with $s=(h-h_{min})/((r-1)h_{min})$. The blend acts on
local normalized primitive profiles before products and integration;
do not linearly blend already integrated flux corrections. Above the
lower threshold invalid coordinates or physical profiles are rejected,
not clipped, extrapolated or silently replaced by uniform ones.
Boundary velocity/discharge uses Favre transport; prescribed initial
velocity is the geometrical mean.

### Keim moving dilute column

The supported production domain is a single one-dimensional moving
gas-particle layer (air and up to two configured additional gases), no slope correction and
only active nonstochastic quadratic resistance in a positive Newton
group, matching table friction. The raw velocity is a normalized
regularized logarithmic profile, with an upper constant-speed region
when required. Class concentration profiles are exponential with
appropriate upper constant region; temperature is vertically uniform.
The shared terminal-settling kernel evaluates class settling speed
as a function of temperature. A single normalized solid moment table
uses $(h,w_i(T)/|\mathbf U|)$ and the carrier moments follow by residual
volume. Combined basal concentration and dilute/packing admissibility
are enforced, not merely individual axis bounds.

For $N=\langle\ln(1+30\min(z,\delta)/k_s)\rangle$, the mean-density
stress closure $\tau_b=\bar\rho_m C_f|\mathbf U|^2$ gives

$$
\epsilon_m=C_f|\mathbf U|N(z+k_s/30)(1-z/\delta),\quad
\epsilon_s=\beta_{sm} C_f|\mathbf U|N(\delta/6+k_s/60).
$$

On the split branch $N=\kappa/\sqrt{C_f}$; the full-depth branch uses
the actual normalized velocity gradient. The generator and solver
require the stress-consistent diffusivity metadata. Shared settling
does not reproduce every drag convention of the original Keim model.
The momentum update solves backward Euler in the conservative
momentum $\mathbf P=M C_M\mathbf U$; the old uniform analytic
velocity map is not valid for this nonuniform closure. Thin uniform
activation retains the drag. Nonuniform zero speed above $h_{min}$
is outside the supported moving domain.

Kinetic energy and its advective flux can be computed using second
and third velocity moments in scientific diagnostics. Neither is
an independent prognostic variable. The prescribed full-profile stress
work is not generally equal to the kinetic loss inferred from the
reduced momentum equation. No artificial correction is used.
The [verification record](VERIFICATION_AND_VALIDATION.md#vertical-profile-acceptance)
describes the supported scope and mechanical-energy limits.

### Frozen-coefficient characteristic approximation

The implemented approximation estimates characteristic speeds separately
for each layer and each horizontal direction using only the reduced
mass and normal-momentum system. This is a deliberate simplification,
not an eigensystem of the full vertically profiled model.

At each reconstructed wet face trace, let $U_n$ be the geometrical
mean normal velocity, $M=h\overline\rho$ the integrated mass, and
$P_n=M C_M U_n$ the integrated normal momentum. Evaluate $C_M$ and
$C_P$ from the same local tabulated moments as the advective flux.
Freeze these coefficients, the mixture density and the reduced
gravity in the local linearization; they are not fixed globally or
throughout the simulation. Keep the existing slope metric $G$ and
hydrostatic/nonconservative pressure closure.

The normal advective fluxes in this reduced system are

$
F_M=P_n,\qquad
F_{P_n}=\beta\frac{P_n^2}{M},\qquad
\beta=\frac{C_P}{C_M}.
$

With $v=P_n/M=C_M U_n$, the local reduced characteristic matrix,
including the existing hydrostatic contribution, is

$
A_{\mathrm{red}}=
\begin{pmatrix}
0 & 1\\
Gg'h-\beta v^2 & 2\beta v
\end{pmatrix}.
$

The directional wave-speed estimates are:

$
\boxed{\lambda_n^\pm=C_P U_n
\pm\sqrt{C_P(C_P-C_M)U_n^2+Gg'h}.}
$

The uniform limit $C_M=C_P=1$ recovers the existing single-layer
formula. The moment inequality $C_P\ge C_M>0$ follows from the
density-weighted Cauchy–Schwarz inequality for an admissible wet
profile with nonnegative velocity shape. Thus the profile correction
to the radicand is nonnegative for consistent moments; this does not
guarantee real eigenvalues for every buoyancy state.

**Effects intentionally omitted from this approximation:**

- Derivatives of the profile-dependent coefficients with respect to
  thickness, velocity, temperature and composition, including the
  settling-ratio dependence and the thin-layer blending derivative.
- Thermodynamic and compositional coupling of the mass and momentum
  equations to the energy and individual constituent mass equations,
  including variations of bulk density and reduced gravity.
- The additional characteristic modes associated with transverse
  momentum, energy, species and optional transported scalars. No claim
  is made that the reduced pair encloses those modes.
- Coupled two-layer eigenmodes, including interlayer pressure coupling
  and the effects of relative motion and stratification between layers.
  Retain the existing two-layer coupling and wave-speed strategy for
  now; do not interpret it as a newly derived coupled eigensystem.

These are omissions from the characteristic approximation only.
The conservative map, corrected advective fluxes, transport of all
conserved components and existing pressure coupling remain unchanged.
There is no new assumption that the actual profiles are uniform or
that their coefficients are constant between cells or time steps.

The two reduced eigenvalues are provisional estimates for the HP-PCCU
wave-speed and CFL calculations, not proven upper and lower bounds on
the eigenvalues of the full system. They do not establish full-system
hyperbolicity, positivity or stability. Preserve the existing uniform
and dry-state treatment. Explicitly assess non-real radicands rather
than interpreting a negative radicand as evidence of hyperbolicity.
Reuse the face-local moments already required by the conservative and
advective maps wherever possible, without introducing an independent
representation of the coefficients or redundant table evaluations.

Cerminara kernels and their internal test fixture exist, but that
family is not selectable in the public generator or solver. No
nonuniform coupled-layer interface, unsupported rheology or additional
source activation is implied by the common architecture.

## 5. Biagioli analytic lava and immobile-deposit thermal model

### Physical scope and canonical inventory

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
cooling of exposed deposits is included in this model.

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

The supported configuration is a single mobile pure-lava layer (no separate
solid or gas constituents), with active Newtonian-in-shear viscous
rheology and zero yield stress. This matches the shared lava/deposit
material inventory assumed by this model. Preserve
existing uniform-profile simulations, including their source laws when
new options are absent. Do not activate nonuniform mobile-layer interfaces
or general two-layer lava coupling. Reuse existing terrain/atmosphere
exposure rules. Bottom injection uses the permanent geometric source-cell closure described below. The fixed no-injection protocol is specified
in the verification document.

### Velocity and thermal closure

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
axis restriction that forbids it. The analytic closure enforces its temperature admissibility domain,
including signed reverse fluxes and thin mobile or deposit layers.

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

### Thermal source integration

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
injection follow the permanent source-cell contract below. Other injection families, curvature, mixed
constituents and two-layer runs remain excluded.
Existing lava deposit inventories must be finite and consistent at initialization
or restart: positive depth requires positive sensible energy and zero depth
requires zero energy.

The cell-local basal law
`src/physics/thermal_laws/thermal_basal_conduction_2d.f90`
is a distinct registered source from atmospheric cooling, with explicit,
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
energy increment; mixed Newton groups over an existing deposit obtain the paired basal
increment from the accepted mobile change minus the external atmospheric
backward-Euler increment, as specified in the Newton contract below. Do not reevaluate internal exchange
in the deposit loop. Ground loss without deposit is external.

### Deposition and energy exchange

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

For a positive EXPLICIT Lie group containing only deposition of analytic-profile lava, the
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
deposit gain. The executor uses the accepted energy transfer rather than an independent
reconstruction from mean temperature. Preserve accepted
momentum/mass transfer and bed geometry accounting, and avoid double
subtraction when deposition and cooling occur in the same step.

### Independent deposit cooling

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

### Geometrically permanent source cells

The existing group-zero injection law remains unchanged: a positive bottom
volume flux adds mass and sensible heat at the prescribed mean injection
temperature, but adds no horizontal momentum. Conservative state
conversion is unchanged. For Biagioli lava, any cell with a positive
bottom-source geometric coverage is a source cell for the entire simulation,
irrespective of injection amplitude, pulse, ramp, or cessation.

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

The geometric classification and accepted injection rate remain distinct;
no duplicate mask or state is maintained. Application verification is
recorded in [Verification and validation](VERIFICATION_AND_VALIDATION.md).

## 6. Conservative Newton solver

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

The shared linear viscous kernel evaluates its momentum components directly:
underflow of a squared speed must not suppress a representable momentum
rate or its complex-step derivative. The semi-implicit momentum sign
limiter compares signs rather than products that may underflow. The
existing constitutive laws, dry-state conventions and tolerance constants
are preserved. Exact near-dry thermal and viscous application witnesses
remain in the source-registry regression. These safeguards apply to
the common numerical solver, not just lava.

## 7. Output, restart, diagnostics and distribution

The ordinary executable handles single- and two-layer initial states,
shared terrain/substrate, native scalar NetCDF visualization variables and
one canonical binary checkpoint. Layer-specific fields are unsuffixed for
one layer and use `_l1`/`_l2` for two layers. NetCDF does not serialize
the multidimensional conservative state; the checkpoint is the complete
continuation state, including runtime (with clock compensation) and
stochastic history. Native conservative ASCII snapshots use
`ES25.16E3` (17 significant decimal digits) and whitespace-separated
records; read/write round-trip precision is binary64. Output does not
zero small accepted conservative components in memory. An ASCII initial
state is not a full binary continuation checkpoint. Existing
output paths and CSV histories are checked before restart append.
No historical checkpoint readers are kept. See the user manual's
[initialization and restart](website/getting-started/initial-conditions.md),
[NetCDF fields](website/getting-started/netcdf-fields.md) and
[output files](website/getting-started/output-files.md).

The optional `CONSERVATION_BUDGET_DIAGNOSTIC_FLAG` defaults to false.
The solver accumulates accepted transport, mass and sensible-thermal
source contributions, interlayer and lava-deposit transfers and external
thermal terms; the restartable CSV reports independent residuals.
The ordinary and diagnostic Lie paths share static specialized kernel
bodies, with no added cell/face sweeps, allocations, source evaluations
or reductions when disabled. The recorded local baseline and final interlayer comparisons show exact
cross-revision conservative output equality for the final consolidation
and a small measured Etna wall-time increase (1.69%) with both diagnostics
disabled. The scope is two short four-thread workloads. See the
[verification record](VERIFICATION_AND_VALIDATION.md) for scope and limits,
and the
[diagnostic schema and sign conventions](CONSERVATION_BUDGET_DIAGNOSTICS.md).

Builds support configured Fortran compilers, optimized and strict/debug
profiles, OpenMP, NetCDF Fortran and LAPACK. Existing validation workflows
cover source/documentation, physical and numerical regressions, solver
integration, generator and benchmark runs. The publication workflow
generates MkDocs and Doxygen; distribution uses gated releases and GHCR.
See the [workflow catalogue](../.github/ACTIONS.md).

### Mixed-gas Keim lookup and integration

The Keim offline generator and table evaluator now use a packed
composition-simplex lookup of terminal speeds and their local upper
envelopes, with zero additional gases as the degenerate one-vertex
case. The normalized moment grid remains two-dimensional in thickness
and settling ratio. Gas catalog metadata is validated before use;
temperature and composition tangents propagate through the same
interpolation cell. The full simulation permits the matching catalog;
the single-layer one-dimensional geometry, fixed quadratic Newton
resistance and remaining source restrictions are unchanged. The
full-solver mixture validation matrix is defined in
[Verification and validation](VERIFICATION_AND_VALIDATION.md).
