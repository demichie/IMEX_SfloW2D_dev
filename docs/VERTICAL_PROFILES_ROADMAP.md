# Vertical profiles — implementation roadmap

**Status:** Block A completed within the tested closure and domain scope.
The standalone generator, three physical kernels, thin-layer moment blend,
adaptive sampling and shared Keim settling-ratio representation passed
optimized and strict/debug regression studies, including the combined
full-range Keim table, in Actions run 46522397132 at commit 8b9b5ea.
Block B is in progress. The standalone REAL table reader, generic
interpolation, domain checks, thin-layer blending and direct moment
assembly are implemented and covered by dedicated runtime tests.
Native NetCDF-Fortran runtime and selective conservative-only evaluation
and assembly passed both optimized and strict/debug jobs in Actions run
46530017928 at commit c075c93. The standalone wet REAL inversion now
implements sequential safeguarded corrections and optional vector Aitken
acceleration; coupled manufactured and physical round-trip regressions
are included and passed both optimized and strict/debug jobs in Actions
run 46590220172 at commit 34710f0. A systematic inverse-coverage study
is now included. The optimized evidence of run 46594383646 at b5856f3
identified 76 distinct valid Keim states with an inadmissibly slow uniform
seed (152 failed mandatory attempts); no mandatory iteration failed after
an admissible seed. Bounded initial-speed recovery passed both optimized
and strict/debug jobs in Actions run 46596967135 at commit 77da2a4.
All 967 sampled physical states were recovered from the uniform estimate
with and without Aitken; all 74 invalid-target attempts were rejected.
Perturbed-seed failures remain basin-of-convergence diagnostics, not
production initialization guarantees. The standalone REAL performance
benchmark passed in Actions run 46600608609 at commit 220457b, including
per-sample OpenMP reproducibility across 1, 2, 4 and 8 threads. The
standalone COMPLEX direct map and implicit inverse tangent passed both
optimized and strict/debug jobs in Actions run 46606230347 at commit
9526bfa, within the tested branch-local derivative scope. Canonical layer
configuration input, ownership, physical compatibility and setup-only
solver linkage passed the static audit (46614513175), optimized/debug
profile suite (46611320205), cell regressions (46614537582), and full
solver integration/OpenMP/two-layer suite (46614560096), all at d96ada9.
Profile-aware Cartesian state conversion, dry/thin dispatch, physical
state recovery, shared carrier moment partition, and layer-specific
conversion calls passed the static audit (46629586529), optimized/debug
profile suite (46629622426), cell regressions (46629652551), and full
solver integration/OpenMP/two-layer suite (46629679390), all at c4bc9c7.
The common advective corrections and factored HP-PCCU transport passed
the static audit (46635332503), optimized/debug profile suite
(46635491757), cell regressions (46635356344), and full solver
integration/OpenMP/two-layer suite (46635313824), all at a18f648.
The initial characteristic-speed approximation has been agreed:
a single-layer, frozen-coefficient mass/normal-momentum reduction
(Section 8). The reduced wave kernel, active-face moment reuse and
extension of the existing total-depth envelope passed the static
(46642269795), cell (46642238223), solver (46642213235) and profile
(46642114317) Actions at 04bab2b.
The initial controlled Cerminara transport comparison exposed excessive
front acceleration and a mechanical-energy residual even with uniform
concentration. The prescribed nonuniform velocity closure is not generally
energy conservative. Cerminara simulation activation is suspended; the
standalone generator, reader and isolated transport kernels remain testable.
The Keim diffusivity correction and setup-time profile/rheology checks below
supersede the earlier no-source simulation configuration. Earlier passing
Actions are historical evidence, not validation of the corrected closure.
The corrected Keim generator and compatibility checks passed optimized/debug
in run 46702776033 at b04193e7. Static, cell and solver integration passed at
1cd4dfbf (46719973579, 46719948768, 46707440233) after the raster regrid fix.
The restricted Newton quadratic source path is now enabled for single-layer
one-dimensional air flows with slope correction disabled, subject to the
existing closure domain. Moving-column source regressions are prepared;
verification of this new block, arbitrary wet/dry propagation and
mechanical-energy diagnostics remains pending.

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

| Primitive quantity | Definition | Averaging convention |
| --- | --- | --- |
| Thickness | $h$ | Not an average |
| Horizontal velocity | $\mathbf U=(U,V)=h^{-1}\int_0^h\mathbf u(z)\,dz$ | Unweighted depth average of each component |
| Temperature | $\overline T=h^{-1}\int_0^h T(z)\,dz$ | Unweighted depth average |
| Solid composition | $X_{s,i}=Q_{s,i}/M$ | Density-weighted mass fraction |
| Additional-gas composition | $X_{g,j}=Q_{g,j}/M$ | Density-weighted mass fraction |

The term geometrical depth average denotes the unweighted spatial
average $h^{-1}\int_0^h a(z)\,dz$, not a geometric mean in the
mathematical sense. Among the primitives above, only the two horizontal
velocity components and temperature use this averaging convention.

Here $M=Q_M=\int_0^h\rho(z)\,dz$ is the total mixture mass per unit
horizontal area. The composition primitives are integrated mass fractions,
not geometrical averages of the local mass or volume fractions. In
particular,

$
X_{s,i}=\frac{\int_0^h\rho(z)x_{s,i}(z)\,dz}{M}
\neq \frac{1}{h}\int_0^h x_{s,i}(z)\,dz
$

in general. The same distinction applies to additional gases. Use $X_i$
throughout the solver, never the geometrical mean $\overline{x}_i$ as a
substitute for the composition primitive. For positive integrated mass
and nonnegative constituent masses, these density-weighted fractions
satisfy $0\leq X_i\leq1$ and $\sum_i X_i=1$ over all constituents,
including the residual carrier. In particular,

$
X_{\mathrm{carrier,res}}
=1-\sum_i X_{s,i}-\sum_j X_{g,j}.
$

The existing composition closure and bounds therefore remain applicable
to the integrated fractions. They are necessary but not sufficient
conditions for local vertical admissibility: the tabulated domain must
also ensure the validity of the entire vertical profile. For dry states
with zero mass, retain the existing dry-state convention without dividing
by $M$.

Retain existing definitions for other transported scalars; their transport
must be consistent with the integrated conservative state.

Once the inversion has recovered the thickness of a wet layer, two
additional unweighted depth averages follow exactly from the conserved
inventories, without further iteration:

$
\overline\rho=\frac{1}{h}\int_0^h\rho(z)\,dz=\frac{M}{h},
\qquad
\overline{\alpha}_{s,i}=\frac{1}{h}\int_0^h\alpha_{s,i}(z)\,dz
=\frac{Q_{s,i}}{h\rho_{s,i}}.
$

The solid volume-fraction identity assumes constant particle material
density $\rho_{s,i}$. These are derived quantities, not independent
primitive variables or additional inversion unknowns. Do not extend
this identity to gas volume fractions with variable material density. Do not evaluate the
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

### Common normalized moments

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
by a vanishing constituent inventory. The initial treatment of any other
transported scalar must be established consistently with its existing
physical definition; do not assume that its advective correction is unity
just because its vertical primitive profile is uniform.

The moments define a mathematical contract, not a requirement to store
every moment independently. Use exact common constitutive identities,
constant datasets and shared moments wherever applicable. Any further
factorization must preserve the same conservative map and advective fluxes.

## 3. Profile families and layer compatibility

The offline generator must support interchangeable physical formulations,
subject to their physical applicability:

| Family | Reference formulation | Initial supported application |
| --- | --- | --- |
| Uniform | Existing depth-averaged closure; exact reference behavior. | All existing configurations. |
| Keim and de' Michieli Vitturi | Logarithmic speed with the applicable upper constant-speed region and exponential solid volume-fraction profiles; class-dependent settling. | Dilute air-particle flows for initial validation. |
| Cerminara, Brosch and Lube | Power-Gaussian speed and generalized exponential solid mass-fraction profile, with prescribed shape parameters. | Dilute gas-particle flows consistent with the initial adaptation below. |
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

### Keim and de' Michieli Vitturi

Use the regularized logarithmic velocity profile, with a constant-speed
upper region when required by the mean-velocity constraint. The boundary
layer thickness is obtained offline from the published closure. Use
class-specific exponential volume-fraction profiles with a constant upper
region where applicable. Normalize each concentration profile to its
prescribed geometrical mean volume fraction.

For initial validation, use vertically uniform temperature and an air
carrier, with fixed roughness $k_s$, friction factor $C_f$, von Karman
constant and sediment diffusivity parameter. For fixed configuration,
the normalized velocity moments depend on $h$; the solid moments and
boundary concentration factors depend on $h$, $|\mathbf U|$ and
$\overline T$ through the settling-to-diffusion ratio. The exponential
decay rate follows from $w_i/\epsilon_s$, where $w_i$ is the terminal
settling speed and $\epsilon_s$ is the prescribed sediment diffusivity.
Retain the appropriate full-depth and split-profile branches.

#### Agreed scientific correction: stress-consistent diffusivity

Retain constant $C_f$, fixed-bed roughness and the normalized logarithmic
velocity with $N=\langle \ln(1+30\min(z,\delta)/k_s)\rangle$. Prescribe
$\tau_b=\bar\rho_m C_f|\mathbf U|^2$ and
$\tau(z)=\tau_b(1-z/\delta)$ in the log layer. Derive momentum diffusivity
from $\tau=\bar\rho_m\epsilon_m\partial_z u$, using the actual gradient:

$
\epsilon_m(z)=C_f|\mathbf U|N(z+k_s/30)(1-z/\delta),\qquad
\epsilon_s=\beta_{sm} C_f|\mathbf U|N(\delta/6+k_s/60).
$

On the split branch $N=\kappa/\sqrt{C_f}$, recovering the published
expression. On the full-depth branch the original diffusivity is too high
relative to the prescribed stress and rescaled velocity gradient. The
correction retains the same two-dimensional moment axes and uses a new
conservative lower bound on $N$ in the basal admissibility envelope.
Regenerate Keim tables; the reader rejects the previous diffusivity law.
The mean density in the stress relation is a deliberate effective closure,
not a claim that the local density is uniform. A local-density stress law
would couple particle profiles through their diffusivity; defer it.
Retain local density in the integrated advective moments. The exponential
profile still uses the mean diffusivity over the log layer.

#### Mandatory simulation profile/rheology pairing

Validate each layer at input setup, independently of local thickness.
Uniform profiles impose no additional rheology restriction. Keim requires
active nonstochastic quadratic resistance, with the canonical layer
friction_factor matching the table cf metadata. The solver rheology
configuration remains authoritative; do not activate or replace it silently.
Biagioli requires active Newtonian-in-shear viscous lava resistance with zero
yield stress; this prerequisite alone does not validate its thermal/viscous
closure or authorize simulation activation. Cerminara is suspended until
a compatible resistance closure is established. The thin uniform blend
never disables the configured resistance. The fixed rough bed assumption
is not transferable automatically to a moving layer interface.

These compatibility checks are necessary, not sufficient for activation.
For the first controlled Keim simulations, permit only one quadratic basal
resistance in a positive NEWTON Lie group, no other physical source, no
slope correction and the existing single-layer one-dimensional air geometry.
The source is $-\bar\rho_m C_f|\mathbf U|\mathbf U$. The existing shared
REAL/COMPLEX kernels receive the geometric velocity recovered from the
canonical conservative state. With fixed $M$, composition and temperature,
the backward-Euler update solves

$
\mathbf P^{n+1}-\mathbf P^n+
\Delta t\,\bar\rho_m C_f|\mathbf U^{n+1}|\mathbf U^{n+1}=0,\qquad
\mathbf P=M C_M(h,|\mathbf U|,T,X)\mathbf U.
$

No independent velocity or coefficient storage is needed. The explicit
rate also uses geometric primitives, but explicit simulation activation is
deferred until a source-step stability and reversal policy is verified.
The existing analytic velocity flow assumes $P=MU$ and cannot be used for
a nonuniform selection: at fixed scalar state the speed equation involves
$C_M+U\partial_U C_M$, not a frozen coefficient. Reject the unsupported
analytic map instead of silently substituting Newton or freezing the
profile. The thin uniform branch retains the same active drag. Slope
correction is excluded because the current quadratic kernel would then
use the squared total rather than horizontal velocity.

The moving-column regression compares eight consecutive independent backward-Euler
roots with the interior conservative states for uniform and Keim profiles at
three depths, including the thin and smooth-transition branches. Per-step
momentum residuals and accumulated trajectory error are checked independently.
In the transition band the independent reference expands the products of
the separately blended velocity and density fields. A linear interpolation
of already integrated momentum or kinetic energy is not the agreed closure.
No changes to the constitutive law, source integrator or spatial operator are
needed for this verification block. The test-local mechanical-energy
diagnostic uses the second velocity moment for kinetic energy and the
prescribed full Keim shear law for the path integral of boundary-layer mean
velocity against momentum loss. Uniform and blended profiles are not assigned
a resolved shear transfer. The kinetic-energy discrepancy is reported, not
forced to vanish. Keim tables now sample and store the third velocity
moments for offline kinetic-energy flux diagnostics, with no change to the
solver's moment evaluation interfaces. The velocity-only control explicitly
uses uniform concentrations with the same physical catalogue and friction. Keep
the existing admissibility checks and no silent extrapolation, clipping
or uniform fallback. Wet zero-speed Keim states above h_min, arbitrary
dry-front propagation and explicit/analytic source methods remain open.
The initially wet spatial comparison keeps the material catalogue, mean
initial primitives, inlet Favre discharge and quadratic resistance fixed
for uniform, velocity-only and full Keim closures. Its offline diagnostics
reconstruct local kinetic energy and advective kinetic-energy flux from
the conservative snapshots and table moments. A complete mechanical-energy
budget (pressure work, potential energy and numerical fluxes) is still
pending. The prescribed stress work $\tau_b U_{bl}$ is generally not the
kinetic-energy loss inferred from the reduced momentum update. Do not
alter the momentum source merely to force agreement.

Reuse the existing terminal-settling kernel (Schiller--Naumann drag,
continuous high-Reynolds-number branch, and configured drag parameters
where scientifically applicable), not the deposition-rate procedure.
Before accepting this adaptation, compare the kernel and drag assumptions
against the original Keim implementation. Any difference must be
documented and validated. Do not introduce deposition activation,
time-step inventory limits or an additional concentration-dependent
hindrance term into the published exponential closure.

With uniform carrier density, the integrated mass fractions determine the
bulk density and mean solid volume fractions exactly through the common
mixture relations. For the concentration-independent terminal-settling
closure, solid profile moments share a single table on $(h,q)$ with
$q_i=w_i(\overline T)/|\mathbf U|$. Each class uses its own
one-dimensional terminal-speed lookup. No class-specific moment
copies or Cartesian grid in all solid concentrations are necessary. Carrier
moments follow from the residual carrier volume and the solid moments.
Validate the factorization against independent profile integration.
The combined domain must still enforce local mixture admissibility:
all solid profiles are nonincreasing, so the total basal concentration
must satisfy the validated dilute-regime and packing bounds. Individual
species table coverage does not establish mixture validity.

At zero or very small speed, the turbulent diffusivity can vanish and
the equilibrium concentration closure may cease to be physically
admissible. Establish supported wet-state ranges and limits offline;
do not introduce an artificial velocity floor or an automatic uniform
fallback. Verify the small-thickness and profile-transition regimes.
Additional gases require separate validation of the carrier viscosity
closure: the existing Sutherland path uses an air density in converting
dynamic to kinematic viscosity, which is not generally the mixture-gas
density. Do not silently change the existing deposition physics.

#### Required follow-up: gas-mixture viscosity and settling

**Status: pending; explicitly retained as a scientific development task.**
Complete the initial air-only Keim integration first, then correct and
validate the gas-mixture constitutive model throughout IMEX, including
simulations with uniform profiles. Use the actual gas-phase mass fractions
and mixture gas constant to obtain the carrier density. Establish a
physically justified dynamic-viscosity mixture law (for example, assess
Wilke's rule and the required species transport data), then compute the
kinematic viscosity using the same carrier density. Reuse a single
constitutive implementation across all affected settling and deposition
consumers; audit their dependence on carrier composition and temperature.

Extend the Keim settling-speed evaluation to depend on temperature and
gas composition, retaining the shared two-dimensional moment table in
thickness and settling-to-flow speed ratio. Decide between direct local
settling evaluation and an auxiliary lookup after accuracy and performance
assessment. Revalidate the ratio domain, conservative basal envelope and
dilute admissibility for the extended gas-composition range. Require
consistent REAL/COMPLEX derivatives where needed, recovery of the pure-air
limit, independent mixture-viscosity and terminal-speed reference tests,
and representative integrated simulations. The existing additional-gas
restriction remains in force until those gates pass. No mixture law or
change to the current deposition physics is selected by this roadmap item.

### Cerminara, Brosch and Lube

Use the prescribed power-Gaussian velocity shape and generalized
exponential **local solid mass-fraction** shape. Do not reinterpret the
published mass-fraction profile as a volume-fraction profile. The initial
adaptation assumes uniform temperature, constant relative gas composition
and constant relative solid class composition along the vertical.
Prescribe the shape parameters in the generator. The stationary benchmark
values ($a=0.2374$, $\chi=3.6$, $\phi=0.0498$, $\zeta=1.74$) are a
reference configuration to verify against the original paper, not
universal defaults or a state-dependent closure.

For nonzero total solid mass fraction $X_s=\sum_iX_{s,i}$, let
$r_i=X_{s,i}/X_s$ and define the equivalent solid density by
$1/\rho_s^*=\sum_i r_i/\rho_{s,i}$. For a prescribed positive shape
$g(\xi)$, set the local solid mass fraction to $Ag(\xi)$ and solve
offline for its amplitude:

$
X_s=\frac{\langle\rho Ag\rangle}{\langle\rho\rangle},
\qquad
\rho=\frac{\rho_c}{1-bAg},
\qquad b=1-\frac{\rho_c}{\rho_s^*}.
$

Here $\rho_c$ is the vertically uniform gas-carrier density. For
$0<b<1$ and admissible $Ag$, the right-hand side is strictly increasing
in $A$; the $b=0$ limit is linear. Existence must also be verified over
the selected physical domain. Treat the solid-free limit separately
without forming undefined class ratios.

With prescribed shapes, the normalized solid and carrier velocity
moments depend on $(X_s,b)$, not separately on thickness, speed or each
solid mass fraction. All solid classes share the same mass-normalized
velocity moments; their different material properties are retained in
the general constituent sums. Obtain the local boundary volume fractions
through the mixture constitutive relations. Verify this reduction,
normalization and boundary data against independent integration and the
original benchmark. This adaptation does not claim to reproduce measured
vertical grain-size or temperature stratification.

### Biagioli et al.

Use the prescribed parabolic velocity profile and the piecewise-linear
temperature profile with a basal thermal boundary layer and a constant
upper temperature. For homogeneous, vertically constant density,
composition and specific heat, the velocity shape has unit mean,
second moment $6/5$, basal value zero and top value $3/2$. Consequently
mass, momentum and sensible-energy conversion recover their uniform-state
forms, while advective momentum and energy fluxes retain the profile
corrections.

The thermal closure uses the relative boundary layer thickness parameters
$n\geq1$ and $m\geq1$ ($\delta_T=h/n$, $\delta_{soil}=mh$), lava and
soil conductivities $k_{fl},k_{soil}>0$, and undisturbed soil temperature
$T_{soil}$. For fixed parameters, the bottom and top temperatures and
thermal advective moment depend only on $\overline T$. Variable soil
temperature or variable boundary layer parameters require corresponding
table coordinates or a different validated dataset. Store the constant
and temperature-dependent results through the common data contract;
do not embed the parabolic or thermal closure in IMEX.

The generator uses the published steady thermal-interface relation
(equations 10--18) only to determine the profile. New conductive,
radiative, convective and viscous-heating source laws are outside this
roadmap. Before solver activation, address the validity of the basal
thermal profile at a mobile interface and in vent/source cells, for
which the original model assumes no basal conductive cooling and a
uniform temperature profile. Do not silently switch profiles in those
cells.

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

### Horizontal boundary-condition contract

Keep the existing boundary namelists. H_BC is thickness, T_BC is geometrical
mean temperature, and XS_BC/XG_BC are integrated constituent mass fractions.
HU_BC and HV_BC prescribe thickness times mass-weighted (Favre) velocity,
not thickness times geometrical velocity. For the conservative mass M and
Cartesian momenta Q_x,Q_y, the prescribed vector is h*(Q_x,Q_y)/M; its
components have units m2/s. The physical mass flux normal to the inlet is
the prescribed normal discharge multiplied by M/h. Equal inlet states
therefore give equal mass flux when the bulk densities agree; constituent
and energy fluxes may differ because their transport moments differ.

Internal primitives and generator coordinates remain geometrical. Recover
the coupled velocity vector using the canonical mass coefficient, directly
for speed-independent profiles or by the safeguarded isothermal inverse
for the current speed-dependent Keim family. Keep prescribed thickness,
temperature and composition fixed. Apply this conversion in both boundary
slope reconstruction and final selected-depth face construction. Neumann
and extrapolated discharge gradients use the same Favre definition on
interior cells; the existing outward-only condition remains unchanged.
The exact uniform branch is unchanged. A prescribed nonzero discharge
on a definitively dry face remains inadmissible. No silent profile
fallback or change in the advective flux or wave-speed definitions.

The former source-free Cerminara inlet and closed comparisons are now
rejection regressions at simulation setup. Retain the uniform inlet and
closed inventory and front-advance checks, and retain isolated nonuniform
conversion, wave-speed and spatial-operator tests. The Keim boundary
conversion is covered locally; moving wet/dry Keim simulations with the
required resistance still need a compatible closure domain and separate
verification.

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

Use the normalized constituent moments of Section 2 and a collection of
independent datasets, each with its own subset of coordinates and rank.
Support scalar (zero-axis) constants and multidimensional datasets with
shared axes or shared moment data where justified. The evaluator assembles
the requested outputs using the same general conservative and
constitutive identities for every family. Do not impose a full Cartesian
table over all primitive variables. Reduced coordinates such as total
solid mass fraction and equivalent material density must be obtained
through explicitly defined common state/constitutive operations, not
family-specific runtime closures. Establish the minimal set of supported
coordinate definitions and verify that the three families fit it before
finalizing the schema. Do not introduce an expression language or a
general-purpose interpreter for physical formulas.

Use NetCDF as the common on-disk format, reusing the existing library
dependency. The shared reader/writer contract records dataset identifiers,
component and coordinate definitions, units, axes, constant material
and closure parameters, physical compatibility requirements, valid
domains and validation accuracy. Store each dataset with its own
dimensionality. Use double-precision reference and runtime data initially.
The precise schema, memory layout, interpolation resolution and error
tolerances must be established and tested before production use.

### Initial constant-material-density factorization

All three initial nonuniform closures use constituent material densities
that are constant along the vertical (uniform gas temperature and gas
composition, or incompressible lava). Under this specific assumption,
normalized solid volume moments equal the normalized partial-mass
moments in Section 2. The exact mean density follows from
$\overline\rho^{-1}=\sum_j X_j/\rho_j$. Do not extend this identity to
material densities that vary with height.

The offline reference contract stores the whole-volume moments and
normalized solid moments of $f_u$, $f_u^2$, $T/\overline T$ and
$f_uT/\overline T$. Recover the residual carrier moments by volume
closure, avoiding an independent interpolation of its moments. Store
one-sided solid volume fractions as factors relative to their mean;
return local volume fractions by multiplying by the canonical mean
volume fractions and closing the carrier fraction. The common algebra
recovers the normalized constituent moments and conservative/advective
map without using any family equation at runtime. Identical moment
fields may share a dataset through explicit aliases.

The generator writes reference tables with independently ranked axes,
physical metadata and a conservative domain description, and checks
quadrature refinement and midpoint interpolation errors. These files
are marked `reference_sampled`, not accepted production tables.
For Keim the coupled domain bound uses offline cellwise upper bounds
on each basal concentration factor. Store the maximum over incident
cells at each node, so ordinary interpolation of the resulting envelope
preserves each cell bound in exact arithmetic. The domain check uses
these separate dimensionless datasets rather than the physical basal
moments or a single global bound. Floating-point margins and independent
state checks are required. Continuous
domain accuracy, independent off-grid validation, original-reference
equivalence and runtime compatibility are still acceptance tasks.
See [generator contract and usage](../src/vertical_profiles/README.md).

### Generator configuration and shared physics

The standalone generator accepts a selected family, material and carrier
properties, fixed closure parameters, independent-coordinate ranges,
sampling resolution and accuracy requirements. Keep family-specific
parameters in the generator and dataset metadata; do not add global
profile coefficients to the simulation. Record all parameters needed
to reproduce the data and compare shared parameters against the
authoritative simulation configuration at initialization.

Reuse existing constituent and mixture definitions from
`solid_transport_parameters_2d` and `constitutive_parameters_2d`,
the relevant configured friction and drag parameters, and the shared
thermal and substrate property definitions where their physical meanings
agree. Extract a reusable terminal-settling kernel from
`mass_exchange_deposition_2d` if needed to avoid linking unrelated
source-term machinery into the standalone generator; preserve its
existing callers and numerical behavior. Do not duplicate the drag
formula or introduce a second physical configuration in the runtime.
The concrete dependency and build audit must precede that extraction.

### Thin-layer regularization (agreed closure)

Each nonuniform family input defines the physical thickness range
`h_min`, `h_max` (metres), with $0<h_{\min}<h_{\max}$.
The minimum is the **same** value used as the lower sampling endpoint
when thickness is an independent table axis and as the threshold for
exactly uniform profiles. Do not define a second thickness threshold.
The dimensionless `transition_ratio` defaults to 2; require
$1<r\leq h_{\max}/h_{\min}$ and a representable transition thickness
$h_{\mathrm{tr}}=r h_{\min}>h_{\min}$. The three common metadata
attributes `h_min`, `h_max`, `transition_ratio` describe this
closure independently of family. A globally uniform configuration has
no thickness restriction from a nonuniform table.

For a wet layer, set $\omega=0$ at $h\le h_{\min}$, $\omega=1$
at $h\ge h_{\mathrm{tr}}$, and otherwise
$\omega=s^2(3-2s)$, where $s=(h-h_{\min})/(h_{\mathrm{tr}}-h_{\min})$.
The weight is continuously differentiable with zero endpoint slopes.
For the supported constant-material-density factorization, use
$f_\omega=1+\omega(f-1)$,
$\theta_\omega=1+\omega(\theta-1)$, where $\theta=T/\overline T$,
and $g_{i,\omega}=1+\omega(g_i-1)$, where
$g_i=\alpha_i/\overline\alpha_i$ for nonzero constituent inventory.
Apply the same convex blend to the actual volume fractions, including
the residual carrier. This preserves geometrical means, integrated mass
fractions, total mass and volume closure, and pointwise bounds shared
by the admissible uniform and original profiles. It deliberately relaxes the original
pointwise basal/upper boundary conditions in the transition band.
It is not a new cooling or mass-exchange law.

Store **unmodified** family moments; apply the common moment algebra
after interpolation, before conservative/advective assembly. Let
$B=(1,B_2,1,B_4)$ denote the bulk moments and
$S=(S_1,S_2,S_3,S_4)$ a normalized constituent moment vector.
Define $b_2=B_2-1$, $b_4=B_4-1$, $a=S_1-1$, $c=S_3-1$.
Then the exact blended moments are

$
\begin{aligned}
B_{2,\omega}&=1+\omega^2 b_2,&
B_{4,\omega}&=1+\omega^2 b_4,\\
S_{1,\omega}&=1+\omega^2 a,&
S_{3,\omega}&=1+\omega^2 c,\\
S_{2,\omega}&=1+\omega^2(b_2+2a)
+\omega^3(S_2-1-b_2-2a),\\
S_{4,\omega}&=1+\omega^2(b_4+a+c)
+\omega^3(S_4-1-b_4-a-c).
\end{aligned}
$

Evaluate the same polynomials using the equivalent nonnegative product
weights: with $v=1-\omega$, a two-factor moment uses
$v(1+\omega)$ and $\omega^2$, and a three-factor moment uses
$v^2(1+2\omega)$, $v\omega^2$ and $\omega^3$. This avoids cancellation
when a raw constituent moment is very small near full activation.

Every normalized boundary factor $e$ becomes $1+\omega(e-1)$.
Preserve exact unit and original-moment branches at weights zero
and one. Do not linearly blend final flux correction coefficients.
No extra table axis is needed for Biagioli or Cerminara.

Below or at `h_min`, bypass profile interpolation and profile-specific
domain tests and use the exact uniform-state path with its ordinary
physical admissibility checks; table compatibility is still checked
at initialization. Dry states precede this branch. For $h>h_{\min}$,
check the upper thickness limit and the original validated coordinate
and coupled composition domain before blending: the blend does not
authorize evaluating an invalid raw closure. Out-of-domain states
must not trigger a uniform fallback. A zero-speed Keim state above
the threshold remains outside the currently validated domain.

The weight has smooth endpoints, but piecewise-linear table
interpolation and other profile transitions need not be differentiable
everywhere. Verify conservative and flux continuity, one-sided slopes,
boundary values, positivity and direct/inverse round trips near both
thresholds. Implement the shared REAL algebra and offline metadata
first; implement consistent COMPLEX evaluation (using the real part
for branch decisions and retaining the imaginary perturbation inside
the transition) and the uniform bypass in Block B before solver use.

### Extended table coverage and exact Keim reduction

The user-defined physical domain includes inclusive thickness, positive
speed and temperature ranges. Keim stores one common two-dimensional
moment table on thickness and q = terminal speed / mean speed.
This is exact at the profile level: sediment diffusivity divided by
mean speed depends only on thickness and fixed parameters. Both carrier
density and viscosity retain their temperature dependence in the shared
settling law. Use separate temperature-dependent settling-speed
datasets per class and declare the derived-coordinate operation in the
generic NetCDF contract. The future runtime computes q without a
family-specific branch. The speed limits remain mandatory even when q
lies within its tabulated range.

The generator uses an upper settling-speed envelope on the temperature
axis, derived from independent carrier-density and kinematic-viscosity
extrema. Its ratios are inside the derived axis. The shared basal
envelope is evaluated at this upper ratio (and at the nominal ratio for
the interpolant). The upper bound protects the original physical closure
even when the settling lookup underestimates the true speed. Neither
a global worst-case basal bound nor class-specific 3D tables remain.

Use optional logarithmic initial thickness and ratio axes, followed
by adaptive refinement and interpolation in physical coordinates.
Temperature remains initially linear. Allocate one quarter of the
midpoint tolerance to relative settling-speed errors and three quarters
to moment errors; independent physical off-grid regression verifies
the composed interpolation. These probe allocations are numerical
controls, not certified global error bounds.

Retain the narrow and wide-domain studies and add a single full-range
example: h = 0.001--500 m, U = 0.001--300 m/s, T = 250--1500 K.
Test every physical corner and deterministic interior states, including
the Keim transition and compositions near the local admissibility limit.
Report actual storage and sampled error before accepting coverage.
Do not add a velocity floor, weaken error gates or silently extrapolate.
No cooling or solver activation belongs to this offline task.

### Validated domain

The ranges used to generate and validate a table define its physical
validity domain. The offline generator is responsible for selecting ranges
consistent with the closure, including local admissibility throughout the
vertical column. If combinations inside the axis ranges are inadmissible,
exclude them from the valid interpolation domain and represent that domain
in the common data contract. Do not interpolate across invalid regions.

The runtime checks membership in the tabulated domain using the common
metadata and coordinates; it does not duplicate physical thresholds or
implement family-specific local regime checks. Reduced moment datasets
do not by themselves define the admissible domain of the complete
mixture. The common domain representation must support coupled
admissibility constraints or conservative valid-region descriptions
established offline, including mixtures of several particle classes.
Establish and validate the concrete representation before accepting
tables; do not silently admit invalid combinations or reconstruct
profile equations to test membership. Except for the explicitly
prescribed thin-layer closure above, no automatic transition to uniform
profiles is allowed when a state leaves the domain.

Generate tables before simulations and reuse them across runs. Do not
regenerate tables at every run or perform quadrature in the simulation.
Fit and machine-learning experiments are not required runtime components.

## 6. Common runtime and state inversion

Load and validate each selected NetCDF table once at initialization,
including the compatibility checks in Section 3. Share the in-memory
data read-only across OpenMP threads and keep evaluations cell-local.
Do not perform file I/O or allocate table workspaces inside cell loops. Uniform configurations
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

### REAL evaluation milestone

The standalone module `table_interpolation` owns the loaded axes and fields
once in a private `profile_table_type`. The loader resolves field aliases,
validates schema, dimensions, coordinates, units, required metadata and
caller-supplied physical compatibility values, and closes the file.
The runtime evaluates the metadata-defined coordinates, including the
class-specific settling ratio, without referencing family kernels.
It rejects out-of-domain states and uses the existing common smooth
moment blend. Boundary factors are optional outputs; the direct
conservative and advective assembly reuses the existing moment algebra.

The rectangular-domain loader also bounds the interpolated endpoint
volume fractions cell by cell using the maximum mean volume fraction
and endpoint factor in each cell. A table failing this conservative
check must be refined or generated on a narrower domain; the declared
physical limit is not relaxed. The supplied tables pass this check.

The caller supplies material densities at the evaluated state and
the external physical compatibility requirements at initialization.
Selective conservative-only evaluation skips advective rows and their
consistency checks, while retaining the coordinate and mixture-domain
checks. The same assembly can omit the flux output. Their mapping to the
canonical solver configuration, the dry-state wrapper, runtime allocation
and threading audits, and actual solver state conversion remain to be
completed. The standalone evaluator is not a second solver state.

### Conservative-to-primitive inversion

For a nonuniform wet state, recover the composition directly:

$
X_{s,i}=Q_{s,i}/M,\qquad X_{g,j}=Q_{g,j}/M.
$

Recover the velocity direction from the integrated horizontal momentum
$\mathbf P$ when it is nonzero. Use one general inversion algorithm for the
remaining three unknowns, $h$, $|\mathbf U|$ and $\overline T$, with the
composition held fixed, independently of the number of constituents.
Recover the unweighted depth-averaged velocity components $U,V$ from
the recovered mean speed and momentum direction (both zero at zero
momentum). Together with $\overline T$, these are the depth-averaged
primitive fields recovered by inversion; the integrated mass fractions
are obtained directly from the target conservative state. The residual
equations are the tabulated total
mass, momentum magnitude and sensible thermal content minus their target
conservative values.

For every trial state $\mathbf W$, assemble the species inventories as
$\widehat Q_i=X_i\widehat M$. With target conservative quantities
$Q_i^*$ and $M^*>0$, the fixed composition is $X_i=Q_i^*/M^*$, and

$
R_i=\widehat Q_i-Q_i^*=X_i(\widehat M-M^*)=X_i R_M.
$

The species residuals are therefore not independent unknowns; they vanish
with the total mass residual. This does not freeze concentration profiles
during inversion: after each primitive correction, including accelerated
trials, evaluate all required conservative moments at the updated state.
Their concentration dependence is represented by the table coordinates,
not by runtime profile formulas. For a solid species, the mean volume
fraction consistent with a trial state is
$\widehat Q_i/(h\rho_{s,i})=X_i\widehat M/(h\rho_{s,i})$, not the target
inventory divided by the trial thickness unless the mass residual has
vanished. Do not mix target and trial quantities.

1. Initialize the primitive state with the existing uniform-profile inversion.
2. Correct one primitive at a time in the order thickness, speed and
   temperature, reducing the corresponding mass, momentum-magnitude
   and energy residual while keeping the other variables fixed. Use the
   latest available values immediately (nonlinear Gauss–Seidel iteration).
   Multiplicative target-to-current conservative ratios are the initial
   correction strategy, with safeguarded updates when necessary.
3. Evaluate residuals using the same direct tabulated map and exact
   conservative assembly. Reject inadmissible trials and safeguard
   corrections that do not reduce the associated residual.
4. Apply safeguarded Aitken extrapolation using completed iteration
   sweeps; accept accelerated candidates only when admissible and when
   the complete scaled residual improves. Retain the unaccelerated
   iterate otherwise.
5. Accept only an admissible state satisfying the complete conservative
   residual tolerance, including the species inventories. Establish
   scaling for vanishing components and the convergence tolerances
   through multidimensional tests.

The standalone REAL implementation in `table_inversion.f90` takes the
uniform-inversion seed from its caller and evaluates material densities
and the conservative-only table map at each trial. Its vector Aitken
candidate uses two completed sweeps in scaled primitive coordinates.
The candidate is anchored at the latest iterate, using the least-squares
projection of its last increment onto the difference of successive
increments. This retains the scalar Aitken delta-squared formula.
The original first-iterate projection rejected all candidates in the
original coupled regression (Actions run 46589573337). The original
convergence and acceleration-acceptance tests are retained, and the
regressions additionally require rejection of a poor candidate and work
reduction on a slower coupled map. Full residual acceptance is unchanged.
The initial trial may be restricted to explicit table coordinate limits;
accepted solutions must still satisfy the full residual and domain checks.
For derived settling-to-speed coordinates, if the original bounded seed
is rejected, increase its positive speed geometrically up to the validated
speed ceiling. Hold thickness, temperature and composition fixed, and
accept a trial seed only through the unchanged conservative map. Count
these retries in the evaluation cost. This is not a family-specific
inverse, a change to the final-state domain, or a uniform-profile fallback.
Convergence controls are explicit arguments, not production defaults.

Do not replace this inversion with a family-specific inverse, an inverse
table or a multidimensional Newton solver. Validate the sequential
iteration on genuinely coupled manufactured states as well as on
physical tables, including comparisons with and without Aitken.

Use exact algebraic relations where applicable without introducing
family-specific runtime inversors. Handle zero momentum without a direction
division and preserve the existing dry-state contract. The three-unknown
reduction does not imply a three-dimensional table: composition and other
closure inputs may remain independent table coordinates.

The systematic inverse study reuses all 96 independently selected physical
states from each of the nine adaptive off-grid studies, and adds thickness
thresholds, upper thickness bounds, zero and near-zero speed where allowed,
and explicitly impossible conservative targets. It uses the actual Fortran
direct map to construct each target, separating inverse consistency from
off-grid quadrature accuracy. Both plain and accelerated inversion are
run from the uniform estimate, reference control, and two perturbed seeds.
The CSV evidence records each result, including failures, and paired work
comparisons. Reference rejection, incorrect accepted states and failure of
either uniform-seeded or reference-control inversion are mandatory failures;
perturbed-seed nonconvergence is diagnostic of the basin of convergence.
A recovered distinct root is a failure of sampled uniqueness, not proof of
global nonuniqueness. This is a sampled test, not a proof of global uniqueness.

Validate convergence, uniqueness over the supported domain, and robustness
near physical bounds. Distinguish out-of-domain intermediate inversion
trials, which may be corrected by safeguarded iteration, from a final state
for which no admissible solution can be recovered. An unresolved failure or
out-of-domain physical query requires explicit diagnostics and termination;
no silent extrapolation, clipping of the accepted state or substitution of
a uniform profile.

## 7. Integration into the existing solver

### Canonical per-layer configuration and physical compatibility

Select profiles independently for each layer with one input string,
`profile_table_file`. Use `vertical_profiles_parameters` for a single
layer and `vertical_profiles_parameters_l1` and
`vertical_profiles_parameters_l2` for two layers.
An absent group or an empty path selects the existing uniform solver
path directly; no table, additional activation flag or family name is
required. A nonempty path selects a read-only table loaded once during
initialization, not once per cell, stage or OpenMP worker. The table
owns its axes, moments, thickness limits and transition parameters.
Do not repeat table metadata in the solver namelist or retain a second
copy of the physical material configuration. Use the existing layer
ownership conventions for the canonical table reference. In the current
solver the continuous-phase flags and material catalog are shared by
both layers; the choice of profiles must not change those flags or
introduce per-layer copies of them.

| Profile family | Dilute gas-particle flows | Liquid-particle flows | Lava flows |
| --- | --- | --- | --- |
| Uniform | Supported | Supported | Supported |
| Keim | Supported within the validated air-carrier domain | Not supported | Not supported |
| Cerminara | Supported within the validated gas-composition and concentration domain | Not supported | Not supported |
| Biagioli | Not supported | Not supported | Supported within the validated lava closure |

Check the table's carrier requirement against the canonical `gas_flag`,
`liquid_flag` and `lava_flag` at setup, even for an initially dry or thin
layer. Gas-particle compatibility alone does not establish a dilute
state: enforce the validated composition, packing and local basal-volume
bounds whenever evaluating nonuniform profiles. Do not select a profile
based solely on the layer index: a single-layer dilute gas-particle
simulation may also use a compatible table. The Keim settling lookup is
currently validated for air; reject unsupported additional-gas carrier
configurations until their viscosity and settling closures are validated.
The Cerminara requirement of vertically uniform gas composition and the
Biagioli lava thermal/basal assumptions remain mandatory. Check other
physical compatibility metadata against the authoritative solver
configuration where applicable. Do not infer the physical carrier from
the file name or silently substitute another model on incompatibility.
Preserve the family-independent runtime: translate canonical physical
settings into supported metadata requirements at initialization, rather
than branching on family-specific formulas in cell evaluation.

Test accepted and rejected phase/table combinations, independently
selected layers, absent/empty groups, additional-gas restrictions,
material mismatches, and the unchanged uniform path. Setup and runtime
integration must not activate nonuniform simulations before the conversion,
flux and characteristic acceptance gates have passed.

The setup module `profile_configuration_2d` owns the canonical layer
selections and allocatable tables. It reads optional groups after the
existing material input is complete, rejects duplicate or wrong-slot
groups, and writes selected paths to the parameter backup. An explicit
uniform reference file is validated but still uses the original solver
path. No table is allocated for an empty selection. The air requirement
maps to the existing pressure, gravity, viscosity-law and particle
catalog attributes; a declared dilute limit cannot exceed the canonical
solid packing limit. The lava soil temperature is compared when a
positive canonical ground temperature is configured. Closure-specific
coefficients otherwise remain table metadata. The gas-uniform-composition
contract allows additional gases at setup. The common runtime now
partitions the residual carrier volume moments among individual gases
according to their mean carrier-volume shares, retaining each species
mass and heat capacity and a single aggregate contrast coordinate.
A guard at simulation initialization rejects any loaded nonuniform table
until the state/flux/characteristic integration is complete. It is not
a user-selectable flag or a uniform fallback. Standalone configuration
regressions exercise actual generator files and this same reader.

### Spatial and state integration

The existing state-conversion API accepts the optional read-only profile
table selected for the layer. With no table or within its exact uniform
thickness branch, the original formulas (including the near-dry velocity
regularization and ambient-temperature dry state) remain unchanged.
For the supported nonuniform families the uniform seed recovers the exact
thickness because gas temperatures are vertically uniform and lava material
densities are constant. For larger thicknesses, the common table map
assembles the conservative state from integrated fractions and geometric
temperature, using individual constituent densities from the existing
ideal-gas/incompressible relations. The scalar momentum multiplier is
applied to each Cartesian velocity component. Recover the velocity
direction from the conserved momentum vector, using the validated
three-variable safeguarded inverse for the magnitude and thermodynamic
variables. At zero real momentum, recover any Cartesian complex-step
perturbation using the finite momentum multiplier of the accepted state,
not a derivative of the scalar Euclidean norm at its origin. Keim's
inadmissible nonuniform zero-speed states remain rejected.

The conversion path does not introduce new prognostic quantities or
persistent physical-state copies. Additional gas species share the
carrier volume profile, with density contrast computed from the
aggregate gas density and distinct constituent inventories, heat
capacities, fluxes and boundary volume fractions. This generalizes the
common moment algebra without changing a family table or introducing a
gas-composition axis. Keim additional gases remain prohibited until the
separate viscosity/settling correction is validated.

Conversion callers select the canonical layer table in initialization,
cell reconstruction, spatial and Lie candidate reconstruction, paired
interlayer inventory trials, and implicit/analytic source state recovery.
The physical state built from already geometric primitives continues to
use the existing mixture relations; boundary-local constitutive values
will be handled in the source integration block. Raster initial conditions
use the same conversion for nonuniform selections and retain the original
uniform arithmetic. Temperature-only implicit recovery uses the profile
inverse when appropriate; this does not change the thermal source law.

The standalone runtime suite links and exercises the production
conversion and physical-state entry points with Biagioli, Cerminara
(including additional gas and zero Cartesian momentum) and Keim tables,
including REAL/COMPLEX derivatives, dry/threshold recovery, optional
transported scalars, residual gas partition, and unsupported states.
The corrected conservative face conversion alone is not a corrected
advective flux or a valid characteristic bound. The subsequent transport
and reduced-wave regression blocks allow a controlled initial integration
test, not general activation.

Preserve the existing finite-volume reconstruction and HP-PCCU structure.

| Location | Responsibility |
| --- | --- |
| `state/state_conversions.f90` | Common conservative-to-primitive inversion and direct primitive-to-conservative conversion. |
| Cell centers | Recover the canonical primitive state from the evolved conservative state. |
| Spatial reconstruction | Reconstruct canonical primitive components, explicitly including integrated mass fractions $X_i$, with the existing linear reconstruction and limiters; do not reconstruct geometrical mean mass fractions, mean volume fractions or profile coefficients. |
| Numerical face states | Use the same direct tabulated map and conservative assembly on each reconstructed primitive state, including its own integrated mass fractions $X_i^\pm$. Evaluate only $\mathbf Q^\pm$ and $\mathbf C^\pm$; never evaluate vertical bottom/top data here. |
| Cell-local vertical boundaries | Evaluate bottom/top data on demand from the cell's canonical primitive state, independently of numerical face reconstruction. |
| `physics/equation_terms_2d.f90` | Evaluate corrected advective physical fluxes and verify characteristic bounds. |
| `spatial/hyperbolic_2d.f90`, `spatial/pccu_2d.f90` | Assemble the existing numerical flux with corrected physical fluxes and the integrated conservative jump. |

### Reconstruction and conservative face states

At each horizontal numerical face, reconstruct the left and right
canonical primitive states

$
\mathbf W^\pm=(h^\pm,U^\pm,V^\pm,\overline T^\pm,
               \mathbf X_s^\pm,\mathbf X_g^\pm,\ldots).
$

Apply composition closure and limiting to the integrated mass fractions
$X_i^\pm$, not to geometrical mean local mass fractions
$\overline{x}_i^\pm$. Check the admissibility of each reconstructed
state against the common validated table domain in addition to the
composition bounds. Existing composition limiters retain their
mathematical meaning for $X_i$; they do not on their own establish
admissibility of a nonuniform vertical profile.

Independently evaluate the common direct map on each reconstructed side.
Use its own interpolated moments and constitutive quantities, with the
exact conservative assembly of Section 2:

$
\begin{aligned}
M^\pm &= h^\pm\overline\rho^\pm,\\
Q_i^\pm &= M^\pm X_i^\pm,\\
\mathbf P^\pm &= M^\pm\mathbf U^\pm C_M^\pm,\\
Q_E^\pm &= M^\pm\sum_j X_j^\pm c_{p,j} E_j^{*,\pm}.
\end{aligned}
$

The face states are vertically integrated conservative quantities, not
pointwise states at the top or bottom of a layer. Do not apply a
uniform-profile primitive-to-conservative conversion to nonuniform face
states, reconstruct conservative moments independently, or reuse
cell-center moments in place of evaluation at the reconstructed state.

At each horizontal numerical face use

$$
\mathbf F_{n,\mathrm{adv}}^\pm
=\mathbf C^\pm\odot(U_n^\pm\mathbf Q^\pm).
$$

The direct map optionally returns the dimensionless coefficients in
canonical equation order from the same moment evaluation as the
conservative state. It reads all four moment rows only when needed.
The coefficient of each solid is its normalized first moment; all
carrier species share the normalized residual carrier first moment.
Momentum coefficients are formed from integrated density-weighted
moments before multiplying by Cartesian velocities. There is no
division by a zero momentum or a zero constituent inventory. The
stochastic and pore-pressure variables retain their existing mass-specific
definition and are assumed vertically uniform as local scalars; their
advective correction is therefore the total-mass correction, not unity.
No separate vertical scalar closure is introduced.

The factored HP-PCCU transport uses the effective normal velocity
$C_k U_n$ for each equation, namely

$
H_k=\frac{a^+(C_{k,L}U_{n,L}-a^-)Q_{k,L}
-a^-(C_{k,R}U_{n,R}-a^+)Q_{k,R}}{a^+-a^-}.
$

The one-sided and degenerate branches use the actual corrected physical
endpoint fluxes. For dry and exactly uniform traces the coefficients
are unity; the original factored arithmetic is retained. The local
positivity diagnosis uses the corrected mass transport velocity.
No vertical boundary moments or extra persistent face fields are needed.
The existing component limiter, dry-donor, resting-state and wall guards
are retained; their adequacy for stratified transport and characteristic
bounds must be assessed before nonuniform activation.

The numerical diffusion uses $\mathbf Q^+-\mathbf Q^-$ without multiplying
it by the coefficients. Keep the hydrostatic and nonconservative contributions
unchanged for this initial model. Use the consistent bulk density M/h,
including at reconstructed wet faces, in the existing hydrostatic and
buoyancy formulation rather than a uniform-profile density inferred from
mean primitives. This is not a new stratified pressure closure. The current supported
families have vertically constant constituent densities (isothermal gas
or incompressible lava), so the existing mixture-density relation agrees
analytically with M/h. The cached hydrostatic coefficient is unchanged
in this transport block; the characteristic/buoyancy audit will verify
the common mass/thickness contract and its use in all coupled paths.

The standalone suite now compares the production Cartesian physical
fluxes with direct scalar moment integrals for each family, including
multiple gases, absent solids, both directions, zero momentum and
thin/dry branches. It compares the factored PCCU algebra with the general
central-upwind formula for wet/wet and wet/dry traces, both one-sided
limits, the degenerate case and oriented path splitting. It also checks
the REAL/COMPLEX directional flux tangent against finite differences.
These are local kernel tests, not evidence of valid characteristic
speeds or an integrated nonuniform simulation.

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

### Agreed first approximation: frozen-coefficient mass–momentum system

For the initial implementation, estimate characteristic speeds separately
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

Use the following initial approximations to the directional wave speeds:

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

**Effects intentionally omitted from this first approximation:**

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

### Initial implementation in the spatial operator

The reduced REAL wave kernel is shared by the isolated and total-depth
face-speed paths. On a nonuniform trace, use the actual-layer bulk density
$M/h$ from the direct map. Retain the original uniform and dry wave-speed
arithmetic. The existing L2 hydrostatic clamp also applies to the
buoyancy contribution of the reduced wave estimate. A negative
nonuniform reduced radicand is rejected explicitly, with a diagnostic
containing the local depth, normal velocity, slope metric, reduced
gravity and both coefficients. This is a conservative implementation
choice pending the wider domain/failure policy. A negative difference
$C_P-C_M$ beyond floating-point roundoff is rejected; roundoff-level
negative differences are treated as zero in the radicand only.
No physical state or tabulated coefficient is clipped.

The speed pass precedes the flux pass. For a selected nonuniform layer,
the HP workspace therefore owns a stage-local active-face map containing
the two conservative traces and their correction vectors. It is
overwritten on each reconstruction/speed pass, reserved outside the
OpenMP loops, and consumed on the identical active-list workset by
HP-PCCU. The existing reuse-of-CFL-traces contract applies to this map
as well. No new prognostic quantity or permanent coefficient field
is introduced; uniform layers allocate no additional face map.
The scratch capacity is four vectors of length n_vars per active face,
reserved separately in each horizontal direction and layer. This
trades working memory for a single table evaluation per selected
endpoint instead of interpolating again during flux assembly.
Only the active face slots are populated.

For the existing two-layer total-depth envelope, use the same reduced
kernel with wave depth $h_1+h_2$ while retaining each layer's actual
depth when computing its density and moments. Do not query either
table at the fictitious total depth. Each layer retains its own map
and hydrostatic coefficient; the existing shared envelope and CFL
reduction are otherwise unchanged. This extension has no new
coupled-eigensystem guarantee.

The standalone suite checks both roots of the reduced characteristic
polynomial against representative generated states, admissibility,
zero momentum and uniform/dry limits. The spatial regression uses a
manufactured parabolic velocity profile with exact $C_M=1$, $C_P=6/5$,
exercises the actual prepared face map and reuse-of-traces path, compares
oriented numerical fluxes with the general PCCU formula, and checks
the mixed uniform/nonuniform total-depth envelope. These are local
operator regressions, not integrated nonuniform simulation evidence.

The initial verification must compare the formula against the
eigenvalues of the reduced matrix, check the uniform/dry and thin-layer
limits, both Cartesian directions, moment admissibility and representative
states for the three supported families. Assess the provisional speed
estimates in the existing single- and two-layer CFL and positivity
paths before enabling nonuniform simulations. The full characteristic
analysis remains a deferred scientific task.

### Deferred full characteristic analysis

Changing the conservative map and advective fluxes changes the full
flux Jacobian. The subsequent complete analysis should use

$$
\frac{\partial\mathbf F_n}{\partial\mathbf Q}
=\frac{\partial\mathbf F_n}{\partial\mathbf W}
 \left(\frac{\partial\mathbf Q}{\partial\mathbf W}\right)^{-1}
$$

where the inverse exists, and include the existing nonconservative coupling
when assessing the complete characteristic system. Compare the provisional
reduced estimates with the full characteristic speeds and establish
reliable, efficient bounds for single- and two-layer states. Do not assume
hyperbolicity outside its verified domain.

Ensure consistency between REAL and COMPLEX evaluations wherever used by
the solver, including differentiation through the table and state inversion.
Interpolation, domain checks and convergence safeguards must be compatible
with the required complex-step derivatives.

The standalone runtime selects the interpolation interval on the real
part and retains complex fractional coordinates. REAL and COMPLEX share
moment assembly, blending, interpolation and domain-check kernels via
Fortran INCLUDE files. At an interior interpolation knot the right
interval is selected, at the upper endpoint the last interval; derivatives
are branch-local slopes, not a claim of bilateral differentiability.
Admissibility predicates use real physical quantities. For a solid-free
reduced-composition state the density contrast is undefined: perturbations
introducing solids are rejected until a direction-specific limit has been
established. Fixed-composition perturbations remain valid. At zero speed
the scalar magnitude map is distinguished from the two-component momentum
map; the latter needs its own consistent zero-momentum treatment in the
solver integration.

For complex-step inversion, first solve the REAL equations by the
existing safeguarded Gauss--Seidel/Aitken method. Recover the complex
composition directly from species-to-total-mass ratios. At the converged
real base solve the linearized three-variable conservative equations
for the imaginary primitive perturbation. The scaled 3-by-3 Jacobian
is evaluated by complex step at fixed composition, using the existing
LAPACK dense solver; subtract the composition contribution from the
right-hand side. Reevaluate the full conservative imaginary residual,
including species, and reject a singular or inconsistent tangent. The
nonlinear inverse method is unchanged: this small linear solve computes
only its derivative, not a multidimensional Newton iteration. This
continuation is intended for infinitesimal imaginary perturbations, not
arbitrary complex physical states. The zero-imaginary case uses only
the REAL inversion. A nonzero perturbation uses five additional complex
map evaluations on the successful path. The cost and behavior at
nondifferentiable states require separate evaluation before solver use.

## 9. Repository organization

Keep the entire new profile functionality under `src/vertical_profiles/`:

```text
src/vertical_profiles/
    keim/
    cerminara/
    biagioli/
    table_generator.f90
    table_generation.f90
    table_quadrature.f90
    table_sampling.f90
    table_validation.f90
    table_io.f90
    table_interpolation.f90
    table_inversion.f90
    profile_configuration_2d.f90
    README.md
```

Each family subdirectory contains its physical kernel and offline
configuration/generation module, compiled only for the standalone
generator. The dispatcher reads the common numerical table namelist
and selects one entry point; each family owns its parameter namelist,
domain checks, local sampling callback and dataset layout. IMEX links
only the common runtime modules; it must not depend on profile formulas
or quadrature. A new profile family satisfying the existing data contract
must require changes only to the offline generator and its data, not to
IMEX or its compilation. Share the table contract and I/O rather than
creating duplicate implementations. Keep dedicated generator and runtime regression tests under
`TESTS/TEST_VERTICAL_PROFILES/`, integrated with the existing GitHub
Actions verification infrastructure.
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
- Independent off-grid tests of direct conversion and corrected advective
  fluxes against reference integration. The offline suite compares actual
  NetCDF data on nested grids at identical polydisperse states, reporting
  conservative, flux, coefficient and endpoint errors, file sizes and
  generation times. Study-specific numerical gates do not establish
  production tolerances. Validate inverse round trips in Block B.
- Exact assembly identities after interpolation, including constituent
  mass closure, total mass flux and momentum consistency; compare compact
  normalized moments against direct quadrature for polydisperse states.
- NetCDF round trips for scalar and mixed-rank datasets, coordinate and
  metadata validation, and coupled mixture domain rejection.
- Adaptive tensor-axis sampling with directional and mixed midpoint checks,
  explicit resource limits, critical Keim thickness as a grid node, and
  independent uniform/adaptive accuracy and storage comparisons.
- Family reference tests: terminal settling and boundary-layer transitions
  for Keim, mass-fraction normalization and equivalent-density reduction
  for Cerminara, and analytic velocity and temperature moments for Biagioli.
- Coupled three-variable sequential inversion with safeguarded Aitken,
  including residual reduction, rejected acceleration, independent
  physical residuals and performance comparison with unaccelerated sweeps.
- Integrated mass-fraction bounds and closure, exact species residual
  identities throughout inversion, consistent trial-state solid volume
  fractions, bulk density, geometrical velocity and temperature recovery,
  and agreement between all state-conversion consumers.
- Reconstruction of integrated mass fractions at both sides of horizontal
  numerical faces, composition closure and table-domain admissibility,
  independent direct conservative and advective flux checks for
  reconstructed nonuniform states, and use of their uncorrected
  conservative jump in numerical diffusion. Include stratified cases
  where the integrated mass fraction differs from the geometrical
  mean of the local mass fraction.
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
  end-to-end solver profiling. The standalone REAL benchmark consumes a
  successful scientific artifact and measures conservative-only assembly,
  inversion with/without Aitken, conservative plus advective fluxes and
  endpoint queries. It uses 2, 4 and 8 classes with unchanged constituent
  properties and composition split across replicated classes. Keim tables
  for larger catalogs are produced by the actual offline generator.
  The benchmark tests exact per-sample REAL result and evaluation-count
  agreement across 1, 2, 4 and 8 threads outside timed regions. Timings
  are diagnostic, not CI performance gates. No solver activation follows
  from standalone performance alone.

Analytical reductions and exploratory prototypes support the feasibility
of the compact moment representation but do not establish production
accuracy or the cost of the full multidimensional inversion. The
sampled REAL coupled inversion has passed its mandatory coverage gate. The reference comparisons, shared-coordinate and coupled-domain schema,
generator build dependencies, table coverage and sampled accuracy tests
have passed the Block A studies. Canonical initialization compatibility mapping has passed its setup
acceptance gate. The integrated dry/wet and Cartesian state conversion
block passed its regression gate at c4bc9c7, and the advective flux
integration passed at a18f648. Verify the implemented initial
frozen-coefficient characteristic approximation in Section 8, including
its limitations, before activation in Block C. The full characteristic
analysis remains deferred. The standalone REAL performance baseline
and sampled REAL/COMPLEX consistency gates have passed. The source audit identifies a
different settling prefactor (3/4) in the original Keim Python
implementation versus the shared IMEX closure
(4/3), as well as a different high-Reynolds-number drag convention.
The Cerminara stationary velocity fit and reported depth/time mean are
compared without tuning the shape. Preserve the current physical closures
unless a scientific change is agreed; do not claim full equivalence.
The controlled transport comparison is the first integrated acceptance
test. Keep the restrictions in place until the relevant additional gates
pass; do not interpret this initial activation as validation.

## Keim equilibrium-closure energy study (agreed)

Retain active nonuniform advective moments. The Keim profile is an
instantaneous vertical-equilibrium closure, not a guarantee of mechanical
energy conservation. Do not tune the basal friction coefficient or add
artificial energy corrections to eliminate the closure residual.

The first study evaluates the raw Keim profiles independently of the
solver and interpolation, with fixed roughness and friction, one particle
class, and an isothermal air carrier. It samples 900 combinations of
thickness, geometric speed, diameter, mean solid volume fraction and
temperature. Reject raw profiles exceeding the local basal solid-volume
limit; this is a physical reference check, not certification of the
conservative table envelope. The study does not enable new simulation
configurations. It uses Sutherland air viscosity and the existing independent
Schiller–Naumann reference. The sampled thicknesses are above the thin
transition of the moving-column example; blended stress is not assigned.

For density-weighted moments B_n = <rho f^n>/<rho>, the homogeneous
fixed-inventory momentum tangent is B_1 + U dB_1/dU. The normalized kinetic
loss is (B_2 + U dB_2/dU/2)/(B_1 + U dB_1/dU). Compare this with the
prescribed linear shear transfer factor U_bl/U, and separately report the
vertical gravitational potential-energy rate along the momentum path.
This comparison is not a closed mechanical-energy or turbulence budget.
Check normalization, moment inequalities, quadrature and speed derivatives;
report nonpositive tangents explicitly. Nonzero kinetic closure residuals
are diagnostics, not numerical regression failures.

The manual **Keim energy study** workflow uploads the sample CSV, excluded
states (if any), grouped statistics, metadata and figures. Subsequent work
will compare homogeneous drag trajectories for uniform, velocity-only and
stratified profiles, then refine the fully wet spatial experiment in space
and time. Separate the continuous closure residual from numerical errors
before evaluating wider simulation applicability. The full multicomponent
spatial energy budget and general wet/dry propagation remain open.

### Homogeneous column campaign

Use the five representative states from the completed offline Keim energy
study (run 46883588893): reference, strong stratification, maximum negative
kinetic residual, thick fine-particle current and significant vertical
potential-energy change. Compare uniform, Keim velocity-only and full Keim
closures at identical initial physical primitives. Use an initial-state
Dirichlet inlet with the family-specific Favre discharge and an outflow
boundary. Neumann normal discharge is outflow-only in IMEX, not a
transmissive inflow condition. Check fixed inventories, temperature and
homogeneity in the central five cells of the 50 km domain; retain the
outer-cell deviations as diagnostics. Use active quadratic Newton
resistance and no additional sources. For each isothermal state the
constant carrier viscosity matches the Sutherland value at its initial
temperature in both generator and solver. No production physics is changed.

The manual Keim column energy validation workflow uses the raw continuous
momentum tangent, exact piecewise-affine continuous table momentum path,
independent backward-Euler table trajectory and actual solver snapshots.
Check the conservative domain before running, with a 5% margin below the
basal concentration limit and a common duration no longer than one friction
time. Report exclusions and shortened durations. Use 50, 100, 200 and 400
steps at each common duration. Round the requested duration down at
roundoff scale to a nested binary-exact time grid so the fixed-step
experiment does not introduce a spurious final step. Retain the strict
step-count, start-time and step-size checks. Report interpolation, time integration and
solver errors separately. A nonzero closure residual is not a failure.
Report raw vertical gravitational potential-energy changes separately from
the kinetic residual; the table does not carry a vertical density-height
moment. The campaign remains pending execution and scientific review.

### Smooth spatial energy reference

For a flat bed, a single wet isothermal air-particle layer with constant
intrinsic densities, use independent Q=(m_s,m_a,P), F=(J_s,J_a,2K+H),
H=g h (M-rho_ambient h)/2. The normalized velocity moment gives
J_s/rho_s+J_a/rho_carrier=h U; J_s+J_a=P. Define E=K+H and diagnostic
F_E=F_K+2HU. The smooth energy identity is

    E_t + (F_E)_x = -K_P tau_b + R_sp
    R_sp = (F_K)_x - K_ms (J_s)_x - K_ma (J_a)_x
           - K_P (2K)_x + (U-K_P) H_x - g h (P-MU)_x/2.

Here K derivatives hold the other conservative coordinates fixed.
Evaluate them with the primitive-to-conservative Jacobian in (h,U,alpha).
Compare the decomposed identity against the direct chain rule, the uniform
limit, the constant-composition velocity-only formula and homogeneous
states. Check derivative refinement with raw and table moments separately.
The hydrostatic diagnostic is not the true stratified vertical potential
or integrated three-dimensional pressure work. The prescribed shear
transfer is diagnostic, not a prognostic turbulent-energy sink.

The manual Keim spatial energy reference workflow checks 90 smooth local
states/gradient combinations with the established spatial fixture. It
does not run spatial trajectories. After this reference passes, integrate
it into the Gaussian depth perturbation with space/time refinement;
subsequently add velocity and concentration perturbations using physical
primitive initializations. Preserve the existing solver equations.

For the constant-density velocity-only limit, write A=<f^2>, B=<f^3>
and primes for depth derivatives. The reduced spatial residual divided
by density is C_h U^3 h_x + C_u h U^2 U_x + (1-A) g' h U h_x, with
C_h=(B+A)/2-A^2+h[B'-(2A+1)A']/2 and
C_u=3B/2+A/2-2A^2-h A'/2. The last derivative contribution follows
from K_h at fixed U multiplied by the -h U_x part of h_t.

### S1 smooth spatial trajectory campaign

The homogeneous column workflow completed successfully in run 46924276780
(48 runs, four states; E excluded by the conservative basal safety margin).
The smooth local energy reference passed all 90 checks in run 46956279331
on da801f5. The next manual workflow, Keim spatial energy validation,
uses the established Gaussian depth perturbation and three closures.
Use 200/400/800/1600 cells with 32/64/128/256 steps, plus 800 cells with
256/512 steps. The common horizon is 0.32 s rounded down at roundoff scale
to a binary-exact grid. Keep 33 common output times and the central
[100,300] m control volume. Prescribe each family's initial Favre inlet
discharge. Retain the original constant viscosity and quadratic resistance.

Evaluate the validated smooth identity at reconstructed solver primitives.
Integrate E_t + (F_E)_x - drag - R_sp over the central control volume,
with midpoint cell integrals, centered adjacent-cell face interpolation,
and trapezoidal temporal integration. Also report the space-time L1 norm
of the local residual. Compare temporal quadrature with every other
snapshot. The residual contains numerical discretization AND diagnostic
differentiation/quadrature errors; no automatic convergence certification
or exact discrete energy conservation is implied. Evaluate the raw closure
at the same reconstructed primitives separately, not as a second solver
trajectory or as a conservative-state-matched interpolation error.
Compare final fields on nested grids by block averaging fine cell values
(conservative for the inventory columns). Keep nonzero physical closure
residuals as diagnostics. Require admissible wet isothermal states,
strict fixed steps, matching initial primitives and chain-rule identities.
The 18-run campaign passed in run 47052418258; its smooth-state convergence was reviewed.

### S2/S3 and diagnostic sampling refinement

S1 workflow run 47052418258 passed on 3d330ad. The new campaign keeps
all physical parameters, horizon, control volume and refinement grids.
For S2 perturb only geometric U by +2 m/s; for S3 perturb only mean
solid volume fraction by +0.0001 (0.01 percentage points), using the
same Gaussian width and center. Use the existing single-layer .q_2d
initial-state input because thickness rasters cannot specify spatially
variable velocity/composition. Encode each family's conservative state
from the same primitives, including density-weighted momentum and
thermal content, and verify reconstructed primitives in the first output.
No production Fortran or solver physics changes are needed.

Run all six grids for S2 and S3, plus the 800-cell/512-step S1 grid.
Use 129 snapshots for the 800-cell/512-step trajectories of all three
experiments, with subsampling at 16/32/64/128 intervals to isolate
postprocessing sensitivity. Keep the primary 33-output comparison at
all refinements. Record dense and common-sampling residuals separately.
The 39-run campaign passed in run 47167487572; wet/dry is not included
because the smooth isothermal diagnostic excludes thin-layer blending
and dry states. No energy correction is introduced.

### W1/W2 smooth thin-layer activation

S2/S3 workflow run 47167487572 passed on 8f8c5d0 (39 trajectories).
Keep the established Keim physical fixture, h_min=0.1 m and h_tr=0.2 m.
Extend the independent smooth energy reference by blending actual local
velocity and constituent volume profiles before direct integration, and
use the existing polynomial expansion for tabulated mass moments. The
constituent mass flux has the same omega^2 first-product correction.
Below and at h_min bypass table axes exactly; above h_min retain the
raw conservative domain checks even for small activation weights.

Repeat the established 90 full-profile reference checks before W1.
W1 compares normalized B1/B2/B3, constituent fluxes, endpoint factors,
energy chain-rule identities and the reduced velocity-only formula for
11 depths, three speeds, two concentrations and three closures. Compare
raw and table states independently. One-sided derivatives at h_min must
vanish for normalized corrections; at h_tr they must recover the
corresponding unblended derivatives. A raw table interpolation slope
jump at a node is not an activation-induced discontinuity. Check this
with second-order one-sided differences at three perturbation scales.

W2 uses seven depths 0.05/0.10/0.125/0.15/0.175/0.20/0.25 m, 20 m/s,
0.05% solid volume fraction, 300 K and constant viscosity 1.48e-5 m2/s.
Run 50/100/200 steps for each closure over half a friction time using
the established central homogeneous-column checks and initial Favre
inlet. Require the conservative basal safety margin throughout a
preflight speed bracket; do not clip or extrapolate. Reuse the exact
piecewise-affine table path, with direct-profile raw integration and
an independent integration-by-parts time check. Report differences from
the uniform trajectory at every depth and temporal resolution. Do not assign a
full-profile shear transfer below h_tr; vertical potential is not
evaluated in W2. The 63-run campaign passed in run 47183495933 on 58d48ee.
The local transition and homogeneous thin-layer validation are complete.

### Final representative wet/dry check

Combine W3 and W4 in one compact moving Keim patch on a closed flat
400 m domain with initially dry exterior, a 0.6 m plateau, cosine
shoulders of width 10 m, and the same physical fixture as S1. Use 1600
cells, maximum dt 0.00125 s and final time 0.16 s. Retain the original
certified table domain. Verify the essential closed-domain inventory,
positivity, admissibility, front advancement, both activation threshold
crossings and accepted timestep checks in the existing solver integration
workflow. No separate energy campaign, resolution sweep or new workflow.
This final check is pending execution. If successful, consolidate the
scientific evidence and user documentation and retire the completed
research-only workflow entries. No further parameter campaigns are
required to close this implementation phase. No production equations
are changed.
