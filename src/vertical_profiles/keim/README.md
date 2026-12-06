# Keim and de' Michieli Vitturi vertical profiles

## Physical model

The closure describes dilute gas-particle currents over a rough bed.
Horizontal velocity follows a regularized logarithmic profile, while
each particle class follows an exponential solid volume-fraction profile.
A constant upper region is present when the flow is sufficiently thick.
The current generator assumes vertically uniform temperature and
concentration-independent terminal settling speeds.

Reference: Keim and de' Michieli Vitturi (2025),
[doi:10.1029/2024JB029975](https://doi.org/10.1029/2024JB029975),
Sections 2.1–2.2 and Appendix A.
The [original profile tool](https://github.com/BKeim-UB/SW_VERT_PROFILES)
provides the reference implementation for further scientific validation.

Let $z$ be the height above the layer base, $h>0$ the layer
thickness, $\xi=z/h$, and

$$
\langle q\rangle=\int_0^1 q(\xi)\,d\xi.
$$

The velocity direction is independent of height and
$\mathbf U=\langle\mathbf u\rangle$ is the unweighted depth-averaged
horizontal velocity.

## Velocity profile

Define the dimensionless roughness parameter $a$, boundary-layer
fraction $d$, and normalized logarithmic shape:

$$
a=\frac{30h}{k_s},\qquad d=\frac{\delta_{bl}}{h},
\qquad L(\xi)=\ln[1+a\min(\xi,d)].
$$

Its exact depth average is

$$
N(a,d)=\langle L\rangle=
\left(1+\frac{1}{a}\right)\ln(1+ad)-d.
$$

The normalized velocity factor and local velocity are

$$
f_u(\xi)=\frac{L(\xi)}{N(a,d)},\qquad
\mathbf u(\xi)=f_u(\xi)\mathbf U.
$$

There are two regimes:

- **Full-depth logarithmic profile:** if
  $N(a,1)\leq\kappa/\sqrt{C_f}$, set $d=1$ and normalize the
  logarithmic profile over the entire thickness.
- **Split profile:** otherwise determine $0<d<1$ by solving
  $N(a,d)=\kappa/\sqrt{C_f}$. The velocity is constant for
  $d\leq\xi\leq1$.

The generator solves the second equation by bisection, rather than
evaluating the Lambert W expression in the reference. In both regimes
$\langle f_u\rangle=1$, and the one-sided velocity factors are

$$
f_{u,b}=0,\qquad f_{u,t}=\frac{\ln(1+ad)}{N(a,d)}.
$$

## Solid concentration profiles

For particle class $i$, let $w_i\geq0$ be its terminal settling
speed. The sediment diffusivity is

$$
u_* = |\mathbf U|\sqrt{C_f},\qquad
\epsilon_s=\beta_{sm} C_f |\mathbf U| N(a,d)
\left(\frac{\delta_{bl}}{6}+\frac{k_s}{60}\right).
$$

This corrects the published diffusivity on the full-depth branch. With
$\tau_b=\overline\rho C_f|\mathbf U|^2$ and
$\tau(z)=\tau_b(1-z/\delta_{bl})$, use the actual normalized velocity
gradient in $\tau=\overline\rho\epsilon_m\partial_z u$ to obtain

$
\epsilon_m(z)=C_f|\mathbf U|N(a,d)(z+k_s/30)(1-z/\delta_{bl}).
$

The expression for $\epsilon_s$ is its boundary-layer mean multiplied by
$\beta_{sm}$. It recovers the published formula on the split branch because
$N=\kappa/\sqrt{C_f}$. On the full-depth branch $N$ is smaller, and the
corrected diffusivity is lower. The mean density is an explicit effective
stress closure; local density still enters all advective moment integrals.
Using local density in the stress law would couple particle classes and is
deferred. This correction ensures constitutive consistency, not a general
mechanical-energy conservation theorem. Existing tables must be regenerated.

The implemented exponential closure is

$$
\lambda_i=\frac{w_i h}{\epsilon_s},\qquad
G_i(\xi)=\exp[-\lambda_i\min(\xi,d)],
\qquad g_i(\xi)=\frac{G_i(\xi)}{\langle G_i\rangle}.
$$

The local solid **volume fraction**, not the local mass fraction, is

$$
\alpha_i(\xi)=\overline\alpha_i g_i(\xi),
\qquad \overline\alpha_i=\langle\alpha_i\rangle.
$$

For $\lambda_i>0$, the analytical normalization is

$$
\langle G_i\rangle=
\frac{1-e^{-\lambda_i d}}{\lambda_i}
+(1-d)e^{-\lambda_i d}.
$$

At zero settling speed this normalization tends to one, so the
concentration profile is uniform. The implementation uses the analytic normalization of the exponential
profile, with a series near zero decay. It subdivides the integration of
the solid velocity moments at 32 decay lengths when necessary, without
truncating the tail, and integrates the constant upper part analytically. The boundary factors are

$$
g_{i,b}=\frac{1}{\langle G_i\rangle},\qquad
g_{i,t}=\frac{e^{-\lambda_i d}}{\langle G_i\rangle}.
$$

The terminal speed is evaluated using the existing IMEX
Schiller–Naumann settling kernel, with no collective drag correction.
The generator supports the existing constant-viscosity and Sutherland
air-viscosity closures. It does not apply the deposition-rate procedure,
time-step limits, or a further concentration-dependent hindrance factor.
For thin flows the velocity shape is renormalized and the diffusivity
uses the corresponding actual gradient as described above. The source comparison uses
the original
[Python tool at commit 6e735ab](https://github.com/BKeim-UB/SW_VERT_PROFILES/blob/6e735aba019190183eba0b3e565f6e6da7e82920/tgsd_from_profiles.py).
Its Lambert W velocity normalization and boundary-layer thickness are
equivalent to the generator's depth-mean constraint. Its exponential concentration normalization is the same; its diffusivity
expression is recovered only on the split branch. In addition, its settling routine uses the factor 3/4
in the squared terminal-speed prefactor, whereas the existing IMEX
kernel uses 4/3 from the spherical-particle force balance. The original
tool also iterates the Schiller–Naumann relation without the IMEX
constant-drag branch above Re=1000. These are distinct closures,
even below Re=1000. The independent study reports their difference
and verifies the original finite iteration against its own force balance.
No settling law has been changed in the generator or the solver.
Full reference equivalence is not claimed.

## Composition and temperature

The canonical composition coordinate is the integrated mass fraction

$$
X_i=\frac{\langle\rho_i\alpha_i\rangle}{\langle\rho\rangle}.
$$

Because each material density is constant with height in the current
isothermal air-particle closure,

$$
\overline\rho=\left(\sum_j\frac{X_j}{\rho_j}\right)^{-1},
\qquad
\overline\alpha_i=\frac{\overline\rho X_i}{\rho_i}.
$$

The sum includes air and every particle class. The air volume fraction
is $1-\sum_i\alpha_i(\xi)$. Temperature is uniform:
$T(\xi)=\overline T$, with $T_b=T_t=\overline T$.

## Exact coordinate reduction

Let q_i = w_i(Tmean)/|U|. The normalized sediment diffusivity divided
by mean speed depends only on thickness and fixed closure parameters:

```text
eps_s / |U| = beta * cf * N(h,d(h)) * (h*d(h)/6 + ks/60)
lambda_i = q_i * h / (eps_s / |U|)
```

All normalized solid moments therefore depend only on (h, q_i).
Temperature affects the actual settling speed through both carrier
density and viscosity, but is not a third independent moment axis.
Use one common moment table for every class, with a separate rank-one
settling lookup per class. This reduction is exact before interpolation;
it makes no constant-viscosity or constant-settling-speed approximation.

## Tabulated moments

| Dataset quantity | Expression | Independent coordinates |
| --- | --- | --- |
| Whole-volume second velocity moment | $\langle f_u^2\rangle$ | $h$ |
| Top velocity factor | $f_{u,t}$ | $h$ |
| Terminal speed and its upper envelope | $w_i(\overline T), w_{i,\mathrm{upper}}(\overline T)$ | Temperature, per class |
| Solid first velocity moment | $\langle g_i f_u\rangle$ | Thickness and settling ratio, shared |
| Solid second velocity moment | $\langle g_i f_u^2\rangle$ | Same |
| Solid boundary factors | $g_{i,b},g_{i,t}$ | Same |

The first whole-volume velocity moment and normalized temperature
moments follow from normalization and isothermality. The solid thermal
advection moment equals the first solid velocity moment.
Carrier moments follow from volume closure using the common
[table contract](../README.md); they are not separately tabulated.

## Parameters and applicability

| Symbol | Generator input | Meaning |
| --- | --- | --- |
| $k_s$ | ks | Roughness height [m] |
| $C_f$ | cf | Basal friction coefficient [-] |
| $\kappa$ | kappa | von Karman constant [-] |
| $\beta_{sm}$ | beta | Sediment-to-momentum diffusivity ratio [-] |
| $D_i,\rho_i,c_{p,i}$ | diam_s, rho_s, sp_heat_s | Particle diameter [m], material density [kg/m³], specific heat [J/(kg K)] |
| $\alpha_{\mathrm{lim}}$ | max_solid_volume_fraction | Prescribed upper limit on local total solid volume fraction [-] |

The table axes and fixed material/closure parameters define the
supported physical domain. Wet zero-speed states above h_min are excluded from the current
generator because the turbulent diffusivity vanishes.
The total solid volume fraction is largest at the base. The generator
records a shared local conservative upper envelope $B(h,q)$
on the basal factors so that
the common domain condition is

$$
\sum_i\overline\alpha_i B(h,q_{i,\mathrm{upper}})\leq\alpha_{\mathrm{lim}}.
$$

Each reduced interpolation cell has an offline analytical bound based
on the ratio, layer-fraction and decay ranges in that cell. The
normalization is $\min(N(a,1),\kappa/\sqrt{C_f})$, a nondecreasing
function of thickness, so its lower bound occurs at the lower cell endpoint. The upper
ratio is formed using the temperature-dependent upper settling lookup,
which encloses the true terminal speed even when it is nonmonotone. Bound
both the dimensionless decay and its saturated value, using the
maximum physical log-layer thickness at an endpoint or the transition. At every
vertex the stored envelope is the maximum over incident cells. Thus
interpolation of the envelope preserves the cell bound, unlike interpolation
of the physical basal factor alone. See the [common contract](../README.md#domain-and-accuracy).
The generator supports logarithmic initial thickness and ratio axes via
`log_h` and `log_ratio` and uses `n_ratio` for the initial ratio node count.
It derives ratio endpoints from `u_min`, `u_max`, the temperature range
and particle catalog. Relative accuracy checks apply to positive solid
velocity moments and settling speeds. The wide and full-range examples
are numerical coverage tests, not a universal physical validity region.

The generator also writes `bulk_f3` and `solid_f3`, the normalized third
velocity moment and the concentration-weighted third velocity moment.
They participate in the quadrature and interpolation error checks. They
are diagnostic only and do not enter the conservative or advective solver
kernels. Regenerate tables for kinetic-energy flux diagnostics.

The optional generator parameter `uniform_concentration=.true.` selects
a controlled velocity-only comparison: the same logarithmic velocity,
roughness, friction and particle catalogue, but uniform solid volume
fractions. The table records `solid_profile=uniform_control`; its solid
velocity moments share the corresponding bulk datasets, and basal factors
are exactly one. The default `solid_profile=exponential` retains the full
Keim closure. The control retains the same physical coordinate domain
and the mandatory compatible rheology; it is not a new settling law.
Both modes sample the full closure before writing the selected datasets
so their adaptive axes and bulk velocity moments are exactly identical.

Simulation setup requires active nonstochastic quadratic basal resistance
with friction_factor equal to the table cf. The supported simulation scope
is one-dimensional single-layer gas flow with a matching gas catalog, quadratic resistance in a
positive NEWTON group, slope correction disabled and no other physical
sources. The Newton residual uses the recovered geometric speed rather
than Favre speed; the analytic uniform velocity map is not valid for a
speed-dependent momentum correction. The thin uniform blend does not disable
resistance. See the moving-column, smooth spatial and wet/dry examples in
[EXAMPLE_BW_VERTICAL_PROFILES](../../../EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md)
for runnable configurations.

The domain is restricted to dilute gas-particle currents;
concentrated currents, lahars and unvalidated mobile-layer interfaces
are excluded.

Implementation: [keim_profiles.f90](keim_profiles.f90).
Example configuration:
[keim.nml](../../../EXAMPLES/EXAMPLE_VERTICAL_PROFILES/keim.nml).
The completed [scientific acceptance record](../../../docs/VERIFICATION_AND_VALIDATION.md#keim)
quantifies the equilibrium-closure energy residuals and numerical
convergence. Full equivalence to the original tool and general
mechanical-energy conservation are not claimed.

The standalone generator reads the physical and axis parameters from
`&keim_parameters` after the common numerical `&table` group,
followed by the particle catalog in `&particles`. See the
[configuration guide](../README.md#configuration-groups).

## Mixed-gas auxiliary lookup

The generator and table evaluator accept zero to two additional gas
species in the vertically homogeneous gas phase. For mixed tables,
set `n_add_gas` and `n_composition` in the `keim_parameters` group;
zero composition subdivisions selects ten initial subdivisions in
adaptive mode. Supply the `gas_species` group after `particles`:

```fortran
&gas_species
 sp_gas_const_g=461.52,188.92
 gas_viscosity_model='H2O','CO2'
/
```

The law names are required only in variable-viscosity mode. The gas
constants are always required for the density. A positive
`settling_slope_tolerance` (default 0.05) controls sampled mixed-gas
slopes independently of the speed interpolation tolerance.
The packed auxiliary lookup, local nodal upper envelope and shared
two-coordinate moment table are described in the
[common table contract](../README.md). Regenerate all Keim tables
to include the new mandatory composition metadata.
The solver accepts a matching catalog of zero to two additional gases
within its restricted geometry and source domain. For a runnable
mixture example see [the moving patch](../../../EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES/README.md).
The full-solver application checks and their status are recorded in
[Verification and validation](../../../docs/VERIFICATION_AND_VALIDATION.md).
