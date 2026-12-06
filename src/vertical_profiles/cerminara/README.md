# Cerminara, Brosch and Lube vertical profiles

**Development status:** suspended until a published scientific work
associates the profiles with a physically consistent friction/resistance
closure. This implementation is not selectable in the public generator
or in solver configurations. The source kernels and internal
regressions are retained, but this family is outside active development.

## Physical model

The closure adapts experimental inlet profiles of dilute pyroclastic
density currents to the canonical depth-integrated IMEX state.
It uses a differentiable power-Gaussian velocity shape and a generalized
exponential local solid mass-fraction shape. The initial implementation
prescribes the shape parameters, assumes uniform temperature and
constant relative solid-class and carrier-gas compositions with height.

Reference: Cerminara, Brosch and Lube,
[A theoretical framework and the experimental dataset for benchmarking numerical models of dilute pyroclastic density currents](https://arxiv.org/abs/2106.14057),
arXiv:2106.14057 (2021), Sections 4.1 and 4.3, equations (1) and (3).

Let $\xi=z/h$ and
$\langle q\rangle=\int_0^1q(\xi)\,d\xi$, where $z$ is measured
from the layer base.

## Velocity profile

Let $z_u$ be the height of the velocity maximum. The reference
defines the effective thickness as $h=(1+\chi)z_u$. Thus

$$
\eta=\frac{z}{z_u}=(1+\chi)\xi.
$$

Using $a$ for the reference's wall exponent, the power-Gaussian
shape is

$$
p(\eta)=\eta^a
\exp\left[-\left(\frac{\eta-1}{\chi}\right)^2-a(\eta-1)\right].
$$

The original velocity amplitude is the maximum velocity, since
$p(1)=1$. IMEX instead uses the unweighted depth-averaged horizontal
velocity $\mathbf U$:

$$
N_u=\langle p((1+\chi)\xi)\rangle,\qquad
f_u(\xi)=\frac{p((1+\chi)\xi)}{N_u},
\qquad \mathbf u(\xi)=f_u(\xi)\mathbf U.
$$

Therefore $\langle f_u\rangle=1$, and for $a>0$,

$$
f_{u,b}=0,\qquad
f_{u,t}=\frac{(1+\chi)^a e^{-1-a\chi}}{N_u}.
$$

## Solid mass-fraction profile

The reference describes a local solid **mass fraction**, not a
volume fraction. Write

$$
g(\xi)=\exp[-\phi((1+\chi)\xi)^\zeta],
\qquad x_s(\xi)=A g(\xi),
$$

where $A$ is the basal solid mass fraction. In IMEX, $A$ is
determined offline from the target integrated total solid mass fraction

$$
X_s=\sum_iX_i=
\frac{\langle\rho x_s\rangle}{\langle\rho\rangle},
$$

rather than from the unweighted depth average $\langle x_s\rangle$.

For $X_s>0$, define the relative solid mass fractions and equivalent
solid material density:

$$
r_i=\frac{X_i}{X_s},\qquad
x_i(\xi)=r_i x_s(\xi),\qquad
\frac{1}{\rho_s^*}=\sum_i\frac{r_i}{\rho_i}.
$$

The residual carrier has constant material density $\rho_c$ along
the vertical because its temperature, pressure and relative
composition are held uniform in this adaptation. Define

$$
b=1-\frac{\rho_c}{\rho_s^*},\qquad
\rho(\xi)=\frac{\rho_c}{1-bA g(\xi)}.
$$

The generator solves the following scalar amplitude equation by
bisection on $0\leq A\leq1$:

$$
X_s=
\frac{A\langle g/(1-bAg)\rangle}
{\langle1/(1-bAg)\rangle}.
$$

For $0\leq b<1$ this map is increasing, and the generator rejects
targets outside its attainable range. At $X_s=0$, $A=0$ and
the normalized solid shape is understood as a continuous limiting
factor, without assigning an inventory to an absent constituent.

## Local volume fractions and temperature

For a nonzero solid inventory,

$$
\alpha_i(\xi)=\frac{\rho(\xi)r_i A g(\xi)}{\rho_i},
\qquad
\overline\rho=\frac{\rho_c}{1-bX_s},
\qquad
\overline\alpha_i=\frac{\overline\rho X_i}{\rho_i}.
$$

Every solid class shares the same normalized volume-fraction shape:

$$
G(\xi)=\frac{g(\xi)}{1-bA g(\xi)},\qquad
g_\alpha(\xi)=\frac{G(\xi)}{\langle G\rangle},
\qquad \alpha_i(\xi)=\overline\alpha_i g_\alpha(\xi).
$$

The bottom and top volume-fraction factors are

$$
g_{\alpha,b}=\frac{1}{(1-bA)\langle G\rangle},
\qquad
g_{\alpha,t}=
\frac{g(1)}{(1-bAg(1))\langle G\rangle}.
$$

These factors remain defined as $A\to0$; actual absent-species volume
fractions are zero. The carrier fraction is recovered by local volume
closure. The present generator sets

$$
T(\xi)=\overline T,\qquad T_b=T_t=\overline T.
$$

The reference also provides a fitted temperature profile. That
nonuniform temperature law is **not** implemented in the current
Cerminara adaptation.

## Tabulated moments

| Dataset quantity | Expression | Independent coordinates |
| --- | --- | --- |
| Whole-volume second velocity moment | $\langle f_u^2\rangle$ | Constant for fixed shape |
| Top velocity factor | $f_{u,t}$ | Constant for fixed shape |
| Solid first velocity moment | $\langle g_\alpha f_u\rangle$ | $X_s,b$ |
| Solid second velocity moment | $\langle g_\alpha f_u^2\rangle$ | $X_s,b$ |
| Solid boundary factors | $g_{\alpha,b},g_{\alpha,t}$ | $X_s,b$ |

All solid classes share the normalized moment datasets. Their actual
inventories and thermal properties remain class-specific.
Isothermality supplies the temperature moments, and carrier moments
follow from the common [table contract](../README.md).

## Parameters and applicability

| Symbol | Generator input | Meaning | Stationary reference value |
| --- | --- | --- | --- |
| $a$ | shape_a | Wall exponent [-] | 0.2374 |
| $\chi$ | chi | Relative outer-layer thickness [-] | 3.600 |
| $\phi$ | phi | Solid concentration decay parameter [-] | 0.0498 |
| $\zeta$ | zeta | Solid concentration decay exponent [-] | 1.74 |

The stationary values are reported in Tables 3 and 6 of the reference.
They describe a particular experimental fit, not universal constants.
The independent study integrates the Table 3 stationary velocity fit
with maximum speed 6.451 m/s and peak height 0.2751 m. It obtains a
mean speed of approximately 4.474 m/s and effective thickness 1.26546 m.
Table 5 separately reports a time- and depth-averaged speed of 4.80 m/s.
The comparison records both values without tuning the prescribed shape
to match the reported scalar. The current generator normalizes to the
specified IMEX mean velocity rather than using either experimental speed.
The amplitude $A$ is determined from the integrated mass fraction
rather than fixed to the experimental basal value.

The initial table domain is specified by the ranges of $X_s$ and
$b$, with $0\leq X_s<1$, $0\leq b<1$, and a prescribed dilute
solid volume-fraction limit. The generator checks the maximum basal
concentration at the highest $X_s$ and lowest $b$ corner.
The assumed fixed shape, uniform temperature, and uniform relative
class composition must be appropriate to the application. This is
not a concentrated-flow closure or a general evolving profile model.

Implementation: [cerminara_profiles.f90](cerminara_profiles.f90).
Internal regression fixture:
[cerminara.nml](../../../TESTS/TEST_VERTICAL_PROFILES/cerminara.nml).
Source-free propagation experiments revealed excessive front acceleration.
Simulation activation is suspended until a compatible resistance closure is
established. Only internal tests call the retained table-generation kernel;
the public generator rejects this family, and the solver rejects its table
metadata before loading moments. See the [physical-model roadmap](../../../docs/ROADMAP_PHYSICAL_MODELS.md#vertical-profiles-and-gas-particle-rheology).
