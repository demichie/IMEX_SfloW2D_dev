# Biagioli et al. vertical profiles

This page describes the analytic lava closure and its fixed-ground offline
reference formulation. The [analytic lava contract](../../../docs/CURRENT_ARCHITECTURE.md#5-biagioli-analytic-lava-and-immobile-deposit-thermal-model)
defines the implemented shared solver kernel and dynamic ground/deposit contact.
The fixed-ground tables are offline reference data, not solver input for the
analytic dynamic closure.

## Physical model

The closure describes incompressible lava with a parabolic horizontal
velocity profile and a piecewise-linear temperature profile in a basal
thermal boundary layer. The current generator assumes that material
density, composition and constituent specific heats are uniform along
the vertical.

Reference: Biagioli, de' Michieli Vitturi, Di Benedetto and Polacci (2023),
[Benchmarking a new 2.5D shallow water model for lava flows](https://doi.org/10.1016/j.jvolgeores.2023.107935),
Journal of Volcanology and Geothermal Research, 444, 107935.
See equation (5) for velocity and equations (10)–(18) for the thermal
profile and interface closure.

Let $z$ be the height above the layer base, $\xi=z/h$, and
$\langle q\rangle=\int_0^1 q(\xi)\,d\xi$. Both $\mathbf U$
and $\overline T$ are unweighted depth averages.

## Velocity profile

The parabolic profile is

$$
\mathbf u(\xi)=f_u(\xi)\mathbf U,\qquad
f_u(\xi)=\frac{3}{2}(2\xi-\xi^2).
$$

It satisfies no slip at the base and zero vertical velocity gradient
at the upper surface:

$$
f_u(0)=0,\qquad f_u'(1)=0,\qquad
\langle f_u\rangle=1.
$$

The second velocity moment and boundary factors are exact:

$$
\langle f_u^2\rangle=\frac65,\qquad
f_{u,b}=0,\qquad f_{u,t}=\frac32.
$$

## Temperature profile

The relative thicknesses of the thermal boundary layers in the fluid
and soil are prescribed by $n\geq1$ and $m\geq1$:

$$
\delta_T=\frac{h}{n},\qquad \delta_{\mathrm{soil}}=mh.
$$

With $T_b$ and $T_t$ denoting the bottom and upper temperatures,
respectively, the lava temperature is

$$
T(\xi)=
\begin{cases}
T_b+n\xi(T_t-T_b), & 0\leq\xi\leq1/n,\\
T_t, & 1/n<\xi\leq1.
\end{cases}
$$

The imposed mean temperature satisfies

$$
\overline T=\left(1-\frac{1}{2n}\right)T_t+\frac{T_b}{2n}.
$$

Let $k_{\mathrm{fl}}$ and $k_{\mathrm{soil}}$ be the material
thermal conductivities, and $T_{\mathrm{soil}}$ the undisturbed
soil temperature. Equating the conductive fluxes through the two
thermal boundary layers gives

$$
k_{\mathrm{fl}}\frac{T_t-T_b}{\delta_T}
=
k_{\mathrm{soil}}\frac{T_b-T_{\mathrm{soil}}}
{\delta_{\mathrm{soil}}}.
$$

Define

$$
\phi=\frac{1}{1+nm\,k_{\mathrm{fl}}/k_{\mathrm{soil}}},
\qquad
\zeta=\frac{1}{1-\phi/(2n)}.
$$

Solving this relation together with the depth-average constraint yields

$$
T_t=\zeta\overline T+(1-\zeta)T_{\mathrm{soil}},
\qquad T_b=(1-\phi)T_t+\phi T_{\mathrm{soil}}.
$$

The generator uses this relation to determine the vertical profile,
not to advance the temperature in time.

## Composition and conservative moments

With constant material densities and vertically uniform composition,

$$
X_i=x_i(\xi),\qquad
\alpha_i(\xi)=\overline\alpha_i.
$$

The mass and momentum retain their uniform-profile conservative
forms $M=h\rho$ and $\mathbf P=M\mathbf U$. With constant
mixture specific heat $c_p=\sum_iX_ic_{p,i}$, sensible thermal
content is $Q_E=M c_p\overline T$.

The temperature advection moment can be evaluated analytically.
Define

$$
\gamma=\frac{4n-1}{8n^3}.
$$

Integrating the product of the velocity and temperature shapes gives

$$
\langle f_uT\rangle=(1-\gamma)T_t+\gamma T_b.
$$

Equation (18) of the reference gives a separate analytical expression
for the temperature-advection coefficient. The offline source comparison
checks this expression against independent integration of the temperature
and parabolic velocity profiles for the sampled states.

The corresponding advective corrections, defined relative to the
already integrated conservative quantities, are

$$
C_M=1,\qquad C_P=\frac65,\qquad
C_i=1,\qquad
C_E=\frac{\langle f_uT\rangle}{\overline T}.
$$

For example, the sensible-energy flux normal to a numerical face is
$F_{E,n}^{\mathrm{adv}}=C_E U_n Q_E$. This differs in form from
the temperature-transport equation of the original model because
IMEX evolves sensible thermal content. No extra correction is
applied to the conservative quantities themselves.

## Tabulated moments

| Dataset quantity | Expression | Independent coordinates |
| --- | --- | --- |
| First velocity moment | $1$ | Scalar |
| Second velocity moment | $6/5$ | Scalar |
| Normalized temperature moment | $1$ | Scalar |
| Thermal advection moment | $\langle f_uT\rangle/\overline T$ | $\overline T$ |
| Bottom/top velocity factors | $0,3/2$ | Scalars |
| Bottom/top temperature factors | $T_b/\overline T,T_t/\overline T$ | $\overline T$ |
| Solid boundary concentration factors | $1,1$ | Scalars |

For fixed thermal parameters the nonconstant datasets are
one-dimensional. Uniform composition allows all constituents to
share the same normalized moments. See the common
[table contract](../README.md).

## Parameters and applicability

| Symbol | Generator input | Meaning |
| --- | --- | --- |
| $n$ | thermal_n | Fluid thermal boundary-layer thickness ratio [-] |
| $m$ | thermal_m | Soil thermal boundary-layer thickness ratio [-] |
| $k_{\mathrm{fl}}$ | k_fl | Lava thermal conductivity [W/(m K)] |
| $k_{\mathrm{soil}}$ | k_soil | Soil thermal conductivity [W/(m K)] |
| $T_{\mathrm{soil}}$ | soil_temperature | Undisturbed ground temperature [K] |

The initial generator requires positive conductivities, $n,m\geq1$,
positive temperatures and a mean-temperature range no colder than
the prescribed ground temperature. The closure assumes a stationary
ground thermal interface. Application at a vent or at a mobile
interlayer boundary needs separate physical justification.

The profile is intended for lava, not for lahars or gas-particle
currents. This module supplies local thermal contact, profiles and
conservative/advective moments. Thermal source integration and rheology
are implemented in their respective physics modules.

Implementation: [biagioli_profiles.f90](biagioli_profiles.f90).
Example configuration:
[biagioli.nml](../../../EXAMPLES/EXAMPLE_VERTICAL_PROFILES/biagioli.nml).
The shared analytical kernel now also evaluates local ground/deposit
contact, effective blended moments and partial-depth temperature
integrals in REAL and COMPLEX arithmetic. The offline generator calls
the fixed-ground branch of this kernel. The canonical analytic selection
is connected to the single-layer pure-lava transport, thermal source and
immobile-deposit paths. Deposition transfers the accepted lower-profile
integral; accepted internal conduction and independent deposit-to-ground
cooling are integrated in the Lie executor. Unsupported sources and two-layer
configurations remain excluded. The restricted coupled closure passed the
fixed column and spatial acceptance protocol at `3e565be` according to reported CI.
For a runnable solver configuration see the
[lava spreading example](../../../EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI/README.md).

The standalone generator reads the physical and axis parameters from
`&biagioli_parameters` after the common numerical `&table` group. See the
[configuration guide](../README.md#configuration-groups).
