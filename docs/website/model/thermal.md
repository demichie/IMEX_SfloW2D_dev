# Thermal processes

Temperature is part of the physical state and can influence both
material properties and source terms. IMEX-SfloW2D evolves
depth-integrated **thermal content**

$$
Q_T=M c_{p,m} T,
$$

where $M$ is mixture mass per unit area and $c_{p,m}$ its specific
heat capacity. This quantity is not total kinetic-plus-potential energy.

## Radiative and convective cooling

The configured local cooling source follows the implemented form

$$
S_{Q_T}=-r(T^4-T_{\mathrm{amb}}^4)
-c(T-T_{\mathrm{amb}}),
$$

with configured radiative and convective coefficients and ambient
temperature. Supported numerical treatments include explicit,
implicit and frozen-state analytic updates.

## Basal conduction and thermal evolution of lava deposits

With [analytic Biagioli profiles](vertical-profiles.md), atmospheric
cooling uses the effective upper profile temperature instead of the
depth mean. Let $h$ be mobile depth, $h_d$ deposit depth, $k_l$ and
$k_g$ the conductivities of lava and ground, and $n,m\geq1$ the
thermal boundary-layer ratios. Define

$
R_l=\frac{h}{nk_l}\left(1-\frac{1}{2n}\right),\qquad
R_d=\frac{h_d}{2k_l},\qquad R_g=\frac{m(h+h_d)}{k_g}.
$

With no deposit the signed mobile heat loss is
$q_b=(\overline T-T_g)/(R_l+R_g)$. With a deposit it is
$q_b=(\overline T-T_d)/(R_l+R_d)$, and the same accepted energy
is gained by the deposit. Its external ground heat loss is
$q_{dg}=(T_d-T_g)/(R_d+R_g)$. A negative flux represents heat gain by the reservoir for which the
flux is defined as a loss; no one-way cooling restriction is imposed.

The deposit stores thickness and sensible energy, with
$T_d=E_d/(\rho_l c_{p,l}h_d)$ for positive thickness.
Immobilization transfers the integral of the effective temperature
profile over the accepted removed depth. After the mobile source
groups, the deposit is advanced analytically with frozen geometry
and the accepted internal conductive energy as a constant forcing.
Deposits exchange heat with the prescribed ground temperature even in dry
mobile cells, cooling when warmer than the ground. This evolution does not require bed elevation change.

Configure the physical properties in the ordinary namelists:

```fortran
&SUBSTRATE_PARAMETERS
 SUBSTRATE%T_GROUND=300.0,
 SUBSTRATE%THERMAL_CONDUCTIVITY=0.83,
/
&TEMPERATURE_PARAMETERS
 THERMAL%EMISSIVITY=0.0,
 THERMAL%ATM_HEAT_TRANSF_COEFF=10.0,
 THERMAL%EXP_AREA_FRACT=1.0,
 THERMAL%ENNE=2.0,
 THERMAL%EMME=2.0,
 THERMAL%THERMAL_CONDUCTIVITY=2.0,
 THERMAL%THERMAL_METHOD='NEWTON',
 THERMAL%THERMAL_GROUP=2,
 THERMAL%BASAL_CONDUCTION_FLAG=T,
 THERMAL%BASAL_CONDUCTION_METHOD='NEWTON',
 THERMAL%BASAL_CONDUCTION_GROUP=2,
/
```

Use positive conductivities in W/(m K) and temperatures in K.
Lava density and specific heat come from `RHO_L` and `SP_HEAT_L`
in the lava transport namelist. The example uses convection only;
radiation can also be included in the atmospheric law.
The mobile basal source supports EXPLICIT, NEWTON and ANALYTIC;
an analytic group contains a single source. The optional mobile basal
flag does not disable the intrinsic deposit-to-ground evolution.
No latent heat, resolved transient ground diffusion, erosion of lava
deposits or atmospheric cooling of exposed deposits is represented by
this closure. For an active bottom fissure, evaluate atmospheric heat
exchange separately on the vent fraction (at the mean temperature) and
its complement (at the profiled upper temperature), then area weight the
rates. Mobile basal exchange acts only on the complement. The active
area is frozen at the start of each timestep; the ordinary profile and
basal exchange return when the source becomes inactive. The existing
injection law retains its interval-averaged flux. Existing immobile
deposits are not remobilized and retain their ground heat exchange.
See the [complete lava example](../examples/EXAMPLE_ETNA_LAVA_BIAGIOLI/index.md).

## Temperature-dependent rheology

The influence of temperature is not restricted to a cooling source.
The **lava rheology** incorporates temperature-dependent viscosity
and yield resistance. The **lahar rheology** uses temperature and
concentration when evaluating fluid resistance.

A thermal calculation and a temperature-dependent rheology are
different laws: activating one does not automatically determine the
parameterization of the other. See [rheological models](rheology.md).

## Thermal effects of material exchange

Erosion, deposition, carrier losses, atmospheric entrainment,
injections and vaporization may transport or modify thermal content
with the corresponding mass changes. The physical source models
apply their documented donor, substrate or ambient material
assumptions.

For the complete exchange context, see
[erosion and deposition](mass-exchange.md). Example settings are
available in the [catalogue](../examples/index.md).
