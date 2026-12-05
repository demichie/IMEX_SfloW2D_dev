# Lava cooling and deposit heat transfer

Atmospheric radiation and convection are available only with
`LAVA_FLAG=T`. Gas-particle and liquid-carrier flows still transport
sensible heat, but cannot activate this cooling source.
IMEX-SfloW2D evolves
depth-integrated **thermal content**

$$
Q_T=M c_{p,m} T,
$$

where $M$ is mixture mass per unit area and $c_{p,m}$ its specific
heat capacity. This quantity is not total kinetic-plus-potential energy.

## Radiative and convective cooling

For a uniform lava profile, the configured local cooling source follows
the implemented form

$$
S_{Q_T}=-r(T^4-T_{\mathrm{amb}}^4)
-c(T-T_{\mathrm{amb}}),
$$

with configured radiative and convective coefficients and ambient
temperature. The lava rheology automatically enables L1 cooling by
default; `THERMAL%THERMAL_COOLING_FLAG` in `TEMPERATURE_PARAMETERS`
can enable or disable it explicitly for a single-layer lava run.
Set emissivity, exposed area fraction, and the atmospheric heat-transfer
coefficient to the intended physical values. EXPLICIT, NEWTON and
ANALYTIC treatments are supported. Source configuration rejects a cooling request with a gas or liquid
carrier.

## Basal conduction and thermal evolution of lava deposits

With [analytic Biagioli profiles](lava-profiles.md), atmospheric
cooling uses the effective upper profile temperature instead of the
depth mean. Let $h$ be mobile depth, $h_d$ deposit depth, $k_l$ and
$k_g$ the conductivities of lava and ground, and $n,m\geq1$ the
thermal boundary-layer ratios. Define

$$
R_l=\frac{h}{nk_l}\left(1-\frac{1}{2n}\right),\qquad
R_d=\frac{h_d}{2k_l},\qquad R_g=\frac{m(h+h_d)}{k_g}.
$$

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
 THERMAL%THERMAL_COOLING_FLAG=T,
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
this closure. A bottom-source cell is identified by positive geometric source
coverage and retains that classification after feeding stops. Its
atmospheric heat exchange uses the mean temperature, without area
weighting; its mobile basal exchange is disabled. The existing injection
law retains its interval-averaged flux. Any existing immobile inventory
in a source cell is retained without thermal exchange or remobilization.
Ordinary cells use the profiled thermal law and deposit-to-ground exchange.
See the [complete lava example](../examples/EXAMPLE_ETNA_LAVA_BIAGIOLI/index.md).

## Thermal content and rheology

The [lava rheology](lava.md) uses temperature-dependent viscosity.
Thermal exchange and rheological resistance are independently configured
physical sources. The thermal content accompanying injected or immobilized
material is accounted for in the corresponding mass-exchange terms.
The model does not convert dissipated mechanical energy into sensible heat.
