# Keim gas-particle vertical profiles

A depth-integrated model can represent nonuniform vertical velocity and
particle concentration without evolving a vertical mesh. IMEX-SfloW2D
uses prescribed normalized vertical shapes, with tabulated moments for Keim.
For lava, see the separate [analytic Biagioli closure](lava-profiles.md).
An omitted profile namelist selects the uniform closure.

## Physical interpretation

For a layer of thickness $h$, let $\langle a\rangle$ denote its unweighted
depth average, $\mathbf U=\langle\mathbf u\rangle$ and
$\mathbf u=f(\xi)\mathbf U$ with $\xi=z/h$ and $\langle f\rangle=1$.
Mixture density $\rho$ may vary vertically because constituent volume
fractions vary, even when individual material densities are constant
along the column. The integrated mass and momentum are

$$
M=h\langle\rho\rangle,\qquad
\mathbf P=h\langle\rho f\rangle\mathbf U.
$$

The Favre velocity $\mathbf P/M$ generally differs from $\mathbf U$.
The momentum flux uses the second moment $\langle\rho f^2\rangle$;
each constituent mass flux uses its own first velocity moment.
The conserved thermal quantity is sensible thermal content, not
mechanical energy. No additional prognostic vertical variables are introduced.

## Keim closure

The supported nonuniform gas-particle closure uses a logarithmic
velocity profile over a rough bed, with an upper constant-velocity
region for sufficiently thick currents. Each particle class has an
exponential volume-fraction profile determined by settling and sediment
diffusivity. Temperature and velocity direction are uniform vertically.
Sediment diffusivity follows from the prescribed effective mean-density
stress and actual normalized velocity gradient. The generator uses the
solver's terminal-settling law, not every convention in the original tool.

## Generate and select a Keim table

Build the offline generator as an explicit target:

```bash
make -C src -j4 vertical_profile_generator
```

Generate the table from the [gas-particle example](../examples/EXAMPLE_BW_VERTICAL_PROFILES/index.md) directory:

```bash
../../src/vertical_profile_generator keim_drag.nml keim.nc
```

Other [table-generation examples](../examples/EXAMPLE_VERTICAL_PROFILES/index.md)
illustrate physical ranges and adaptive sampling settings.

In the single-layer solver input:

```fortran
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_TABLE_FILE='keim.nc',
/
```

The table specifies thickness, positive speed and temperature ranges,
roughness, friction coefficient, gas properties and catalogue, particle catalogue
and a local solid-volume limit. Fixed physical parameters must match
the simulation. The generator supports constant kinematic viscosity
and the Sutherland law. The local basal concentration bound must hold;
coordinate ranges alone are insufficient.

Use active quadratic basal resistance with matching fixed coefficient,
the NEWTON method and a positive source group. Slope correction and
other optional physical sources must be disabled. The supported Keim
scope is one-dimensional, single-layer, dilute gas-particle flow
with zero to two additional gases. The generator option
`uniform_concentration=.true.` keeps the same nonuniform velocity with
uniform concentration.

For temperature- and composition-dependent viscosity, the supported
additional species are water vapour and CO2. In the generator input,
set `n_add_gas` and `n_composition` in `&keim_parameters`, set
`sutherland_flag=.true.` and specify the air Sutherland parameters.
After `&particles`, provide the gas catalogue:

```fortran
&gas_species
 sp_gas_const_g=461.52,188.92
 gas_viscosity_model='H2O','CO2'
/
```

Use the same gas constants and law names, in the same order, in the
solver's `&GAS_TRANSPORT_PARAMETERS`, along with the specific heats.
Set `N_ADD_GAS=2` in `&NEWRUN_PARAMETERS`. In constant-viscosity mode
the gas constants are still required but the viscosity model names
are not. The generator's auxiliary settling-speed lookup interpolates
temperature and gas-phase mass composition; the moment table retains
only thickness and settling ratio as its independent coordinates.
The solver's transported additional-gas fractions are bulk mass
fractions, normalized by the gas mass fraction when querying the lookup.
Temperature and gas composition within the gas phase are vertically
uniform. Condensation is not included. Regenerate older Keim tables
that lack composition metadata.

The [moving gas-mixture patch example](../examples/EXAMPLE_BW_VERTICAL_PROFILES/index.md)
includes a compatible generator input and conservative initialization.

## Thin layers and boundary conditions

The Keim generator sets `h_min` and `transition_ratio`. The full activation
threshold is $h_{tr}=h_{min}\,\mathrm{transition\_ratio}$.
Below and at $h_{min}$ the solver uses exactly uniform profiles.
Between the thresholds the local velocity and concentration shapes are
blended with $\omega=3s^2-2s^3$, where
$s=(h-h_{min})/(h_{tr}-h_{min})$. Integrated products are formed from
the blended shapes; they are not linearly blended integrated moments.
Raw domain checks remain active above the lower threshold.

Initial velocities are geometrical depth averages. Horizontal boundary
discharges `HU_BC` and `HV_BC` specify thickness times Favre velocity.
Boundary compositions are integrated mass fractions. For Keim, above the lower
thickness threshold, zero speed and states outside the certified table
domain are not supported. No extrapolation or automatic fallback is provided.

## Numerical and physical limits

Uniform recovery, conservative inversion, homogeneous drag, smooth
spatial transport, thin-layer transition and a representative moving
wet/dry patch have been verified within the tested domain. This is not
a general certification of arbitrary fronts or field-scale currents.

Equilibrium profiles do not obey an independent mechanical-energy
equation. Kinetic loss implied by depth-integrated momentum can differ
from transfer inferred from the assumed vertical stress; spatial
moment gradients also introduce a closure residual. Numerical refinement
reduces discretization residuals but does not remove these physical
closure differences. No artificial energy correction is applied.
Characteristic speeds use locally frozen mass and momentum coefficients,
not their complete derivatives or coupled characteristic modes.

Reference: Keim and de' Michieli Vitturi (2025),
[doi:10.1029/2024JB029975](https://doi.org/10.1029/2024JB029975).
