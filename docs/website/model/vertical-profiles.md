# Vertical profiles

A depth-integrated model can represent nonuniform vertical velocity and
particle concentration without evolving a vertical mesh. IMEX-SfloW2D
uses prescribed normalized vertical shapes, with tabulated moments for Keim
and directly evaluated analytic moments for Biagioli lava.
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
roughness, friction coefficient, air properties, particle catalogue
and a local solid-volume limit. Fixed physical parameters must match
the simulation. The generator supports constant kinematic viscosity
and the Sutherland law. The local basal concentration bound must hold;
coordinate ranges alone are insufficient.

Use active quadratic basal resistance with matching fixed coefficient,
the NEWTON method and a positive source group. Slope correction and
other optional physical sources must be disabled. The supported Keim
scope is one-dimensional, single-layer, dilute air-particle flow
without additional gas species. The generator option `uniform_concentration=.true.`
keeps the same nonuniform velocity with uniform concentration.

## Biagioli lava closure

For a single moving layer of pure incompressible lava, the velocity
shape is parabolic, $f(\xi)=3(2\xi-\xi^2)/2$. The temperature
increases or decreases linearly through a basal thermal boundary
layer of thickness $h/n$ and is constant above it. The prescribed
vertical shapes preserve the geometrical mean velocity and temperature.
Mass and momentum retain their uniform-profile conservative definitions;
the velocity and thermal advection moments modify the fluxes, not
the stored inventories. At full activation the momentum coefficient is
$6/5$. The thermal coefficient is evaluated from the local contact
and the velocity-temperature product.

Select the analytic closure directly, without generating a table:

```fortran
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_MODEL='biagioli',
 PROFILE_H_MIN=0.1,
 PROFILE_H_MAX=5.0,
 PROFILE_TRANSITION_RATIO=2.0,
/
```

These illustrative values select uniform shapes up to 0.1 m and full
profiles from 0.2 m; a smooth transition connects them. The maximum
supported thickness is explicitly configured. Zero speed is admissible.
Do not set a profile table file together with this selection.

The lower thermal contact is either the ground or the existing immobile
lava deposit. Atmospheric cooling uses the effective upper temperature.
Basal heat exchange is signed; deposition transports the integrated
thermal content of the removed lower portion, and the deposited material
continues to exchange heat with the ground even after mobile lava
disappears. See [thermal processes](thermal.md) for the corresponding
parameters and equations, and the [lava spreading example](../examples/EXAMPLE_ETNA_LAVA_BIAGIOLI/index.md)
for a complete runnable input.

The supported configuration is pure single-layer lava with active
viscous lava rheology and zero yield stress, without separate gas or
solid constituents, pore pressure, stochastic transport, curvature or
other source families. Bottom circular or fissural injection can be configured as an
explicit group-zero source. Any cell with positive geometric bottom-source
coverage is treated as a source cell throughout the simulation, including
after feeding stops. Its temperature profile is uniform and thermal
advection coefficient is one; its velocity profile remains unchanged.
Mobile basal conduction and immobilization are disabled in these cells.
Feeding uses the ordinary prescribed mass and sensible heat source
without horizontal momentum. Atmospheric cooling uses the mean
temperature in source cells.
The no-injection spatial validation uses a one-dimensional slope. General field-scale accuracy and
nonuniform two-layer interfaces are not established. The standalone
Biagioli tables are fixed-ground reference data, not runtime input for
the dynamic lava closure.

Reference: Biagioli, de' Michieli Vitturi, Di Benedetto and Polacci (2023),
[doi:10.1016/j.jvolgeores.2023.107935](https://doi.org/10.1016/j.jvolgeores.2023.107935).

## Thin layers and boundary conditions

For Keim, the generator sets `h_min` and `transition_ratio`; for Biagioli,
the solver namelist supplies the corresponding thresholds. The full activation
threshold is $h_{tr}=h_{min}\,\mathrm{transition\_ratio}$.
Below and at $h_{min}$ the solver uses exactly uniform profiles.
Between the thresholds the local velocity and concentration or temperature shapes are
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

For Biagioli, coupled column and spreading/immobilization tests cover
thermal exchange, deposition, dry-deposit cooling, spatial refinement,
OpenMP and binary restart. The equilibrium profile is not a resolved
vertical heat-diffusion model. Nonuniform two-layer coupling, other
sources and wider application domains require separate validation.

Reference: Keim and de' Michieli Vitturi (2025),
[doi:10.1029/2024JB029975](https://doi.org/10.1029/2024JB029975).
