# Biagioli lava vertical profiles

The analytic lava closure does not require a generated table or a vertical
mesh. Its velocity and temperature shapes modify the integrated
advective fluxes while retaining the canonical conservative inventories.
See [lava rheology and immobilization](lava.md) and
[lava cooling and deposit heat transfer](thermal.md).

## Profile definition and activation

For a single moving layer of pure incompressible lava, let $z$ denote
height above the mobile-layer base and $\xi=z/h$ the normalized vertical
coordinate. The velocity shape is parabolic, $f(\xi)=3(2\xi-\xi^2)/2$. The temperature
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

The solver namelist supplies `PROFILE_H_MIN` and `PROFILE_TRANSITION_RATIO`. The full activation
threshold is $h_{tr}=h_{min}\,\mathrm{transition\_ratio}$.
Below and at $h_{min}$ the solver uses exactly uniform profiles.
Between the thresholds the local velocity and temperature shapes are
blended with $\omega=3s^2-2s^3$, where
$s=(h-h_{min})/(h_{tr}-h_{min})$. Integrated products are formed from
the blended shapes; they are not linearly blended integrated moments.
Raw domain checks remain active above the lower threshold.

Initial velocities are geometrical depth averages. The pure-lava
density is constant, so the mass-weighted velocity agrees with the
geometrical mean. This does not imply a uniform velocity profile.

## Numerical and physical limits

Characteristic speeds use locally frozen mass and momentum coefficients,
not their complete derivatives. The equilibrium temperature profile is
not an independently solved vertical heat equation, and the model does
not include latent heat or a mechanical-to-thermal dissipation closure.

For Biagioli, coupled column and spreading/immobilization tests cover
thermal exchange, deposition, dry-deposit cooling, spatial refinement,
OpenMP and binary restart. The equilibrium profile is not a resolved
vertical heat-diffusion model. Nonuniform two-layer coupling, other
sources and wider application domains require separate validation.
