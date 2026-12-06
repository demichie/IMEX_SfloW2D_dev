# Gas-particle flows

Set `GAS_FLAG=T`, `LIQUID_FLAG=F` and `LAVA_FLAG=F`.
The gas carrier may include air and additional gas species; solid
classes have specified densities, diameters and specific heats.
Mixture density depends on composition and temperature through the
gas equation of state and constituent volumes. The model represents
a depth-integrated mixture, not separately resolved particle
trajectories or a three-dimensional turbulence field.

The same carrier can represent a dilute pyroclastic density current or
a concentrated granular flow. The appropriate resistance and exchange
laws depend on concentration, motion and contact with the terrain.

## Physical models

| Topic | What is represented |
| --- | --- |
| [Rheology](rheology.md) | Granular, yield-type, empirical and velocity-dependent basal resistance |
| [Particle and gas exchange](mass-exchange.md) | Solid erosion, deposition, air entrainment and steam generation |
| [Pore pressure, variability and injection](additional-processes.md) | Excess pore pressure, Darcy gas loss, stochastic forcing and prescribed inflows |
| [Keim vertical profiles](vertical-profiles.md) | Restricted nonuniform velocity and concentration closure for dilute gas-particle currents |
| [Two-layer formulation](two-layer.md) | Dense lower and dilute upper mixtures interacting through pressure, mass exchange and drag |

Thermal content is transported and exchanged with the corresponding
materials. The standalone atmospheric radiative-convective cooling
source and the lava basal/deposit thermal laws are not available in
gas-particle configurations.

## Examples

- [Gas-particle currents with Keim profiles](../examples/EXAMPLE_BW_VERTICAL_PROFILES/index.md).
- [Etna two-layer collapse](../examples/EXAMPLE_ETNA_TWO_LAYER/index.md).
- [Two-layer dam-break](../examples/EXAMPLE_DAMBREAK_TWO_LAYER_1D/index.md).

The coupled model has [density and shear restrictions](hyperbolicity.md).
Neither a particular application label nor successful execution establishes
that a chosen physical law is calibrated for that event.
