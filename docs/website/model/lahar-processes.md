# Lahar source processes

Sediment transport changes the local concentration, and therefore
the rheological response, during a lahar simulation. The following
physical source processes are supported with the liquid carrier.

## Erosion and sediment deposition

Erosion transfers sediment from the available erodible substrate to the
moving mixture. The empirical erosion rate depends on the specified
coefficient and flow state; the accepted rate cannot exceed the
available material in each solid class.

Settling/deposition removes suspended solids into the bed according to
the configured class settling law. Carrier deposition follows the
prescribed substrate porosity. The accepted increments respect donor
availability and mixture admissibility. If terrain evolution is enabled,
the associated bed changes are applied to the shared topography.

Configure these terms in `MASS_EXCHANGE_PARAMETERS`, using
`MASS_EXCHANGE%EROSION%COEFFICIENT` and
`MASS_EXCHANGE%DEPOSITION%SETTLING_FLAG`. Both are explicit source terms.

## Liquid-carrier loss

`MASS_EXCHANGE%CARRIER_LIQUID_LOSS%LOSS_RATE` prescribes the carrier
withdrawal volume rate per unit area. It removes the corresponding
liquid mass and sensible heat and is limited by the available carrier
inventory. This is a prescribed loss law, not a resolved infiltration or
subsurface hydrology model. It uses explicit integration.

## Excess pore pressure, variability and external inflow

An optional Darcy relaxation law can represent excess pore pressure
in the basal layer. In supported rheologies it changes effective
normal stress and resistance. The gas-loss transfer option is not a
liquid-carrier process. Darcy relaxation uses analytic integration.

Stochastic variation can be selected for supported resistance laws.
Circular and fissural bottom sources, radial injection and lateral
boundary traces can supply material according to the configured source
geometry, activation interval and mixture properties.

## Thermal content and unsupported sources

The liquid carrier advects sensible heat and exchanges it with
transferred material. It does not activate atmospheric cooling,
ambient-air entrainment, steam generation, or the lava-specific
basal/deposit heat and immobilization laws.

See [numerical methods](numerics.md) for ordering of the source groups
and [Vesuvius lahar](../examples/EXAMPLE_LAHAR/index.md) for a runnable
combination of erosion, sediment deposition and liquid loss.
