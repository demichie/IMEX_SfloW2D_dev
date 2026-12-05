# Gas-particle pore pressure, variability and injection

In addition to rheology and environmental material exchange,
gas-particle configurations may use the following optional processes.
See [lahar processes](lahar-processes.md) for the corresponding
liquid-carrier scope.

## Pore-pressure evolution

A Darcy-based formulation describes optional excess pore pressure
in a concentrated mixture. With gas loss enabled, the carrier gas
and its transported properties can leave the dense layer. In coupled
runs that gas enters L2; see [interlayer processes](interlayer-processes.md).
The dilute upper layer cannot carry excess pore pressure. Where the selected
rheology supports the coupling, pore pressure reduces the effective
normal stress and changes basal resistance.

The Darcy source includes a supported analytic update over a finite
time increment. Its exact permeability and gas/thermal closures
depend on the configured material parameters.

## Stochastic variation

The model can evolve an Ornstein–Uhlenbeck-type stochastic variable
and use a transformed fluctuation in selected rheological properties.
The transported stochastic variable and the effective value applied
to friction are distinct. Stochastic forcing must be configured and
interpreted as a model assumption, not as an automatic representation
of all physical variability.

## External material injections

Material can enter through configured circular or fissural bottom
sources, radial sources, or boundary injections. Source descriptions
include injection geometry, activation time and properties of the
injected mixture.

Bottom and radial injections supply cell-source material; boundary
injections impose boundary traces and should not be interpreted as
the same cell-volume operation.

For a lateral inlet, set `SOURCE_LAYER=1` (default) or `SOURCE_LAYER=2`
in `LATERAL_SOURCE_PARAMETERS`. Exactly one layer is directly fed; the
second choice requires `N_LAYERS=2`. In two-layer runs the other layer
keeps its own ordinary boundary conditions, including at the inlet, and
can form through configured interlayer settling or elutriation. The
actual inlet traces are used by both the CFL calculation and spatial
fluxes. This does not remove the coupled characteristic restrictions.

## Choosing compatible processes

Darcy relaxation uses the analytic treatment; circular, fissural
and radial cell-source injection use explicit treatment. Lateral
injection is imposed through spatial boundary traces. The solver validates these
choices rather than silently substituting another method.
Source groups are applied in the configured order, as described
under [numerical methods](numerics.md).

The [example catalogue](../examples/index.md) illustrates
combinations relevant to particular flow problems.
