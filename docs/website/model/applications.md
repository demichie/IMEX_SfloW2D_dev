# Lahars

Lahars are water-sediment mixtures whose motion is influenced by fluid
viscosity, solids concentration, turbulent resistance and sediment
availability. Select `LIQUID_FLAG=T`, `GAS_FLAG=F` and `LAVA_FLAG=F`.
The liquid carrier has a prescribed density and material properties;
each transported solid class has its own mass and particle properties.

## Physical models

| Topic | What is represented |
| --- | --- |
| [Lahar rheology](lahar-rheology.md) | Viscous, yield-stress and turbulent resistance; alternative granular laws |
| [Lahar source processes](lahar-processes.md) | Sediment erosion, deposition, carrier-liquid loss, optional pore pressure and inflow |

Temperature influences material resistance, and sensible heat is
advected and carried with exchanged materials. Atmospheric radiative
and convective cooling, basal lava conduction and lava immobilization
are not available with the liquid carrier. The liquid-carrier model
does not enable the dilute gas-particle Keim or pure-lava Biagioli
profiles; it uses the uniform vertical closure.

The [Vesuvius lahar example](../examples/EXAMPLE_LAHAR/index.md)
illustrates a six-class mixture with evolving composition, lahar
resistance, erosion, settling and liquid loss. The coefficients and
initial geometry are case specific, not a universal lahar calibration.

The [two-layer formulation](two-layer.md) also permits liquid-carrier
configurations subject to its own restrictions; the available carrier
and exchange laws must be checked before interpreting the results.
