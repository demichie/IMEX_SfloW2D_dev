# Particle and gas exchange

Gas-particle currents can exchange solids with an erodible bed and gas
with the atmosphere or a water surface. The source terms change
conservative mass, momentum and sensible heat according to the
accepted material fluxes. These processes are distinct from the
[lava immobilization law](lava.md).

## Substrate erosion

Erosion transfers material from the erodible substrate into the moving
flow. Each eroded solid class contributes mass at a rate proportional
to its solid density and erosional volume flux. The empirical rate
depends on configured coefficients, flow conditions and available
erodible material.

Erosion is limited by the substrate inventory: the moving layer
cannot remove material that is not present.

## Deposition and settling

Deposition transfers material out of the moving flow into the bed.
The model evaluates settling for configured solid classes, with
limits imposed by the donor inventory and admissible mixture
composition. Carrier deposition is associated with the prescribed
bed porosity.

For gas carriers, `SUTHERLAND_FLAG=F` retains the prescribed constant
kinematic viscosity. With `SUTHERLAND_FLAG=T`, air uses Sutherland's
law, additional water vapour uses the IAPWS dilute-gas viscosity and
CO2 uses Sutherland. Supply `GAS_VISCOSITY_MODEL='H2O'` (or `'CO2'`)
for each additional gas in its configured order. Wilke mixing uses the
gas-phase composition; kinematic viscosity is dynamic viscosity divided
by the carrier density, not the bulk density. This applies to uniform
settling, deposition and interlayer elutriation, and to the offline
settling lookup for [Keim vertical profiles](vertical-profiles.md).
Keim uses a matching table with up to two additional gases within its
restricted geometry and source domain. The constant mode does not
require species viscosity models. No condensation is modelled.

Deposition to the **static substrate** differs from transfer of
solids between two moving layers. In a two-layer simulation, settling
from the upper layer to the lower layer is an
[interlayer exchange](interlayer-processes.md), not direct bed
deposition.

## Ambient-air entrainment

The optional entrainment law adds atmospheric carrier mass and its
thermal content, diluting the moving mixture. It is an external mass
source, not a transfer between two moving layers. Use a configured
entrainment coefficient and the appropriate atmospheric material state.

## Steam generation from hot particle deposition

The vaporization option represents steam produced when hot deposited
solids exchange heat with water in eligible substrate zones. Its rate
uses the actual accepted particle deposition, temperature and
`MASS_EXCHANGE%VAPORIZATION%GAMMA_STEAM` efficiency; the generated mass enters the first configured
additional gas species with the corresponding thermal contribution.
It requires a gaseous carrier, at least one additional gas species
configured as steam and a specified `WATER_LEVEL`. It cannot be
combined with the sea mass-removal option. This is not a prognostic
liquid fraction in a gas-particle mixture or a lava phase-change model.

Erosion, deposition, entrainment and vaporization use explicit
source treatment, with accepted transfers limited by the actual
available inventories and applicable mixture restrictions.

## Conservation and terrain change

For each source process, mass and heat changes must be interpreted
together with substrate inventories, external inflows and outflows,
and transported constituents. A decrease in moving-layer mass may
represent deposition rather than a numerical loss.

The simulator combines proposed exchange rates with shared
availability and composition limits before accepting the source
increment. [Numerical methods](numerics.md) describes source-group
ordering; [examples](../examples/index.md) demonstrate the settings.
