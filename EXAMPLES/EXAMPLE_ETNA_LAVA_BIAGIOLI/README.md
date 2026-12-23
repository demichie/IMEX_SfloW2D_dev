---
title: Etna lava flow with vertical profiles and deposit cooling
summary: A single bottom fissure feeds hot lava onto the original Etna topography; velocity and temperature profiles, heat exchange and immobilization are coupled.
category: Volcanic flows
tags: [Etna, lava, fissure, Biagioli, deposition, heat transfer]
---

# Etna lava flow with vertical profiles and deposit cooling

## Overview

This illustrative two-dimensional application uses the original Etna DEM
and the first fissure of the existing [Etna lava example](../EXAMPLE_ETNA_LAVA/README.md).
Lava is injected for the first 1200 s, followed by 2400 s without feeding.
Bottom injection adds mass and sensible thermal content at the specified
mean injection temperature, but no horizontal momentum. The analytic
Biagioli closure retains the parabolic velocity profile everywhere and
represents the basal thermal boundary layer outside source cells. Any
cell intersected by the fissure has uniform temperature, no basal
conduction and no deposition, even after feeding stops. Surface
radiation and convection use mean temperature in those cells and
the profiled surface temperature elsewhere.

The temperature-dependent immobilization law transfers mass and the
corresponding lower-column sensible thermal content to an immobile
deposit. The deposit exchanges heat with the ground independently of
whether mobile lava remains. Terrain elevation is fixed in this example.
The material and emplacement parameters are illustrative, not calibrated
against an Etna eruption; no latent heat or resolved crystallization is modeled.

## Main parameters

| Quantity | Value |
| --- | --- |
| Domain / resolution | 250 x 150 cells / 10 m |
| Duration / output interval | 3600 s / 60 s |
| Fissure length / width | 60 m / 10 m |
| Injection speed / nominal volumetric rate | 0.0084 m/s / 5.04 m3/s |
| Injection duration / nominal injected volume | 1200 s / 6048 m3 |
| Injected mean temperature | 1538 K |
| Lava density / specific heat | 2600 kg/m3 / 1150 J/(kg K) |
| Lava / ground conductivity | 4 / 0.83 W/(m K) |
| Ambient / ground temperature | 300 K |
| Viscosity | Temperature-dependent; reference 0.038 m2/s at 1538 K |
| Yield stress | 0 Pa |
| Emissivity / convection coefficient / exposed fraction | 0.8 / 70 W/(m2 K) / 0.5 |
| Thermal ratios n and m | 4 and 12 |
| Immobilization | Temperature-dependent; maximum rate 0.001 m/s, reference 1400 K, width 200 K |
| Profile activation | Uniform at and below 0.1 m; full at and above 0.2 m |
| Maximum supported depth | 20 m |
| `KT_TRACE_RECONSTRUCTION` | `h_x` |
| CFL / maximum timestep | 0.24 / 1 s |

The prescribed immobilization rate rises linearly from zero at 1400 K
to 0.001 m/s at 1200 K and below, subject to mobile mass availability.

## Reconstruction

The supplied input sets `KT_TRACE_RECONSTRUCTION = 'h_x'` in
`&NUMERIC_PARAMETERS`. We recommend this depth reconstruction for lava flows.
Check the flow path and extent when changing the grid resolution.
See [transport-depth reconstruction](../../docs/website/model/numerics.md#transport-depth-reconstruction)
for the available options.

## Source integration

The table lists the **active physical source processes** in ascending **Group** order, complementing the overview above. **Scope** identifies the affected layer or layer pair; **Source** gives the exact input parameter name (and the selected physical model where relevant), without repeating physical coefficients; **Method** is the integration treatment; **Role** briefly explains the physical effect. Different processes may share a group.

| Group | Scope | Source | Method | Role |
| ---: | --- | --- | --- | --- |
| 0 | Flow | `BOTTOM_FISSURAL_SOURCE_FLAG` | `EXPLICIT` | Injects lava mass and sensible heat through the bottom fissure. |
| 1 | Flow | `RHEOLOGY%RHEOLOGY_MODEL='lava'` | `NEWTON` | Temperature-dependent viscous resistance modifies momentum. |
| 2 | Flow | `THERMAL%EMISSIVITY`, `THERMAL%ATM_HEAT_TRANSF_COEFF` | `NEWTON` | Exchanges heat with the atmosphere through radiation and convection. |
| 2 | Flow | `THERMAL%BASAL_CONDUCTION_FLAG` | `NEWTON` | Exchanges heat with the ground or the existing lava deposit outside source cells. |
| 4 | Flow and deposit | `MASS_EXCHANGE%LAVA_DEPOSITION%FLAG`, `MASS_EXCHANGE%LAVA_DEPOSITION%MODEL='TEMPERATURE'` | `EXPLICIT` | Transfers lava mass and lower-column sensible heat to the immobile deposit outside source cells. |

The immobile deposit also undergoes a separate thermal update for heat exchange
with the ground, including when no mobile lava remains. This update is not a
separate registered mobile source group.

## How to run

From the repository root, with the solver built:

```bash
cd EXAMPLES/EXAMPLE_ETNA_LAVA_BIAGIOLI
python3 prepare.py
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE ../../src/IMEX_SfloW2D
```

Preparation extracts the original shared Etna DEM, checking its archive
and raster checksums. It does not excavate the terrain or start the solver.
No separate vertical-profile table is needed. Use `--directory` with
an absolute path to prepare an independent run, and launch the solver
from that directory with its absolute executable path.

## Expected output

The NetCDF file is
`OUTPUT/etna_biagioli/fields/etna_biagioli.nc`.
Open it in ParaView and inspect mobile depth `h`, mean temperature
`T`, deposited thickness `deposit_tot` and mean deposit temperature
`deposit_temperature`. The latter is meaningful only where the
deposit thickness is positive. Compare the injection interval with the
subsequent spreading, immobilization and cooling interval. A mass
budget over the entire domain must also account for boundary outflow.

See [vertical profiles](../../docs/website/model/lava-profiles.md)
and [thermal processes](../../docs/website/model/thermal.md) for the model
assumptions and restrictions.
