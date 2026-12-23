---
title: "Reykjanes Lava Flow with Two Bottom Fissures"
summary: "Lava-flow simulation on a Reykjanes DEM with two bottom fissures and temperature-dependent rheology."
category: "Volcanic flows"
tags:
  - "Reykjanes"
  - "Iceland"
  - "lava"
  - "fissures"
  - "thermal rheology"
---

# Reykjanes Lava Flow with Two Bottom Fissures

## Overview

Two bottom fissures feed a single-layer lava flow over a Reykjanes DEM.
The simulation starts from a dry domain. The fissures supply lava at a
constant rate because the active interval equals the period in the
supplied input.

## Main parameters

| Parameter | Value |
| --- | --- |
| Grid | 600 × 600 cells |
| Cell size | 10 m |
| Duration / output cadence | 18,120 s / 600 s |
| Lava density | 2600 kg/m³ |
| Fissure temperature | 1538 K |
| Fissures | 2, each 10 m wide |
| Fissure input speed | 0.0084 m/s (both fissures) |
| Specific heat | 1150 J/(kg K) |
| Emissivity / exposed area fraction | 0.80 / 0.50 |
| Atmospheric heat-transfer coefficient | 70 W/(m² K) |
| Initial / maximum time step | 0.01 s / 10 s |
| CFL number | 0.24 |
| CFL policy | `directional_min` (default) |
| `KT_TRACE_RECONSTRUCTION` | `h_x` |
| Slope correction / curvature | Disabled |

## Reconstruction

The supplied input sets `KT_TRACE_RECONSTRUCTION = 'h_x'` in
`&NUMERIC_PARAMETERS`. We recommend this depth reconstruction for lava flows.
Check the flow path and extent when changing the grid resolution.
See [transport-depth reconstruction](../../docs/website/model/numerics.md#transport-depth-reconstruction)
for the available options.

## Source integration

The table lists the active physical sources in execution order. **Group**
identifies the Lie source group, **Scope** the affected material, **Source**
the input setting, **Method** the integration treatment, and **Role** the
physical contribution. Group zero evaluates explicit rates on the
pre-spatial state; positive groups act successively on the candidate state.

| Group | Scope | Source | Method | Role |
| ---: | --- | --- | --- | --- |
| 0 | Flow | `BOTTOM_FISSURAL_SOURCE_FLAG` | `EXPLICIT` | Injects lava through two bottom fissures. |
| 1 | Flow | `RHEOLOGY%RHEOLOGY_MODEL='lava'` | `ANALYTIC` | Applies temperature-dependent rheology to momentum. |
| 2 | Flow | `THERMAL%EMISSIVITY`, `THERMAL%ATM_HEAT_TRANSF_COEFF` | `NEWTON` | Cools the lava through radiation and atmospheric convection. |
| 4 | Flow and deposit | `MASS_EXCHANGE%LAVA_DEPOSITION%MODEL='TEMPERATURE'` | `EXPLICIT` | Transfers cooling lava to an immobile deposit outside the source cells. |

The flow uses the default uniform vertical closure, not the analytic
Biagioli profile. The atmospheric cooling law is independent of the basal
resistance. Deposition starts below 1400 K and reaches its maximum rate
of 1 mm/s at 1200 K, subject to the available mobile thickness. The
solver raises the bed elevation as lava is immobilized. No explicit
mobile basal conduction is selected. See the [lava model](../../docs/website/model/lava.md)
and [thermal processes](../../docs/website/model/thermal.md) for the
constitutive assumptions.

## How to run

From the repository root, enter the example directory, extract the DEM
and launch the compiled solver.

```bash
cd EXAMPLES/EXAMPLE_LAVA_IMO
unzip -n DEM/DEM.zip -d DEM
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE ../../src/IMEX_SfloW2D
```

The supplied input enables OpenMP. The command above requests four threads.
Build the executable from the repository root before running this example.
The solver protects an existing `OUTPUT/example_lava/` directory; move it
elsewhere before repeating a fresh run.
See [DEM details](DEM/README.md) for the source raster and its grid.

## Expected output

The solver writes under `OUTPUT/example_lava/`.

- `fields/example_lava.nc` contains the time series, including deposit thickness (`deposit_tot`), and can be opened in ParaView.
- `restart/restart.bin` contains the binary checkpoint.
- `metadata/` contains the input backup and output manifest.

Runout and mass-center diagnostics, ESRI snapshots, and conservative text
output are disabled in the supplied input. See [output files and formats](../../docs/website/getting-started/output-files.md).

## Physical interpretation and checks

The 6 km × 6 km computational domain lies within the extent of the 20 m
source DEM. The 10 m computational grid is finer than the terrain data;
it does not add independent topographic information. Coordinates use
ISN93. The two fissures retain the coordinates and source settings of the
original example. The input describes an illustrative lava-flow simulation;
no calibration or agreement with an observed inundation footprint is
claimed.
