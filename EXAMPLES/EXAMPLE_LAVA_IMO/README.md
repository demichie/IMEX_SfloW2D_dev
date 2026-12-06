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
| CFL policy | `directional_min` (default) |
| `KT_TRACE_RECONSTRUCTION` | `h_x` |
| Slope correction / curvature | Disabled |

## Source integration

| Group | Scope | Source | Method | Role |
| ---: | --- | --- | --- | --- |
| 0 | Flow | `BOTTOM_FISSURAL_SOURCE_FLAG` | `EXPLICIT` | Injects lava through two bottom fissures. |
| 1 | Flow | `RHEOLOGY%RHEOLOGY_MODEL='lava'` | `ANALYTIC` | Applies temperature-dependent rheology to momentum. |
| 2 | Flow | `THERMAL%EMISSIVITY`, `THERMAL%ATM_HEAT_TRANSF_COEFF` | `NEWTON` | Cools the lava through radiation and atmospheric convection. |
| 4 | Flow and deposit | `MASS_EXCHANGE%LAVA_DEPOSITION%MODEL='TEMPERATURE'` | `EXPLICIT` | Transfers cooling lava to an immobile deposit outside the source cells. |

Deposition starts below 1400 K and reaches its maximum rate of 1 mm/s
at 1200 K. The deposited thickness raises the bed elevation during the run.

## How to run

From the repository root, enter the example directory, extract the DEM
and launch the compiled solver.

```bash
cd EXAMPLES/EXAMPLE_LAVA_IMO
unzip -n DEM/DEM.zip -d DEM
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE ../../src/IMEX_SfloW2D
```

The supplied input enables OpenMP. The command above requests four threads.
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
source DEM. The two fissures retain the coordinates and source settings
of the original example.
