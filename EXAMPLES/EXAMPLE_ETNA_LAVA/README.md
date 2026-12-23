---
title: "Etna Lava Flow with Two Bottom Fissures"
summary: "One-hour lava-flow simulation on original Etna DEM with temperature-dependent rheology."
category: "Volcanic flows"
tags:
  - "Etna"
  - "lava"
  - "fissures"
  - "thermal rheology"
---

# Etna Lava Flow with Two Bottom Fissures

## Overview

A one-hour lava-flow simulation using two bottom fissural sources and temperature-dependent rheology model 3. Unlike the Etna avalanche example, it uses the original topography rather than excavating an initial volume.

## Main parameters

| Parameter | Value |
| --- | --- |
| Grid | 250 × 150 cells |
| Cell size | 10 m |
| Duration / output cadence | 3600 s / 60 s |
| Liquid density | 2600 kg/m³ |
| Fissure temperature | 1538 K |
| Number of fissures | 2 |
| Rheology | Model 3, temperature-dependent |
| CFL policy | `directional_min` (default) |
| `KT_TRACE_RECONSTRUCTION` | `h_x` |
| Slope correction / curvature | Disabled |

## Reconstruction

The supplied input sets `KT_TRACE_RECONSTRUCTION = 'h_x'` in
`&NUMERIC_PARAMETERS`. We recommend this depth reconstruction for lava flows.
In this example, the eastern branch followed a similar path on the 10, 5 and
2.5 m grids with this setting.
See [transport-depth reconstruction](../../docs/website/model/numerics.md#transport-depth-reconstruction)
for the available options.

## Source integration

The table lists the **active physical source processes** in ascending **Group** order, complementing the Physical processes description above. **Scope** identifies the affected layer or layer pair; **Source** gives the exact input parameter name (and the selected physical model where relevant), without repeating physical coefficients; **Method** is the integration treatment; **Role** briefly explains the physical effect. Different processes may share a group.

| Group | Scope | Source | Method | Role |
| ---: | --- | --- | --- | --- |
| 0 | Flow | `BOTTOM_FISSURAL_SOURCE_FLAG` | `EXPLICIT` | Two bottom fissures inject lava. |
| 1 | Flow | `RHEOLOGY%RHEOLOGY_MODEL='lava'` | `NEWTON` | Temperature-dependent lava rheology modifies momentum. |
| 2 | Flow | `THERMAL%EMISSIVITY` | `NEWTON` | Cools lava through radiative and atmospheric convective heat transfer. |


## How to run

From the repository root, execute the following steps in order.

### 1. Enter the example directory

```bash
cd EXAMPLES/EXAMPLE_ETNA_LAVA
```

### 2. Prepare the terrain and input data

`prepare.py` has no mandatory positional arguments. It extracts
`Etna2014_crop.asc` from `../EXAMPLE_ETNA/DEM/Etna2014_crop.zip`,
checking both archive and raster SHA-256 hashes; only Python's standard
library is required. Unlike the avalanche case, this simulation
uses the **original DEM** and two bottom fissural sources.

**Preparation command:**

```bash
python3 prepare.py
```

**Do not run `create_input_ellipsoid.py`** for this lava example:
that script excavates the initial terrain and changes the simulated
flow volume.

### 3. Run the solver

The command below requests four OpenMP threads and disables dynamic
OpenMP team sizing.

**Solver command:**

```bash
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE ../../src/IMEX_SfloW2D
```

### Optional: prepare an independent clean run

From the repository root, `--directory` specifies the absolute
destination of a separate prepared run. Launch the executable by
absolute path while working in that destination.

```bash
python3 EXAMPLES/EXAMPLE_ETNA_LAVA/prepare.py --directory /absolute/path/to/new-run
```


## Expected output

The solver writes under `OUTPUT/exampleEtna_lava/`: the time-series NetCDF is in `fields/exampleEtna_lava.nc`, ESRI snapshots are in indexed directories under `snapshots/`, terrain exports are in `terrain/`, runout diagnostics are in `diagnostics/`, and the binary checkpoint is in `restart/restart.bin`. Conservative text output is disabled in the supplied input. Open `OUTPUT/exampleEtna_lava/fields/exampleEtna_lava.nc` in ParaView; generated DEM and output files are ignored by Git but not deleted.

## Physical interpretation and checks

The source DEM contains 3000 × 2000 pixels at 1 m resolution, and the computational
grid lies within its extent. Preparation checks archive and raster
SHA-256 values; it does not overwrite differing existing inputs or DEMs.
See [fixture.json](fixture.json) for input and terrain provenance.

The lava front may reach the domain boundary. A full-domain mass balance
therefore includes injected mass and the actual boundary flux. Enable
`CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T` in `RUN_PARAMETERS` for the
cumulative mass and sensible-thermal budget. See
[output files and formats](../../docs/website/getting-started/output-files.md).
Completion of the example is not field calibration.

## Shared DEM archive

The Etna source archive is tracked only under `../EXAMPLE_ETNA/DEM/`.
Use `python prepare.py` to populate the local `DEM/` directory; the
script checks the original checksums and avoids duplicate committed terrain.
