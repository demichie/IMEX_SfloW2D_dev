---
title: Gas-particle currents with vertical profiles
summary: Compare uniform and Keim vertical closures in moving columns, smooth spatial flows and wet/dry propagation.
category: Volcanic flows
tags: [vertical profiles, Keim, gas-particle flow, 1D]
---

# Gas-particle currents with vertical profiles

## Overview

These one-dimensional air-particle examples illustrate the effect of
nonuniform vertical velocity and particle concentration on depth-integrated
transport. Choose a uniform profile, full Keim, or a velocity-only Keim
control with uniform concentration. The moving cases use a flat bed
and active quadratic basal resistance. No deposition, entrainment,
erosion or thermal cooling is active.

See [vertical profiles](../../docs/website/model/vertical-profiles.md)
for physical assumptions, configuration and limitations.

## Main parameters

| Quantity | Moving cases |
| --- | --- |
| Initial thickness | 0.6 m (default) |
| Initial geometric mean speed | 20 m/s |
| Temperature | 300 K |
| Mean solid volume fraction | 0.05% |
| Particle diameter | 0.1 mm |
| Particle density | 2000 kg/m³ |
| Quadratic friction coefficient | 0.01 |
| Roughness height | 0.1 m |

The supplied `keim_drag.nml` covers thickness 0.1–1.5 m, speed
10–40 m/s and temperature 280–320 K, with local solid-volume limit
0.02. Below and at 0.1 m profiles are uniform; between 0.1 and 0.2 m
they transition smoothly to full activation. Raw-table domain checks
remain active above 0.1 m.

| Case | Geometry and duration |
| --- | --- |
| `drag` | 50 km flat domain; uniform moving column; 1–8 steps of 0.02 s |
| `spatial` | 400 m flat domain; Gaussian depth increment 0.12 m; 0.32 s |
| `wetdry` | 400 m closed flat domain; compact 90 m moving patch with 10 m cosine shoulders and dry exterior; 0.16 s |
| `inlet` | 50 km, 3-degree slope; initially dry uniform supercritical inlet; 20 s |
| `closed` | 50 km, 3-degree slope; initially wet uniform-profile depth perturbation; 20 s |

The last two cases are uniform references with basal friction disabled.
Initial velocities are geometrical means. Horizontal boundary discharges
prescribe thickness times Favre velocity.

## How to run

Build the solver and standalone generator from the repository root
(see the [installation guide](../../docs/website/getting-started/installation.md)):

```bash
make -j4
make -C src -j4 vertical_profile_generator
cd EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES
```

Generate the full Keim table and prepare the wet/dry example:

```bash
../../src/vertical_profile_generator keim_drag.nml keim.nc
python3 create_example.py keim --case wetdry --cells 1600
../../src/IMEX_SfloW2D
```

For the fully wet spatial example use
`python3 create_example.py keim --case spatial --cells 400`.
For a moving column use
`python3 create_example.py keim --case drag --depth 0.15 --drag-steps 8`.
Use `uniform` instead of `keim` to run a uniform closure without a table.
For the velocity-only control, copy `keim_drag.nml` to a new namelist,
add `uniform_concentration=.true.` inside `&keim_parameters`, generate
`keim_velocity.nc` and select `keim_velocity` in the preparation command.

The preparation script writes the DEM, initial thickness and solver input;
it does not execute the solver. Use separate working directories or
preserve earlier inputs and outputs. The generator and solver refuse
to overwrite existing table/output files.

## Moving gas-mixture patch

The supplied `keim_mixture.nml` covers the same thickness and speed
range, but 400–500 K and two additional gases in the order H2O, CO2.
It selects the temperature/composition-dependent gas viscosity.
The mixture is vertically homogeneous within the gas phase, not
within the gas-particle mixture as a whole.

From the repository root, generate a compatible table and prepare
a closed moving patch with a smooth horizontal perturbation in gas
composition and temperature:

```bash
python3 TESTS/TEST_VERTICAL_PROFILES/run_mixed_keim.py \
    --solver src/IMEX_SfloW2D --generator src/vertical_profile_generator \
    --workdir mixed-example --prepare-only
cd mixed-example/ternary/patch/r1_t1
../../../../src/IMEX_SfloW2D
```

The preparation command generates the reference table and conservative
initial snapshot but does not execute the solver. It uses 1600 cells,
a background gas-phase mass composition of 20% H2O, 18% CO2 and
62% air, and the same closed wet/dry geometry as above. The initial
temperature is 450 K with a compact 10 K perturbation. Additional
gas inventories in the conservative snapshot are bulk constituent
masses, not gas-phase fractions. The ambient-air inventory is the
residual of total mass after subtracting solids and additional gases.
The input catalog, including species order and transport laws, must
match the table.

## Source integration

| Group | Scope | Source | Method | Role |
| --- | --- | --- | --- | --- |
| 1 | Flowing layer | `RHEOLOGY%RHEOLOGY_MODEL='quadratic'` | NEWTON | Basal momentum resistance |

**Group** identifies the Lie source group; **Scope** is the affected
layer; **Source** identifies the constitutive law; **Method** is its
integration treatment; **Role** describes its physical contribution.
Only the moving cases activate this group. The uniform inlet and closed
references have no optional physical source terms active.

## Expected output

The solver writes conservative snapshots, NetCDF physical fields and
metadata under `OUTPUT/bw_<case>_<profile>/`. The wet/dry patch advances
while retaining dry cells beyond its support. In the closed wet/dry
case total mass, solid mass and thermal content are conserved within
numerical tolerance. Geometrical velocity and momentum divided by mass
need not coincide for full Keim. See the
[output guide](../../docs/website/getting-started/netcdf-fields.md).

The examples demonstrate a restricted dilute moving single-layer
closure, not arbitrary stagnant, concentrated, coupled-layer or
strongly nonisothermal flow. The equilibrium vertical closure is not
an exact mechanical-energy balance. No fallback or extrapolation
outside the certified domain is enabled.

## References

Keim and de' Michieli Vitturi (2025),
[doi:10.1029/2024JB029975](https://doi.org/10.1029/2024JB029975).

Bursik, M. I., and Woods, A. W. (1996). The dynamics and thermodynamics of
large ash flows. *Bulletin of Volcanology*, 58, 175–193.
