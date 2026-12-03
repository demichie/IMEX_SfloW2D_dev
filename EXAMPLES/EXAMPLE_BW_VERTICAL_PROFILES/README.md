---
title: One-dimensional gas-particle transport reference
summary: Uniform dry-inlet and closed-domain transport references for vertical-profile development.
category: Volcanic flows
tags: [vertical profiles, gas-particle flow, conservation, 1D]
---

# One-dimensional gas-particle transport reference

The example keeps the 50 km, 3-degree slope and air-particle materials of
[EXAMPLE_BW](../EXAMPLE_BW/README.md). The uniform reference disables basal
friction, settling, entrainment, cooling and injection sources.

Cerminara simulation activation remains suspended pending a compatible
resistance closure. A restricted Keim moving-column test enables only active
quadratic resistance in a positive Newton source group, with slope correction
disabled and a matching friction coefficient. The tests below are acceptance
tests, not evidence that general Keim propagation is valid. See the
[vertical-profile roadmap](../../docs/VERTICAL_PROFILES_ROADMAP.md).

The default inlet case starts dry, prescribes a supercritical west inlet
(thickness 100 m, Favre velocity 100 m/s, solid mass fraction 0.2, temperature
300 K) and has an open east boundary. The closed case starts wet and at rest
with a Gaussian thickness perturbation. Both run to 20 s with output at
0, 10 and 20 s, using 400 cells by default.

## Run the uniform reference

Build IMEX-SfloW2D as described in the
[installation guide](../../docs/website/getting-started/installation.md).
From this example directory:

```bash
python3 create_example.py uniform --cells 400
../../src/IMEX_SfloW2D
```

For the closed-domain case use `python3 create_example.py uniform --case closed`.
The script prepares inputs but does not execute the solver. Outputs are under
`OUTPUT/bw_inlet_uniform/` and `OUTPUT/bw_closed_uniform/`. The solver refuses
to overwrite an existing output tree by default.

## Moving-column quadratic resistance test

The drag case uses a flat bed, initially uniform geometrical depth and
speed 20 m/s, 300 K, 0.05% solid volume fraction, particle diameter 0.1 mm,
and quadratic friction coefficient 0.01. By default it takes one 0.02 s step.
Select `--drag-steps 8` for the 0.16 s trajectory with output after every step.
Generate the example Keim table and prepare the input:

```bash
../../src/vertical_profile_generator keim_drag.nml keim.nc
python3 create_example.py keim --case drag --depth 0.6 --drag-steps 8
../../src/IMEX_SfloW2D
```

Use a separate working directory and `uniform --case drag` for the
uniform comparison; keep the same physical primitives and friction.
The prescribed inlet discharge is Favre, while the initial velocity is
geometric. Interior cells far from the boundary isolate the source update.
Use depths 0.05, 0.15 and 0.6 m to exercise the exact uniform, smooth
transition and full Keim branches. The drag remains active in all three.
The table covers a limited moving, dilute domain; wet states at rest above
h_min and arbitrary dry-front propagation remain outside this acceptance
scope. No extrapolation or uniform fallback is enabled.

## Spatial comparison on an initially wet domain

The `spatial` case uses a 400 m flat domain, 400 cells, an initial
0.6 m depth plus a 0.12 m Gaussian perturbation of width 15 m, and the
same initial geometric velocity, mean composition, temperature and
quadratic resistance as the drag case. It runs to 0.32 s with maximum
time step 0.005 s and output every 0.04 s. The three configurations
differ only in their vertical closure: uniform, Keim velocity with
uniform concentration, and complete Keim. The one-row DEM exercises the
1 m grid-spacing initialization; a separate negative test rejects a
multi-row raster whose upper extent is insufficient.

The prescribed inlet Favre discharge is identical for the three cases;
it does not prescribe identical geometric speed when density is
stratified. The short comparison focuses on cells in the central half
of the domain, away from boundary disturbances. All three are initially
wet. General wet/dry propagation remains outside the verified scope.

After rebuilding the generator, run from this directory:

```bash
python3 run_spatial_comparison.py \
    --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator \
    --workdir spatial_comparison
```

The script generates both Keim tables using the same sample axes,
prepares and runs the three cases, verifies admissible conservative
states and a nontrivial spatial evolution, and writes per-cell
`kinetic_fields.csv` and a combined `comparison.csv`. The latter
reports central-window inventories and differences from the uniform
reference. The per-cell file includes the reconstructed kinetic energy
and its horizontal advective flux using the third velocity moment.
These are physical reconstructed fields, not the numerical face fluxes.
No closed mechanical-energy budget is asserted: pressure work, the
potential-energy equation, boundary fluxes and time/spatial
discretization contributions are not yet separated.

## Automated regression

Build the standalone generator as well:

```bash
make -C ../../src -j4 vertical_profile_generator
python3 run_validation.py --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator --workdir validation
```

The regression checks uniform closed-domain conservation, dry-front advance,
mass, solid and sensible-energy inlet budgets, and rejection of Cerminara
simulation inputs with and without quadratic resistance. The Keim tests
compare eight consecutive central-cell Newton steps at each of the three
depths, against independent roots of the conservative backward-Euler
equation. Each step retains the previous single-step momentum tolerance;
the accumulated trajectory is checked separately. Mass, solid mass and
sensible thermal content must remain unchanged in the central cells.
Incompatible source settings must be rejected.

Each drag case writes `drag_energy_budget.csv` in its working directory
during automated validation. It reports reconstructed geometric and Favre
speed, C_M, momentum, the local backward-Euler residual and kinetic energy
from the second velocity moment, including the existing thin-layer blend.
The independent reference expands products of the blended velocity and
density fields: first moments contain the square of the activation weight,
while second moments also contain cubic terms. It must not linearly blend
the already integrated momentum and kinetic energy.
For the full Keim branch it also reports cumulative shear transfer
integrated over the observed momentum path, and the difference from the
reconstructed kinetic-energy loss. This is a closure diagnostic, not a
conservation acceptance target. No resolved shear transfer is assigned to
uniform or blended profiles. Pressure, gravity and spatial kinetic-energy
flux terms are absent from this homogeneous interior test; it is not a
general mechanical-energy balance. The original solver fields and
conservative snapshots are unchanged.
The Cerminara table
and inputs are prepared only as rejection fixtures; isolated moment and spatial
kernel verification remains in the dedicated test suites. See the
[standalone generator example](../EXAMPLE_VERTICAL_PROFILES/README.md) for
offline table generation.

## Offline Keim energy study

Run the manual **Keim energy study** workflow, or install NumPy, SciPy and
Matplotlib and execute from this directory:

```bash
python3 run_keim_energy_study.py --output keim-energy
````

No compiled solver or NetCDF table is needed. The 900 raw-profile states
cover five depths, three speeds, five diameters, four mean solid volume
fractions and three temperatures. The study uses one particle class with
material density 2000 kg/m³, Sutherland air viscosity, ks=0.1 m and cf=0.01.
It reports exact-reference basal admissibility, density-weighted moments,
local momentum tangent, shear energy, kinetic loss and prescribed shear
transfer, and a separate vertical potential-energy rate. It checks
quadrature refinement and centered derivatives; a nonzero kinetic residual
is not a failure. No simulation-domain certification is implied. Output
includes samples.csv, summary.csv, metadata.json, energy_indicators.png and
excluded.csv when applicable. Use a fresh output directory for each run.


## Homogeneous Keim column energy validation

Run the manual **Keim column energy validation** workflow, or build the
solver and generator and execute:

```bash
python3 run_keim_column_study.py --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator --workdir keim-columns
```

The five states selected from the offline study represent the reference,
strong stratification, negative kinetic closure residual, a thick current
with fine particles, and significant vertical potential-energy change.
Each experiment uses a prescribed initial-state inlet (Favre discharge)
and an outflow boundary, with the homogeneous reference applied only to
the central five cells. The carrier has constant air viscosity equal to
the Sutherland viscosity at its fixed
temperature. The same viscosity and material parameters are used by the
generator and solver.

Preflight restricts the common duration to the connected interval with
positive momentum tangents and raw and tabulated basal concentrations
below 95% of the 2% limit. It includes the table envelope breakpoints.
A state without a safe initial interval is explicitly excluded, not
clipped or extrapolated. The target duration is one friction time
h/(cf U0), shortened where necessary; the four resolutions are 50, 100,
200 and 400 steps over that common duration. The requested horizon is
rounded down by at most 2e-12 relatively to a common binary-exact grid;
all four resolutions reach it by exact double-precision additions. The
requested duration and the adjustment are recorded in cases.csv. The
homogeneous domain uses
40 cells, a 50 km length and no spatial perturbation.

The four trajectory levels are direct-profile continuous, table continuous,
independent backward Euler with the same table, and the actual solver.
At fixed h and temperature, tabulated momentum is piecewise affine in
geometric speed; this property is checked and the continuous momentum
time and shear-work integrals are evaluated by interval. The raw stratified
reference integrates the independent analytic momentum tangent. The solver
checks every accepted step using `IMEX_TIMESTEP_DIAGNOSTICS=all`, initial
primitives, conservative inventories,
central spatial homogeneity and the existing per-step momentum residual tolerance.
The outer cells are not assumed homogeneous: the inlet retains its initial
state while the interior slows. Full-domain inventory deviations are saved
in inventory_diagnostics.csv, including when a central check fails.
Time-refinement errors and observed orders are reported separately from
the physical kinetic closure residual.

The reports directory contains cases.csv, trajectories.csv, convergence.csv,
metadata.json and per-case figures. Vertical potential energy and local
basal concentration are raw-profile reconstructions at each reported speed,
not prognostic or tabulated vertical energy fields. No shear transfer is
assigned to the uniform profile. This is a fixed-inventory kinetic study,
not a complete multicomponent mechanical-energy budget or certification of
general spatial or wet/dry propagation. The Action also retains table files,
input files and logs for inspection. Use a new work directory for each run.

## Smooth spatial energy reference

Run **Keim spatial energy reference** to verify the continuous flat-bed,
isothermal energy identity against direct chain-rule differentiation,
including constituent transport, variable moments and bulk pressure work.
The workflow generates the existing comparison tables and writes
reference_checks.csv for raw and tabulated profiles. It is an offline
reference check, not a spatial solver convergence test. See the vertical
profiles roadmap for the formula and limitations.

## S1 spatial energy convergence campaign

Run **Keim spatial energy validation** for the three vertical closures on
the established Gaussian depth perturbation, four coupled space/time grids
and two additional time refinements at 800 cells. Six independent workflow
jobs produce 18 trajectories. The summary job combines the regional energy
budgets, local residual norms and successive nested-grid differences.
Use the tabulated balance to assess numerical consistency, including
postprocessing error; raw moments evaluated at the same primitives are a
separate closure sensitivity. See the roadmap for the diagnostic definition.

## S2 and S3 primitive perturbations

The manual **Keim velocity and concentration validation** workflow extends
S1 to a Gaussian geometric velocity increment of 2 m/s (S2) and a solid
volume fraction increment of 0.0001 (S3), with the same 15 m width and
background. Generate the canonical conservative initial snapshot from
common physical primitives using each family's momentum map; no solver
pre-run or new input format is required. Check the reconstructed initial
state before analyzing trajectories. S2 and S3 each use the six S1 grids.
At 800 cells and 512 steps, use 129 snapshots for S1, S2 and S3; compare
16/32/64/128 output intervals on the same trajectory. Primary convergence
metrics still use 33 snapshots on every grid. The new workflow produces
39 trajectories in 13 independent jobs, with one combined summary.
Wet/dry validation is a subsequent phase; the S1/S2/S3 trajectory study
remains restricted to fully wet isothermal full-profile states.

## W1 and W2 thin-layer activation

The manual **Keim thin layer validation** workflow extends the smooth
energy reference to the actual blended local profiles. Compare direct
quadrature and table moments, including constituent fluxes and vertical
endpoints, across both thickness thresholds after repeating the 90 established
full-profile reference checks. Check one-sided derivatives
of normalized quantities; at the upper threshold distinguish any raw
interpolation slope jump from activation-induced changes. Below and at
h_min the uniform bypass must not access the speed table.

Run seven fixed depths (0.05, 0.10, 0.125, 0.15, 0.175, 0.20 and 0.25 m),
three closures and three time resolutions (50/100/200 steps) over half a
friction time, using the established spatial physical fixture. Compare
continuous raw/table paths, backward Euler and the solver using the
existing homogeneous-column checks. Do not assign a prescribed shear
transfer to partially activated or uniform profiles. Vertical potential
is not evaluated in W2. W3 spatial threshold crossings and W4 wet/dry
fronts remain separate validation phases.

## Representative wet/dry propagation

Prepare a compact moving Keim patch on a flat 400 m domain, with a
0.6 m plateau, cosine-tapered 10 m shoulders and initially dry exterior.
The closed boundaries are far from the patch. Use 1600 cells, 20 m/s,
300 K, 0.05% solid volume fraction and the same quadratic resistance and
Keim table as the moving-column case. Run to 0.16 s.

```bash
../../src/vertical_profile_generator keim_drag.nml keim.nc
python3 create_example.py keim --case wetdry --cells 1600
../../src/IMEX_SfloW2D
```

The existing solver integration workflow runs this case through
`run_validation.py`. Use `--wetdry-only` for the focused check. It
requires completed outputs, positive admissible wet states, exact dry
inventories, closed-domain total mass/thermal content/solid mass budgets,
front advance, crossings of both activation thresholds and finite
positive CFL-compatible accepted steps. No smooth energy identity is
applied at the front. General wet/dry conditions outside the table domain
are not certified by this single case.

## Reference

Bursik, M. I., and Woods, A. W. (1996). The dynamics and thermodynamics of
large ash flows. *Bulletin of Volcanology*, 58, 175–193.
