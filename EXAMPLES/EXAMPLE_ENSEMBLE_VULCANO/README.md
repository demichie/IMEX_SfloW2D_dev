---
title: "Vulcano Forgia Vecchia Landslide Ensemble"
summary: "Simulate granular landslide runout from Forgia Vecchia, sample uncertain initial thickness and Voellmy friction, and aggregate hazard maps."
category: "Ensemble simulations"
tags:
  - "Vulcano"
  - "Forgia Vecchia"
  - "landslide"
  - "granular flow"
  - "Voellmy"
  - "hazard maps"
  - "sensitivity analysis"
---

# Vulcano Forgia Vecchia Landslide Ensemble

## Overview

This example simulates a landslide originating in the Forgia Vecchia source
area on Vulcano Island. The downslope motion of the mobilized material is
represented as a dense granular flow with Voellmy basal resistance.
The ensemble varies the initial landslide thickness and the two Voellmy
friction coefficients. Post-processing collects final runout and inundated
area, aggregates maximum flow thickness, and maps the fraction of members
exceeding joint thickness and dynamic pressure thresholds.

The depth-averaged model represents the granular material using a solid
phase and interstitial air (`GAS_FLAG=T`, `LIQUID_FLAG=F`). This numerical
representation does not imply a dilute gas-particle current: the scenario
is a gravitational landslide with an initial solid volume fraction of 50%.
The prescribed initial mass is released from rest; failure initiation is
not simulated.

## Main parameters

| Parameter | Value |
| --- | --- |
| Grid | 180 × 320 cells at 5 m (900 × 1,600 m domain) |
| Duration / field output cadence | 300 s / 50 s |
| Runout cadence | 1 s |
| Initial solid volume fraction / particle density | 50% / 2,000 kg/m³ |
| Initial / maximum time step | 0.01 s / 0.2 s |
| CFL number | 0.24 |
| `KT_TRACE_RECONSTRUCTION` | `h_x` |
| Slope correction / curvature | Enabled |
| Sampling design | 64 Sobol base points, 512 Saltelli samples including second-order terms |

The sampling ranges are defined in [CONFIG/parameters.json](CONFIG/parameters.json).

| Sampled parameter | Distribution | Range |
| --- | --- | --- |
| `h0mult`, multiplier for initial thickness | Linear | 0.1–1.0 |
| `mu`, Voellmy friction coefficient | Linear | 0.1–0.3 |
| `xi`, Voellmy turbulent friction coefficient | Logarithmic | 300–500 |

## Source integration

The table lists the active physical sources in execution order. **Group**
identifies the Lie source group, **Scope** the affected material, **Source**
the input setting, **Method** the integration treatment, and **Role** the
physical contribution. Group zero evaluates explicit rates on the
pre-spatial state; positive groups act successively on the candidate state.

| Group | Scope | Source | Method | Role |
| ---: | --- | --- | --- | --- |
| 0 | Flow | `CURVATURE_TERM_FLAG` | `EXPLICIT` | Applies the terrain curvature contribution. |
| 1 | Flow | `RHEOLOGY%RHEOLOGY_MODEL='voellmy'` | `NEWTON` | Applies basal resistance using the sampled coefficients. |

The initial landslide thickness comes from the source-area raster. The solver subtracts
that thickness from the initial terrain through `SUBTRACT_INIT_FLAG=T`.
The flow initially has zero velocity and a temperature of 300 K. Solid
settling, erosion, atmospheric entrainment and atmospheric cooling are not
active. The bed does not evolve after initialization.

## Dependencies

Build the solver with OpenMP and NetCDF Fortran support. The launcher uses
`../../src/IMEX_SfloW2D` relative to the example directory. Set
`IMEX_SOLVER` to an absolute executable path to use a separate build.

Use Python 3 with NumPy, pandas, SciPy, SALib, Matplotlib, seaborn, h5py,
Jinja2 and tabulate. For example, in a Python virtual environment:

```bash
python -m pip install numpy pandas scipy SALib matplotlib seaborn h5py jinja2 tabulate scikit-learn
```

Scikit-learn is optional, but the supplied report configuration enables
clustering when it is installed. `rasterio` is only needed for optional
GeoTIFF inputs. The supplied rasters are ESRI ASCII files. Bash and `unzip`
are required for the commands below; SLURM is optional.

## How to run

Run the following commands from `EXAMPLES/EXAMPLE_ENSEMBLE_VULCANO`.

### 1. Check the shared raster inputs

The three shared input rasters are distributed as ZIP archives:

| Archive | Extracted input |
| --- | --- |
| [DEM/vulcano_sea0.zip](DEM/vulcano_sea0.zip) | `DEM/vulcano_sea0.asc` |
| [SOURCE_AREA/mask_forgia_vecchia.zip](SOURCE_AREA/mask_forgia_vecchia.zip) | `SOURCE_AREA/mask_forgia_vecchia.asc` |
| [OBSERVATIONS/vulcano_hmax_synthetic.zip](OBSERVATIONS/vulcano_hmax_synthetic.zip) | `OBSERVATIONS/vulcano_hmax_synthetic.asc` |

To extract them without running simulations or generating samples:

```bash
./prepareRasters.sh
```

The preprocessing, simulation launcher and report wrapper also call
this script automatically. Existing extracted files are not overwritten.
The archive contents are the original ESRI ASCII rasters, not resampled
or reformatted versions. See [DEM preparation](DEM/README.md) for the
topographic grid and provenance.

- `DEM/vulcano_sea0.asc` is a 0.5 m crop of Vulcano DSM
  2023 covering the computational domain. The crop retains the source
  grid and valid elevations. Its marine NoData cells were set to 0 m
  after checking them against the shoreline from the same survey.
  [Vulcano DSM 2023](https://doi.org/10.13127/vulcano/vuldsm2023) · [Vulcano Coastline DSM 2023](https://doi.org/10.13127/vulcano/vulcoast2023)
- `SOURCE_AREA/mask_forgia_vecchia.asc`
  supplies the reference landslide thickness. Each member multiplies its positive
  values by `h0mult` to produce the initial thickness used by the solver.

### 2. Sample the parameters and generate the members

```bash
./runPreprocessing.sh
```

This writes `CSV/samples.csv`, saves a copy of the sampling configuration in
`CSV/parameters.json`, and creates the member directories under
`ENSEMBLE_RUNS/`. The generator substitutes the sampled values into the
input templates. Members reference the shared DEM and source raster.
Sampling uses a scrambled Sobol sequence without a fixed seed; retain
`CSV/samples.csv` and `CSV/parameters.json` with the runs. Preprocessing
refuses to overwrite an existing design or ensemble directory. To start a
new design, back up the existing results and then use `./cleanEnsemble.sh`
(which asks for confirmation before deleting the generated directories).

### 3. Run the simulations

```bash
./runSimulations.sh 2 4
```

This runs up to two members at a time with four OpenMP threads per member.
The arguments are `JOBS THREADS [START [END]]`. The optional limits select
inclusive sample IDs. For example, `./runSimulations.sh 2 4 0 5` selects
members 0 through 5. The launcher skips members with a `_SUCCESS` marker.
Allow for the total CPU demand (`JOBS × THREADS`) and disk space for the
NetCDF files and raster outputs. If a member fails after creating its
output directory, inspect `launch.log` and `run.log`, then move its old
`OUTPUT/Vulcano_11/` directory out of the way before retrying. The solver
protects existing outputs by default; the launcher does not delete them.

On SLURM, the following command selects the same range and requests eight CPUs
for one task on one node. The supplied batch script uses the site-specific
`SMALL` partition and a 12-hour time limit; adjust these directives to
match your cluster.

```bash
./submit_batch_job.sh 0 5 2 4
```

### 4. Generate the maps and report

```bash
./runPostprocessing.sh 3
./runGenerateReport.sh --lang it
```

The report is available in English (`--lang en`, the default) or Italian
(`--lang it`).

The post-processing options are `1` for scalar results and sensitivity
analysis, `2` for maps, and `3` for both. Both the sensitivity script and
the report require the full Sobol design before computing indices. With the
supplied configuration, this means one finite scalar result for each of the
512 completed members. Responses are ordered by sample ID to match the
sampling sequence. Maps and descriptive summaries can use a partial set
of completed members. A map from a subset gives the frequency among the
members used for that map.

## Points of interest

Edit the `points_of_interest` array in
[CONFIG/maps_to_process.json](CONFIG/maps_to_process.json). Add one object
per point with a distinct `name` and numeric `x` and `y` coordinates in
metres in the model grid's WGS 84 / UTM zone 33N coordinate system
(EPSG:32633). Use a decimal point in JSON. The supplied configuration
contains this entry.

```json
"points_of_interest": [
  {"name": "POI1", "x": 496595.04, "y": 4251263.30}
]
```

To add another point, put a comma after the first object and insert the
new object before the closing bracket. Choose coordinates within the
computational map extent. The report samples the raster cell containing
each point and labels points outside the grid as out of bounds.

After generating the aggregate maps, rerun `./runGenerateReport.sh --lang it`.
The POI section includes a location map when the background DEM is
available, a table of empirical frequencies for the six configured joint
thickness and dynamic pressure thresholds, and a table and empirical
exceedance curve for maximum flow thickness at each point. The thickness
table reports the mean, median, standard deviation, minimum, maximum, and
5th and 95th percentiles across the members with valid values at that point.
The POI results are available for a partial ensemble, including when
Sobol analysis is skipped.

## Bayesian inversion against an observed raster

Edit the existing `bayesian_inversion` object in
[CONFIG/maps_to_process.json](CONFIG/maps_to_process.json) and regenerate
the report. The supplied configuration already selects the synthetic
maximum-thickness observation described below. The following binary
example requires a separate observation file, `OBSERVATIONS/final_extent.asc`,
which is not supplied. The observation path is relative to the example directory or
absolute. **Set `simulated_raster` explicitly** to the desired ASC path
relative to each member directory. For a standard solver snapshot,
`{final_index}` refers to the last entry in that member's output manifest.
The example below selects final flow thickness. Use a different raster path
to compare another quantity, such as final deposited thickness.

```json
{
  "observed_raster": "OBSERVATIONS/final_extent.asc",
  "simulated_raster": "OUTPUT/Vulcano_11/snapshots/{final_index}_t_*/Vulcano_11_{final_index}.asc",
  "mode": "binary",
  "observed_threshold": 0.5,
  "simulated_threshold": 0.01,
  "simulated_nodata": "zero",
  "sensitivity": 0.9,
  "specificity": 0.9,
  "effective_cells": 100
}
```

- **Binary mode.** A cell is active if its value exceeds the corresponding
  threshold. Specify the probability of observing an active cell where the
  model is active (`sensitivity`) and of observing an inactive cell where the
  model is inactive (`specificity`). The report also gives the intersection
  over union (IoU) of the two active areas.
- **Scalar mode.** Set `mode` to `scalar` and provide `sigma`, the assumed
  Gaussian error standard deviation in raster units, in place of
  `sensitivity` and `specificity`. By default all valid observed values,
  including zeros, enter the likelihood and the thresholds only affect IoU.
  Set `apply_thresholds` to `true` to set each raster's values at or below
  its own threshold to zero before computing the likelihood and RMSE.
  Observed NoData cells stay excluded.
- **Grid and masks.** Use the same CRS, origin, resolution and dimensions
  for both rasters. Zero denotes an observed dry cell and observed NoData
  excludes a cell. Use `simulated_nodata: "zero"` only for outputs where
  the solver uses NoData to mark dry cells. The default `"error"` requires
  simulated values everywhere the observation is valid.
- **Spatial dependence.** Set `effective_cells` to reflect the amount of
  independent spatial information in the observation. The pixel
  log likelihood is scaled by the ratio of this value to the number of
  valid observed cells. Choose the thresholds and error settings for
  the observation at hand. The example values are illustrative.

The report shows a hillshade overlay of the observed and highest-likelihood
footprints with solid outlines and transparent fills. The footprints use
their respective thresholds, and the blended colour shows where they overlap.
The report also overlays the observed outline on the simulated field and the
background DEM, if available. A positive field with varying values uses a
logarithmic colour scale. Set `isochrone_times` to a list such as
`[50, 100, 150]` to overlay threshold contours from those saved times of
the same field. The report also shows the observation, the highest-likelihood
member and their difference in separate panels.

With all 512 maps available, the report shows marginal prior and posterior
densities, the 90% credible interval, posterior mean, highest-likelihood
member and sampled MAP. The sampled MAP maximizes likelihood times prior
density among the simulated members in the sampling coordinates. Parameters
sampled on a logarithmic scale use `log10` for the prior and posterior
densities, MAP, plots and numerical summaries. The member scores retain
both the physical and logarithmic values. The sampled MAP is used for
the map overlay. A table reports the weighted mean, standard
deviation, median, P05, P25, P75 and P95 for each parameter, along with
the best-fit and MAP values. The effective sample size indicates how many
members support the weighted estimate. An incomplete ensemble produces the
comparison maps and fit ranking. Member scores and, for a complete design,
parameter statistics are exported to `ENSEMBLE_PLOTS/bayesian_member_scores.csv`
and `ENSEMBLE_PLOTS/bayesian_parameter_summary.csv`.

[Bayesian update with importance sampling](https://pmc.ncbi.nlm.nih.gov/articles/PMC7824286/)

### Try the synthetic maximum-thickness observation

`OBSERVATIONS/vulcano_hmax_synthetic.asc`
uses the same 5 m grid as the template. It was generated from a complete
200 s simulation with `h0mult=0.5`, `mu=0.2` and `xi=400`. The ensemble
members run for 300 s, so the comparison uses maxima accumulated over
different time windows. The synthetic
raster shifts the footprint by about 3 m east and 2 m south, adds a
spatially smooth displacement and perturbs the thickness multiplicatively
with a seeded random field (seed 42, Gaussian smoothing scale 12 m).
Dry cells are represented by zero.

To compare maximum flow thickness, use the configuration below as the
`bayesian_inversion` object. The file `Vulcano_11_max.asc` is written at the
end of the simulation and stores the maximum thickness attained over the
run. The final instantaneous thickness is a different field.

```json
{
  "observed_raster": "OBSERVATIONS/vulcano_hmax_synthetic.asc",
  "simulated_raster": "OUTPUT/Vulcano_11/diagnostics/Vulcano_11_max.asc",
  "mode": "scalar",
  "simulated_threshold": 0.001,
  "observed_threshold": 0.01,
  "apply_thresholds": true,
  "simulated_nodata": "zero",
  "sigma": 0.2,
  "effective_cells": 100
}
```

This example uses 1 mm on the simulated raster and 1 cm on the synthetic
observation. Change either threshold independently or use `mode: "binary"`
with `sensitivity` and `specificity` to compare extents alone. Use the
synthetic raster to test the workflow.

### Compare extent, thickness and both datasets

Set `mode` to `joint` and provide an `extent` and a `thickness` configuration.
The two observation paths in this illustrative configuration are not
included in the example; provide matching observation rasters first.
Each specifies its own observed and simulated raster, spatial error settings
and NoData rule. The extent uses the binary likelihood and thickness uses
the scalar likelihood.

```json
{
  "mode": "joint",
  "extent": {
    "observed_raster": "OBSERVATIONS/final_extent.asc",
    "simulated_raster": "OUTPUT/Vulcano_11/snapshots/{final_index}_t_*/Vulcano_11_{final_index}.asc",
    "observed_threshold": 0.5,
    "simulated_threshold": 0.01,
    "simulated_nodata": "zero",
    "sensitivity": 0.9,
    "specificity": 0.9,
    "effective_cells": 100
  },
  "thickness": {
    "observed_raster": "OBSERVATIONS/final_thickness.asc",
    "simulated_raster": "OUTPUT/Vulcano_11/snapshots/{final_index}_t_*/Vulcano_11_{final_index}.asc",
    "simulated_nodata": "zero",
    "sigma": 0.2,
    "effective_cells": 40
  }
}
```

The example explicitly uses the same simulated field for both comparisons.
Each observed raster must match the grid of its chosen simulated raster.
Use observed NoData for unmeasured cells and zero for confirmed dry cells.
The joint likelihood multiplies the extent and thickness likelihoods under
conditional independence of the errors. If the observed extent comes from
thresholding the same thickness measurements, the joint calculation can
count the same evidence twice.

The report overlays all three posterior curves in each parameter panel.
The shaded 90% interval, mean, best-fit and MAP lines refer to the joint
analysis. The tables and CSV report statistics for each analysis separately.
The two map comparisons use the same joint best-fit and joint MAP members.

## Expected output

| Path | Contents |
| --- | --- |
| `ENSEMBLE_RUNS/ensemble.XXXXX/OUTPUT/Vulcano_11/` | Member NetCDF, ESRI snapshots, runout diagnostics and vulnerability rasters |
| `ENSEMBLE_RUNS/ensemble.XXXXX/output.csv` | Final runout and inundated area for one member |
| `CSV/results.csv`, `CSV/simulation_times.csv` | Aggregated scalar results and member runtimes |
| `ENSEMBLE_MAPS/` | HDF5 stack of maximum thickness maps and probability rasters for the six configured joint thresholds |
| `ENSEMBLE_PLOTS/` | Figures for the available results |
| `REPORT_IT.md` or `REPORT.md` | Report in Italian or English, respectively |

## Physical interpretation and checks

The binary maps use thickness thresholds of 0.1, 0.5 and 1.0 m paired with
dynamic pressures of 1,000 and 10,000 Pa. These empirical frequencies are
conditional on the prescribed landslide scenario and parameter distributions, not
annual probabilities of occurrence. For each pair, the aggregate map
records the fraction of available members whose corresponding raster marks
that cell as exceeding both thresholds.

The original example documents a completed 300 s member on the 5 m grid
and a short two-member test of parallel execution, maps and reporting.
The complete 512-member ensemble has not been validated. In particular,
the synthetic inversion is a workflow demonstration, not calibration
against independent observations of a real event.
