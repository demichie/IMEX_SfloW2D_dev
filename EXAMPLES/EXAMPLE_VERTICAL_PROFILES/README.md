---
title: Generate vertical-profile tables
summary: Build the standalone generator and create uniform and adaptive NetCDF tables for Biagioli, Cerminara and Keim vertical profiles.
category: Standalone tools
tags: [vertical profiles, adaptive sampling, NetCDF]
---

# Generate vertical-profile tables

## Overview

This example illustrates the offline generation of compact NetCDF tables
of vertical-profile moments and boundary values. It includes a uniform
reference and three nonuniform physical closures:

- [Uniform reference](../../src/vertical_profiles/README.md): all normalized
  moments and boundary factors are one.
- [Biagioli et al.](../../src/vertical_profiles/biagioli/README.md):
  parabolic velocity and a basal thermal boundary layer in lava.
- [Cerminara, Brosch and Lube](../../src/vertical_profiles/cerminara/README.md):
  prescribed velocity and solid mass-fraction profiles for dilute
  gas-particle currents.
- [Keim and de' Michieli Vitturi](../../src/vertical_profiles/keim/README.md):
  logarithmic velocity and class-dependent exponential solid volume
  fractions for dilute air-particle currents.

The three nonuniform inputs reproduce configurations used in the
independent adaptive-table validation. They are illustrative physical
domains, not calibrated field configurations or universal validity limits.

This is a standalone generator example, not a flow simulation. No DEM,
initial-condition rasters, Python packages or solver input file are needed.
Cerminara remains suspended pending a compatible resistance closure.
Keim tables use the stress-consistent diffusivity and require matching
quadratic resistance. Runnable restricted Keim simulations are documented in
[EXAMPLE_BW_VERTICAL_PROFILES](../EXAMPLE_BW_VERTICAL_PROFILES/README.md).
The offline configurations below are table-generation examples, not
calibrated flow cases. See [vertical profiles](../../docs/website/model/vertical-profiles.md)
for the supported solver configuration.

## Main parameters

Each configuration starts with the common numerical `&table` group.
The physical ranges, initial axis counts and closure parameters follow
in the selected `&biagioli_parameters`, `&cerminara_parameters` or
`&keim_parameters` group. The Keim input also contains a
`&particles` group after `&keim_parameters`. The uniform input
requires only `&table`. Keep the group order and edit the parameters
within their own group.

| Input | Independent coordinates and ranges |
| --- | --- |
| [uniform.nml](uniform.nml) | None; exact scalar moments |
| [biagioli.nml](biagioli.nml) | Mean temperature: 900–1500 K |
| [cerminara.nml](cerminara.nml) | Integrated total solid mass fraction: 0–0.75; density contrast: 0.998–0.9995 |
| [keim.nml](keim.nml) | Thickness: 0.4–0.6 m; mean speed: 15–20 m/s; mean temperature: 400–500 K |

### Thin-layer thickness range

Every nonuniform input specifies `h_min` and `h_max` in metres.
The former is also the threshold at and below which the future runtime
will use exact uniform profiles. The optional `transition_ratio`
(default 2) sets the upper end of a smoothstep transition at
`h_min*transition_ratio`, which must not exceed `h_max`.
The original profile moments are stored without blending. The same
metadata applies to Biagioli and Cerminara even though their raw
moments are independent of thickness. Their example inputs use 0.001
and 500 m as illustrative bounds, not evidence that every physical
configuration within those bounds is valid. Keim retains the narrow
transition-validation domain and explicitly uses a ratio of 1.1.
Four additional Keim inputs explore wider domains with the same
particle properties and closure parameters; their regression results
must be verified before using the tables.

### Adaptive sampling

The nonuniform examples set `adaptive=.true.` and
`interpolation_tolerance=0.002`. The latter is a dimensionless scaled
moment-error tolerance, not a guaranteed relative error on every
assembled physical quantity. Setting the active axis counts
(`n_h`, `n_ratio`, `n_t`, `n_x`, `n_b`) to zero selects three initial
nodes per active axis. The generator inserts additional coordinates
where the interpolation probes require refinement. The final axes may
be nonuniform. The Keim input also crosses the critical thickness
(approximately 0.4744 m for these parameters), which the generator
inserts as a node.

The default resource limits are 257 nodes per axis, 10,000,000 real
values in the working tensor and 20 refinement passes. They can be
changed using `max_axis_nodes`, `max_table_values` and
`max_refinement_passes`. Reaching a limit without satisfying the
tolerance causes generation to fail; the tolerance is never relaxed
automatically. For a fixed grid, set `adaptive=.false.` and
specify an explicit count of at least two for every active axis.

Keim uses one shared two-dimensional moment table on thickness and
settling ratio q = w_s(T)/U, and one temperature-dependent settling
lookup per class. Set `log_h=.true.` and `log_ratio=.true.` (the latter
is the default) to initialize the positive axes logarithmically.
`n_ratio` sets the initial ratio count; its endpoints are derived from
the speed and temperature limits and particle properties. The adaptive
sampler still interpolates in physical coordinates. The local basal
envelope uses an upper settling-speed ratio and the actual reduced
coordinate cell, rather than a global worst case.

The quadrature settings `panels` (default 32) and
`quadrature_tolerance` (default 1e-8) independently control the
integration of the vertical profiles.

### Physical parameters

**Biagioli.** The soil temperature is 300 K; the fluid and soil thermal
boundary-layer thicknesses are h/2 and 2h, respectively
(`thermal_n=2`, `thermal_m=2`). The fluid and soil conductivities
(`k_fl`, `k_soil`) are 2.0 and 0.83 W/(m K).
Composition and material density are vertically uniform.

**Cerminara.** The prescribed shape coefficients are
`shape_a=0.2374`, `chi=3.6`, `phi=0.0498` and `zeta=1.74`.
The reduced density contrast is b = 1 - rho_c/rho_s*, where rho_c
is the carrier density and rho_s* is the equivalent solid material
density computed from the relative solid mass fractions.
The temperature is uniform along the vertical. The integrated solid
mass fraction is not the local solid mass fraction or volume fraction.

**Keim.** The roughness height `ks` is 0.1 m, the quadratic
friction coefficient `cf` is 0.01, the von Karman constant
`kappa` is 0.4 and the sediment-to-momentum diffusivity ratio
`beta` is 1. Air density uses `pres=101325` Pa and
`sp_gas_const_a=287` J/(kg K). Air viscosity uses the Sutherland
law, with reference dynamic viscosity `muRef_Suth=1.716e-5`
Pa s, reference temperature `Tref_Suth=273.15` K and
`S_mu=110.4` K. Gravity is 9.81 m/s². The particle catalog contains:

| Class | Diameter (m) | Density (kg/m³) | Specific heat (J/(kg K)) |
| --- | ---: | ---: | ---: |
| 1 | 0.0001 | 1500 | 800 |
| 2 | 0.0004 | 2500 | 900 |

The arrays `diam_s`, `rho_s` and `sp_heat_s` must each contain
`n_solid` entries in the same class order. The generator uses the
shared IMEX terminal-settling kernel, not the differing settling
prefactor of the original Keim Python tool.

Both dilute-current examples set `max_solid_volume_fraction=0.02`,
a limit on the local total solid volume fraction, not the integrated
mass fraction. In Keim, the table also stores a shared conservative basal envelope
and per-class upper settling-speed lookups; the coupled composition must satisfy
the domain condition documented in the
[common table contract](../../src/vertical_profiles/README.md).
The coordinate ranges alone do not guarantee admissibility for every
composition.

## How to run

### 1. Build the standalone generator

From the repository root, with a compatible Fortran compiler,
Autoconf, Automake, Make, NetCDF-Fortran and LAPACK/BLAS installed:

```bash
autoreconf -fi
./configure --with-netcdf=/usr FC=gfortran FCFLAGS="-O2"
make -C src -j2 vertical_profile_generator
```

Replace `/usr` with the actual NetCDF installation prefix if needed.
See the [installation guide](../../docs/website/getting-started/installation.md)
for dependency setup. The default solver build does not automatically
build this explicit target. The resulting executable is
`src/vertical_profile_generator`.

### 2. Generate the tables

From the repository root:

```bash
cd EXAMPLES/EXAMPLE_VERTICAL_PROFILES
mkdir -p OUTPUT
../../src/vertical_profile_generator uniform.nml OUTPUT/uniform.nc
../../src/vertical_profile_generator biagioli.nml OUTPUT/biagioli.nc
../../src/vertical_profile_generator cerminara.nml OUTPUT/cerminara.nc
../../src/vertical_profile_generator keim.nml OUTPUT/keim.nc
```

Each invocation requires exactly two arguments: the input namelist
and a new NetCDF output path. The output directory must already
exist. The generator refuses to overwrite an existing table; choose
a different output name for another parameter set or explicitly
remove the obsolete file before regenerating it.

### 3. Inspect the result

With the NetCDF command-line utility `ncdump` installed, run from
the example directory:

```bash
ncdump -h OUTPUT/keim.nc
ncdump -v thickness,settling_ratio,temperature OUTPUT/keim.nc
```

The first command shows the schema, axes, datasets, physical
parameters and validation metadata. The second prints the actual
adaptively selected coordinates. Other examples have different
axes, or no axes in the uniform case.

### Extended Keim coverage

Run the following separately from the example directory:

```bash
../../src/vertical_profile_generator keim_wide_depth.nml OUTPUT/keim_wide_depth.nc
../../src/vertical_profile_generator keim_wide_speed.nml OUTPUT/keim_wide_speed.nc
../../src/vertical_profile_generator keim_wide_stratification.nml OUTPUT/keim_wide_stratification.nc
../../src/vertical_profile_generator keim_full_range.nml OUTPUT/keim_full_range.nc
```

| Input | Thickness (m) | Mean speed (m/s) | Mean temperature (K) |
| --- | --- | --- | --- |
| [keim_wide_depth.nml](keim_wide_depth.nml) | 0.001–500 | 100–110 | 400–500 |
| [keim_wide_speed.nml](keim_wide_speed.nml) | 0.01–0.02 | 0.001–300 | 400–500 |
| [keim_wide_stratification.nml](keim_wide_stratification.nml) | 100–500 | 0.001–0.002 | 250–1500 |
| [keim_full_range.nml](keim_full_range.nml) | 0.001–500 | 0.001–300 | 250–1500 |

The first three configurations isolate coverage of wide coordinate ranges;
the last requests all combinations in a single reduced table. In particular,
h_min = 100 m in the stratification test defines the lower sampling
endpoint and is not a recommended uniform-profile threshold for simulations.
The wide inputs use logarithmic thickness and ratio axes and retain
the tolerance of 0.002. They specify larger axis limits, and the full
range also allows up to 24 refinement passes. Resource-limit failures
do not relax accuracy. The independent regression reads these same
inputs and checks the generated tables at physical off-grid states.
The full-range configuration is a numerical coverage experiment;
verify its regression evidence before relying on its results.

## Expected output

The requested NetCDF files are written in `OUTPUT/`. The generator prints
the refinement history (if refinement is needed), the maximum scaled
midpoint error and the path of the completed reference table.

The following sizes and axis counts are indicative results from the
validated adaptive configurations; exact last digits may vary with
the build and platform.

| Table | Expected axes | Approximate size |
| --- | --- | ---: |
| uniform.nc | Scalars | 1.0 kB |
| biagioli.nc | 3 temperature nodes | 1.9 kB |
| cerminara.nc | 22 mass-fraction × 3 density-contrast nodes | 4.4 kB |
| keim.nc | Shared thickness × settling-ratio moments; temperature lookups | Depends on refinement and basal envelope |

A successful file has `validation_status="reference_sampled"`,
`schema="imex_vertical_volume_moments"` and
`max_scaled_midpoint_error` no greater than the requested
`interpolation_tolerance`. Failed generation may leave an incomplete
NetCDF file, which must not be used. The sampled status does not
certify continuous-domain accuracy or compatibility with a particular
simulation. Independent off-grid regressions complement the generator's
own interpolation probes.

Generated tables are not tracked in the repository. For the meaning
of the stored normalized moments, aliases and boundary factors, see
the [generator and NetCDF contract](../../src/vertical_profiles/README.md).
