---
title: One-dimensional gas-particle transport with vertical profiles
summary: Compare the uniform and Cerminara transport formulations using an offline NetCDF table.
category: Volcanic flows
tags: [vertical profiles, gas-particle flow, conservation, 1D]
---

# One-dimensional gas-particle transport with vertical profiles

## Overview

This controlled transport comparison is inspired by [EXAMPLE_BW](../EXAMPLE_BW/README.md).
It keeps the 50 km, 3-degree slope and air-particle material properties,
but replaces the dry initial domain and continuous inlet with a completely
wet thickness perturbation and closed west/east boundaries. Basal friction,
settling, entrainment, cooling and injection are disabled; the sensible
thermal-energy equation and gravity remain active. This isolates differences
in conservative conversion, advective fluxes and provisional characteristic
speeds. It is not a reproduction of the original Bursik–Woods simulation.

The initial nonuniform transport configuration is restricted to single-layer,
one-dimensional air-particle flow without active physical sources or additional
gases, stochastic or pore-pressure variables, lateral injection or sea mass
removal. Closed west/east normal discharge is required. The uniform reference
does not require a table. Nonuniform transport is provisional until the
integrated numerical validation passes; it does not validate general source
laws, dry fronts, restarts or two-layer simulations.

## Main parameters

| Quantity | Value |
| --- | --- |
| Domain length | 50 km |
| Slope | 3 degrees |
| Grid | 400 cells by default |
| Initial thickness | 20 m background plus a 20 m Gaussian perturbation |
| Initial mean velocity | 0 m/s |
| Temperature | 300 K |
| Solid volume fraction | 0.0005 (0.05 percent) |
| Particle density and diameter | 2000 kg/m³; 1 mm |
| End time | 20 s |
| Normal boundary discharge | Zero at both ends |

Initial thickness is supplied as an ESRI raster; the solver constructs the
conservative variables from the same primitive initial conditions for both
cases. No externally computed uniform momentum is reused for a profiled state.

## How to run

### 1. Build the solver and table generator

From the repository root, install the Fortran compiler, Autoconf, Automake,
Make, NetCDF-Fortran and LAPACK/BLAS as described in the
[installation guide](../../docs/website/getting-started/installation.md).
Then run:

```bash
autoreconf -fi
./configure --with-netcdf=/usr
make -j4
make -C src -j4 vertical_profile_generator
```

Replace the NetCDF prefix if necessary. The standalone generator is an explicit
target; building the solver alone does not build it.

### 2. Generate the nonuniform table offline

From this example directory:

```bash
../../src/vertical_profile_generator ../EXAMPLE_VERTICAL_PROFILES/cerminara.nml cerminara.nc
ncdump -h cerminara.nc
```

The first argument selects a generator namelist and the second is a new
NetCDF file path. The file is generated once and reused by the simulation.
The generator refuses to overwrite an existing table; remove an obsolete
file explicitly or choose another output name.

This example deliberately reuses the Cerminara configuration already provided
in [EXAMPLE_VERTICAL_PROFILES](../EXAMPLE_VERTICAL_PROFILES/README.md), so its
shape parameters and numerical settings have one reference input. The
`&table` group selects the family, adaptive sampling and scaled moment
interpolation tolerance (0.002). The `&cerminara_parameters` group specifies:

- `h_min=0.001`, `h_max=500` m: thickness domain and the exact uniform
  threshold. The default transition ratio is 2, giving smooth activation
  from 0.001 to 0.002 m.
- `x_min=0`, `x_max=0.75`: integrated solid mass fraction, not solid volume
  fraction. The initial volume fraction of 0.0005 corresponds to a mass
  fraction of approximately 0.46 at 300 K.
- `b_min=0.998`, `b_max=0.9995`: reduced density contrast
  b = 1 - carrier density / equivalent solid density. Here b is about 0.999412.
- `shape_a=0.2374`, `chi=3.6`, `phi=0.0498`, `zeta=1.74`: prescribed
  shape parameters; `max_solid_volume_fraction=0.02` bounds the local
  concentration throughout the column.

The generator selects adaptive nodes with `n_x=0` and `n_b=0`.
Use `ncdump -h` to inspect the domain, physical metadata and validation status.
To customize a table, copy the namelist, choose physically admissible ranges
covering the anticipated evolution, and generate a new file. Axis ranges are
not a guarantee that every flow state is valid. Do not extrapolate or relax
the domain merely to suppress a solver error. See the standalone example and
[common table contract](../../src/vertical_profiles/README.md) for all settings,
including resource limits, quadrature and the other profile families.

### 3. Run the uniform reference

```bash
python3 create_example.py uniform
../../src/IMEX_SfloW2D
```

### 4. Run Cerminara

```bash
python3 create_example.py cerminara
../../src/IMEX_SfloW2D
```

The preparation script writes the same DEM and primitive initialization
for both cases and does not execute the solver or regenerate the table.
Use `--cells N` to change the resolution, consistently for both runs.
The only profile selection is the existing namelist:

```fortran
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_TABLE_FILE='cerminara.nc',
/
```

The uniform reference uses an empty path. Keim is not part of this initial
comparison: the initial wet state has zero velocity, outside its nonuniform
settling/diffusion closure. A Keim comparison requires a separately designed
moving initial state and matching particle/viscosity metadata.

## Expected output and comparison

The runs write separate output trees, `OUTPUT/bw_uniform/` and
`OUTPUT/bw_cerminara/`, with native NetCDF fields and conservative snapshots
at 0, 10 and 20 s. Inspect depth, mean velocity and solid composition along
the slope. Both runs must retain nonnegative constituent inventories and
conserve total mass, solid mass and sensible thermal energy in the closed
domain. Their evolved transport fields need not coincide. The profile-aware
wave speeds are estimates from the frozen-coefficient reduction, not proven
full-system bounds.

The solver refuses to overwrite an existing output tree by default. Keep or
remove the old output explicitly before rerunning a case.

### Automated comparison

From the example directory, choose a new work directory:

```bash
python3 run_validation.py --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator --workdir validation
```

This independently generates a table, prepares both runs, checks output
times, wet-state admissibility, conserved inventories and the initial-state
match, and checks that the unsupported active-friction configuration is
rejected. It retains generator and solver logs and both sets of results.
The conservation threshold is a regression criterion, not a general
accuracy guarantee.

## References

- Bursik, M. I., and Woods, A. W. (1996). The dynamics and thermodynamics of
  large ash flows. *Bulletin of Volcanology*, 58, 175–193.
- [Cerminara, Brosch and Lube](https://arxiv.org/abs/2106.14057).
