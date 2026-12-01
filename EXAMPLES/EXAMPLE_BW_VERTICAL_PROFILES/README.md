---
title: One-dimensional gas-particle transport with vertical profiles
summary: Compare the uniform and Cerminara transport formulations using an offline NetCDF table.
category: Volcanic flows
tags: [vertical profiles, gas-particle flow, conservation, 1D]
---

# One-dimensional gas-particle transport with vertical profiles

## Overview

Inspired by [EXAMPLE_BW](../EXAMPLE_BW/README.md), this transport
comparison keeps the 50 km, 3-degree slope and air-particle materials.
Basal friction, settling, entrainment, cooling and injection sources
are disabled; gravity and sensible thermal-energy transport remain active.

The default `inlet` case starts dry and prescribes a continuous
supercritical inlet at the west boundary and an open east boundary.
The complementary `closed` case starts wet and at rest with a thickness
perturbation, and checks conservation without boundary fluxes.

The nonuniform configuration is currently restricted to single-layer,
one-dimensional air-particle transport without active physical source
laws, additional gases, stochastic or pore-pressure variables,
lateral injection or sea mass removal. These comparisons do not establish
general source-law, restart or two-layer validation.

## Main parameters

| Quantity | Value |
| --- | --- |
| Domain length and slope | 50 km, 3 degrees |
| Grid | 400 cells by default |
| End time | 20 s |
| Particle density and diameter | 2000 kg/m³; 1 mm |
| Inlet initial depth | Zero throughout the domain |
| West inlet depth | 100 m |
| West HU discharge | 10000 m²/s (100 m/s Favre velocity) |
| West inlet solid mass fraction | 0.2 |
| West inlet temperature | 300 K |
| East outlet | Zero-gradient, outward-only normal discharge |
| Closed initial depth | 20 m + 20 m Gaussian perturbation |
| Closed initial temperature and solids | 300 K, volume fraction 0.0005 |

HU_BCW is thickness times the mass-weighted velocity, i.e.
`h*Q_x/M`, not thickness times geometrical mean velocity for a
nonuniform profile. With the prescribed thickness, mass fraction
and temperature, both closures have the same bulk density and
therefore the same total inlet mass flux. Their solid and sensible
energy fluxes may differ. The solver converts the prescribed
Favre velocity into the geometrical primitive velocity.
The boundary namelist is unchanged. In the closed case the initial
thickness raster and primitive initialization are identical for both
closures.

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
  fraction. The inlet solid mass fraction is 0.2; the closed initial
  volume fraction of 0.0005 corresponds to approximately 0.46 at 300 K.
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

The default case is `inlet`. To run the complementary closed-domain
regression, use `python3 create_example.py uniform --case closed` or
`python3 create_example.py cerminara --case closed`, then run the solver.
The script does not execute the solver or regenerate the table.
Use `--cells N` to change the resolution, consistently for both runs.
The only profile selection is the existing namelist:

```fortran
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_TABLE_FILE='cerminara.nc',
/
```

The uniform reference uses an empty path. Keim is not part of this initial
comparison: its speed-dependent settling/diffusion closure needs a separately
validated moving wet/dry domain and matching particle/viscosity metadata.

## Expected output and comparison

The runs write separate output trees, `OUTPUT/bw_inlet_uniform/`,
`OUTPUT/bw_inlet_cerminara/`, `OUTPUT/bw_closed_uniform/` and
`OUTPUT/bw_closed_cerminara/`, with native NetCDF fields and conservative
snapshots at 0, 10 and 20 s. Inspect depth, geometrical mean velocity
and solid composition along the slope. In the inlet case, compare front
position (for example at a 1 cm depth threshold), mass and constituent
inventories against the corresponding inlet fluxes. The closed case
checks conservation of all three inventories with no boundary transport.
The profile-aware wave speeds are frozen-coefficient estimates, not proven
full-system bounds.

The solver refuses to overwrite an existing output tree by default. Keep or
remove the old output explicitly before rerunning a case.

### Automated comparison

With Python, NumPy and SciPy installed, choose a new work directory:

```bash
python3 run_validation.py --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator --workdir validation
```

This generates one table, runs both closures in both scenarios and checks
output times, state admissibility, closed conservation, the dry initial state,
front advance, equal total inlet mass and each closure's independently
assembled mass, solid and energy budgets before the front reaches the outlet.
It also checks that the unsupported active-friction configuration is rejected.
Generator and solver logs and all four results are retained.
The conservation threshold is a regression criterion, not a general
accuracy guarantee.

## References

- Bursik, M. I., and Woods, A. W. (1996). The dynamics and thermodynamics of
  large ash flows. *Bulletin of Volcanology*, 58, 175–193.
- [Cerminara, Brosch and Lube](https://arxiv.org/abs/2106.14057).
