---
title: Lava with vertical profiles and thermal deposit evolution
summary: Spread a hot lava release on a slope with analytic Biagioli profiles, atmospheric and basal heat transfer, deposition and continuing cooling of the immobile lava.
category: Volcanic flows
tags: [lava, vertical profiles, Biagioli, heat transfer, deposition, 1D]
---

# Lava with vertical profiles and thermal deposit evolution

## Overview

A finite release of hot lava spreads down a 5% slope, loses heat to the
atmosphere and ground, and progressively immobilizes. The resulting
deposit exchanges heat with the mobile lava where both are present and
continues cooling toward the ground temperature after the flow disappears.
This example uses the analytic Biagioli velocity and temperature profiles,
without an offline NetCDF moment table. It represents a synthetic release,
not a calibrated eruption; immobilization does not model latent heat or
crystallization.

See [vertical profiles](../../docs/website/model/vertical-profiles.md)
and [thermal processes](../../docs/website/model/thermal.md).

## Main parameters

| Quantity | Value |
| --- | --- |
| Domain length / slope | 600 m / 5% |
| Default cell size | 2 m (300 cells, one computational row) |
| Initial release | Cosine-squared thickness, 0.6 m maximum, centered at 100 m, half-width 30 m |
| Initial velocity / temperature | 0 m/s / 1200 K |
| Initial volume per unit transverse width | 18 m2 |
| Lava density / specific heat | 2600 kg/m3 / 1150 J/(kg K) |
| Lava / ground conductivity | 2 / 0.83 W/(m K) |
| Ground / atmospheric temperature | 300 K |
| Kinematic viscosity / yield stress | 0.2 m2/s / 0 Pa |
| Convective coefficient / emissivity | 10 W/(m2 K) / 0 |
| Thermal ratios n and m | 2 and 2 |
| Deposition rate | 0.003 m/s, limited by available mobile mass |
| Profile activation | Uniform at and below 0.1 m; full at and above 0.2 m |
| Maximum supported depth | 5 m |
| Duration / output interval | 240 s / 10 s |

The closed domain has no injection or material outflow. The bed elevation
is fixed, but deposit thickness and thermal content evolve. Viscous
resistance is analytic; atmospheric and basal sources share a Newton
group, followed by explicit immobilization. The deposit-to-ground
update uses the accepted energy transfers and is independent of
mobile wetness.

## Prepare and run

From the repository root, with the solver already built:

```sh
python3 EXAMPLES/EXAMPLE_BIAGIOLI_LAVA/create_example.py --directory biagioli-lava
(cd biagioli-lava && OMP_NUM_THREADS=1 ../src/IMEX_SfloW2D)
```

Preparation only writes the namelist, a one-row DEM and a conservative
initial snapshot with exact cell-average thicknesses. It never runs the
solver and refuses to overwrite an existing case directory. Inspect
`biagioli-lava/IMEX_SfloW2D.inp` before launching. The optional `--dx`
accepts 4, 2 or 1 m; use a different directory for each run.

The essential profile selection is:

```fortran
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_MODEL='biagioli',
 PROFILE_H_MIN=0.1,
 PROFILE_H_MAX=5.0,
 PROFILE_TRANSITION_RATIO=2.0,
/
```

The generated input contains the full thermal and substrate namelists,
the active lava rheology and explicit lava-deposition configuration.

## Visualize the results

The NetCDF file is
`biagioli-lava/OUTPUT/biagioli_s1/fields/biagioli_s1.nc`.
Open it in a NetCDF viewer or use the following Python commands
(requires NumPy, netCDF4 and Matplotlib, separately from preparation).
The exported one-row domain has two identical visualization rows;
use only the first for a longitudinal section.

```python
import numpy as np
from netCDF4 import Dataset
import matplotlib.pyplot as plt

path = "biagioli-lava/OUTPUT/biagioli_s1/fields/biagioli_s1.nc"
with Dataset(path) as nc:
    x = nc["x"][:]
    t = nc["time"][:]
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(10, 7))
    for target in (0, 60, 120, 240):
        i = int(np.argmin(abs(t - target)))
        h = nc["h"][i, 0, :]
        hd = nc["deposit_tot"][i, 0, :]
        tm = nc["T"][i, 0, :]
        td = nc["deposit_temperature"][i, 0, :]
        line, = axes[0].plot(x, h, label=f"Mobile, {t[i]:g} s")
        axes[0].plot(x, hd, "--", color=line.get_color(),
                     label=f"Deposit, {t[i]:g} s")
        axes[1].plot(x, np.ma.masked_where(h <= 0, tm),
                     color=line.get_color())
        axes[1].plot(x, np.ma.masked_where(hd <= 0, td),
                     "--", color=line.get_color())
    axes[0].set_ylabel("Thickness (m)")
    axes[1].set_ylabel("Mean temperature (K)")
    axes[1].set_xlabel("Distance (m)")
    axes[0].legend(ncol=2)
    fig.tight_layout()
    plt.show()
```

Solid lines denote mobile lava, dashed lines the deposit. The temperatures
are depth means, not surface or basal values. Temperature is meaningful
only where the corresponding thickness is positive. Other available fields
include mobile mass, velocity and terrain elevation.

Expect downslope spreading and growing deposited thickness, followed by
continued cooling of stationary material after the moving lava vanishes.
The mobile-plus-deposit mass is conserved in this closed configuration.
Thermal content decreases through external heat exchange; internal
conductive and deposition transfers are paired. The example illustrates
the accepted restricted closure, not predictive accuracy for a natural
lava flow.
