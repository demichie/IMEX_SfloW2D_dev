# One-dimensional flow over a bump

## Overview

These four SWASHES-inspired examples test how a shallow flow crosses a
parabolic bump. Each case starts from rest and approaches a different
steady regime. The boundary conditions determine which waves can enter
the domain and whether a hydraulic jump forms downstream.

## Main parameters

The domain is 25 m long. The 0.2 m high bump extends from x = 8 m to
x = 12 m. Each case uses a single liquid layer without friction or mass
exchange. The table gives the imposed depth h in metres and specific
discharge q = hu in m²/s. The other depth and discharge conditions use
zero normal gradients.

| Case | West boundary | East boundary |
| --- | --- | --- |
| [SUBCRITICAL](SUBCRITICAL/README.md) | q = 4.42 | h = 2 |
| [SUPERCRITICAL](SUPERCRITICAL/README.md) | h = 1, q = 10 | Zero gradients |
| [TRANSCRITICAL_WITHOUT_SHOCK](TRANSCRITICAL_WITHOUT_SHOCK/README.md) | q = 1.53 | Zero gradients |
| [TRANSCRITICAL_WITH_SHOCK](TRANSCRITICAL_WITH_SHOCK/README.md) | q = 0.18 | h = 0.33 |

## How to run

From this directory, select one case and run its generator and the compiled
solver in that subdirectory. For example, to use 200 cells without plotting
the initial state, run

```bash
cd SUBCRITICAL
python3 create_example.py 200 false
../../../src/IMEX_SfloW2D
```

Each generator writes its own DEM, initial state and input file. Keep the
files for the four cases separate.

## Expected output

The default templates save NetCDF fields every 5 s through 120 s in
`OUTPUT/<RUN_NAME>/fields/<RUN_NAME>.nc`. Check the depth and specific
discharge profiles over successive outputs before comparing with the
steady solution. In particular, the hydraulic jump can still move at
120 s. For a longer comparison, set `T_END=480.0D0` in the generated
input file before running the solver.
