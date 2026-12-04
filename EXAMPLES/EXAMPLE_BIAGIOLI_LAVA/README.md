# Biagioli lava spreading and immobilization

This fixed, synthetic one-row slope is the S1 development acceptance fixture
specified in the [lava roadmap](../../docs/LAVA_VERTICAL_PROFILES_AND_THERMAL_ROADMAP.md).
The scientific acceptance results are pending; this is not a calibrated field case.

Prepare the 2 m configuration without starting the solver:

```sh
python3 EXAMPLES/EXAMPLE_BIAGIOLI_LAVA/create_example.py --directory biagioli-s1
```

The preparation script generates the input namelist, a one-row DEM and a
conservative initial snapshot with exact cell-average thicknesses. It never
runs the solver. To run the prepared case with an existing build:

```sh
(cd biagioli-s1 && OMP_NUM_THREADS=1 ../src/IMEX_SfloW2D)
```

For the fixed scientific acceptance protocol, use the existing solver
integration workflow or the S1 runner documented in
[TEST_VERTICAL_PROFILES](../../TESTS/TEST_VERTICAL_PROFILES/README.md).
