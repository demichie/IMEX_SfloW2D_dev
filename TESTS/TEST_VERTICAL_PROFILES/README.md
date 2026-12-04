# Vertical-profile verification

The standalone generator/runtime regression suite is `run_test.sh`
(optimized and strict/debug via Vertical profile generator).
`run_benchmark.sh` uses verified generator artifacts for performance
measurements. The ordinary solver integration workflow runs
`run_validation.py` and `run_spatial_comparison.py` using the canonical
example inputs in `EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES`.

From the repository root after compiling the solver and generator:

```bash
python3 TESTS/TEST_VERTICAL_PROFILES/run_validation.py \
    --solver src/IMEX_SfloW2D --generator src/vertical_profile_generator \
    --workdir profile-validation
```

Use `--wetdry-only` for the focused final representative case.

Cerminara is retained only for internal development. `test_netcdf` calls the
retained kernel directly to generate its private regression fixture; the
public generator and production configuration reader must reject it.
Off-grid studies and benchmarks of available families exclude Cerminara.

The completed studies remain reproducible here, without separate active
Actions. Install NumPy, SciPy and Matplotlib for these studies; choose new
work directories and absolute or repository-root-relative executable paths.

| Script | Purpose |
| --- | --- |
| run_keim_energy_study.py | Offline equilibrium energy parameter study |
| run_keim_column_study.py | Continuous and discrete homogeneous trajectories |
| keim_spatial_energy.py | Smooth isothermal spatial identity |
| run_keim_spatial_validation.py | S1/S2/S3 trajectory refinement and sampling |
| run_keim_thin_validation.py | W1/W2 activation and thin-column study |
| test_keim_column_time_grid.py, test_keim_spatial_budget.py | Diagnostic utility unit tests |

Biagioli L4 has a fixed three-case acceptance protocol in Section 8 of the
[lava roadmap](../../docs/LAVA_VERTICAL_PROFILES_AND_THERMAL_ROADMAP.md).
The two column trajectories are exercised by the existing source-registry regression.
Run the seven fixed S1 trajectories once with the optimized solver:

```bash
python3 TESTS/TEST_VERTICAL_PROFILES/run_biagioli_spatial_validation.py \
    --solver src/IMEX_SfloW2D --workdir biagioli-spatial
```

This requires NumPy and netCDF4. The runner retains fixed inputs, full logs,
checkpoint archives and numerical acceptance summaries. It enables the diagnostic
checkpoint archive only in its solver processes; it does not change ordinary runs. Do not expand the protocol
with additional parameter studies after passing results.

Consult each script's `--help` and the
[scientific acceptance record](../../docs/acceptance/KEIM_VERTICAL_PROFILES.md)
for the historical workflow definitions and results.
