# Cell-local rheology and physical source verification

This suite checks production source modules, configuration interfaces and
numerical kernels in strict and optimized GNU Fortran builds. It requires
GNU Fortran, LAPACK and NetCDF-Fortran (`nf-config` and `nc-config`).

From the repository root:

```sh
CELL_SOURCE_TEST_WORK_DIR="$PWD/build-local/cell-source" sh TESTS/TEST_RHEOLOGY_CELL_LOCAL/run_test.sh
```

The optional work directory retains the objects and test executables; by
default the runner creates a temporary directory. Both profiles enable
OpenMP and floating-point traps for invalid operations, division by zero
and overflow. A failing executable terminates the runner with a nonzero
exit status.

| Test | Scope |
| --- | --- |
| `test_model_names.f90` | Canonical rheology names |
| `test_rheology_namelist_alias.f90` | Supported rheology input spelling |
| `test_pore_pressure_namelist_alias.f90` | Supported pore-pressure input spelling |
| `test_source_modules.f90` | Cell-local momentum, thermal and pore-pressure sources |
| `test_analytic_velocity.f90` | Analytic momentum and friction stopping |
| `test_shared_implicit_kernels.f90` | Shared REAL/COMPLEX rheology kernels and complex-step consistency |
| `test_lava_cooling.f90` | Lava cooling, basal exchange and thermal conservation |
| `test_pore_pressure_diffusion.f90` | Analytic and local pore-pressure diffusion |

The independent tests retain their existing numerical assertions and
tolerances. The diffusion (`alpha*d^2`) and gas-loss (`alpha/d`) sphericity
providers remain distinct; changing either scientific convention requires
a separate physical decision.

For parser checks against an already compiled production executable:

```sh
python3 -B TESTS/TEST_RHEOLOGY_CELL_LOCAL/check_inputs.py \
  build-local/optimized/src/IMEX_SfloW2D build-local/cell-source/inputs
```

The parser checker distinguishes explicit rejection diagnostics from process
exit status. It generates fixtures only inside the supplied output directory.

Group-local Newton solves are verified in
[`TEST_SOURCE_REGISTRY`](../TEST_SOURCE_REGISTRY/README.md); mass-exchange
limiters and geometry are verified in `TEST_MASS_EXCHANGE`.
For integrated scientific coverage and its limits, see
[Verification and validation](../../docs/VERIFICATION_AND_VALIDATION.md).

## Explicit mu(I) source stopping

For positive Lie groups containing only `rheology_mui` with the
`EXPLICIT` method, the executor uses the existing
`limit_rheology_momentum_reversal` routine to prevent an isolated
friction update from reversing its recipient momentum. Group zero is
excluded because it evaluates its sources on the pre-spatial state and
updates a different post-spatial recipient; mixed-source groups are
excluded so non-friction forcing remains unchanged. The existing
mass/source limiter and all physical drag formulas are retained.
The analytic-velocity test checks that an overshooting explicit friction
update stops and a nonovershooting update is untouched.
