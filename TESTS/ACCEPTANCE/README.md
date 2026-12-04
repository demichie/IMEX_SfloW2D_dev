# Scientific verification runner

The [verification plan](../../docs/VERIFICATION_AND_VALIDATION.md)
organizes current requirements by numerical or physical property.
`acceptance_plan.json` lists runnable unit and solver suites, their
build/thread policy and coverage scope. The audit does not infer general
scientific approval from successful execution. Dedicated profile-generator
and coupled/vertical-profile solver regressions also run in the ordinary
workflows described in [Actions](../../.github/ACTIONS.md).

Run from the repository root with a new output directory:

```sh
python3 TESTS/ACCEPTANCE/run_acceptance.py \
  --revision master \
  --output /tmp/imex-verification \
  --netcdf /opt/homebrew/opt/netcdf-fortran \
  --jobs 3
```

Select the exact Git revision and local NetCDF path. The runner exports the
tracked source with Git, builds strict/debug and optimized executables,
runs the declared tests, records actual OpenMP teams, captures failures
and compares same-profile outputs. Use `--working-tree` to explicitly
overlay tracked and nonignored untracked candidate changes; the manifest
then records the base SHA and candidate patch, not a new commit.
`--reference-zip` checks the frozen Gate-H reference-core hashes, but
does not execute the external Python reference suite.

The manifest records tools, flags, source/input/output hashes, logs,
test results and coverage. Nonzero build/test/reference or thread
comparison failures fail the runner. `partial_current_coverage` is
not full acceptance, even when the selected tests pass.
Unit scripts use their own compilation flags. Never relabel them as
runs of a production build profile.

Run helper and inventory checks with Python and NumPy installed:

```sh
python3 TESTS/ACCEPTANCE/test_plan_inventory.py
python3 TESTS/ACCEPTANCE/test_acceptance_tools.py
```

Current executable tests and quantitative comparison limits are the
authority. Historical reports, the old long-case observation tools and
previous acceptance matrices remain available at the
[immutable pre-consolidation revision](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/TESTS/ACCEPTANCE)
and [associated evidence](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/docs/acceptance).
They are not revalidated by rereading archived JSON or checking a historic
hash during current CI.
