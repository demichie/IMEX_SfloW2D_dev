# Controlled baseline performance comparison

This local benchmark supplements the existing single-executable OpenMP
scaling benchmark. It changes no solver sources, physical parameters or
acceptance tolerances. By default it compares the historical pinned source revisions:
131200c (previous solver source) and 4eb8689 (validated lateral and
interlayer solver). Pass `--old-revision` and `--current-revision` with
full lowercase commit SHAs to compare other deliberately pinned revisions. Use a dedicated machine, the same compiler, build
flags, NetCDF/LAPACK installation and fixed effective OpenMP team sizes.
Build clean optimized executables in separate source directories.

## ZIP downloads (no Git installation required)

Download and extract all three archives into the same parent directory:

- [Previous solver source ZIP](https://github.com/demichie/IMEX_SfloW2D_dev/archive/131200c28be7ccbda873780757d4317b52acdc61.zip)
- [Validated current solver source ZIP](https://github.com/demichie/IMEX_SfloW2D_dev/archive/4eb868916ca12445ee68a8ea63f40cbc8a2ef07e.zip)
- [Master ZIP containing the updated benchmark runner](https://github.com/demichie/IMEX_SfloW2D_dev/archive/refs/heads/master.zip)

Do not rename the two commit-specific extracted directories or edit their
sources. From the extracted master directory, with the usual Fortran
environment active:

```sh
OLD=../IMEX_SfloW2D_dev-131200c28be7ccbda873780757d4317b52acdc61
CURRENT=../IMEX_SfloW2D_dev-4eb868916ca12445ee68a8ea63f40cbc8a2ef07e
NETCDF_PREFIX="$(nf-config --prefix)"
(cd "$OLD" && autoreconf -fi && ./configure --with-netcdf="$NETCDF_PREFIX" && make -j4) &&
(cd "$CURRENT" && autoreconf -fi && ./configure --with-netcdf="$NETCDF_PREFIX" && make -j4)
```

After both builds succeed:

```sh
python3 TESTS/TEST_LIE_OPENMP_BENCHMARK/run_baseline_comparison.py \
    --old "$OLD/src/IMEX_SfloW2D" \
    --current "$CURRENT/src/IMEX_SfloW2D" \
    --threads 4 --repetitions 5 --evidence ../imex-baseline-evidence
```

## Final interlayer consolidation comparison

Use the same build and execution protocol with the validated reference
`4eb868916ca12445ee68a8ea63f40cbc8a2ef07e` and the solver checkpoint
`eb9f2251624fcbba1ebfd69d817b85a2bbbae5e5` (all three validation suites passed).
Download their [reference ZIP](https://github.com/demichie/IMEX_SfloW2D_dev/archive/4eb868916ca12445ee68a8ea63f40cbc8a2ef07e.zip)
and [checkpoint ZIP](https://github.com/demichie/IMEX_SfloW2D_dev/archive/eb9f2251624fcbba1ebfd69d817b85a2bbbae5e5.zip),
and build both as above without renaming the extracted directories.
Use the updated runner from master:

```sh
OLD_SHA=4eb868916ca12445ee68a8ea63f40cbc8a2ef07e
CURRENT_SHA=eb9f2251624fcbba1ebfd69d817b85a2bbbae5e5
OLD=../IMEX_SfloW2D_dev-$OLD_SHA
CURRENT=../IMEX_SfloW2D_dev-$CURRENT_SHA
python3 TESTS/TEST_LIE_OPENMP_BENCHMARK/run_baseline_comparison.py \
    --old "$OLD/src/IMEX_SfloW2D" \
    --current "$CURRENT/src/IMEX_SfloW2D" \
    --old-revision "$OLD_SHA" --current-revision "$CURRENT_SHA" \
    --threads 4 --repetitions 5 --evidence ../imex-interlayer-final-evidence
```

Alternatively use clean detached Git worktrees of the same two commits
and pass their executable paths. The report distinguishes Git HEAD and
tracked-status checks from identification by the extracted commit ZIP
directory name. The latter is not independent verification of the archive
contents; both modes record the executable SHA-256.

Use the usual compiler/configuration command in both source directories if
your installation differs. Python requires NumPy, pandas and netCDF4 (the
existing EXAMPLE_2D and Etna preprocessing dependencies). The runner
extracts the original Etna DEM from the tracked archive and prepares a
private fixture; it does not overwrite the canonical example or the
user's existing results.

For each case and team, four modes are compared: old with both diagnostics
disabled, current with both disabled, current with only the packing
observer, and current with only the conservation budget. There is one
warmup per mode followed by five or more interleaved measured repeats.
The single-layer fixture reuses the established EXAMPLE_2D benchmark
(192 x-direction cells, 0.1 s, CFL 0.06 by default). Etna uses the
existing active-elutriation setup, with its validated 2 s growth horizon.
Conservative outputs at start, midpoint and end are enabled; ESRI,
NetCDF and runout outputs are disabled equally in every mode.

All executions use the same all-step timestep observer. The wall time
includes initialization, fixed output and logging, not just the exchange
kernel. Preparation, copying and verification are outside the measured
interval. The runner records exact executable hashes, configured source
revisions, configure options, confirmed team sizes, wall samples,
accepted step counts/hashes, conservative output hashes and upper-layer
mass. The current budget mode additionally checks positive cumulative
upward transfer. Within each case/team/revision all repetitions and
diagnostic modes must have identical conservative output files and
accepted times. No exact equality is imposed between different solver
revisions; their trajectories can legitimately differ.

The evidence directory retains the prepared fixtures, per-run inputs,
logs, enabled conservation ledgers, report.json and summary.csv. Successful temporary solver outputs are removed after their hashes and
observations are recorded, except that the diagnostic-off warmup snapshots
for both revisions are copied to `reference_snapshots/<case>/t<threads>/<solver>/`
for quantitative cross-revision field analysis. This copying is outside the
measured execution interval. Failed temporary runs remain for investigation. Use a new evidence directory for
each invocation. Choose --threads 1 4 or another actual team size if
desired; the default single team reduces the number of runs. Increase
the horizons only for a longer controlled workload, not to change a
scientific acceptance gate. Report all samples and variability.
Interpret cross-version time ratios alongside accepted step counts
and final upper-layer mass; they are not isolated kernel-cost measures.
No arbitrary speedup threshold is enforced.
