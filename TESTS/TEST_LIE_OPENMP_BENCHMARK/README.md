# Controlled baseline performance comparison

This local benchmark supplements the existing single-executable OpenMP
scaling benchmark. It changes no solver sources, physical parameters or
acceptance tolerances. It compares pinned accepted source revisions:
131200c (previous solver source) and 4eb8689 (validated lateral and
interlayer solver). Use a dedicated machine, the same compiler, build
flags, NetCDF/LAPACK installation and fixed effective OpenMP team sizes.
Build clean optimized executables in detached worktrees; no branch is
created or switched.

From the updated repository root (with the Fortran environment active):

    git worktree add --detach ../imex-bench-old 131200c28be7ccbda873780757d4317b52acdc61
    git worktree add --detach ../imex-bench-current 4eb868916ca12445ee68a8ea63f40cbc8a2ef07e
    NETCDF_PREFIX="$(nf-config --prefix)"
    (cd ../imex-bench-old && autoreconf -fi && ./configure --with-netcdf="$NETCDF_PREFIX" && make -j4) &&
    (cd ../imex-bench-current && autoreconf -fi && ./configure --with-netcdf="$NETCDF_PREFIX" && make -j4)
    python3 TESTS/TEST_LIE_OPENMP_BENCHMARK/run_baseline_comparison.py \
        --old ../imex-bench-old/src/IMEX_SfloW2D \
        --current ../imex-bench-current/src/IMEX_SfloW2D \
        --threads 4 --repetitions 5 --evidence ../imex-baseline-evidence

Use the usual compiler/configuration command in both worktrees if your
installation differs. Python requires NumPy, pandas and netCDF4 (the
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
logs, enabled conservation ledgers, report.json and summary.csv. Successful temporary solver
outputs are removed after their hashes and observations are recorded;
failed ones remain for investigation. Use a new evidence directory for
each invocation. Choose --threads 1 4 or another actual team size if
desired; the default single team reduces the number of runs. Increase
the horizons only for a longer controlled workload, not to change a
scientific acceptance gate. Report all samples and variability.
Interpret cross-version time ratios alongside accepted step counts
and final upper-layer mass; they are not isolated kernel-cost measures.
No arbitrary speedup threshold is enforced.
