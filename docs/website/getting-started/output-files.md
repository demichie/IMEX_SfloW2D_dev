# Output files and formats

The solver writes generated files below a directory dedicated to each run:

```text
OUTPUT/<RUN_NAME>/
├── diagnostics/    maximum-thickness raster, runout and optional conservation CSVs
├── fields/         time-series NetCDF file
├── metadata/       effective input backup and snapshot manifest
├── probes/         probe CSV files
├── restart/        binary checkpoint, restart.bin
├── snapshots/      conservative and raster snapshots
├── terrain/        exported terrain rasters
└── vulnerability/ vulnerability tables and rasters
```

`OUTPUT_BASE_DIRECTORY` in `RUN_PARAMETERS` changes the parent directory;
the default is `OUTPUT`. It may be relative or absolute, but its path cannot
contain a `..` component or symlink. `RUN_NAME` may contain ASCII letters,
digits, underscores and hyphens.
Existing run directories are checked for symlinks, hard-linked files and
non-regular entries before they may be reused.

`OUTPUT_OVERWRITE` defaults to `.FALSE.`. A run fails if its output directory
already exists unless `OUTPUT_OVERWRITE=T` is explicitly selected. Reusing a
directory does not delete stale files from earlier runs, so use a new
`RUN_NAME` when a clean output set is required.

Each solver snapshot is written below `snapshots/` in a folder named with its
zero-based index and a readable encoding of the scheduled time. The exact
snapshot index and time in seconds are recorded in
`metadata/output_manifest.csv`. The full time series remains a single file,
`fields/<RUN_NAME>.nc`.

The effective input, including initialized defaults, is saved as
`metadata/<RUN_NAME>.bak`. Runout and mass-centre histories are written to
`diagnostics/`; probe histories are kept separately in `probes/`.

## Conservative text snapshots

The `.q_2d` snapshots use 17 significant decimal digits and explicit
three-digit exponents (`ES25.16E3`) for round-trip binary64 precision.
Fields are separated by whitespace. Writing a snapshot does not modify
the conservative state. Existing whitespace-separated conservative
initialization files remain readable.

## Optional conservation budget

Set `CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T` in `RUN_PARAMETERS`
(default false) to write `diagnostics/conservation_budget.csv`.
The solver reports cumulative mass [kg] and sensible thermal content [J]
at output times, signed inward boundary and source contributions,
absorbing sea removal, mobile and lava-deposit inventories, and
independent spatial/source/inventory residuals. Two-layer runs include
per-layer columns with `_l1` and `_l2` suffixes in addition to the totals.
Source heat inputs are signed positive into the layer; cooling is negative.
Internal paired transfers cancel from the combined lava or layer balance.
The sensible-thermal ledger is not a total mechanical-energy budget;
the granular substrate has no independent stored thermal inventory.

The option adds no diagnostic cell/face sweeps, allocations or reductions
when false. For enabled continuation, keep the same flag and matching
checkpoint/CSV history. Missing histories in a new output directory
start at the saved checkpoint anchor, not at zero.

## Binary continuation

The solver writes binary checkpoints to the fixed path
`restart/restart.bin`. When continuing a run in place and
`RESTART_FILES="restart.bin"` is selected, an existing checkpoint in that
run's output directory is resolved automatically. An explicitly configured
checkpoint elsewhere remains an input and is not moved. In-place binary
continuation reuses the existing run directory without requiring
`OUTPUT_OVERWRITE=T`; other existing run directories require explicit
overwrite permission.

Input rasters and externally prepared files remain at their configured paths.
The solver does not relocate topography, erodibility, or externally supplied
restart files.

Post-processing scripts are separate from solver output management.
`UTILS/plot_overlay.py` accepts the run output directory and saves images
beside the matching ESRI ASCII rasters, using the exact time from the
snapshot manifest. `UTILS/plot_runout.py` and `UTILS/plot_probes.py`
accept CSV paths and save figures next to their inputs. See the [Python post-processing guide](postprocessing.md) for commands and dependencies.

For instructions on viewing NetCDF fields and preparing satellite textures,
see the [ParaView and QGIS visualization guide](visualization.md).
