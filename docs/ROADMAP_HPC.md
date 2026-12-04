# HPC roadmap — outstanding implementation

The sequence below is pending. Local domains and active tiles are serial/OpenMP
preparation before introducing MPI. Scientific validation proceeds independently.

## Local domain and explicit halos

- Define global, locally owned and storage extents, index conversions and
  ownership for cell-centered variables, faces and nodal `B_vertex`.
- Start with `local == global`, retaining the existing scientific
  operators and compact active-cell representation. Make the halo width
  an explicit consequence of actual stencils, **including the two-cell
  reach of the five-point least-squares terrain derivatives**.
- Separate physical boundary filling from future inter-rank exchange.
  Neither physical kernels nor the state representation should depend
  on MPI rank IDs.
- **Acceptance:** equivalence to the current serial solver, including
  HP-PCCU, wet/dry, physical boundaries, LS slopes/Hessian, nodal
  geometry and time-step/conservation checks.

## Rectangular active tiles

- Partition each **owned local domain** into rectangular tiles, including
  tiles with no active cells; tiles are scheduling and locality units,
  **not independent physical states or alternative solvers**.
- Reuse the authoritative shared wetness mask and workset semantics.
  Preserve canonical cell/face/HP/reconstruction membership and
  deterministic traversal where numerical evaluation order requires it.
  The existing compact worklist is the reference for differential tests.
- Define tile-boundary stencil access and safe ownership of face
  calculations, topographic vertex updates and source/geometry work.
  Do not duplicate global state or add competing persistent cell lists.
- **Acceptance:** multiple tile sizes reproduce the compact-worklist
  reference, including cross-tile neighbors, dry fronts, coupled L1/L2,
  evolving topography and OpenMP 1/2/4/8-thread behavior. Measure locality
  and total-run performance without presupposing a speedup.

## MPI domain decomposition

- Introduce a 2-D Cartesian rank decomposition over the accepted
  local-domain/active-tile infrastructure. Exchange state and geometric
  halos without physical-variable-specific communication kernels.
- Define **unique or consistently synchronized ownership** of the shared
  nodal `B_vertex`. Assemble contributions from all cells touching a
  vertex, including cells on different ranks, without rank-local
  renormalization. Preserve HP, LS derivative and curvature stencils.
- Use collective reductions only for genuinely global quantities:
  CFL bounds, diagnostics, conservation and termination/failure status.
  The cell-local constitutive laws and ordered Lie groups remain free
  of MPI calls.
- **Acceptance:** MPI 1-rank matches serial; 2/4-rank Cartesian
  decompositions, including nonsquare partitions, reproduce fields,
  boundary flux budgets and restart within stated floating-point limits.

## Hybrid MPI+OpenMP and parallel I/O

- Validate rank/thread ownership, synchronized halos and OpenMP
  reproducibility. Parallel NetCDF writes only owned interiors and
  uniquely owned vertices; halos are never exported as independent state.
- Define and verify distributed restart for all authoritative fields,
  including substrate/terrain and stochastic state.
- **Acceptance:** supported MPI+OpenMP configurations reproduce reference
  scientific fields and global budgets; distributed output/restart
  reconstructs the same scientific state as serial execution.

## Performance tuning and accelerator readiness

Only after correctness is verified, profile full-solver scaling and
communication/computation costs, tune tile scheduling and consider
accelerator-friendly kernels. Do not introduce GPU, distributed sparse
backends or new numerical methods as implicit requirements of H01–H04.

**Unchanged constraints:** one authoritative state and physical model;
no duplicate tile-local copies of complete fields; source ordering,
REAL/COMPLEX behavior, positivity/admissibility, conservation, source
limits and wet/dry behavior must remain correct. Any change to physics
or stencil width requires a separately justified scientific decision.
