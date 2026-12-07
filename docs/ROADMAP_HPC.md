# HPC roadmap — outstanding implementation

The sequence below is pending. Local domains and active tiles are serial/OpenMP
preparation before introducing MPI. Scientific validation proceeds independently.

## Vertical profile performance

This is an independent, pre-MPI tuning task for the accepted
single-layer implementation. Start performance optimization only after the
[source readability review](IMEX_SfloW2D_Development_Roadmap.md#source-readability-before-performance-optimization)
is complete. Use 88bc624 as the mixed-gas Keim
numerical reference, with the full-solver evidence recorded in
[Verification and validation](VERIFICATION_AND_VALIDATION.md#mixed-gas-keim-full-solver-activation).
The CI screening ratio of ternary Keim to uniform wall time is
approximately 7.2--7.6 in the optimized build. This is not a measured
kernel cost; the Newton iteration counts are nearly identical.

Initial static audit (not a measured ranking):

- Conservative decoding: `state_conversions` already obtains
  composition, temperature, density and a uniform velocity seed before
  calling `decode_profile_real/complex`. `table_inversion` uses the
  shared three-coordinate Gauss--Seidel/Aitken inverse even for the
  vertically isothermal Keim table. At fixed constituent masses,
  thickness and temperature are determined by the EOS and sensible
  heat; only geometric speed depends on the Keim velocity moment.
  Investigate whether a structure-aware inverse can use these exact
  identities while retaining the canonical map, admissibility and
  complete conservative residual checks. The existing generic inverse
  already skips converged components. Do not assume a large speedup
  from removing unused scalar iterations.
- COMPLEX decoding: `invert_profile_complex` repeats the REAL inverse
  at the unperturbed target. For a nonzero imaginary target it calls
  `complex_table_map` once for the composition contribution, three
  times for the scalar Jacobian and once for the final residual, with a
  dense 3 x 3 solve between them. Measure this nested work inside
  Newton, not merely the outer iteration count. A reduced implicit
  differentiation path would require a separate derivation and
  strict tangent/residual verification, including zero and trace
  constituents and interpolation/activation boundaries.
- Table evaluation: `evaluate_profile.inc` computes volume fractions,
  locates continuous axes, chooses a composition simplex cell, and
  evaluates nominal/upper settling speeds, two basal-bound queries
  and the requested moments for each present solid class.
  `assemble_moments.inc` computes volume fractions again. Investigate
  reuse of identical values within a single call or inverse, without
  sharing mutable caches between threads or maintaining duplicate
  physical state. Preserve both upper and nominal admissibility
  checks and the shared REAL/COMPLEX implementation.
- Spatial path: `spatial_operator_2d` converts cells and selected
  traces during preparation and the CFL pass;
  `hyperbolic_2d::map_selected_trace` produces the conservative face
  state and advective coefficients. The nonuniform face map is already
  reused by the flux pass; do not introduce a second cache for it.
  `reconstruction_2d` performs additional profile conversions at
  physical discharge boundaries. Measure actual call sites before
  removing any evaluation.
- Source path: `state_physical::build_physical_state_from_q_real/complex`
  calls the nonuniform conservative inverse before building the
  constitutive state; `lie_source_executor_2d` and the time integrator
  also perform candidate conversions. Distinguish repeated identical
  inputs from conversions of distinct trial/candidate states. Do not
  reuse stale moments or bypass physical rejection.

Proceed in this order:

1. Repeat the matched uniform/Keim workload on a representative local
   machine with identical executable flags, inputs and output settings;
   retain CPU topology, affinity, compiler, revision and median/range.
2. Use existing `IMEX_PROFILE_LIE=1` phase timers in separate runs
   and sampling profiles with call stacks and debug symbols. Separate
   spatial preparation/CFL, reconstruction/flux, source execution and
   publication; nested timings must not be added as independent totals.
3. If sampling leaves attribution unclear, collect thread-local
   counts of REAL/COMPLEX inversions, map evaluations, retries and
   tangent evaluations by stage, using the existing inversion stats.
   Avoid atomics or per-call clocks in the production hot path.
4. Choose the largest measured opportunity. Preserve equations,
   interpolation, basal envelopes, physical branches, tolerances,
   conservative/primitive ownership and deterministic OpenMP behavior.
   No physical closure or discretization change is authorized by this
   tuning task. A mathematical reduction of the inverse needs explicit
   review of its numerical consequences before implementation.

**Acceptance:** compare against the pinned mixed-gas baseline, including
the full application matrix, all existing table/off-grid/REAL-COMPLEX
tests, uniform cases and the optimized and strict regression workflows.
Record output differences, conservation, Newton and inversion work,
timestep sequences and 1/4-thread reproducibility; investigate any
difference rather than adjusting tolerances. Require repeated timing
evidence for the optimized workload, without setting an arbitrary
speedup threshold. Do not extrapolate Keim measurements to the analytic
Biagioli lava closure or activate suspended profile families.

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
