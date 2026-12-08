# HPC roadmap — outstanding implementation

The target is one Fortran solver supporting serial/OpenMP CPU execution,
distributed MPI+OpenMP execution and, subsequently, portable GPU offloading.
Local domains and active tiles provide common infrastructure, not separate
solver implementations. Scientific validation proceeds independently.

## Implementation sequence

| Phase | Scope |
| --- | --- |
| P01 | [Vertical profile performance](#vertical-profile-performance) on CPU |
| G00 | [GPU feasibility prototype](#gpu-feasibility-prototype), without production porting |
| H01 | [Local domains and explicit halos](#local-domain-and-explicit-halos) |
| H02 | [Rectangular active tiles](#rectangular-active-tiles) |
| H03 | [MPI domain decomposition](#mpi-domain-decomposition) |
| H04 | [Hybrid MPI+OpenMP and parallel I/O](#hybrid-mpiopenmp-and-parallel-io) |
| G01--G05 | [GPU implementation and validation](#gpu-implementation-and-validation) |
| H05 | [Performance tuning and scaling](#performance-tuning-and-accelerator-readiness) |

The GPU design constraints below apply from H01 onward. G00 informs the
implementation but does not require full GPU support before MPI development.
Neither GPU porting nor GPU-specific numerical changes are acceptance
requirements of H01--H04.

## Vertical profile performance

This is an independent, pre-MPI tuning task for the accepted
single-layer implementation. Start with profiling after the final validation of the
[source readability consolidation](VERIFICATION_AND_VALIDATION.md#scientific-readability-consolidation-2026-12-07).
Use 88bc624 as the mixed-gas Keim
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

## GPU design decisions

- **Portability and toolchains.** Target NVIDIA and AMD accelerators with
  standard Fortran and OpenMP Target Offloading as the preferred common
  programming model, subject to G00 feasibility. Use one scientific source
  implementation and do not maintain simultaneous OpenACC, CUDA Fortran
  or vendor-specific solver variants. Initially implement and validate on
  NVIDIA; include AMD in G00 if hardware is available and validate the
  complete port on AMD subsequently. Different compilers, binaries, runtime
  libraries and tuning parameters are expected. Source portability is a
  design requirement; claim supported hardware only after actual execution
  and validation on that hardware. Functional portability does not imply
  identical performance.
- **State and layout.** Retain the canonical
  `q/qp(component,layer,j,k)` layout initially. Benchmark coalescing,
  cell-local access and workspace costs on representative kernels before
  considering a layout migration. If justified, change the canonical layout
  coherently, not by maintaining a second transposed state. Device mappings,
  halo buffers and bounded scratch are execution infrastructure, not
  independent physical representations.
- **Work distribution.** MPI domains define ownership; rectangular tiles
  define scheduling and locality; CPU threads and GPU teams execute
  elementary work. Keep tile size and execution geometry configurable.
  Compare compact active worklists against masked traversal within active
  tiles, without changing authoritative wetness or membership. Do not
  hard-code vendor warp/wavefront sizes or require one tile per GPU team.
- **Memory residence.** The accelerator owns the current execution copy of
  mutable state during a device-resident timestep. Keep state, geometry,
  deposit, worksets, read-only profile tables and necessary workspaces on
  the device across steps. Transfer only required data for communication,
  host control, diagnostics, output and restart; track synchronization at
  explicit stage boundaries. Temporary CPU/GPU transfers during incremental
  porting are permitted, but not the final execution model.
- **Scientific kernels.** Keep the same HP-PCCU operator, reconstruction,
  ordered Lie source groups, conservative-variable Newton solve and
  complex-step Jacobian. Preserve REAL/COMPLEX consistency, physical
  branches, acceptance checks and current numerical precision (FP64 real
  components, including COMPLEX). No initial mixed precision or tolerance
  relaxation. A change to mathematical algorithms requires a separate
  scientific decision.
- **Workspaces and linear algebra.** Existing CPU per-worker scratch,
  runtime-sized arrays and LAPACK calls require feasibility tests rather
  than assumed device support. Use bounded, independently owned scratch
  with no allocation in hot cell loops where feasible. Evaluate portable
  small-system kernels or isolated optional vendor-library adapters behind
  one numerical contract; preserve the required pivoting, singular-system
  handling, residual and acceptance behavior. Do not place vendor APIs in
  constitutive laws or duplicate the physical source implementation.
- **Multi-GPU.** Start with one MPI rank per GPU, with explicit device
  assignment. Reuse the same domain/halo ownership and exchange contracts.
  Support host-staged MPI buffers as a portable baseline; evaluate
  GPU-aware MPI where available. Host/device synchronization and device
  addresses belong to communication infrastructure, not physical kernels.
  No mandatory vendor-specific communication layer.

## GPU feasibility prototype

After P01, use a small isolated prototype (G00) before committing to the
production domain/tile design. Do not restructure the solver solely for the
prototype. Test the actual Fortran features and representative computational
patterns: mapped derived types with allocatable components, device-callable
procedures, runtime-sized scratch, FP64 REAL/COMPLEX arithmetic and
complex-step evaluation, small pivoted linear systems, profile-table
interpolation and representative structured and indirect cell access.

Record compiler/runtime versions, GPU model, supported mapping strategy,
actual device execution (no silent host fallback), numerical comparison
against the CPU reference and representative memory/compute measurements.
Use NVIDIA initially and AMD if accessible. Missing AMD hardware does not
block CPU/MPI development or the initial NVIDIA port; AMD support remains
unverified until tested. If a necessary OpenMP feature fails, isolate the
limitation and revisit the implementation strategy explicitly rather than
introducing a second solver or silently changing the scientific model.
The prototype is a feasibility checkpoint, not a full GPU port.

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

## GPU implementation and validation

After H01--H04, proceed in coherent blocks, using profiling to refine the
kernel order without altering the scientific dependencies:

| Phase | Implementation and acceptance |
| --- | --- |
| G01 | Explicit device data lifetime, mappings and scratch ownership; verify allocation, synchronization and device execution on one GPU. |
| G02 | Port reconstruction, HP-PCCU fluxes, spatial residual and CFL reductions; compare CPU/device fields and wet/dry, boundary and geometry behavior. |
| G03 | Port state conversions, local physical sources, profile-table evaluation and conservative Newton/complex-step solves; validate accepted and rejected states, residuals and numerical regression cases. |
| G04 | Complete device-resident timesteps including worksets, state publication, substrate and geometry updates; validate full simulations, conservation, diagnostics, I/O and restart. |
| G05 | Reuse MPI decomposition for multi-GPU execution, starting with host-staged halos; verify cross-rank fluxes, shared vertices, reductions, restart and equivalent fields. Enable GPU-aware communication only when validated. |

Use the same existing scientific regression contracts and accepted CPU
reference, with justified floating-point comparison limits across
architectures. Bitwise equality across devices is not a general requirement;
do not weaken existing tolerances merely to obtain a pass. Include uniform
and supported nonuniform profiles, single- and two-layer configurations,
dry fronts, evolving topography and stochastic state where applicable.
Validate the initial NVIDIA implementation before declaring it supported;
repeat the applicable acceptance matrix on AMD before declaring AMD support.
Record hardware, compiler, runtime, precision and tested configuration.
Do not infer portability from compilation alone.

## Performance tuning and accelerator readiness

H05 measures strong and weak scaling of the validated CPU and GPU execution
modes. Profile complete wall time, kernel costs, memory traffic, host/device
transfers, halo communication, MPI reductions, load imbalance and I/O.
Tune rank/thread placement, tile sizes and GPU execution geometry separately
where measured benefits justify it. Compare like-for-like workloads with
the accepted CPU baseline, retaining scientific output checks. Do not
promise a speedup or set an arbitrary performance threshold before
measurement. Vendor-specific tuning must remain outside the scientific
kernels and must not require a separate state representation.

GPU support and multi-GPU tuning are subsequent milestones, not implicit
requirements of H01--H04.

**Unchanged constraints:** one authoritative state and physical model;
no duplicate tile-local copies of complete fields; source ordering,
REAL/COMPLEX behavior, positivity/admissibility, conservation, source
limits and wet/dry behavior must remain correct. Any change to physics
or stencil width requires a separately justified scientific decision.
