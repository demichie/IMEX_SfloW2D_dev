# IMEX-SfloW2D — Development roadmap

Only outstanding work belongs here. Completed features and architectural
contracts are maintained in [Current architecture](CURRENT_ARCHITECTURE.md).
The [verification plan](VERIFICATION_AND_VALIDATION.md) defines current
scientific properties and evidence; a passing run applies to its exact
revision and configuration.

## Scientific and numerical priorities

Use the verified solver checkpoint `eb9f2251624fcbba1ebfd69d817b85a2bbbae5e5`
for subsequent solver changes; see the [verification record](VERIFICATION_AND_VALIDATION.md).
Do not reopen accepted lateral-inlet or interlayer regressions merely to
simplify code.

- Advance the scientific work in
  [Physical-model roadmap](ROADMAP_PHYSICAL_MODELS.md), without enabling
  unsupported profiles, closures or coupled modes before validation.

## Parallel scalability and distribution

First profile and tune the accepted mixed-gas Keim workload as an independent
pre-MPI task ([vertical profile performance](ROADMAP_HPC.md#vertical-profile-performance)).
The production-source readability consolidation is complete, subject to the
final validation recorded in [Verification and validation](VERIFICATION_AND_VALIDATION.md#scientific-readability-consolidation-2026-12-07).
Follow the integrated [HPC roadmap](ROADMAP_HPC.md): an isolated GPU
feasibility prototype, local domains and explicit halos, active rectangular
tiles, MPI decomposition, hybrid MPI/OpenMP I/O, portable GPU offloading
and measured CPU/GPU scaling. Design for NVIDIA and AMD using a single
Fortran/OpenMP Target implementation, with initial NVIDIA validation and
subsequent AMD validation. Preserve canonical state and numerical behavior;
GPU-specific production porting is not a prerequisite for H01--H04.
Publish releases, documentation and images only for deliberately selected,
verified revisions. The development workflows are documented in
[Actions](../.github/ACTIONS.md).

## Source formatting and maintenance

- Add a dedicated, manual-only GitHub Actions workflow
  (`.github/workflows/fortran-format.yml`) using Codee Formatter on Ubuntu.
  Pin the formatter version and verify unattended installation and its
  license terms. Reuse the root [formatter configuration](../codee-format)
  and the [Fortran style guide](FORTRAN_STYLE.md); do not introduce a
  second formatting convention.
- Accept a file or directory within `src/` (including all of `src/`) and
  format only tracked `.f90` files in that scope. Provide a default
  `preview` mode that uploads a reviewable patch without changing the
  repository, and an explicitly selected `apply` mode that commits the
  validated formatting to the selected branch only. Reject unsafe paths
  and concurrent branch changes; grant write permissions only where
  needed for apply.
- Before any commit, verify formatter idempotence, preservation of
  executable tokens (except authorized keyword/operator case), identifiers,
  literals, expression order, OpenMP directives and Doxygen contracts.
  Run the existing style and documentation checks. Validate representative
  modules with optimized/strict builds and affected numerical regressions
  before adopting the workflow for general use.
- Keep this workflow independent of ordinary validation and release gates;
  do not trigger automatic repository-wide formatting on pushes or pull
  requests. Document the workflow in [Actions](../.github/ACTIONS.md)
  when implemented. This is a non-blocking maintenance task that also
  makes the standard formatter accessible from macOS without a local
  Codee installation.

## Development discipline

Audit complete dependencies before editing; preserve physical laws,
conservation, dry handling, numerical evaluation order, REAL/COMPLEX
consistency and OpenMP thread safety. Keep one authoritative representation
and use coherent implementation/verification blocks. Do not silently
change a physical closure or accepted scientific tolerance. Move completed
work to the architecture reference and record evidence in the verification
document. Keep this roadmap focused on outstanding work.
