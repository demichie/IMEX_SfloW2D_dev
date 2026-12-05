# IMEX-SfloW2D — Development roadmap

Only outstanding work belongs here. Completed features and architectural
contracts are maintained in [Current architecture](CURRENT_ARCHITECTURE.md).
The [verification plan](VERIFICATION_AND_VALIDATION.md) defines current
scientific properties and evidence; a passing run applies to its exact
revision and configuration.

## Immediate application verification

**Disabled diagnostic performance:** compare the same representative
workload, compiler/options and effective thread count against the
pre-diagnostic baseline, with output schedules and inputs matched.
Repeat timings and report variability, not a single elapsed time.
Verify no measurable regression with the flag false and physical
equivalence with the diagnostic enabled. Record exact revisions.

## Scientific and numerical priorities

- Verify the corrected lateral Dirichlet/CFL path and the single
  destination layer in paired injection: run the expanded source-mass
  regression and ordinary optimized/strict-debug integration checks.
  Record actual results before closing this item.
- Advance the scientific work in
  [Physical-model roadmap](ROADMAP_PHYSICAL_MODELS.md), without enabling
  unsupported profiles, closures or coupled modes before validation.

## Parallel scalability and distribution

Follow the [HPC roadmap](ROADMAP_HPC.md): local domains and explicit halos,
active rectangular tiles, MPI decomposition, hybrid MPI/OpenMP I/O and
then performance tuning. Preserve canonical state and numerical behavior.
Publish releases, documentation and images only for deliberately selected,
verified revisions. The development workflows are documented in
[Actions](../.github/ACTIONS.md).

## Development discipline

Audit complete dependencies before editing; preserve physical laws,
conservation, dry handling, numerical evaluation order, REAL/COMPLEX
consistency and OpenMP thread safety. Keep one authoritative representation
and use coherent implementation/verification blocks. Do not silently
change a physical closure or accepted scientific tolerance. Move completed
work to the architecture reference and record evidence in the verification
document. Keep this roadmap focused on outstanding work.
