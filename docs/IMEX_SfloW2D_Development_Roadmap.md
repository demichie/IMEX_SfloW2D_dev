# IMEX-SfloW2D — Development roadmap

Only outstanding work belongs here. Completed features and architectural
contracts are maintained in [Current architecture](CURRENT_ARCHITECTURE.md).
The [verification plan](VERIFICATION_AND_VALIDATION.md) defines current
scientific properties and evidence; a passing run applies to its exact
revision and configuration.

## Immediate application verification

The maintainer reported all requested Actions successful on `166ed05`,
including the source-resolved conservation diagnostic. Two application
checks remain open; do not mark them complete merely because CI passed.

1. **Etna-Biagioli conservation budget:** run the 3600 s case with
   `CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T`, retaining the effective input,
   solver log, native fields and `diagnostics/conservation_budget.csv`.
   Confirm injection, signed domain/sea terms, mobile/deposit mass and
   sensible-thermal inventories, atmospheric and ground exchange, internal
   cancellation, residuals and absence of nonphysical states. Use the
   actual accepted fluxes/rates, not inferred heat loss by inventory difference.
   Keep the terrain-change setting explicit when comparing with the prior
   application run; do not treat a different configuration as a repeat.
2. **Disabled diagnostic performance:** compare the same representative
   workload, compiler/options and effective thread count against the
   pre-diagnostic baseline, with output schedules and inputs matched.
   Repeat timings and report variability, not a single elapsed time.
   Verify no measurable regression with the flag false and physical
   equivalence with the diagnostic enabled. Record exact revisions.

## Scientific and numerical priorities

- Close the remaining current-solver hydrodynamic verification gaps
  described in [Verification and validation](VERIFICATION_AND_VALIDATION.md).
  Recover equivalent quantitative observables from the current spatial and
  accepted Lie states; do not restore obsolete Runge–Kutta stage observers
  or relax the original physical invariants.
- Assess the existing lateral Dirichlet/CFL override
  `boundary_source_enabled=.FALSE.` independently; no numerical change
  is authorized by this roadmap item.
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
document rather than retaining completed milestones in this roadmap.
