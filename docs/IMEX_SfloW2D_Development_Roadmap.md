# IMEX-SfloW2D — Development roadmap

Only outstanding work belongs here. Completed features and architectural
contracts are maintained in [Current architecture](CURRENT_ARCHITECTURE.md).
The [verification plan](VERIFICATION_AND_VALIDATION.md) defines current
scientific properties and evidence; a passing run applies to its exact
revision and configuration.

## Immediate application verification

Use the validated numerical baseline `4eb868916ca12445ee68a8ea63f40cbc8a2ef07e`
([run 47546626523](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47546626523))
for the next implementation changes. See the [verification record](VERIFICATION_AND_VALIDATION.md).
Do not reopen the accepted lateral-inlet regression merely to simplify code.

**Packing observation:** inspect the optimized and strict-debug
`source-mass-packing-*` artifacts of that run before further limiter
refactoring. Separate conservative face events, spatial updates and Lie
groups; count only valid margins and compare the actual post-stage
overpacking with the entry value. Report maximum negative margin,
maximum increase of overpacking, affected cells, mass scale and stage.
Treat repeated face/stage events as observations rather than distinct
physical failures. Logs record negative/new or worsening events, not
every state; do not infer a full-domain distribution from them.
Distinguish spatial overpacking from an increase caused by exchange.
Retain existing tolerances and do not impose a new global packing gate.

**Disabled diagnostic performance:** compare identical workloads,
compiler/options, effective thread count and output schedules on a
dedicated host. Use the same input fixture and separate output directories.
First compare the current solver with diagnostic flags off/on (packing
observer and conservation budget separately); require identical
conservative fields and accepted times for same-revision comparisons.
Then compare the current validated baseline with the last previously
validated solver source (`131200c28be7ccbda873780757d4317b52acdc61`)
using common supported inputs and both diagnostics disabled. This latter
comparison measures the combined changes, not isolated observer overhead.
Use the existing
[OpenMP benchmark](../TESTS/TEST_LIE_OPENMP_BENCHMARK/run_benchmark.py)
for its single-layer EXAMPLE_2D fixture, supplemented by an identical
active-exchange two-layer case on both builds. Include one warmup and at
least five interleaved measured repetitions, actual team sizes, median
and sample range, accepted-step counts and total wall time. Compare
per-step costs only with comparable work and distinguish physical
trajectory changes from runtime overhead. No hardware-dependent
performance claim is made until these measurements are available.

## Scientific and numerical priorities

- Complete the packing observation and performance comparisons above
  before further interlayer simplification. Preserve the accepted
  conservative representation, transfer laws and verification baseline.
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
