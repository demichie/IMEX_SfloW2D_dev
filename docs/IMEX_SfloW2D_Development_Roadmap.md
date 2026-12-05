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

## Scientific and numerical priorities

- Complete the final numerical and performance comparison of the
  consolidated interlayer solver `eb9f225` against the validated reference
  above. All three validation suites passed on the checkpoint. The two-stage
  limiter audit retains the existing bounded dyadic thermal correction:
  continuous maximization would change the selection policy, and gas
  packing is not generally convex. See the [module reference](../src/physics/interlayer_mass_exchange/README.md)
  and [verification record](VERIFICATION_AND_VALIDATION.md). Use the
  [controlled local benchmark](../TESTS/TEST_LIE_OPENMP_BENCHMARK/README.md)
  with both explicit commit SHAs and compare the retained conservative
  fields before closing the consolidation item.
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
