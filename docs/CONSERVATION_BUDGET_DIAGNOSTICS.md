# Optional conservation diagnostics

Set `CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T` in `RUN_PARAMETERS` to write
`OUTPUT/<run_name>/diagnostics/conservation_budget.csv`. The default is
false. No additional sweeps, allocations, numerical source evaluations
or OpenMP reductions take place with the flag false. The existing
timestep selection and physical-output schedule are unchanged. If all
physical outputs are off, the existing solver uses only the initial and
final diagnostic records; the diagnostic does not force extra timesteps
or enable checkpoint output.

The ledger uses canonical conservative mass and sensible thermal
content (not kinetic or potential energy). Mass quantities are in kg;
heat quantities are in J; time is in seconds. Signed boundary transfer
is positive into the domain. Sea removal is positive out. The columns
without a layer suffix describe the domain total; two-layer runs also
write `_l1` and `_l2` columns for the mobile quantities.

For each conserved quantity, let B denote cumulative inward boundary
flux, A the integral of the negative assembled spatial rate, Z the
cumulative absorbing sea-cell removal and D the actual accepted spatial
increment. The independent transport checks are A-B (flux assembly)
and D-A+Z (update). Interior flux imbalance, unexpected nonconservative
contributions or an incomplete active workset may appear in these
residuals. They must not be hidden by clipping.

The CSV includes the actual net post-spatial Lie changes, computed
from local accepted inventory differences, and the lava deposit and
solid exchange inventories. Granular deposition and erosion are
cumulative solid masses, not porous bulk mass. Only the lava deposit
has an authoritative stored sensible-energy inventory. **The Lie net
columns do not constitute an independent source-rate or external
thermal budget.** Individual injection, atmospheric, ground and
interlayer terms remain to be integrated from the accepted transactions
in a subsequent block.

The single canonical binary checkpoint stores the configured flag and,
when enabled, the cumulative ledger and its last formatted CSV row.
Continuation requires the same flag. Existing histories must match the
checkpoint tail; a new output directory starts with the saved anchor
row. The solver rejects mismatched histories rather than truncating
them. The checkpoint configuration record changed; regenerate
development checkpoints written before this implementation.
