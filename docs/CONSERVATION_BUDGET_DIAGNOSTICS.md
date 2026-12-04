# Optional conservation diagnostics

Set `CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T` in `RUN_PARAMETERS` to write
`OUTPUT/<run_name>/diagnostics/conservation_budget.csv`. The default is
false. The integrator dispatches once to a compile-time-specialized Lie
executor; both paths share the same physical and numerical INCLUDE bodies.
No diagnostic allocations, sweeps, source evaluations or reductions
are executed when disabled. The existing timestep and output schedule
are unchanged. With all physical outputs off only the initial and final
diagnostic records are written.

Mass is in kg, sensible thermal content in J and time in seconds.
Unqualified columns are domain totals; two-layer runs also write
`_l1` and `_l2` for the mobile ledger. All source contributions are
cumulative and signed positive into the mobile inventory, except
positive solid deposition and erosion transfers. Boundary flux is
positive inward and sea removal positive outward.

## Source ledger

| Columns | Meaning |
| --- | --- |
| `injected_mass`, `injected_thermal_energy` | Limited explicit injection. |
| `exchange_mass_change`, `exchange_thermal_change` | Aggregate non-lava carrier and granular exchange after limiting. |
| `atmospheric_heat_input` | External atmospheric heat exchange. |
| `ground_mobile_heat_input` | Direct mobile-ground heat exchange, without a deposit. |
| `deposit_contact_heat_input` | Signed mobile-deposit heat transfer, internal to the lava system. |
| `interlayer_mass_change`, `interlayer_heat_change` | One accepted paired transfer with opposite signs in the two layers. |
| `darcy_mass_change`, `darcy_heat_change` | External Darcy loss; internal Darcy transfer is booked in the interlayer ledger. |
| `buoyancy_mass_change`, `buoyancy_heat_change` | Accepted removal of buoyant material. |
| `lava_deposition_mass_change`, `lava_deposition_heat_change` | Mobile loss corresponding to accepted lava deposition. |
| `solid_deposition_transfer`, `solid_erosion_transfer` | Positive solid mass transferred by class-integrated rates. |
| `deposit_ground_heat_input` | Signed ground heat input to the immobile lava deposit, including dry-deposit cooling. |

Mass columns of heat-only source families are identically zero.
Explicit components use the same common limiter as the accepted
transaction. Newton thermal rates are evaluated at the accepted
backward-Euler state, and analytic contributions use the integrated
analytic law. The paired mobile-deposit contribution uses the
actual accepted internal transfer. The dry-deposit ground term
comes from the production deposit integrator, not from a domain
inventory difference. Interlayer transfer is measured once from
the accepted transaction; the opposite entry allows a net imbalance
to appear in the residual.

## Residuals

For each conserved quantity, let B denote cumulative inward boundary
flux, A the integral of the negative assembled spatial rate, Z the
cumulative sea removal, D the actual accepted spatial increment,
L the observed Lie increment and S the sum of the source ledger.
The transport checks are A-B (flux assembly) and D-A+Z (update).
The source residual is L-S. The mobile residual is the current
minus initial inventory minus B plus Z minus S.

The lava-deposit residual compares its inventory change against the
opposite mobile deposition and contact transfers and its own ground
heat input. The solid-exchange mass residual compares the net
deposited-minus-eroded solid mass inventory with the corresponding
integrated solid transfers. System residuals sum the corresponding
mobile and substrate residuals. Internal lava and interlayer transfers
cancel from the combined budget. Granular exchange is retained as a
net mobile contribution and separate solid mass transfers; individual
non-lava carrier processes are not further disaggregated, and there is
no independent stored granular sensible-energy inventory. The thermal
ledger is not a kinetic, potential or total thermodynamic energy balance.

The canonical checkpoint stores the configured flag and, when enabled,
the cumulative ledger and its last formatted CSV row. Continuation
requires the same flag. Existing histories must match the checkpoint
tail; a new output directory starts with the saved anchor row. Mismatched
histories are rejected rather than truncated. The enabled ledger record
and CSV schema have expanded; regenerate enabled checkpoints from the
earlier development implementation. The disabled record layout is
unchanged.

Validation requires optimized and strict builds, independent source and
combined thermal closure, on/off solution equivalence, OpenMP and restart
checks, and measured disabled-path performance.
