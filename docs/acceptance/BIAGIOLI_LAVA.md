# Biagioli analytic lava and deposit acceptance

**Scientific scope:** complete within the restricted single-layer pure-lava
configuration defined in the [unified lava roadmap](../LAVA_VERTICAL_PROFILES_AND_THERMAL_ROADMAP.md).
This record distinguishes reported pass/fail evidence from measured values.

| Revision | Evidence | Result |
| --- | --- | --- |
| `966c61b` | L1/L2 four ordinary workflows | Maintainer reported PASS |
| `5afc431` | L3 four ordinary workflows | Maintainer reported PASS |
| `fffd2e1` | Cell physics and numerical regressions, fixed C1 and C2 | Maintainer reported PASS |
| `3e565be` | Cell physics and numerical regressions; Solver integration and OpenMP validation, including S1 | Maintainer reported PASS |

The final S1 run follows the exact seven-trajectory matrix in Section 8
of the roadmap. The following entries are **accepted bounds**, not
measured values extracted from CI artifacts:

| Gate | Accepted criterion | Reported result |
| --- | --- | --- |
| C1/C2 depth/mass | Relative error <= 1e-10 | PASS |
| C1/C2 temporal convergence | Reduction factor >= 1.8 on both refinements | PASS |
| C1/C2 temperature at finest step | <= 1% of reference temperature change | PASS |
| C1/C2 external heat budget | <= 0.2% of reference external heat losses | PASS |
| S1 closed-domain mass | Relative error <= 1e-8 | PASS |
| S1 spreading and dry deposit cooling | x95 advance >= 4 m; positive, stationary deposit cools without mobile flow | PASS |
| S1 nested-grid thickness | Fine-pair L1 <= 5%; no deterioration beyond 0.1 percentage point | PASS |
| S1 nested-grid front / sensible energy | x95 difference <= 4 m; energy difference <= 1% of initial excess heat | PASS |
| S1 OpenMP and restart | 1e-10 relative to reference field magnitude, absolute floor 1e-12 | PASS |
| S1 admissibility and output | Finite admissible inventories, positive timesteps, consistent deposit temperature | PASS |

The successful-run logs and S1 `summary.json`/CSV files have not been
provided for archival in this record; numerical values and Actions run
identifiers are not inferred. The earlier failed S1 run identified a
floating-point residue in completely immobilized cells; the correction
in `3e565be` transfers the full conservative energy inventory exactly
and retains the original admissibility checks and acceptance thresholds.

The fixed S1 regression is prepared by [prepare_biagioli_s1.py](../../TESTS/TEST_VERTICAL_PROFILES/prepare_biagioli_s1.py).
A subsequent local S1 run reported a near-dry D19 transaction rejection
at 152.25 s. A standalone floating-point reproduction demonstrates a
false rejection after a saturated rate acquires a roundoff safety margin.
The targeted source transaction correction retains the physical donor limits
and the fixed acceptance protocol; confirmation on the failing local run
and the ordinary workflows is required. No extra scientific case is required
after the fixed gates pass. This is numerical/implementation acceptance,
not field calibration or validation of unsupported physics.

The single-fissure extension and separate Etna application are not part of
this no-injection acceptance record. Their compilation and execution must
be verified separately; see Section 9 of the unified lava roadmap.

The permanent geometric bottom-source closure supersedes the earlier
active-area formulation. It does not change the ordinary-cell thermal
integration or the no-injection S1 acceptance criteria. The Etna startup
failure requires verification after the source-cell correction; the
thin-deposit failure witness is retained.

### Full Etna application observation

The user reported that the optimized eight-thread Etna-Biagioli
application completed 3600 s after the conservative Newton robustness
changes on `72c3762`; numerical Actions were reported successful.
The supplied run used changing terrain rather than the checked-in
fixed-terrain example. Post-processing the native 61 output times
showed a maximum relative combined mobile/deposit mass discrepancy of
approximately 6.4e-15 against the 6048 m3 injection, no boundary
contact, and consistent bed projection. This is application evidence,
not a new independent external heat-budget acceptance. The thermal
inventory decrease alone cannot establish closure: the cumulative
accepted atmospheric and ground exchanges are still required.
