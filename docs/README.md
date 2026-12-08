# Repository documentation

| Document | Purpose |
| --- | --- |
| [Current architecture](CURRENT_ARCHITECTURE.md) | Single consolidated reference for implemented functionality, ownership and current physical/numerical contracts |
| [Development roadmap](IMEX_SfloW2D_Development_Roadmap.md) | Outstanding priorities and application checks |
| [Physical-model roadmap](ROADMAP_PHYSICAL_MODELS.md) | Outstanding coupled-layer, vertical-profile and thermal scientific developments |
| [HPC roadmap](ROADMAP_HPC.md) | Local domains, tiles, MPI, portable GPU offloading and scalability work |
| [Development progress inventory](development-progress.json) | Stable milestone IDs, status and references used by the README progress map |
| [Verification and validation](VERIFICATION_AND_VALIDATION.md) | Current scientific requirements, test coverage, acceptance protocols and evidence |
| [Two-layer hyperbolicity](TWO_LAYER_HYPERBOLICITY.md) | Detailed mathematical analysis and conditional characteristic bounds |
| [Conservation diagnostics](CONSERVATION_BUDGET_DIAGNOSTICS.md) | CSV schema, units, restart and residual definitions |
| [Adding a rheology](ADDING_A_RHEOLOGY_MODEL.md) | Source extension guide |
| [Fortran style](FORTRAN_STYLE.md) | Mandatory Fortran style, scientific procedure documentation, declaration comments, naming and executable-body comments |
| [Scientific naming conventions](SCIENTIFIC_NAMING_CONVENTIONS.md) | Authoritative vocabulary of scientific identifiers, standard qualifiers and migration rules |

The architecture reference covers completed features. Implementation
details belong beside the code; the roadmaps contain only future work.
The [website](website/index.md) and [published user manual](https://demichie.github.io/IMEX_SfloW2D_dev/)
describe available physics, setup, output and visualization.
[Doxygen](doxygen/mainpage.md) is the developer API reference.
The [examples](../EXAMPLES/) document their runnable configurations;
[Actions](../.github/ACTIONS.md) describes validation and publication.

## Development progress map

The machine-readable [inventory](development-progress.json) is a compact
status index of the architecture, verification evidence and agreed
roadmaps, not an independent specification or a list of new requirements.
Each group contains items of the form `[id, label, status, source]`.
Source keys resolve through the top-level `sources` mapping to the
authoritative documents. Keep IDs stable; use the existing HPC phase IDs
for the HPC milestones. Update the inventory when a milestone changes
state in the relevant roadmap or acceptance record. Do not infer completion
from a commit count or passing CI alone.

The states are `completed` (implemented and verified within its documented
scope), `next` (the next selected milestone, not yet in progress),
`in_progress`, `validation` (additional scientific assessment remains),
`planned` and `suspended`. Completion is the unweighted count of
completed milestones divided by all nonsuspended milestones. It is not
a measure of engineering effort, physical validity or production readiness.
Future model extensions requiring a separate scientific decision are
not counted as active milestones. Cerminara remains suspended and not
selectable; its tile is excluded from the denominator.

Generate a local SVG from the repository root with Python 3 (standard
library only):

```bash
python tools/docs/build_development_progress.py --output build/development-progress.svg
```

The existing documentation publication workflow generates the public
SVG and the [complete milestone reference](https://demichie.github.io/IMEX_SfloW2D_dev/development-progress/) from the selected revision. The README uses the published asset and links
to the reference page; no generated figure or page is committed back to the
source branch. Each milestone reference links to its source at the published
revision.

Historical development reports and raw evidence remain accessible at the
[immutable pre-consolidation revision](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/docs).
They apply to the exact recorded revisions, not to the current solver.
Do not restore retired algorithms, interfaces or restart formats merely
to reproduce a historical implementation.
