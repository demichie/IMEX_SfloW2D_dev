# Repository documentation

| Document | Purpose |
| --- | --- |
| [Current architecture](CURRENT_ARCHITECTURE.md) | Single consolidated reference for implemented functionality, ownership and current physical/numerical contracts |
| [Development roadmap](IMEX_SfloW2D_Development_Roadmap.md) | Outstanding priorities and application checks |
| [Physical-model roadmap](ROADMAP_PHYSICAL_MODELS.md) | Outstanding coupled-layer, vertical-profile and thermal scientific developments |
| [HPC roadmap](ROADMAP_HPC.md) | Local domains, tiles, MPI and future scalability work |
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

Historical development reports and raw evidence remain accessible at the
[immutable pre-consolidation revision](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/docs).
They apply to the exact recorded revisions, not to the current solver.
Do not restore retired algorithms, interfaces or restart formats merely
to reproduce a historical implementation.
