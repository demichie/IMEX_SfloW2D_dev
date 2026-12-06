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

First profile and tune the accepted mixed-gas Keim workload as an
independent pre-MPI task ([vertical profile performance](ROADMAP_HPC.md#vertical-profile-performance)).
Follow the remaining [HPC roadmap](ROADMAP_HPC.md): local domains and explicit halos,
active rectangular tiles, MPI decomposition, hybrid MPI/OpenMP I/O and
then performance tuning. Preserve canonical state and numerical behavior.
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

## Scientific source documentation review

Audit reference: `0ddadecca1d5c08558d557fc818feec1132123fd`.
The initial screening of the Makefile source inventory identified 100
Fortran files, 49 include fragments and one C interoperability source.
No Fortran file had an explicit file-level Doxygen block; 275 of 766
heuristically detected procedure declarations (including interface
prototypes) had an explicit details tag. These counts are screening
indicators, not a semantic quality assessment.

Apply the detailed [Fortran documentation standard](FORTRAN_STYLE.md)
in dependency-coherent groups: main program/core/state; numerical
integration and source execution; geometry/spatial operators; physical
laws and sources; vertical profiles; I/O and stochastic modules.
Review shared include fragments with their callers. Document the C
interoperability source as well. Explain major computational blocks,
physical assumptions, equations, numerical safeguards and data ownership;
correct stale descriptions. Preserve existing accurate documentation.
After the source review, extend coverage checks and verify that the
published Doxygen reference makes the shared kernels accessible without
misrepresenting them as independent procedures. Retain the single
main page and strict warning policy.

Acceptance: review every tracked production source, preserve executable
lines and directives against the audit reference, pass source/style
checks and the strict Doxygen build. Do not change solver physics,
numerical methods or formatting in this documentation-only activity.
Progress of the source review (Makefile inventory, 150 files):
- D1 (34 files), D2 (10 files), D3 (7 files): reviewed; source and
  documentation Actions reported successful by the maintainer.
- D4 (63 files): reviewed, including 20 rheology files and 43 remaining
  physical source and shared-kernel files. Reference: `604ebde`.
  Comment-only comparisons and procedure-tag screening performed;
  source and documentation Actions reported successful by the maintainer.
- D5 (31 files): reviewed, including profile moment kernels, Biagioli,
  Keim, the inactive Cerminara prototype, table generation, interpolation
  and conservative inversion. Reference: `0851c66`.
- D6 (5 files): reviewed, including stochastic evolution, input/output,
  checkpoint handling and the C output-path interoperability source.
  Reference: `eee9805`.
  Source and documentation Actions for D5/D6 were reported successful by
  the maintainer at `92bfd8f`.
- D7: file and declaration coverage contracts, optional source comparison
  including C, generated shared-kernel reference and publication checks
  implemented. Six focused helper tests passed locally; full repository
  acceptance and strict Doxygen publication on the D7 revision remain pending.

All 150 inventory files have undergone the source documentation review.
A preliminary scan of the 100 Fortran files found explicit details tags for
all 866 detected module, program and procedure declarations. The strict
checker independently verifies distinct file and entity blocks and signatures.
For final acceptance dispatch the static audit with `documentation_reference`
set to the full audit reference above, and run the documentation publication
workflow on the same D7 revision.
This is a documentation milestone, not an extension of the scientific
validation domain of any physical closure. The final repository-wide
coverage, signature and executable-line checks remain part of acceptance.

## Development discipline

Audit complete dependencies before editing; preserve physical laws,
conservation, dry handling, numerical evaluation order, REAL/COMPLEX
consistency and OpenMP thread safety. Keep one authoritative representation
and use coherent implementation/verification blocks. Do not silently
change a physical closure or accepted scientific tolerance. Move completed
work to the architecture reference and record evidence in the verification
document. Keep this roadmap focused on outstanding work.
