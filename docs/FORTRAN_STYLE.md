# Fortran source style (mandatory)

Applies to all production `src/**/*.f90` and shared `src/**/*.inc` files,
and to Fortran tests when edited. Apply equivalent documentation principles
to the C interoperability source.

## Indentation and layout

- Four ASCII spaces per lexical nesting level; **no TAB characters**, including in comments. Fortran keywords, logical constants, intrinsic logical operators and named relational operators use uppercase; identifier names retain their spelling and case.
- The indentation is **relative to the actual Fortran construct**: module-level USE/IMPLICIT/PUBLIC/PRIVATE/declarations are exactly 4 columns; module procedures and their corresponding END statements start at 4 columns; procedure declarations and top-level executable statements start at 8 columns. A multiple of four alone is not sufficient.
- For nested IF/ELSE IF/ELSE/END IF, DO/END DO, SELECT CASE/CASE/END SELECT, WHERE/ELSEWHERE/END WHERE, BLOCK and ASSOCIATE, each nested body adds exactly 4 spaces. CASE and CASE DEFAULT align with their SELECT, and statements inside each CASE are indented one additional level.
- Place a blank line before and after major IF, DO, SELECT, WHERE, BLOCK and ASSOCIATE constructs where adjacent executable statements would otherwise touch them. Keep CASE labels and ELSE branches attached to their associated construct; do not insert blank lines inside a continued statement or between a procedure's Doxygen header and its declaration.
- Apply indentation, blank-line grouping, width limits, argument packing and continuation alignment as **one coherent formatting pass**, and verify all these invariants together after every formatting change.
- Align `END IF`, `END DO`, `END SELECT`, `END BLOCK` and `END SUBROUTINE name` with their respective openers.
- Indent continued statements consistently with spaces; preserve the semantics of free-form `&` continuation and OpenMP/compiler directives.
- Separate declaration blocks, initialization, state conversion, source evaluation, admissibility checks, commit/rollback and cleanup with blank lines. Avoid stacked unrelated statements.
- Separate procedures visibly with a blank line and their own Doxygen header; use meaningful section comments rather than decorative banners inside procedures.
- No trailing whitespace. Pure formatting changes may normalize keyword/operator case but must preserve identifiers, literal values, the remaining executable tokens, floating-point expression order, runtime behavior and OpenMP directives.


## Line width and continuation policy

- Fortran executable code uses a maximum width of 120 columns.
- An existing trailing continuation marker is aligned at column 120.
- Pack as many complete arguments as will fit on each line; never split identifiers.
- Doxygen prose is wrapped at a maximum width of 100 columns.
- OpenMP directives and character literal continuations require syntax-aware handling.
- Pure layout changes must preserve all executable tokens apart from intentional keyword/operator case, and must preserve expression order.

## Mandatory Doxygen coverage

- Every source file requires a distinct Doxygen `@file`, `@brief` and
  substantive `@details` block describing its responsibility and relationship
  to the solver. Do not attach file documentation to the following module.
- Every module and program requires its own brief and detailed description:
  responsibilities, data ownership, interfaces, dependencies and applicable
  physical/numerical assumptions. Preserve the single existing main page.
- Every FUNCTION and SUBROUTINE, including PRIVATE, PURE, ELEMENTAL,
  internal and type-bound procedures and interface prototypes, requires an
  immediately preceding `!> @brief` and explicit `@details` block, and
  **one correctly directed** `@param[in]`, `@param[out]` or
  `@param[in,out]` for every dummy argument, including `this`; functions
  also require `@return`. Follow the separation of documentation levels below.
- Document every derived type and every declared variable, component and
  named constant, including local variables, as specified below.
- Shared include fragments require their own file-level details, explaining
  inclusion context, inputs and outputs, shared REAL/COMPLEX or diagnostic
  specialization, and applicable branch and admissibility conventions.
- Review existing descriptions against the actual implementation; remove
  outdated filenames, assumptions and architecture terminology. Never
  invent scientific claims or generic prose merely to satisfy a checker.

The file, declaration and signature contracts are enforced by the source
coverage checker. Semantic quality, meaningful computational comments and
scientific correctness still require review. Documentation-only changes must preserve all executable lines, preprocessor
statements and compiler directives. Separating a multi-entity declaration
into individual declarations is a source-layout change: verify that the
ordered declared entities, attributes and all other statements are unchanged.
The optional strict comparison against a Git reference remains line-based.

The Doxygen input filter demotes procedure-local declaration `!>` markers to
ordinary comment markers only in the API parser input. Doxygen otherwise
interprets these comments as additional parameter/return documentation.
The original Fortran sources, declaration documentation checked by the
static audit, module and type-member documentation, procedure headers,
and source-browser line positions remain unchanged. The header's directed
`@param` tags are authoritative in the published API; strict Doxygen
warning checks remain enabled.

## Scientific documentation and internal source comments

The source must be understandable to a reader familiar with the governing
physics and numerical methods without reconstructing the meaning of local
variables or control flow from other routines or commit history. All source
documentation and comments must be in English. The following three levels
are complementary and mandatory.

### Procedure headers: purpose and scientific meaning

- `@brief` states the physical, mathematical or numerical purpose.
- `@details` expands that purpose: describe the represented physical process
  or numerical method, governing equations, assumptions, validity limits,
  limiting cases, references and approximations where relevant. For utilities
  without a physical model, explain the mathematical or software contract.
  Document preconditions, side effects, error behavior and thread safety
  where applicable. Use Doxygen math markup when useful.
- Do not use `@details` as a step-by-step walkthrough of the executable
  implementation. Explain implementation decisions next to the corresponding
  code instead. Short helpers need a meaningful concise description, not
  artificial prose to meet a word count.
- `@param` and `@return` identify the physical or numerical meaning, units,
  representation, sign conventions, array dimensions and ownership as
  applicable. Keep the header `@param` entries and the corresponding
  declaration comments consistent. The header documents the public or
  internal procedure interface; the declaration comment documents the
  argument where the implementation uses it.

### Declaration comments and identifiers

- Every dummy argument (including `INTENT(IN)`, `INTENT(OUT)` and
  `INTENT(INOUT)`), local variable, named constant, index, temporary,
  work array, module variable and derived-type component must have an individual
  Doxygen comment starting with `!>` immediately **before** its declaration.
  The comment and declaration have the same lexical indentation. Use one
  declared entity per declaration and one blank line between documented
  declarations. Do not use trailing `!<` comments or comments after
  declarations as an alternative. Keep exactly one directed `@param` entry
  in the procedure header for each dummy argument; use plain descriptive
  Doxygen prose (no second `@param` tag) at its declaration. Document the
  argument at its actual declaration, including declarations in shared
  include fragments. The automated declaration check covers dummy arguments and derived-type
  components throughout production Fortran; the semantic review must also
  cover local variables and module-owned quantities.
- Explain the actual role and physical or numerical meaning, units for
  dimensional quantities, whether a quantity is dimensionless where relevant,
  and array indexing, representation, time level, lifetime or ownership when
  needed. Document even loop indices and scratch quantities concisely.
- Choose self-explanatory identifiers consistent with the canonical naming
  rules in [Scientific naming conventions](SCIENTIFIC_NAMING_CONVENTIONS.md).
  Prefer short conventional mathematical symbols and standard qualifiers
  when they make equations easier to read. Do not compensate for an
  obscure identifier with a comment that merely decodes an abbreviation.
- In shared include kernels, document declarations where they actually occur;
  explain the meaning of host-provided quantities in the owning scope or
  inclusion contract. Do not introduce duplicate declarations or state.

Illustrative declaration layout (not a specification of an elutriation law):

```fortran
!> Dimensionless bed-slope gravity multiplier G.
REAL(wp), INTENT(IN) :: grav_coeff

!> Conservative horizontal momentum source vector [Pa].
REAL(wp), INTENT(OUT) :: rate(2)

!> Thickness of the lower flow layer [m]
REAL(wp) :: lower_layer_thickness

!> Particle terminal settling velocity [m/s]
REAL(wp) :: particle_settling_velocity

!> Upward particle mass flux across the layer interface [kg/m2/s]
REAL(wp) :: elutriation_mass_flux
```

### Executable body: operations and reasons

- Use ordinary `!` comments immediately before logically coherent
  computational blocks, at their lexical indentation. Explain what is being
  computed and why it is necessary, rather than translating each statement
  into English.
- Explain every early exit (`RETURN`, `EXIT`, `CYCLE` or equivalent
  control transfer) in its local context: identify the physical or numerical
  condition, why further work is unnecessary or invalid, and the resulting
  output/state when relevant. A comment may cover a coherent group of
  guards only if the reason for each guard is unambiguous.
- Explain model applicability, dry or inactive states, initialization,
  state conversion, reconstruction, fluxes, source integration, intermediate
  physical quantities, limiting and regularization, admissibility,
  convergence, failure handling, state publication and cleanup as applicable.
  Identify the rationale for thresholds and limiting values, distinguish
  physical assumptions from numerical safeguards, and make the direction
  and conservation of interlayer transfers explicit where relevant.
- Explain major loops, branches and OpenMP regions, including ordering,
  worker-owned scratch data and invariants where applicable. A single
  comment can describe a coherent nested loop. Trivial assignments do not
  need individual comments when their role is already clear.
- Separate conceptual blocks with blank lines and keep comments close to
  the code they explain. Do not move essential implementation explanations
  into the procedure header, generated API or an external document.
- Review explanations against the actual code and mathematical model.
  Remove obsolete or misleading comments and historical development labels
  that do not explain current behavior. Preserve relevant scientific
  provenance. If a rationale cannot be established, record the uncertainty
  for review instead of inventing an explanation or changing the algorithm.

Illustrative guard documentation:

```fortran
! Elutriation requires an active donor layer; a dry donor cannot
! supply particles to the receiving layer.
IF (lower_layer_thickness <= dry_thickness_threshold) RETURN
```

The example illustrates comment placement, not a prescribed dry-state test.
Use the actual condition and output contract of each implementation.

### Review and acceptance

Review the complete procedure, not only its header. A passing Doxygen or
style check is necessary but does not establish semantic clarity. Check
that every declaration is individually documented, every nontrivial
computational block and early exit is explained, and the header describes
the science rather than the implementation sequence. Apply the same
principles to private routines, shared REAL/COMPLEX kernels and tests in scope.

Keep documentation-only changes separate from identifier renames where
practical. For documentation-only revisions use the executable comparison
described below. For renames, audit declarations, references, callers and
shared kernels, and verify that the diff changes only the intended names
and comments; preserve expression order, literals, formulas, interfaces
unless deliberately renamed, and OpenMP behavior. Run the relevant builds
and regressions. Do not change physics or numerical methods as part of this
readability work.

## Checks

The repository provides `python3 TESTS/TEST_SOURCE_DOCUMENTATION/check_documentation.py`
for Doxygen contract checks: distinct file-level briefs/details for Fortran,
include fragments and C; declaration briefs/details, argument names/directions,
function returns, derived-type headers and Doxygen component comments.
Use `--check-against-git REF` to require an unchanged source inventory and
compare comment-stripped executable lines, including indentation, continued
character literals, preprocessor and compiler directives, and C source.
This comparison is intended for documentation-only revisions, not formatting
or numerical changes. The complementary `python3 tools/docs/check_fortran_style.py src/` checks four-space indentation, TABs and trailing whitespace. Run `python3 tools/docs/check_fortran_style.py --structural-report src/` to collect **non-failing, conservative** warnings for mismatched DO/IF/SELECT/WHERE block indentation. This heuristic intentionally does not rewrite source and may miss or misclassify continued statements; review its findings against the Fortran control-flow structure before editing. The original production sources received an initial whitespace-only normalization pass. The documentation suite invokes the style checker over `src/` on every run. Subsequent semantic reviews must still verify true lexical nesting, blank-line grouping and full Doxygen completeness; a multiples-of-four check alone does not prove these.

The published Doxygen API uses a single `@mainpage` from
`src/IMEX_SfloW2D.f90`, extracts documented private procedures,
checks incomplete parameter documentation and **fails the Pages build
when Doxygen emits a warning**. The Doxygen input includes Fortran and C source, the explicit API guide and
a generated page for shared Fortran include kernels, not GitHub README files.
The generated page derives descriptions and owning compilation units from
source headers and the actual INCLUDE graph, with source links pinned to the
selected revision. It does not parse include fragments as independent routines.
MathJax renders equations in HTML without requiring a LaTeX toolchain.
For a local Doxygen build, first generate the shared kernel reference:

```sh
python3 tools/docs/build_shared_kernel_reference.py --repo . \
  --revision "$(git rev-parse HEAD)" --output build/doxygen-shared-kernels.md
doxygen template.doxy
```
Document procedure arguments once in the header. Use preceding `!>` comments
for local declarations and ordinary `!` comments for executable-body notes.
Do not use `!>` for implementation notes or duplicate argument documentation.
The independent source coverage checker still protects declarations that
Doxygen may not extract.
Run `python3 -m unittest discover -s tools/docs -p 'test_doxygen_policy.py'`
to verify publication settings and `python3 tools/docs/test_source_documentation.py`
for the source-header, executable comparison and shared-kernel generation tests.

Formatting is not an opportunity to alter formulas or the Lie algorithm.

## Official Fortran formatter: Codee Formatter

[Codee Formatter](https://www.codee.com/codee-formatter/) is the official
formatter for Fortran source in this repository. Its configuration is maintained
in the root-level [`codee-format`](../codee-format) file. This guide remains
authoritative where formatter options cannot express the complete convention.
The earlier fprettify experiment has been retired.

### Automated formatting rules

- Four ASCII spaces for every lexical nesting level and continuation indent.
  The indentation must match the actual Fortran construct, not simply be a
  multiple of four.
- Maximum free-form width: 120 columns. Align trailing continuation `&`
  markers at column 120, subject to manual review for special constructs.
- **Uppercase Fortran keywords** (`MODULE`, `SUBROUTINE`, `IF`, `END IF`),
  logical constants (`.TRUE.`), logical operators (`.AND.`) and named
  relational operators (`.EQ.`). Preserve identifier names and their case.
- No more than **one consecutive blank line**; exactly **one blank line between
  procedures**; no extra blank lines at the beginning or end of a file.
  This is implemented with `ConsecutiveEmptyLines`.
- Remove trailing whitespace and retain a final newline. Preserve the current
  choices for declaration syntax, operator spacing and numerical notation.

### Using Codee Formatter

After installing Codee Formatter, inspect the resolved configuration from the
repository root:

```sh
codee format --config codee-format --dump-config
```

Confirm `IndentSize: 4`, `ColumnLimit: 120`,
`AlignAmpersandToColumnLimit: true`, `Casing.Keywords: Uppercase`,
`ConsecutiveEmptyLines.MaxToKeep: 1` and
`ConsecutiveEmptyLines.BetweenProcedures: 1`.

Preview the result on a copy instead of changing the repository immediately:

```sh
cp src/numerics/source_registry_2d.f90 /tmp/source_registry_2d.f90
codee format --config codee-format /tmp/source_registry_2d.f90
diff -u src/numerics/source_registry_2d.f90 /tmp/source_registry_2d.f90
```

Codee is the standard formatter for new or deliberately formatted source, **not
authorization to reformat all existing files at once**. Keep formatting changes
in reviewable groups; avoid unrelated formatting in numerical fixes. Verify a
second format pass makes no further changes and inspect every diff for unchanged
identifiers, literals, physical formulas, floating-point evaluation order,
preprocessor constructs, character continuations, Doxygen header adjacency and
OpenMP directives. Run the existing style/documentation checks, builds and
affected numerical regressions after formatting.

Codee's blank-line rules only control consecutive empty lines and separation
between procedures. They **cannot** identify conceptual sections in scientific
algorithms. Continue to place one blank line between declarations,
initialization, conversion, source evaluation, admissibility checks,
commit/rollback and cleanup when appropriate. Maintain the previously required
blank-line grouping around major control-flow constructs without separating
CASE/ELSE labels from their constructs or Doxygen headers from procedures.
Doxygen coverage, Doxygen line wrapping at 100 columns, lexical correctness
and scientific invariants require dedicated checks and human review.

The formatter is not an automatic CI rewrite step; retain the existing style
and Doxygen checks. Do not make formatting mandatory for every pre-existing
file until representative modules and idempotence have been validated.

## Canonical names and scientific ownership

The authoritative identifier vocabulary is defined in
[Scientific naming conventions](SCIENTIFIC_NAMING_CONVENTIONS.md).
Apply it to local variables, procedure interfaces, derived types and shared
REAL/COMPLEX kernels. Use short scientific symbols and consistent qualifiers,
not expanded English names that obscure mathematical expressions.

- Give the same physical quantity the same name through producer, caller
  and callee when meaning, units, representation and time level are identical.
- Preserve established external data contracts and distinguish primitive
  indices from conservative equation indices.
- Name each owned configuration by its domain. A kernel-local `config`
  is reasonable when the procedure is exclusively about one explicitly typed law.
- Never conflate different representations, physical quantities or states.
- Renames must preserve expressions, evaluation order, mathematical constants,
  NAMELIST compatibility and physical thresholds.
