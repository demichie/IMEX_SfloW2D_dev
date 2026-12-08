# GitHub Actions: manual checks and release automation

Ordinary pushes, pull requests and tag creation **do not** trigger Actions.
Existing workflows remain independently available through **Actions → Run
workflow** (`workflow_dispatch`), including build-only and performance runs.

Publishing a **stable GitHub Release** starts
[Validate and publish a release](workflows/release.yml) automatically
(`release: published`). This workflow uses the existing validation and
publication workflows through `workflow_call`, rather than maintaining
duplicate test implementations.

## Active workflows

| Workflow | Purpose | Activation |
| --- | --- | --- |
| [Build (optimized and debug)](workflows/build-only.yml) | Compile selected optimized or strict-debug profile; no tests | Manual |
| [Static source and documentation audit](workflows/fortran-dependency-audit.yml) | Fortran dependencies, source Doxygen/style checks, acceptance contracts and release-archive inventory | Manual; reusable on release |
| [Cell physics and numerical regressions](workflows/physics-regressions.yml) | State, source and spatial regressions with separate logs | Manual; reusable on release |
| [Solver integration and OpenMP validation](workflows/solver-validation.yml) | Optimized/strict-debug builds, `make check`, restarts, source budgets and mandatory two-layer Etna; optional 1/2/4-thread and extended two-layer tests | Manual; extended checks enabled on release |
| [Compact-front compiler diagnostics](workflows/compact-front-diagnostics.yml) | Focused O0/O2/O3/Ofast accepted-state and face comparison; observers must preserve production trajectories | Manual only |
| [Vertical profile generator](workflows/vertical-profile-generator.yml) | Optimized/debug generator, table and runtime regression suite | Manual only |
| [Vertical profile benchmark](workflows/vertical-profile-benchmark.yml) | Standalone interpolation and inversion performance on validated inputs | Manual only |
| [OpenMP performance benchmark](workflows/lie-openmp-benchmark.yml) | Dedicated end-to-end timing and CPU resource measurements | Manual only |
| [Publish documentation (MkDocs + Doxygen)](workflows/publish-documentation.yml) | Strict MkDocs and Doxygen build, Pages deployment and diagnostics | Manual, or after release validations |
| [Publish Docker image to GHCR](workflows/docker_create_publish.yml) | Local container solver smoke test, GHCR publication, digest verification and provenance attestation | Manual, or after release validations |
| [Validate and publish a release](workflows/release.yml) | Verify tag, run all three suites, build and upload source/example archives, then publish Pages and GHCR | Automatically on a published stable release |

## Stable-release gate

A release is eligible for automatic publication only if it is **not a
prerelease** and its version-like tag resolves to **the current `master`
HEAD**. This prevents the `latest` container tag and public documentation
from silently reverting to a previous commit.

1. Publish the GitHub Release for a tag at the currently selected `master`
   commit (for example `v1.2.3`). Creating a tag without publishing a
   Release does not start the pipeline.
2. Audit, physics regressions and optimized/strict-debug solver integration
   run on the **release tag SHA**. Extended two-layer and end-to-end OpenMP
   checks are enabled for stable releases.
3. Only after all validation succeeds, create the versioned source and
   Examples archives with a SHA-256 manifest, and attach them as release
   assets.
4. Only after archive validation succeeds, publish MkDocs/Doxygen and the
   tested container with `latest`, `sha-<full-commit>` and a version tag.
   Docker provenance attestation uses the pushed digest.

The solver integration matrix runs independent regressions after an earlier
regression fails, provided compilation succeeded and the job was not
cancelled. Individual failures remain fatal to the workflow; no test is
marked as allowed to fail. The Keim comparison requires successful profile
transport setup and validation.

A failed gate or regression blocks both publication jobs; an already
published GitHub Release is **not** automatically withdrawn. Review its
status before promoting it as a validated scientific version.

## Manual publishing and previews

The two publishing workflows still support manual dispatch on `master`.
For a different branch or tag, they perform a build-only preview and do
**not** deploy to Pages or push GHCR. Manual publication is an explicit
maintainer decision; unlike the release pipeline it does not invoke CI
automatically. All outcomes belong to their exact tested SHA.

Doxygen is generated with strict warning failure and private procedures
visible. It includes the C interoperability source and a generated shared
Fortran kernel reference. The static source audit checks file and declaration
briefs/details, procedure arguments, function returns, derived types and
components, and generates the shared-kernel page to check the INCLUDE graph.

The documentation workflow also renders the [development progress inventory](../docs/development-progress.json)
as an SVG asset and a complete milestone reference page in the published site.
The root README embeds this asset and links to the reference page on GitHub
Pages; both represent the last successful documentation deployment.
Manual previews render their own asset without updating the public image.
No bot commit, additional workflow, repository write permission or personal
token is needed. Update milestone states in the inventory in the same commit
as the relevant roadmap/evidence change, then publish documentation normally.

For a documentation-only revision, the optional `documentation_reference`
input of **Static source and documentation audit** accepts a full Git commit
SHA. The workflow fetches that reference and checks that all Fortran, include
and C source paths and comment-stripped executable lines are unchanged.
Leave the input empty for normal development and release validation.

## Permissions

All validation workflows use read-only repository permissions. The release
orchestrator grants `contents: write` only to the archive-upload job,
`pages: write` and `id-token: write` only to website publication, and
`packages: write`/`attestations: write`/`id-token: write` only to container
publication. No repository secrets or personal tokens are required.

## Verification coverage

The [verification plan](../docs/VERIFICATION_AND_VALIDATION.md) defines
current scientific requirements, executable tests and remaining gaps.
The active runner inventory is checked by
`TESTS/ACCEPTANCE/test_plan_inventory.py`. The current ordinary
generator and solver-integration workflows retain the restricted
vertical-profile regressions, while the independent generator and
benchmark workflows cover their respective scopes. Completed scientific
studies remain reproducible from the scripts in
`TESTS/TEST_VERTICAL_PROFILES/`; previous workflow definitions and
dated results are available through the pinned evidence in the
verification document. Historical observer programs are not current
executable validation coverage.
