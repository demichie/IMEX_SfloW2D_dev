# Finite-time spatial verification

The fixed closing campaign exercises the ordinary production solver with
uniform vertical profiles and no exchange, rheology or thermal source laws.
It reuses the conservative fixture/launch code from TEST_LIE_CONVERGENCE
and the checksum-checked independent KT spatial core. No raw-stage observer
or alternate integrator is introduced.

| Family | Cases |
| --- | ---: |
| Smooth, one-cell and parabolic lakes, 1D/2D and all slope/curvature combinations | 24 |
| Constant-density Q1 and constant-pressure flat multicomponent equilibria | 20 |
| Signed translating material contacts in x/y, three x resolutions and one y resolution | 16 |
| Ritter dry-bed release, three refinements | 3 |
| One-dimensional inclined excavation, all slope/curvature combinations | 4 |
| Seeded rough, drainage, compact and inclined compact fronts, slope off/on | 8 |
| Mixed-Hessian moving and stationary cases, all slope/curvature combinations | 8 |
| Axial and oblique ramp and their quarter turns | 4 |
| Circular dry-exterior expansion, three refinements | 3 |
| Total | 90 |

The same cases run with actual one/four-thread teams in both build profiles.
Require identical parsed conservative fields and accepted timestep histories.
The runner retains inputs, output fields, logs, accepted times and individual
failure reports, and continues the fixed matrix when a case fails.

The current state supports a liquid carrier with solids or a gas carrier
with solids and additional gases. A separate prognostic liquid component
inside a gas carrier is not present in the canonical layout or mixture
closure; that historical three-phase fixture is outside the current model,
not a waived test for a supported component. The seeded full-solver cases
use square cells as required by CELL_SIZE; the existing spatial unit driver
retains the rectangular-grid checks. A constant datum shift avoids DEM
clipping without changing slopes or thickness.

The finite-time curvature reference follows the operator selected for these
single-layer, uniform-profile, fixed-bed fixtures without source boundaries
and with explicit curvature in group zero. When slope correction and
curvature are both enabled, [face_reference.py](face_reference.py) uses
the pinned KT core with its Hessian source disabled. It lifts the cell
velocities into three dimensions and projects them onto the neighbouring
tangent planes using the independent KT mass flux. Wet pairs use a centred
split and wet/dry pairs use the donor. Only internal faces contribute.
Curvature without slope correction retains the cell Hessian reference.
The model selection is determined by the fixture settings, independently
of the solver output. The pinned core and its checksums remain unchanged.

The previously fixed scientific thresholds are retained: 32768 binary64
epsilons for closed inventory and component/temperature bounds, times the
accepted step count for independent finite-time conservative field
comparisons. The material stationary pressure/density cases use the
original unmultiplied equilibrium limit. Contacts use the isolated
480 m domain, analytical pulse L1 <= 0.1 and Linf <= 0.3, refinement
ratios < 0.9. Ritter uses mean thickness error <= 0.12 m,
scaled momentum error <= 0.15 and refinement ratios < 0.9. Excavation
requires the original roundoff uphill-mass bound and downslope acceleration.
Circular absolute fourth harmonic <= 0.04 and finest/coarsest evolution
harmonic <= 1; quarter-turn and mixed-curvature checks retain their
original limits. The independent spatial trajectory uses the actual
accepted time sequence, respecting the current CFL/positivity cap.
The scalar contact reference uses forward Euler with fixed accepted steps.
Conservation checks apply to final accepted fields; existing face-level
and Gate-H step-by-step tests remain in force. This suite does not claim
raw-stage or universal multi-physics coverage.

Run from the root with an already built solver and NumPy/SciPy:

    SPATIAL_EVOLUTION_WORK_DIR=/tmp/imex-spatial-evolution \
      sh TESTS/TEST_SPATIAL_EVOLUTION/run_test.sh src/IMEX_SfloW2D

Use a fresh work directory. Both profiles run in the existing manual
solver integration workflow. Do not relax criteria to obtain a pass;
investigate reference-policy differences and production defects separately.

## Focused compact-front compiler diagnostics

The manual **Compact-front compiler diagnostics** workflow runs the unchanged
matrix fixture with O0 (strict checks), O2, O3 and the production Ofast flags.
It reuses the Gate-H accepted-state observer and compiles an additional
observational face object outside the production source tree. No solver
checks or physics are changed. All three runs use one thread and the
original output schedule. State-only observations must preserve the exact
production final field and accepted times. Face observations are compared
only if their entire observed trajectory also agrees exactly with the
state-only observer. The comparison artifact contains the per-step maximum
normalized differences, first detectable differences, face traces and
independent Python trajectory comparisons. The 64-epsilon diagnostic marker
locates amplification; it is not an acceptance criterion. The ordinary
90-case verification matrix and its scientific thresholds remain unchanged.

The common HP transport-depth selector applies the existing dry thickness
threshold before the CFL and conservative face-map evaluations. Thus a
selected dry endpoint has exactly zero depth, while the independent eta
and cell-path geometry remain unchanged. The spatial unit driver checks
sub-threshold, threshold and wet boundary traces in all four HP modes.

At a prescribed Dirichlet or lateral-source face, the original boundary
thickness is selected directly, independently of the HP reconstruction mode.
Do not recover prescribed thickness by subtracting the bed elevation from
eta: near the dry threshold that cancellation can change the classification.
The wet boundary test also checks exact preservation of prescribed thickness.
