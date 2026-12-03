# Keim vertical-profile acceptance — December 2026

## Decision

Close the implementation phase for the supported one-dimensional,
single-layer dilute moving air-particle closure. Retain the current
advective moments, equilibrium velocity and concentration profiles,
smooth thin-layer blend, quadratic resistance and frozen-coefficient
mass/normal-momentum characteristic approximation. No artificial
energy correction is introduced. The final representative wet/dry
solver integration at 22e5be48 was reported successful by the maintainer;
the run identifier was not provided. This record does not assert
general field-scale validation or lift production configuration checks.

## Evidence

| Study | Evidence and tested revision | Result |
| --- | --- | --- |
| Generator and runtime | [46596967135](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46596967135), 77da2a4; [46606230347](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46606230347), 9526bfa | Sampled inverse coverage and branch-local REAL/COMPLEX consistency |
| Offline energetic parameter study | [46883588893](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46883588893), a98e21c | 900 attempted; 593 admissible; 307 outside basal limit |
| Homogeneous columns | [46924276780](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46924276780), b329a40 | 48 trajectories; four states; one excluded by conservative safety margin |
| Smooth spatial identity | [46956279331](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46956279331), da801f5 | 90 raw/table checks |
| S1 depth perturbation | [47052418258](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47052418258), 3d330ad | 18 trajectories |
| S2 velocity and S3 composition perturbations | [47167487572](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47167487572), 8f8c5d0 | 36 trajectories and 3 dense-output S1 repeats |
| W1/W2 thin activation and columns | [47183495933](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47183495933), 58d48ee | 396 local states, 1944 derivative records, 63 trajectories |
| Final wet/dry check | 22e5be48; maintainer report | Representative compact patch; ordinary solver integration checks |

Run links identify historical executions; artifacts may expire. See the
[fixed pre-consolidation roadmap](https://github.com/demichie/IMEX_SfloW2D_dev/blob/22e5be48b12267cbb18455931f693561465eaf52/docs/VERTICAL_PROFILES_ROADMAP.md)
for full experimental definitions, formulas and implementation milestones.

## Scientific conclusions

The numerical momentum map is consistent with the normalized velocity
and concentration moments. Geometrical and Favre velocities differ
in stratified states. Raw and tabulated profiles were compared separately,
and homogeneous trajectories recover the backward-Euler source integration.
Smooth wet spatial runs show approximately first-order convergence of
the cumulative energy residual under refinement; local residuals also
depend on spatial differentiation and output sampling.

The kinetic energy $K=h\langle\rho f^2\rangle U^2/2$ and flux
$F_K=h\langle\rho f^3\rangle U^3/2$ are diagnostics. The third moment
is not prognostic. In a homogeneous column with fixed inventories the
kinetic loss rate is $K_P\tau_b$, where $K_P$ is the derivative with
respect to momentum at fixed inventories. The assumed full-profile
stress transfer $\mathcal D$ need not equal that loss. In sampled
strong-stratification columns the signed loss residual
$K_P\tau_b-\mathcal D$ can be substantial (approximately half the
kinetic loss in some tested trajectories). This is a closure limitation,
not a numerical instability.

For smooth isothermal flat-bed states with model hydrostatic energy H,
the diagnostic budget is $E_t+(F_K+2HU)_x=-K_P\tau_b+R_{sp}$,
where $E=K+H$. H represents the bulk hydrostatic closure rather than the
true stratified vertical potential. The spatial closure residual persists
under refinement, whereas the numerical residual decreases.
At the finest tested S1/S2/S3 grids its integrated absolute magnitude
for full Keim was about 10.7, 24.8 and 8.8 J/m, respectively
(0.12%, 0.27% and 0.10% of corresponding regional friction work).
These ratios depend on amplitude, time and control volume; they are not
universal bounds. The diagnostic sampling study used up to 129 snapshots
and demonstrated the need to distinguish postprocessing error from solver
error. The thin-layer reference uses actual blended local profiles;
a full-profile shear-transfer diagnostic is not assigned to partially
activated states. No smooth identity is applied at dry fronts.

## Remaining scope limits

The supported solver setup requires dilute air-particle flow, matching
fixed quadratic resistance in a positive Newton group, no slope
correction, no additional gases or other optional physical sources,
and one one-dimensional layer. Above h_min, all table axes and coupled
basal concentration bounds must hold. Full characteristic derivatives,
nonuniform coupled-layer modes, multidimensional flow validation, other
source treatments, Cerminara and Biagioli activation and realistic
field calibration are separate future developments. No further parameter
sweep is required for this implementation phase.

## Reproduction and maintenance

The study scripts are retained in
[TESTS/TEST_VERTICAL_PROFILES](../../TESTS/TEST_VERTICAL_PROFILES/README.md).
The six completed study workflows are preserved in Git history at
[22e5be48](https://github.com/demichie/IMEX_SfloW2D_dev/tree/22e5be48b12267cbb18455931f693561465eaf52/.github/workflows).
Permanent transport and wet/dry regressions remain in the existing
solver integration workflow, alongside standalone generator and cell
regressions. Historical evidence applies to its original revision;
the consolidation commit requires ordinary regression verification.
