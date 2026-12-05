# Lie temporal convergence

This fixed verification matrix uses the ordinary solver executable and
conservative snapshots. No changes to the production time integrator are
required. All cases retain the actual accepted timestep history.

| Family | Methods and reference |
| --- | --- |
| Quadratic drag | Explicit Euler, backward Euler (Newton), exact analytic; exact continuum and discrete scalar maps |
| Coupled viscous drag and cooling | One Newton group; independent unsplit ODE and coupled backward-Euler map |
| Split viscous drag and cooling | Two exclusive analytic groups; independent unsplit ODE and ordered exact subflows |
| Spatial transport and quadratic drag | Group zero and positive explicit group; independent KT spatial residual plus unsplit ODE, and independent discrete maps |
| Paired layers | Settling followed by analytic Chezy drag; independent unsplit conservative ODE, slack packing and no elutriation |

The paired case is a smooth settling/drag trajectory, not a new calibration
or a replacement for existing elutriation, dry-layer and packing-limit tests.
The isolated columns have one cell and therefore no active spatial axis.
The spatial case is fully wet, fixed-grid, isothermal and has a nonuniform
initial state. It distinguishes the two source evaluation times.

Use 8/16/32/64 fixed timesteps (16/32/64/128 for spatial transport).
Require decreasing scaled infinity-norm error and observed orders between
0.8 and 1.2 for the last two refinements of each first-order trajectory.
The analytic quadratic case instead requires scaled errors below 2e-10.
The independently solved ODE references use DOP853 at relative tolerances
2e-10 and 2e-12 with scaled absolute tolerances one hundred times smaller;
their difference must be less than 1% of the finest production error.
Discrete explicit/analytic source-only maps use 2e-10. The Newton trajectory
map check allows 5e-5 for accumulation of the production 1e-5 nonlinear
residual tolerances; it is separate from the temporal-order criterion.
The spatial split-map check uses 2e-8. Conservation/constant-temperature
checks use 5e-10, including the residual carrier inventory. Conservative
ASCII input and output now retain binary64 round-trip precision; no extra
allowance for the obsolete decimal output quantization is used.
These are new predeclared test criteria, not replacements for existing gates.
Compare selected cases with 1 and 4 threads, with dynamic teams disabled,
and retain solver-reported thread counts. Require identical parsed conservative
values in these same-build comparisons.

Run from the root with an already built solver and NumPy/SciPy:

    LIE_CONVERGENCE_WORK_DIR=/tmp/lie-convergence \
      sh TESTS/TEST_LIE_CONVERGENCE/run_test.sh src/IMEX_SfloW2D

Use a fresh work directory. The solver integration workflow runs both build
profiles and uploads the inputs, logs, conservative snapshots and error/order
records. A failed gate requires diagnosis; do not change production physics
or numerical acceptance limits to force a pass.
