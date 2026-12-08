# Numerical methods

This page explains how IMEX-SfloW2D advances a simulation and how the
timestep is selected. The same spatial and temporal framework is used
with one or two layers.

## Finite-volume discretization

The computational area is represented by a Cartesian grid over the
specified terrain. In each cell, the model stores depth-integrated
conservative variables. The method reconstructs physical states on
cell faces and computes numerical fluxes between neighbouring cells.

The spatial discretization uses the **hydrostatic-path,
path-conservative central-upwind (HP-PCCU)** formulation. Its
reconstruction, hydrostatic pressure treatment and nonconservative
path contributions account for the influence of topography.

For two layers, the spatial operator also includes the
[coupled pressure terms](coupling.md). These terms are part of the
spatial equations rather than separate physical source operations.

Only cells and interfaces needed for the active flow and its
reconstruction neighbourhood are processed. The optional curvature
source is available for gas and liquid carriers, not for the lava
carrier. Slope correction is a separate geometry option.

The optional `SEA_MASS_REMOVAL_FLAG` treats the identified sea cells
as absorbing cells: mobile conservative inventories are removed rather
than evolved there. It requires `WATER_LEVEL` and is distinct from
the gas-particle steam-generation law; the two options cannot be used
together. This is a prescribed removal condition, not a resolved water
interaction model. Profile-specific restrictions still apply.

For a radial source, the central interior is excluded from the flow
domain and material is injected into cells around its perimeter.
The internal boundary is impermeable: flow directed towards it receives
the reflecting-wall momentum response, while outward-moving material
is not pulled back by numerical advection through that boundary.
Hydrostatic pressure contributions remain part of the spatial balance.

## Transport-depth reconstruction

In `NUMERIC_PARAMETERS`, `KT_TRACE_RECONSTRUCTION` selects the depth
used for transport and wave-speed evaluation. The available values are
`h_x` (depth reconstruction), `eta_x` (free-surface reconstruction,
the default), `minmod` (limited combination), `froude_blend` and
`froude_blend_isotropic`. The hydrostatic/path free-surface trace
is reconstructed independently.

For the Froude modes the numerical blend interpolates between the limited
free-surface derivative and the limited depth derivative plus the face-to-face
base derivative. The base is the bed for L1 and the reconstructed L1
surface for L2. For each direction $d$, the blend is

$
D_d^{\mathrm{blend}}=(1-w_d)D_d^\eta+w_d(D_d^h+D_d^{\mathrm{base}}),
\qquad
w_d=s_d^2(3-2s_d),\qquad
s_d=\min(1,\max(0,(Fr_d-0.8)/0.4)).
$

Here the limited depth and surface derivatives include the configured
reconstruction coefficient; the base derivative does not. In
`froude_blend`, $Fr_x=|u|/\sqrt{gh}$ and $Fr_y=|v|/\sqrt{gh}$.
In `froude_blend_isotropic`, both directions use
$Fr=\sqrt{u^2+v^2}/\sqrt{gh}$. The denominator uses ordinary
gravity $g$, not reduced gravity or the slope metric; this is a
numerical blending criterion, not a characteristic-speed or
hyperbolicity test. Dry states have zero blend weight. The existing
positivity correction and boundary-depth/discharge handling are shared.
The isotropic option makes the weight independent of horizontal velocity
orientation, not the entire Cartesian discretization rotationally invariant.
For axis-aligned one-dimensional flow the active-direction weights agree.

## CFL timestep selection

The `NUMERIC_PARAMETERS` group supports two CFL policies based on
nonnegative directional propagation-speed bounds
$\lambda_x$ and $\lambda_y$, cell sizes $\Delta x$, $\Delta y$,
and the configured CFL factor $C$.

For `CFL_POLICY='directional_min'` (the default):

$$
\Delta t_{\mathrm{CFL}}=
\min\left(\Delta t_{\max},
\frac{C\,\Delta x}{\lambda_x},
\frac{C\,\Delta y}{\lambda_y}\right).
$$

For `CFL_POLICY='combined'`:

$$
\Delta t_{\mathrm{CFL}}=
\min\left(\Delta t_{\max},
\frac{C}{\lambda_x/\Delta x+\lambda_y/\Delta y}\right).
$$

Zero-speed directions are omitted. Other timestep restrictions may
apply, including output scheduling and admissibility requirements.

!!! warning "CFL is not a hyperbolicity test"
    For two layers, the implemented total-depth speed estimate bounds
    *real* gravitational characteristics under specified conditions.
    It does not detect complex characteristics. Reducing the timestep
    cannot restore hyperbolicity to a physically non-hyperbolic state.
    See [characteristic limits](hyperbolicity.md).

## Spatial update followed by physical sources

Within a timestep, the current method applies the finite-volume
spatial update and then **ordered Lie-split source groups**.

The first source group, when configured as group 0, evaluates its
rates using the beginning-of-step physical state but applies the
limited source increment to the state after the spatial update.
Subsequent source groups act on the evolving cell-local candidate
in their configured order.

Physical laws may support explicit, semi-implicit, implicit
(Newton) or analytical integration, according to the individual
model. Unsupported combinations are rejected rather than silently
replaced by another method.

Only an admissible final state is accepted. If a candidate becomes
invalid and cannot be accepted under the implemented rules, the
simulation stops with diagnostics instead of silently clipping
the state or retrying with a modified physical model.

## What this means for a user

- **Select the CFL policy and numerical parameters** from an example
  suited to the problem; do not assume the same timestep is suitable
  for all material laws.
- **Choose physical sources deliberately.** Different source groups
  are not generally interchangeable because their order affects the
  evolution over a finite timestep.
- **Check convergence and budgets.** Compare simulations with refined
  grids and timesteps when quantitative predictions matter.
- **Interpret two-layer conditions separately.** Refer to the
  [two-layer formulation](two-layer.md), [interlayer processes](interlayer-processes.md)
  and [characteristic limits](hyperbolicity.md).

The optional [Fortran API](https://demichie.github.io/IMEX_SfloW2D_dev/doxygen/)
documents the underlying implementation for readers who need source details.
