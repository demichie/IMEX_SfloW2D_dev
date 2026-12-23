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

For lava flows, we recommend setting `KT_TRACE_RECONSTRUCTION = 'h_x'`
explicitly. In the two-fissure Etna lava example, depth reconstruction
kept the eastern branch on a similar path as cell size decreased from
10 to 5 to 2.5 m. Check the flow path under refinement for each terrain
and source geometry. Selecting lava rheology leaves the reconstruction
choice unchanged.

For the Froude modes the numerical blend interpolates between the limited
free-surface derivative and the limited depth derivative plus the face-to-face
base derivative. The base is the bed for L1 and the reconstructed L1
surface for L2. For each direction $d$, the blend is

$$
D_d^{\mathrm{blend}}=(1-w_d)D_d^\eta+w_d(D_d^h+D_d^{\mathrm{base}}),
\qquad
w_d=s_d^2(3-2s_d),\qquad
s_d=\min(1,\max(0,(Fr_d-L)/(U-L))).
$$

The reconstruction coefficient scales the limited depth and surface
derivatives. The base derivative uses the reconstructed face elevations before
external thickness data are applied.

For a single layer with uniform profiles, `froude_blend` uses the
directional wave speed at the donor cell. With mixture density
$\rho_m$, ambient density $\rho_a$ and bed elevation $B$,

$$
g'=g(1-\rho_a/\rho_m),\qquad
c=\sqrt{Gg'h},\qquad Fr_x=|u|/c,\quad Fr_y=|v|/c.
$$

Slope correction gives $G=1/(1+B_x^2+B_y^2)$. Otherwise $G=1$.
For nonpositive reduced gravity the corrected branch sets the depth
weight to zero. Two-layer runs and nonuniform profiles retain
$c=\sqrt{gh}$ for this blend. The isotropic option
`froude_blend_isotropic` always uses $\sqrt{u^2+v^2}/\sqrt{gh}$
in both directions. Thus even axis-aligned flows can have different
weights in the two modes. Dry cells have zero weight.

Both modes use the same optional dimensionless bounds in
`&NUMERIC_PARAMETERS`. Each may be omitted independently.

| Parameter | Default | Effect |
| --- | ---: | --- |
| `FR_BLEND_LOWER` ($L$) | 0.95 | Pure free-surface reconstruction at $Fr_d \le L$ |
| `FR_BLEND_UPPER` ($U$) | 1.50 | Pure depth reconstruction at $Fr_d \ge U$ |

Both values must be finite and satisfy `0 <= FR_BLEND_LOWER < FR_BLEND_UPPER`.
Existing inputs using either blend without explicit bounds now use the
new transition. To reproduce the previous band, add these lines to
`&NUMERIC_PARAMETERS` while keeping the selected blend.

```fortran
    FR_BLEND_LOWER = 0.80,
    FR_BLEND_UPPER = 1.20,
```

These settings affect only the two blended reconstructions. The
Froude-dependent rheology is independent of the transition bounds.

## Prescribed thickness at an external boundary

On an ordinary external face, a depth flag of zero prescribes thickness.
For example, `H_BCE%FLAG=0` and `H_BCE%VALUE=0.33` impose 0.33 m at the
east boundary. A separate `HU_BCE%FLAG=1` with `HU_BCE%VALUE=0` sets a
zero normal gradient of the specific discharge there.

For a prescribed thickness $h_b$, the pressure path within the adjacent
cell ends at the same elevation $B_f+h_b$ as both traces on the face.
Transport uses the prescribed thickness directly. The discharge condition
is applied using the final transport thickness. This removes a spurious
pressure jump that could destabilize subcritical outflow or alter the
momentum entering during a transient.

With two layers the lower interface replaces the bed for the upper layer.
If both thicknesses are prescribed, the boundary elevations are
$\eta_1=B_f+h_{1b}$ and $\eta_2=\eta_1+h_{2b}$. If only the lower
thickness is prescribed, the upper surface moves with the interface,
preserving its reconstructed geometric thickness. If only the upper
thickness is prescribed, its base remains the reconstructed lower surface.
The upper limiter uses the lower geometry before boundary forcing so that
the prescribed jump cannot change the opposite interior face.

Source boundaries keep their separate treatment. Existing input files
need no changes. Runs with prescribed thickness can produce different
results, even when the final steady state is unchanged.

## Face-based curvature

When curvature is enabled, the solver automatically uses internal mass
fluxes and changes in bed slope for the geometric momentum correction
under all of the following conditions.

- One layer with uniform profiles and a fixed substrate
  (`SUBSTRATE%TOPO_CHANGE_FLAG=F`).
- No radial or lateral inlet.
- A carrier supporting curvature, `SLOPE_CORRECTION_FLAG=T`,
  `CURVATURE_TERM_FLAG=T`, `GEOMETRY_CURVATURE_METHOD='EXPLICIT'`
  and `GEOMETRY_CURVATURE_GROUP=0`.

The solver uses centred coupling for two wet centres and upwind coupling
at wet/dry interfaces. It skips the cell Hessian source in this mode.
External faces receive no extra correction. The mass flux and hydrostatic
path are unchanged. Other valid cases with active curvature retain the
cell Hessian source. The startup log identifies the selected scheme.

Existing inputs can therefore produce different results. Use the same
solver version and input settings across a restart for reproducibility.
With `IMEX_TIMESTEP_DIAGNOSTICS=all`, the `CURV_POWER` log line
reports time (s), positive and negative sums over internal faces (W),
maximum positive power per unit length (W/m) and the number of positive
faces. These terms cover inertial transport and curvature only.
Positive contributions can occur locally.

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
