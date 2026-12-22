# spatial: Finite-volume spatial discretization: reconstruction, numerical fluxes, nonconservative contributions, CFL estimates and explicit transport

## Purpose and role in IMEX-SfloW2D

Finite-volume spatial discretization: reconstruction, numerical fluxes, nonconservative contributions, CFL estimates and explicit transport.

## Files in this directory

| File | Responsibility |
| --- | --- |
| [`hyperbolic_2d.f90`](./hyperbolic_2d.f90) | Hyperbolic flux and characteristic evaluations. |
| [`nonconservative_2d.f90`](./nonconservative_2d.f90) | Nonconservative spatial contributions. |
| [`pccu_2d.f90`](./pccu_2d.f90) | PCCU numerical spatial-flux machinery. |
| [`reconstruction_2d.f90`](./reconstruction_2d.f90) | Cell-to-face reconstruction, boundary traces and admissibility. |
| [`spatial_operator_2d.f90`](./spatial_operator_2d.f90) | Model-facing spatial residual/CFL API and workset orchestration. |

## Mathematical and architectural contracts

In schematic form the semi-discrete balance is `dQ_{j,k}/dt = -(F_{j+1/2,k}-F_{j-1/2,k})/dx -(G_{j,k+1/2}-G_{j,k-1/2})/dy + spatial/source terms`. Actual path contributions, boundary fluxes and reconstruction constraints are implemented here. The spatial operator owns the transport residual, not physical constitutive parameters.

## Interfaces, invariants and checks

- Respect [the project Fortran style](../../docs/FORTRAN_STYLE.md) and the official Codee configuration.
- Preserve physics, conservative/primitive ownership and REAL/COMPLEX behavior when modifying any implementation.
- Validate affected optimized/debug builds, source or spatial regression tests and OpenMP behavior as appropriate.

## OpenMP face-stage execution

The x- and y-oriented PCCU flux passes share one OpenMP team. The x loop has
`NOWAIT` because each face orientation writes separate flux arrays; an
implicit barrier at the end of the y loop and the parallel region completes
both before any boundary-budget diagnostics or residual assembly.
Each orientation still uses the same workset order, formulas and boundary
one-way conditions. A collapsed spatial axis bypasses its respective loop.

The two HP free-surface reconstruction passes also share one team. The first
worksharing loop completes before a single worker applies boundary and radial
source corrections; its `SINGLE` barrier completes before the second pass.
The second pass synchronizes the pressure endpoints and ghost elevations.
The discharge conversion and publication of ghost transport states follow
outside the parallel region. These barriers are needed for correctness and are not
eliminated.

This change removes repeated OpenMP team entry/exit, not numerical work.
Its end-to-end benefit must be established with repeatable LAHAR
`T_END=1800` 1/2/4-thread benchmarks. The spatial regression compares exact
1/4-thread binary results in strict and optimized builds, including degenerate
one-axis grids and wet/dry boundary cases.

For single-layer uniform profiles, `froude_blend` uses the reduced
gravity and cell slope metric in the directional celerity. The isotropic
blend retains ordinary gravity. The solver automatically projects
curvature on internal momentum fluxes for eligible configurations.
See the [numerical model reference](../../docs/website/model/numerics.md#transport-depth-reconstruction)
for supported combinations and restart settings.

## Prescribed thickness at an external boundary

On an ordinary Dirichlet face the cell pressure path ends at the same
elevation as the interior and exterior face traces. For the lower layer
this elevation is the face bed plus the prescribed nonnegative thickness.
For the upper layer the base is the completed lower surface. If only the
lower thickness is prescribed, the upper elevation translates with this
base while retaining its own reconstructed thickness.

The lower workspace retains the unforced elevations along the perimeter
for the upper slope and positivity limiters. This prevents a prescribed
external jump from changing the opposite interior face. The pressure
paths use the forced endpoints. Radial and coupled lateral source cells
keep their dedicated handling. No additional input parameter is needed.

The column-boundary check in TEST_SPATIAL_OPERATOR integrates the pressure
of a resting two-layer column for each orientation and reconstruction.
It includes equal and unequal densities, independent layer data and an
interface displacement at constant total depth.
