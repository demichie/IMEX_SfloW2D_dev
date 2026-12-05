# Physical and numerical model

IMEX-SfloW2D simulates two-dimensional, depth-averaged geophysical flows over
a terrain surface. It combines finite-volume transport with a configurable
mixture description, constitutive rheology, and physical source processes.
Simulations can use one moving layer or two interacting layers.

The choice of rheology, exchanged materials, thermal processes and numerical
source treatment determines the physical model of a particular simulation.
**Two-layer coupling is an optional extension, not a prerequisite for the
other physical processes.**

## State variables and governing balances

For each flowing layer, the solver advances conservative quantities including
mixture mass, two horizontal momenta, thermal content and transported
constituent masses. With mixture density $\rho_m$, thickness $h$, horizontal
velocities $u,v$, mixture heat capacity $c_{p,m}$ and temperature $T$, the
leading conserved quantities per unit horizontal area for uniform profiles are

$$
M=\rho_m h,\qquad Mu,\qquad Mv,\qquad Q_T=M c_{p,m}T.
$$

With nonuniform vertical profiles, integrated momentum contains the
mass-weighted first velocity moment rather than simply the geometrical
mean velocity. See [Keim gas-particle profiles](vertical-profiles.md) and
[Biagioli lava profiles](lava-profiles.md).

The thermal quantity is **thermal content**, not total mechanical energy.
Optional variables describe pore pressure, stochastic forcing and configured
additional constituents. Constitutive laws use the corresponding physical
states reconstructed from these conservative variables.

## Choose your flow class

The continuous carrier determines which physical processes are available.
In `NEWRUN_PARAMETERS`, select exactly one of `GAS_FLAG`, `LIQUID_FLAG`
and `LAVA_FLAG`. The two-layer model uses a common carrier choice,
with separate layer compositions and physical parameters.

| Flow class | Carrier | Start here |
| --- | --- | --- |
| [Gas-particle flows](gas-particles.md) | Gas (air and optional additional gases) | Dilute particle currents, dense granular mixtures, optional coupled layers |
| [Lahars](applications.md) | Liquid (water in the lahar examples) | Concentration-dependent resistance, sediment erosion and deposition, liquid loss |
| [Lava](lava.md) | Lava | Temperature-dependent resistance, atmospheric cooling, immobilization and analytic thermal profiles |

The application name alone does not activate a physical process.
Select the relevant law and its coefficients explicitly. The source
compatibility restrictions apply even when a similar mathematical
law is useful for another class of flow.

Atmospheric radiation and convection are available **only for lava**.
Gas-particle and liquid-carrier flows still transport sensible heat,
and mass transfer can carry thermal content. Temperature-dependent
material properties do not require a separate cooling source.

## Numerical framework shared by the flow classes

The [numerical methods](numerics.md) page explains the common conservative
spatial discretization, wet/dry treatment, CFL limits, and ordered Lie
integration of source terms. For two moving layers, read the
[two-layer formulation](two-layer.md) and
[characteristic limits](hyperbolicity.md).

## From equations to a simulation

The [example catalogue](../examples/index.md) provides complete cases with
specific parameter sets. Use it together with the physical-process pages to
identify which laws are active; a working example does not, by itself,
establish calibration or predictive validity for a different event.
