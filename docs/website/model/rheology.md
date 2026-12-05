# Gas-particle rheology

A rheology determines the resistance experienced by a moving mixture. In
IMEX-SfloW2D, rheological momentum sources can depend on velocity, depth,
composition, temperature, local geometry and, for supported models, pore
pressure. For a gaseous carrier, the available laws are alternatives
with different physical assumptions, rather than one universally
applicable friction formula.

## Available laws

Select the law with `RHEOLOGY%RHEOLOGY_MODEL` in the
`RHEOLOGY_PARAMETERS` namelist (use the corresponding layer group for a
two-layer run). The carrier permits the following alternatives.

| Input value | Physical dependence | Source treatment |
| --- | --- | --- |
| `voellmy` | Basal Coulomb resistance and velocity-dependent turbulent resistance | EXPLICIT, NEWTON, ANALYTIC |
| `plastic` | Yield-type opposition to motion | EXPLICIT, NEWTON, ANALYTIC |
| `empirical` | Depth- and speed-dependent drag | EXPLICIT, NEWTON, ANALYTIC |
| `quadratic` | Quadratic velocity-dependent resistance | EXPLICIT, NEWTON, ANALYTIC |
| `froude` | Friction coefficient dependent on Froude number | EXPLICIT, ANALYTIC |
| `lucas` | Piecewise response governed by speed and depth | EXPLICIT, ANALYTIC |
| `mui` | Granular friction dependent on regularized inertial number and effective stress | EXPLICIT, ANALYTIC |
| `mui_voellmy` | Granular basal resistance plus turbulent drag | EXPLICIT, NEWTON, ANALYTIC |
| `none` | No rheological momentum source | — |

The `lava` and `lahar` laws are not permitted with a gaseous carrier.
The table lists available source treatments, not validation of all
combinations of closures or parameters. Keim profiles impose
[additional restrictions](vertical-profiles.md).

## Examples of constitutive dependence

The Froude-dependent law uses a coefficient of the form

$$
\mu=\mu_\infty+(\mu_0-\mu_\infty)
\exp(-\mathrm{Fr}/\mathrm{Fr}_0),\qquad
\mathrm{Fr}=\frac{|\boldsymbol{u}|}{\sqrt{g'h}}.
$$

The granular µ(I) law depends on inertial number and effective normal
stress. Excess pore pressure can modify resistance where the selected
law supports that coupling. See [pore pressure](additional-processes.md).

These descriptions of constitutive dependence are not substitutes for
the implemented dry-state branches, regularizations and parameter
definitions. Choose a law on physical grounds and use the
[example catalogue](../examples/index.md) to identify relevant inputs.
The [numerical methods](numerics.md) page describes the integration
treatments.
