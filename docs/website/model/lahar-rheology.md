# Lahar rheology

The dedicated law `lahar` is selected through
`RHEOLOGY%RHEOLOGY_MODEL='lahar'`. It combines a temperature- and
concentration-dependent viscous resistance, turbulent resistance and
a concentration-dependent yield strength.

Let $C$ denote total solid volume fraction, $T$ mixture temperature,
$h$ depth, $\rho_m$ mixture density and $U$ speed. The dynamic viscosity
and yield strength follow the implemented dependencies

$$
\eta_f(T,C)=\alpha_1(T)e^{\beta_1 C},
\qquad Y(C)=\alpha_2(e^{\beta_2 C}-1).
$$

The piecewise temperature factor $\alpha_1(T)$ is the water-viscosity
correlation scaled by `ALPHA1_COEFF`. In the ordinary wet-depth branch,
the viscous and turbulent resistance slopes are

$$
S_v=\frac{\kappa\eta_f U}{8\rho_mgh^2},
\qquad S_t=n_{td}^2 U^2 h^{-4/3}.
$$

The corresponding momentum source opposes motion; the yield contribution
uses $Y$ with the implemented thin-layer and velocity regularizations.
The physical resistance law is separate from thermal cooling: temperature
can modify viscosity although atmospheric cooling is disabled.

Parameters include `KAPPA`, `N_TD`, `ALPHA1_COEFF`, `BETA1`,
`ALPHA2` and `BETA2`. EXPLICIT, NEWTON and ANALYTIC treatments are
available. The analytic treatment integrates the velocity law with
other physical quantities frozen over the source update.

## Alternative resistance laws

The liquid carrier also permits `voellmy`, `plastic`, `empirical`,
`quadratic`, `froude`, `lucas`, `mui` and `mui_voellmy`.
Their physical dependencies and allowed treatments are listed in the
[shared resistance-law descriptions](rheology.md).
The source catalogue also permits `lava` as a temperature-dependent
viscous/yield law with the liquid carrier; selecting it does not change
the carrier to lava or enable lava-specific sources. `none` disables
rheological resistance.

Use the [lahar example](../examples/EXAMPLE_LAHAR/index.md) as a
complete illustration of coupled rheology and sediment exchange.
