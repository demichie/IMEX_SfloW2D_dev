# Gas transport properties

## Scope and implementation

The module `gas_transport_2d` owns the shared REAL/COMPLEX gas
viscosity formulas. It does not own the state or duplicate density,
temperature, gas fractions or molar masses. The gas-species transport
law selection is owned by `constitutive_parameters_2d` in the same
order as the existing additional-gas material parameters.

For uniform gas-particle settling, basal deposition and interlayer
settling/elutriation:

- `SUTHERLAND_FLAG=F`: retain the prescribed constant kinematic
  viscosity `KIN_VISC_A`, regardless of temperature or composition.
- `SUTHERLAND_FLAG=T`: use the existing air Sutherland coefficients,
  species-specific additional-gas laws and Wilke mixing. Supply one
  `GAS_VISCOSITY_MODEL` value (`'H2O'` or `'CO2'`) for every
  additional gas. For pure air no new input is required.

For example, with `N_ADD_GAS=2`, ordered as water vapour then CO2:

```fortran
&GAS_TRANSPORT_PARAMETERS
 SP_HEAT_A=1005.0, SP_GAS_CONST_A=287.05,
 SP_HEAT_G=1850.0,850.0, SP_GAS_CONST_G=461.52,188.92,
 PRES=101325.0, T_AMBIENT=300.0,
 SUTHERLAND_FLAG=T,
 MUREF_SUTH=1.716e-5, TREF_SUTH=273.15, S_MU=110.4,
 GAS_VISCOSITY_MODEL='H2O','CO2'
/
```

The example heat capacities are prescribed constants, not a new
temperature-dependent thermodynamic model. Select the species law
explicitly; do not infer species identity from rounded gas constants.
Other gases are outside the variable-viscosity model's initial scope.
The constant-viscosity mode retains the existing arbitrary additional-gas
equation layout. Steam generation still uses the first additional-gas
slot. With variable viscosity, input validation requires the first law
to be H2O when steam generation is enabled.

## Pure-species viscosity

Air uses the supplied Sutherland coefficients. CO2 uses the
Sutherland correlation from [40 CFR 1065.640, table 4](https://www.law.cornell.edu/cfr/text/40/1065.640)
with reference viscosity 1.370e-5 Pa s at 273 K and S=222 K
(published interval 190--1700 K). These are transport-correlation
coefficients, not extra thermodynamic gas constants.

Water vapour uses only the dilute-gas term (Eq. 11) of the
[IAPWS 2008 viscosity formulation](https://iapws.org/technical-guidance/release/viscosity).
With inverse reduced temperature b=647.096 K/T, its viscosity in Pa s is

```text
mu = 1e-4 / sqrt(b) / (1.67752 + b*(2.20462 + b*(0.6366564 - b*0.241605)))
```

The correlation is tested from 280 to 1173 K. Beyond this interval
the analytic expression is evaluated without clipping; accuracy is
not established by the current regression. Nonpositive species viscosity
is rejected. Finite-density,
near-critical and condensation corrections are not introduced.
The ideal-gas assumption and constant specific heats are unchanged.
Species-correlations' accuracy and the experimental accuracy of
Wilke mixing are separate from implementation verification.

## Wilke mixing and carrier selection

For gas mass fractions on any common positive scale, define weights
`w_i = Y_i * R_i`. The usual normalized mole fractions are
`w_i / sum(w)`; their normalization cancels from each Wilke quotient.
Species molar-mass ratios are inverse ratios of their specific gas
constants, so no additional molar-mass input or storage is needed.
The kernel requires matching nonempty arrays, nonnegative fractions
with positive sum and strictly positive gas constants and viscosities.
The single-species case returns its viscosity directly. For multiple
configured species the complex path retains trace-species derivatives.

Reference: C. R. Wilke (1950), A Viscosity Equation for Gas Mixtures,
J. Chem. Phys. 18, 517--519, [doi:10.1063/1.1747673](https://doi.org/10.1063/1.1747673).

The carrier mass fraction is one minus the total solid mass fraction.
The residual air fraction is the carrier fraction minus all additional
gas fractions. Divide the dynamic viscosity by the actual gas-phase
density supplied by the existing state equation, not the bulk density.
For a vanishing carrier fraction the same air continuation as the state
equation is used; Wilke is not evaluated on a zero inventory. The dry
upper-layer elutriation path retains its existing L1 carrier density
choice and now also uses the matching L1 temperature and composition.

## Analytical transport bounds for the Keim domain

For a fixed temperature define a_ij = mu_i/Phi_ij, with a_ii = mu_i.
Wilke can be written as a mole-fraction weighted sum of the harmonic
means of a_ij over j. Consequently its dynamic viscosity lies between
the smallest and largest pair quotients, not necessarily between the
pure-species viscosities. Each pair quotient increases in both mu_i
and mu_j: it is proportional to
`(1/sqrt(mu_i) + (R_i/R_j)**0.25/sqrt(mu_j))**(-2)`.

Sutherland viscosity increases for positive temperature and S >= 0.
For the IAPWS dilute term with b=647.096/T, the denominator polynomial
is positive and increasing in b for 0 <= b <= 647.096/250; its derivative
is 2.20462 + 1.2733128*b - 0.724815*b**2, a concave quadratic positive
at both endpoints. Thus the water viscosity increases for T >= 250 K.
This is a mathematical monotonicity interval, not a physical validation
of the gas phase or extrapolated transport data.

The shared routine `carrier_transport_bounds` evaluates pure viscosities
at the endpoints and encloses all pair quotients using the same Wilke
interaction and species correlations as the runtime. Density extrema
follow from the extrema of the species gas constants and temperature.
Independent bounds on dynamic viscosity and density yield conservative
kinematic-viscosity bounds. Constant-viscosity mode uses the prescribed
value exactly. The generator can then enclose non-collective terminal
speeds by evaluating the existing settling kernel at the two opposite
density/viscosity corners (the speed decreases with each argument).
The analytical enclosure is in exact arithmetic, not certified interval
arithmetic in floating point; retain the existing root and endpoint
roundoff margins.

For a local composition cell with gas-phase mass vertices X_v, the
mass-to-mole transformation maps their convex hull to the convex hull
of the mole vertices y_v: the coefficients of a mass convex combination
are reweighted by the positive mixture gas constants of its vertices.
For each i, let a_ij^- and a_ij^+ bound mu_i/Phi_ij on the temperature
interval. Then 1/max_v sum_j(y_vj/a_ij^-) is a lower bound for the
inner harmonic mean; 1/min_v sum_j(y_vj/a_ij^+) is an upper bound.
The outer Wilke sum of these fixed bounds is linear in y, so its
extrema are again obtained over the vertices. Density uses the extrema
of R_c at the same mass vertices. With no supplied vertices the
procedure uses the whole gas simplex; pure air retains its original
single-species bounds. No extra physical correlation is introduced.

The Keim generator evaluates these bounds for each temperature interval
and composition cell, including all its nominal nodal speeds and the
existing outward numerical margins. At each vertex and temperature
endpoint it stores the maximum upper speed of every incident cell.
Interpolation of this nodal envelope bounds both exact and nominal
speeds throughout that cell, up to the stated numerical margins.

## Verification and activation boundary

The source-registry regression checks Sutherland, IAPWS reference
values, Wilke ternary mixing, pure limits, mass-scale and permutation
invariance, REAL/COMPLEX derivatives, constant viscosity, terminal
drag balance, basal/interlayer settling and wet/dry Rouse filtering.
Reference numerical values test the implementation, not experimental
mixture accuracy.

The existing Darcy law retains its air-specific thermodynamic and
transport closure; only its Sutherland expression is shared.
The offline Keim generator and table evaluator support the packed
composition lookup; mixed-gas full simulations remain gated pending
integrated verification. The pure-air generator uses the same evaluator.
The remaining work is tracked in the
[physical-model roadmap](../../../docs/ROADMAP_PHYSICAL_MODELS.md).
