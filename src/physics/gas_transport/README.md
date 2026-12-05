# Gas transport properties

## Scope and implementation

The pure module `gas_transport_2d` evaluates dynamic viscosity, with
shared REAL/COMPLEX expressions and no mutable state, allocations of
persistent storage or additional material catalog. The two existing
air Sutherland evaluations (deposition and Darcy) use the same
single-component function. Their inputs, density formulas and physical
assumptions are unchanged. Wilke is a tested mathematical kernel, not
yet an active simulation closure.

The initial scientific scope is air and water vapour, optionally CO2.
Other gas species are not part of this transport-model validation.
This does not restrict the existing additional-gas equation layout.

For Sutherland, the reference coefficients are those supplied to the
function. The following values are reference fixtures, not runtime
defaults, from [40 CFR 1065.640, table 4](https://www.law.cornell.edu/cfr/text/40/1065.640):

| Gas | Reference viscosity (Pa s) | Reference temperature (K) | S (K) | Published temperature interval (K) |
| --- | ---: | ---: | ---: | --- |
| Air | 1.716e-5 | 273 | 111 | 170--1900 |
| CO2 | 1.370e-5 | 273 | 222 | 190--1700 |
| H2O | 1.12e-5 | 350 | 1064 | 360--1500 |

These intervals concern pure-gas correlations, not the mixture rule's
accuracy. The water-vapour correlation requires special attention at
near-ambient temperatures; assess the dilute-gas term of the
[IAPWS 2008 viscosity formulation](https://iapws.org/technical-guidance/release/viscosity)
before choosing the production closure. No condensation or high-pressure
correction is introduced.

## Wilke mixing

For gas mass fractions on any common positive scale, define weights
`w_i = Y_i * R_i`. The usual normalized mole fractions are
`w_i / sum(w)`; their normalization cancels from each Wilke quotient.
Species molar-mass ratios are inverse ratios of their specific gas
constants, so no additional molar-mass input or storage is needed.
The kernel requires matching nonempty arrays, nonnegative fractions
with positive sum and strictly positive gas constants and viscosities.
It must not be called for a zero gas inventory. The single-species
case returns its viscosity directly. For multiple configured species
the complex path retains trace-species derivatives even at zero
real fraction.

Reference: C. R. Wilke (1950), A Viscosity Equation for Gas Mixtures,
J. Chem. Phys. 18, 517--519, [doi:10.1063/1.1747673](https://doi.org/10.1063/1.1747673).
The kinematic viscosity used by future consumers must be computed from
the dynamic viscosity and the actual gas-phase density already evaluated
by the state equation, not the bulk mixture density.

## Verification and activation boundary

The source-registry regression exercises pure limits, a ternary
air/CO2/H2O numerical reference at 600 K, permutation and mass-scale
invariance, and temperature and trace-species complex-step derivatives
under strict and optimized compilation. The ternary reference checks
the implementation of the mixing law, not experimental mixture accuracy.

No new input options, species defaults, gas-mixture viscosity in
production source rates, or Keim support for additional gases are
introduced by this kernel. The remaining work is tracked in the
[physical-model roadmap](../../../docs/ROADMAP_PHYSICAL_MODELS.md).
