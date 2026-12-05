# interlayer mass exchange

## Purpose and role in IMEX-SfloW2D

Paired conservative L1/L2 solid and carrier transfer without terrain or atmospheric exchange.

## Files in this directory

| File | Responsibility |
| --- | --- |
| [`interlayer_mass_exchange_parameters_2d.f90`](./interlayer_mass_exchange_parameters_2d.f90) | Pair-wide settling, elutriation and co-lift configuration |
| [`interlayer_settling_2d.f90`](./interlayer_settling_2d.f90) | L2-to-L1 settling sharing the basal deposition kernel |
| [`interlayer_elutriation_2d.f90`](./interlayer_elutriation_2d.f90) | L1-to-L2 shear/Rouse filtered elutriation |
| [`interlayer_mass_exchange_2d.f90`](./interlayer_mass_exchange_2d.f90) | Concurrent donor, carrier and packing limiter; conservative paired update |

## Physical equations

For accepted downward solid volume fluxes $S_i$ (L2 to L1) and upward elutriation $E_i$ (L1 to L2), both in m/s:

$$
\dot V_{s,i,1}=S_i-E_i,\qquad \dot V_{s,i,2}=-S_i+E_i.
$$

Mass transfers use species density $\rho_{s,i}$, and carrier co-lift and
downward carrier exchange enter the two layers with opposite signs.
Only concentrated L1 carries excess pore pressure. Its conservative load
$Q_p=M_1p_e$ loses $p_e$ times each outgoing L1 mass flux; incoming
material from dilute L2 carries no excess pressure and dilutes L1.
There is no automatic lithostatic pressure seed on settling.

When `ELUTRIATION_SOLID_VOLUME_FRACTION` is omitted, its default `-1`
selects the current L1 donor solid volume fraction:

$$
\alpha_{s,1}=\frac{\sum_i V_{s,i,1}}{\sum_i V_{s,i,1}+V_{c,1}}.
$$

Otherwise a positive value in $(0,1]$ prescribes the lifted parcel
composition. With accepted upward solid volume rate $E_s$, the requested
upward carrier volume flux is $E_c=(1-\alpha_{\mathrm{lift}})E_s/\alpha_{\mathrm{lift}}$.
When L1 contains no donor solids, there is no upward co-lift.

Each paired total-mass/species/momentum/thermal exchange conserves the sum
of both layers. Upward LINEAR_USTAR elutriation includes the factor
$\epsilon\alpha_{s,i,1}u_*\phi A$, filtered by shear/Rouse and availability
factors; SHEAR_POWER is a distinct branch. Downward settling delegates to
the basal deposition-volume kernel using L2 properties. The coordinator
limits both gross donors, carrier supply and final packing *simultaneously*:
material received in the substep is not immediately available for withdrawal.
The current conservative masses determine gross withdrawals, including each
additional gas and the residual ambient gas. The Lie evaluation snapshot
supplies only rates and transfer properties. Solid volumes are species
masses divided by their material densities. Carrier volumes use the
current conservative thermodynamic density. Zero inventories never authorize
a withdrawal.

The fixed-density carrier interval and final thermodynamic check use
the same packing residual. In addition to the dimensionless packing
roundoff allowance, the residual accounts for resolution of the stored
conservative total and constituent masses: `Vc + eta*M*va >= beta*Vs`.
Here `eta=(n_solid+n_add_gas+2)*epsilon` is a first-order relative
arithmetic allowance and `va` is the ambient constituent specific volume
at the candidate temperature (or the liquid specific volume). At fixed
density the inequality is linear, with per-class carrier requirements.
No allowance is added to actual inventories or gross withdrawal caps.
A numerically packed state with zero physical solid flux is a no-op.
If the conservative thermodynamic state changes packing,
the uniform ideal-gas identity `Vc=E*G/(p*C)` gives two quadratic
packing constraints along each additional carrier direction. Here
`E` is thermal content, `G` the extensive gas constant and `C`
the extensive heat capacity. Only in the packing inequality, replace
`G` by `G+eta*M*Ra`, where `Ra` is the ambient gas constant. This
retains a quadratic residual without modifying the physical state.
Their roots delimit the candidate intervals;
incompressible carrier constraints are linear. The final candidate
always passes the same conservative validation and canonical primitive
conversion, and both layers commit together. The existing dyadic
reduction of the coupled source rates remains when no carrier
correction is feasible at the current scale. The quadratic reduction
is valid for the currently supported uniform two-layer states, not
future nonuniform columns.

The pure fixed-density regression also tests invariance over sixteen
orders of magnitude, with no absolute phase-volume tolerance.


## Architectural and numerical contracts

The pair-wide configuration is owned once; no duplicate L1/L2 settings. LIMIT_SOLIDS and ALLOW_CONCENTRATED produce different co-lift constraints. Unsupported source treatments reject use.

Numerical thresholds, dry-state branches, regularization, and available methods are governed by the linked implementation. The equations above describe implemented physical terms; they are not a replacement for checking each kernel. See the [parent physics guide](../README.md) and [Fortran style](../../../docs/FORTRAN_STYLE.md).
