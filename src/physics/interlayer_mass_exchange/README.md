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

Packing limits the *change* caused by exchange, not the mathematical
admissibility of the entry state. For each layer the upper concentration
is the larger of the physical maximum and the entry concentration.
Equivalently, the carrier/solid volume ratio must not fall below the
smaller of its entry value and the physical ratio. Zero transfer is
always feasible for a valid state; no artificial carrier redistribution
or compulsory recovery of pre-existing overpacking is performed.
At fixed densities let $s,e$ be the two gross solid factors after
species and strict parcel-supply caps, $X$ the net solid volume entering
L1, and $U,D$ the upward and downward carrier masses over the interval.
With $w_i=\rho_{c,i}\beta_i$ and $m_i=\rho_{c,i}\max(0,V_{c,i}-\beta_i V_{s,i})$,
the net carrier mass must satisfy

$
A=w_1 X-m_1\leq D-U\leq B=w_2 X+m_2.
$

Let $U_0$ be the existing capped upward carrier request and $D_{\max}$
the gross downward carrier cap. Eliminating the carrier variables gives
three linear constraints in $(s,e)$:

- $A\leq B$;
- $A+eU_0\leq D_{\max}$ for LIMIT_SOLIDS, or $A\leq D_{\max}$ for
  ALLOW_CONCENTRATED;
- $B+eU_0\geq0$.

The coordinator maximizes $(\min(s,e),s,e)$ lexicographically over the
feasible unit square. Intersections of its boundaries and the diagonal
$s=e$ suffice; no sequential scale search or bisection is used.
LIMIT_SOLIDS uses $U=eU_0$. ALLOW_CONCENTRATED chooses the largest
feasible $U\leq eU_0$, keeping the existing gross supply cap. In either
mode $D=\max(0,A+U)$. Vertex calculations use additional arithmetic
precision when supported and only row-relative rounding allowance.
Gross carrier outputs remain bounded by the donor caps. This changes
the fixed-density selection policy, not the physical transfer laws or
the strict final conservative admissibility check.
The final conservative candidate uses the actual uniform thermodynamic
volumes, without a permissive packing tolerance. The ideal-gas identity
`Vc=E*G/(p*C)` gives quadratic constraints along additional carrier
directions, with a linear constraint for an incompressible carrier.
Polynomial roots delimit candidate intervals; the actual rounded states
are checked before the atomic commit. The entire explicit selection,
including the thermal carrier search, uses a single signed L1 rate or
increment. L2 is derived by the same opposite-transfer mapping, which
sets the pore-pressure increment to zero. Gross donor carrier caps and
payloads remain distinct because they constrain both directions before
any receipts are available. The shared affine packing polynomial is owned by state_mixture.
For a general conservative increment the solid volume is affine too,
so the gas constraint remains quadratic along that single direction.
The carrier-only coefficient expressions keep their existing evaluation
order. A free common rate factor and an independent additional carrier
amount instead give two coupled quadratic inequalities in two variables.
The feasible set need not be convex: the state-kernel regression mixes
two gas-solid columns with different solid heat capacities per unit
volume and different temperatures and verifies that initially admissible
columns can yield an overpacked intermediate mixture. A monotone
bisection in the common scale or a single quadratic root cannot in
general replace the coupled search. For a fixed donor direction and common factor, the available correction
is bounded by the gross donor cap minus the scaled original withdrawal.
The selector tries the uncorrected state first, then the downward and
upward corrections separately. Each directional interval is partitioned
by at most four interior packing roots; rounded states are checked,
with local boundary refinement when needed. The common factor is tested
at the existing thirteen dyadic values (with a possible initial inventory
roundoff reduction), followed by an exact zero-transfer fallback.
Even for an idealized convex feasible interval ending at 0.75, continuous
maximization selects 0.75 while the dyadic sequence selects 0.5. A joint
continuous optimizer would therefore change accepted transfers even if
its constraints were solved exactly. Retain the bounded dyadic reduction
and directional correction order as the current numerical policy, rather
than introducing a different optimizer as a refactoring. Nonuniform
paired profiles remain unsupported.

The pure fixed-density regressions test scale invariance, nearly equal
opposing streams at a joint packing boundary, reversed density contrasts,
and both parcel modes under a reduced gross carrier cap, using normalized
fluxes rather than an absolute phase-volume tolerance.


## Architectural and numerical contracts

The pair-wide configuration is owned once; no duplicate L1/L2 settings. LIMIT_SOLIDS and ALLOW_CONCENTRATED produce different co-lift constraints. Unsupported source treatments reject use.

Numerical thresholds, dry-state branches, regularization, and available methods are governed by the linked implementation. The equations above describe implemented physical terms; they are not a replacement for checking each kernel. See the [parent physics guide](../README.md) and [Fortran style](../../../docs/FORTRAN_STYLE.md).
