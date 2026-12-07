# Verification and validation

This document defines current scientific properties, numerical checks,
acceptance scope and evidence. Passing CI verifies only the tested revision and
configuration. Current coverage does not imply field calibration or
universal physical validity.

## Execution and evidence

Use optimized and strict/debug builds, source and numerical regressions,
solver integration, and the standalone vertical-profile generator
regressions as appropriate; see [Actions](../.github/ACTIONS.md).
Keep actual thread counts, inputs, relevant field/diagnostic data, compiler
settings, revision and comparison metrics. Do not relax tolerances or
change physical laws to obtain acceptance. A reported pass is distinct
from a retrieved log or measured value.

The maintainer reported all requested Actions successful on `166ed05`,
including the source-resolved conservation budget changes. This is
reported evidence, not a fresh execution of the documentation revision.

## Scientific readability consolidation (2026-12-07)

The maintainer reported all three validation Actions successful on
[7040ec2](https://github.com/demichie/IMEX_SfloW2D_dev/commit/7040ec24406e450f493fcd1aed416ad1b0ebd5e7),
following the scientific naming and production-module readability migration.
The workflow logs were not independently retrieved. A subsequent audit of
32 source files located by a derived-type code search identified grouped
component declarations in five files and two types whose definitions omit
`::`. The corrective change preserves component order, types, attributes
and initialization expressions; it adds an individual description for each
split component and extends the checker to recognize both type-definition
forms and reject grouped or improperly documented components.

All three workflow conclusions were independently retrieved at
[eaf8f25](https://github.com/demichie/IMEX_SfloW2D_dev/commit/eaf8f25556a174d6db34ad89d50098ed64b891b3):

- [Static source and documentation audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47860192858): success.
- [Cell physics and numerical regressions](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47860169719): success.
- [Solver integration and OpenMP validation](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47860140701): success.

The closing change checks representative canonical state declarations,
legacy speed and composition terminology, and a shared REAL/COMPLEX kernel.
It clarifies the name of the local lifted-parcel solid volume fraction,
documents the table coordinate and domain constants individually, and
explains the slope and curvature calculations in the shared kinematics
fragment. Static comparison confirms that reversing the local rename and
recombining the split declarations recovers the original executable code;
no algorithm, literal, expression order, input/output contract or OpenMP
directive changes. These are targeted closing checks, not a new exhaustive
semantic audit or a fresh numerical validation campaign.

The dedicated readability phase ends with this closing change, subject to
successful completion of the three standard validation workflows and the
strict Doxygen documentation build on that revision. The results above
apply only to eaf8f25. The style and naming guides remain mandatory for
normal development; minor residual readability issues are handled in the
course of subsequent work rather than reopening a repository-wide review.
The next development task is measured profiling of mixed-gas Keim.

On [2189264](https://github.com/demichie/IMEX_SfloW2D_dev/commit/2189264d6924027cf10bb9b3dc991ffe35ed0c1d),
all three standard validation workflows succeeded:
[static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47864450017),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47864422838),
and [solver integration/OpenMP](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47864394544).
The [documentation workflow](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47864478551)
failed because Doxygen generated duplicate parameter sections from the
new declaration comments. The publication-only filter retains the original
source and strict warning policy while leaving the header as the sole API
parameter documentation. The documentation rerun is pending; no numerical
source or test expectations change.

## Scientific source documentation acceptance (2026-12-06)

The D1--D7 documentation review is complete. It covers the entire
150-file production Makefile inventory: 100 Fortran compilation units,
49 shared include fragments and one C interoperability source. The
review addressed file and declaration descriptions, physical and
numerical assumptions, argument contracts, data ownership and major
computational blocks. The enforced standard is maintained in
[FORTRAN_STYLE.md](FORTRAN_STYLE.md). Doxygen includes the C source and
a shared-kernel reference generated from fragment headers and the
actual INCLUDE graph, with revision-pinned source links.

The accepted documentation revision is
[8fcbadb](https://github.com/demichie/IMEX_SfloW2D_dev/commit/8fcbadba0cff8b6bb152390cea8ea843680b5465).
Both workflow conclusions were independently retrieved from GitHub:

- [Static source and documentation audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47698619058):
  success, including the strengthened source-documentation checks.
- [Publish documentation (MkDocs + Doxygen)](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47698689936):
  success with the strict Doxygen warning policy.

The full GitHub comparison against the audit starting revision
[0ddadec](https://github.com/demichie/IMEX_SfloW2D_dev/commit/0ddadecca1d5c08558d557fc818feec1132123fd)
was independently inspected. All 150 production source diffs were
available, and the added and removed line counts matched the comparison
metadata for every file (3,717 additions and 857 deletions in total).
All changed Fortran and include lines are ordinary comments or blank
lines; the C changes consist exclusively of added Doxygen comment
blocks and blank lines. No executable lines or compiler directives
were changed. The optional CI comparison input is not exposed by the
retrieved workflow metadata; the full diff inspection provides
independent evidence of source preservation.

This is documentation and static-contract acceptance, not new
scientific validation or a fresh numerical regression campaign.
The accepted numerical checkpoint and its validation scope remain
unchanged.

## Gas transport sensitivity study (2026-12-06)

All three validation workflows completed successfully at
[70d7070](https://github.com/demichie/IMEX_SfloW2D_dev/commit/70d70708b92c1f04e99023c079a57a16d539f4f0):
[static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47567110817),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47567099882)
and [solver integration/OpenMP](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47567087589).
These are the confirmed workflow conclusions at that exact SHA.

A separate sensitivity study compiled the extracted production REAL
viscosity and terminal-settling formulas with minimal material and
configuration declarations in GNU Fortran. It was not a full repository
build. The matrix contains 381,546 states: 47 temperatures (280--1200 K,
20 K step), 66 gas compositions on the ternary mass-fraction simplex
(0.1 spacing), 41 logarithmic diameters (1 micrometre--10 mm, 0.1 decade
spacing) and three solid densities (1500, 2000, 2500 kg/m3).
Pressure is 101325 Pa, gravity 9.81 m/s2, species gas constants are
287.05, 461.52 and 188.92 J/(kg K) for air, H2O and CO2.
Air Sutherland parameters are 1.716e-5 Pa s, 273.15 K and 110.4 K.
Collective drag and concentration hindrance are excluded.

The maximum relative force-balance residual was 1.00e-11 in both
-O0 with runtime checks and -Ofast; the largest cross-profile relative
terminal-speed difference was 8.66e-12. The study uses an independent
force balance, not a separate experimental drag calibration.
The optional [study driver](../TESTS/TEST_SOURCE_REGISTRY/study_gas_transport.f90)
links the actual production modules via the existing source-registry
runner. Its syntax and execution were checked with an extracted-module
harness (including the production ideal-gas specific-volume expression);
the complete production-linked run remains to be verified.

At 600 K for 2500 kg/m3 particles, the relative speed changes versus
pure air, at the same temperature and pressure, were:

| Diameter | 50% H2O | Pure H2O | 50% CO2 | Pure CO2 |
| --- | ---: | ---: | ---: | ---: |
| 1 micrometre | +20.25% | +40.74% | +5.07% | +12.19% |
| 10 micrometres | +20.24% | +40.71% | +5.04% | +12.12% |
| 100 micrometres | +19.34% | +38.53% | +2.77% | +6.18% |
| 1 mm | +15.82% | +30.46% | -5.35% | -11.59% |
| 10 mm | +14.19% | +26.80% | -8.95% | -18.88% |

In the Stokes limit the speed is proportional to the inverse dynamic
viscosity, with only the small buoyancy correction depending on gas
density. On the high-Re constant-drag branch it is independent of
viscosity and scales approximately as the inverse square root of gas
density. Steam increases the predicted speed in both limits; CO2 may
reverse the sign as diameter increases. Intermediate-regime effects
are coupled, not additive. At 600 K, for pure CO2 the sampled crossover
is between 158 and 200 micrometres.

The sweep includes mathematical states outside equilibrium single-gas
phase applicability. At one atmosphere, the approximate saturated
water mass fraction in an air-water mixture is 0.0061 at 280 K,
0.0220 at 300 K and 0.303 at 350 K (ideal partial pressure and
IAPWS saturation-pressure relation). Condensation is not included.
At the smallest diameters the continuum spherical drag law may
require a rarefaction/slip correction, especially at high temperature.
No such correction or additional physics is introduced here.
The water correlation is evaluated at 1200 K slightly beyond the
previous reference-test endpoint (1173 K). This study checks sensitivity
and numerical consistency, not experimental mixture accuracy.

For Keim, the exact normalized moment coordinates remain thickness
and the settling ratio if gas composition and temperature are
vertically uniform within the gas phase. The existing moment assembly
already distributes carrier moments by constituent volume shares.
The current temperature-only settling-speed and upper-envelope fields
are specific to air. A mixture implementation must replace that
lookup contract, propagate composition and temperature derivatives,
and retain a verified conservative basal bound. Additional moment
dimensions are not justified by this closure. Sampled extrema are not
certified domain bounds.

### Terminal-speed complex-step prerequisite for Keim

An extracted-kernel GNU Fortran harness compared the new implicit
first-order tangent with centered differences and an independent
complex drag-force balance over 5,904 states per compiler profile:
41 diameters from 1 micrometre to 10 mm, nine carrier densities from
0.2 to 1.8 kg/m3, eight inverse viscosities from 1e4 to
1e4*2**3.5 s/m2, solid density 2500 kg/m3 and both collective-drag
off and on (A=0.005, B=0.5). The simultaneous relative perturbations
of density and inverse viscosity were 1 and 0.37 times 1e-20.
There were 4,864 subcritical and 1,040 plateau states. The maximum
centered-difference discrepancy divided by the real speed was
1.27e-10 (strict) and 1.13e-10 (-Ofast). The independent force
derivative residual divided by the force scale was below 5e-10.
The maximum relative change of the REAL speed against the extracted
original implementation was zero (strict) and 2.23e-16 (-Ofast).
No numerical drag formula or convergence tolerance was changed.
These measurements used an isolated harness with minimal material
and configuration declarations, not the complete solver.
The source-registry regression contains the corresponding matrix;
full production-linked CI is pending on this change.

### Gas-mixture domain enclosures

All three validation workflows passed on the terminal-speed tangent revision
[e155d23](https://github.com/demichie/IMEX_SfloW2D_dev/commit/e155d233f819b98b7d288cc6c2a7d9df4edda941):
[static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47626393371),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47626386375) and
[solver integration/OpenMP](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47626377866).

The gas transport module now provides analytical density and viscosity
enclosures for all compositions of the configured gas species on a
temperature interval. The derivation is in the
[gas transport reference](../src/physics/gas_transport/README.md).
The extracted REAL kernel harness passed in GNU Fortran strict
(-O0 with runtime and floating-point checks) and -Ofast:
16,500 gas states and 82,500 terminal speeds per profile, covering 25
temperature intervals from 250 to 1500 K, five temperatures per interval,
66 ternary gas-phase mass compositions, constant and variable viscosity,
and five particle diameters from 1 micrometre to 10 mm at 2500 kg/m3.
No enclosure violations occurred within the numerical comparison margins.
These are mathematical and numerical tests, not independent experimental
transport validation or directed-rounding interval arithmetic.

The production-linked regression contains the same matrix. The existing
pure-air generator uses the common enclosure; the NetCDF lookup and
runtime profile contract are still unchanged. All three validation
workflows passed at
[271470a](https://github.com/demichie/IMEX_SfloW2D_dev/commit/271470a5ec527a4cc1c7618534528224eccadf24):
[static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47628329723),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47628321888)
and [solver integration/OpenMP](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47628313664).
Additional gases in Keim remain disabled.

### Auxiliary terminal-speed lookup comparison

A test-only packed triangular composition lookup was compared with the
direct Wilke/species viscosity and terminal-settling kernels. Linear
interpolation in T and barycentric linear interpolation in composition
use six grid vertices per query. Temperature spans 250--1500 K,
pressure is 101325 Pa, air/H2O/CO2 gas constants are 287.05, 461.52 and
188.92 J/(kg K); air Sutherland parameters are 1.716e-5 Pa s, 273.15 K
and 110.4 K. The catalog contains 100 micrometre / 1500 kg/m3 and
400 micrometre / 2500 kg/m3 particles, without collective drag.
The 32,768 deterministic off-grid ternary gas states include mathematical
compositions outside equilibrium single-gas phase applicability.

A separate test of 4,096 dilute wet states uses the existing
Gauss--Seidel/Aitken inverse, conservative moment assembly and a common
33 by 129 reduced Keim moment grid on h=0.5--0.8 m and q=0.001--1
(log-spaced q nodes, linear interpolation in physical q). Both methods
use identical direct-map targets, the same integrated composition
(0.04 and 0.06 solid mass fractions, 0.90 total carrier fraction),
h=0.6--0.7 m, U=15--20 m/s and T=400--1200 K. Uniform momentum seeds
are used at the reference thickness and temperature, as appropriate to
this isothermal closure. The first-moment and basal-factor test grid
is not a production table, and the nominal basal-factor guard of
0.005 is not a certified packing envelope. The inverse uses a scaled
residual tolerance of 1e-10. The recovered lookup primitives are
also checked with the direct-map evaluator against the same target.

Local runs used an extracted/reconstructed REAL harness of the
production gas transport, settling, Keim quadrature and moments,
conservative assembly and generic inverse procedures, not the full
NetCDF reader or production module build. GNU Fortran 14.2.0,
x86-64 virtual AMD EPYC 9V74, -O0 with runtime and floating-point
checks and -Ofast -funroll-all-loops, OpenMP teams of 1 and 4,
OMP_PROC_BIND=close and OMP_PLACES=cores. Five timed repetitions
after warm-up, four sweeps per repetition, interleaved path order.
Serial versus threaded results and inverse work agreed within each
compiled path (exact comparison of arrays in the benchmark).
No inverse failed. The timing ratios are platform/workload-specific.

| T nodes | Composition vertices | Speed bytes | Maximum relative speed error | Max. scaled T-slope error | Max. scaled composition-slope error | Max. recovered primitive error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 26 | 66 | 27456 | 3.284e-3 | 6.659e-2 | 1.502e-2 | 1.697e-5 |
| 51 | 231 | 188496 | 1.061e-3 | 4.259e-2 | 8.070e-3 | 3.944e-6 |
| 101 | 861 | 1391376 | 3.177e-4 | 2.284e-2 | 4.006e-3 | 1.009e-6 |
| 201 | 3321 | 10680336 | 8.414e-5 | 1.054e-2 | 1.914e-3 | 2.546e-7 |

Slope errors are absolute differences from centered direct derivatives
scaled by local speed (and by T for the temperature derivative), not
relative errors divided by the derivative itself. Interpolation knots
have one-sided slopes. These sampled errors are not uniform mathematical
bounds. At the 101 by 861 resolution the maximum speed error is
below the historical 0.25*0.002 Keim settling interpolation budget;
the slope error remains a separate acceptance issue.
The bytes count stores only both class speeds, without upper envelopes
or metadata. At this resolution the maximum direct-map residual of the
lookup inverse is 1.030e-6, versus approximately 1e-10 for direct
inversion. The mean map evaluations per inverse are 6.748 for both.

Optimized median ns per pair of speeds and ns per inverse at the
101 by 861 resolution were, respectively, 464.36 versus 14.68
and 4307.77 versus 1297.26 (one thread); 133.85 versus 6.82
and 1204.63 versus 379.96 (four threads). The lookup therefore reduced
this inverse's wall time by factors of about 3.32 and 3.17.
The smaller earlier speed-only runs and the combined runs gave
consistent qualitative results; no full-solver speedup is inferred.
In strict compilation the corresponding inverse ratios were 1.87
and 1.72. Direct repeated evaluation can be more expensive than
a locally reused result when T and composition are unchanged; this
benchmark does not include that optimization, nor time complex-step
inversion or the full solver. Memory and cache costs will also depend
on the real particle catalog. Derivative accuracy, conservative
upper envelopes, experimental transport accuracy and application
validation remain outstanding. The existing production lookup is
not removed or duplicated.

The optional [benchmark driver](../TESTS/TEST_SOURCE_REGISTRY/benchmark_settling_lookup.f90)
is linked by the source-registry runner to the actual production
modules and offline Keim reference kernels when requested.
Its full production-linked run is still to be verified; local
measurements used the extracted harness described above.

### Packed composition lookup and local transport enclosures

The common composition geometry was tested in an isolated GNU Fortran
harness with a minimal wp declaration. Across zero, one and two
additional gases, and edge subdivisions 1, 2, 4, 8, 16 and 32 where
applicable, 853 vertices and 14,290 cell stencils per compiler profile
passed exact affine reconstruction and complex-step derivative checks
within the stated tolerances. The REAL and COMPLEX paths choose the
same cell, including one-sided choices at knots and pure-gas vertices.

The local carrier-bound extension was tested against the extracted
REAL gas transport and terminal-speed kernels on 273,750 gas states
and 547,500 speeds per profile (-O0 with runtime/floating-point
checks and -Ofast). The matrix covers zero, one and two additional
gases, eight subdivisions per composition edge, 25 temperature
intervals from 250 to 1500 K, both constant and variable viscosity,
and two particle classes. Some boundary and lower-dimensional samples
repeat intentionally. No sampled enclosure violations occurred within
the comparison margins. The maximum ratio of full-simplex to local
viscosity interval width ratios (nu_hi/nu_lo) was 5.32.
The analytical derivation does not assume sampled extrema are bounds.

The new offline generator and runtime reader use packed simplex
vertices in the terminal-speed datasets and retain the original
two-dimensional reduced moment grid. Additional-gas catalog metadata
is checked against the solver inputs. The source-registry regression
contains the geometry and enclosure tests, while the vertical-profile
suite generates H2O, CO2, ternary and constant-viscosity tables and
exercises moment reconstruction, independent off-grid upper bounds,
pure/trace gases, invalid material metadata and Cartesian
REAL/COMPLEX conservative conversions. At this stage the simulation
guard against additional gases with nonuniform profiles was retained.
The subsequent integrated validation is recorded below.
The default 0.05 sampled slope tolerance for mixed-gas generation
is a provisional numerical setting, not a validation of derivative
accuracy at all off-grid states.

### Mixed-gas Keim full-solver activation

All three workflows passed at
[081741c](https://github.com/demichie/IMEX_SfloW2D_dev/commit/081741cc110e6054184dd7ef4eb3eb0bf97dcd27):
[static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47632211593),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47632201877)
and [solver integration/OpenMP](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47632189538).
The optimized and strict integration jobs completed the existing
profile transport and wet-domain comparisons. This validates the
production-linked lookup and runtime regressions before removing
the full-simulation additional-gas guard.

The new application matrix removes only that guard. The independent
test map reconstructs isothermal momentum from the tabulated solid
first moment and aggregate carrier density; each gas inventory and
sensible heat is recovered separately. The homogeneous cases compare
eight fixed 0.02 s Newton drag steps against an independently solved
conservative backward-Euler equation. The closed moving patch tests
1600 cells on the existing 400 m domain for 0.16 s, with compact
composition and temperature perturbations; it checks solid, additional
gas, residual-air, total mass and thermal content, positive accepted
timesteps, all thickness regimes and propagation of the gas perturbation.
The catalogs are air, air/H2O, air/CO2 and air/H2O/CO2, with a matched
uniform ternary patch as a timing control. Each case is run with one
and four requested OpenMP threads; the accepted timestep sequence,
Newton work counts and conservative fields are compared. Timing
includes startup, diagnostics and output, excludes table generation
and independent postprocessing, and is not a kernel-only measurement.

The full-solver activation matrix passed both optimized and strict-debug
jobs in [solver integration/OpenMP run 47638518572](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47638518572)
at [88bc624](https://github.com/demichie/IMEX_SfloW2D_dev/commit/88bc624541d8ef924daf52f47d7819974ea7a77d).
The two preceding test-fixture corrections set the transverse center to
0.5 m for a one-row domain and explicitly disable SERIAL_FLAG. Neither
changes the Fortran solver or acceptance tolerances. The static audit
and cell regressions passed on the preceding solver revision 7edfcae
([static audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47634478391),
[cell physics](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47634469047));
they were not rerun at 88bc624.

The application evidence was independently re-read from the two
downloaded workflow artifacts, containing 18 runs each:

| Archive | SHA-256 |
| --- | --- |
| profile-transport-optimized-47638518572.zip | e2f57df4b20de36cf3efc8496466d6311acd7740943eadd8569a2ac240ab6629 |
| profile-transport-strict-debug-47638518572.zip | 4d7966f9a94c871c8127dad85fd79d2f1f638f61c1406ff857d8b497cfccc626 |

Maximum scaled closed-patch inventory errors across the five patch
configurations, both thread counts and all output times:

| Inventory | Optimized | Strict-debug |
| --- | ---: | ---: |
| Total mass | 1.747e-16 | 1.747e-16 |
| Sensible heat | 1.436e-16 | 1.436e-16 |
| Solid mass | 8.882e-16 | 8.882e-16 |
| H2O mass | 6.441e-16 | 6.441e-16 |
| CO2 mass | 1.007e-15 | 1.007e-15 |
| Residual air mass | 1.305e-15 | 1.142e-15 |

The existing acceptance tolerance is 1e-8. All 61 pairs of conservative
snapshots per build (122 pairs in total) were byte-identical between one
and four requested threads. The maximum difference between builds,
scaled by max(1, abs(q_optimized), abs(q_strict)), was 1.3651e-11.
All 36 runs completed. Every patch accepted 128 steps. The homogeneous
drag runs each solved 512 cumulative cells in 512 Newton iterations;
their maximum discrete momentum residuals and the patch Newton work
were:

| Carrier/closure | Drag residual (max over builds) | Patch solved cells | Patch Newton iterations |
| --- | ---: | ---: | ---: |
| Air, Keim | 5.906e-6 | 46838 | 48500 |
| Air/H2O, Keim | 5.825e-6 | 46838 | 48492 |
| Air/CO2, Keim | 6.236e-6 | 46838 | 48500 |
| Ternary, Keim | 5.957e-6 | 46838 | 48497 |
| Ternary, uniform | Not tested | 46841 | 48508 |

The drag residual tolerance remains 3e-5. Patch Newton iteration
counts are identical between builds and thread counts and differ
negligibly between the closures. This does not measure the cost of
an individual Newton iteration or its internal profile inversions.

For the single solid class and 400--500 K application domain, the
generated tables have the following dimensions and sampled errors
(optimized generator):

| Carrier | T nodes | Composition vertices | h x ratio nodes | NetCDF bytes | Speed error | Moment error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Air | 5 | 1 | 68 x 39 | 133924 | 2.524e-4 | 1.152e-3 |
| Air/H2O | 9 | 11 | 75 x 60 | 224852 | 8.426e-5 | 9.399e-4 |
| Air/CO2 | 6 | 11 | 71 x 53 | 188740 | 2.618e-4 | 7.480e-4 |
| Ternary | 9 | 66 | 75 x 64 | 247732 | 1.022e-4 | 9.791e-4 |

The largest mixed-gas sampled scaled T and composition slope errors
are 1.694e-4 and 1.486e-3, respectively, below the configured 0.05.
These are generator probes, not uniform error bounds or transport-data
validation. All mixed application tables retain ten composition edge
subdivisions. The separate auxiliary lookup and reduced moment grid
remain the accepted representation.

The numerical mixed-gas Keim implementation and application milestone
is accepted for the tested single-layer, one-dimensional, dilute,
fixed quadratic-resistance domain, with the established source and
packing restrictions. This does not validate additional source
combinations, low-speed states, general two-dimensional or coupled
profiles, equilibrium phase changes or accuracy against independent
transport experiments. The independent physical transport-data study
remains outstanding.

#### Performance baseline for the next optimization phase

Wall-clock seconds from the same artifacts (one repetition per
configuration, including startup, diagnostics and output):

| Patch | Optimized 1 | Optimized 4 | Strict 1 | Strict 4 |
| --- | ---: | ---: | ---: | ---: |
| Air, Keim | 3.572 | 1.873 | 11.187 | 6.381 |
| Air/H2O, Keim | 4.073 | 2.173 | 13.141 | 7.389 |
| Air/CO2, Keim | 3.772 | 2.018 | 12.439 | 6.930 |
| Ternary, Keim | 4.273 | 2.271 | 13.641 | 7.793 |
| Ternary, uniform | 0.565 | 0.317 | 1.518 | 0.917 |

Ternary Keim/uniform ratios are 7.56 and 7.17 (optimized, one/four
threads) and 8.99 and 8.50 (strict). The optimized one-thread ternary
Keim/air Keim ratio is 1.20. The solver's reported single-thread
iteration CPU time is 4.161 s for ternary Keim versus 0.453 s for
uniform (ratio 9.19). These short, single-repetition CI measurements
are a screening baseline, not a local-machine performance acceptance
criterion. No LIE_PROFILE phase measurements were present in the
uploaded logs. They do not identify a kernel bottleneck.

Performance work is independent of the accepted numerical milestone.
See the [HPC roadmap](ROADMAP_HPC.md#vertical-profile-performance)
for the source-level audit and the
[profiling protocol](../TESTS/TEST_VERTICAL_PROFILES/README.md#vertical-profile-profiling)
for obtaining phase and sampling evidence without changing the model.

## Current property coverage

`Defined` means a current executable requirement or explicit scope
contract exists; it is not a permanent PASS for future revisions.
`Partial` means additional quantitative current-solver or application
coverage remains necessary. The [machine-readable runner plan](../TESTS/ACCEPTANCE/acceptance_plan.json)
contains the suite names and scope; test implementations are authoritative
for individual thresholds. Requirements inherited from previous verification
are retained as physical properties rather than stage-specific machinery.

| Property | Runnable reference suites | Scope |
| --- | --- | --- |
| Fixed-bed lake at rest with slope/curvature combinations | `TEST_SPATIAL_OPERATOR`, `TEST_PCCU_LAKE_AT_REST`, `TEST_HYDROSTATIC_PATH`, `TEST_CURVATURE_SOURCE`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain the fixed finite-time smooth, one-cell and parabolic 1D/2D liquid lakes, all slope/curvature combinations, and the independent face/path tests. |
| No uphill leakage and refinement behavior | `TEST_PCCU_INCLINED_EXCAVATION`, `TEST_PCCU_GATE_H`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain Gate-H aggregate, zero-uphill and independent field limits, one-dimensional excavation and Ritter refinement. |
| Positive reconstruction, compatible mean momenta and velocity bounds | `TEST_SPATIAL_OPERATOR`, `TEST_HP_RECONSTRUCTION`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain existing face tests, accepted-state material contacts and near-dry geometry. Check exact dry and prescribed wet face depths and characteristic bounds in all four HP modes. |
| Smooth, rough, seeded continuous Q1 beds and wet/dry transport in 1D/2D | `TEST_SPATIAL_OPERATOR`, `TEST_TOPOGRAPHY_FACES`, `TEST_PCCU_LAKE_AT_REST`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain seeded near-dry, rough and compact fronts, axial/oblique ramps, mixed Hessian, circular refinement and rotation comparisons with the independent current KT reference. |
| Variable-composition transport and signed component conservation | `TEST_STATE_CONVERSION`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain stationary density/pressure equilibria and signed moving contacts for supported liquid-solid and gas-solid/additional-gas closures, constituent/residual-carrier/sensible-energy budgets. A separately prognostic liquid fraction in a gas carrier is outside the canonical layout. |
| Spatial residual, CFL and time integration against independent references | `TEST_SPATIAL_OPERATOR`, `TEST_PCCU`, `TEST_HYDROSTATIC_PATH`, `TEST_PCCU_GATE_H`, `TEST_CFL_POLICY`, `TEST_LIE_CONVERGENCE`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain the fixed independent Lie temporal and finite-time spatial matrices, spatial/CFL policy, x/y/point-grid, event and growth checks. No universal nonlinear stability or raw-stage claim. |
| Mass conservation and symmetry | `TEST_PCCU_GATE_H`, `TEST_SPATIAL_OPERATOR`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain component/carrier and thermal budgets, quarter-turn covariance, and absolute and evolution circular harmonic bounds. |
| Actual one/four-thread equivalence | `TEST_SPATIAL_OPERATOR`, `TEST_PCCU_LAKE_AT_REST`, `TEST_PCCU_INCLINED_EXCAVATION`, `TEST_PCCU_GATE_H`, `TEST_BINARY_RESTART`, `TEST_STOCHASTIC_RESTART`, `TEST_MASS_EXCHANGE`, `TEST_SPATIAL_EVOLUTION` | Defined: Retain exact same-build one/four-thread output fields and accepted times for each fixed spatial case, and the other suite-specific comparisons. Different compiler profiles need not be bitwise identical. |
| Exact deterministic and stochastic continuation | `TEST_BINARY_RESTART`, `TEST_STOCHASTIC_RESTART`, `TEST_RHEOLOGY_FROUDE` | Defined: Keep original-duration deterministic/stochastic restart regressions and complete output history comparisons, including actual team sizes and both profiles. |
| Solid/carrier and substrate availability and source-mask limits | `TEST_MASS_EXCHANGE`, `TEST_STATE_CONVERSION`, `TEST_BINARY_RESTART` | Defined: Retain flat one/four-vertex identity, per-class and carrier limits, exhausted reserves, source masks, signed inflow and admissible conservative/thermal/pore-pressure transactions. |
| Global mass-lumped bed-volume identity including dry cells and boundaries | `TEST_MASS_EXCHANGE`, `TEST_TOPOGRAPHY_FACES` | Defined: Retain uniform-grid volume identity and seeded refinements, edges/corners and dry contributions; synthetic unequal-area algebra is not production nonuniform mesh support. |
| Exact nodal bed and inventory restart with evolving terrain | `TEST_MASS_EXCHANGE`, `TEST_BINARY_RESTART` | Defined: Retain real restart, nonzero resumed exchange and refreshed geometry tests. |
| Authoritative nodal bed and refreshed centers/faces/slopes/Hessian/metric | `TEST_MASS_EXCHANGE`, `TEST_TOPOGRAPHY_FACES`, `TEST_BINARY_RESTART` | Defined: Retain independent Q1 and least-squares geometry checks, seeded 1D/2D updates and intermediate actual-team comparisons. |
| Local wet/dry geometric projection mismatch | `TEST_MASS_EXCHANGE`, `TEST_TOPOGRAPHY_FACES` | Defined: Retain signed/L1/Linf diagnostics, decreasing smooth and wet/dry area-L1 mismatch across three refinements, front localization and dry-source exclusion. Rough-rate stress requires conservation and finite geometry, not convergence. |
| Canonical HP-PCCU state, composition and sensible-thermal conventions | `TEST_STATE_CONVERSION`, `TEST_PCCU`, `TEST_PCCU_GATE_H` | Defined: Preserve canonical conversion, thermal/component identities and the sole production spatial backend. |
| Record exact revision, tools, compiler flags, input and output checksums | Runner / recorded evidence | Defined: Keep evidence for each new validation run, including failed cases, actual team sizes and reference hashes; archived evidence is available at its pinned revision. The audit runner does not grant scientific approval. |
| Clean strict/debug and optimized verification | `TEST_STOCHASTIC_RESTART`, `TEST_BINARY_RESTART`, `TEST_PCCU_GATE_H` | Defined: Require both current build profiles and relevant regressions; independent unit scripts retain their own flags. |
| Explicit tolerances and comparison policy | `TEST_PCCU_GATE_H`, `TEST_PCCU_LAKE_AT_REST` | Defined: Use the tolerances of each active regression, with no relaxation to obtain a pass. Exact same-build restart/thread comparisons remain exact where prescribed. Account for domain fluxes in open-domain mass budgets. |
| Representative long Etna and lava applications | `TEST_BINARY_RESTART`, `TEST_STOCHASTIC_RESTART` | Partial: Retain full-duration example protocols (Etna 200 s and Etna lava 3600 s in the recorded historical scope), not a claim of fresh full-duration validation on current code. Use current checkpoint/CSV interfaces and explicit boundary flux accounting. The 3600 s fixed-terrain Etna-Biagioli diagnostic budget has been accepted; its executable revision is not established (see application evidence below). |
| Scientific approval limited to verified configurations | Runner / recorded evidence | Defined: A passing executable or audit does not confer general scientific approval. Historical owner approval applies only to its recorded scope/revision; the physical-model roadmap lists remaining scientific limitations. |
| Input, restart, scientific field and CSV semantics | `TEST_STATE_CONVERSION`, `TEST_TOPOGRAPHY_FACES`, `TEST_BINARY_RESTART`, `TEST_STOCHASTIC_RESTART` | Defined: Preserve canonical layer initialization, exact full-state continuation, diagnostic origin and history, rejected malformed/incompatible histories, stochastic state and NetCDF composition/thermal semantics. |

### Fixed current-solver numerical verification campaign

The four bounded groups (Lie temporal accuracy, finite-time hydrostatic
equilibria, material contacts and component transport, and dynamic wet/dry
propagation/refinement/rotation) passed on the revision
`9e885ce685ae65444e7feebacc7dda978e68e237`. The current face,
spatial-residual and accepted-step observables recover the intended
physical requirements without restoring retired Runge–Kutta machinery.
The original quantitative definitions and reports remain pinned in the
[pre-consolidation evidence](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/docs/acceptance)
and [historical tests](https://github.com/demichie/IMEX_SfloW2D_dev/tree/6650582fea44ca5bcbeeb73fc5f631ba0e7bd166/TESTS).

[TEST_LIE_CONVERGENCE](../TESTS/TEST_LIE_CONVERGENCE/README.md)
covers quadratic drag (explicit, Newton and analytic), coupled Newton
viscous drag/cooling, noncommuting analytic subflows, spatial plus explicit
source integration with zero and positive group IDs, and a smooth
two-layer settling/drag trajectory. It retains actual accepted steps,
independent finite-time references and the original order and map limits.

[TEST_SPATIAL_EVOLUTION](../TESTS/TEST_SPATIAL_EVOLUTION/README.md)
covers the following fixed configurations per build profile:

| Family | Configurations |
| --- | ---: |
| Smooth, one-cell and parabolic lakes | 24 |
| Stationary material density and pressure equilibria | 20 |
| Signed translating material contacts | 16 |
| Ritter dry-bed release | 3 |
| Inclined excavation | 4 |
| Seeded rough, drainage, compact and inclined compact fronts | 8 |
| Mixed-Hessian moving and stationary cases | 8 |
| Axial/oblique ramps and quarter turns | 4 |
| Circular dry-exterior expansion | 3 |
| Total | 90 |

Each configuration compares actual one- and four-thread teams with exact
parsed conservative fields and accepted timestep histories. Both build
profiles passed all 90 configurations (360 solver executions in total)
and the eight refinement/differential checks. These counts describe the
fixed matrix, not every physics or compiler configuration. The existing
face and step-wise tests remain required. The roundoff limits remain
32768 binary64 epsilons for closed inventories and component/temperature
bounds, multiplied by the number of accepted steps for independent
finite-time field comparisons; the stationary material equilibrium limit
is unmultiplied. The other predeclared analytical and refinement bounds
are unchanged.

#### Verified execution records

| Workflow and run | Tested revision | Retrieved result |
| --- | --- | --- |
| [Solver integration 47514889501](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47514889501) | `9e885ce` | Both optimized and strict-debug integration jobs, including Lie and spatial matrix steps and binary/stochastic restarts, succeeded. The two-layer Etna and end-to-end OpenMP jobs also succeeded. |
| [Cell physics and numerical regressions 47514723557](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47514723557) | `9e885ce` | State, physical-source and spatial jobs succeeded. |
| [Static source and documentation audit 47514258001](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47514258001) | `a7d680e` | Successful audit of the preceding revision. |
| [Compact-front compiler diagnostics 47514221707](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47514221707) | `a7d680e` | Four compiler profiles and comparison job succeeded; quantitative evidence below. |

These results were retrieved from GitHub Actions on 2026-12-05.
They do not certify later revisions. The final matrix result is based on
successful job/step metadata and the fixed runner contract; numerical
per-case metrics for run 47514889501 were not retrieved from its archives.

#### Compact-front floating-point diagnosis

The supplied comparison artifacts from
[run 47513689750](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47513689750)
(`9e9c89a`, before dry-depth finalization) and
[run 47514221707](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47514221707)
(`a7d680e`, after it) contain the measured values below for
`dynamic_compact-slope-0-curvature-0`. The metric is the maximum scaled
absolute difference of mass and the two momenta over accepted states,
using the fixture component scales.

| Observable | Before | After |
| --- | ---: | ---: |
| O0/O2/O3 mutual difference | 0 | 0 |
| O0 versus Ofast | 1.0914123664e-10 | 1.2309984985e-14 |
| O0/O2/O3 versus independent Python | 1.0915306357e-10 | 6.0382529357e-17 |
| Ofast versus independent Python | 4.8328201044e-13 | 1.2293882977e-14 |
| Recorded faces, O0/O2/O3 | 12838 | 12825 |
| Recorded faces, Ofast | 12832 | 12825 |

All profiles used the same ten accepted steps; the state and face
observers preserved their own production trajectories exactly. This is
evidence for the diagnosed near-dry characteristic inconsistency, not a
general proof of compiler invariance. The original ten-step field limit
is 7.2759576142e-11. The subsequent boundary-depth fix on `9e885ce`
preserves the imposed Dirichlet thickness directly before dry
classification; the successful spatial regression includes the new
threshold and wet-inlet tests.

The bounded numerical campaign is closed for its defined scope. Maintain
it as a regression suite; add cases only for a demonstrated defect or
new capability. Broader physical-model validation remains open. The lateral
packing observation and local diagnostic performance comparison are complete
for their fixed fixtures. No universal hyperbolicity,
nonuniform-profile or field-calibration claim follows from these results.

### Lateral boundary CFL and destination layer

The static audit identified distinct CFL and flux reconstructions at lateral
inlets. The corrected path removes the override, shares the actual inlet
traces and wave speeds, and assigns the unique lateral source to SOURCE_LAYER
(default 1). In paired runs the other layer retains its boundary conditions;
its population is governed by the existing interlayer transfer laws.
The isolated-layer and conditional coupled CFL formulas are unchanged.

The expanded TEST_SOURCE_MASS runner independently checks the dry-domain
inlet CFL on all four sides and both policies, a pulsed time window, mass,
solid and sensible-heat budgets, single-destination paired inflow, dry
recipient population via settling and elutriation, one/four-thread output
identity and invalid destination rejection. The closed-wall fixtures
retain the independently integrated inlet mass, solid mass and sensible
heat references. For active exchange cases, existing atmospheric buoyancy
removal is an external sink: mobile mass and heat plus the corresponding
removed quantities must match the independent inlet reference. Solid mass
remains independently checked. Isolated cases still require negligible
buoyancy removal. The relative test tolerance remains 1e-9.

#### Verified lateral and integration baseline (2026-12-05)

The tested revision is [4eb868916ca12445ee68a8ea63f40cbc8a2ef07e](https://github.com/demichie/IMEX_SfloW2D_dev/commit/4eb868916ca12445ee68a8ea63f40cbc8a2ef07e).
[Solver integration and OpenMP validation, run 47546626523](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47546626523)
completed successfully. Retrieved job and step metadata establish:

| Job | Verified scope | Result |
| --- | --- | --- |
| Optimized integration | Source mass and lateral CFL, Lie convergence, finite-time spatial matrix, profile transport and Keim comparison, seven Biagioli trajectories, integration suite, restarts, two-layer structural checks and HP-PCCU Gate H | PASS |
| Strict-debug integration | Same required integration checks, except the intentionally optimized-only Biagioli trajectory matrix | PASS |
| End-to-end OpenMP | Actual 1/2/4-thread comparison | PASS |
| Two-layer Etna | Short and extended conservation, restart and OpenMP checks | PASS |

This baseline includes conservative donor-inventory checks, atomic
antisymmetric interlayer transfer, and the non-worsening packing policy.
Maximum packing is a transfer constraint, not a global mathematical
state-admissibility requirement. The regression does not prove that the
spatial operator preserves the packing bound for every state.

The preceding supplied settling budget from revision `e9a3afa` showed
774.5554514185 kg prescribed inflow, 773.3599736163 kg mobile mass,
1.1954778022 kg buoyancy removal and a mobile mass residual of
-2.84e-13 kg. Solid mass was conserved to roundoff, and 357926.054 J
of removed sensible heat was accounted for. This established why the
old mobile-only assertion was inappropriate; it is not a measurement
from the later successful run. No solver physics or tolerance was
changed to correct that test.

The successful run retains `source-mass-packing-optimized-47546626523`
and `source-mass-packing-strict-debug-47546626523` artifacts containing
the inputs, solver logs and conservation ledgers. The isolated L1
observer on/off identity and active exchange thread comparisons are
verified by the passing runner. The supplied archives were subsequently
read directly for the quantitative observation below.

#### Quantitative packing observation on the validated baseline

Both source-mass archives of run 47546626523 were inspected: 56 solver
logs and 68,330 complete PACKING_FACE/PACKING_DIAG records, including
the one- and four-thread copies. Only the four active-exchange runs in
each archive emitted packing records. The startup precision was 33
decimal digits for the reference and 15 for the working kind. Records
were grouped by stage, layer, time and coordinates; only valid margins
were used. Interleaved stdout/stderr messages were excluded when
associating the complete packing records with their state vectors.
All packing record payloads, including state vectors, matched exactly
as multisets between one and four threads for each process and build.

Let the overpacking be max(0, alpha_s - alpha_max). All values below
are absolute dimensionless fractions, not percentages. The physical
maximum is 0.64. Counts refer to one thread per process and build;
face records are observations of selected traces, not cell states.

| Build / process | Face records / max conservative excess | Spatial records / max candidate excess | Lie records / max candidate excess | Max spatial increase | Max Lie increase |
| --- | ---: | ---: | ---: | ---: | ---: |
| Optimized / elutriation | 7873 / 6.0180e-13 | 1370 / 6.8010e-13 | 305 / 2.9678e-14 | 6.8010e-13 | 4.2157e-17 |
| Optimized / settling | 5914 / 4.6797e-13 | 1397 / 3.7639e-13 | 420 / 1.5496e-13 | 3.5067e-13 | 5.8865e-17 |
| Strict-debug / elutriation | 7697 / 5.4595e-13 | 1313 / 5.0002e-13 | 242 / 1.0599e-17 | 3.9130e-13 | 1.0599e-17 |
| Strict-debug / settling | 5985 / 6.8613e-13 | 1360 / 6.4830e-13 | 289 / 7.4076e-14 | 6.2245e-13 | 5.5880e-17 |

The number of distinct L1 cells with negative conservative post-stage
margins in the spatial/Lie records is respectively 106/9, 129/21,
107/1 and 134/8 in the table order. There were no L2 packing records.
The counts include repeated observations and records triggered solely
by primitive margins; they are not counts of distinct physical failures.
There are 15 observed positive increases of conservative overpacking
during Lie group 4 across the four configurations (1, 7, 1, 6 in table
order). Every increase is smaller than 6e-17. All recorded
conservative excesses are below 7e-13; the largest valid primitive
excess is 7.1621e-13.

The largest spatial increase occurs in optimized elutriation at
t=0.2777484952 s, L1 cell (9,9), entering a previously dry cell.
The reference evaluation of the stored spatial update gives an excess
of 6.1742e-13 and the rounded candidate gives 6.8010e-13, at a
total areal mass of 2.5951e-8 kg/m2. At fixed solid inventory and
temperature, the latter excess corresponds to an equivalent carrier
mass deficit of about 7.66 ULPs of the stored total mass. The estimate
is first-order and does not undo errors already in the flux residual.
The largest Lie increase occurs in optimized settling at
t=0.2578157134 s, L1 cell (1,12), with post-transfer areal mass
7.4696e-6 kg/m2. Negative conservative post-stage margins are not
confined to the very smallest inventories: the maximum spatial
areal mass among these observations is about 1.0773 kg/m2.

These magnitudes are compatible with working-precision arithmetic
amplified by the carrier/solid density contrast. The observation
supports the non-worsening source policy for these fixtures; no new
packing limiter or tolerance is justified by these data. It does not
prove global invariance or absence of substantial overpacking in
other configurations. Logs select negative or worsening events
rather than storing the full state distribution.

The archived conservation ledgers also show:

| Build / process | Final buoyancy mass removed (kg) | Max absolute system mass residual (kg) | Max absolute system thermal residual (J) |
| --- | ---: | ---: | ---: |
| Optimized / elutriation | 2.0389e-14 | 2.5224e-13 | 1.4342e-7 |
| Optimized / settling | 1.1954778022 | 2.8422e-13 | 1.3784e-7 |
| Strict-debug / elutriation | 2.0391e-14 | 9.9476e-14 | 1.3225e-7 |
| Strict-debug / settling | 1.6717402214 | 2.2737e-13 | 8.5682e-8 |

The settling sink differs between compiler profiles by about 0.4763 kg,
or 0.0615% of the prescribed inflow. Interlayer mass transfers remain
antisymmetric and the system budgets close in both builds. Same-build
thread identity does not imply cross-profile identity. The
neutral-buoyancy finalization is a plausible contributor to this
sensitivity, but the mechanism of the difference has not been isolated.
This is recorded as a limitation, not a basis for changing the
physical removal law or test tolerance.

The packing observation is complete for the tested baseline. No new
coupled hyperbolicity, universal packing invariance or field-calibration
claim is implied.

#### Local baseline performance comparison (2026-12-05)

The maintainer supplied the complete report.json and summary.csv from
the [local baseline comparison](../TESTS/TEST_LIE_OPENMP_BENCHMARK/README.md)
at runner revision `73dcb1cb10210ef1341ace612799e6dbf05675b3`.
Both files were inspected and the statistics recomputed from all 48
executions (eight warmups, forty measured samples). The two solver
revisions were identified by their unrenamed commit ZIP directories,
not independently verified Git checkouts. Recorded configure options
were identical (Conda gfortran and NetCDF on arm64 macOS 26.6.2).
The host reported 12 CPUs; every run used four OpenMP threads,
OMP_DYNAMIC=FALSE, OMP_PROC_BIND=CLOSE, OMP_PLACES=cores and one
BLAS thread. Compiler version and actual physical core placement
were not independently established.

The two workloads were EXAMPLE_2D (192 x-direction cells, 0.1 s,
CFL 0.06) and the canonical Etna two-layer elutriation example
(250 x 150 cells, 2 s). The timing metric includes startup,
three scheduled conservative outputs and the common all-step
timestep observer; it is not an isolated kernel measurement.
The samples below are wall seconds, excluding the warmup.

| Case / mode | Five measured samples (s) | Median (s) | Range (s) | Accepted steps |
| --- | --- | ---: | --- | ---: |
| Single / old off | 0.680898, 0.685516, 0.680696, 0.686180, 0.682543 | 0.682543 | 0.680696–0.686180 | 82 |
| Single / current off | 0.686269, 0.685681, 0.678909, 0.673992, 0.685342 | 0.685342 | 0.673992–0.686269 | 82 |
| Single / packing on | 1.014986, 1.007788, 1.000830, 1.014635, 1.013029 | 1.013029 | 1.000830–1.014986 | 82 |
| Single / budget on | 0.685769, 0.792874, 0.685631, 0.682239, 0.685345 | 0.685631 | 0.682239–0.792874 | 82 |
| Etna / old off | 3.105418, 3.155461, 3.107789, 3.052048, 3.163218 | 3.107789 | 3.052048–3.163218 | 44 |
| Etna / current off | 3.047951, 3.099051, 3.040989, 3.165602, 3.102506 | 3.099051 | 3.040989–3.165602 | 44 |
| Etna / packing on | 3.210527, 3.266509, 3.205481, 3.273731, 3.209934 | 3.210527 | 3.205481–3.273731 | 44 |
| Etna / budget on | 3.098573, 3.195597, 3.108363, 3.163059, 3.162577 | 3.162577 | 3.098573–3.195597 | 44 |

Ratios of median times for current off versus old off
(`4eb8689` versus `131200c`) give +0.410% and -0.281% for
single-layer and Etna respectively. The ranges overlap and
the differences are below the observed run-to-run spread.
There is no appreciable total-runtime regression in these
workloads. This does not isolate the cost of each code change
or the disabled conservation observer relative to a version
that predates that observer. Relative to current off, packing
observation costs +47.814% and +3.597%; the budget observer
costs +0.042% and +2.050% respectively. The single-layer budget
samples include one slow repetition; its median is not evidence
of exactly zero overhead. Keep the expensive packing observer
opt-in, not enabled for ordinary production simulations.

All accepted-time hashes match across all modes, repeats and
both revisions within each case. All six single-layer conservative
snapshot file hashes match across both revisions. In Etna the three
initial snapshot hashes match across revisions; the six later hashes
differ. The supplied hashes do not quantify the spatial field
differences. Final L2 masses are 32511.17464243486 kg (old)
and 32511.17464243406 kg (current), a difference of -8.004e-10 kg
(relative magnitude 2.46e-14). The current budget run confirms
28344.029799264626 kg cumulative net upward interlayer transfer.
The benchmark therefore exercises active exchange.
For each revision, all recorded conservative snapshot hashes
and accepted-time hashes are exactly identical across repeats
and, for the current revision, across diagnostic modes. This
establishes diagnostic neutrality at the recorded output precision
and for the accepted timestep histories, not internal-state bitwise
identity or cross-revision Etna field equivalence.

Evidence fingerprints (SHA-256):
- Supplied report.json: `e33347e644a4c7b83d9e967c4ddfd7d838d1f38149463d0ddde297e4765d1de1`
- Supplied summary.csv: `a8aefc132794c65cea813089a4c860d888f62879bba841ff9c906c24c51962c8`
- Old executable: `2a12039474ad3d11a3b9d3bacf129f21c0f8e336387fef6a1bb835f4a571dcf4`
- Current executable: `e84baf6b9264bad1625a24ad0fdf1a69114311686fb8a3cc043d7745d53e390f`

The planned local performance comparison is complete for these
two workloads and four-thread configuration. No general hardware
scaling or long-run application performance claim follows.
Use `4eb8689` and the existing scientific regressions as the
reference for subsequent interlayer simplification.

#### Interlayer consolidation checkpoint (2026-12-05)

The solver revision [eb9f225](https://github.com/demichie/IMEX_SfloW2D_dev/commit/eb9f2251624fcbba1ebfd69d817b85a2bbbae5e5)
passed [static source and documentation audit](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47559663493),
[cell physics and numerical regressions](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47559653544)
and [solver integration and OpenMP validation](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47559642370).
The workflow run metadata was checked against the exact head SHA and successful
conclusions. This covers the consolidated signed transfer, joint fixed-density
selection and shared affine packing polynomial, including the non-convexity
regression. It does not establish a performance improvement or cross-revision
field equivalence.

The subsequent mathematical review retained the current numerical selection
policy; no additional solver changes are justified by a continuous optimum
that would select different transfers.

#### Final controlled interlayer comparison (2026-12-05)

The maintainer supplied `imex-interlayer-final-results.zip` containing
`report.json`, `summary.csv` and both revisions' reference snapshots from
the updated runner (`fc1ac49`). The reference was `4eb8689` and the
consolidated solver was `eb9f225`. Both were identified by unrenamed commit
ZIP directories; their source trees were not independently authenticated.
The reference executable hash matches the preceding local comparison.
The report records identical configure arguments (Conda gfortran/NetCDF,
arm64 macOS 26.6.2), four OpenMP threads and the same affinity settings
and workloads as the earlier local comparison. Physical placement and
compiler version were not independently established.

All 48 sample records (eight warmups, forty measurements) were inspected.
The five measured wall-time samples per mode were independently reduced
to the following medians and ranges, matching the supplied CSV.

| Case / mode | Median (s) | Range (s) | Accepted steps |
| --- | ---: | ---: | ---: |
| Single / old off | 0.680084 | 0.676276–0.686170 | 82 |
| Single / current off | 0.681117 | 0.630923–0.683789 | 82 |
| Single / packing on | 1.010781 | 1.007845–1.012246 | 82 |
| Single / budget on | 0.685519 | 0.677080–0.685705 | 82 |
| Etna / old off | 3.055603 | 3.045102–3.110610 | 44 |
| Etna / current off | 3.107150 | 3.103340–3.162798 | 44 |
| Etna / packing on | 3.268469 | 3.155946–3.320972 | 44 |
| Etna / budget on | 3.103735 | 3.099770–3.162815 | 44 |

Current versus reference with diagnostics disabled: +0.152% (single)
and +1.687% (Etna). The single-layer timing ranges overlap substantially;
Etna shows a small measured slowdown, with a narrow overlap of ranges.
These are end-to-end wall times including startup, outputs and the common
timestep observer, not isolated limiter costs. No speedup is claimed.
Relative to current off, packing observation costs +48.401% and +5.192%;
budget observation gives +0.646% and -0.110%, the latter not a demonstrated
speedup. Keep packing observation opt-in.

All 24 records per case have identical accepted-time and snapshot hashes
across revisions, repetitions and diagnostic modes. All 15 pairs of retained
warmup snapshot files were independently hashed, verified against the report,
compared byte for byte and parsed numerically: six single-layer files at
24,576 rows each and nine Etna files at 37,500 rows each, including deposit
outputs and both layers at all three scheduled times. All 484,956 spatial
records and 1,679,868 non-coordinate scalar values per revision match exactly.
Maximum absolute differences and normalized L1/L-infinity errors are zero
for nonzero reference fields; zero reference fields also match exactly.
Final Etna L2 mass is 32511.17464243406 kg for both revisions; the current
budget runs report net upward interlayer transfer of 28344.029799264626 kg.
This verifies an active exchange case, not an inactive-source comparison.

Evidence SHA-256 fingerprints:
- Supplied ZIP: `c0d006fe467851590312aa017d38ad4c61e7d3ba30ab7385bb3a06267603b3e4`
- report.json: `e8f24dd349f818ee3ab9ec48a66369d19a5320702ed01bb0931be9ba89665442`
- summary.csv: `21a841909792999d7cfca68d3843a35b2b0a389a92064f12733c9757c0e167a5`
- Reference executable: `e84baf6b9264bad1625a24ad0fdf1a69114311686fb8a3cc043d7745d53e390f`
- Consolidated executable: `078c65bd02f5e07bac438ba49e4469bb7174ad78bc288833ea150225a0c56a9b`

Together with the three passing validation workflows, this closes the
interlayer numerical consolidation for its defined scope. The small Etna
wall-time increase does not justify another numerical redesign in this
campaign. Exact output equality is not a claim of internal bitwise equality
at every substep, universal equivalence, physical calibration, longer-run
performance or hardware scaling. Retain the scientific and HPC roadmaps.

### Two-layer integration and conservation

The active source registry tests and solver-validation workflow exercise
paired donor caps, packing, carrier/species/momentum/heat antisymmetry,
dry-layer population, Chézy momentum conservation and kinetic dissipation,
coupled pressure, restart and OpenMP. The extended Etna case checks
relative conservation at 1e-6 and cross-run comparison at 5e-10
(with its specified absolute floor); snapshot budgets use 2e-8.
The source ledger adds per-layer and system residuals and cancellation
of paired transfers. These are the existing test bounds, not general
accuracy claims. Source-level closure does not establish empirical
calibration, universal hyperbolicity or total thermodynamic closure.
The maintained [physical-model roadmap](ROADMAP_PHYSICAL_MODELS.md)
lists unresolved model questions.

## Vertical profile acceptance

### Keim

The supported one-dimensional single-layer moving dilute air-particle
closure passed its fixed scientific studies. The representative wet/dry
integration at `22e5be48` was reported successful by the maintainer.
No additional parameter campaign is required to close this restricted
implementation.

#### Evidence

| Study | Evidence and tested revision | Result |
| --- | --- | --- |
| Generator and runtime | [46596967135](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46596967135), 77da2a4; [46606230347](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46606230347), 9526bfa | Sampled inverse coverage and branch-local REAL/COMPLEX consistency |
| Offline energetic parameter study | [46883588893](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46883588893), a98e21c | 900 attempted; 593 admissible; 307 outside basal limit |
| Homogeneous columns | [46924276780](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46924276780), b329a40 | 48 trajectories; four states; one excluded by conservative safety margin |
| Smooth spatial identity | [46956279331](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/46956279331), da801f5 | 90 raw/table checks |
| S1 depth perturbation | [47052418258](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47052418258), 3d330ad | 18 trajectories |
| S2 velocity and S3 composition perturbations | [47167487572](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47167487572), 8f8c5d0 | 36 trajectories and 3 dense-output S1 repeats |
| W1/W2 thin activation and columns | [47183495933](https://github.com/demichie/IMEX_SfloW2D_dev/actions/runs/47183495933), 58d48ee | 396 local states, 1944 derivative records, 63 trajectories |
| Final wet/dry check | 22e5be48; maintainer report | Representative compact patch; ordinary solver integration checks |

Run links identify historical executions; artifacts may expire. See the
[fixed pre-consolidation roadmap](https://github.com/demichie/IMEX_SfloW2D_dev/blob/22e5be48b12267cbb18455931f693561465eaf52/docs/VERTICAL_PROFILES_ROADMAP.md)
for full experimental definitions, formulas and implementation details.

#### Scientific conclusions

The numerical momentum map is consistent with the normalized velocity
and concentration moments. Geometrical and Favre velocities differ
in stratified states. Raw and tabulated profiles were compared separately,
and homogeneous trajectories recover the backward-Euler source integration.
Smooth wet spatial runs show approximately first-order convergence of
the cumulative energy residual under refinement; local residuals also
depend on spatial differentiation and output sampling.

The kinetic energy $K=h\langle\rho f^2\rangle U^2/2$ and flux
$F_K=h\langle\rho f^3\rangle U^3/2$ are diagnostics. The third moment
is not prognostic. In a homogeneous column with fixed inventories the
kinetic loss rate is $K_P\tau_b$, where $K_P$ is the derivative with
respect to momentum at fixed inventories. The assumed full-profile
stress transfer $\mathcal D$ need not equal that loss. In sampled
strong-stratification columns the signed loss residual
$K_P\tau_b-\mathcal D$ can be substantial (approximately half the
kinetic loss in some tested trajectories). This is a closure limitation,
not a numerical instability.

For smooth isothermal flat-bed states with model hydrostatic energy H,
the diagnostic budget is $E_t+(F_K+2HU)_x=-K_P\tau_b+R_{sp}$,
where $E=K+H$. H represents the bulk hydrostatic closure rather than the
true stratified vertical potential. The spatial closure residual persists
under refinement, whereas the numerical residual decreases.
At the finest tested S1/S2/S3 grids its integrated absolute magnitude
for full Keim was about 10.7, 24.8 and 8.8 J/m, respectively
(0.12%, 0.27% and 0.10% of corresponding regional friction work).
These ratios depend on amplitude, time and control volume; they are not
universal bounds. The diagnostic sampling study used up to 129 snapshots
and demonstrated the need to distinguish postprocessing error from solver
error. The thin-layer reference uses actual blended local profiles;
a full-profile shear-transfer diagnostic is not assigned to partially
activated states. No smooth identity is applied at dry fronts.

The solver restrictions and accepted physical limitations are in
[Current architecture](CURRENT_ARCHITECTURE.md#4-general-vertical-profile-architecture).
Scientific extensions are in the physical-model roadmap. The study
scripts remain under [TESTS/TEST_VERTICAL_PROFILES](../TESTS/TEST_VERTICAL_PROFILES/README.md).

### Biagioli

The fixed column and spatial protocols were accepted within restricted
single-layer pure-lava physics. Reported outcomes and tested revisions:

| Revision | Evidence | Result |
| --- | --- | --- |
| `966c61b` | Profile configuration and activation: four ordinary workflows | Maintainer reported PASS |
| `5afc431` | Worker context and analytic deposit guards: four ordinary workflows | Maintainer reported PASS |
| `fffd2e1` | Cell physics and numerical regressions, fixed C1 and C2 | Maintainer reported PASS |
| `3e565be` | Cell physics and numerical regressions; Solver integration and OpenMP validation, including S1 | Maintainer reported PASS |

The final S1 run follows the fixed seven-trajectory matrix below. The following entries are **accepted bounds**, not
measured values extracted from CI artifacts:

| Gate | Accepted criterion | Reported result |
| --- | --- | --- |
| C1/C2 depth/mass | Relative error <= 1e-10 | PASS |
| C1/C2 temporal convergence | Reduction factor >= 1.8 on both refinements | PASS |
| C1/C2 temperature at finest step | <= 1% of reference temperature change | PASS |
| C1/C2 external heat budget | <= 0.2% of reference external heat losses | PASS |
| S1 closed-domain mass | Relative error <= 1e-8 | PASS |
| S1 spreading and dry deposit cooling | x95 advance >= 4 m; positive, stationary deposit cools without mobile flow | PASS |
| S1 nested-grid thickness | Fine-pair L1 <= 5%; no deterioration beyond 0.1 percentage point | PASS |
| S1 nested-grid front / sensible energy | x95 difference <= 4 m; energy difference <= 1% of initial excess heat | PASS |
| S1 OpenMP and restart | 1e-10 relative to reference field magnitude, absolute floor 1e-12 | PASS |
| S1 admissibility and output | Finite admissible inventories, positive timesteps, consistent deposit temperature | PASS |

These are reported gate results, not measured metrics recovered from
expired or unavailable artifacts. The source-registry regression also
retains the exact thermal and viscous near-dry Newton failure witnesses
and the fixed geometric source-cell checks.

### Fixed Biagioli scientific protocol

The protocol below fixes the physical inputs, comparisons and quantitative
thresholds for the production tests. Local profile, basal methods, paired
deposition, rejected publication, workset reconstruction and deposit-only
cooling are covered by the ordinary source regressions. Do not expand the
protocol after a pass.

#### C1 and C2: continuous column reference and temporal convergence

Use the production Lie executor on one spatially homogeneous column with zero velocity,
no geometry update, initial mobile depth 0.15 m, initial deposit depth 0.20 m,
mobile temperature 1200 K, ground and atmosphere 300 K, lava density 2600 kg/m3,
specific heat 1150 J/(kg K), conductivities 2 and 0.83 W/(m K), n=m=2,
h_min=0.1 m and transition ratio 2. Use purely convective atmospheric cooling
(coefficient 10 W/(m2 K), exposure one, emissivity zero). Both thermal sources share
one Newton group, followed by the explicit deposition group.

| Case | Initial deposit temperature | Constant deposition rate | Duration | Steps |
| --- | --- | --- | --- | --- |
| C1 | 850 K | 0 | 4096 s | 16, 32, 64 |
| C2 | 1400 K | 0.04/4096 m/s | 4096 s | 16, 32, 64 |

C2 exercises reverse internal heat exchange and a varying blended profile; the existing
local tests cover the creation of a new deposit, complete removal and dry-cell cooling.
The independent reference integrates the continuous coupled balances in depth and mean
temperature, including cumulative external atmospheric and ground heat losses. For
constant deposition rate r, the continuous energy transfer is rho_l c_p,l r T_b,omega;
the production scheme instead integrates the finite removed depth exactly. This distinction
is intentional and should disappear with time refinement. The reference uses classical
RK4 with 4096 and 8192 steps, whose final components must agree within 1e-9 relative
(with unit absolute scale for components smaller than one). No production source or
profile kernel is called by the reference.

Acceptance (both cases):

- Relative total depth/mass error at every step and final geometry error, normalized
  by initial total thickness, at most 1e-10; finite admissible positive inventories,
  zero momentum, unchanged unique deposit workset and no artificial total heat gain.
- At each refinement, the final maximum absolute temperature error and the external
  heat budget residual must decrease by a factor of at least 1.8 (observed order
  at least log2(1.8), approximately 0.85). This tests first-order Lie convergence,
  not exact agreement with a simultaneous thermal update at finite timestep.
- At 64 steps, the maximum final temperature error is at most 1% of the maximum
  reference temperature change; the absolute residual of the combined energy
  change plus independently integrated external losses is at most 0.2% of those
  external losses. Do not normalize these errors by the large absolute heat inventory.

The tests are part of `TESTS/TEST_SOURCE_REGISTRY/test_lava_newton_numerics.f90`,
run by the existing Cell physics and numerical regressions workflow. The log reports
both errors for every fixed resolution. The reference convergence is checked internally.

#### S1: one closed-domain spreading and immobilization experiment

Use a 600 m long, one-row slope (5% downslope in x), no injection, reflecting end
boundaries and no transverse flux. Per unit transverse width, release a compact
cosine-squared thickness distribution of height 0.6 m, centered at x=100 m with
half-width 30 m; cell-average the initial thickness. Set initial mobile temperature
1200 K, zero velocity and no initial deposit. Use the same thermal/material parameters
as C1/C2 with constant Newtonian kinematic viscosity 0.2 m2/s, zero yield stress,
constant explicit deposition rate 0.003 m/s, no bed geometry change, h_max=5 m,
and the same atmospheric/basal mixed Newton group followed by deposition.
Run to 240 s with output every 10 s. Use CFL 0.24 and maximum timesteps
0.25, 0.125 and 0.0625 s for cell sizes 4, 2 and 1 m respectively. Keep the existing
mass positivity limit; these are upper bounds, not forced timesteps. Set runout
stopping off and retain the actual accepted time history.

Run only the following seven solver executions: three grid/time resolutions using
one OpenMP thread, the 2 m case with 2, 4 and 8 threads, and one 2 m restart from
120 s using one thread through 240 s. Use the 2 m one-thread trajectory as the
restart/thread reference. No additional grid, timestep, deposition law, topography,
thermal parameter or field case is required.

Acceptance:

- All executions reach their scheduled end time with positive accepted timesteps,
  finite fields and nonnegative mobile/deposit depths and sensible energies. At each
  output the closed-domain total mass error per unit transverse width is at most
  1e-8 relative to its own initial mass; deposit mass is monotone. No mobile mass
  or deposited mass appears at the reflecting domain ends. Total sensible energy
  is nonincreasing within 1e-8 of its initial value, and must decrease overall.
  The exact discrete internal exchange tests and the independent external loss
  balance in C1/C2 are the quantitative energy-budget gate; S1 is not an instantaneous
  flux quadrature experiment across singular wet/dry interfaces.
- The 95th percentile of the cumulative mobile-plus-deposit thickness integral
  (x95, with piecewise-constant within-cell interpolation) advances by at least 4 m
  from its initial value during the run. At the final time at least one deposited
  cell is mobile-dry, has unchanged positive deposit depth over the last two
  outputs, and exhibits a decrease in deposit temperature during that interval.
- At each common output, conservative aggregation onto the coarser of each pair
  of nested grids gives the thickness-inventory relative L1 discrepancy (integral
  of absolute differences divided by initial integrated thickness). The 2-to-1 m
  maximum discrepancy is at most 5%, and no larger than the 4-to-2 m maximum
  discrepancy plus 0.1 percentage point. The maximum difference in x95 for the
  finer pair is at most 4 m. The maximum difference of total sensible energy
  for the finer pair is at most 1% of the initial sensible energy above the
  300 K baseline. These are engineering acceptance tolerances for the coupled
  wet/dry problem, not an asserted spatial convergence order at the front.
- Compare continuous/restarted and 1/2/4/8-thread results on the same grid at all
  common outputs: canonical conservative fluid fields, deposited thickness and
  deposited energy agree to 1e-10 relative to each field's maximum absolute
  reference magnitude (absolute floor 1e-12 in the corresponding units).
  Compare NetCDF deposit temperature to E_d/(rho_l c_p,l h_d) on positive-depth
  cells at the precision of the stored output. Do not require agreement of timing
  or output filenames. Rebuild the workset on restart, never serialize it.

S1 is implemented in `TESTS/TEST_VERTICAL_PROFILES/run_biagioli_spatial_validation.py`.
The optimized solver integration job executes the seven trajectories once (not twice
across build profiles). The opt-in `IMEX_ARCHIVE_CHECKPOINTS=1` retains the ordinary
binary checkpoint at each output, using the existing writer and unchanged format.
This permits a restart from the uninterrupted 120 s checkpoint and comparison of
canonical mobile and deposit inventories at every common output, independently of
NetCDF. The ordinary rolling restart and default output behavior are unchanged.
Fixed inputs, summaries and logs are retained with the existing integration evidence. No separate performance study is required: record runtime for
the four thread counts and check the existing compact workset invariant, not a
hardware-dependent speedup threshold.

#### Acceptance rule

The fixed protocol passes when C1 and C2 satisfy every numerical gate in both builds, S1 satisfies
every gate above, the four existing Actions are green, and the user documentation and
one reproducible example describe only the accepted functionality. Record the commit,
case metrics and pass/fail results in this verification document.
A passing case never triggers an extra case. A failure is investigated against its
original criterion; no tolerance is relaxed or fixture substituted solely to make it pass.
A demonstrated new defect may require a focused regression reproducing that defect, not
a new scientific campaign. Any change to scope or acceptance thresholds requires an
explicit decision and rationale before rerunning. No additional campaign is required for the restricted implementation after these gates.

Reference: Biagioli, de' Michieli Vitturi, Di Benedetto and Polacci (2023),
*Benchmarking a new 2.5D shallow water model for lava flows*,
[doi:10.1016/j.jvolgeores.2023.107935](https://doi.org/10.1016/j.jvolgeores.2023.107935),
equations (5), (10)–(18).

### Application evidence

The maintainer reported that the optimized eight-thread Etna-Biagioli
application completed 3600 s on the Newton robustness changes `72c3762`.
The supplied run used changing terrain rather than the checked-in
fixed-terrain example. Post-processing 61 native outputs showed a
maximum relative mobile-plus-deposit mass discrepancy of approximately
6.4e-15 against 6048 m3 injection, no boundary contact and consistent
bed projection. This is application evidence; the independent external
heat budget could not be closed from inventories alone.

The source-resolved diagnostic at `166ed05` adds independent rate
accounting; the current fixed S1 test checks source and combined thermal
closure at 1e-8 of initial sensible heat, in addition to the unchanged
original S1 criteria. The current restart regression checks the enabled
and disabled physical state, CSV completeness and restart continuity.
All requested Actions for that SHA were reported successful.
#### Accepted fixed-terrain Etna-Biagioli budget (2026-12-05)

The maintainer accepted closure of the application-budget check after
reviewing the reported analysis of the supplied input, solver log,
conservation_budget.csv and NetCDF fields. This was a distinct fixed-bed
run (SUBSTRATE%TOPO_CHANGE_FLAG=F), not a repeat of the earlier
evolving-terrain experiment. The reported setup was 250 x 150 cells at
10 m spacing, 3600 s duration, 60 s output interval, eight OpenMP threads,
1200 s injection at 1538 K, analytic Biagioli profiles and enabled
conservation diagnostics. The analysis covered 61 output times.

| Observable | Reported result |
| --- | ---: |
| Injected volume / mass | 6048 m3 / 15724800 kg |
| Maximum absolute system mass residual | 2.42e-8 kg |
| Maximum mass residual relative to injection | 1.54e-15 |
| Final mobile mass | 97.36377 kg |
| Injected sensible heat | 2.781245376e13 J |
| Atmospheric heat input | -4.7802711e12 J |
| Direct mobile-ground heat input | -1.5857766e4 J |
| Deposit-ground heat input | -1.3132934e11 J |
| Maximum absolute combined sensible-heat residual | 264122.64 J |
| Final residual relative to injected sensible heat | 9.50e-9 |
| Final residual relative to external heat losses | 5.38e-8 |
| Maximum absolute deposit thermal residual | 0.05286 J |
| Maximum reported relative CSV/NetCDF inventory discrepancy | 2.10e-15 |

No boundary flux or sea removal was reported. The spatial thermal
assembly and update residuals were below 0.001 J; the thermal residual
was almost entirely in the source ledger. Its attribution to Newton
convergence tolerances is plausible but not demonstrated. A
numerically negligible nonzero buoyancy mass ledger entry (approximately
6.39e-8 kg in magnitude) was also reported for this lava case; its
diagnostic interpretation was not resolved. Neither observation was
judged to require a new numerical campaign for this acceptance.

The maintainer accepted the mass and sensible-heat budgets, paired
internal transfers, inventory consistency and admissibility of the
reported output fields for this configuration. No application-specific
thermal tolerance had been fixed in advance; this is acceptance of the
reported quantitative results, not a retrospective numerical gate.
The exact executable commit was not established. These values reproduce
the preceding application analysis; the raw supplied files were not
reprocessed for this documentation update. This record is not a
certification of another revision, evolving terrain or general field
accuracy. The later local baseline comparison above is separate
from this lava application and does not measure its performance.

## Historical evidence policy

Detailed previous numerical reports, immutable JSON and the old
observation tools are recoverable at
[the pre-consolidation revision](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3).
For example, the owner-approved October long-run baseline
`3f7329c85d2e30e33cf68348721329f7726b01c1` is documented in
[the original restart evidence](https://github.com/demichie/IMEX_SfloW2D_dev/tree/166ed05ddd8006dc16b472e3574d820d2a12a7c3/docs/acceptance).
That approval applied to the pinned scope: Etna 200 s and Etna lava
3600 s field/restart comparisons, with the lava closed-domain mass
check through 3180 s (last output before observed boundary contact).
It is not approval of later solver versions. Current open-domain budgets
must use the actual boundary flux. Historic data need not be checked
against their own hashes in the active validation suite; new scientific
regressions must continue to test the actual current executable.
