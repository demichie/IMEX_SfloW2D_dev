---
title: One-dimensional gas-particle transport reference
summary: Uniform dry-inlet and closed-domain transport references for vertical-profile development.
category: Volcanic flows
tags: [vertical profiles, gas-particle flow, conservation, 1D]
---

# One-dimensional gas-particle transport reference

The example keeps the 50 km, 3-degree slope and air-particle materials of
[EXAMPLE_BW](../EXAMPLE_BW/README.md). The uniform reference disables basal
friction, settling, entrainment, cooling and injection sources.

**Nonuniform simulation activation is currently suspended.** The previous
Cerminara transport experiments showed excessive front acceleration even with
uniform concentration. Selecting Cerminara now fails at input setup pending
a scientifically compatible resistance closure. Keim requires active quadratic
resistance with matching friction coefficient; source integration with vertical
profiles must still be validated before it is enabled. See the
[vertical-profile roadmap](../../docs/VERTICAL_PROFILES_ROADMAP.md).

The default inlet case starts dry, prescribes a supercritical west inlet
(thickness 100 m, Favre velocity 100 m/s, solid mass fraction 0.2, temperature
300 K) and has an open east boundary. The closed case starts wet and at rest
with a Gaussian thickness perturbation. Both run to 20 s with output at
0, 10 and 20 s, using 400 cells by default.

## Run the uniform reference

Build IMEX-SfloW2D as described in the
[installation guide](../../docs/website/getting-started/installation.md).
From this example directory:

```bash
python3 create_example.py uniform --cells 400
../../src/IMEX_SfloW2D
```

For the closed-domain case use `python3 create_example.py uniform --case closed`.
The script prepares inputs but does not execute the solver. Outputs are under
`OUTPUT/bw_inlet_uniform/` and `OUTPUT/bw_closed_uniform/`. The solver refuses
to overwrite an existing output tree by default.

## Automated regression

Build the standalone generator as well:

```bash
make -C ../../src -j4 vertical_profile_generator
python3 run_validation.py --solver ../../src/IMEX_SfloW2D \
    --generator ../../src/vertical_profile_generator --workdir validation
```

The regression checks uniform closed-domain conservation, dry-front advance,
mass, solid and sensible-energy inlet budgets, and rejection of Cerminara
simulation inputs with and without quadratic resistance. The Cerminara table
and inputs are prepared only as rejection fixtures; isolated moment and spatial
kernel verification remains in the dedicated test suites. See the
[standalone generator example](../EXAMPLE_VERTICAL_PROFILES/README.md) for
offline table generation.

## Reference

Bursik, M. I., and Woods, A. W. (1996). The dynamics and thermodynamics of
large ash flows. *Bulletin of Volcanology*, 58, 175–193.
