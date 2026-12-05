# Lava flows

Select `LAVA_FLAG=T`, `GAS_FLAG=F` and `LIQUID_FLAG=F`.
The lava carrier uses prescribed density and specific heat. The
supported physical models represent motion, sensible heat and
immobilization of lava; they do not resolve crystallization or a
solidification front.

## Lava rheology

Select `RHEOLOGY%RHEOLOGY_MODEL='lava'` in
`RHEOLOGY_PARAMETERS`. The kinematic viscosity varies with temperature:

$$
\nu(T)=\nu_{\rm ref}\exp[-b(T-T_{\rm ref})].
$$

For ordinary wet depths the viscous momentum source is

$$
\boldsymbol{S}_v=-\rho_m\frac{3\nu(T)}{h}\boldsymbol{u}_h.
$$

The optional yield contribution opposes motion with the configured
yield stress $\tau_0$, using the implemented velocity and thin-layer
regularizations. Set `NU_REF`, `VISC_PAR`, `T_REF` and `TAU0`.
EXPLICIT, NEWTON and ANALYTIC treatments are supported; the analytic
velocity update freezes non-velocity quantities. The supported Biagioli
profile configuration requires active viscous resistance and zero yield
stress. `none` disables rheological resistance.

Cooling changes temperature and therefore viscosity, but the rheology
and thermal source are distinct laws.

## Physical source processes

- [Atmospheric cooling and basal/deposit heat transfer](thermal.md):
  radiation, convection, and the analytic lava thermal-contact model.
- [Biagioli vertical profiles](lava-profiles.md): parabolic velocity
  and a basal thermal boundary layer.
- **Immobilization:** the lava deposition law removes mobile material
  with a constant, temperature-dependent or viscosity-dependent
  thickness rate, bounded by available mobile mass. It is an explicit
  source in `MASS_EXCHANGE_PARAMETERS`, not a latent-heat phase change.

For analytic Biagioli lava, immobilization transfers the actual
lower-column sensible heat to the immobile deposit. The deposit retains
its mass and thermal content and can cool to the ground even after
the mobile lava disappears. Deposit thickness and temperature can be
output independently of terrain elevation change.

Circular and fissural bottom injection supply mass and sensible heat.
For the restricted Biagioli configuration, every cell with positive
geometric bottom-source coverage retains its source-cell classification,
even after feeding stops. Mobile basal conduction and immobilization
are disabled there; atmospheric exchange uses mean temperature.

## Examples and restrictions

- [Etna lava flow](../examples/EXAMPLE_ETNA_LAVA/index.md): a uniform
  depth-integrated lava configuration.
- [Etna Biagioli lava flow and deposit cooling](../examples/EXAMPLE_ETNA_LAVA_BIAGIOLI/index.md):
  analytic velocity and thermal profiles, atmospheric and basal heat
  transfer, immobilization and independent deposit cooling.

Gas-particle entrainment, sediment erosion/settling, Darcy pore pressure
and interlayer mass/drag sources are not lava-carrier source laws.
Read the [profile-specific restrictions](lava-profiles.md) before
selecting the analytic closure; a successful illustrative example
does not establish field calibration.
