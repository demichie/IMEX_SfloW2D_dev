
AUTOMAKE_OPTIONS = foreign subdir-objects

###############################################################################
# THE PROGRAMS TO BUILD
###############################################################################

# the program to build (the names of the final binaries)
bin_PROGRAMS = IMEX_SfloW2D
# Explicit offline generator and standalone runtime regression targets.
EXTRA_PROGRAMS = vertical_profile_generator vertical_profile_runtime_test
bindir=@bindir@

# list of sources for the binary
IMEX_SfloW2D_SOURCES = \
                core/parameters_2d.f90 \
                core/diagnostics_2d.f90 \
                physics/rheology_laws/rheology_analytic_utils_2d.f90 \
                physics/rheology_laws/rheology_parameters_2d.f90 \
                numerics/lapack_interfaces_2d.f90 \
                core/constitutive_parameters_2d.f90 \
                physics/gas_transport/gas_transport_2d.f90 \
                core/solid_transport_parameters_2d.f90 \
                physics/substrate/substrate_parameters_2d.f90 \
                physics/thermal_laws/thermal_parameters_2d.f90 \
                physics/pore_pressure/pore_pressure_parameters_2d.f90 \
                physics/mass_exchange/mass_exchange_parameters_2d.f90 \
                physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.f90 \
                numerics/layer_contacts_2d.f90 \
                core/model_layout_2d.f90 \
                numerics/source_catalog_2d.f90 \
                core/layer_physics_2d.f90 \
                numerics/source_registry_2d.f90 \
                core/runtime_2d.f90 \
                core/complexify.f90 \
                geometry/geometry_2d.f90 \
                state/state_types.f90 \
                state/state_composition.f90 \
                state/state_fields.f90 \
                state/state_mixture.f90 \
                vertical_profiles/table_moments.f90 \
                vertical_profiles/composition_mesh.f90 \
                vertical_profiles/biagioli/biagioli_profiles.f90 \
                vertical_profiles/table_io.f90 \
                vertical_profiles/table_interpolation.f90 \
                vertical_profiles/table_inversion.f90 \
                vertical_profiles/profile_configuration_2d.f90 \
                state/state_conversions.f90 \
                state/state_physical.f90 \
                state/state.f90 \
                state/packing_diagnostics_2d.f90 \
                physics/rheology_laws/voellmy/rheology_voellmy_2d.f90 \
                physics/rheology_laws/plastic/rheology_plastic_2d.f90 \
                physics/rheology_laws/froude/rheology_froude_2d.f90 \
                physics/rheology_laws/lucas/rheology_lucas_2d.f90 \
                physics/rheology_laws/lava/rheology_lava_2d.f90 \
                physics/rheology_laws/lahar/rheology_lahar_2d.f90 \
                physics/rheology_laws/empirical/rheology_empirical_2d.f90 \
                physics/rheology_laws/quadratic/rheology_quadratic_2d.f90 \
                physics/rheology_laws/mui/rheology_mui_2d.f90 \
                physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.f90 \
                physics/rheology_laws/rheology_2d.f90 \
                physics/thermal_laws/thermal_cooling_2d.f90 \
                physics/thermal_laws/thermal_basal_conduction_2d.f90 \
                physics/thermal_laws/thermal_laws_2d.f90 \
                physics/pore_pressure/pore_pressure_darcy_2d.f90 \
                 physics/pore_pressure/pore_pressure_2d.f90 \
                physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.f90 \
                physics/mass_exchange/mass_exchange_erosion_2d.f90 \
                physics/mass_exchange/mass_exchange_deposition_2d.f90 \
                physics/interlayer_mass_exchange/interlayer_settling_2d.f90 \
                physics/interlayer_mass_exchange/interlayer_elutriation_2d.f90 \
                physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.f90 \
                physics/interlayer_momentum_exchange/interlayer_drag_chezy_2d.f90 \
                physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.f90 \
                physics/mass_exchange/mass_exchange_lava_deposition_2d.f90 \
                numerics/source_input_2d.f90 \
                physics/mass_exchange/mass_exchange_vaporization_2d.f90 \
                physics/mass_exchange/mass_exchange_entrainment_2d.f90 \
                physics/mass_exchange/mass_exchange_2d.f90 \
                numerics/source_configuration_2d.f90 \
                physics/mass_injection_terms/mass_injection_coefficients_2d.f90 \
                physics/mass_injection_terms/mass_boundary_injection_2d.f90 \
                physics/mass_injection_terms/mass_bottom_circular_injection_2d.f90 \
                physics/mass_injection_terms/mass_bottom_fissural_injection_2d.f90 \
                physics/mass_injection_terms/mass_radial_injection_2d.f90 \
                physics/mass_injection_terms/mass_injection_2d.f90 \
                physics/source_terms_2d.f90 \
                physics/equation_terms_2d.f90 \
                spatial/nonconservative_2d.f90 \
                spatial/pccu_2d.f90 \
                geometry/domain_2d.f90 \
                numerics/nonlinear_solver_2d.f90 \
                spatial/reconstruction_2d.f90 \
                spatial/hyperbolic_2d.f90 \
                spatial/spatial_operator_2d.f90 \
                numerics/lie_source_executor_2d.f90 \
                stochastic/stochastic_random_2d.f90 \
                stochastic/stochastic_module.f90 \
                numerics/time_integration_2d.f90 \
                core/simulation_2d.f90 \
                core/init_2d.f90 \
                io/output_paths.f90 \
                io/output_dirs.c \
                io/inpout_2d.f90 \
                IMEX_SfloW2D.f90

# Standalone offline generator; shared physical kernels are linked unchanged.
vertical_profile_generator_SOURCES = \
                core/parameters_2d.f90 \
                core/diagnostics_2d.f90 \
                physics/rheology_laws/rheology_analytic_utils_2d.f90 \
                physics/rheology_laws/rheology_parameters_2d.f90 \
                core/constitutive_parameters_2d.f90 \
                physics/gas_transport/gas_transport_2d.f90 \
                core/solid_transport_parameters_2d.f90 \
                physics/substrate/substrate_parameters_2d.f90 \
                physics/mass_exchange/mass_exchange_parameters_2d.f90 \
                state/state_types.f90 \
                physics/rheology_laws/lahar/rheology_lahar_2d.f90 \
                physics/mass_exchange/mass_exchange_deposition_2d.f90 \
                vertical_profiles/table_quadrature.f90 \
                vertical_profiles/table_moments.f90 \
                vertical_profiles/composition_mesh.f90 \
                vertical_profiles/table_validation.f90 \
                vertical_profiles/table_sampling.f90 \
                vertical_profiles/table_io.f90 \
                vertical_profiles/table_generation.f90 \
                vertical_profiles/biagioli/biagioli_profiles.f90 \
                vertical_profiles/biagioli/biagioli_generator.f90 \
                vertical_profiles/keim/keim_profiles.f90 \
                vertical_profiles/keim/keim_generator.f90 \
                vertical_profiles/table_generator.f90

vertical_profile_generator_LDFLAGS = @OPENMP_FCFLAGS@ @NETCDF_LDFLAGS@
vertical_profile_generator_LDADD = @NETCDF_LIBS@ @LAPACK_LIBS@ -lm

vertical_profile_runtime_test_SOURCES = \
                core/parameters_2d.f90 \
                numerics/lapack_interfaces_2d.f90 \
                core/diagnostics_2d.f90 \
                physics/rheology_laws/rheology_analytic_utils_2d.f90 \
                physics/rheology_laws/rheology_parameters_2d.f90 \
                core/constitutive_parameters_2d.f90 \
                physics/gas_transport/gas_transport_2d.f90 \
                core/solid_transport_parameters_2d.f90 \
                physics/substrate/substrate_parameters_2d.f90 \
                physics/thermal_laws/thermal_parameters_2d.f90 \
                physics/mass_exchange/mass_exchange_parameters_2d.f90 \
                state/state_types.f90 \
                physics/rheology_laws/lahar/rheology_lahar_2d.f90 \
                physics/mass_exchange/mass_exchange_deposition_2d.f90 \
                vertical_profiles/table_quadrature.f90 \
                vertical_profiles/table_moments.f90 \
                vertical_profiles/composition_mesh.f90 \
                vertical_profiles/table_validation.f90 \
                vertical_profiles/table_sampling.f90 \
                vertical_profiles/table_io.f90 \
                vertical_profiles/table_generation.f90 \
                vertical_profiles/table_interpolation.f90 \
                vertical_profiles/table_inversion.f90 \
                vertical_profiles/profile_configuration_2d.f90 \
                state/state_composition.f90 \
                state/state_mixture.f90 \
                state/state_conversions.f90 \
                state/state_physical.f90 \
                physics/equation_terms_2d.f90 \
                spatial/nonconservative_2d.f90 \
                spatial/pccu_2d.f90 \
                vertical_profiles/biagioli/biagioli_profiles.f90 \
                vertical_profiles/cerminara/cerminara_profiles.f90 \
                vertical_profiles/cerminara/cerminara_generator.f90 \
                vertical_profiles/keim/keim_profiles.f90 \
                ../TESTS/TEST_VERTICAL_PROFILES/test_runtime.f90

vertical_profile_runtime_test_LDFLAGS = @OPENMP_FCFLAGS@ @NETCDF_LDFLAGS@
vertical_profile_runtime_test_LDADD = @NETCDF_LIBS@ @LAPACK_LIBS@ -lm

AM_FCFLAGS = @OPENMP_FCFLAGS@ @NETCDF_CPPFLAGS@ -I$(srcdir)/state \
             -I$(srcdir)/physics/rheology_laws/common -I$(srcdir)/physics/thermal_laws
CLEANFILES = *.mod vertical_profile_generator$(EXEEXT) vertical_profile_runtime_test$(EXEEXT)
EXTRA_DIST = vertical_profiles/README.md \
             physics/gas_transport/README.md \
             physics/gas_transport/gas_transport_sutherland.inc \
             physics/gas_transport/gas_transport_wilke.inc \
             physics/gas_transport/gas_transport_water.inc \
             physics/gas_transport/gas_transport_carrier.inc \
             physics/gas_transport/gas_transport_additional.inc \
             physics/gas_transport/gas_transport_interaction.inc \
             vertical_profiles/biagioli/biagioli_contact.inc \
             vertical_profiles/biagioli/biagioli_moments.inc \
             vertical_profiles/biagioli/biagioli_temperature_integral.inc \
             vertical_profiles/inc/thin_layer_weight.inc \
             vertical_profiles/inc/blend_profile_moments.inc \
             vertical_profiles/inc/blend_boundary_factor.inc \
             vertical_profiles/inc/assemble_moments.inc \
             vertical_profiles/inc/mean_volume_fractions.inc \
             vertical_profiles/inc/boundary_volume_fractions.inc \
             vertical_profiles/inc/interpolate_tensor.inc \
             vertical_profiles/inc/field_value.inc \
             vertical_profiles/inc/evaluate_profile.inc \
             vertical_profiles/composition_stencil.inc \
             vertical_profiles/inc/settling_lookup_value.inc \
             vertical_profiles/keim/README.md \
             vertical_profiles/cerminara/README.md \
             vertical_profiles/biagioli/README.md state/inc/dry_thermodynamics.inc state/inc/mixture_heat_capacity.inc state/inc/mixture_from_mass.inc \
             state/inc/gas_specific_volume.inc \
             state/inc/density_from_mass.inc state/inc/kinematics.inc \
             state/inc/richardson.inc state/inc/reduced_gravity.inc \
             state/inc/temperature_from_energy.inc state/inc/velocity_from_momentum.inc \
             state/inc/conservative_from_primitive.inc \
             state/inc/profile_constituent_density.inc \
             state/inc/profile_encode.inc \
             state/inc/profile_inverse_target.inc \
             state/inc/profile_inverse_direction.inc \
             physics/rheology_laws/common/rheology_mui_friction.inc \
             physics/rheology_laws/common/rheology_mui_analytic.inc \
             physics/rheology_laws/common/rheology_voellmy_turbulent.inc \
             physics/rheology_laws/lava/rheology_lava_viscous.inc \
             physics/rheology_laws/plastic/rheology_plastic_yield.inc \
             physics/rheology_laws/quadratic/rheology_quadratic_drag.inc \
             physics/rheology_laws/empirical/rheology_empirical_drag.inc \
             physics/rheology_laws/lahar/rheology_lahar_drag.inc \
             physics/rheology_laws/lahar/rheology_lahar_viscosity.inc \
             physics/thermal_laws/thermal_cooling_rate.inc \
             physics/thermal_laws/thermal_basal_conduction_rate.inc \
             physics/thermal_laws/lava_thermal_rate.inc \
             physics/inc/lava_group_rate.inc \
             physics/inc/geometry_source_explicit.inc \
             physics/inc/assemble_lie_explicit.inc \
             numerics/inc/lie_source_executor_body.inc

# Keep spatial cell scratch on each OpenMP thread's stack.
spatial/hyperbolic_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
# Newton's small runtime-sized cell work arrays remain thread-private on stack.
numerics/nonlinear_solver_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
# Explicit source cell kernels hold only bounded per-cell scratch, never grids.
physics/source_terms_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
# Keep runtime-sized cell composition scratch on the OpenMP worker stack.
state/state_conversions.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
physics/equation_terms_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
# Reconstruction and nonconservative path scratch is bounded by state/path sizes.
spatial/reconstruction_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays
spatial/nonconservative_2d.$(OBJEXT): AM_FCFLAGS += -fstack-arrays

# F5: physical source consumers must wait for the canonical .mod producers,
# including under parallel make (Fortran modules are not inferred by automake).
physics/rheology_laws/rheology_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/froude/rheology_froude_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/lucas/rheology_lucas_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/empirical/rheology_empirical_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    state/state_mixture.$(OBJEXT)
physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    state/state_mixture.$(OBJEXT)
numerics/layer_contacts_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/thermal_laws/thermal_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
numerics/time_integration_2d.$(OBJEXT): physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT) \
    core/layer_physics_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
physics/thermal_laws/thermal_cooling_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/thermal_laws/thermal_laws_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/pore_pressure/pore_pressure_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_darcy_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_entrainment_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_vaporization_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_circular_injection_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_fissural_injection_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_injection_terms/mass_radial_injection_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/mass_injection_terms/mass_injection_2d.$(OBJEXT): state/state_types.$(OBJEXT)
physics/rheology_laws/rheology_2d.$(OBJEXT): state/state_physical.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): state/state_physical.$(OBJEXT) state/state_fields.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
numerics/nonlinear_solver_2d.$(OBJEXT): state/state_types.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): state/state_types.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT) \
    numerics/layer_contacts_2d.$(OBJEXT)

# F5: new general state kernels are built in module dependency order.
core/layer_physics_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT) \
    core/parameters_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): core/layer_physics_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_parameters_2d.$(OBJEXT)
state/state_types.$(OBJEXT): core/parameters_2d.$(OBJEXT)
state/state_composition.$(OBJEXT): core/parameters_2d.$(OBJEXT)
# F5: physical particle descriptors belong to mixture physics.
state/state_mixture.$(OBJEXT): state/state_composition.$(OBJEXT) \
                                     core/parameters_2d.$(OBJEXT) \
                                     core/constitutive_parameters_2d.$(OBJEXT) \
                                     state/inc/mixture_heat_capacity.inc \
                                     state/inc/mixture_from_mass.inc \
                                     state/inc/density_from_mass.inc \
                                     state/inc/reduced_gravity.inc \
                                     state/inc/gas_specific_volume.inc
state/state_conversions.$(OBJEXT): state/state_types.$(OBJEXT) \
                                         state/state_mixture.$(OBJEXT) \
                                         state/state_composition.$(OBJEXT) \
                                         state/inc/conservative_from_primitive.inc \
                                         state/inc/temperature_from_energy.inc \
                                         state/inc/velocity_from_momentum.inc
state/state_physical.$(OBJEXT): state/state_types.$(OBJEXT) \
                                      state/state_mixture.$(OBJEXT) \
                                      state/state_composition.$(OBJEXT) \
                                      state/inc/kinematics.inc state/inc/richardson.inc \
                                      state/inc/temperature_from_energy.inc \
                                      state/inc/velocity_from_momentum.inc \
                                      state/inc/dry_thermodynamics.inc
state/state.$(OBJEXT): state/state_types.$(OBJEXT) \
                             state/state_fields.$(OBJEXT) \
                             state/state_composition.$(OBJEXT) \
                             state/state_mixture.$(OBJEXT) \
                             state/state_conversions.$(OBJEXT) \
                             state/state_physical.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_circular_injection_2d.$(OBJEXT): state/state_mixture.$(OBJEXT) \
    state/state_composition.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_fissural_injection_2d.$(OBJEXT): state/state_mixture.$(OBJEXT) \
    state/state_composition.$(OBJEXT)
physics/mass_injection_terms/mass_radial_injection_2d.$(OBJEXT): state/state_mixture.$(OBJEXT) \
    state/state_composition.$(OBJEXT)

numerics/lapack_interfaces_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/rheology_laws/rheology_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                 \
                                core/diagnostics_2d.$(OBJEXT)                 \
                                physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT)       \
                                physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT)       \
                                physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT)          \
                                physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT)         \
                                physics/rheology_laws/empirical/rheology_empirical_2d.$(OBJEXT)     \
                                physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT)     \
                                physics/rheology_laws/froude/rheology_froude_2d.$(OBJEXT)        \
                                physics/rheology_laws/lucas/rheology_lucas_2d.$(OBJEXT)         \
                                physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT)           \
                                physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT)
physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)  \
                                                core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/rheology_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/froude/rheology_froude_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/lucas/rheology_lucas_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
core/constitutive_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/gas_transport/gas_transport_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/gas_transport/gas_transport_sutherland.inc \
    physics/gas_transport/gas_transport_wilke.inc \
    physics/gas_transport/gas_transport_water.inc \
    physics/gas_transport/gas_transport_carrier.inc \
    physics/gas_transport/gas_transport_additional.inc \
    physics/gas_transport/gas_transport_interaction.inc
io/inpout_2d.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_elutriation_2d.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT)
vertical_profiles/keim/keim_generator.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT) \
    vertical_profiles/composition_mesh.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_darcy_2d.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT)
core/runtime_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
core/complexify.$(OBJEXT): core/parameters_2d.$(OBJEXT)
geometry/geometry_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)              \
                                    core/constitutive_parameters_2d.$(OBJEXT) \
                                    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)  \
                                    state/state_mixture.$(OBJEXT)        \
                                    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)      \
                                            core/constitutive_parameters_2d.$(OBJEXT) \
                                            physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
                                            state/state_mixture.$(OBJEXT) \
                                            physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/empirical/rheology_empirical_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_analytic_utils_2d.$(OBJEXT)
physics/thermal_laws/thermal_cooling_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/thermal_laws/thermal_laws_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)               \
                                     physics/thermal_laws/thermal_cooling_2d.$(OBJEXT) \
                                      core/diagnostics_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_darcy_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    core/complexify.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT) \
    geometry/geometry_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_2d.$(OBJEXT): physics/pore_pressure/pore_pressure_darcy_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
                                     physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
                                     core/diagnostics_2d.$(OBJEXT) \
                                     physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_vaporization_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_entrainment_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_vaporization_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_entrainment_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
                                     geometry/geometry_2d.$(OBJEXT) \
                                     core/constitutive_parameters_2d.$(OBJEXT) \
                                     core/diagnostics_2d.$(OBJEXT) \
                                     state/state_composition.$(OBJEXT) \
                                     state/state_mixture.$(OBJEXT)
physics/mass_injection_terms/mass_boundary_injection_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
                                     core/constitutive_parameters_2d.$(OBJEXT) \
                                     geometry/geometry_2d.$(OBJEXT) \
                                     physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
                                     physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
                                     core/diagnostics_2d.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_circular_injection_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
    geometry/geometry_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_injection_terms/mass_bottom_fissural_injection_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
    geometry/geometry_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_injection_terms/mass_radial_injection_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
    geometry/geometry_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT)
physics/mass_injection_terms/mass_injection_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_bottom_circular_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_bottom_fissural_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_radial_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    geometry/geometry_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/pore_pressure/pore_pressure_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_boundary_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_bottom_circular_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_bottom_fissural_injection_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_radial_injection_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT) \
    state/state_composition.$(OBJEXT) \
    state/state_mixture.$(OBJEXT)
physics/equation_terms_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) core/diagnostics_2d.$(OBJEXT) \
    state/state_mixture.$(OBJEXT) state/state_composition.$(OBJEXT)
spatial/nonconservative_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
spatial/pccu_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                        \
                           spatial/nonconservative_2d.$(OBJEXT)
geometry/domain_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                     \
                              geometry/geometry_2d.$(OBJEXT)
state/state_fields.$(OBJEXT): core/parameters_2d.$(OBJEXT)                         \
                          core/constitutive_parameters_2d.$(OBJEXT)            \
                          geometry/geometry_2d.$(OBJEXT)                       \
                          core/model_layout_2d.$(OBJEXT)                       \
                          state/state_composition.$(OBJEXT) \
                          core/diagnostics_2d.$(OBJEXT)
numerics/nonlinear_solver_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)           \
                                        core/diagnostics_2d.$(OBJEXT)           \
                                        physics/equation_terms_2d.$(OBJEXT)     \
                                        numerics/lapack_interfaces_2d.$(OBJEXT) \
                                        numerics/source_registry_2d.$(OBJEXT)   \
                                        numerics/source_catalog_2d.$(OBJEXT)
spatial/reconstruction_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)              \
                                     core/constitutive_parameters_2d.$(OBJEXT) \
                                     physics/equation_terms_2d.$(OBJEXT) \
                                     physics/source_terms_2d.$(OBJEXT)        \
                                     geometry/geometry_2d.$(OBJEXT)             \
                                     state/state_composition.$(OBJEXT)
spatial/hyperbolic_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                  \
                                 physics/equation_terms_2d.$(OBJEXT)            \
                                 geometry/geometry_2d.$(OBJEXT)                 \
                                 spatial/nonconservative_2d.$(OBJEXT)           \
                                 spatial/pccu_2d.$(OBJEXT)                      \
                                 spatial/reconstruction_2d.$(OBJEXT) \
                                 state/state_conversions.$(OBJEXT)
spatial/spatial_operator_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)            \
                                       core/diagnostics_2d.$(OBJEXT)            \
                                       core/constitutive_parameters_2d.$(OBJEXT) \
                                       geometry/domain_2d.$(OBJEXT)              \
                                       geometry/geometry_2d.$(OBJEXT)           \
                                       spatial/hyperbolic_2d.$(OBJEXT)          \
                                       spatial/reconstruction_2d.$(OBJEXT)      \
                                       state/state_conversions.$(OBJEXT)
numerics/time_integration_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)          \
                                         core/runtime_2d.$(OBJEXT)             \
                                         core/constitutive_parameters_2d.$(OBJEXT) \
                                         core/diagnostics_2d.$(OBJEXT)          \
                                         geometry/domain_2d.$(OBJEXT)            \
                                         numerics/source_registry_2d.$(OBJEXT)   \
                                         physics/equation_terms_2d.$(OBJEXT)     \
                                         geometry/geometry_2d.$(OBJEXT)          \
                                         numerics/nonlinear_solver_2d.$(OBJEXT)  \
                                         spatial/spatial_operator_2d.$(OBJEXT)  \
                                         state/state_conversions.$(OBJEXT) \
                                         state/state_fields.$(OBJEXT) \
                                         state/state_composition.$(OBJEXT) \
                                         stochastic/stochastic_module.$(OBJEXT) \
                                         numerics/lie_source_executor_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)       \
                                          core/constitutive_parameters_2d.$(OBJEXT) \
                                          core/diagnostics_2d.$(OBJEXT)       \
                                          geometry/domain_2d.$(OBJEXT)        \
                                          numerics/source_registry_2d.$(OBJEXT) \
                                          numerics/source_catalog_2d.$(OBJEXT) \
                                          physics/source_terms_2d.$(OBJEXT) \
                                          physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT) \
                                          numerics/nonlinear_solver_2d.$(OBJEXT) \
                                          state/state_fields.$(OBJEXT) \
                                          state/state_composition.$(OBJEXT) \
                                          geometry/geometry_2d.$(OBJEXT)     \
                                          state/state_conversions.$(OBJEXT) \
                                          state/state_physical.$(OBJEXT)
stochastic/stochastic_random_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
stochastic/stochastic_module.$(OBJEXT): core/parameters_2d.$(OBJEXT)          \
                                        geometry/domain_2d.$(OBJEXT)             \
                                        geometry/geometry_2d.$(OBJEXT)          \
                                        state/state_fields.$(OBJEXT)                 \
                                        stochastic/stochastic_random_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                     \
                              geometry/geometry_2d.$(OBJEXT)                    \
                              geometry/domain_2d.$(OBJEXT)                      \
                              physics/equation_terms_2d.$(OBJEXT)               \
                              core/model_layout_2d.$(OBJEXT)                    \
                              numerics/nonlinear_solver_2d.$(OBJEXT)            \
                              core/runtime_2d.$(OBJEXT)                         \
                              spatial/spatial_operator_2d.$(OBJEXT)             \
                              state/state_fields.$(OBJEXT)                          \
                              stochastic/stochastic_module.$(OBJEXT)            \
                              numerics/time_integration_2d.$(OBJEXT)            \
                              numerics/lie_source_executor_2d.$(OBJEXT) \
                              physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT)
core/init_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)                           \
                        core/constitutive_parameters_2d.$(OBJEXT)              \
                        geometry/geometry_2d.$(OBJEXT)                         \
                        state/state_fields.$(OBJEXT)                                \
                        state/state_mixture.$(OBJEXT) \
                        state/state_conversions.$(OBJEXT)
io/output_paths.$(OBJEXT): core/parameters_2d.$(OBJEXT)                       \
                          core/diagnostics_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    state/state_mixture.$(OBJEXT)                           \
                        physics/rheology_laws/rheology_2d.$(OBJEXT)                        \
                        physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)             \
                        physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT)                \
                        physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT)                \
                        physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT)                   \
                        physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT)                  \
                        physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT)              \
                        numerics/time_integration_2d.$(OBJEXT)                 \
                        core/constitutive_parameters_2d.$(OBJEXT)              \
                        core/diagnostics_2d.$(OBJEXT)                           \
                        geometry/domain_2d.$(OBJEXT)                           \
                        geometry/geometry_2d.$(OBJEXT)                         \
                        core/init_2d.$(OBJEXT)                                 \
                        core/runtime_2d.$(OBJEXT)                              \
                        state/state_fields.$(OBJEXT)                               \
                        state/state_physical.$(OBJEXT) \
                        state/state_types.$(OBJEXT) \
                        state/state_composition.$(OBJEXT) \
                        stochastic/stochastic_module.$(OBJEXT)                 \
                        stochastic/stochastic_random_2d.$(OBJEXT)              \
                        io/output_paths.$(OBJEXT)                              \
                        numerics/source_input_2d.$(OBJEXT)
IMEX_SfloW2D.$(OBJEXT): core/parameters_2d.$(OBJEXT)                         \
                         core/constitutive_parameters_2d.$(OBJEXT)             \
                         geometry/geometry_2d.$(OBJEXT)                        \
                         core/init_2d.$(OBJEXT) io/output_paths.$(OBJEXT)      \
                         io/inpout_2d.$(OBJEXT)                               \
                         numerics/time_integration_2d.$(OBJEXT)                \
                         core/simulation_2d.$(OBJEXT)                          \
                         state/state_conversions.$(OBJEXT)

IMEX_SfloW2D_LDFLAGS = @OPENMP_FCFLAGS@ @NETCDF_LDFLAGS@
IMEX_SfloW2D_LDADD = @NETCDF_LIBS@ @LAPACK_LIBS@ -lm

# Explicit Fortran module dependencies for deterministic parallel builds.
# canonical shared solids catalog and all its direct consumers.
core/solid_transport_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
state/state_mixture.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_darcy_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_vaporization_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)

# the SHARED substrate module must be compiled after parameters_2d.
# Every direct USE needs an explicit producer edge for parallel Automake builds.
physics/substrate/substrate_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
state/state_fields.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)
IMEX_SfloW2D.$(OBJEXT): physics/substrate/substrate_parameters_2d.$(OBJEXT)

numerics/source_catalog_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
numerics/source_input_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
numerics/source_registry_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): numerics/source_registry_2d.$(OBJEXT) \
                                         numerics/source_input_2d.$(OBJEXT) \
                                         core/constitutive_parameters_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): numerics/source_configuration_2d.$(OBJEXT) \
                                     physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT) \
                              numerics/source_input_2d.$(OBJEXT)

# Additional module USE edges introduced by the Lie source architecture.
physics/pore_pressure/pore_pressure_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT) \
                                  numerics/source_registry_2d.$(OBJEXT)
numerics/nonlinear_solver_2d.$(OBJEXT): physics/source_terms_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): numerics/source_registry_2d.$(OBJEXT) numerics/source_catalog_2d.$(OBJEXT)

# Remaining direct USE dependencies, audited against all production .f90 sources.
core/simulation_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
numerics/source_input_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_entrainment_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT): core/constitutive_parameters_2d.$(OBJEXT)
physics/pore_pressure/pore_pressure_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/empirical/rheology_empirical_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/froude/rheology_froude_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/lucas/rheology_lucas_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
stochastic/stochastic_module.$(OBJEXT): physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): core/complexify.$(OBJEXT)
spatial/reconstruction_2d.$(OBJEXT): physics/mass_injection_terms/mass_boundary_injection_2d.$(OBJEXT)

physics/rheology_laws/mui/rheology_mui_2d.$(OBJEXT): \
    physics/rheology_laws/common/rheology_mui_friction.inc \
    physics/rheology_laws/common/rheology_mui_analytic.inc

physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): \
    physics/rheology_laws/common/rheology_mui_friction.inc \
    physics/rheology_laws/common/rheology_mui_analytic.inc

physics/rheology_laws/voellmy/rheology_voellmy_2d.$(OBJEXT): physics/rheology_laws/common/rheology_voellmy_turbulent.inc

physics/rheology_laws/mui_voellmy/rheology_mui_voellmy_2d.$(OBJEXT): physics/rheology_laws/common/rheology_voellmy_turbulent.inc

physics/rheology_laws/lava/rheology_lava_2d.$(OBJEXT): physics/rheology_laws/lava/rheology_lava_viscous.inc

physics/rheology_laws/plastic/rheology_plastic_2d.$(OBJEXT): physics/rheology_laws/plastic/rheology_plastic_yield.inc

physics/rheology_laws/quadratic/rheology_quadratic_2d.$(OBJEXT): physics/rheology_laws/quadratic/rheology_quadratic_drag.inc

physics/rheology_laws/empirical/rheology_empirical_2d.$(OBJEXT): physics/rheology_laws/empirical/rheology_empirical_drag.inc

physics/rheology_laws/lahar/rheology_lahar_2d.$(OBJEXT): physics/rheology_laws/lahar/rheology_lahar_drag.inc \
    physics/rheology_laws/lahar/rheology_lahar_viscosity.inc

# Blocco 1: include dependencies used by source kernels.
physics/thermal_laws/thermal_cooling_2d.$(OBJEXT): physics/thermal_laws/thermal_cooling_rate.inc
physics/thermal_laws/thermal_basal_conduction_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    physics/thermal_laws/thermal_basal_conduction_rate.inc

# Block 1: missing direct USE edges, independently audited against all
# 68 production Fortran sources. Keep these for deterministic parallel make.
numerics/time_integration_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_2d.$(OBJEXT)
numerics/nonlinear_solver_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
IMEX_SfloW2D.$(OBJEXT): numerics/source_input_2d.$(OBJEXT) \
    core/diagnostics_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT)
core/init_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
geometry/domain_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_2d.$(OBJEXT) \
    physics/mass_injection_terms/mass_injection_coefficients_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
physics/rheology_laws/rheology_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT)
physics/thermal_laws/thermal_laws_2d.$(OBJEXT): physics/thermal_laws/thermal_parameters_2d.$(OBJEXT)
physics/thermal_laws/thermal_laws_2d.$(OBJEXT): numerics/source_catalog_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_basal_conduction_2d.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    physics/substrate/substrate_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/lava_thermal_rate.inc
spatial/hyperbolic_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
spatial/reconstruction_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT) \
    vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) state/state_conversions.$(OBJEXT)
state/state_conversions.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
state/state_physical.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)

# canonical layer-local mass exchange owns all process coefficients.
physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
geometry/geometry_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
core/layer_physics_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
numerics/source_input_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
numerics/time_integration_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
numerics/source_configuration_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_erosion_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_carrier_liquid_loss_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_entrainment_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_vaporization_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/mass_exchange/mass_exchange_lava_deposition_2d.$(OBJEXT): physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)

# Pair-wide cell-local limiter and canonical input: explicit module dependencies.
physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_settling_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT) state/state_types.$(OBJEXT) \
    core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_elutriation_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT) state/state_types.$(OBJEXT) \
    core/parameters_2d.$(OBJEXT) core/constitutive_parameters_2d.$(OBJEXT) \
    core/solid_transport_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/interlayer_mass_exchange/interlayer_settling_2d.$(OBJEXT) \
    physics/interlayer_mass_exchange/interlayer_elutriation_2d.$(OBJEXT) \
    state/state_types.$(OBJEXT) state/state_physical.$(OBJEXT) \
    state/state_conversions.$(OBJEXT) state/state_composition.$(OBJEXT) \
    core/parameters_2d.$(OBJEXT) core/solid_transport_parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT)
numerics/source_input_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.$(OBJEXT)

# The paired source shares the canonical physics kernel and existing Lie executor.
numerics/source_configuration_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.$(OBJEXT) \
    physics/interlayer_mass_exchange/interlayer_mass_exchange_parameters_2d.$(OBJEXT) \
    physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.$(OBJEXT)

# Analytic pair momentum exchange: coordinator depends only on the Chezy law.
physics/interlayer_momentum_exchange/interlayer_drag_chezy_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT)
physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.$(OBJEXT): \
    core/parameters_2d.$(OBJEXT) \
    physics/interlayer_momentum_exchange/interlayer_drag_chezy_2d.$(OBJEXT)

# Interlayer unsupported-method interfaces call diagnostics_2d%fatal_error.
physics/interlayer_mass_exchange/interlayer_settling_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_elutriation_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/interlayer_momentum_exchange/interlayer_drag_chezy_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)
physics/interlayer_momentum_exchange/interlayer_momentum_exchange_2d.$(OBJEXT): core/diagnostics_2d.$(OBJEXT)

# Profile module prerequisites; the analytic Biagioli kernel is shared with IMEX.
vertical_profiles/table_quadrature.$(OBJEXT): core/parameters_2d.$(OBJEXT)
vertical_profiles/table_moments.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/inc/thin_layer_weight.inc \
    vertical_profiles/inc/blend_profile_moments.inc \
    vertical_profiles/inc/blend_boundary_factor.inc \
    vertical_profiles/inc/assemble_moments.inc \
    vertical_profiles/inc/mean_volume_fractions.inc \
    vertical_profiles/inc/boundary_volume_fractions.inc
vertical_profiles/table_validation.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT)
vertical_profiles/table_sampling.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_validation.$(OBJEXT)
vertical_profiles/table_io.$(OBJEXT): core/parameters_2d.$(OBJEXT)
vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_contact.inc \
    vertical_profiles/table_moments.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_moments.inc \
    vertical_profiles/biagioli/biagioli_temperature_integral.inc
vertical_profiles/cerminara/cerminara_profiles.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_quadrature.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT)
vertical_profiles/keim/keim_profiles.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_quadrature.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT)
vertical_profiles/table_generation.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_io.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT)
vertical_profiles/biagioli/biagioli_generator.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_io.$(OBJEXT) \
    vertical_profiles/table_generation.$(OBJEXT) \
    vertical_profiles/table_sampling.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT)
vertical_profiles/cerminara/cerminara_generator.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_io.$(OBJEXT) \
    vertical_profiles/table_generation.$(OBJEXT) \
    vertical_profiles/table_sampling.$(OBJEXT) \
    vertical_profiles/cerminara/cerminara_profiles.$(OBJEXT)
vertical_profiles/keim/keim_generator.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT) \
    vertical_profiles/table_io.$(OBJEXT) \
    vertical_profiles/table_generation.$(OBJEXT) \
    vertical_profiles/table_sampling.$(OBJEXT) \
    vertical_profiles/keim/keim_profiles.$(OBJEXT)
vertical_profiles/table_generator.$(OBJEXT): vertical_profiles/table_generation.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_generator.$(OBJEXT) \
    vertical_profiles/keim/keim_generator.$(OBJEXT)

vertical_profiles/composition_mesh.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/composition_stencil.inc
vertical_profiles/table_interpolation.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/composition_mesh.$(OBJEXT) \
    vertical_profiles/inc/settling_lookup_value.inc \
    vertical_profiles/table_io.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    vertical_profiles/inc/interpolate_tensor.inc \
    vertical_profiles/inc/field_value.inc \
    vertical_profiles/inc/evaluate_profile.inc
vertical_profiles/table_inversion.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    numerics/lapack_interfaces_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT)
../TESTS/TEST_VERTICAL_PROFILES/test_runtime.$(OBJEXT): physics/gas_transport/gas_transport_2d.$(OBJEXT)
../TESTS/TEST_VERTICAL_PROFILES/test_runtime.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    vertical_profiles/table_inversion.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_deposition_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT) \
    vertical_profiles/cerminara/cerminara_profiles.$(OBJEXT) \
    vertical_profiles/keim/keim_profiles.$(OBJEXT)

vertical_profiles/profile_configuration_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) \
    core/solid_transport_parameters_2d.$(OBJEXT) \
    physics/substrate/substrate_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) \
    vertical_profiles/table_io.$(OBJEXT)
io/inpout_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT)
core/simulation_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT)
../TESTS/TEST_VERTICAL_PROFILES/test_runtime.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    physics/rheology_laws/rheology_parameters_2d.$(OBJEXT) \
    core/solid_transport_parameters_2d.$(OBJEXT) physics/substrate/substrate_parameters_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT)

# Profile-aware state conversion; the same module closure is used by the standalone tests.
state/state_conversions.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) vertical_profiles/table_moments.$(OBJEXT) \
    vertical_profiles/table_inversion.$(OBJEXT) \
    state/inc/profile_constituent_density.inc state/inc/profile_encode.inc \
    state/inc/profile_inverse_target.inc state/inc/profile_inverse_direction.inc
state/state_physical.$(OBJEXT): state/state_conversions.$(OBJEXT) vertical_profiles/table_interpolation.$(OBJEXT)
IMEX_SfloW2D.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    physics/mass_exchange/mass_exchange_parameters_2d.$(OBJEXT) \
    numerics/lie_source_executor_2d.$(OBJEXT)
core/init_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT)
io/inpout_2d.$(OBJEXT): state/state_conversions.$(OBJEXT)
numerics/time_integration_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_laws_2d.$(OBJEXT) \
    physics/thermal_laws/thermal_basal_conduction_2d.$(OBJEXT)
spatial/spatial_operator_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT)
spatial/hyperbolic_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    vertical_profiles/table_interpolation.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    physics/thermal_laws/thermal_parameters_2d.$(OBJEXT) \
    physics/substrate/substrate_parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT)
physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): vertical_profiles/profile_configuration_2d.$(OBJEXT) \
    vertical_profiles/biagioli/biagioli_profiles.$(OBJEXT) \
    vertical_profiles/table_moments.$(OBJEXT) \
    physics/substrate/substrate_parameters_2d.$(OBJEXT) \
    physics/inc/lava_group_rate.inc
../TESTS/TEST_VERTICAL_PROFILES/test_runtime.$(OBJEXT): state/state_conversions.$(OBJEXT) \
    state/state_physical.$(OBJEXT) state/state_types.$(OBJEXT) state/state_mixture.$(OBJEXT)
# Standalone profile regressions exercise the actual Cartesian and PCCU flux kernels.
../TESTS/TEST_VERTICAL_PROFILES/test_runtime.$(OBJEXT): physics/equation_terms_2d.$(OBJEXT) \
    spatial/pccu_2d.$(OBJEXT)

# Shared compile-time specialized diagnostic kernels.
physics/source_terms_2d.$(OBJEXT): physics/inc/geometry_source_explicit.inc physics/inc/assemble_lie_explicit.inc
numerics/lie_source_executor_2d.$(OBJEXT): numerics/inc/lie_source_executor_body.inc core/runtime_2d.$(OBJEXT) \
    core/solid_transport_parameters_2d.$(OBJEXT)

# Read-only packing witnesses, independent of production admissibility decisions.
state/packing_diagnostics_2d.$(OBJEXT): core/parameters_2d.$(OBJEXT) \
    core/constitutive_parameters_2d.$(OBJEXT) core/solid_transport_parameters_2d.$(OBJEXT) \
    state/state_mixture.$(OBJEXT) vertical_profiles/profile_configuration_2d.$(OBJEXT)
spatial/hyperbolic_2d.$(OBJEXT): state/packing_diagnostics_2d.$(OBJEXT)
numerics/lie_source_executor_2d.$(OBJEXT): state/packing_diagnostics_2d.$(OBJEXT)
numerics/time_integration_2d.$(OBJEXT): state/packing_diagnostics_2d.$(OBJEXT)

# Uniform conservative packing thermodynamics shared by the exchange coordinators.
physics/interlayer_mass_exchange/interlayer_mass_exchange_2d.$(OBJEXT): state/state_mixture.$(OBJEXT)
physics/source_terms_2d.$(OBJEXT): core/solid_transport_parameters_2d.$(OBJEXT)
