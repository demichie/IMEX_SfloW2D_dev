!> @file inpout_2d.f90
!> @brief Simulation input, output and checkpoint management.
!> @details Reads and validates the model configuration and initializes the physical state.
!> Writes field and diagnostic output and restores versioned binary checkpoints.

    !********************************************************************************
    !> \brief Input/Output module
    !
    !> @details Coordinates configuration, initial conditions, output and checkpoint I/O.
    !> Physical state and cumulative diagnostics remain owned by the simulation.
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> Owns input namelists, output schedules, NetCDF handles and binary restart I/O. Several
    !> no-argument setup routines update shared parameter and geometry modules.
    !********************************************************************************

    MODULE inpout_2d

    USE diagnostics_2d, ONLY : interactive_debug_flag, debug_pause, fatal_error
    USE profile_configuration_2d, ONLY : read_layer_profiles,write_layer_profiles,layer_profiles,has_nonuniform_profiles
    USE profile_configuration_2d, ONLY : validate_layer_profile_rheology
    USE state_conversions, ONLY : primitive_to_conservative

    USE parameters_2d, ONLY: wp, dry_thickness_tolerance,                                                              &
            configure_canonical_state_indices
    USE runtime_2d, ONLY: runtime_state_type,BUDGET_SOURCE_COUNT,BUDGET_CSV_LENGTH,                                    &
        BUDGET_LAVA_DEPOSITION,BUDGET_DEPOSIT_CONTACT
    USE state_fields, ONLY: state_type
    USE domain_2d, ONLY: domain_type
    USE stochastic_module, ONLY: stochastic_workspace_type
    USE output_paths, ONLY: initialize_output_paths, output_file_path,                                                 &
                                    begin_snapshot, snapshot_file_path, snapshot_index_label,                          &
                                    validate_snapshot_index

    USE parameters_2d, ONLY: idx_h, idx_hu, idx_hv, idx_T, idx_solid_first,                                            &
                                    idx_solid_last, idx_add_gas_first, idx_add_gas_last, idx_stoch, idx_pore,          &
                                    idx_u, idx_v

    USE parameters_2d, ONLY: idx_totMassEqn, idx_uEqn, idx_vEqn, idx_engyEqn,                                          &
                                    idx_solidEqn_first, idx_solidEqn_last, idx_addGasEqn_first,                        &
                                    idx_addGasEqn_last, idx_stochEqn, idx_poreEqn

    ! -- Variables for the namelist RUN_PARAMETERS
    USE parameters_2d, ONLY: t_start, t_end, dt_output,conservation_budget_diagnostic_flag

    USE parameters_2d, ONLY: verbose_level

    ! -- Variables for the namelist NEWRUN_PARAMETERS
    USE geometry_2d, ONLY: x0, y0, comp_cells_x, comp_cells_y, cell_size
    USE geometry_2d, ONLY: topography_profile, n_topography_profile_x,                                                 &
                                    n_topography_profile_y, nodata_topo
    USE parameters_2d, ONLY: n_layers, n_solid, n_add_gas, n_stoch_vars,                                               &
                                    n_pore_vars
    USE parameters_2d, ONLY: rheology_flag,                                                                            &
                                    radial_source_flag, collapsing_volume_flag, &
                                    liquid_flag, gas_flag, lava_flag, subtract_init_flag, bottom_radial_source_flag,   &
                                    lateral_source_flag, serial_flag,                                                  &
                                    bottom_fissural_source_flag, n_fissures

    USE parameters_2d, ONLY: slope_correction_flag, curvature_term_flag

    ! -- Variables for the namelist INITIAL_CONDITIONS
    USE parameters_2d, ONLY: alphas_init
    USE parameters_2d, ONLY: T_init
    USE parameters_2d, ONLY: u_init
    USE parameters_2d, ONLY: v_init

    ! -- Variables for the namelists LEFT/RIGHT_BOUNDARY_CONDITIONSq
    USE parameters_2d, ONLY: bc

    ! -- Variables for the namelist NUMERIC_PARAMETERS
    USE parameters_2d, ONLY: fr_blend_lower, fr_blend_upper, default_fr_blend_lower, default_fr_blend_upper
    USE parameters_2d, ONLY: dt0, max_dt, cfl, cfl_policy, kt_trace_reconstruction, limiter, theta, reconstr_coeff
    USE source_input_2d, ONLY: read_mass_exchange_parameters, write_mass_exchange_parameters,                          &
            read_interlayer_parameters, write_interlayer_parameters,                                  &
            bottom_circular_method, bottom_circular_group,                                                             &
            bottom_fissural_method, bottom_fissural_group,                                                             &
            radial_injection_method, radial_injection_group,                                                           &
            geometry_curvature_method, geometry_curvature_group, uppercase_source_text

    ! -- Variables for the namelist EXPL_TERMS_PARAMETERS
    USE constitutive_parameters_2d, ONLY: grav, inv_grav

    ! -- Variables for the namelist RADIAL_SOURCE_PARAMETERS
    USE parameters_2d, ONLY: x_source, y_source, r_source, vel_source,                                                 &
                                    T_source, h_source, alphas_source, alphag_source,                                  &
                                    time_param, Ri_source, mfr_source, xs_source, xg_source,                           &
                                    r2_source, angle_source, azimuth_source, arc_width_source,                         &
                                    n_intervals, t_intervals, vel_intervals

    USE parameters_2d, ONLY: x_fissures_end_points, y_fissures_end_points,                                             &
                                    width_fissures, linear_vel_fissures, T_fissures,                                   &
                                    time_param_fissures, xs_fissures, xg_fissures

    ! -- Variables for the optional PARTICLE_DISTRIBUTION_PARAMETERS namelist
    USE parameters_2d, ONLY: particle_distribution_flag, fractal_dim, diam_min,                                        &
                                    diam_max, rho_s_min, rho_s_max, sigmoid_k, sigmoid_d0,                             &
                                    alphas_source_total

    ! -- Additional variables for the namelist LATERAL_SOURCE_PARAMETERS
    USE parameters_2d, ONLY: source_layer, source_side, x1_source, x2_source, y1_source,                               &
                                    y2_source

    ! -- Variables for the namelist COLLAPSING_VOLUME_PARAMETERS
    USE parameters_2d, ONLY: x_collapse, y_collapse, r_collapse, T_collapse,                                           &
                                    h_collapse, alphas_collapse, alphag_collapse

    ! -- Variables for the namelist TEMPERATURE_PARAMETERS
    USE thermal_parameters_2d, ONLY : thermal_config_type, thermal_l1, thermal_l2,                                     &
            thermal_radiative_coefficient
    USE substrate_parameters_2d, ONLY : substrate_config_type, substrate, erodible_fract, coeff_porosity

    ! -- Variables for the namelist RHEOLOGY_PARAMETERS
    USE source_catalog_2d, ONLY: canonical_rheology_source_name
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type, mass_exchange_l1, mass_exchange_l2
    USE rheology_parameters_2d, ONLY : rheology_config_type, rheology_l1, rheology_l2
    ! -- Functions used in the rheology calculations
    USE state_mixture, ONLY : sauter_diameter, average_density_solids,                                                 &
        evaluate_mixture, evaluate_mixture_from_volume, primitive_to_volume_fractions
    USE state_composition, ONLY : normalize_face_composition
    USE state_types, ONLY : physical_state_real, initialize_physical_state_real
    USE state_physical, ONLY : build_physical_state_from_qp
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_l1, pore_pressure_l2,            &
            pore_pressure_cache_type, pore_pressure_cache_l1, pore_pressure_cache_l2, precompute_pascal_coefficient

    ! --- Variables for the namelist SOLID_TRANSPORT_PARAMETERS
    USE constitutive_parameters_2d, ONLY : vonK, alphastot_min
    USE solid_transport_parameters_2d, ONLY : rho_s, diam_s, sphericity_s, sp_heat_s
    USE solid_transport_parameters_2d, ONLY : maximum_solid_packing

    ! --- Variables for the namelist GAS_TRANSPORT_PARAMETERS
    USE constitutive_parameters_2d, ONLY: sp_heat_a, sp_gas_const_a,                                                   &
            kin_visc_a, pres, T_ambient, sp_heat_g,                                                                   &
            sp_gas_const_g, Tref_Suth, muRef_Suth, S_mu, gas_viscosity_model
    USE gas_transport_2d, ONLY : sutherland_viscosity

    USE parameters_2d, ONLY: sea_mass_removal_flag, &
                                    sutherland_flag,                                                                   &
                                    water_level

    ! --- Variables for the namelist LIQUID_TRANSPORT_PARAMETERS
    USE constitutive_parameters_2d, ONLY: sp_heat_l, rho_l, kin_visc_l

    ! --- Variables for the namelist VULNERABILITY_TABLE_PARAMETERS
    USE parameters_2d, ONLY: n_thickness_levels, n_dyn_pres_levels,                                                    &
                                    thickness_levels, dyn_pres_levels

    ! --- Variables for the namelist STOCHASTIC_PARAMETERS
    USE stochastic_module, ONLY: stochastic_config_type,stochastic_l1,stochastic_l2

    ! Darcy configuration and its Pascal cache have canonical layer-local owners.
    USE parameters_2d, ONLY: pore_pres_fract

    IMPLICIT NONE

    ! Scratch only: a second liquid phase is never transported or accepted in input.
    PRIVATE :: make_runout_headers
    PRIVATE :: finite_input_value

    INTEGER :: n_restart_files, n_restart_files_l2
    CHARACTER(LEN=2048), dimension(10) :: restart_files, restart_files_l2

    !> Name of the run
    CHARACTER(LEN=40) :: run_name
    CHARACTER(LEN=1024) :: output_base_directory
    LOGICAL :: output_overwrite

    !> Backup file for the parameters
    CHARACTER(LEN=2048) :: bak_name

    !> File with the run parameters
    CHARACTER(LEN=40) :: input_file

    !> Name of the restart file
    CHARACTER(LEN=2048) :: restart_file

    !> Name of the probes file
    CHARACTER(LEN=2048) :: probes_file

    !> Name of the output files
    CHARACTER(LEN=2048) :: output_file_2d
    CHARACTER(LEN=2048) :: output_file_erosion
    CHARACTER(LEN=2048) :: output_file_erodible
    CHARACTER(LEN=2048) :: output_file_deposit
    CHARACTER(LEN=2048) :: output_file_B

    !> Name of the esri output files
    CHARACTER(LEN=2048) :: output_esri_file

    !> Name of the esri max. thick. file
    CHARACTER(LEN=2048) :: output_max_file

    !> Name of the runout file
    CHARACTER(LEN=2048) :: runout_file
    CHARACTER(LEN=2048) :: output_VT_file
    CHARACTER(LEN=2048) :: mass_center_file

    !> Input data unit
    INTEGER, PARAMETER :: input_unit = 7

    !> Backup input data unit
    INTEGER, PARAMETER :: backup_unit = 8

    !> Output data unit
    INTEGER, PARAMETER :: output_unit = 9

    !> Restart data unit
    INTEGER, PARAMETER :: restart_unit = 10

    !> Probes data unit
    INTEGER, PARAMETER :: probes_unit = 11

    !> Output data 2D unit
    INTEGER, PARAMETER :: output_unit_2d = 12

    !> Esri Output unit
    INTEGER, PARAMETER :: output_esri_unit = 13

    !> Esri max thick. output unit
    INTEGER, PARAMETER :: output_max_unit = 14

    !> Computational grid Esri fmt unit
    INTEGER, PARAMETER :: dem_esri_unit = 15
    INTEGER, PARAMETER :: runout_unit = 16
    INTEGER, PARAMETER :: erodible_unit = 18
    INTEGER, PARAMETER :: output_VT_unit = 19
    INTEGER, PARAMETER :: mass_center_unit = 20
    INTEGER, PARAMETER :: output_unit_erosion = 25
    INTEGER, PARAMETER :: output_unit_erodible = 26
    INTEGER, PARAMETER :: output_unit_deposit = 27
    INTEGER, PARAMETER :: output_unit_B = 28

    INTEGER, PARAMETER :: output_manifest_unit = 29
    CHARACTER(LEN=16), PARAMETER :: restart_format_magic = 'IMEX_LAYER_CKPT'

    !> Counter for the output files
    INTEGER :: output_idx

    !> Flag to start a run from a previous output:\n
    !> - T     => Restart from a previous output (.asc or .q_2d)
    !> - F     => Restart from initial condition read from two_phases.inp
    !> .
    LOGICAL :: restart

    !> Flag to save the output in esri ascii format *.asc
    !> - T     => write esri file
    !> - F     => do not write esri file
    !> .
    LOGICAL :: output_esri_flag

    !> Flag to save the conservative variables on file *.q_2d
    !> - T     => write conservative variables on file
    !> - F     => do not write the conservative variables
    !> .
    LOGICAL :: output_cons_flag

    LOGICAL :: output_netcdf_flag

    !> Flag to save the max runout at ouput times
    !> - T     => write max runout on file
    !> - F     => do not write max runout
    !> .
    LOGICAL :: output_runout_flag

    ! -- Variables for the namelists WEST_BOUNDARY_CONDITIONS
    TYPE(bc) :: h_bcW, hu_bcW, hv_bcW, T_bcW
    TYPE(bc), ALLOCATABLE :: xs_bcW(:)
    TYPE(bc), ALLOCATABLE :: xg_bcW(:)
    TYPE(bc) :: xl_bcW
    TYPE(bc), ALLOCATABLE :: stoch_bcW(:)
    TYPE(bc), ALLOCATABLE :: pore_bcW(:)

    ! -- Variables for the namelists EAST_BOUNDARY_CONDITIONS
    TYPE(bc) :: h_bcE, hu_bcE, hv_bcE, T_bcE
    TYPE(bc), ALLOCATABLE :: xs_bcE(:)
    TYPE(bc), ALLOCATABLE :: xg_bcE(:)
    TYPE(bc) :: xl_bcE
    TYPE(bc), ALLOCATABLE :: stoch_bcE(:)
    TYPE(bc), ALLOCATABLE :: pore_bcE(:)

    ! -- Variables for the namelists SOUTH_BOUNDARY_CONDITIONS
    TYPE(bc) :: h_bcS, hu_bcS, hv_bcS, T_bcS
    TYPE(bc), ALLOCATABLE :: xs_bcS(:)
    TYPE(bc), ALLOCATABLE :: xg_bcS(:)
    TYPE(bc) :: xl_bcS
    TYPE(bc), ALLOCATABLE :: stoch_bcS(:)
    TYPE(bc), ALLOCATABLE :: pore_bcS(:)

    ! -- Variables for the namelists NORTH_BOUNDARY_CONDITIONS
    TYPE(bc) :: h_bcN, hu_bcN, hv_bcN, T_bcN
    TYPE(bc), ALLOCATABLE :: xs_bcN(:)
    TYPE(bc), ALLOCATABLE :: xg_bcN(:)
    TYPE(bc) :: xl_bcN
    TYPE(bc), ALLOCATABLE :: stoch_bcN(:)
    TYPE(bc), ALLOCATABLE :: pore_bcN(:)

    ! parameters to read a dem file
    INTEGER :: ncols, nrows, nodata_value

    REAL(wp) :: xllcorner, yllcorner, cellsize


    INTEGER :: n_probes

    REAL(wp), ALLOCATABLE :: probes_coords(:, :)

    REAL(wp) :: dt_runout

    REAL(wp) :: dt_probes

    REAL(wp) :: x0_runout, y0_runout, eps_stop


    !> Optional minimum total solid fraction used by runout diagnostics
    REAL(wp) :: alphas_threshold

    ! absolute precentages of solids in the initial volume
    REAL(wp), ALLOCATABLE :: sed_vol_perc(:)
    ! L1 reuses the canonical single-layer primitives; L2 has separate inputs.
    REAL(wp) :: T_init_l2, u_init_l2, v_init_l2
    REAL(wp), ALLOCATABLE :: sed_vol_perc_l2(:)


    TYPE(rheology_config_type), POINTER :: rheology => rheology_l1
    TYPE(thermal_config_type), POINTER :: thermal => thermal_l1
    TYPE(pore_pressure_config_type), POINTER :: pore_pressure => pore_pressure_l1

    ! Scalar names exist only for the accepted legacy STOCHASTIC_PARAMETERS I/O.
    ! The sole runtime parameter owner is stochastic_l1 (or stochastic_l2).
    REAL(wp) :: sym_noise,std_min,std_max,std_slope_factor,tau_stochastic
    REAL(wp) :: noise_pow_val,noise_activation_velocity,length_spatial_corr
    INTEGER :: stochastic_seed
    LOGICAL :: stoch_transport_flag

    !> Legacy NEWRUN_PARAMETERS input/output staging only.
    LOGICAL :: stochastic_flag

    !> Legacy NEWRUN_PARAMETERS input/output staging only.
    LOGICAL :: pore_pressure_flag


    REAL(wp) :: thickness_levels0(10)
    REAL(wp) :: dyn_pres_levels0(10)

    REAL(wp) :: release_time(10), release_time_l2(10)

    ! NetCDF exposes named, three-dimensional physical fields.
    ! The authoritative q/qp arrays remain solely in the simulation state.
    INTEGER :: ncid

    !> [x,y,time].
    INTEGER :: dimids(3)

    !> h,u,v,T,mass,rho_m,solid_volume,pore,stochastic,solid_mass.
    INTEGER :: layer_field_varid(10,2)
    INTEGER, ALLOCATABLE :: solid_class_varid(:,:),gas_class_varid(:,:)
    INTEGER, ALLOCATABLE :: solid_mass_class_varid(:,:),gas_mass_class_varid(:,:)
    INTEGER, ALLOCATABLE :: shared_class_varid(:,:)
    INTEGER :: eta_top_varid,eta_l1_varid,total_depth_varid
    INTEGER :: total_mass_varid
    INTEGER :: x_varid,y_varid,t_varid,b_varid
    INTEGER :: hMax_varid,pDynMax_varid,modVelMax_varid,deposit_tot_varid,deposit_temperature_varid

    !> Counter for time
    INTEGER :: nc_time_idx

    !> NetCDF file name
    CHARACTER(LEN=2048) :: nc_filename
    LOGICAL :: output_manifest_initialized = .FALSE.
    LOGICAL :: binary_restart_output = .FALSE.
    !> Column counts of layer-specific and shared conservation inventories.
    INTEGER, PARAMETER, PRIVATE :: budget_mobile_fields=16+2*BUDGET_SOURCE_COUNT+6,budget_shared_fields=13

    NAMELIST /run_parameters/ run_name, restart, t_start, t_end, dt_output,                                            &
        output_base_directory, output_overwrite,                                                                       &
        output_cons_flag, output_esri_flag,                                                                            &
        output_netcdf_flag, output_runout_flag, verbose_level, serial_flag,                                            &
        interactive_debug_flag,conservation_budget_diagnostic_flag

    NAMELIST /restart_parameters/ n_restart_files, restart_files, release_time
    NAMELIST /restart_l1_parameters/ n_restart_files, restart_files, release_time
    NAMELIST /restart_l2_parameters/ n_restart_files_l2, restart_files_l2, release_time_l2
    NAMELIST /initial_parameters/ T_init, u_init, v_init, sed_vol_perc
    NAMELIST /initial_l1_parameters/ T_init, u_init, v_init, sed_vol_perc
    NAMELIST /initial_l2_parameters/ T_init_l2, u_init_l2, v_init_l2, sed_vol_perc_l2

    NAMELIST /newrun_parameters/ n_solid, x0, y0,                                                     &
        comp_cells_x, comp_cells_y, cell_size, rheology_flag,                                                          &
        liquid_flag, radial_source_flag, collapsing_volume_flag,                                                       &
        gas_flag, lava_flag, subtract_init_flag, n_add_gas,                                          &
        bottom_radial_source_flag, slope_correction_flag, curvature_term_flag,                                         &
        lateral_source_flag, bottom_fissural_source_flag, n_fissures,                                                  &
        stochastic_flag, n_layers,                                                                                     &
        pore_pressure_flag, sea_mass_removal_flag

    NAMELIST /initial_conditions/ T_init

    NAMELIST /numeric_parameters/ dt0, max_dt, cfl, cfl_policy, kt_trace_reconstruction, limiter, theta,               &
        reconstr_coeff, fr_blend_lower, fr_blend_upper

    NAMELIST /expl_terms_parameters/ grav,                                                                             &
            geometry_curvature_method, geometry_curvature_group

    NAMELIST /radial_source_parameters/ x_source, y_source, r_source,                                                  &
        r2_source, angle_source, vel_source, T_source, h_source,                                                       &
        alphas_source, alphag_source, time_param, Ri_source,                                                           &
        mfr_source, xs_source, xg_source, azimuth_source, arc_width_source,                                            &
        n_intervals, t_intervals, vel_intervals, pore_pres_fract,                                               &
        bottom_circular_method, bottom_circular_group, radial_injection_method, radial_injection_group

    NAMELIST /particle_distribution_parameters/ fractal_dim, diam_min, diam_max,                                       &
        rho_s_min, rho_s_max, sigmoid_k, sigmoid_d0, alphas_source_total

    NAMELIST /lateral_source_parameters/ source_layer, source_side, x1_source, x2_source,                              &
        y1_source, y2_source, vel_source, T_source, h_source, alphas_source,                                           &
        alphag_source, time_param, Ri_source, mfr_source,                                                              &
        xs_source, xg_source

    NAMELIST /fissural_source_parameters/ x_fissures_end_points,                                                       &
        y_fissures_end_points, width_fissures, linear_vel_fissures,                                                    &
        T_fissures, time_param_fissures, alphas_source, alphag_source,                                                 &
        xs_source, xg_source,                                                                                          &
        bottom_fissural_method, bottom_fissural_group, pore_pres_fract

    NAMELIST /collapsing_volume_parameters/ x_collapse, y_collapse,                                                    &
        r_collapse, T_collapse, h_collapse, alphas_collapse, alphag_collapse

    ! Legacy and L1 namelists share the same coefficient object.
    NAMELIST /temperature_parameters/ thermal
    NAMELIST /temperature_l1_parameters/ thermal_l1
    NAMELIST /temperature_l2_parameters/ thermal_l2

    ! One canonical coefficient list lives in rheology_config_type.
    ! Both NAMELIST spellings refer to the same L1 coefficient object.
    NAMELIST /rheology_parameters/ rheology
    NAMELIST /rheology_l1_parameters/ rheology_l1
    NAMELIST /rheology_l2_parameters/ rheology_l2

    NAMELIST /runout_parameters/ x0_runout, y0_runout, dt_runout,                                                      &
        eps_stop, alphas_threshold

    NAMELIST /liquid_transport_parameters/ sp_heat_l, rho_l, kin_visc_l
    ! Lava reuses the physical density and heat capacity, not a fixed viscosity.
    NAMELIST /lava_transport_parameters/ sp_heat_l, rho_l

    NAMELIST /vulnerability_table_parameters/ thickness_levels0, dyn_pres_levels0

    NAMELIST /stochastic_parameters/                                                                                   &
        sym_noise, std_max,                                                                                            &
        tau_stochastic, length_spatial_corr, noise_pow_val, stoch_transport_flag,                                      &
        stochastic_seed, noise_activation_velocity

    NAMELIST /stochastic_l1_parameters/ stochastic_l1
    NAMELIST /stochastic_l2_parameters/ stochastic_l2

    NAMELIST /pore_pressure_parameters/ pore_pressure
    NAMELIST /pore_pressure_l1_parameters/ pore_pressure_l1
    NAMELIST /pore_pressure_l2_parameters/ pore_pressure_l2

    NAMELIST /west_boundary_conditions/ h_bcW, hu_bcW, hv_bcW,                                                         &
        xs_bcW, T_bcW, xg_bcW, xl_bcW, stoch_bcW, pore_bcW
    NAMELIST /west_l1_boundary_conditions/ h_bcW, hu_bcW, hv_bcW,                                                      &
        xs_bcW, T_bcW, xg_bcW, xl_bcW, stoch_bcW, pore_bcW
    NAMELIST /west_l2_boundary_conditions/ h_bcW, hu_bcW, hv_bcW,                                                      &
        xs_bcW, T_bcW, xg_bcW, xl_bcW, stoch_bcW, pore_bcW
    NAMELIST /east_boundary_conditions/ h_bcE, hu_bcE, hv_bcE,                                                         &
        xs_bcE, T_bcE, xg_bcE, xl_bcE, stoch_bcE, pore_bcE
    NAMELIST /east_l1_boundary_conditions/ h_bcE, hu_bcE, hv_bcE,                                                      &
        xs_bcE, T_bcE, xg_bcE, xl_bcE, stoch_bcE, pore_bcE
    NAMELIST /east_l2_boundary_conditions/ h_bcE, hu_bcE, hv_bcE,                                                      &
        xs_bcE, T_bcE, xg_bcE, xl_bcE, stoch_bcE, pore_bcE
    NAMELIST /south_boundary_conditions/ h_bcS, hu_bcS, hv_bcS,                                                        &
        xs_bcS, T_bcS, xg_bcS, xl_bcS, stoch_bcS, pore_bcS
    NAMELIST /south_l1_boundary_conditions/ h_bcS, hu_bcS, hv_bcS,                                                     &
        xs_bcS, T_bcS, xg_bcS, xl_bcS, stoch_bcS, pore_bcS
    NAMELIST /south_l2_boundary_conditions/ h_bcS, hu_bcS, hv_bcS,                                                     &
        xs_bcS, T_bcS, xg_bcS, xl_bcS, stoch_bcS, pore_bcS
    NAMELIST /north_boundary_conditions/ h_bcN, hu_bcN, hv_bcN,                                                        &
        xs_bcN, T_bcN, xg_bcN, xl_bcN, stoch_bcN, pore_bcN
    NAMELIST /north_l1_boundary_conditions/ h_bcN, hu_bcN, hv_bcN,                                                     &
        xs_bcN, T_bcN, xg_bcN, xl_bcN, stoch_bcN, pore_bcN
    NAMELIST /north_l2_boundary_conditions/ h_bcN, hu_bcN, hv_bcN,                                                     &
        xs_bcN, T_bcN, xg_bcN, xl_bcN, stoch_bcN, pore_bcN
    NAMELIST /solid_transport_parameters/ rho_s, diam_s, sphericity_s,                                                 &
        sp_heat_s, alphastot_min, maximum_solid_packing, vonK
    NAMELIST /substrate_parameters/ substrate, erodible_fract
    NAMELIST /gas_transport_parameters/ sp_heat_a, sp_gas_const_a, kin_visc_a,                                         &
        pres, T_ambient, sp_heat_g, sp_gas_const_g,                                                                    &
        water_level, sutherland_flag,                                                                     &
        Tref_Suth, muRef_Suth, S_mu, gas_viscosity_model

    CONTAINS

    !> @brief Read an L1 rheology activation before allocating optional variables.
    !> @details The complete rheology NAMELIST is validated later as before;
    !>          this early read makes the typed L1 stochastic flag available
    !>          when the common equation layout is first configured.
    !> Read the early rheology activation when enabled, then rewind the input unit.
    !> This establishes the stochastic layout before the complete input is processed.
    SUBROUTINE read_early_stochastic_rheology_activation()
        INTEGER :: ios

        IF (.NOT.rheology_flag) RETURN
        REWIND(input_unit)
        READ(input_unit,NML=rheology_l1_parameters,IOSTAT=ios)
        REWIND(input_unit)
    END SUBROUTINE read_early_stochastic_rheology_activation

    !> @brief Validate one layer's stochastic parameters and derive velocity-dependent intensity.
    !> @details Preserves the L1 physical formulas while applying them to the selected
    !>          canonical configuration. No second coefficient representation is stored.
    !> Validate the OU relaxation time, noise amplitude and sign transformation.
    !> Derive the velocity-dependent intensity scale from the selected rheology when
    !> no explicit transition velocity is supplied, and reject incompatible settings.
    !> @param[in,out] stoch Layer OU configuration and derived intensity parameters.
    !> @param[in] rheo Rheology closure of the same layer.
    !> @param[in] layer Layer slot used in diagnostics.
    SUBROUTINE validate_stochastic_layer(stoch,rheo,layer)

        !> Layer OU configuration and derived intensity parameters.
        TYPE(stochastic_config_type), INTENT(INOUT) :: stoch

        !> Rheology closure of the same layer.
        TYPE(rheology_config_type), INTENT(IN) :: rheo

        !> Layer slot used in diagnostics.
        INTEGER, INTENT(IN) :: layer

        WRITE(*,'(A,I0)') 'Stochastic configuration for layer ',layer

        WRITE (*, *) ' '
        WRITE (*, *) 'START PARSING THE STOCASTIC PARAMETERS...'

        IF ((stoch%std_max < 0.0_wp) .OR. (stoch%tau_stochastic <= 0.0_wp)) THEN
            CALL fatal_error('STOCHASTIC_PARAMETERS requires std_max >= 0 and '// 'tau_stochastic > 0')

        END IF

        IF ((stoch%sym_noise /= 0.0_wp) .AND. (stoch%noise_pow_val <= 0.0_wp)) THEN
            CALL fatal_error('asymmetric stochastic noise requires '// 'noise_pow_val > 0')

        END IF

        IF ((stoch%sym_noise /= -1.0_wp) .AND. (stoch%sym_noise /= 0.0_wp) .AND. &
                (stoch%sym_noise /= 1.0_wp)) THEN
            CALL fatal_error('sym_noise must be -1, 0, or 1')

        END IF

        IF (stoch%length_spatial_corr < 0.0_wp) THEN
            CALL fatal_error('length_spatial_corr must be >= 0')

        END IF


        ! Set velocity-dependent stochastic intensity and its rheology scale
        ! when no activation velocity is specified.
        WRITE (*, *) 'Setting stochastic intensity parameters...'

        if (TRIM(rheo%rheology_model) .EQ. 'froude') THEN
            stoch%std_min = 0.0_wp ! Froude noise transition
            IF (stoch%noise_activation_velocity <= 0.0_wp) &
                    stoch%noise_activation_velocity = rheo%Fr_0
            stoch%std_slope_factor = stoch%noise_activation_velocity**2
        ELSEIF (TRIM(rheo%rheology_model) .EQ. 'lucas') THEN
            stoch%std_min = stoch%std_max*(rheo%mu_inf/rheo%mu_0)
            IF (stoch%noise_activation_velocity <= 0.0_wp) &
                    stoch%noise_activation_velocity = rheo%U_w
            stoch%std_slope_factor = stoch%noise_activation_velocity**2

        END IF

        IF (((TRIM(rheo%rheology_model) == 'froude') .OR.                                                   &
                (TRIM(rheo%rheology_model) == 'lucas')) .AND.                                               &
                (stoch%noise_activation_velocity <= 0.0_wp)) THEN
            CALL fatal_error('noise_activation_velocity must be > 0')

        END IF

        ! Stop the program if std_min > std_max
        IF (stoch%std_min .GT. stoch%std_max) THEN
            ! Stop the program if the parameters are not positive double-precision floating-point numbers
            ! (real numbers).
            WRITE (*, *) 'ERROR: problem with namelist STOCHASTIC_PARAMETERS'
            WRITE (*, *) 'std_min =', stoch%std_min, 'std_max =', stoch%std_max, &
                'std_slope_factor = ', stoch%std_slope_factor
            WRITE (*, *) 'st_min <= std_max required  ! Please correct the input file'
            STOP

        END IF

        ! Write values variable loaded after having performed all checks
        WRITE (*, *) 'IMPUT PARAMETERS FOR THE STOCHASTIC MODEL :'
        WRITE (*, *) 'std_min =', stoch%std_min, 'std_max =', stoch%std_max, &
            'std_slope_factor = ', stoch%std_slope_factor, &
            'tau_stochastic = ', stoch%tau_stochastic, &
            'length_spatial_corr = ', stoch%length_spatial_corr
        WRITE (*, *) 'noise_activation_velocity =', stoch%noise_activation_velocity
        write (*, *) 'sym_noise =', stoch%sym_noise, 'noise_pow_val =', stoch%noise_pow_val

        ! Say if noise is symmetric or not
        IF (stoch%sym_noise == 1.0_wp) THEN
            WRITE (*, *) 'The noise will asymmetric and positive!'
        ELSEIF (stoch%sym_noise == -1.0_wp) THEN
            WRITE (*, *) 'The noise will asymmetric and negative!'
        ELSEIF (stoch%sym_noise == 0.0_wp) THEN
            WRITE (*, *) 'The noise will symmetric (positive and negative)!'

        END IF

        ! Say if noise is transported or not
        IF (stoch%stochastic_transport_flag) THEN
            WRITE (*, *) 'The noise will be transported by the flow!'
        ELSE
            WRITE (*, *) 'The noise will not be transported by the flow!'

        END IF

        IF (stoch%stochastic_seed >= 0) THEN
            WRITE (*, *) 'Using reproducible stochastic seed:', stoch%stochastic_seed
        ELSE
            WRITE (*, *) 'Using processor-generated stochastic seed'

        END IF


    END SUBROUTINE validate_stochastic_layer

    !> @brief Read the canonical stochastic configuration for the selected layer.
    !> @details Legacy scalar NAMELIST values remain canonical L1 aliases.
    !>          Read the explicit L2 NAMELIST only when two layer slots are requested.
    !> Identify the legacy or layer-qualified NAMELIST groups before reading them.
    !> Reject ambiguous declarations and upper-layer settings in a single-layer run.
    SUBROUTINE read_stochastic_layer_configuration()
        INTEGER :: ios,n_legacy,n_l1,n_l2
        CHARACTER(LEN=2048) :: input_line

        n_legacy=0
        n_l1=0
        n_l2=0
        REWIND(input_unit)
        DO
            READ(input_unit,'(A)',IOSTAT=ios) input_line
            IF (ios<0) EXIT
            IF (ios/=0) CALL fatal_error('Unable to scan stochastic namelists')
            input_line=uppercase_source_text(ADJUSTL(input_line))
            IF (INDEX(input_line,'&STOCHASTIC_PARAMETERS')==1) n_legacy=n_legacy+1
            IF (INDEX(input_line,'&STOCHASTIC_L1_PARAMETERS')==1) n_l1=n_l1+1
            IF (INDEX(input_line,'&STOCHASTIC_L2_PARAMETERS')==1) n_l2=n_l2+1
        END DO
        REWIND(input_unit)
        IF (n_l2>0 .AND. n_layers/=2) &
            CALL fatal_error('STOCHASTIC_L2_PARAMETERS requires N_LAYERS=2')
        IF (n_l2>1) CALL fatal_error('Duplicate STOCHASTIC_L2_PARAMETERS')
        IF (n_legacy+n_l1==0) THEN
            IF (rheology_l1%stochastic_rheology_flag) &
                CALL fatal_error('L1 stochastic rheology requires a stochastic NAMELIST')
        ELSEIF (n_legacy+n_l1/=1) THEN
            CALL fatal_error('Provide exactly one STOCHASTIC_PARAMETERS or STOCHASTIC_L1_PARAMETERS')
        ELSEIF (n_legacy==1) THEN
            READ(input_unit,NML=stochastic_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('Invalid legacy STOCHASTIC_PARAMETERS')
            stochastic_l1%sym_noise=sym_noise
            stochastic_l1%std_max=std_max
            stochastic_l1%tau_stochastic=tau_stochastic
            stochastic_l1%length_spatial_corr=length_spatial_corr
            stochastic_l1%noise_pow_val=noise_pow_val
            stochastic_l1%stochastic_seed=stochastic_seed
            stochastic_l1%noise_activation_velocity=noise_activation_velocity
            stochastic_l1%stochastic_transport_flag=stoch_transport_flag
        ELSE
            READ(input_unit,NML=stochastic_l1_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('Invalid STOCHASTIC_L1_PARAMETERS')
        END IF
        REWIND(input_unit)
        IF (n_layers==2) THEN
            IF (n_l2==0 .AND. rheology_l2%stochastic_rheology_flag) &
                CALL fatal_error('L2 stochastic rheology requires STOCHASTIC_L2_PARAMETERS')
            IF (n_l2==1) THEN
                READ(input_unit,NML=stochastic_l2_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('Invalid STOCHASTIC_L2_PARAMETERS')
            END IF
        END IF
        REWIND(input_unit)
    END SUBROUTINE read_stochastic_layer_configuration

    !> \brief Check finiteness of a configured IEEE binary32/binary64 real.
    !> @details Inspect the IEEE exponent bits using integer transfers, rather than evaluating
    !> floating-point expressions that may be optimized under finite-math assumptions.
    !> Unsupported representations are not accepted.
    !> \param[in] value Input coefficient, which may contain NaN or infinity.
    !> \return True for finite values of the supported working precision.
    !> \note Integer exponent inspection remains valid under -Ofast, whose
    !>       finite-math assumptions can fold IEEE_IS_FINITE to true. No floating
    !>       arithmetic is performed, including for signaling NaN input.
    PURE ELEMENTAL LOGICAL FUNCTION finite_input_value(value) RESULT(finite)
        USE, INTRINSIC :: iso_fortran_env, ONLY: int32, int64

        !> Input coefficient, which may contain NaN or infinity.
        REAL(wp), INTENT(IN) :: value
        INTEGER(int32), PARAMETER :: exponent32=INT(Z'7F800000',int32)
        INTEGER(int64), PARAMETER :: exponent64=INT(Z'7FF0000000000000',int64)
        finite=.FALSE.

        IF (STORAGE_SIZE(value)==64 .AND. DIGITS(value)==53 .AND. RADIX(value)==2) THEN
            finite=IAND(TRANSFER(value,0_int64),exponent64)/=exponent64
        ELSEIF (STORAGE_SIZE(value)==32 .AND. DIGITS(value)==24 .AND. RADIX(value)==2) THEN
            finite=IAND(TRANSFER(value,0_int32),exponent32)/=exponent32

        END IF
    END FUNCTION finite_input_value

    !******************************************************************************
    !> \brief Initialize input defaults, output bookkeeping and boundary descriptors.
    !> @details Reset the run configuration and initialize defaults. Require the configured
    !> input file and read the early model selection to establish the number of layers,
    !> constituents and optional conservative components before allocating dependent
    !> arrays. Complete physical parameter validation is delegated to read_param.
    !
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 07/10/2016
    !
    !>
    !> \note Writes shared run defaults and input/output bookkeeping. No physical state arrays are
    !>       advanced.
    !******************************************************************************

    SUBROUTINE init_param

        USE parameters_2d, ONLY: n_vars

        IMPLICIT none

        LOGICAL :: lexist
        INTEGER :: ios, n_pore_legacy, n_pore_l1, n_pore_l2
        CHARACTER(LEN=2048) :: pore_line

        ! Reset canonical NAMELIST objects between runs.
        rheology_l1=rheology_config_type()
        rheology_l2=rheology_config_type()
        thermal_l1=thermal_config_type()
        thermal_l2=thermal_config_type()
        substrate=substrate_config_type()
        coeff_porosity=0.0_wp
        ! Reset physical-source preferences before any namelist is parsed.
        pore_pressure_l1=pore_pressure_config_type()
        pore_pressure_l2=pore_pressure_config_type()
        pore_pressure_cache_l1=pore_pressure_cache_type()
        pore_pressure_cache_l2=pore_pressure_cache_type()
        mass_exchange_l1=mass_exchange_config_type()
        mass_exchange_l2=mass_exchange_config_type()
        bottom_circular_method=''; bottom_circular_group=0
        bottom_fissural_method=''; bottom_fissural_group=0
        radial_injection_method=''; radial_injection_group=0
        geometry_curvature_method=''; geometry_curvature_group=0

        n_vars = 3
        n_layers = 1

        !-- Inizialization of the Variables for the namelist RUN_PARAMETERS
        run_name = 'default'
        output_base_directory = 'OUTPUT'
        output_overwrite = .FALSE.
        output_manifest_initialized = .FALSE.
        binary_restart_output = .FALSE.
        restart = .FALSE.
        t_start = 0.0
        t_end = 5.0E-2_wp
        dt_output = 5.0E-3_wp
        output_cons_flag = .FALSE.
        output_esri_flag = .FALSE.
        output_netcdf_flag = .FALSE.
        output_runout_flag = .FALSE.
        conservation_budget_diagnostic_flag=.FALSE.
        interactive_debug_flag = .FALSE.
        verbose_level = 0

        alphas_source_total = -1.0_wp

        !-- Inizialization of the Variables for the namelist RESTART_PARAMETERS
        n_restart_files = 1
        restart_files(:) = ''
        restart_file = ''
        release_time(:) = 0.0_wp
        n_restart_files_l2 = 1
        restart_files_l2(:) = ''
        release_time_l2(:) = 0.0_wp
        T_init = 0.0_wp
        u_init = 0.0_wp
        v_init = 0.0_wp
        T_init_l2 = 0.0_wp
        u_init_l2 = 0.0_wp
        v_init_l2 = 0.0_wp

        !-- Inizialization of the Variables for the namelist newrun_parameters
        sea_mass_removal_flag = .FALSE.
        nodata_topo = -9999.0_wp
        x0 = 0.0_wp
        y0 = 0.0_wp
        comp_cells_x = 1000
        comp_cells_y = 1
        cell_size = 1.0E-3_wp
        n_solid = -1
        n_add_gas = -1
        rheology_flag = .FALSE.
        radial_source_flag = .FALSE.
        lateral_source_flag = .FALSE.
        collapsing_volume_flag = .FALSE.
        bottom_radial_source_flag = .FALSE.
        bottom_fissural_source_flag = .FALSE.
        n_fissures = 0
        liquid_flag = .FALSE.
        gas_flag = .TRUE.
        lava_flag = .FALSE.
        subtract_init_flag = .FALSE.
        slope_correction_flag = .FALSE.
        curvature_term_flag = .FALSE.
        serial_flag = .TRUE.
        stochastic_flag = .FALSE.
        stoch_transport_flag = .FALSE.
        pore_pressure_flag = .FALSE.

        !-- Inizialization of the Variables for the namelist NUMERIC_PARAMETERS
        dt0 = 1.0E-4_wp
        max_dt = 1.0E-3_wp
        cfl = 0.24_wp
        cfl_policy = 'directional_min'
        kt_trace_reconstruction = 'eta_x'
        fr_blend_lower = default_fr_blend_lower
        fr_blend_upper = default_fr_blend_upper
        limiter(1:n_vars) = 1
        theta = 1.0
        reconstr_coeff = 1.0

        !-- Inizialization of the Variables for the namelist EXPL_TERMS_PARAMETERS
        grav = 9.81_wp
        inv_grav = 1.0_wp/grav

        !-- Rheology coefficients are initialized once in rheology_config_type.
        !-- Inizialization of the Variables for the namelist RUNOUT_PARAMETERS
        x0_runout = -1
        y0_runout = -1
        dt_runout = 60
        eps_stop = 0.0_wp
        alphas_threshold = 0.0_wp

        stochastic_l1=stochastic_config_type()
        stochastic_l2=stochastic_config_type()

        !-- Inizialization of the Variables for the namelist STOCHASTIC_PARAMETERS
        sym_noise = 0.0_wp
        std_min = -1.0_wp
        std_max = -1.0_wp
        std_slope_factor = -1.0_wp
        tau_stochastic = -1.0_wp
        length_spatial_corr = 0.0_wp
        noise_pow_val = -1.0_wp
        stochastic_seed = -1
        noise_activation_velocity = -1.0_wp

        !-- Inizialization of the Variables for the namelist PORE_PRESSURE_PARAMETERS
        pore_pres_fract = -1.0_wp

        !-------------- Check if input file exists ----------------------------------
        input_file = 'IMEX_SfloW2D.inp'

        INQUIRE (FILE=input_file, exist=lexist)

        IF (lexist .EQV. .FALSE.) THEN

            WRITE (*, *) 'Input file IMEX_SfloW2D.inp not found'
            ERROR STOP 1

        ELSE

            OPEN (input_unit, FILE=input_file, STATUS='old')

            ! ------- READ run_parameters NAMELIST -----------------------------------
            READ (input_unit, newrun_parameters, IOSTAT=ios)

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
                WRITE (*, newrun_parameters)
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                REWIND (input_unit)

            END IF

            rheology_l1%stochastic_rheology_flag=stochastic_flag
            pore_pressure_l1%pore_pressure_flag=pore_pressure_flag
            CALL read_early_stochastic_rheology_activation()

            IF (.NOT. bottom_fissural_source_flag) n_fissures = 0

            IF (n_solid .LT. 0) THEN

                WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
                WRITE (*, *) 'n_solid =', n_solid
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            ! Both single-layer and two-layer configurations use this input path.
            IF (n_layers<1 .OR. n_layers>2) &
                CALL fatal_error('N_LAYERS must be 1 or 2')

            idx_solid_first = 5
            idx_solid_last = 4 + n_solid

            idx_solidEqn_first = 5
            idx_solidEqn_last = 4 + n_solid

            ALLOCATE (xs_bcW(n_solid))
            ALLOCATE (xs_bcE(n_solid))
            ALLOCATE (xs_bcS(n_solid))
            ALLOCATE (xs_bcN(n_solid))

            ALLOCATE (sed_vol_perc(n_solid),sed_vol_perc_l2(n_solid))
            sed_vol_perc(1:n_solid) = -1.0_wp
            sed_vol_perc_l2(1:n_solid) = -1.0_wp

            ALLOCATE (rho_s(n_solid))
            ALLOCATE (diam_s(n_solid))
            ALLOCATE (sphericity_s(n_solid))
            ALLOCATE (sp_heat_s(n_solid))
            ALLOCATE (erodible_fract(n_solid))

            IF (n_add_gas .LT. 0) THEN

                WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
                WRITE (*, *) 'n_add_gas =', n_add_gas
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            idx_add_gas_first = 5 + n_solid
            idx_add_gas_last = 4 + n_solid + n_add_gas

            idx_addGasEqn_first = 5 + n_solid
            idx_addGasEqn_last = 4 + n_solid + n_add_gas

            ALLOCATE (xg_bcW(n_add_gas))
            ALLOCATE (xg_bcE(n_add_gas))
            ALLOCATE (xg_bcS(n_add_gas))
            ALLOCATE (xg_bcN(n_add_gas))

            ALLOCATE (sp_heat_g(n_add_gas))
            ALLOCATE (sp_gas_const_g(n_add_gas))
            ALLOCATE (gas_viscosity_model(n_add_gas))

            CALL read_stochastic_layer_configuration()
            ! The same optional component index serves every material layer.
            n_stoch_vars=MERGE(1,0,stochastic_l1%stochastic_transport_flag .OR. &
                stochastic_l2%stochastic_transport_flag)
            IF (n_stoch_vars==1) THEN
                idx_stoch=5+n_solid+n_add_gas
                idx_stochEqn=idx_stoch
            END IF

            n_pore_legacy=0
            n_pore_l1=0
            n_pore_l2=0
            REWIND(input_unit)
            DO
                READ(input_unit,'(A)',IOSTAT=ios) pore_line
                IF (ios<0) EXIT
                IF (ios/=0) CALL fatal_error('Unable to scan pore-pressure namelists')
                pore_line=uppercase_source_text(ADJUSTL(pore_line))
                IF (INDEX(pore_line,'&PORE_PRESSURE_PARAMETERS')==1) n_pore_legacy=n_pore_legacy+1
                IF (INDEX(pore_line,'&PORE_PRESSURE_L1_PARAMETERS')==1) n_pore_l1=n_pore_l1+1
                IF (INDEX(pore_line,'&PORE_PRESSURE_L2_PARAMETERS')==1) n_pore_l2=n_pore_l2+1
            END DO
            REWIND(input_unit)
            IF (n_pore_l2/=0 .AND. n_layers/=2) &
                CALL fatal_error('PORE_PRESSURE_L2_PARAMETERS requires N_LAYERS=2')
            IF (n_pore_legacy+n_pore_l1>1) &
                CALL fatal_error('Duplicate L1 pore-pressure NAMELIST groups')
            IF (n_pore_l1==1) THEN
                READ(input_unit,NML=pore_pressure_l1_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('Invalid L1 pore-pressure NAMELIST')
                REWIND(input_unit)
            END IF
            IF (pore_pressure_l1%pore_pressure_flag) THEN
                IF (n_pore_legacy+n_pore_l1/=1) &
                    CALL fatal_error('Provide exactly one PORE_PRESSURE_PARAMETERS or PORE_PRESSURE_L1_PARAMETERS')
                IF (n_pore_legacy==1) THEN
                    READ(input_unit,NML=pore_pressure_parameters,IOSTAT=ios)
                ELSE
                    ios=0 ! Typed L1 input was already read for activation.
                END IF
                IF (ios/=0) CALL fatal_error('Invalid L1 pore-pressure NAMELIST')
                REWIND(input_unit)
                ! Validate the canonical layer object before initializing the Lie worker pool.
                pore_pressure_l1%f_inhibit_mode=TRIM(ADJUSTL(pore_pressure_l1%f_inhibit_mode))
                SELECT CASE(TRIM(pore_pressure_l1%f_inhibit_mode))
                CASE('OFF','STEP')
                    CONTINUE
                CASE('STATIC','DYNAMIC')
                    IF (pore_pressure_l1%N_inh<=0) &
                        CALL fatal_error('N_INH must be > 0 for STATIC or DYNAMIC Darcy inhibition')
                    IF (pore_pressure_l1%alpha_trans<=0.0_wp) &
                        CALL fatal_error('ALPHA_TRANS must be > 0 for STATIC or DYNAMIC Darcy inhibition')
                    CALL precompute_pascal_coefficient(pore_pressure_l1,pore_pressure_cache_l1)
                CASE DEFAULT
                    CALL fatal_error('Invalid F_INHIBIT_MODE in PORE_PRESSURE_PARAMETERS')
                END SELECT

            ELSE
                IF (n_pore_legacy/=0) &
                    CALL fatal_error('PORE_PRESSURE_PARAMETERS require PORE_PRESSURE_FLAG=T')
                WRITE (*, *) 'NOTE: PORE_PRESSURE_FLAG is FALSE. Pore pressure equation will not be solved.'
                WRITE (*, *) 'HYDRAULIC_PERMEABILITY, F_INHIBIT_MODE, ALPHA_TRANS, '//                                 &
                    'and PORE_PRESSURE_FRACTION will not be accounted for.'
                WRITE (*, *) 'GAS_LOSS_FLAG and DYNAMIC_PERMEABILITY_FLAG will be set to FALSE.'

            END IF

            IF (n_layers==2 .AND. n_pore_l2==1) THEN
                READ(input_unit,NML=pore_pressure_l2_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('Invalid L2 pore-pressure NAMELIST')
                REWIND(input_unit)
            END IF

            n_pore_vars=MERGE(1,0,pore_pressure_l1%pore_pressure_flag .OR. &
                pore_pressure_l2%pore_pressure_flag)
            IF (n_pore_vars==1) THEN
                idx_pore=5+n_solid+n_add_gas+n_stoch_vars
                idx_poreEqn=idx_pore
            END IF

            ALLOCATE (stoch_bcW(n_stoch_vars))
            ALLOCATE (stoch_bcE(n_stoch_vars))
            ALLOCATE (stoch_bcS(n_stoch_vars))
            ALLOCATE (stoch_bcN(n_stoch_vars))

            ALLOCATE (pore_bcW(n_pore_vars))
            ALLOCATE (pore_bcE(n_pore_vars))
            ALLOCATE (pore_bcS(n_pore_vars))
            ALLOCATE (pore_bcN(n_pore_vars))

            CLOSE (input_unit)

        END IF

        ! output file index
        output_idx = 0

        ! -------------- Initialize values for checks during input reading ----------
        h_bcW%flag = -1
        hu_bcW%flag = -1
        hv_bcW%flag = -1
        xs_bcW%flag = -1
        xg_bcW%flag = -1
        xl_bcW%flag = -1
        T_bcW%flag = -1
        stoch_bcW%flag = -1
        pore_bcW%flag = -1

        h_bcE%flag = -1
        hu_bcE%flag = -1
        hv_bcE%flag = -1
        xs_bcE%flag = -1
        xg_bcE%flag = -1
        xl_bcE%flag = -1
        T_bcE%flag = -1
        stoch_bcE%flag = -1
        pore_bcE%flag = -1

        h_bcS%flag = -1
        hu_bcS%flag = -1
        hv_bcS%flag = -1
        xs_bcS%flag = -1
        xg_bcS%flag = -1
        xl_bcS%flag = -1
        T_bcS%flag = -1
        stoch_bcS%flag = -1
        pore_bcS%flag = -1

        h_bcN%flag = -1
        hu_bcN%flag = -1
        hv_bcN%flag = -1
        xs_bcN%flag = -1
        xg_bcN%flag = -1
        xl_bcN%flag = -1
        T_bcN%flag = -1
        stoch_bcN%flag = -1
        pore_bcN%flag = -1


        rho_s = -1.0_wp
        sphericity_s = 1.0_wp
        grav = -1.0_wp

        x0_runout = -1.0_wp
        y0_runout = -1.0_wp

        !- Variables for the namelist SOLID_TRANSPORT_PARAMETERS
        rho_s = -1.0_wp
        diam_s = -1.0_wp
        sphericity_s = 1.0_wp
        sp_heat_s = -1.0_wp
        n_solid = -1
        erodible_fract = -1.0_wp
        alphastot_min = 0.0_wp
        maximum_solid_packing = 0.64_wp
        vonK = 0.4_wp

        !- Variables for the namelist RHEOLOGY_PARAMETERS
        !- Variables for the namelist GAS_TRANSPORT_PARAMETERS
        sp_heat_a = -1.0_wp
        sp_gas_const_a = -1.0_wp
        kin_visc_a = -1.0_wp
        pres = -1.0_wp
        T_ambient = -1.0_wp
        sp_heat_g = -1.0_wp
        sp_gas_const_g = -1.0_wp
        gas_viscosity_model = ''
        water_level = -1.0E7_wp
        sutherland_flag = .FALSE.
        Tref_Suth = -1.0_wp
        muRef_Suth = -1.0_wp
        S_mu = -1.0_wp

        !- Variables for the namelist LIQUID_TRANSPORT_PARAMETERS
        sp_heat_l = -1.0_wp
        rho_l = -1.0_wp
        kin_visc_l = -1.0_wp

        !- Variables for the namelist RADIAL_SOURCE_PARAMETERS
        T_source = -1.0_wp
        h_source = -1.0_wp
        r_source = -1.0_wp
        r2_source = -1.0_wp
        angle_source = 0.0_wp
        vel_source = -1.0_wp
        Ri_source = -1.0_wp
        mfr_source = -1.0_wp
        time_param(1:4) = -1.0_wp
        x_fissures_end_points = -1.0_wp
        y_fissures_end_points = -1.0_wp
        width_fissures = -1.0_wp
        linear_vel_fissures = -1.0_wp
        T_fissures = -1.0_wp
        time_param_fissures = -1.0_wp
        n_intervals = 0
        t_intervals(1:100) = -1.0_wp
        vel_intervals(1:100) = -1.0_wp
        alphas_source = -1.0_wp
        alphag_source = -1.0_wp
        xs_source = -1.0_wp
        xg_source = -1.0_wp
        azimuth_source = 0.0_wp
        arc_width_source = 360.0_wp


        !- Variables for the optional PARTICLE_DISTRIBUTION_PARAMETERS namelist
        particle_distribution_flag = .FALSE.
        fractal_dim = -1.0_wp
        diam_min = -1.0_wp
        diam_max = -1.0_wp
        rho_s_min = -1.0_wp
        rho_s_max = -1.0_wp
        sigmoid_k = -1.474_wp
        sigmoid_d0 = 0.002316_wp

        !- Variable for the namelist LATERAL_SOURCE_PARAMETERS
        source_side = ''
        source_layer = 1
        x1_source = -1.0_wp
        x2_source = -1.0_wp
        y1_source = -1.0_wp
        y2_source = -1.0_wp

        !- Variables for the namelist COLLAPSING_VOLUME_PARAMETERS
        T_collapse = -1.0_wp
        h_collapse = -1.0_wp
        r_collapse = -1.0_wp
        alphag_collapse = -1.0_wp
        alphas_collapse = -1.0_wp

        !- Variables for the namelist VULNERABILTY_TABLE_PARAMETERS
        n_thickness_levels = -1
        n_dyn_pres_levels = -1
        thickness_levels0 = -1.0_wp
        dyn_pres_levels0 = -1.0_wp

        !-- Variable for the namelist STOCHASTIC_PARAMETERS
        sym_noise = 0.0_wp
        std_min = -1.0_wp
        std_max = -1.0_wp
        std_slope_factor = -1.0_wp
        tau_stochastic = -1.0_wp
        length_spatial_corr = 0.0_wp
        noise_pow_val = -1.0_wp
        stochastic_seed = -1
        noise_activation_velocity = -1.0_wp

        ! Pore-pressure configuration was initialized once before parsing.
        ! No second coefficient representation is reset here.

    END SUBROUTINE init_param

    !******************************************************************************
    !> \brief Read and validate input namelists, material properties, source settings and DEM data.
    !> @details Read and validate the run, material, rheology, thermal, numerical and boundary
    !> configuration in dependency order. Initialize the canonical equation layout,
    !> read the shared DEM and erodible substrate, and resolve layer-specific initial
    !> conditions and injection sources. Convert source composition at the appropriate
    !> temperature, validate stochastic and profile compatibility, and initialize
    !> output paths. Defer the input backup when restoring a binary checkpoint.
    !> This procedure configures the simulation without advancing its state.
    !
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \note Populates parameters_2d, constitutive_parameters_2d and input geometry/erodible fields.
    !>       Invalid model combinations terminate before solver initialization.
    !>       Rheology coefficients must be finite; xi, Fr_0 and U_w are strictly
    !>       positive denominators while zero Coulomb coefficients are allowed.
    !>       Ambient temperature is supplied exclusively by GAS_TRANSPORT_PARAMETERS.
    !******************************************************************************

    SUBROUTINE read_param

        USE parameters_2d, ONLY: n_vars, n_eqns
        USE parameters_2d, ONLY: limiter
        USE parameters_2d, ONLY: bcW, bcE, bcS, bcN


        USE constitutive_parameters_2d, ONLY: rho_a_amb, kin_visc_c

        USE constitutive_parameters_2d, ONLY : inv_pres, inv_rho_l
        USE solid_transport_parameters_2d, ONLY : inv_rho_s



        USE init_2d, ONLY: erodible_init

        ! External procedures


        IMPLICIT none

        REAL(wp) :: max_cfl

        LOGICAL :: tend1
        CHARACTER(LEN=80) :: card

        INTEGER :: i_file

        INTEGER :: i, j, k
        INTEGER :: dem_ix_first,dem_ix_last,dem_iy_first,dem_iy_last

        INTEGER :: dot_idx
        CHARACTER(LEN=4) :: restart_extension
        CHARACTER(LEN=2048) :: in_place_restart_path
        LOGICAL :: allow_in_place_restart

        CHARACTER(LEN=3) :: check_file

        LOGICAL :: lexist

        CHARACTER(LEN=15) :: chara

        INTEGER :: ios, ios_bc_l1, ios_bc_l2, layer, n_rheology_legacy, n_rheology_l1, n_rheology_l2
        INTEGER :: n_thermal_legacy, n_thermal_l1, n_thermal_l2
        INTEGER :: n_pore_legacy, n_pore_l1, n_pore_l2
        INTEGER :: n_initial_base, n_initial_l1, n_initial_l2
        INTEGER :: n_restart_base, n_restart_l1, n_restart_l2, n_active_files
        CHARACTER(LEN=2048) :: rheology_line, thermal_line, pore_line, initial_line, restart_line
        CHARACTER(LEN=256) :: source_input_error
        LOGICAL :: boundary_stochastic_enabled, boundary_pore_enabled

        REAL(wp) :: expA, expB, Tc

        CHARACTER(LEN=30) :: source_name
        REAL(wp) :: source_length

        REAL(wp), ALLOCATABLE :: qp_source(:)
        REAL(wp) :: red_grav
        REAL(wp) :: rho_c
        REAL(wp) :: rho_m
        TYPE(physical_state_real) :: source_state
        LOGICAL :: source_state_ok

        ! Source composition as given, for the per-fissure conversion
        LOGICAL :: composition_by_volume
        REAL(wp) :: alphas_given(100), alphag_given(100)
        REAL(wp) :: alphas_fissure(100)
        REAL(wp) :: rho_m_fissure, inv_rho_m_fissure, rho_c_fissure, xc_fissure
        REAL(wp) :: sp_heat_c_fissure, sp_heat_mix_fissure
        REAL(wp) :: Ri
        REAL(wp) :: sp_heat_c, sp_heat_mix
        REAL(wp) :: mfr

        REAL(wp) :: pi_g

        REAL(wp) :: inv_rho_c
        REAL(wp) :: inv_rho_m
        REAL(wp) :: xc_source
        ! parameter for elliptical source
        REAL(wp) :: h_ell

        REAL(wp) :: rho_a
        REAL(wp) :: dyn_visc_c

        OPEN (input_unit, FILE=input_file, STATUS='old')

        ! ---------- READ run_parameters NAMELIST -----------------------------------
        READ (input_unit, run_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist RUN_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            WRITE (*, *) 'Run name: ', run_name
            REWIND (input_unit)

        END IF

        IF ((.NOT. output_cons_flag) .AND. (.NOT. output_esri_flag) .AND.                                              &
            (.NOT. output_netcdf_flag))                                                                                &
        dt_output = 2.0*(t_end - t_start)

        ! ---------- READ newrun_parameters NAMELIST --------------------------------
        READ (input_unit, newrun_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            REWIND (input_unit)

        END IF

        rheology_l1%stochastic_rheology_flag=stochastic_flag
        pore_pressure_l1%pore_pressure_flag=pore_pressure_flag
        CALL read_early_stochastic_rheology_activation()

        IF (n_solid .LT. 0) THEN

            WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
            WRITE (*, *) 'n_solid =', n_solid
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        IF (n_add_gas .LT. 0) THEN

            WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
            WRITE (*, *) 'n_add_gas =', n_add_gas
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        IF ((comp_cells_x .EQ. 1) .OR. (comp_cells_y .EQ. 1)) THEN

            IF (verbose_level .GE. 0) WRITE (*, *) '----- 1D SIMULATION -----'

        ELSE

            IF (verbose_level .GE. 0) WRITE (*, *) '----- 2D SIMULATION -----'

        END IF

        ! Exactly one continuous carrier is supported by the current state layout.
        ! Gas may contain several gas species, but not a transported liquid phase.

        IF (lava_flag .AND. (gas_flag .OR. liquid_flag)) THEN
            ERROR STOP 'LAVA_FLAG requires GAS_FLAG=F and LIQUID_FLAG=F'

        END IF

        IF ((.NOT. liquid_flag) .AND. (.NOT. gas_flag) .AND. (.NOT. lava_flag)) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
            WRITE (*, *) 'One of these parameters must be set to .TRUE.'
            WRITE (*, *) 'LIQUID_FLAG', liquid_flag
            WRITE (*, *) 'GAS_FLAG', liquid_flag
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        ! Read mass-exchange process values before transport validation.
        ! Resolve source configurations before validating material-dependent coefficients.
        CALL read_mass_exchange_parameters(input_unit,source_input_error)
        IF (LEN_TRIM(source_input_error)>0) ERROR STOP TRIM(source_input_error)
        CALL read_interlayer_parameters(input_unit,source_input_error)
        IF (LEN_TRIM(source_input_error)>0) ERROR STOP TRIM(source_input_error)

        ! ------- READ gas_transport_parameters NAMELIST --------------------------

        READ (input_unit, gas_transport_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            REWIND (input_unit)

        END IF

        IF (.NOT. finite_input_value(T_ambient) .OR. T_ambient .LE. 0.0_wp) THEN
            WRITE (*, *) 'ERROR: invalid T_AMBIENT in GAS_TRANSPORT_PARAMETERS; require finite positive T_AMBIENT.'
            STOP
        END IF

        IF (sp_heat_a .EQ. -1.0_wp) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'SP_HEAT_a =', sp_heat_a
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        IF (sp_gas_const_a .EQ. -1.0_wp) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'SP_GAS_CONST_a =', sp_gas_const_a
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        IF (sutherland_flag) THEN

            IF (Tref_Suth .EQ. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'Tref_Suth =', Tref_Suth
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (muRef_Suth .EQ. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'muRef_Suth =', muRef_Suth
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (S_mu .EQ. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'S_mu =', S_mu
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (kin_visc_a .NE. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'KIN_VISC_CONST_A =', kin_visc_a
                WRITE (*, *) 'sutherland_flag =', sutherland_flag
                WRITE (*, *) 'Please check the input file'
                WRITE (*, *) 'KIN_VISC_CONST_a should no be given'
                STOP

            END IF

            IF (.NOT.ALL(finite_input_value([Tref_Suth,muRef_Suth,S_mu,pres,sp_gas_const_a])))                         &
                ERROR STOP 'Nonfinite gas transport coefficients'
            IF (Tref_Suth<=0.0_wp .OR. muRef_Suth<=0.0_wp .OR. S_mu<0.0_wp .OR.                                        &
                pres<=0.0_wp .OR. sp_gas_const_a<=0.0_wp) ERROR STOP 'Invalid gas transport coefficients'

            dyn_visc_c = sutherland_viscosity(T_ambient,muRef_Suth,Tref_Suth,S_mu)

            rho_a = pres/(sp_gas_const_a*T_ambient)

            kin_visc_c = dyn_visc_c/rho_a

            WRITE (*, *) 'kinematic viscosity at ambient conditions =', kin_visc_c

        ELSE

            IF (Tref_Suth .NE. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'Tref_Suth =', Tref_Suth
                WRITE (*, *) 'It should not be defined when SUTHERLAND_FLAG = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (muRef_Suth .NE. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'muRef_Suth =', muRef_Suth
                WRITE (*, *) 'It should not be defined when SUTHERLAND_FLAG = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (S_mu .NE. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'S_mu =', S_mu
                WRITE (*, *) 'It should not be defined when SUTHERLAND_FLAG = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (kin_visc_a .EQ. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'KIN_VISC_CONST_a =', kin_visc_a
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (gas_flag) THEN

                IF (VERBOSE_LEVEL .GE. 0) THEN

                    WRITE (*, *) 'CARRIER PHASE: gas'
                    WRITE (*, *) 'Carrier phase kinematic viscosity:', kin_visc_a

                END IF

                kin_visc_c = kin_visc_a

            END IF

        END IF

        IF (ANY(sp_heat_g(1:n_add_gas) .EQ. -1.0_wp)) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'SP_HEAT_G =', sp_heat_g(1:n_solid)
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        IF (ANY(sp_gas_const_g(1:n_add_gas) .EQ. -1.0_wp)) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'SP_GAS_CONST_G =', sp_gas_const_g(1:n_add_gas)
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        ! Each additional species has an explicitly selected pure-gas transport law.
        ! No species identity is inferred from a rounded thermodynamic gas constant.
        IF (gas_flag .AND. sutherland_flag) THEN
            IF (.NOT.ALL(finite_input_value(sp_gas_const_g)) .OR. ANY(sp_gas_const_g<=0.0_wp))                         &
                ERROR STOP 'Invalid SP_GAS_CONST_G for variable gas viscosity'

            DO i=1,n_add_gas
                gas_viscosity_model(i)=uppercase_source_text(ADJUSTL(gas_viscosity_model(i)))
                SELECT CASE(TRIM(gas_viscosity_model(i)))
                CASE('H2O','CO2')
                CASE DEFAULT
                    ERROR STOP 'GAS_VISCOSITY_MODEL must be H2O or CO2 for every additional gas'
                END SELECT
            END DO
        END IF

        xg_bcW(1:n_add_gas)%flag = -1
        xg_bcE(1:n_add_gas)%flag = -1
        xg_bcS(1:n_add_gas)%flag = -1
        xg_bcN(1:n_add_gas)%flag = -1


        IF (pres .EQ. -1.0_wp) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'pres =', pres
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            inv_pres = 1.0_wp/pres

        END IF

        IF ((.NOT. gas_flag) .AND. (liquid_flag .AND. mass_exchange_l1%entrainment%flag)) THEN

            WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'LIQUID_FLAG', liquid_flag
            WRITE (*, *) 'ENTRAINMENT_FLAG =', mass_exchange_l1%entrainment%flag
            WRITE (*, *) 'Please check the input file'
            STOP

        END IF

        rho_a_amb = pres/(sp_gas_const_a*T_ambient)

        IF (verbose_level .GE. 0) THEN

            WRITE (*, *) 'Ambient density = ', rho_a_amb, ' (kg/m3)'

        END IF

        IF (sea_mass_removal_flag .AND. mass_exchange_l1%vaporization%liquid_vaporization_flag) THEN
            CALL fatal_error('Sea mass removal and liquid vaporization cannot both be enabled')
        END IF
        IF ((sea_mass_removal_flag .OR. mass_exchange_l1%vaporization%liquid_vaporization_flag) .AND. &
            water_level==-1.0E7_wp) THEN
            CALL fatal_error('WATER_LEVEL is required when a sea process is enabled')
        END IF

        IF (mass_exchange_l1%vaporization%liquid_vaporization_flag) THEN

            IF (.NOT. gas_flag) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'liquid_vaporization_flag =', mass_exchange_l1%vaporization%liquid_vaporization_flag
                WRITE (*, *) 'This flag can be set to .TRUE. only when gas_flag = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (n_add_gas .LT. 1) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'liquid_vaporization_flag =', mass_exchange_l1%vaporization%liquid_vaporization_flag
                WRITE (*, *) 'This flag can be set to .TRUE. only when n_add_gas > 1 '
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (sutherland_flag) THEN
                IF (gas_viscosity_model(1)/='H2O') ERROR STOP 'Steam generation requires H2O as the first gas'
            END IF

            IF ((mass_exchange_l1%vaporization%gamma_steam .LT. 0.0_wp) .OR. &
                (mass_exchange_l1%vaporization%gamma_steam .GT. 1.0_wp)) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'gamma_steam =', mass_exchange_l1%vaporization%gamma_steam
                WRITE (*, *) 'Specify a value between 0 and 1'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (water_level .EQ. -1.0E7_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'water_level =', water_level
                WRITE (*, *) 'Specify a value when LIQUID_VAPORIZATION_FLAG = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                IF (.NOT. mass_exchange_l1%vaporization%liquid_vaporization_flag .AND. .NOT. sea_mass_removal_flag) THEN

                    WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                    WRITE (*, *) 'water_level =', water_level
                    WRITE (*, *) 'liquid_vaporization_flag =', mass_exchange_l1%vaporization%liquid_vaporization_flag
                    WRITE (*, *) 'Specify a value only when GAS_VAPORIZATION_FLAG = T'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

            END IF

        ELSE

            IF (mass_exchange_l1%vaporization%gamma_steam .NE. -1.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist GAS_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'gamma_steam =', mass_exchange_l1%vaporization%gamma_steam
                WRITE (*, *) 'Specify a value only when GAS_VAPORIZATION_FLAG = T'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

        END IF

        n_vars = 4

        IF (gas_flag) n_vars = n_vars + n_add_gas

        ! ----------- READ stochastic_parameters NAMELIST --------------------------

        CALL read_stochastic_layer_configuration()
        n_stoch_vars=MERGE(1,0,stochastic_l1%stochastic_transport_flag .OR. &
            stochastic_l2%stochastic_transport_flag)
        n_vars=n_vars+n_stoch_vars

        ! The canonical single-layer Darcy NAMELIST is selected exactly once.
        n_pore_legacy=0
        n_pore_l1=0
        n_pore_l2=0
        REWIND(input_unit)
        DO
            READ(input_unit,'(A)',IOSTAT=ios) pore_line
            IF (ios<0) EXIT
            IF (ios/=0) CALL fatal_error('Unable to scan pore-pressure namelists')
            pore_line=uppercase_source_text(ADJUSTL(pore_line))
            IF (INDEX(pore_line,'&PORE_PRESSURE_PARAMETERS')==1) n_pore_legacy=n_pore_legacy+1
            IF (INDEX(pore_line,'&PORE_PRESSURE_L1_PARAMETERS')==1) n_pore_l1=n_pore_l1+1
            IF (INDEX(pore_line,'&PORE_PRESSURE_L2_PARAMETERS')==1) n_pore_l2=n_pore_l2+1
        END DO
        REWIND(input_unit)
        IF (n_pore_l2/=0 .AND. n_layers/=2) &
                CALL fatal_error('PORE_PRESSURE_L2_PARAMETERS requires N_LAYERS=2')
        IF (n_pore_legacy+n_pore_l1>1) &
            CALL fatal_error('Duplicate L1 pore-pressure NAMELIST groups')
        IF (n_pore_l1==1) THEN
            READ(input_unit,NML=pore_pressure_l1_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('Invalid L1 pore-pressure NAMELIST')
            REWIND(input_unit)
        END IF
        IF (pore_pressure_l1%pore_pressure_flag) THEN
            IF (n_pore_legacy+n_pore_l1/=1) &
                CALL fatal_error('Provide exactly one PORE_PRESSURE_PARAMETERS or PORE_PRESSURE_L1_PARAMETERS')
            IF (n_pore_legacy==1) THEN
                READ(input_unit,NML=pore_pressure_parameters,IOSTAT=ios)
            ELSE
                ios=0 ! Typed L1 input was already read for activation.
            END IF
            IF (ios/=0) CALL fatal_error('ERROR: invalid L1 pore-pressure NAMELIST')
            REWIND(input_unit)
        ELSE
            IF (n_pore_legacy/=0) &
                CALL fatal_error('PORE_PRESSURE_PARAMETERS require PORE_PRESSURE_FLAG=T')
        END IF

        IF (n_layers==2 .AND. n_pore_l2==1) THEN
            READ(input_unit,NML=pore_pressure_l2_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('Invalid L2 pore-pressure NAMELIST')
            REWIND(input_unit)
        END IF

        n_pore_vars=MERGE(1,0,pore_pressure_l1%pore_pressure_flag .OR. &
            pore_pressure_l2%pore_pressure_flag)
        n_vars=n_vars+n_pore_vars

        ! Layer rheology must be read for gas, liquid and lava carriers.
        ! Select the input form once and reject duplicates before reading.
        ! This also detects malformed namelists (IOSTAT alone cannot distinguish
        ! an absent group from an invalid group).
        n_rheology_legacy=0
        n_rheology_l1=0
        n_rheology_l2=0
        REWIND(input_unit)
        DO
            READ(input_unit,'(A)',IOSTAT=ios) rheology_line
            IF (ios<0) EXIT
            IF (ios/=0) CALL fatal_error('Unable to scan rheology namelists')
            rheology_line=uppercase_source_text(ADJUSTL(rheology_line))
            IF (INDEX(rheology_line,'&RHEOLOGY_PARAMETERS')==1) n_rheology_legacy=n_rheology_legacy+1
            IF (INDEX(rheology_line,'&RHEOLOGY_L1_PARAMETERS')==1) n_rheology_l1=n_rheology_l1+1
            IF (INDEX(rheology_line,'&RHEOLOGY_L2_PARAMETERS')==1) n_rheology_l2=n_rheology_l2+1
        END DO
        REWIND(input_unit)
        IF (n_layers==1 .AND. n_rheology_l2/=0) &
            CALL fatal_error('RHEOLOGY_L2_PARAMETERS requires N_LAYERS=2')
        IF (n_layers==2 .AND. (n_rheology_legacy/=0 .OR. n_rheology_l1/=1 .OR. n_rheology_l2/=1)) &
            CALL fatal_error('N_LAYERS=2 requires RHEOLOGY_L1_PARAMETERS and RHEOLOGY_L2_PARAMETERS')
        IF (rheology_flag) THEN
            IF (n_rheology_legacy+n_rheology_l1/=1)                                                                    &
                CALL fatal_error('Provide exactly one RHEOLOGY_PARAMETERS or RHEOLOGY_L1_PARAMETERS')
            IF (n_rheology_legacy==1) THEN
                READ(input_unit,NML=rheology_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('ERROR: problem with namelist RHEOLOGY_PARAMETERS')
            ELSE
                READ(input_unit,NML=rheology_l1_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('ERROR: problem with namelist RHEOLOGY_L1_PARAMETERS')
            END IF
            ! Check the actual layer configuration immediately after NAMELIST input,
            ! before source scheduling and model-specific coefficient validation.
            ! A missing model must not silently fall through as the default 'none'.
            IF (TRIM(rheology_l1%rheology_model)=='none') THEN
                CALL fatal_error('RHEOLOGY_FLAG is true but no L1 rheology model was read')
            END IF
            REWIND(input_unit)
            ! Scheduling metadata is consumed before rheology coefficient checks.
        END IF

        IF (n_layers==2) THEN
            READ(input_unit,NML=rheology_l2_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('Invalid RHEOLOGY_L2_PARAMETERS')
            REWIND(input_unit)
        END IF

        ! ------- READ phase-specific carrier transport parameters ------------------

        IF (liquid_flag .OR. lava_flag) THEN

            IF (lava_flag) THEN
                READ (input_unit, lava_transport_parameters, IOSTAT=ios)
            ELSE
                READ (input_unit, liquid_transport_parameters, IOSTAT=ios)
            END IF

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                IF (lava_flag) THEN
                    WRITE (*, *) 'ERROR: problem with namelist LAVA_TRANSPORT_PARAMETERS'
                    WRITE (*, lava_transport_parameters)
                ELSE
                    WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                    WRITE (*, liquid_transport_parameters)
                END IF
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                REWIND (input_unit)

            END IF

            IF (sp_heat_l .LE. 0.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'SP_HEAT_L =', sp_heat_l
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (rho_l .LE. 0.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'RHO_L =', rho_l
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                inv_rho_l = 1.0_wp/rho_l

            END IF

            IF (mass_exchange_l1%carrier_liquid_loss%loss_rate .LT. 0.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'LOSS_RATE =', mass_exchange_l1%carrier_liquid_loss%loss_rate
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (liquid_flag) THEN

                IF (kin_visc_l .EQ. -1.0_wp) THEN

                    IF ((TRIM(rheology_l1%rheology_model) .NE. 'lahar') .AND.                                          &
                        (TRIM(rheology_l1%rheology_model) .NE. 'lava')) THEN

                        WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'KIN_VISC_L =', kin_visc_l
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    IF (TRIM(rheology_l1%rheology_model) .EQ. 'lahar') THEN

                        WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'KIN_VISC_L =', kin_visc_l
                        WRITE (*, *) 'Viscosity already is computed by REHOLOGY MODEL=4'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (TRIM(rheology_l1%rheology_model) .EQ. 'lava') THEN

                        WRITE (*, *) 'ERROR: problem with namelist LIQUID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'KIN_VISC_L =', kin_visc_l
                        WRITE (*, *) 'Viscosity already is computed by REHOLOGY MODEL=3'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                END IF

                IF (verbose_level .GE. 0) THEN

                    WRITE (*, *) 'CARRIER PHASE: liquid'
                    WRITE (*, *) 'Carrier phase kinematic viscosity:', kin_visc_l

                END IF

                kin_visc_c = kin_visc_l

            END IF

        END IF

        IF (lava_flag .AND. verbose_level .GE. 0) WRITE (*, *) 'CARRIER PHASE: lava'

        ! The shared substrate and its erodible fractions are read once per simulation.
        READ (input_unit, substrate_parameters, IOSTAT=ios)
        IF (ios/=0) CALL fatal_error('Invalid SUBSTRATE_PARAMETERS namelist')
        REWIND (input_unit)

        ! ------- READ solid_transport_parameters NAMELIST --------------------------

        ALLOCATE (erodible_init(comp_cells_x, comp_cells_y))

        erodible_init(:, :) = 0.0E+0_wp

        read_solid: IF (n_solid .GE. 1) THEN

            READ (input_unit, solid_transport_parameters, IOSTAT=ios)

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'Please check the input file'
                WRITE (*, solid_transport_parameters)
                STOP

            ELSE

                REWIND (input_unit)

            END IF


            ! ------- PARTICLE_DISTRIBUTION_PARAMETERS (optional) --------------------
            ! If present, compute DIAM_S, RHO_S and ALPHAS_SOURCE from a classical
            ! fractal weight distribution plus a sigmoid density law.
            READ (input_unit, particle_distribution_parameters, IOSTAT=ios)
            REWIND (input_unit)

            IF (ios .EQ. 0) THEN

                particle_distribution_flag = .TRUE.

                IF (fractal_dim .LE. 0.0_wp) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'FRACTAL_DIM must be > 0'
                    STOP

                END IF

                IF (alphas_source_total .LE. 0.0_wp) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'ALPHAS_SOURCE_TOTAL must be > 0'
                    STOP

                END IF

                IF (diam_min .LE. 0.0_wp .OR. diam_max .LE. 0.0_wp) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'DIAM_MIN and DIAM_MAX must be > 0'
                    STOP

                END IF

                IF (diam_min .GE. diam_max) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'DIAM_MIN must be < DIAM_MAX'
                    STOP

                END IF

                IF (rho_s_min .LE. 0.0_wp .OR. rho_s_max .LE. 0.0_wp) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'RHO_S_MIN and RHO_S_MAX must be > 0'
                    STOP

                END IF

                IF (rho_s_min .GE. rho_s_max) THEN
                    WRITE (*, *) 'ERROR: PARTICLE_DISTRIBUTION_PARAMETERS'
                    WRITE (*, *) 'RHO_S_MIN must be < RHO_S_MAX'
                    STOP

                END IF

                BLOCK
                    REAL(wp) :: log_min, log_max, log_step, log_ctr
                    REAL(wp), ALLOCATABLE :: w_frac(:), v_unnorm(:)
                    REAL(wp) :: total_w, total_v
                    INTEGER :: i_s

                    log_min = LOG(diam_min)
                    log_max = LOG(diam_max)
                    log_step = (log_max - log_min) / REAL(n_solid, wp)
                    ALLOCATE(w_frac(n_solid), v_unnorm(n_solid))
                    total_w = 0.0_wp

                    DO i_s = 1, n_solid
                        log_ctr = log_min + (REAL(i_s, wp) - 0.5_wp) * log_step
                        diam_s(i_s) = EXP(log_ctr)
                        rho_s(i_s) = rho_s_min + (rho_s_max - rho_s_min) /                                             &
                                (1.0_wp + EXP(-sigmoid_k * (log_ctr - LOG(sigmoid_d0))))
                        w_frac(i_s) = diam_s(i_s) ** (3.0_wp - fractal_dim)
                        total_w = total_w + w_frac(i_s)

                    END DO

                    w_frac = w_frac / total_w
                    total_v = 0.0_wp

                    DO i_s = 1, n_solid
                        v_unnorm(i_s) = w_frac(i_s) / rho_s(i_s)
                        total_v = total_v + v_unnorm(i_s)

                    END DO

                    DO i_s = 1, n_solid
                        alphas_source(i_s) = v_unnorm(i_s) / total_v * alphas_source_total

                    END DO

                    IF (verbose_level .GE. 0) THEN
                        WRITE (*, *) 'PARTICLE_DISTRIBUTION_PARAMETERS applied'
                        WRITE (*, *) '  DIAM_S =', diam_s(1:n_solid)
                        WRITE (*, *) '  RHO_S =', rho_s(1:n_solid)
                        WRITE (*, *) '  ALPHAS_SOURCE =', alphas_source(1:n_solid)

                    END IF

                    DEALLOCATE(w_frac, v_unnorm)

                END BLOCK

            ELSE
                particle_distribution_flag = .FALSE.

            END IF

            IF (ANY(rho_s(1:n_solid) .EQ. -1.0_wp)) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'RHO_s =', rho_s(1:n_solid)
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (ANY(diam_s(1:n_solid) .EQ. -1.0_wp)) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'DIAM_s =', diam_s(1:n_solid)
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (ANY((sphericity_s(1:n_solid) .LE. 0.0_wp) .OR.                                                         &
                        (sphericity_s(1:n_solid) .GT. 1.0_wp))) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'Sphericity must be between 0 (exclusive) and 1 (inclusive)'
                WRITE (*, *) 'SPHERICITY_S =', sphericity_s(1:n_solid)
                WRITE (*, *) 'Default value is 1.0 (perfect sphere)'
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (ANY(sp_heat_s(1:n_solid) .EQ. -1.0_wp)) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'SP_HEAT_S =', sp_heat_s(1:n_solid)
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (vonK .LE. 0.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'VONK =', vonK
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF

            IF (mass_exchange_l1%erosion%coefficient .LT. 0.0_wp) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'EROSION_COEFF =', mass_exchange_l1%erosion%coefficient
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                IF (mass_exchange_l1%erosion%coefficient .EQ. 0.0_wp) THEN

                    substrate%erodible_porosity = 0.0_wp
                    ! derived from erodible_porosity; without this it stays
                    ! undefined and is still used by the deposition and
                    ! continuous-phase loss terms
                    coeff_porosity = 0.0_wp
                    erodible_fract(1:n_solid) = 1.0_wp/n_solid
                    substrate%T_ground = 300.0_wp

                ELSE

                    IF ((substrate%erodible_porosity .LT. 0.0_wp) .OR. &
                        (substrate%erodible_porosity .GT. 1.0_wp)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'erodible_porosity =', substrate%erodible_porosity
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    coeff_porosity = substrate%erodible_porosity/(1.0_wp - substrate%erodible_porosity)

                    read_erodible_fract: IF (n_solid .EQ. 1) THEN

                        erodible_fract(1) = 1.0_wp

                    ELSE

                        IF (ANY(erodible_fract(1:n_solid) .LT. 0.0_wp)) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ',                                              &
                                'SOLID_TRANSPORT_PARAMETERS'
                            WRITE (*, *) 'ERODIBLE_FRACT =', erodible_fract(1:n_solid)
                            WRITE (*, *) 'Please check the input file'
                            STOP

                        ELSE

                            IF (SUM(erodible_fract(1:n_solid)) .NE. 1.0_wp) THEN

                                WRITE (*, *) 'WARNING: sum of ERODIBLE_FRACT not 1:',                                  &
                                SUM(erodible_fract(1:n_solid))

                                erodible_fract(1:n_solid) = erodible_fract(1:n_solid)/                                 &
                                                                    SUM(erodible_fract(1:n_solid))

                            END IF

                        END IF

                        WRITE (*, *) 'Absolute fractions of solide phases in erodible layer:'
                        WRITE (*, *) erodible_fract*(1.0_wp - substrate%erodible_porosity)

                    END IF read_erodible_fract

                    IF (substrate%T_ground .LT. 0.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'substrate%T_ground =', substrate%T_ground
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                END IF

            END IF

            IF (substrate%erodible_deposit_flag) THEN

                IF (substrate%T_ground .GT. 0.0_wp) THEN

                    WRITE (*, *) 'WARNING: substrate%T_ground NOT USED'
                    WRITE (*, *) 'Temperature of erodible layer is set equal to'
                    WRITE (*, *) 'that of the flow'

                END IF

            END IF

            check_erodible_file: IF (TRIM(substrate%erodible_file) .EQ. '') THEN

                IF (substrate%initial_erodible_thickness .GE. 0.0_wp) THEN

                    IF (mass_exchange_l1%erosion%coefficient .EQ. 0.0_wp) THEN

                        WRITE (*, *) 'WARNING: erodible_file not used'
                        WRITE (*, *) 'erosion_coeff = ', mass_exchange_l1%erosion%coefficient

                        erodible_init(:, :) = 0.0E+0_wp

                    ELSE

                        erodible_init(:, :) = substrate%initial_erodible_thickness

                        WRITE (*, *) 'Initial thickness of erodible layer',                                            &
                            substrate%initial_erodible_thickness

                    END IF

                ELSE

                    erodible_init(:, :) = 0.0E+0_wp

                    IF (verbose_level .GE. 0.0_wp) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: no file defined for erobile layer'
                        WRITE (*, *) 'WARNING: no initial thickness for erobile layer'
                        WRITE (*, *) 'Initial erodible thickness set to 0'
                        WRITE (*, *)

                    END IF

                END IF

            ELSE

                IF (substrate%initial_erodible_thickness .GE. 0.0_wp) THEN

                    WRITE (*, *) 'WARNING: initial_erodible_thicknes not used'

                END IF

                IF (mass_exchange_l1%erosion%coefficient .EQ. 0.0_wp) THEN

                    WRITE (*, *) 'WARNING: erodible_file not used'
                    WRITE (*, *) 'erosion_coeff = ', mass_exchange_l1%erosion%coefficient

                    erodible_init(:, :) = 0.0E+0_wp

                ELSE

                    IF (verbose_level .GE. 0.0_wp) THEN

                        WRITE (*, *) 'Maximum thick. for erosion read from : ',                                        &
                            TRIM(substrate%erodible_file)

                    END IF

                    CALL read_erodible

                END IF

            END IF check_erodible_file


            IF ((maximum_solid_packing .LE. 0.0_wp) .OR.                                                               &
                    (maximum_solid_packing .GE. 1.0_wp)) THEN

                WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                WRITE (*, *) 'MAXIMUM_SOLID_PACKING =', maximum_solid_packing
                WRITE (*, *) 'Please check the input file'
                STOP

            END IF


            IF (mass_exchange_l1%deposition%settling_flag) THEN

                IF (mass_exchange_l1%deposition%collective_settling_flag) THEN

                    IF (mass_exchange_l1%deposition%A_drag .EQ. -1.0_wp) THEN
                        WRITE (*, *) 'ERROR: A_DRAG must be supplied when COLLECTIVE_SETTLING_FLAG = T'
                        STOP

                    END IF

                    IF (mass_exchange_l1%deposition%B_drag .EQ. -1.0_wp) THEN
                        WRITE (*, *) 'ERROR: B_DRAG must be supplied when COLLECTIVE_SETTLING_FLAG = T'
                        STOP

                    END IF

                    IF (verbose_level .GE. 0) WRITE (*, *)                                                             &
                        'Settling: collective drag law, A_DRAG/B_DRAG =', &
                        mass_exchange_l1%deposition%A_drag, mass_exchange_l1%deposition%B_drag
                ELSE
                    IF (verbose_level .GE. 0) WRITE (*, *)                                                             &
                        'Settling: original Schiller-Naumann drag law'

                END IF

            END IF

            ! If alpha_trans was provided earlier in the pore-pressure namelist,
            ! ensure it does not exceed the maximum solid packing read here.

            IF (maximum_solid_packing .LT. pore_pressure_l1%alpha_trans) THEN
                WRITE (*, *) 'ERROR: inconsistency between SOLID_TRANSPORT and PORE_PRESSURE parameters'
                WRITE (*, *) 'maximum_solid_packing =', maximum_solid_packing
                WRITE (*, *) 'alpha_trans =', pore_pressure_l1%alpha_trans
                WRITE (*, *) 'Please check that MAXIMUM_SOLID_PACKING >= ALPHA_TRANS'
                STOP

            END IF

        END IF read_solid

        n_vars = n_vars + n_solid
        n_eqns = n_vars

        ! The canonical indices are required by inlet-state construction below.
        ! Configure them as soon as all component counts are known, rather than
        ! waiting for simulation initialization or restart input.
        CALL configure_canonical_state_indices()

        WRITE (*, *) 'Model variables = ', n_vars

        xs_bcW(1:n_solid)%flag = -1
        xs_bcE(1:n_solid)%flag = -1
        xs_bcS(1:n_solid)%flag = -1
        xs_bcN(1:n_solid)%flag = -1


        ALLOCATE (bcW(n_vars,n_layers), bcE(n_vars,n_layers), bcS(n_vars,n_layers), bcN(n_vars,n_layers))

        bcW(1:n_vars,1)%flag = -1
        bcE(1:n_vars,1)%flag = -1
        bcS(1:n_vars,1)%flag = -1
        bcN(1:n_vars,1)%flag = -1

        ALLOCATE (inv_rho_s(n_solid))

        ALLOCATE (alphas_init(n_solid))

        inv_rho_s(1:n_solid) = 1.0_wp/rho_s(1:n_solid)

        IF ((alphastot_min .LT. 0.0_wp) .OR. (alphastot_min .GE. 1.0_wp)) THEN

            WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
            WRITE (*, *) 'alphastot_min should be >0 and <1'
            WRITE (*, *) 'alphastot_min =', alphastot_min
            STOP

        ELSEIF (alphastot_min .EQ. 0.0_wp) THEN

            WRITE (*, *) 'WARNING: minimum total solid fraction = 0'

        END IF

        IF (restart) THEN

            ! Select exactly one L1 spelling, as for the other layer NAMELIST groups.
            n_restart_base=0
            n_restart_l1=0
            n_restart_l2=0
            REWIND(input_unit)
            DO
                READ(input_unit,'(A)',IOSTAT=ios) restart_line
                IF (ios<0) EXIT
                IF (ios/=0) CALL fatal_error('Unable to scan restart NAMELIST groups')
                restart_line=uppercase_source_text(ADJUSTL(restart_line))
                IF (INDEX(restart_line,'&RESTART_PARAMETERS')==1) n_restart_base=n_restart_base+1
                IF (INDEX(restart_line,'&RESTART_L1_PARAMETERS')==1) n_restart_l1=n_restart_l1+1
                IF (INDEX(restart_line,'&RESTART_L2_PARAMETERS')==1) n_restart_l2=n_restart_l2+1
            END DO
            REWIND(input_unit)
            IF (n_restart_base+n_restart_l1/=1) &
                CALL fatal_error('Provide exactly one RESTART_PARAMETERS or RESTART_L1_PARAMETERS')
            IF (n_layers==1 .AND. n_restart_l2/=0) &
                CALL fatal_error('RESTART_L2_PARAMETERS requires N_LAYERS=2')
            IF (n_restart_base==1) THEN
                READ(input_unit,NML=restart_parameters,IOSTAT=ios)
            ELSE
                READ(input_unit,NML=restart_l1_parameters,IOSTAT=ios)
            END IF
            IF (ios/=0) CALL fatal_error('Invalid L1 restart NAMELIST')
            REWIND(input_unit)

            IF (n_restart_files<1 .OR. n_restart_files>SIZE(restart_files)) &
                CALL fatal_error('Invalid L1 N_RESTART_FILES')
            DO i_file=1,n_restart_files
                IF (TRIM(restart_files(i_file))=='') CALL fatal_error('Missing L1 RESTART_FILES entry')
            END DO
            IF (ANY(restart_files(n_restart_files+1:)/='')) &
                CALL fatal_error('L1 RESTART_FILES exceeds N_RESTART_FILES')
            IF (n_restart_files>1 .AND. ANY(restart_files(1:n_restart_files)=='NONE')) &
                CALL fatal_error('NONE must be the sole file in a layer restart group')

            restart_file=restart_files(1)
            IF (TRIM(restart_file)=='NONE') THEN
                check_file='asc'
            ELSE
                dot_idx=SCAN(TRIM(restart_file),'.',.TRUE.)
                IF (dot_idx==0) CALL fatal_error('Missing L1 restart filename extension')
                check_file=restart_file(dot_idx+1:dot_idx+3)
            END IF

            IF (n_layers==2 .AND. check_file/='bin') THEN
                IF (n_restart_base/=0) &
                    CALL fatal_error('N_LAYERS=2 requires RESTART_L1_PARAMETERS for text initialization')
                IF (n_restart_l2/=1) &
                    CALL fatal_error('N_LAYERS=2 requires RESTART_L2_PARAMETERS for text initialization')
                READ(input_unit,NML=restart_l2_parameters,IOSTAT=ios)
                IF (ios/=0) CALL fatal_error('Invalid RESTART_L2_PARAMETERS')
                REWIND(input_unit)
                IF (n_restart_files_l2<1 .OR. n_restart_files_l2>SIZE(restart_files_l2)) &
                    CALL fatal_error('Invalid L2 N_RESTART_FILES_L2')
                DO i_file=1,n_restart_files_l2
                    IF (TRIM(restart_files_l2(i_file))=='') CALL fatal_error('Missing L2 RESTART_FILES_L2 entry')
                END DO
                IF (ANY(restart_files_l2(n_restart_files_l2+1:)/='')) &
                    CALL fatal_error('L2 RESTART_FILES_L2 exceeds N_RESTART_FILES_L2')
                IF (n_restart_files_l2>1 .AND. ANY(restart_files_l2(1:n_restart_files_l2)=='NONE')) &
                    CALL fatal_error('NONE must be the sole file in a layer restart group')
                IF (TRIM(restart_file)=='NONE') THEN
                    restart_file=restart_files_l2(1)
                    IF (TRIM(restart_file)=='NONE') THEN
                        check_file='asc'
                    ELSE
                        dot_idx=SCAN(TRIM(restart_file),'.',.TRUE.)
                        IF (dot_idx==0) CALL fatal_error('Missing L2 restart filename extension')
                        check_file=restart_file(dot_idx+1:dot_idx+3)
                    END IF
                END IF
            ELSEIF (n_restart_l2/=0) THEN
                CALL fatal_error('RESTART_L2_PARAMETERS is not used for binary checkpoint initialization')
            END IF

            IF (check_file=='asc') THEN
                ! Each input group describes a list of releases belonging to one layer.
                DO layer=1,n_layers
                    n_active_files=n_restart_files
                    IF (layer==2) n_active_files=n_restart_files_l2
                    DO i_file=1,n_active_files
                        IF (layer==1) THEN
                            restart_file=restart_files(i_file)
                        ELSE
                            restart_file=restart_files_l2(i_file)
                        END IF
                        IF (TRIM(restart_file)=='NONE') CYCLE
                        dot_idx=SCAN(TRIM(restart_file),'.',.TRUE.)
                        IF (dot_idx==0) CALL fatal_error('Missing primitive raster extension')
                        IF (TRIM(restart_file(dot_idx+1:))/='asc') &
                            CALL fatal_error('Mixed primitive and conservative restart files')
                    END DO
                END DO
                IF (n_layers==2) THEN
                    ! A shared coupled state cannot yet defer each layer independently.
                    IF (ANY(release_time(1:n_restart_files)/=0.0_wp) .OR. &
                        ANY(release_time_l2(1:n_restart_files_l2)/=0.0_wp)) &
                        CALL fatal_error('Two-layer delayed release needs layer-local activation; not implemented')
                END IF

                ! Choose one name for the same authoritative L1 primitive values.
                n_initial_base=0
                n_initial_l1=0
                n_initial_l2=0
                REWIND(input_unit)
                DO
                    READ(input_unit,'(A)',IOSTAT=ios) initial_line
                    IF (ios<0) EXIT
                    IF (ios/=0) CALL fatal_error('Unable to scan initial NAMELIST groups')
                    initial_line=uppercase_source_text(ADJUSTL(initial_line))
                    IF (INDEX(initial_line,'&INITIAL_PARAMETERS')==1) n_initial_base=n_initial_base+1
                    IF (INDEX(initial_line,'&INITIAL_L1_PARAMETERS')==1) n_initial_l1=n_initial_l1+1
                    IF (INDEX(initial_line,'&INITIAL_L2_PARAMETERS')==1) n_initial_l2=n_initial_l2+1
                END DO
                REWIND(input_unit)
                IF (n_initial_base+n_initial_l1/=1) &
                    CALL fatal_error('Provide exactly one INITIAL_PARAMETERS or INITIAL_L1_PARAMETERS')
                IF (n_layers==1 .AND. n_initial_l2/=0) &
                    CALL fatal_error('INITIAL_L2_PARAMETERS requires N_LAYERS=2')
                IF (n_layers==2 .AND. (n_initial_base/=0 .OR. n_initial_l1/=1 .OR. n_initial_l2/=1)) &
                    CALL fatal_error('N_LAYERS=2 requires INITIAL_L1_PARAMETERS and INITIAL_L2_PARAMETERS')
                IF (n_initial_base==1) THEN
                    READ(input_unit,NML=initial_parameters,IOSTAT=ios)
                ELSE
                    READ(input_unit,NML=initial_l1_parameters,IOSTAT=ios)
                END IF
                IF (ios/=0) CALL fatal_error('Invalid initial L1 NAMELIST')
                REWIND(input_unit)

                IF (n_layers==2) THEN
                    READ(input_unit,NML=initial_l2_parameters,IOSTAT=ios)
                    IF (ios/=0) CALL fatal_error('Missing or invalid INITIAL_L2_PARAMETERS')
                    REWIND(input_unit)
                    IF (ANY(restart_files(1:n_restart_files)/='NONE')) THEN
                        IF (ANY(sed_vol_perc<0.0_wp) .OR. ANY(sed_vol_perc>100.0_wp) .OR. &
                            SUM(sed_vol_perc)>100.0_wp .OR. T_init<=0.0_wp) &
                            CALL fatal_error('Invalid L1 initial temperature or solid percentages')
                        alphas_init(1:n_solid)=0.01_wp*sed_vol_perc
                    ELSE
                        alphas_init(1:n_solid)=0.0_wp
                    END IF
                    IF (ANY(restart_files_l2(1:n_restart_files_l2)/='NONE')) THEN
                        IF (ANY(sed_vol_perc_l2<0.0_wp) .OR. ANY(sed_vol_perc_l2>100.0_wp) .OR. &
                            SUM(sed_vol_perc_l2)>100.0_wp .OR. T_init_l2<=0.0_wp) &
                            CALL fatal_error('Invalid L2 initial temperature or solid percentages')
                    END IF
                ELSE

                    IF ((ANY(sed_vol_perc(1:n_solid) .LT. 0.0_wp)) .OR.                                                &
                        (ANY(sed_vol_perc(1:n_solid) .GT. 100.0_wp)) .OR.                                              &
                        (SUM(sed_vol_perc(1:n_solid)) .GT. 100.0_wp)) THEN

                        WRITE (*, *) 'ERROR: invalid initial parameters'
                        WRITE (*, *) 'SED_VOL_PERC =', sed_vol_perc(1:n_solid)
                        STOP

                    END IF

                    alphas_init(1:n_solid) = 1.0E-2_wp*sed_vol_perc(1:n_solid)

                    IF (alphastot_min .GE. SUM(alphas_init(1:n_solid))) THEN

                        WRITE (*, *) 'IOSTAT=', ios
                        WRITE (*, *) 'ERROR: problem with namelist SOLID_TRANSPORT_PARAMETERS'
                        WRITE (*, *) 'alphastot_min should be < SUM(0.01*sed_vol_perc)'
                        WRITE (*, *) 'alphastot_min =', alphastot_min
                        WRITE (*, *) '0.01*SUM(sed_vol_perc) =', 0.01_wp*sed_vol_perc(1:n_solid)
                        STOP

                    END IF

                    IF (verbose_level .GE. 0) THEN

                        WRITE (*, *) 'INITIAL VOLUME FRACTION OF SOLIDS:', alphas_init

                    END IF

                    REWIND (input_unit)

                    IF (T_init .EQ. 0.0_wp) THEN

                        WRITE (*, *) 'ERROR: invalid initial parameters'
                        WRITE (*, *) 'T_init=', T_init
                        WRITE (*, *) 'Add T_init to INITIAL_PARAMETERS or INITIAL_L1_PARAMETERS'
                        STOP

                    END IF

                END IF
            ELSEIF (check_file=='q_2') THEN
                IF (n_layers==2) THEN
                    IF (release_time(1)/=0.0_wp .OR. release_time_l2(1)/=0.0_wp) &
                        CALL fatal_error('Conservative L1/L2 snapshots cannot have delayed release times')
                END IF
                IF (n_restart_files/=1 .OR. (n_layers==2 .AND. n_restart_files_l2/=1)) &
                    CALL fatal_error('Conservative text initialization requires one snapshot per layer')
                IF (INDEX(TRIM(restart_files(1)),'.q_2d')==0) &
                    CALL fatal_error('L1 conservative initialization requires a .q_2d file')
                IF (n_layers==2) THEN
                    IF (INDEX(TRIM(restart_files_l2(1)),'.q_2d')==0) &
                        CALL fatal_error('L2 conservative initialization requires a .q_2d file')
                END IF
            ELSEIF (check_file=='bin') THEN
                IF (n_restart_files/=1) CALL fatal_error('Binary checkpoint requires one file')
            ELSE
                CALL fatal_error('Unsupported restart input type')
            END IF
            restart_file=restart_files(1)
            IF (TRIM(restart_file)=='NONE') restart_file=restart_files_l2(1)
        END IF

        ! ------- READ numeric_parameters NAMELIST ----------------------------------

        ! Previous optional namelist reads may legitimately leave ios at end-of-file.
        ! Reposition the input and always update ios for this mandatory namelist.
        REWIND (input_unit)
        READ (input_unit, numeric_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist NUMERIC_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            REWIND (input_unit)

        END IF

        ! The first D18 executable mode is an entirely explicit STAGE partition.
        ! Reject mixed requests instead of silently retaining implicit evaluation.
        IF (LEN_TRIM(source_input_error)==0) THEN
            IF ((LEN_TRIM(rheology_l1%rheology_method)>0 .AND.                                                         &
                TRIM(rheology_l1%rheology_method)/='EXPLICIT' .AND.                                                    &
                TRIM(rheology_l1%rheology_method)/='NEWTON' .AND.                                                      &
                TRIM(rheology_l1%rheology_method)/='ANALYTIC') .OR.                                                    &
                (LEN_TRIM(thermal_l1%thermal_method)>0 .AND.                                                           &
                TRIM(thermal_l1%thermal_method)/='EXPLICIT' .AND.                                                      &
                TRIM(thermal_l1%thermal_method)/='NEWTON' .AND.                                                        &
                TRIM(thermal_l1%thermal_method)/='ANALYTIC') .OR.                                                      &
                (LEN_TRIM(pore_pressure_l1%pore_pressure_method)>0 .AND.                                               &
                TRIM(pore_pressure_l1%pore_pressure_method)/='EXPLICIT' .AND.                                          &
                TRIM(pore_pressure_l1%pore_pressure_method)/='NEWTON' .AND.                                            &
                TRIM(pore_pressure_l1%pore_pressure_method)/='ANALYTIC')) &
                source_input_error='D18 physical METHOD must be EXPLICIT, NEWTON or ANALYTIC'
            IF (rheology_l1%rheology_group<0 .OR. thermal_l1%thermal_group<0 .OR.                            &
                pore_pressure_l1%pore_pressure_group<0) &
                source_input_error='D18 physical GROUP must be nonnegative'
            IF (n_layers==2) THEN
                IF ((LEN_TRIM(rheology_l2%rheology_method)>0 .AND. &
                    TRIM(rheology_l2%rheology_method)/='EXPLICIT' .AND. &
                    TRIM(rheology_l2%rheology_method)/='NEWTON' .AND. &
                    TRIM(rheology_l2%rheology_method)/='ANALYTIC') .OR. &
                    (LEN_TRIM(pore_pressure_l2%pore_pressure_method)>0 .AND. &
                    TRIM(pore_pressure_l2%pore_pressure_method)/='EXPLICIT' .AND. &
                    TRIM(pore_pressure_l2%pore_pressure_method)/='NEWTON' .AND. &
                    TRIM(pore_pressure_l2%pore_pressure_method)/='ANALYTIC')) &
                    source_input_error='D18 physical METHOD must be EXPLICIT, NEWTON or ANALYTIC'
                IF (rheology_l2%rheology_group<0 .OR. pore_pressure_l2%pore_pressure_group<0) &
                    source_input_error='D18 physical GROUP must be nonnegative'
            END IF

        END IF

        IF (LEN_TRIM(source_input_error)>0) CALL fatal_error(TRIM(source_input_error))
        ! Reject unsupported tableaux here, before simulation workspace initialization.
        IF ((comp_cells_x .EQ. 1) .OR. (comp_cells_y .EQ. 1)) THEN
            max_cfl = 0.50_wp
        ELSE
            max_cfl = 0.25_wp

        END IF

        ! Configuration is validated once, outside cell/face loops. Omission
        ! retains the historical directional minimum; accept only named policies.
        SELECT CASE (TRIM(cfl_policy))
        CASE ('directional_min', 'combined')
            CONTINUE
        CASE DEFAULT
            CALL fatal_error('CFL_POLICY must be directional_min or combined')

        END SELECT

        IF (.NOT. finite_input_value(fr_blend_lower) .OR. .NOT. finite_input_value(fr_blend_upper)) THEN
            CALL fatal_error('FR_BLEND_LOWER and FR_BLEND_UPPER must be finite')
        END IF
        IF (fr_blend_lower < 0.0_wp .OR. fr_blend_upper <= fr_blend_lower) THEN
            CALL fatal_error('Expected 0 <= FR_BLEND_LOWER < FR_BLEND_UPPER')
        END IF

        SELECT CASE (TRIM(ADJUSTL(kt_trace_reconstruction)))
        CASE ('h_x', 'H_X')
            kt_trace_reconstruction = 'h_x'
        CASE ('eta_x', 'ETA_X')
            kt_trace_reconstruction = 'eta_x'
        CASE ('minmod', 'MINMOD')
            kt_trace_reconstruction = 'minmod'
        CASE ('froude_blend', 'FROUDE_BLEND', 'Froude_Blend')
            kt_trace_reconstruction = 'froude_blend'
        CASE ('froude_blend_isotropic', 'FROUDE_BLEND_ISOTROPIC', 'Froude_Blend_Isotropic')
            kt_trace_reconstruction = 'froude_blend_isotropic'
        CASE DEFAULT
            CALL fatal_error('KT_TRACE_RECONSTRUCTION must be h_x, eta_x, minmod, froude_blend or froude_blend_isotropic')

        END SELECT

        WRITE(*,'(A,A)') 'KT trace reconstruction: ',TRIM(kt_trace_reconstruction)

        ! Precisely -1 prescribes max_dt at the spatial-operator boundary.
        ! Output/final-time caps and the existing growth limiter still apply.
        IF ((cfl .NE. -1.0_wp) .AND.                                                                                   &
            ((cfl .GT. max_cfl) .OR. (cfl .LT. 0.0_wp))) THEN

            WRITE (*, *) 'WARNING: wrong value of cfl ', cfl
            WRITE (*, *) 'Choose a value between 0.0 and ', max_cfl
            WRITE (*, *) 'or precisely -1 for a prescribed MAX_DT'
            CALL fatal_error('CFL value outside the admissible interval')

        END IF

        IF (verbose_level .GE. 1) WRITE (*, *) 'Limiters', limiter(1:n_vars)


        IF ((MAXVAL(limiter(1:n_vars)) .GT. 7) .OR.                                                                    &
            (MINVAL(limiter(1:n_vars)) .LT. 0)) THEN

            WRITE (*, *) 'WARNING: wrong limiter ', limiter(1:n_vars)
            WRITE (*, *) 'Choose among: none, minmod,superbee,van_leer'
            STOP

        END IF

        ! Component mass fractions must be reconstructed with a monotone limiter.
        ! Options 5--7 are one-sided/centred slopes and can create material
        ! negative face compositions before the closure guard is applied.
        IF (MAXVAL(limiter(idx_solid_first:idx_solid_last)) .GT. 4 .OR.                                                &
            MAXVAL(limiter(idx_add_gas_first:idx_add_gas_last)) .GT. 4) THEN

            CALL fatal_error('mass fractions require limiter options 0 through 4')

        END IF

        IF (verbose_level .GE. 0) THEN
            WRITE (*, *) 'Linear reconstruction and b. c. applied to variables:'
            WRITE (*, *) 'h,hu,hv,T,mass fractions'

        END IF

        IF ((reconstr_coeff .GT. 1.0_wp) .OR. (reconstr_coeff .LT. 0.0_wp)) THEN

            WRITE (*, *) 'WARNING: wrong value of reconstr_coeff ', reconstr_coeff
            WRITE (*, *) 'Change the value between 0.0 and 1.0 in the input file'
            CALL fatal_error('reconstruction coefficient outside [0,1]')

        END IF

        ! A single-layer file must not contain any L2 boundary group, even on inactive axes.
        IF (n_layers==1) THEN
            READ (input_unit, west_l2_boundary_conditions, IOSTAT=ios_bc_l2)
            REWIND (input_unit)
            IF (ios_bc_l2==0) &
                CALL fatal_error('WEST_L2_BOUNDARY_CONDITIONS requires N_LAYERS=2')
            READ (input_unit, east_l2_boundary_conditions, IOSTAT=ios_bc_l2)
            REWIND (input_unit)
            IF (ios_bc_l2==0) &
                CALL fatal_error('EAST_L2_BOUNDARY_CONDITIONS requires N_LAYERS=2')
            READ (input_unit, south_l2_boundary_conditions, IOSTAT=ios_bc_l2)
            REWIND (input_unit)
            IF (ios_bc_l2==0) &
                CALL fatal_error('SOUTH_L2_BOUNDARY_CONDITIONS requires N_LAYERS=2')
            READ (input_unit, north_l2_boundary_conditions, IOSTAT=ios_bc_l2)
            REWIND (input_unit)
            IF (ios_bc_l2==0) &
                CALL fatal_error('NORTH_L2_BOUNDARY_CONDITIONS requires N_LAYERS=2')
        END IF

        ! One parsing and validation path for both layer-specific BC sets.
        DO layer=1,n_layers
            IF (layer==2) THEN
                h_bcW%flag=-1
                hu_bcW%flag=-1
                hv_bcW%flag=-1
                T_bcW%flag=-1
                xs_bcW%flag=-1
                xg_bcW%flag=-1
                xl_bcW%flag=-1
                stoch_bcW%flag=-1
                pore_bcW%flag=-1
                h_bcE%flag=-1
                hu_bcE%flag=-1
                hv_bcE%flag=-1
                T_bcE%flag=-1
                xs_bcE%flag=-1
                xg_bcE%flag=-1
                xl_bcE%flag=-1
                stoch_bcE%flag=-1
                pore_bcE%flag=-1
                h_bcS%flag=-1
                hu_bcS%flag=-1
                hv_bcS%flag=-1
                T_bcS%flag=-1
                xs_bcS%flag=-1
                xg_bcS%flag=-1
                xl_bcS%flag=-1
                stoch_bcS%flag=-1
                pore_bcS%flag=-1
                h_bcN%flag=-1
                hu_bcN%flag=-1
                hv_bcN%flag=-1
                T_bcN%flag=-1
                xs_bcN%flag=-1
                xg_bcN%flag=-1
                xl_bcN%flag=-1
                stoch_bcN%flag=-1
                pore_bcN%flag=-1
            END IF

            boundary_stochastic_enabled=stochastic_l1%stochastic_transport_flag
            boundary_pore_enabled=pore_pressure_l1%pore_pressure_flag
            IF (layer==2) THEN
                boundary_stochastic_enabled=stochastic_l2%stochastic_transport_flag
                boundary_pore_enabled=pore_pressure_l2%pore_pressure_flag
            END IF

            ! ------- READ boundary_conditions NAMELISTS --------------------------------

            IF (COMP_CELLS_X .GT. 1) THEN

                ! --------- West boundary conditions -------------------------------------

                IF (layer==1) THEN
                    READ (input_unit, west_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                    READ (input_unit, west_l1_boundary_conditions, IOSTAT=ios_bc_l1)
                    REWIND (input_unit)
                    IF (ios==0 .AND. ios_bc_l1==0) &
                        CALL fatal_error('Both WEST and WEST_L1 boundary namelists supplied')
                    IF (n_layers==2 .AND. ios==0) &
                        CALL fatal_error('N_LAYERS=2 requires explicit WEST_L1 boundary namelist')
                    IF (ios/=0) ios=ios_bc_l1
                ELSE
                    READ (input_unit, west_l2_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                END IF

                IF (ios .NE. 0) THEN

                    WRITE (*, *) 'IOSTAT=', ios
                    WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, west_boundary_conditions)
                    STOP

                ELSE

                    REWIND (input_unit)

                END IF

                IF ((h_bcW%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for h not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF (comp_cells_x .GT. 1) THEN

                    IF (hu_bcW%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hu not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                END IF

                IF (comp_cells_y .GT. 1) THEN

                    IF (hv_bcW%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hv not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    ELSE

                        hv_bcW%flag = 1
                        hv_bcW%value = 0.0_wp

                    END IF

                END IF

                IF (ANY(xs_bcW(1:n_solid)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for solid mass fractions not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xs_bcW'
                    WRITE (*, *) xs_bcW(1:n_solid)
                    STOP

                END IF

                IF (ANY(xg_bcW(1:n_add_gas)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for additional-gas mass fractions not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xg_bcW'
                    WRITE (*, *) xg_bcW(1:n_add_gas)
                    STOP

                END IF


                IF (boundary_stochastic_enabled) THEN

                    IF (ANY(stoch_bcW(1:n_stoch_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for stochastic variable not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'stoch_bcW'
                        WRITE (*, *) stoch_bcW(1:n_solid)
                        STOP

                    END IF

                END IF

                IF (boundary_pore_enabled) THEN

                    IF (ANY(pore_bcW(1:n_pore_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for pore pressure not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'pore_bcW'
                        WRITE (*, *) pore_bcW(1:n_solid)
                        STOP

                    END IF

                END IF

                IF (T_bcW%flag .EQ. -1) THEN

                    WRITE (*, *) 'ERROR: problem with namelist WEST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for temperature not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                ! set the approriate boundary conditions

                bcW(1,layer) = h_bcW
                bcW(2,layer) = hu_bcW
                bcW(3,layer) = hv_bcW

                ! ------------- East boundary conditions --------------------------------

                IF (layer==1) THEN
                    READ (input_unit, east_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                    READ (input_unit, east_l1_boundary_conditions, IOSTAT=ios_bc_l1)
                    REWIND (input_unit)
                    IF (ios==0 .AND. ios_bc_l1==0) &
                        CALL fatal_error('Both EAST and EAST_L1 boundary namelists supplied')
                    IF (n_layers==2 .AND. ios==0) &
                        CALL fatal_error('N_LAYERS=2 requires explicit EAST_L1 boundary namelist')
                    IF (ios/=0) ios=ios_bc_l1
                ELSE
                    READ (input_unit, east_l2_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                END IF

                IF (ios .NE. 0) THEN

                    WRITE (*, *) 'IOSTAT=', ios
                    WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                ELSE

                    REWIND (input_unit)

                END IF

                IF ((h_bcE%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for h not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF (comp_cells_x .GT. 1) THEN

                    IF (hu_bcE%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hu not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hu_bcE%flag = 1
                    hu_bcE%value = 0.0_wp

                END IF

                IF (comp_cells_y .GT. 1) THEN

                    IF (hv_bcE%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hv not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hv_bcE%flag = 1
                    hv_bcE%value = 0.0_wp

                END IF

                IF (ANY(xs_bcE(1:n_solid)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for sediment concentration not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xs_bcE'
                    WRITE (*, *) xs_bcE(1:n_solid)
                    STOP

                END IF

                IF (ANY(xg_bcE(1:n_add_gas)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for additional gas components not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xg_bcE'
                    WRITE (*, *) xg_bcE(1:n_add_gas)
                    STOP

                END IF


                IF (boundary_stochastic_enabled) THEN

                    IF (ANY(stoch_bcE(1:n_stoch_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for stochastic variable not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'stoch_bcE'
                        WRITE (*, *) stoch_bcE(1:n_solid)
                        STOP

                    END IF

                END IF

                IF (boundary_pore_enabled) THEN

                    IF (ANY(pore_bcE(1:n_pore_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for pore pressure not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'pore_bcE'
                        WRITE (*, *) pore_bcE(1:n_pore_vars)
                        STOP

                    END IF

                END IF

                IF (T_bcE%flag .EQ. -1) THEN

                    WRITE (*, *) 'ERROR: problem with namelist EAST_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for temperature not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                bcE(1,layer) = h_bcE
                bcE(2,layer) = hu_bcE
                bcE(3,layer) = hv_bcE

            END IF

            IF (comp_cells_y .GT. 1) THEN

                ! --------------- South boundary conditions ------------------------------

                IF (layer==1) THEN
                    READ (input_unit, south_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                    READ (input_unit, south_l1_boundary_conditions, IOSTAT=ios_bc_l1)
                    REWIND (input_unit)
                    IF (ios==0 .AND. ios_bc_l1==0) &
                        CALL fatal_error('Both SOUTH and SOUTH_L1 boundary namelists supplied')
                    IF (n_layers==2 .AND. ios==0) &
                        CALL fatal_error('N_LAYERS=2 requires explicit SOUTH_L1 boundary namelist')
                    IF (ios/=0) ios=ios_bc_l1
                ELSE
                    READ (input_unit, south_l2_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                END IF

                IF (ios .NE. 0) THEN

                    WRITE (*, *) 'IOSTAT=', ios
                    WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                ELSE

                    REWIND (input_unit)

                END IF

                IF ((h_bcS%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for h not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF (comp_cells_x .GT. 1) THEN

                    IF (hu_bcS%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hu not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hu_bcS%flag = 1
                    hu_bcS%value = 0.0_wp

                END IF

                IF (comp_cells_y .GT. 1) THEN

                    IF (hv_bcS%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hv not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hv_bcS%flag = 1
                    hv_bcS%value = 0.0_wp

                END IF

                IF (ANY(xs_bcS(1:n_solid)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for sediment concentrations not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xs_bcS'
                    WRITE (*, *) xs_bcS(1:n_solid)
                    STOP

                END IF

                IF (ANY(xg_bcS(1:n_add_gas)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for additional gas components not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xg_bcS'
                    WRITE (*, *) xg_bcS(1:n_add_gas)
                    STOP

                END IF


                IF (boundary_stochastic_enabled) THEN

                    IF (ANY(stoch_bcS(1:n_stoch_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for stochastic variable not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'stoch_bcS'
                        WRITE (*, *) stoch_bcS(1:n_stoch_vars)
                        STOP

                    END IF

                END IF

                IF (boundary_pore_enabled) THEN

                    IF (ANY(pore_bcS(1:n_pore_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for pore pressure not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'pore_bcS'
                        WRITE (*, *) pore_bcS(1::n_pore_vars)
                        STOP

                    END IF

                END IF

                IF (T_bcS%flag .EQ. -1) THEN

                    WRITE (*, *) 'ERROR: problem with namelist SOUTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for temperature not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                bcS(1,layer) = h_bcS
                bcS(2,layer) = hu_bcS
                bcS(3,layer) = hv_bcS

                ! ---------------- North boundary conditions ----------------------------

                IF (layer==1) THEN
                    READ (input_unit, north_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                    READ (input_unit, north_l1_boundary_conditions, IOSTAT=ios_bc_l1)
                    REWIND (input_unit)
                    IF (ios==0 .AND. ios_bc_l1==0) &
                        CALL fatal_error('Both NORTH and NORTH_L1 boundary namelists supplied')
                    IF (n_layers==2 .AND. ios==0) &
                        CALL fatal_error('N_LAYERS=2 requires explicit NORTH_L1 boundary namelist')
                    IF (ios/=0) ios=ios_bc_l1
                ELSE
                    READ (input_unit, north_l2_boundary_conditions, IOSTAT=ios)
                    REWIND (input_unit)
                END IF

                IF (ios .NE. 0) THEN

                    WRITE (*, *) 'IOSTAT=', ios
                    WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                ELSE

                    REWIND (input_unit)

                END IF

                IF ((h_bcN%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for h not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF (comp_cells_x .GT. 1) THEN

                    IF (hu_bcN%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hu not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hu_bcN%flag = 1
                    hu_bcN%value = 0.0_wp

                END IF

                IF (comp_cells_y .GT. 1) THEN

                    IF (hv_bcN%flag .EQ. -1) THEN

                        WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for hv not set properly'
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ELSE

                    hv_bcN%flag = 1
                    hv_bcN%value = 0.0_wp

                END IF

                IF (ANY(xs_bcN(1:n_solid)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for sediment concentrations not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xs_bcN'
                    WRITE (*, *) xs_bcN(1:n_solid)
                    STOP

                END IF

                IF (ANY(xg_bcN(1:n_add_gas)%flag .EQ. -1)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for additional gas components not set properly'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'xg_bcN'
                    WRITE (*, *) xg_bcN(1:n_add_gas)
                    STOP

                END IF


                IF (boundary_stochastic_enabled) THEN

                    IF (ANY(stoch_bcN(1:n_stoch_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for stochastic variable not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'stoch_bcN'
                        WRITE (*, *) stoch_bcN(1:n_solid)
                        STOP

                    END IF

                END IF

                IF (boundary_pore_enabled) THEN

                    IF (ANY(pore_bcN(1:n_pore_vars)%flag .EQ. -1)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                        WRITE (*, *) 'B.C. for pore pressure not set properly'
                        WRITE (*, *) 'Please check the input file'
                        WRITE (*, *) 'pore_bcN'
                        WRITE (*, *) pore_bcN(1:n_solid)
                        STOP

                    END IF

                END IF

                IF (T_bcN%flag .EQ. -1) THEN

                    WRITE (*, *) 'ERROR: problem with namelist NORTH_BOUNDARY_CONDITIONS'
                    WRITE (*, *) 'B.C. for temperature not set properly'
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                bcN(1,layer) = h_bcN
                bcN(2,layer) = hu_bcN
                bcN(3,layer) = hv_bcN

            END IF

            IF (layer==2 .AND. .NOT.boundary_stochastic_enabled) THEN
                IF (comp_cells_x>1 .AND. ANY(stoch_bcW%flag/=-1)) &
                    CALL fatal_error('Inactive stoch BC specified for this layer')
                IF (comp_cells_x>1 .AND. ANY(stoch_bcE%flag/=-1)) &
                    CALL fatal_error('Inactive stoch BC specified for this layer')
                IF (comp_cells_y>1 .AND. ANY(stoch_bcS%flag/=-1)) &
                    CALL fatal_error('Inactive stoch BC specified for this layer')
                IF (comp_cells_y>1 .AND. ANY(stoch_bcN%flag/=-1)) &
                    CALL fatal_error('Inactive stoch BC specified for this layer')
            END IF

            IF (layer==2 .AND. .NOT.boundary_pore_enabled) THEN
                IF (comp_cells_x>1 .AND. ANY(pore_bcW%flag/=-1)) &
                    CALL fatal_error('Inactive pore BC specified for this layer')
                IF (comp_cells_x>1 .AND. ANY(pore_bcE%flag/=-1)) &
                    CALL fatal_error('Inactive pore BC specified for this layer')
                IF (comp_cells_y>1 .AND. ANY(pore_bcS%flag/=-1)) &
                    CALL fatal_error('Inactive pore BC specified for this layer')
                IF (comp_cells_y>1 .AND. ANY(pore_bcN%flag/=-1)) &
                    CALL fatal_error('Inactive pore BC specified for this layer')
            END IF

            bcW(4,layer) = T_bcW
            bcE(4,layer) = T_bcE
            bcS(4,layer) = T_bcS
            bcN(4,layer) = T_bcN

            bcW(5:4 + n_solid,layer) = xs_bcW(1:n_solid)
            bcE(5:4 + n_solid,layer) = xs_bcE(1:n_solid)
            bcS(5:4 + n_solid,layer) = xs_bcS(1:n_solid)
            bcN(5:4 + n_solid,layer) = xs_bcN(1:n_solid)

            bcW(4 + n_solid + 1:4 + n_solid + n_add_gas,layer) = xg_bcW(1:n_add_gas)
            bcE(4 + n_solid + 1:4 + n_solid + n_add_gas,layer) = xg_bcE(1:n_add_gas)
            bcS(4 + n_solid + 1:4 + n_solid + n_add_gas,layer) = xg_bcS(1:n_add_gas)
            bcN(4 + n_solid + 1:4 + n_solid + n_add_gas,layer) = xg_bcN(1:n_add_gas)

            IF (boundary_stochastic_enabled) THEN

                bcW(5 + n_solid + n_add_gas:4 + n_solid + n_add_gas + n_stoch_vars,layer) = stoch_bcW(1:n_stoch_vars)
                bcE(5 + n_solid + n_add_gas:4 + n_solid + n_add_gas + n_stoch_vars,layer) = stoch_bcE(1:n_stoch_vars)
                bcS(5 + n_solid + n_add_gas:4 + n_solid + n_add_gas + n_stoch_vars,layer) = stoch_bcS(1:n_stoch_vars)
                bcN(5 + n_solid + n_add_gas:4 + n_solid + n_add_gas + n_stoch_vars,layer) = stoch_bcN(1:n_stoch_vars)

            END IF

            IF (boundary_pore_enabled) THEN

                bcW(5 + n_solid + n_add_gas + n_stoch_vars:4 + n_solid + n_add_gas + n_stoch_vars +                    &
                        n_pore_vars,layer) = pore_bcW(1:n_pore_vars)
                bcE(5 + n_solid + n_add_gas + n_stoch_vars:4 + n_solid + n_add_gas + n_stoch_vars +                    &
                        n_pore_vars,layer) = pore_bcE(1:n_pore_vars)
                bcS(5 + n_solid + n_add_gas + n_stoch_vars:4 + n_solid + n_add_gas + n_stoch_vars +                    &
                        n_pore_vars,layer) = pore_bcS(1:n_pore_vars)
                bcN(5 + n_solid + n_add_gas + n_stoch_vars:4 + n_solid + n_add_gas + n_stoch_vars +                    &
                        n_pore_vars,layer) = pore_bcN(1:n_pore_vars)

            END IF

            ! Optional slots inactive in this layer have homogeneous Neumann BCs.
            IF (idx_stoch>0 .AND. .NOT.boundary_stochastic_enabled) THEN
                bcW(idx_stoch,layer)%flag=1
                bcW(idx_stoch,layer)%value=0.0_wp
                bcE(idx_stoch,layer)%flag=1
                bcE(idx_stoch,layer)%value=0.0_wp
                bcS(idx_stoch,layer)%flag=1
                bcS(idx_stoch,layer)%value=0.0_wp
                bcN(idx_stoch,layer)%flag=1
                bcN(idx_stoch,layer)%value=0.0_wp
            END IF

            IF (idx_pore>0 .AND. .NOT.boundary_pore_enabled) THEN
                bcW(idx_pore,layer)%flag=1
                bcW(idx_pore,layer)%value=0.0_wp
                bcE(idx_pore,layer)%flag=1
                bcE(idx_pore,layer)%value=0.0_wp
                bcS(idx_pore,layer)%flag=1
                bcS(idx_pore,layer)%value=0.0_wp
                bcN(idx_pore,layer)%flag=1
                bcN(idx_pore,layer)%value=0.0_wp
            END IF

        END DO

        ! ------- READ expl_terms_parameters NAMELIST -------------------------------

        READ (input_unit, expl_terms_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist EXPL_TERMS_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            REWIND (input_unit)

        END IF

        IF (grav .EQ. -1.0_wp) THEN

            WRITE (*, *) 'ERROR: problem with namelist EXPL_TERMS_PARAMETERS'
            WRITE (*, *) 'GRAV not set properly'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            inv_grav = 1.0_wp/grav

        END IF

        ! ------- READ collapsing_volume_parameters NAMELIST ------------------------

        IF (collapsing_volume_flag) THEN

            READ (input_unit, collapsing_volume_parameters, IOSTAT=ios)

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'ERROR: problem with namelist COLLAPSING_VOLUME_PARAMETERS'
                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                REWIND (input_unit)

                IF (t_collapse .EQ. -1.0_wp) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'PLEASE CHECK VALUE OF T_COLLAPSE', t_collapse
                    STOP

                END IF

                IF (h_collapse .EQ. -1.0_wp) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'PLEASE CHECK VALUE OF H_COLLAPSE', h_collapse
                    STOP

                END IF

                IF (r_collapse .EQ. -1.0_wp) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'PLEASE CHECK VALUE OF R_COLLAPSE', r_collapse
                    STOP

                END IF

                IF ((x_collapse - r_collapse) .LE. X0 + cell_size) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'COLLAPSING VOLUME TOO LARGE'
                    WRITE (*, *) ' x_collapse - radius ', x_collapse - r_collapse
                    STOP

                END IF

                IF ((x_collapse + r_collapse) .GE. X0 + (comp_cells_x - 1)*cell_size) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'COLLAPSING VOLUME TOO LARGE'
                    WRITE (*, *) ' x_collapse + radius ', x_collapse + r_collapse
                    STOP

                END IF

                IF ((y_collapse - r_collapse) .LE. Y0 + cell_size) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'COLLAPSING VOLUME TOO LARGE'
                    WRITE (*, *) ' y_collapse - radius ', y_collapse - r_collapse
                    STOP

                END IF

                IF ((y_collapse + r_collapse) .GE. Y0 + (comp_cells_y - 1)*cell_size) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'COLLAPSING VOLUME TOO LARGE'
                    WRITE (*, *) ' y_collapse + radius ', y_collapse + r_collapse
                    STOP

                END IF

                IF (ANY(alphas_collapse(1:n_solid) .EQ. -1.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'alphas_collpase =', alphas_collapse(1:n_solid)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF (ANY(alphag_collapse(1:n_add_gas) .EQ. -1.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist                                                         &
                    &COLLAPSING_VOLUME_PARAMETERS'
                    WRITE (*, *) 'alphag_collpase =', alphag_collapse(1:n_add_gas)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

            END IF

        END IF

        ! ------- VALIDATE layer rheology configuration -----------------------------

        IF (rheology_flag) THEN

            ASSOCIATE(                                                                                                 &
                rheology_model => rheology_l1%rheology_model,                                                          &
                mu => rheology_l1%mu,                                                                                  &
                xi => rheology_l1%xi,                                                                                  &
                tau => rheology_l1%tau,                                                                                &
                nu_ref => rheology_l1%nu_ref,                                                                          &
                visc_par => rheology_l1%visc_par,                                                                      &
                T_ref => rheology_l1%T_ref,                                                                            &
                alpha2 => rheology_l1%alpha2,                                                                          &
                beta2 => rheology_l1%beta2,                                                                            &
                alpha1_ref => rheology_l1%alpha1_ref,                                                                  &
                beta1 => rheology_l1%beta1,                                                                            &
                Kappa => rheology_l1%Kappa,                                                                            &
                n_td => rheology_l1%n_td,                                                                              &
                friction_factor => rheology_l1%friction_factor,                                                        &
                tau0 => rheology_l1%tau0,                                                                              &
                mu_0 => rheology_l1%mu_0,                                                                              &
                mu_inf => rheology_l1%mu_inf,                                                                          &
                Fr_0 => rheology_l1%Fr_0,                                                                              &
                U_w => rheology_l1%U_w,                                                                                &
                mu_s => rheology_l1%mu_s,                                                                              &
                mu_2 => rheology_l1%mu_2,                                                                              &
                I_0 => rheology_l1%I_0,                                                                                &
                muI_inf => rheology_l1%muI_inf)

                BLOCK
                    INTEGER :: i, code
                    CHARACTER(LEN=LEN(rheology_model)) :: normalized

                    normalized=ADJUSTL(rheology_model)

                    DO i=1,LEN_TRIM(normalized)
                        code=IACHAR(normalized(i:i))
                        IF (code>=IACHAR('A') .AND. code<=IACHAR('Z'))                                                 &
                            normalized(i:i)=ACHAR(code+IACHAR('a')-IACHAR('A'))

                    END DO

                    rheology_model=TRIM(normalized)

                END BLOCK

                IF (TRIM(rheology_model)/='none' .AND.                                                                 &
                        LEN_TRIM(canonical_rheology_source_name(rheology_model))==0) THEN
                    WRITE (*, *) 'ERROR: unknown RHEOLOGY_MODEL =', TRIM(rheology_model)
                    WRITE (*, *) 'Supported names: none, voellmy, plastic, lava, lahar,'
                    WRITE (*, *) '                 empirical, quadratic, froude, lucas, mui, mui_voellmy'
                    STOP

                END IF

                ! Do this before comparisons: strict builds may trap even a comparison
                ! with NaN, and optimized finite-math assumptions must not bypass input
                ! validation. Unused sentinel parameters are deliberately not validated.
                BLOCK
                    LOGICAL :: finite_parameters
                    finite_parameters=.TRUE.

                    SELECT CASE(TRIM(rheology_model))
                    CASE('voellmy')
                        finite_parameters=ALL(finite_input_value([mu,xi]))
                    CASE('plastic')
                        finite_parameters=finite_input_value(tau)
                    CASE('lava')
                        finite_parameters=ALL(finite_input_value([nu_ref,tau0,visc_par,T_ref]))
                    CASE('lahar')
                        finite_parameters=ALL(finite_input_value([alpha2,beta2,T_ref,alpha1_ref,beta1,Kappa,n_td]))
                    CASE('quadratic')
                        finite_parameters=finite_input_value(friction_factor)
                    CASE('froude')
                        finite_parameters=ALL(finite_input_value([mu_0,mu_inf,Fr_0]))
                    CASE('lucas')
                        finite_parameters=ALL(finite_input_value([mu_0,mu_inf,U_w]))
                    CASE('mui')
                        finite_parameters=ALL(finite_input_value([mu_s,mu_2,I_0,muI_inf]))
                    CASE('mui_voellmy')
                        finite_parameters=ALL(finite_input_value([mu_s,mu_2,I_0,muI_inf,xi]))

                    END SELECT

                    IF (.NOT.finite_parameters) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =',TRIM(rheology_model),' requires finite coefficients.'
                        STOP

                    END IF

                END BLOCK

                IF (TRIM(rheology_model) .EQ. 'none') THEN

                    WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                    WRITE (*, *) 'RHEOLOGY_FLAG', rheology_flag, 'RHEOLOGY_MODEL =',                                   &
                        rheology_model
                    WRITE (*, *) 'Please check the input file'
                    STOP

                ELSEIF (TRIM(rheology_model) .EQ. 'voellmy') THEN

                    IF (mu .LT. 0.0_wp .OR. xi .LE. 0.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU =', mu, ' XI =', xi
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF ((T_ref .NE. -1.0_wp) .OR. (nu_ref .NE. -1.0_wp) .OR.                                           &
                        (visc_par .NE. -1.0_wp) .OR. (tau .NE. -1.0_wp) .OR.                                           &
                        (tau0 .NE. -1.0_wp)) THEN

                        WRITE (*, *) 'WARNING: parameters not used in RHEOLOGY_PARAMETERS'
                        IF (T_ref .NE. -1.0_wp) WRITE (*, *) 'T_ref =', T_ref
                        IF (nu_ref .NE. -1.0_wp) WRITE (*, *) 'nu_ref =', nu_ref
                        IF (visc_par .NE. -1.0_wp) WRITE (*, *) 'visc_par =', visc_par
                        IF (tau .NE. -1.0_wp) WRITE (*, *) 'tau =', tau
                        IF (tau0 .NE. -1.0_wp) WRITE (*, *) 'tau0 =', tau0
                        CALL debug_pause('unused parameters for rheology model 1')

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'plastic') THEN

                    IF (tau .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'TAU =', tau
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF ((T_ref .NE. -1.0_wp) .OR. (nu_ref .NE. -1.0_wp) .OR.                                           &
                        (visc_par .NE. -1.0_wp) .OR. (mu .NE. -1.0_wp) .OR.                                            &
                        (xi .NE. -1.0_wp)) THEN

                        WRITE (*, *) 'WARNING: parameters not used in RHEOLOGY_PARAMETERS'
                        IF (T_ref .NE. -1.0_wp) WRITE (*, *) 'T_ref =', T_ref
                        IF (nu_ref .NE. -1.0_wp) WRITE (*, *) 'nu_ref =', nu_ref
                        IF (visc_par .NE. -1.0_wp) WRITE (*, *) 'visc_par =', visc_par
                        IF (mu .NE. -1.0_wp) WRITE (*, *) 'mu =', mu
                        IF (xi .NE. -1.0_wp) WRITE (*, *) 'xi =', xi
                        CALL debug_pause('unused parameters for rheology model 2')

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'lava') THEN

                    IF (nu_ref .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'NU_REF =', nu_ref
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (tau0 .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'TAU0 =', tau0
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (visc_par .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'VISC_PAR =', visc_par
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    ELSEIF (visc_par .EQ. 0.0_wp) THEN

                        WRITE (*, *) 'WARNING: temperature and momentum uncoupled'
                        WRITE (*, *) 'VISC_PAR =', visc_par
                        CALL debug_pause('temperature and momentum are uncoupled')

                    ELSE

                        IF (T_ref .EQ. -1.0_wp) THEN

                            WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                            WRITE (*, *) 'T_REF =', T_ref
                            WRITE (*, *) 'Please check the input file'
                            STOP

                        END IF

                    END IF

                    IF ((mu .NE. -1.0_wp) .OR. (xi .NE. -1.0_wp) .OR.                                                  &
                        (tau .NE. -1.0_wp)) THEN

                        WRITE (*, *) 'WARNING: parameters not used in RHEOLOGY_PARAMETERS'
                        IF (mu .NE. -1.0_wp) WRITE (*, *) 'mu =', mu
                        IF (xi .NE. -1.0_wp) WRITE (*, *) 'xi =', xi
                        IF (tau .NE. -1.0_wp) WRITE (*, *) 'tau =', tau
                        CALL debug_pause('unused parameters for rheology model 3')

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'lahar') THEN

                    IF (gas_flag .OR. (.NOT. liquid_flag)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'GAS FLAG = ', gas_flag
                        WRITE (*, *) 'LIQUID FLAG = ', liquid_flag
                        STOP

                    END IF

                    IF (restart .AND. (ANY(sed_vol_perc(1:n_solid) .EQ. -1.0_wp))) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'SED_VOL_PERC = ', sed_vol_perc(1:n_solid)
                        STOP

                    END IF

                    IF (alpha2 .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'ALPHA2 =', alpha2
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (beta2 .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'BETA2 =', beta2
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (T_ref .LE. 273.15_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'T_REF =', T_ref
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (alpha1_ref .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'ALPHA1 =', alpha1_ref
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    ELSE

                        Tc = T_ref - 273.15_wp

                        IF (Tc .LT. 20.0_wp) THEN

                            expA = 1301.0_wp/(998.333_wp + 8.1855_wp*(Tc - 20.0_wp)                                    &
                                                    + 0.00585_wp*(Tc - 20.0_wp)**2) - 1.30223_wp

                            rheology_l1%alpha1_coeff = alpha1_ref/(1.0E-3_wp*10.0_wp**expA)

                        ELSE

                            expB = (1.3272_wp*(20.0_wp - Tc) - 0.001053_wp*                                            &
                                        (Tc - 20.0_wp)**2)/(Tc + 105.0_wp)

                            rheology_l1%alpha1_coeff = alpha1_ref/(1.002E-3_wp*10.0_wp**expB)

                        END IF

                        WRITE (*, *) 'alpha1 coefficient:', rheology_l1%alpha1_coeff

                    END IF

                    IF (beta1 .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'BETA1 =', beta1
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (Kappa .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'KAPPA =', kappa
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                    IF (n_td .EQ. -1.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'N_TD =', n_td
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    ELSE
                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'empirical') THEN

                    IF (VERBOSE_LEVEL .GE. 0) THEN

                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'Kurganov & Petrova Example 5'

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'quadratic') THEN

                    IF (VERBOSE_LEVEL .GE. 0) THEN

                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'Bursik & Woods'

                    END IF

                    IF (friction_factor .LT. 0.0_wp) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'FRICTION_FACTOR =', friction_factor
                        WRITE (*, *) 'Please check the input file'
                        STOP

                    END IF

                ! Check Inputs Model Zhu et al 2020
                ELSEIF (TRIM(rheology_model) .EQ. 'froude') THEN
                    WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                    WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'Fr_0 = ', Fr_0
                    ! Stop the program if the parameters are not a double-precision floating-point numbers
                    ! (real numbers).
                    IF (mu_0 .LT. 0.0_wp .OR. mu_inf .LT. 0.0_wp .OR. Fr_0 .LE. 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'Fr_0 = ', Fr_0
                        WRITE (*, *) 'Require MU_0 >= 0, MU_INF >= 0 and FR_0 > 0.'
                        STOP

                    END IF
                    ! Stop the program if mu_0 > mu_inf
                    IF (mu_0 .GT. mu_inf) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'Fr_0 = ', Fr_0
                        WRITE (*, *)                                                                                   &
                            'mu_inf > mu_0 required (mu(Fr) should be increasing)! Please correct the input file!'
                        STOP

                    END IF

                ! Check Inputs Model Lucas et al 2014
                ELSEIF (TRIM(rheology_model) .EQ. 'lucas') THEN
                    WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                    WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'U_w = ', U_w
                    ! Stop the program if the parameters are not a double-precision floating-point numbers
                    ! (real numbers).
                    IF (mu_0 .LT. 0.0_wp .OR. mu_inf .LT. 0.0_wp .OR. U_w .LE. 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'U_w = ', U_w
                        WRITE (*, *) 'Require MU_0 >= 0, MU_INF >= 0 and U_W > 0.'
                        STOP

                    END IF
                    ! Stop the program if mu_0 > mu_inf
                    IF (mu_inf .GT. mu_0) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_0 =', mu_0, ' MU_inf =', mu_inf, 'U_w = ', U_w
                        WRITE (*, *)                                                                                   &
                            'mu_0 > mu_inf required (mu(U) should be decreasing)! Please correct the input file!'
                        STOP

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'mui') THEN
                    WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                    WRITE (*, *) 'MU(I) RHEOLOGY FOR DENSE GRANULAR FLOWS'
                    WRITE (*, *) 'MU_S =', mu_s, ' MU_2 =', mu_2, 'I_0 = ', I_0, 'MUI_INF = ', muI_inf

                    IF (muI_inf .EQ. 0.0_wp) THEN
                        WRITE (*, *) 'Note that MUI_INF = 0, and therefore the classical mu(I) rheology is used.'

                    END IF

                    ! Require mu(I) parameters to be provided by the user
                    IF ((mu_s .LT. 0.0_wp) .OR. (mu_2 .LT. 0.0_wp) .OR.                                                &
                    &         (I_0 .LT. 0.0_wp) .OR. (muI_inf .LT. 0.0_wp)) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_S =', mu_s, ' MU_2 =', mu_2, ' I_0 =', I_0, ' MUI_INF =', muI_inf
                        WRITE (*, *) 'For mu(I) rheology (model 11), you must set MU_S, MU_2, I_0 and MUI_INF (>=0)!'
                        WRITE (*, *) 'Example:'
                        WRITE (*, *) "  &RHEOLOGY_PARAMETERS rheology_model='mui',"
                        WRITE (*, *) '     mu_s=0.48, mu_2=0.73, I_0=0.279, muI_inf=0.005 /'
                        STOP

                    END IF

                ELSEIF (TRIM(rheology_model) .EQ. 'mui_voellmy') THEN
                    WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                    WRITE (*, *) 'COMBINED MU(I) + VOELLMY RHEOLOGY'
                    WRITE (*, *) 'MU_S =', mu_s, ' MU_2 =', mu_2, 'I_0 = ', I_0, 'MUI_INF = ', muI_inf
                    WRITE (*, *) 'XI =', xi

                    IF (muI_inf .EQ. 0.0_wp) THEN
                        WRITE (*, *) 'Note that MUI_INF = 0, and therefore the classical mu(I) rheology is used.'

                    END IF

                    ! Require mu(I) parameters to be provided by the user
                    IF ((mu_s .LT. 0.0_wp) .OR. (mu_2 .LT. 0.0_wp) .OR.                                                &
                    &         (I_0 .LT. 0.0_wp) .OR. (muI_inf .LT. 0.0_wp)) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'MU_S =', mu_s, ' MU_2 =', mu_2, ' I_0 =', I_0, ' MUI_INF =', muI_inf
                        WRITE (*, *) 'For combined rheology (model 12), you must set MU_S, MU_2, I_0 and MUI_INF (>=0)!'
                        STOP

                    END IF

                    ! Require XI (turbulent friction) from Voellmy
                    IF (xi .LE. 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                        WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                        WRITE (*, *) 'XI =', xi
                        WRITE (*, *) 'For combined rheology (model 12), you must set XI!'
                        STOP

                    END IF

                ELSE

                    WRITE (*, *) 'ERROR: problem with namelist RHEOLOGY_PARAMETERS'
                    WRITE (*, *) 'RHEOLOGY_MODEL =', rheology_model
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

            END ASSOCIATE
        END IF

        ! Read exactly one thermal namelist into the canonical L1 configuration.
        n_thermal_legacy=0
        n_thermal_l1=0
        n_thermal_l2=0
        REWIND(input_unit)
        DO
            READ(input_unit,'(A)',IOSTAT=ios) thermal_line
            IF (ios<0) EXIT
            IF (ios/=0) CALL fatal_error('Unable to scan temperature namelists')
            thermal_line=uppercase_source_text(ADJUSTL(thermal_line))
            IF (INDEX(thermal_line,'&TEMPERATURE_PARAMETERS')==1) n_thermal_legacy=n_thermal_legacy+1
            IF (INDEX(thermal_line,'&TEMPERATURE_L1_PARAMETERS')==1) n_thermal_l1=n_thermal_l1+1
            IF (INDEX(thermal_line,'&TEMPERATURE_L2_PARAMETERS')==1) n_thermal_l2=n_thermal_l2+1
        END DO
        REWIND(input_unit)
        IF (n_layers==1) THEN
            IF (n_thermal_l2/=0) CALL fatal_error('TEMPERATURE_L2_PARAMETERS requires N_LAYERS=2')
            IF (n_thermal_legacy+n_thermal_l1/=1)                                                               &
                CALL fatal_error('Provide exactly one TEMPERATURE_PARAMETERS or TEMPERATURE_L1_PARAMETERS')
        ELSE IF (n_layers==2) THEN
            IF (n_thermal_legacy/=0 .OR. n_thermal_l1/=1 .OR. n_thermal_l2/=1)                                 &
                CALL fatal_error('N_LAYERS=2 requires TEMPERATURE_L1_PARAMETERS and TEMPERATURE_L2_PARAMETERS')
        END IF
        ! Preserve automatic cooling for the lava rheology only in the lava carrier.
        thermal_l1%thermal_cooling_flag=lava_flag .AND. TRIM(rheology_l1%rheology_model)=='lava'
        IF (n_thermal_legacy==1) THEN
            READ(input_unit,NML=temperature_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('ERROR: problem with namelist TEMPERATURE_PARAMETERS')
        ELSE
            READ(input_unit,NML=temperature_l1_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('ERROR: problem with namelist TEMPERATURE_L1_PARAMETERS')
        END IF
        REWIND(input_unit)
        IF (n_layers==2) THEN
            READ(input_unit,NML=temperature_l2_parameters,IOSTAT=ios)
            IF (ios/=0) CALL fatal_error('ERROR: problem with namelist TEMPERATURE_L2_PARAMETERS')
            REWIND(input_unit)
        END IF
        IF (thermal_l1%thermal_cooling_flag) THEN
            WRITE (*, *) 'Cooling ambient temperature (K) =', T_ambient
            WRITE (*, *) 'radiative_term_coeff', thermal_radiative_coefficient(thermal_l1)
        END IF

        ! ---------------------------------------------------------------------------

        IF (verbose_level .GE. 1) WRITE (*, *)

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Searching for DEM file'

        INQUIRE (FILE=substrate%topography_file, EXIST=lexist)

        IF (lexist) THEN

            ! Read the shared DEM before constructing the computational topography.
            OPEN (2001, file=substrate%topography_file, status='old', action='read')

        ELSE

            CALL fatal_error('no dem file: '//TRIM(substrate%topography_file))

        END IF

        READ (2001, *) chara, ncols
        READ (2001, *) chara, nrows
        READ (2001, *) chara, xllcorner
        READ (2001, *) chara, yllcorner
        READ (2001, *) chara, cellsize
        READ (2001, *) chara, nodata_topo

        ! The values read from the DEM files are associated to the center of the
        ! pixels. x0 is the left margin of the computational domain and has to be
        ! greater than the center of the first pixel.
        IF (x0 - (xllcorner + 0.5_wp*cellsize) .LT. -1.E-10_wp) THEN

            WRITE (*, *) 'Computational domain problem'
            WRITE (*, *) 'x0 < xllcorner+0.5*cellsize', x0, xllcorner + 0.5_wp*cellsize
            CALL fatal_error('Computational domain outside DEM extent')

        END IF

        ! The right margin of the computational domain should be smaller then the
        ! center of the last pixel
        IF (x0 + (comp_cells_x)*cell_size .GT.                                                                         &
            xllcorner + (0.5_wp + ncols)*cellsize) THEN

            WRITE (*, *) 'Computational domain problem'
            WRITE (*, *) 'right edge > xllcorner+ncols*cellsize',                                                      &
                x0 + comp_cells_x*cell_size, xllcorner + (0.5_wp + ncols)*cellsize
            CALL fatal_error('Computational domain outside DEM extent')

        END IF

        IF (y0 - (yllcorner + 0.5_wp*cellsize) .LT. -1.E-10_wp) THEN

            WRITE (*, *) 'Computational domain problem'
            WRITE (*, *) 'y0 < yllcorner+0.5*cellsize', y0, yllcorner + 0.5_wp*cellsize
            CALL fatal_error('Computational domain outside DEM extent')

        END IF

        ! A one-row DEM is constant in y in interp_2d_scalar; it does not
        ! need to cover the artificial transverse width of a 1D grid.
        ! Otherwise use the same upper-edge allowance as in x, and the
        ! actual grid spacing (1 m in the inactive direction of init_grid).
        IF (nrows>1) THEN
            IF (y0+comp_cells_y*MERGE(cell_size,1.0_wp,comp_cells_y>1)>                                                &
                yllcorner+(0.5_wp+nrows)*cellsize) THEN

                WRITE (*, *) 'Computational domain problem'
                WRITE (*, *) 'top edge > DEM upper limit',                                                             &
                    y0+comp_cells_y*MERGE(cell_size,1.0_wp,comp_cells_y>1),yllcorner+(0.5_wp+nrows)*cellsize
                CALL fatal_error('Computational domain outside DEM extent')

            END IF
        END IF

        IF (VERBOSE_LEVEL .GE. 0) THEN

            WRITE (*, *) 'Reading DEM file'
            WRITE (*, *) 'ncols', ncols
            WRITE (*, *) 'nrows', nrows

        END IF

        n_topography_profile_x = ncols

        n_topography_profile_y = nrows

        ALLOCATE (topography_profile(3, n_topography_profile_x,                                                        &
                                            n_topography_profile_y))

        DO j = 1, n_topography_profile_x

            topography_profile(1, j, :) = xllcorner + (j - 0.5_wp)*cellsize

        END DO

        DO k = 1, n_topography_profile_y

            topography_profile(2, :, k) = yllcorner + (k - 0.5_wp)*cellsize

        END DO

        ! Read topography values (starting at the upper-left corner)

        DO k = 1, n_topography_profile_y

            IF (VERBOSE_LEVEL .GE. 0) THEN

                WRITE (*, FMT="(A1,A,t21,F6.2,A)", ADVANCE="NO") ACHAR(13),                                            &
                & " Percent Complete: ",                                                                               &
                    (REAL(k)/REAL(n_topography_profile_y))*100.0, "%"

            END IF

            READ (2001, *) (topography_profile(3, j, n_topography_profile_y - k + 1),                                  &
                            j = 1, n_topography_profile_x)

        END DO

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) ''

        CLOSE (2001)

        ! Validate the DEM samples contributing to the computational vertex grid.
        ! Missing data elsewhere in a larger raster do not affect this simulation.
        IF (.NOT.finite_input_value(cellsize))                                                                         &
            CALL fatal_error('Invalid DEM: non-finite pixel size')
        IF (cellsize<=0.0_wp .OR. ncols<1 .OR. nrows<1 .OR. (ncols==1 .AND. nrows==1))                                 &
            CALL fatal_error('Invalid DEM: require positive pixel size and an interpolation axis')
        IF (.NOT.finite_input_value(nodata_topo))                                                                      &
            CALL fatal_error('Invalid DEM: non-finite NODATA_value')

        dem_ix_first=1
        dem_ix_last=ncols
        IF (ncols>1) THEN
            IF (x0<xllcorner+0.5_wp*cellsize .OR.                                                                      &
                x0+comp_cells_x*cell_size>xllcorner+(ncols-0.5_wp)*cellsize)                                           &
                CALL fatal_error('Invalid DEM: x extent does not cover computational vertices')
            dem_ix_first=MAX(1,MIN(ncols-1,                                                                            &
                FLOOR((x0-xllcorner-0.5_wp*cellsize)/cellsize)+1))
            dem_ix_last=MAX(1,MIN(ncols-1,                                                                             &
                FLOOR((x0+comp_cells_x*cell_size-xllcorner-0.5_wp*cellsize)/cellsize)+1))+1
        END IF
        dem_iy_first=1
        dem_iy_last=nrows
        IF (nrows>1) THEN
            IF (y0<yllcorner+0.5_wp*cellsize .OR.                                                                      &
                y0+comp_cells_y*cell_size>yllcorner+(nrows-0.5_wp)*cellsize)                                           &
                CALL fatal_error('Invalid DEM: y extent does not cover computational vertices')
            dem_iy_first=MAX(1,MIN(nrows-1,                                                                            &
                FLOOR((y0-yllcorner-0.5_wp*cellsize)/cellsize)+1))
            dem_iy_last=MAX(1,MIN(nrows-1,                                                                             &
                FLOOR((y0+comp_cells_y*cell_size-yllcorner-0.5_wp*cellsize)/cellsize)+1))+1
        END IF
        DO k=dem_iy_first,dem_iy_last
            DO j=dem_ix_first,dem_ix_last
                IF (.NOT.finite_input_value(topography_profile(3,j,k)))                                                &
                    CALL fatal_error('Invalid DEM: non-finite elevation within computational domain')
                IF (topography_profile(3,j,k)==nodata_topo)                                                            &
                    CALL fatal_error('Invalid DEM: NODATA elevation within computational domain')
            END DO
        END DO

        ! ----------- READ vulnerability_table_parameters NAMELIST ------------------

        READ (input_unit, vulnerability_table_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            IF (verbose_level .GE. 0.0_wp) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'WARNING: namelist VULNERABILITY_TABLE_PARAMETERS not found'
                REWIND (input_unit)

            END IF

        ELSE

            REWIND (input_unit)

            n_thickness_levels = COUNT(thickness_levels0 .GE. 0.0_wp)
            n_dyn_pres_levels = COUNT(dyn_pres_levels0 .GE. 0.0_wp)

            IF (n_thickness_levels .GT. 0) THEN

                ALLOCATE (thickness_levels(n_thickness_levels))
                thickness_levels(1:n_thickness_levels) =                                                               &
                    thickness_levels0(1:n_thickness_levels)

                IF (ANY(thickness_levels .LT. 0.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ',                                                      &
                    'VULNERABILITY_TABLE_PARAMETERS'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'thickness_levels(1:n_thickness_levels)',                                             &
                    thickness_levels(1:n_thickness_levels)

                    STOP

                END IF

                IF (n_dyn_pres_levels .LE. 0) THEN

                    n_dyn_pres_levels = 1
                    dyn_pres_levels0(1:n_dyn_pres_levels) = 0.0_wp

                END IF

            END IF

            IF (n_dyn_pres_levels .GT. 0) THEN

                ALLOCATE (dyn_pres_levels(n_dyn_pres_levels))
                dyn_pres_levels(1:n_dyn_pres_levels) =                                                                 &
                    dyn_pres_levels0(1:n_dyn_pres_levels)

                IF (ANY(dyn_pres_levels .LT. 0.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ',                                                      &
                    'VULNERABILITY_TABLE_PARAMETERS'
                    WRITE (*, *) 'Please check the input file'
                    WRITE (*, *) 'dyn_pres_levels(1:n_thickness_levels)',                                              &
                    dyn_pres_levels(1:n_dyn_pres_levels)

                    STOP

                END IF

                IF (n_thickness_levels .LE. 0) THEN

                    n_thickness_levels = 1
                    ALLOCATE (thickness_levels(n_thickness_levels))
                    thickness_levels(1:n_thickness_levels) = 0.0_wp

                END IF

            END IF

        END IF

        IF (verbose_level .GE. 0) THEN

            WRITE (*, *) 'n_thickness_levels', n_thickness_levels

            IF (ALLOCATED(thickness_levels)) THEN
                WRITE (*, *) 'thickness_levels', thickness_levels
            ELSE
                WRITE (*, *) 'thickness_levels: not allocated'

            END IF

            WRITE (*, *) 'n_dyn_pres_levels', n_dyn_pres_levels

            IF (ALLOCATED(dyn_pres_levels)) THEN
                WRITE (*, *) 'dyn_pres_levels', dyn_pres_levels
            ELSE
                WRITE (*, *) 'dyn_pres_levels: not allocated'

            END IF

        END IF

        ! ------- READ radial_source_parameters NAMELIST ----------------------------

        source_flag: IF ((radial_source_flag) .OR. (bottom_radial_source_flag)                                         &
                            .OR. (lateral_source_flag) .OR.                                                            &
                            (bottom_fissural_source_flag)) THEN
            ! Rewind first: the preceding reads leave the file positioned
            ! wherever they finished, and an absent optional group scans to
            ! end of file, which made this read return IOSTAT = -1 for a
            ! source namelist that is present.
            REWIND (input_unit)

            IF (bottom_fissural_source_flag) THEN

                IF (radial_source_flag .OR. bottom_radial_source_flag .OR.                                             &
                    lateral_source_flag) THEN
                    WRITE (*, *) 'ERROR: BOTTOM_FISSURAL_SOURCE_FLAG cannot be combined with another source flag.'
                    STOP

                END IF

                IF ((n_fissures .LT. 1) .OR. (n_fissures .GT. 100)) THEN
                    WRITE (*, *) 'ERROR: N_FISSURES must be in [1,100].', n_fissures
                    STOP

                END IF

                READ (input_unit, fissural_source_parameters, IOSTAT=ios)
                source_name = 'FISSURAL_SOURCE_PARAMETERS'

            ELSEIF (lateral_source_flag) THEN

                WRITE (*, *) 'Searching for namelist LATERAL_SOURCE_PARAMETERS'
                READ (input_unit, lateral_source_parameters, IOSTAT=ios)
                source_name = 'LATERAL_SOURCE_PARAMETERS'

            ELSE

                READ (input_unit, radial_source_parameters, IOSTAT=ios)
                source_name = 'RADIAL_SOURCE_PARAMETERS'

            END IF

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)

                IF (lateral_source_flag) THEN

                    WRITE (*, lateral_source_parameters)

                ELSEIF (bottom_fissural_source_flag) THEN

                    WRITE (*, fissural_source_parameters)

                ELSE

                    WRITE (*, radial_source_parameters)

                END IF

                WRITE (*, *) 'Please check the input file'
                STOP

            ELSE

                REWIND (input_unit)

                ! Pore-pressure production belongs to the active injection source.
                IF (pore_pressure_l1%pore_pressure_flag .AND. &
                    (radial_source_flag .OR. bottom_radial_source_flag .OR. bottom_fissural_source_flag)) THEN
                    IF (pore_pres_fract <= 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                        WRITE (*, *) 'PORE_PRES_FRACT must be positive for pore-pressure injection'
                        WRITE (*, *) 'pore_pres_fract =', pore_pres_fract
                        STOP
                    END IF
                END IF

                IF (bottom_fissural_source_flag) THEN

                    DO i = 1, n_fissures
                        IF (ANY(x_fissures_end_points(:,i) .EQ. -1.0_wp) .OR.                                          &
                                ANY(y_fissures_end_points(:,i) .EQ. -1.0_wp)) THEN
                            WRITE (*, *) 'ERROR: define both endpoints for fissure ', i
                            STOP

                        END IF

                        IF (width_fissures(i) .LE. 0.0_wp) THEN
                            WRITE (*, *) 'ERROR: WIDTH_FISSURES must be positive for fissure ', i
                            STOP

                        END IF

                        IF (linear_vel_fissures(i) .LT. 0.0_wp) THEN
                            WRITE (*, *) 'ERROR: LINEAR_VEL_FISSURES must be non-negative for fissure ', i
                            STOP

                        END IF

                        IF (T_fissures(i) .LE. 0.0_wp) THEN
                            WRITE (*, *) 'ERROR: T_FISSURES must be positive for fissure ', i
                            STOP

                        END IF

                        IF (SQRT((x_fissures_end_points(2,i) - x_fissures_end_points(1,i))**2 +                        &
                                    (y_fissures_end_points(2,i) - y_fissures_end_points(1,i))**2)                      &
                                .LE. EPSILON(1.0_wp)) THEN
                            WRITE (*, *) 'ERROR: fissure endpoints must be distinct for fissure ', i
                            STOP

                        END IF

                        IF ((MINVAL(x_fissures_end_points(:,i)) - 0.5_wp*width_fissures(i)                             &
                                .LE. X0 + cell_size) .OR.                                                              &
                                (MAXVAL(x_fissures_end_points(:,i)) + 0.5_wp*width_fissures(i)                         &
                                .GE. X0 + (comp_cells_x - 1)*cell_size) .OR.                                           &
                                (MINVAL(y_fissures_end_points(:,i)) - 0.5_wp*width_fissures(i)                         &
                                .LE. Y0 + cell_size) .OR.                                                              &
                                (MAXVAL(y_fissures_end_points(:,i)) + 0.5_wp*width_fissures(i)                         &
                                .GE. Y0 + (comp_cells_y - 1)*cell_size)) THEN
                            WRITE (*, *) 'ERROR: fissure ', i, ' must remain inside the interior domain'
                            STOP

                        END IF

                        IF (ANY(time_param_fissures(:,i) .LT. 0.0_wp)) THEN
                            time_param_fissures(1,i) = t_end
                            time_param_fissures(2,i) = t_end
                            time_param_fissures(3,i) = 0.0_wp
                            time_param_fissures(4,i) = 0.0_wp

                        END IF

                        IF ((time_param_fissures(1,i) .LE. 0.0_wp) .OR.                                                &
                                (time_param_fissures(2,i) .LT. 0.0_wp) .OR.                                            &
                                (time_param_fissures(2,i) .GT. time_param_fissures(1,i)) .OR.                          &
                                (time_param_fissures(3,i) .LT. 0.0_wp) .OR.                                            &
                                (time_param_fissures(3,i) .GT. 0.5_wp*time_param_fissures(2,i)) .OR.                   &
                                (time_param_fissures(4,i) .LT. 0.0_wp)) THEN
                            WRITE (*, *) 'ERROR: invalid TIME_PARAM_FISSURES for fissure ', i
                            WRITE (*, *) 'Expected period>0, active in [0,period], ramp in [0,active/2], phase>=0.'
                            STOP

                        END IF

                    END DO

                    ! Composition is shared by all fissures; use the first fissure's
                    ! temperature when converting volume fractions to mass fractions.
                    T_source = T_fissures(1)

                END IF

                IF ((.NOT. bottom_fissural_source_flag) .AND. (t_source .EQ. -1.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                    WRITE (*, *) 'PLEASE CHECK VALUE OF T_SOURCE', t_source
                    STOP

                END IF

                IF (((h_source .EQ. -1.0_wp) .AND. (mfr_source .EQ. -1))                                               &
                    .AND. (.NOT. bottom_radial_source_flag) .AND.                                                      &
                    (.NOT. bottom_fissural_source_flag)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                    WRITE (*, *) 'PLEASE ASSIGN A VALUE TO H_SOURCE OR MFR_SOURCE'
                    STOP

                ELSE

                    IF (((h_source .GE. 0.0_wp) .OR. (mfr_source .GE. 0.0_wp))                                         &
                        .AND. (bottom_radial_source_flag)) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                        WRITE (*, *) 'When BOTTOM_RADIAL_SOURCE_FLAG = TRUE'
                        WRITE (*, *) 'h_source should not be given', h_source
                        WRITE (*, *) 'mfr_source should not be given', mfr_source
                        STOP

                    END IF

                END IF

                IF ((h_source .GE. 0.0_wp) .AND. (mfr_source .GE. 0.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                    WRITE (*, *) 'PLEASE ASSIGN ONLY H_SOURCE OR MFR_SOURCE'
                    WRITE (*, *) 'h_source', h_source
                    WRITE (*, *) 'mfr_source', mfr_source
                    STOP

                END IF

                IF ((radial_source_flag) .AND. (r_source .EQ. -1.0_wp)) THEN

                    WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                    WRITE (*, *) 'PLEASE CHECK VALUE OF R_SOURCE', r_source
                    STOP

                END IF

                IF ((vel_source .EQ. -1.0_wp) .AND. (bottom_radial_source_flag))                                       &
                    THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                    WRITE (*, *) 'PLEASE CHECK VALUE OF VEL_SOURCE', vel_source
                    STOP

                END IF

                IF ((Ri_source .NE. -1.0_wp) .AND. (bottom_radial_source_flag))                                        &
                    THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                    WRITE (*, *) 'PLEASE REMOVE VALUE OF RI_SOURCE', Ri_source
                    STOP

                END IF

                IF ((lateral_source_flag) .OR. (radial_source_flag)) THEN

                    IF ((vel_source .EQ. -1.0_wp) .AND. (Ri_source .EQ. -1.0_wp))                                      &
                    THEN

                        WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                        WRITE (*, *) 'PLEASE ASSIGN VALUE TO VEL_SOURCE OR RI_SOURCE'
                        STOP

                    ELSEIF ((vel_source .NE. -1.0_wp) .AND. (Ri_source .NE. -1.0_wp))                                  &
                    THEN

                        WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                        WRITE (*, *) 'PLEASE ASSIGN ONLY VEL_SOURCE OR RI_SOURCE'
                        WRITE (*, *) 'VEL_SOURCE:', vel_source
                        WRITE (*, *) 'RI_SOURCE:', Ri_source
                        STOP

                    END IF

                END IF

                IF ((radial_source_flag) .OR. (bottom_radial_source_flag)) THEN

                    IF (r2_source .LE. 0.0_wp) THEN

                        r2_source = r_source
                        angle_source = 0.0_wp

                    END IF

                    pi_g = ATAN(1.0_wp)*4.0_wp

                    h_ell = (r_source - r2_source)**2/(r_source + r2_source)**2

                    source_length = pi_g*(r_source + r2_source)*(1.0_wp +                                              &
                                                                0.25_wp*h_ell + h_ell**2/64.0_wp + h_ell**3/256.0_wp + &
                                                                                h_ell**4*25.0_wp/16384.0_wp +          &
                                                                                h_ell**5*49.0_wp/65536.0_wp)

                    ! For a directional radial source, h_source is derived from the
                    ! active arc length rather than from the full ellipse perimeter.
                    IF ( radial_source_flag .AND. ( arc_width_source .LT. 360.0_wp ) ) THEN

                        IF ( arc_width_source .LE. 0.0_wp ) THEN
                            WRITE (*, *) 'ERROR: ARC_WIDTH_SOURCE must be in (0,360]'
                            WRITE (*, *) 'ARC_WIDTH_SOURCE =', arc_width_source
                            STOP

                        END IF

                        source_length = source_length * ( arc_width_source / 360.0_wp )
                        WRITE (*, *) 'Arc-sector radial source: azimuth =', azimuth_source,                            &
                                            ' deg (N-clockwise), arc width =', arc_width_source, ' deg'
                        WRITE (*, *) 'Active arc source_length = ', source_length, ' m'

                    ELSE

                        WRITE (*, *) 'source_length = ', source_length

                    END IF

                    IF ((x_source - MAX(r_source, r2_source)) .LE. X0 + cell_size) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                        WRITE (*, *) 'SOURCE TOO LARGE'
                        WRITE (*, *) ' x_source - MAX(radius,r2_source) ', x_source -                                  &
                            MAX(r_source, r2_source)
                        STOP

                    END IF

                    IF ((x_source + MAX(r_source, r2_source)) .GE. X0 + (comp_cells_x - 1)*cell_size) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                        WRITE (*, *) 'SOURCE TOO LARGE'
                        WRITE (*, *) ' x_source + MAX(r_source,r2_source) ', x_source +                                &
                            MAX(r_source, r2_source)
                        STOP

                    END IF

                    IF ((y_source - MAX(r_source, r2_source)) .LE. Y0 + cell_size) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                        WRITE (*, *) 'SOURCE TOO LARGE'
                        WRITE (*, *) ' y_source - MAX(r_source,r2_source) ', y_source -                                &
                            MAX(r_source, r2_source)
                        STOP

                    END IF

                    IF ((y_source + MAX(r_source, r2_source)) .GE. Y0 + (comp_cells_y - 1)*cell_size) THEN

                        WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                        WRITE (*, *) 'SOURCE TOO LARGE'
                        WRITE (*, *) ' y_source + MAX(r_source,r2_source) ', y_source +                                &
                            MAX(r_source, r2_source)
                        STOP

                    END IF

                END IF

                IF (lateral_source_flag) THEN

                    IF (source_layer<1 .OR. source_layer>n_layers)                                                     &
                        CALL fatal_error('SOURCE_LAYER must be between 1 and N_LAYERS')

                    IF ((source_side .NE. 'E') .AND. (source_side .NE. 'W') .AND.                                      &
                        (source_side .NE. 'S') .AND. (source_side .NE. 'N')) THEN

                        WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                        WRITE (*, *) 'SOURCE_SIDE SHOULD BE: E, W, N or S'
                        WRITE (*, *) 'SOURCE_SIDE', source_side
                        STOP

                    END IF

                    IF ((source_side .EQ. 'E') .OR. (source_side .EQ. 'W')) THEN

                        IF (y1_source .GE. y2_source) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'Y1_SOURCE >= Y2_SOURCE'
                            WRITE (*, *) y1_source, y2_source
                            STOP

                        END IF

                        IF (y1_source .LE. Y0) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'Y1_SOURCE TOO SMALL'
                            WRITE (*, *) ' y1_source', y1_source
                            STOP

                        END IF

                        IF (y2_source .GE. Y0 + comp_cells_y*cell_size) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'Y2_SOURCE TOO LARGE'
                            WRITE (*, *) ' y2_source', y2_source
                            STOP

                        END IF

                        source_length = y2_source - y1_source

                    END IF

                    IF ((source_side .EQ. 'S') .OR. (source_side .EQ. 'N')) THEN

                        IF (x1_source .GE. x2_source) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'X1_SOURCE >= X2_SOURCE'
                            WRITE (*, *) x1_source, x2_source
                            STOP

                        END IF

                        IF (x1_source .LE. X0) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'X1_SOURCE TOO SMALL'
                            WRITE (*, *) ' X1_source', X1_source
                            WRITE (*, *) 'X0', X0
                            STOP

                        END IF

                        IF (x2_source .GE. X0 + comp_cells_x*cell_size) THEN

                            WRITE (*, *) 'ERROR: problem with namelist ', TRIM(source_name)
                            WRITE (*, *) 'X2_SOURCE TOO LARGE'
                            WRITE (*, *) ' x2_source', x2_source
                            STOP

                        END IF

                        source_length = x2_source - x1_source

                    END IF

                END IF

                IF ((ANY(alphas_source(1:n_solid) .EQ. -1.0_wp)) .AND.                                                 &
                    (ANY(xs_source(1:n_solid) .EQ. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'alphas_source =', alphas_source(1:n_solid)
                    WRITE (*, *) 'xs_source =', xs_source(1:n_solid)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF ((ANY(alphas_source(1:n_solid) .GT. -1.0_wp)) .AND.                                                 &
                    (ANY(xs_source(1:n_solid) .GT. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'DEFINE ONLY solid volume fract. or solid mass fract.'
                    WRITE (*, *) 'alphas_source =', alphas_source(1:n_solid)
                    WRITE (*, *) 'xs_source =', xs_source(1:n_solid)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF ((ANY(alphag_source(1:n_add_gas) .EQ. -1.0_wp)) .AND.                                               &
                    (ANY(xg_source(1:n_add_gas) .EQ. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'alphag_source =', alphag_source(1:n_add_gas)
                    WRITE (*, *) 'xg_source =', xg_source(1:n_add_gas)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF ((ANY(alphag_source(1:n_add_gas) .GT. -1.0_wp)) .AND.                                               &
                    (ANY(xg_source(1:n_add_gas) .GT. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'DEFINE ONLY add.gas volume fract. or mass fract.'
                    WRITE (*, *) 'alphag_source =', alphag_source(1:n_add_gas)
                    WRITE (*, *) 'xg_source =', xg_source(1:n_add_gas)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF ((ANY(alphas_source(1:n_solid) .GT. -1.0_wp)) .AND.                                                 &
                    (ANY(xg_source(1:n_add_gas) .GT. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'DEFINE ONLY volume fractions or mass fractions'
                    WRITE (*, *) 'alphas_source =', alphas_source(1:n_solid)
                    WRITE (*, *) 'xg_source =', xg_source(1:n_add_gas)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF

                IF ((ANY(xs_source(1:n_solid) .GT. -1.0_wp)) .AND.                                                     &
                    (ANY(alphag_source(1:n_add_gas) .GT. -1.0_wp))) THEN

                    WRITE (*, *) 'ERROR: problem with namelist RADIAL_VOLUME_PARAMETERS'
                    WRITE (*, *) 'DEFINE ONLY volume fractions or mass fractions'
                    WRITE (*, *) 'xs_source =', xs_source(1:n_solid)
                    WRITE (*, *) 'alphag_source =', alphag_source(1:n_add_gas)
                    WRITE (*, *) 'Please check the input file'
                    STOP

                END IF


                IF (.NOT. bottom_fissural_source_flag) THEN

                    IF (ANY(time_param .LT. 0.0_wp)) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: problem with namelist RADIAL_SOURCEPARAMETERS'
                        WRITE (*, *) 'time_param =', time_param
                        time_param(1) = t_end
                        time_param(2) = t_end
                        time_param(3) = 0.0_wp
                        time_param(4) = t_end
                        WRITE (*, *) 'CHANGED TO time_param =', time_param
                        WRITE (*, *) 'Radial source now constant in time'
                        WRITE (*, *)

                    ELSE

                        IF (time_param(2) .GT. time_param(1)) THEN

                            WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCEPARAMETERS'
                            WRITE (*, *) 'time_param(1),time_param(2) =', time_param(1:2)
                            WRITE (*, *) 'time_param(1) must be larger than time_param(2)'
                            STOP

                        END IF

                        IF (time_param(3) .GT. (0.5_wp*time_param(2))) THEN

                            WRITE (*, *) 'ERROR: problem with namelist RADIAL_SOURCE_PARAMETERS'
                            WRITE (*, *) 'time_param(3) =', time_param(3)
                            WRITE (*, *) 'time_param(3) must be smaller than 0.5*time_param(2)'
                            STOP

                        END IF

                    END IF

                END IF

                ! Optional piecewise-constant velocity history for the bottom source
                IF ((n_intervals .GT. 0) .AND. (.NOT. bottom_fissural_source_flag)) THEN

                    IF (.NOT. bottom_radial_source_flag) THEN
                        WRITE (*, *) 'ERROR: N_INTERVALS can only be used with BOTTOM_RADIAL_SOURCE_FLAG = T'
                        STOP

                    END IF

                    IF (n_intervals .GT. 100) THEN
                        WRITE (*, *) 'ERROR: N_INTERVALS must be <= 100'
                        STOP

                    END IF

                    IF (t_intervals(1) .NE. 0.0_wp) THEN
                        WRITE (*, *) 'WARNING: source is off before T_INTERVALS(1) =',                                 &
                                t_intervals(1)

                    END IF

                    IF (t_intervals(1) .LT. 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: T_INTERVALS(1) must be >= 0'
                        STOP

                    END IF

                    IF (vel_intervals(1) .LT. 0.0_wp) THEN
                        WRITE (*, *) 'ERROR: VEL_INTERVALS(1) must be >= 0'
                        STOP

                    END IF

                    DO i = 2, n_intervals

                        IF (t_intervals(i) .LT. 0.0_wp) THEN
                            WRITE (*, *) 'ERROR: T_INTERVALS(', i, ') must be >= 0'
                            STOP

                        END IF

                        IF (vel_intervals(i) .LT. 0.0_wp) THEN
                            WRITE (*, *) 'ERROR: VEL_INTERVALS(', i, ') must be >= 0'
                            STOP

                        END IF

                        IF (t_intervals(i) .LE. t_intervals(i-1)) THEN
                            WRITE (*, *) 'ERROR: T_INTERVALS must be monotonically increasing'
                            STOP

                        END IF

                    END DO

                    IF (verbose_level .GE. 0) THEN
                        WRITE (*, *) 'Variable velocity intervals mode active'

                        DO i = 1, n_intervals
                            WRITE (*, *) '  t =', t_intervals(i), ' vel =', vel_intervals(i)

                        END DO

                    END IF

                END IF

                composition_by_volume = .NOT. ANY(xs_source(1:n_solid) .GT. -1.0_wp)
                alphas_given(1:n_solid) = alphas_source(1:n_solid)
                alphag_given(1:n_add_gas) = alphag_source(1:n_add_gas)

                IF (.NOT. ANY(xs_source(1:n_solid) .GT. -1.0_wp)) THEN

                    CALL evaluate_mixture_from_volume(                                                                 &
                        ! IN
                    T_source, alphag_source(1:n_add_gas),                                                              &
                    ! INOUT
                    alphas_source(1:n_solid),                                                                          &
                    ! OUT
                    rho_m, inv_rho_m, rho_c, xs_source(1:n_solid),                                                     &
                    xg_source(1:n_add_gas), xc_source, sp_heat_c,                                                      &
                    sp_heat_mix)

                END IF

                ! Source composition is canonical from here on, including for the
                ! bottom radial source, which does not enter the source-flow setup.
                IF (.NOT.normalize_face_composition(xs_source(1:n_solid),xg_source(1:n_add_gas)))                      &
                    CALL fatal_error('Invalid source material composition')

                ! Every fissure carries the source composition at its own
                ! temperature. Converting volume fractions once, at T_FISSURES(1),
                ! and rebuilding the mixture at another fissure's temperature changed
                ! the solid volume fraction of that fissure.
                IF (bottom_fissural_source_flag) THEN

                    ALLOCATE (xs_fissures(n_solid, n_fissures))
                    ALLOCATE (xg_fissures(n_add_gas, n_fissures))

                    DO i = 1, n_fissures

                        IF (composition_by_volume) THEN

                            alphas_fissure(1:n_solid) = alphas_given(1:n_solid)
                            CALL evaluate_mixture_from_volume(                                                         &
                                    ! IN
                            T_fissures(i), alphag_given(1:n_add_gas),                                                  &
                            ! INOUT
                            alphas_fissure(1:n_solid),                                                                 &
                            ! OUT
                            rho_m_fissure, inv_rho_m_fissure, rho_c_fissure,                                           &
                            xs_fissures(:, i), xg_fissures(:, i),                                                      &
                            xc_fissure, sp_heat_c_fissure, sp_heat_mix_fissure)

                            IF (.NOT.normalize_face_composition(xs_fissures(:,i),xg_fissures(:,i)))                    &
                                CALL fatal_error('Invalid fissure material composition')

                        ELSE

                            xs_fissures(:, i) = xs_source(1:n_solid)
                            xg_fissures(:, i) = xg_source(1:n_add_gas)

                        END IF

                    END DO

                END IF

                ALLOCATE (qp_source(n_vars))

                IF (lateral_source_flag .OR. radial_source_flag) THEN

                    ! compute the velocity, given the Richardson number

                    ! fix an initial velocity
                    IF (Ri_source .NE. -1.0_wp) vel_source = 1.0_wp

                    IF (mfr_source .GE. 0.0_wp) h_source = 1.0_wp

                    ! define the physical variable from the source values and the
                    ! initial velocity
                    qp_source = 0.0_wp
                    qp_source(idx_h) = h_source

                    qp_source(idx_T) = T_source

                    CALL evaluate_mixture(T_source,xs_source(1:n_solid),xg_source(1:n_add_gas),                        &
                        rho_m,inv_rho_m,rho_c,inv_rho_c,sp_heat_mix,sp_heat_c,                                         &
                        alphas_source(1:n_solid),alphag_source(1:n_add_gas))

                    WRITE (*, *) 'Source solid volume fraction =', alphas_source(1:n_solid)

                    IF (n_add_gas .GT. 0) THEN

                        WRITE (*, *) 'Source add.gas volue fraction =',                                                &
                            alphag_source(1:n_add_gas)

                    END IF


                    qp_source(5:4 + n_solid) = xs_source(1:n_solid)
                    qp_source(4 + n_solid + 1:4 + n_solid + n_add_gas) =                                               &
                        xg_source(1:n_add_gas)

                    qp_source(idx_u) = vel_source
                    qp_source(idx_v) = 0.0_wp

                    ! Evaluate source density and Richardson through the canonical state.
                    CALL initialize_physical_state_real(source_state)
                    CALL build_physical_state_from_qp(qp_source,source_state,accepted=source_state_ok)
                    IF (.NOT.source_state_ok) CALL fatal_error('Invalid source physical state')
                    Ri=source_state%Ri
                    rho_m=source_state%rho_m
                    rho_c=source_state%rho_c
                    red_grav=source_state%g_prime
                    sp_heat_c=source_state%cp_c
                    sp_heat_mix=source_state%cp_m

                    WRITE (*, *) 'Source density =', rho_m, '(kg/m3)'
                    WRITE (*, *) 'Source reduced gravity =', red_grav, '(m/s2)'

                    IF ( Ri_source .GE. 0.0_wp .AND. red_grav .LE. 0.0_wp ) THEN
                        WRITE (*, *) 'ERROR: Source reduced gravity must be positive when RI_SOURCE is specified'
                        ERROR STOP 1

                    END IF

                    IF (mfr_source .GE. 0.0_wp) THEN

                        IF (Ri_source .GE. 0.0_wp) THEN
                            ! mfr and Ri given as input

                            h_source = (mfr_source/(source_length*rho_m)                                               &
                                            *SQRT(Ri_source/red_grav))**(2.0_wp/3.0_wp)

                            qp_source(idx_h) = h_source

                            qp_source(idx_T) = T_source

                            qp_source(5:4 + n_solid) = xs_source(1:n_solid)
                            qp_source(4 + n_solid + 1:4 + n_solid + n_add_gas) =                                       &
                                xg_source(1:n_add_gas)

                            qp_source(idx_u) = vel_source
                            qp_source(idx_v) = 0.0_wp

                            ! compute the Richardson number for vel = 1.0
                            CALL build_physical_state_from_qp(qp_source,source_state,accepted=source_state_ok)
                            IF (.NOT.source_state_ok) CALL fatal_error('Invalid source physical state')
                            Ri=source_state%Ri
                            rho_m=source_state%rho_m
                            rho_c=source_state%rho_c
                            red_grav=source_state%g_prime
                            sp_heat_c=source_state%cp_c
                            sp_heat_mix=source_state%cp_m

                            ! compute the correct velocity for the desired Richardson number
                            vel_source = SQRT(red_grav*h_source/Ri_source)

                        ELSE

                            ! mfr and velocity

                            CALL build_physical_state_from_qp(qp_source,source_state,accepted=source_state_ok)
                            IF (.NOT.source_state_ok) CALL fatal_error('Invalid source physical state')
                            Ri=source_state%Ri
                            rho_m=source_state%rho_m
                            rho_c=source_state%rho_c
                            red_grav=source_state%g_prime
                            sp_heat_c=source_state%cp_c
                            sp_heat_mix=source_state%cp_m

                            h_source = mfr_source/(source_length*rho_m*                                                &
                                                            vel_source)

                        END IF

                    ELSE

                        IF (Ri_source .GE. 0.0_wp) THEN

                            ! compute the correct velocity for the desired Richardson number
                            vel_source = SQRT(Ri/Ri_source)

                        END IF

                    END IF

                    qp_source(idx_h) = h_source

                    qp_source(idx_u) = vel_source

                    ! Check that the Richardson number is correct
                    CALL build_physical_state_from_qp(qp_source,source_state,accepted=source_state_ok)
                    IF (.NOT.source_state_ok) CALL fatal_error('Invalid source physical state')
                    Ri=source_state%Ri
                    rho_m=source_state%rho_m
                    rho_c=source_state%rho_c
                    red_grav=source_state%g_prime
                    sp_heat_c=source_state%cp_c
                    sp_heat_mix=source_state%cp_m

                    WRITE (*, *) 'Source Richardson number =', Ri
                    WRITE (*, *) 'Source velocity =', vel_source, ' (m/s)'
                    WRITE (*, *) 'Source thickness =', h_source, '(m)'

                    mfr = rho_m*h_source*source_length*vel_source
                    WRITE (*, *) 'Source mass flow rate =', mfr, '(kg/s)'
                    WRITE (*, *)

                END IF

            END IF

        END IF source_flag

        ! ------- READ runout_parameters NAMELIST -----------------------------------

        IF (output_runout_flag) THEN

            READ (input_unit, runout_parameters, IOSTAT=ios)

            IF (ios .NE. 0) THEN

                WRITE (*, *) 'IOSTAT=', ios
                WRITE (*, *) 'ERROR: problem with namelist RUNOUT_PARAMETERS'
                WRITE (*, *) 'Please check the input file'
                WRITE (*, runout_parameters)
                STOP

            ELSE

                REWIND (input_unit)

            END IF

            IF ((x0_runout .EQ. -1.0_wp) .AND. (y0_runout .EQ. -1.0_wp)) THEN

                WRITE (*, *) 'Runout reference location not defined'

                IF (collapsing_volume_flag) THEN

                    x0_runout = x_collapse
                    y0_runout = y_collapse
                    WRITE (*, *) 'New reference location defined from collapse (x,y)'
                    WRITE (*, *) 'x0_runout =', x0_runout
                    WRITE (*, *) 'y0_runout =', y0_runout

                END IF

                IF (radial_source_flag .OR. bottom_radial_source_flag) THEN

                    x0_runout = x_source
                    y0_runout = y_source
                    WRITE (*, *) 'New reference location defined from source'
                    WRITE (*, *) 'x0_runout =', x0_runout
                    WRITE (*, *) 'y0_runout =', y0_runout

                ELSEIF (bottom_fissural_source_flag) THEN

                    x0_runout = SUM(x_fissures_end_points(:,1:n_fissures)) /                                           &
                    REAL(2*n_fissures,wp)
                    y0_runout = SUM(y_fissures_end_points(:,1:n_fissures)) /                                           &
                    REAL(2*n_fissures,wp)
                    WRITE (*, *) 'New runout reference location defined from fissures'
                    WRITE (*, *) 'x0_runout =', x0_runout
                    WRITE (*, *) 'y0_runout =', y0_runout

                END IF

            ELSE

                IF (x0_runout .LT. x0) THEN

                    WRITE (*, *) 'Computational domain problem'
                    WRITE (*, *) 'x0_runout < x0', x0, x0_runout
                    STOP

                END IF

                IF (x0 .GT. x0 + comp_cells_x*cell_size) THEN

                    WRITE (*, *) 'Computational domain problem'
                    WRITE (*, *) 'x0_runout > x0+comp_cells_x*cell_size', x0,                                          &
                    x0_runout + comp_cells_x*cell_size
                    STOP

                END IF

                IF (y0_runout .LT. y0) THEN

                    WRITE (*, *) 'Computational domain problem'
                    WRITE (*, *) 'y0_runout < y0', y0, y0_runout
                    STOP

                END IF

                IF (y0 .GT. y0 + comp_cells_y*cell_size) THEN

                    WRITE (*, *) 'Computational domain problem'
                    WRITE (*, *) 'y0_runout > y0+comp_cells_y*cell_size', y0,                                          &
                    y0_runout + comp_cells_y*cell_size
                    STOP

                END IF

            END IF

            runout_file = TRIM(run_name)//'_runout'//'.csv'

            mass_center_file = TRIM(run_name)//'_mass_center'//'.csv'

        ! Opening is deferred until the binary-restart time/history are known.

        END IF

        !------ search for check points --------------------------------------------

        REWIND (input_unit)

        tend1 = .FALSE.

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Searching for probes coords'

        n_probes = 0

        probes_search: DO

            READ (input_unit, *, END=300) card

            IF (TRIM(card) == 'PROBES_COORDS') THEN

                EXIT probes_search

            END IF

        END DO probes_search

        READ (input_unit, *) n_probes

        WRITE (*, *) 'n_probes ', n_probes

        READ (input_unit, *) dt_probes

        WRITE (*, *) 'dt_probes ', dt_probes

        ALLOCATE (probes_coords(2, n_probes))

        DO k = 1, n_probes

            READ (input_unit, *) probes_coords(1:2, k)

            IF (verbose_level .GE. 0) WRITE (*, *) k, probes_coords(1:2, k)

        END DO

        GOTO 310
        300 tend1 = .TRUE.
        310 CONTINUE

        ! Use one validation and derived-coefficient path for both layer configurations.
        REWIND (input_unit)
        IF (rheology_l1%stochastic_rheology_flag .OR. stochastic_l1%stochastic_transport_flag) &
            CALL validate_stochastic_layer(stochastic_l1,rheology_l1,1)
        IF (n_layers==2) THEN
            IF (rheology_l2%stochastic_rheology_flag .OR. stochastic_l2%stochastic_transport_flag) &
                CALL validate_stochastic_layer(stochastic_l2,rheology_l2,2)
        END IF

        ! ----- end search for check points -----------------------------------------

        ! Physical material and gravity parameters are complete at this point.
        ! Validate profile selections against the resolved physical configuration.
        CALL read_layer_profiles(input_unit)
        CALL validate_layer_profile_rheology(1,rheology_flag,rheology_l1)
        IF (n_layers==2) CALL validate_layer_profile_rheology(2,rheology_flag,rheology_l2)
        CLOSE (input_unit)

        restart_extension = ''

        IF (restart) THEN
            dot_idx = LEN_TRIM(restart_file)
            IF (dot_idx >= 4) restart_extension = restart_file(dot_idx-3:dot_idx)

        END IF

        binary_restart_output = restart .AND. restart_extension == '.bin'
        allow_in_place_restart = .FALSE.

        IF (binary_restart_output .AND. TRIM(restart_file) == 'restart.bin') THEN

            IF (LEN_TRIM(output_base_directory) > 0) THEN
                in_place_restart_path = TRIM(output_base_directory)
                IF (in_place_restart_path(LEN_TRIM(in_place_restart_path):                                             &
                                                    LEN_TRIM(in_place_restart_path)) /= '/')                           &
                        in_place_restart_path = TRIM(in_place_restart_path)//'/'
                in_place_restart_path = TRIM(in_place_restart_path)//TRIM(run_name)//                                  &
                                                '/restart/restart.bin'
                INQUIRE(FILE=TRIM(in_place_restart_path), EXIST=allow_in_place_restart)

            END IF

        END IF

        CALL initialize_output_paths(output_base_directory, run_name, output_overwrite, allow_in_place_restart)

        IF (allow_in_place_restart) THEN
            in_place_restart_path = output_file_path('restart', 'restart.bin')
            restart_file = TRIM(in_place_restart_path)

        END IF

        bak_name = output_file_path('metadata', TRIM(run_name)//'.bak')
        runout_file = output_file_path('diagnostics', TRIM(run_name)//'_runout.csv')
        mass_center_file = output_file_path('diagnostics',                                                             &
            TRIM(run_name)//'_mass_center.csv')

        IF (.NOT. binary_restart_output) CALL write_param_backup()

    END SUBROUTINE read_param

    !******************************************************************************
    !> \brief Write the effective input backup after output paths are initialized.
    !> @details Write the resolved configuration to the metadata backup, including the
    !> layer-qualified settings and the profile and source configuration. The backup
    !> represents the effective parameters rather than a verbatim copy of the input.
    !******************************************************************************
    SUBROUTINE write_param_backup()
        INTEGER :: k

        OPEN (backup_unit, file=bak_name, status='replace', delim='quote')

        stochastic_flag=rheology_l1%stochastic_rheology_flag
        pore_pressure_flag=pore_pressure_l1%pore_pressure_flag
        WRITE (backup_unit, run_parameters)

        IF (restart) THEN

            WRITE (backup_unit, newrun_parameters)
            WRITE (backup_unit, restart_parameters)
            IF (bottom_fissural_source_flag)                                                                           &
                WRITE (backup_unit, fissural_source_parameters)

        ELSE

            WRITE (backup_unit, newrun_parameters)

            IF ((radial_source_flag) .OR. (bottom_radial_source_flag)) THEN
                WRITE (backup_unit, radial_source_parameters)

            ELSEIF (bottom_fissural_source_flag) THEN

                WRITE (backup_unit, fissural_source_parameters)

            ELSEIF (lateral_source_flag) THEN

                WRITE (backup_unit, lateral_source_parameters)

            ELSE

                WRITE (backup_unit, initial_conditions)

            END IF

        END IF

        IF (comp_cells_x .GT. 1) THEN

            WRITE (backup_unit, west_boundary_conditions)
            WRITE (backup_unit, east_boundary_conditions)

        END IF

        IF (comp_cells_y .GT. 1) THEN

            WRITE (backup_unit, north_boundary_conditions)
            WRITE (backup_unit, south_boundary_conditions)

        END IF

        WRITE (backup_unit, numeric_parameters)

        WRITE (backup_unit, expl_terms_parameters)

        IF (rheology_flag) WRITE (backup_unit, rheology_parameters)


        CALL write_layer_profiles(backup_unit)
        CALL write_mass_exchange_parameters(backup_unit)
        CALL write_interlayer_parameters(backup_unit)
        WRITE (backup_unit, solid_transport_parameters)
        WRITE (backup_unit, substrate_parameters)
        WRITE (backup_unit, gas_transport_parameters)

        IF (liquid_flag) WRITE (backup_unit, liquid_transport_parameters)
        IF (lava_flag) WRITE (backup_unit, lava_transport_parameters)

        IF (radial_source_flag .OR. bottom_radial_source_flag) &
            WRITE (backup_unit, radial_source_parameters)
        IF (bottom_fissural_source_flag) WRITE (backup_unit, fissural_source_parameters)

        IF (rheology_l1%stochastic_rheology_flag .OR. stochastic_l1%stochastic_transport_flag) THEN
            sym_noise=stochastic_l1%sym_noise
            std_max=stochastic_l1%std_max
            tau_stochastic=stochastic_l1%tau_stochastic
            length_spatial_corr=stochastic_l1%length_spatial_corr
            noise_pow_val=stochastic_l1%noise_pow_val
            noise_activation_velocity=stochastic_l1%noise_activation_velocity
            stochastic_seed=stochastic_l1%stochastic_seed
            stoch_transport_flag=stochastic_l1%stochastic_transport_flag
            WRITE(backup_unit,stochastic_parameters)
        END IF

        IF (pore_pressure_l1%pore_pressure_flag) WRITE (backup_unit, pore_pressure_parameters)

        IF (output_runout_flag) WRITE (backup_unit, runout_parameters)

        IF ((COUNT(thickness_levels0 .GT. 0.0_wp) .GT. 0) .OR.                                                         &
            (COUNT(dyn_pres_levels0 .GT. 0.0_wp) .GT. 0)) THEN

            WRITE (backup_unit, vulnerability_table_parameters)

        END IF

        IF (n_probes .GT. 0) THEN

            WRITE (backup_unit, *) '''PROBES_COORDS'''
            WRITE (backup_unit, *) n_probes
            WRITE (backup_unit, *) dt_probes

            DO k = 1, n_probes

                WRITE (backup_unit, 109) probes_coords(1:2, k)

                109     FORMAT(2(1x, e14.7))

            END DO

        END IF

        CLOSE (backup_unit)

    END SUBROUTINE write_param_backup

    !******************************************************************************
    !> \brief Reread the run-control namelist while a simulation is running.
    !> @details Reread RUN_PARAMETERS and report changes to final time, output cadence,
    !> physical output flags and verbosity. If all physical output formats are disabled,
    !> set the output interval beyond the simulated duration.
    !
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \note Reads input_file and updates shared run-control/output settings; model structure and
    !>       state-array allocation are not rebuilt.
    !******************************************************************************

    SUBROUTINE update_param

        IMPLICIT none

        INTEGER :: ios

        CHARACTER(LEN=40) :: run_name_org
        LOGICAL :: restart_org
        REAL(wp) :: t_start_org
        REAL(wp) :: t_end_org
        REAL(wp) :: dt_output_org
        LOGICAL :: output_cons_flag_org
        LOGICAL :: output_esri_flag_org
        INTEGER :: verbose_level_org

        run_name_org = run_name
        restart_org = restart
        t_start_org = t_start
        t_end_org = t_end
        dt_output_org = dt_output
        output_cons_flag_org = output_cons_flag
        output_esri_flag_org = output_esri_flag
        verbose_level_org = verbose_level

        OPEN (input_unit, FILE=input_file, STATUS='old')

        ! ------- READ run_parameters NAMELIST -----------------------------------
        READ (input_unit, run_parameters, IOSTAT=ios)

        IF (ios .NE. 0) THEN

            WRITE (*, *) 'IOSTAT=', ios
            WRITE (*, *) 'ERROR: problem with namelist RUN_PARAMETERS'
            WRITE (*, *) 'Please check the input file'
            STOP

        ELSE

            REWIND (input_unit)

        END IF

        CLOSE (input_unit)

        IF (t_end_org .NE. t_end) THEN

            WRITE (*, *) 'Modified input file: t_end =', t_end

        END IF

        IF ((.NOT. output_cons_flag) .AND. (.NOT. output_esri_flag) .AND.                                              &
            (.NOT. output_netcdf_flag)) THEN

            dt_output = 2.0*(t_end - t_start)

        ELSE

            IF (dt_output_org .NE. dt_output) THEN

                WRITE (*, *) 'Modified input file: dt_output =', dt_output

            END IF

        END IF

        IF (output_cons_flag_org .NEQV. output_cons_flag) THEN

            WRITE (*, *) 'Modified input file: output_cons_flag =', output_cons_flag

        END IF

        IF (output_esri_flag_org .NEQV. output_esri_flag) THEN

            WRITE (*, *) 'Modified input file: output_esri_flag =', output_esri_flag

        END IF

        IF (verbose_level_org .NE. verbose_level) THEN

            WRITE (*, *) 'Modified input file: verbose_level =', verbose_level

        END IF

        run_name_org = run_name
        restart_org = restart
        t_start_org = t_start

        CLOSE (input_unit)

    END SUBROUTINE update_param

    !******************************************************************************
    !> \brief Load and map text/ESRI initial-state files onto the computational grid.
    !> @details Initialize the shared erodible inventory and read the requested layer states.
    !> For raster initialization, overlap-average thickness onto the computational grid,
    !> construct primitive composition and convert it with the canonical state mapping.
    !> When requested and supported, subtract the initial thickness from the substrate
    !> and refresh geometry. For conservative text snapshots, check component layout,
    !> inactive optional equations and consistent layer output indices. Refresh shared
    !> substrate totals after initialization.
    !
    !> This subroutine is called when the parameter "restart" in the input
    !> file is TRUE. Then the initial solution is read from a file.
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \param[in,out] state Simulation cell states and accumulated diagnostics.
    !> \param[in,out] domain Active-cell/face lists and reconstruction halo for this simulation.
    !******************************************************************************

    SUBROUTINE read_solution(state, domain)

        ! External procedures
        USE geometry_2d, ONLY: interp_2d_scalarB, regrid_scalar

        ! External variables
        USE geometry_2d, ONLY: comp_cells_x, x0, comp_cells_y, y0, dx, dy
        USE geometry_2d, ONLY: B_cent, B_vertex
        USE geometry_2d, ONLY: project_cell_field_to_vertices,                                                         &
                refresh_topography_geometry
        USE init_2d, ONLY: thickness_init, erodible_init
        USE parameters_2d, ONLY: n_vars
        IMPLICIT none

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(INOUT) :: domain

        ! The input phase prepares erodible_init before state allocation.
        ! Initialize the owned inventory here, then apply any collapsing correction.

        CHARACTER(LEN=15) :: chara

        INTEGER :: j, k

        INTEGER :: dot_idx

        LOGICAL :: lexist

        CHARACTER(LEN=30) :: string

        CHARACTER(LEN=3) :: check_file

        INTEGER :: ncols, nrows, nodata_value

        REAL(wp) :: xllcorner, yllcorner, cellsize

        REAL(wp) :: xj, yk

        REAL(wp) :: thickness_interp

        REAL(wp), ALLOCATABLE :: thickness_input(:, :)
        REAL(wp), ALLOCATABLE :: thickness_vertex(:, :)
        REAL(wp), ALLOCATABLE :: thickness_layers(:,:,:)

        REAL(wp), ALLOCATABLE :: x1(:), y1(:)

        REAL(wp) :: xl, xr, yl, yr

        REAL(wp) :: rho_c, rho_m, inv_rho_m, mass_fract(n_solid)
        REAL(wp) :: initial_temperature, initial_u, initial_v, initial_alphas(n_solid)
        LOGICAL :: primitive_mode,profile_ok
        REAL(wp) :: qp_initial(n_vars)
        REAL(wp) :: alphag_init_local(n_add_gas)
        REAL(wp) :: xg_init(n_add_gas), xc_init
        REAL(wp) :: sp_heat_c, sp_heat_mix

        INTEGER :: solid_idx

        INTEGER :: stoch_idx, pore_idx

        INTEGER :: i_vars, i_solid
        INTEGER :: snapshot_iostat
        CHARACTER(LEN=32*(n_vars+2)) :: snapshot_record

        INTEGER :: i_file, layer, layer_output_idx, n_layer_files
        REAL(wp) :: current_release_time

        ! The input layout is fixed before populating the conservative and primitive state.
        CALL configure_canonical_state_indices()
        ! Initialize the simulation-owned erodible inventory from input rasters.
        ! A later collapse correction in this routine may replace these values.
        DO i_solid=1,n_solid
            state%erodible(i_solid,:,:)=erodible_fract(i_solid)*                                                       &
                    (1.0_wp-substrate%erodible_porosity)*erodible_init(:,:)

        END DO

        ALLOCATE (thickness_init(comp_cells_x, comp_cells_y))

        thickness_init(:, :) = 0.0_wp

        restart_file=restart_files(1)
        IF (n_layers==2 .AND. TRIM(restart_file)=='NONE') restart_file=restart_files_l2(1)
        IF (TRIM(restart_file)=='NONE') THEN
            check_file='asc'
        ELSE
            dot_idx=SCAN(TRIM(restart_file),'.',.TRUE.)
            IF (dot_idx==0) CALL fatal_error('Invalid initial state filename extension')
            check_file=restart_file(dot_idx+1:dot_idx+3)
        END IF
        primitive_mode=check_file=='asc'
        IF (n_layers==2 .AND. check_file/='asc' .AND. check_file/='q_2') &
            CALL fatal_error('Two-layer text initialization needs .asc or .q_2d files')
        IF (n_layers==2 .AND. primitive_mode) THEN
            ALLOCATE(thickness_layers(comp_cells_x,comp_cells_y,2))
            thickness_layers=0.0_wp
        END IF

        IF (check_file .EQ. 'asc') THEN

            IF (liquid_flag .AND. gas_flag) THEN

                WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
                WRITE (*, *) 'When restarting from .asc file only'
                WRITE (*, *) 'one of these parameters must be set to .TRUE.'
                WRITE (*, *) 'LIQUID_FLAG', liquid_flag
                WRITE (*, *) 'GAS_FLAG', liquid_flag
                WRITE (*, *) 'Please check the input file'
                CLOSE (restart_unit)
                STOP

            ELSEIF ((.NOT. liquid_flag) .AND. (.NOT. gas_flag)) THEN

                WRITE (*, *) 'ERROR: problem with namelist NEWRUN_PARAMETERS'
                WRITE (*, *) 'When restarting from .asc file only one'
                WRITE (*, *) 'of these parameters must be set to .TRUE.'
                WRITE (*, *) 'LIQUID_FLAG', liquid_flag
                WRITE (*, *) 'GAS_FLAG', liquid_flag
                WRITE (*, *) 'Please check the input file'
                CLOSE (restart_unit)
                STOP

            ELSEIF (gas_flag) THEN

                IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Carrier phase: gas'

            ELSEIF (liquid_flag) THEN

                IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Carrier phase: liquid'

            END IF

        END IF

        DO layer=1,n_layers
            n_layer_files=n_restart_files
            IF (layer==2) n_layer_files=n_restart_files_l2

            DO i_file=1,n_layer_files
                IF (layer==1) THEN
                    restart_file=restart_files(i_file)
                    current_release_time=release_time(i_file)
                ELSE
                    restart_file=restart_files_l2(i_file)
                    current_release_time=release_time_l2(i_file)
                END IF
                IF (TRIM(restart_file)=='NONE') CYCLE

                INQUIRE (FILE=restart_file, exist=lexist)

                WRITE (*, *)

                IF (lexist .EQV. .FALSE.) THEN

                    WRITE (*, *) 'Restart: ', TRIM(restart_file), ' not found'
                    STOP

                ELSE

                    OPEN (restart_unit, FILE=restart_file, STATUS='old')

                    IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Restart: ', TRIM(restart_file), &
                        ' found'

                    WRITE (*, *) 'Release time: ', current_release_time

                END IF

                dot_idx = SCAN(restart_file, ".", .TRUE.)

                check_file = restart_file(dot_idx + 1:dot_idx + 3)

                IF (check_file .EQ. 'asc') THEN

                    READ (restart_unit, *) chara, ncols
                    READ (restart_unit, *) chara, nrows
                    READ (restart_unit, *) chara, xllcorner
                    READ (restart_unit, *) chara, yllcorner
                    READ (restart_unit, *) chara, cellsize
                    READ (restart_unit, *) chara, nodata_value

                    ALLOCATE (thickness_input(ncols, nrows))

                    IF ((xllcorner - x0) .GT. 1.E-5_wp*cellsize) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: initial solution and domain extent'
                        WRITE (*, *) 'xllcorner greater than x0', xllcorner, x0

                    END IF

                    IF ((yllcorner - y0) .GT. 1.E-5_wp*cellsize) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: initial solution and domain extent'
                        WRITE (*, *) 'yllcorner greater then y0', yllcorner, y0

                    END IF

                    IF (x0 + cell_size*(comp_cells_x + 1) - (xllcorner + cellsize*(ncols + 1)) &
                        .GT. 1.E-5_wp*cellsize) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: initial solution and domain extent'
                        WRITE (*, *) 'xrrcorner greater than ', xllcorner, x0

                    END IF

                    IF (x0 + cell_size*(comp_cells_x + 1) - (xllcorner + cellsize*(ncols + 1)) &
                        .GT. 1.E-5_wp*cellsize) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: initial solution and domain extent'
                        WRITE (*, *) 'yllcorner greater then y0', yllcorner, y0

                    END IF

                    IF (cellsize .NE. cell_size) THEN

                        WRITE (*, *)
                        WRITE (*, *) 'WARNING: changing resolution of restart'
                        WRITE (*, *) 'cellsize not equal to cell_size', cellsize, cell_size
                        WRITE (*, *)

                    END IF

                    DO k = 1, nrows

                        WRITE (*, FMT="(A1,A,t21,F6.2,A)", ADVANCE="NO") ACHAR(13), &
                        & " Percent Complete: ", (REAL(k)/REAL(nrows))*100.0, "%"

                        READ (restart_unit, *) thickness_input(1:ncols, nrows - k + 1)

                    END DO

                    WRITE (*, *)

                    WHERE (thickness_input .EQ. nodata_value)

                        thickness_input = 0.0_wp

                    END WHERE

                    IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Total volume from restart =', &
                        cellsize**2*SUM(thickness_input)

                    !----- NEW INITIALIZATION OF THICKNESS FROM RESTART
                    ALLOCATE (x1(ncols + 1), y1(nrows + 1))

                    DO j = 1, ncols + 1

                        x1(j) = xllcorner + (j - 1)*cellsize

                    END DO

                    DO k = 1, nrows + 1

                        y1(k) = yllcorner + (k - 1)*cellsize

                    END DO

                    DO j = 1, comp_cells_x

                        xl = x0 + (j - 1)*cell_size
                        xr = x0 + (j)*cell_size

                        DO k = 1, comp_cells_y

                            yl = y0 + (k - 1)*cell_size
                            yr = y0 + (k)*cell_size

                            ! Map raster thickness to the computational cells by overlap averaging.
                            CALL regrid_scalar(x1, y1, thickness_input, xl, xr, yl, yr, thickness_interp)

                            IF (n_layers==2) THEN
                                thickness_layers(j,k,layer)=thickness_layers(j,k,layer)+thickness_interp
                            ELSE
                                thickness_init(j,k)=thickness_init(j,k)+thickness_interp
                            END IF

                            IF (thickness_interp .GT. 0.0_wp) THEN

                                domain%solve_mask_time(j, k) = current_release_time

                            END IF

                        END DO

                    END DO

                    DEALLOCATE (thickness_input)

                    DEALLOCATE (x1, y1)

                END IF

                CLOSE (restart_unit)

            END DO
        END DO

        IF (primitive_mode) THEN
            IF (n_layers==2 .AND. subtract_init_flag) &
                CALL fatal_error('Two-layer SUBTRACT_INIT_FLAG with raster initialization is not validated')
            output_idx=0
            DO layer=1,n_layers
                IF (n_layers==2) THEN
                    thickness_init=thickness_layers(:,:,layer)
                    IF (.NOT.ANY(thickness_init>0.0_wp)) CYCLE
                END IF
                IF (layer==1) THEN
                    initial_temperature=T_init
                    initial_u=u_init
                    initial_v=v_init
                    initial_alphas=alphas_init(1:n_solid)
                ELSE
                    initial_temperature=T_init_l2
                    initial_u=u_init_l2
                    initial_v=v_init_l2
                    initial_alphas=0.01_wp*sed_vol_perc_l2
                END IF
                IF (subtract_init_flag) THEN

                    WRITE (*, *) 'Subtracting initial thickness from nodal topography'
                    ALLOCATE( thickness_vertex(comp_cells_x+1,comp_cells_y+1) )
                    CALL project_cell_field_to_vertices(thickness_init, thickness_vertex)
                    B_vertex = B_vertex - thickness_vertex
                    DEALLOCATE( thickness_vertex )
                    CALL refresh_topography_geometry

                    IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

                        IF (MAXVAL(erodible_init(:, :)) .GT. 0.0_wp) THEN

                            WRITE (*, *)
                            WRITE (*, *) 'Subtracting initial thickness from erodible thickness'
                            erodible_init(:, :) = erodible_init(:, :) - thickness_init(:, :)* &
                                (SUM(initial_alphas(1:n_solid))/ &
                                                            (1.0_wp - substrate%erodible_porosity))

                            IF (MINVAL(erodible_init(:, :)) .LT. 0.0_wp) THEN

                                WRITE (*, *) 'WARNING: MINVAL(erodible_init) = ', &
                                    MINVAL(erodible_init(:, :))
                                WRITE (*, *) 'Initial erodible thick. negative values changed to 0'

                                erodible_init = MAX(0.0_wp, erodible_init)

                            END IF

                            DO i_solid = 1, n_solid

                                state%erodible(i_solid, :, :) = erodible_fract(i_solid)* &
                            (1.0_wp - substrate%erodible_porosity)*erodible_init(:, :)

                            END DO

                            WRITE (*, *)

                        END IF

                    END IF

                END IF

                !----- END NEW INITIALIZATION OF THICKNESS FROM RESTART

                alphag_init_local = 0.0_wp
                CALL evaluate_mixture_from_volume( &
                        ! IN
                    initial_temperature, alphag_init_local, &
                ! INOUT
                    initial_alphas, &
                ! OUT
                rho_m, inv_rho_m, rho_c, &
                mass_fract, xg_init, xc_init, sp_heat_c, sp_heat_mix)

                IF (has_nonuniform_profiles(layer)) THEN
                    qp_initial=0.0_wp
                    qp_initial(idx_T)=initial_temperature
                    qp_initial(idx_u)=initial_u
                    qp_initial(idx_v)=initial_v
                    qp_initial(idx_solid_first:idx_solid_last)=mass_fract
                    qp_initial(idx_add_gas_first:idx_add_gas_last)=xg_init
                    IF (idx_stoch>0) qp_initial(idx_stoch)=1.0_wp
                    IF (idx_pore>0) qp_initial(idx_pore)=1.0_wp

                    DO k=1,comp_cells_y
                        DO j=1,comp_cells_x
                            qp_initial(idx_h)=thickness_init(j,k)
                            ! Apply the canonical conservative mapping, including the selected profile.
                            CALL primitive_to_conservative(qp_initial,state%q(:,layer,j,k),profile_ok,                 &
                                profile=layer_profiles(layer)%table)
                            IF (.NOT.profile_ok) CALL fatal_error('Invalid nonuniform raster initial state')
                        END DO
                    END DO
                ELSE
                    state%q(idx_totMassEqn,layer, :, :) = thickness_init(:, :)*rho_m

                    IF (VERBOSE_LEVEL .GE. 0) THEN

                        WRITE (*, *) 'Total volume on computational grid =', cell_size**2*                             &
                            SUM(thickness_init(:, :))
                        WRITE (*, *) 'Total mass on computational grid =', cell_size**2*                               &
                            SUM(state%q(idx_totMassEqn,layer, :, :))

                    END IF
                    ! rhom*h*u
                    state%q(idx_uEqn,layer, :, :) = state%q(idx_totMassEqn,layer, :, :)*initial_u
                    ! rhom*h*v
                    state%q(idx_vEqn,layer, :, :) = state%q(idx_totMassEqn,layer, :, :)*initial_v

                    ! energy (total or internal)
                    state%q(idx_engyEqn,layer, :, :) = 0.0_wp

                    WHERE (thickness_init .GT. 0.0_wp)

                        state%q(idx_engyEqn,layer, :, :) =                                                             &
                            state%q(idx_totMassEqn,layer, :, :)*initial_temperature*sp_heat_mix

                    END WHERE

                    DO solid_idx = 5, 4 + n_solid

                        ! rhos*h*alphas
                        state%q(solid_idx,layer, :, :) = 0.0_wp

                        WHERE (thickness_init .GT. 0.0_wp)

                            state%q(solid_idx,layer, :, :) = thickness_init(:, :)*                                     &
                                                        rho_s(solid_idx - 4)*initial_alphas(solid_idx - 4)

                        END WHERE

                    END DO

                    WRITE (*, *) 'MAXVAL(q(5,:,:))', MAXVAL(state%q(5:4 + n_solid,layer, :, :))

                    IF (VERBOSE_LEVEL .GE. 0) THEN

                        WRITE (*, *) 'Total sediment volume =', cell_size**2*SUM(thickness_init*                       &
                                                                                                    SUM(initial_alphas))

                    END IF

                    DO stoch_idx = 5 + n_solid + n_add_gas, 4 + n_solid + n_add_gas + n_stoch_vars

                        ! rho_m*h*Zs
                        state%q(stoch_idx,layer, :, :) = 0.0_wp

                        WHERE (thickness_init .GT. 0.0_wp)

                            state%q(stoch_idx,layer, :, :) = thickness_init(:, :)*rho_m*1.0_wp

                        END WHERE

                    END DO

                    DO pore_idx = 5 + n_solid + n_add_gas + n_stoch_vars, 4 + n_solid + n_add_gas                      &
                        + n_stoch_vars + n_pore_vars

                        ! rho_m*h*Zs
                        state%q(pore_idx,layer, :, :) = 0.0_wp

                        WHERE (thickness_init .GT. 0.0_wp)

                            state%q(pore_idx,layer, :, :) = thickness_init(:, :)*rho_m*1.0_wp

                        END WHERE

                    END DO

                END IF

                output_idx = 0

                IF (verbose_level .GE. 1) THEN

                    WRITE (*, *) 'Min q(1,:,:) =', MINVAL(state%q(idx_totMassEqn,layer, :, :))
                    WRITE (*, *) 'Max q(1,:,:) =', MAXVAL(state%q(idx_totMassEqn,layer, :, :))
                    WRITE (*, *) 'SUM(q(1,:,:)) =', SUM(state%q(idx_totMassEqn,layer, :, :))

                    DO k = 1, nrows

                        WRITE (*, *) k, B_cent(:, k)
                        CALL debug_pause('initial topography row')

                    END DO

                    WRITE (*, *) 'SUM(B_cent(:,:)) =', SUM(B_cent(:, :))
                    CALL debug_pause('initial topography summary')

                END IF

                WRITE (*, *) 'n_vars', n_vars

                IF (layer==1) alphas_init(1:n_solid)=initial_alphas
            END DO
            IF (ALLOCATED(thickness_layers)) DEALLOCATE(thickness_layers)
        END IF

        IF (check_file .EQ. 'q_2') THEN

            DO layer=1,n_layers

                restart_file=restart_files(1)
                IF (layer==2) restart_file=restart_files_l2(1)
                IF (INDEX(TRIM(restart_file),'.q_2d')==0) &
                    CALL fatal_error('Conservative initialization expects a .q_2d file for each layer')
                OPEN (restart_unit, FILE=restart_file, STATUS='old')

                DO k = 1, comp_cells_y

                    DO j = 1, comp_cells_x

                        ! Read one cell record, accepting whitespace-separated legacy inputs
                        ! and full-precision snapshots without crossing into the next cell.
                        READ (restart_unit,'(A)',IOSTAT=snapshot_iostat) snapshot_record
                        IF (snapshot_iostat/=0) CALL fatal_error('Cannot read conservative snapshot record')
                        READ (snapshot_record,*,IOSTAT=snapshot_iostat) xj,yk,                                        &
                            (state%q(i_vars,layer,j,k),i_vars=1,n_vars)
                        IF (snapshot_iostat/=0) CALL fatal_error('Invalid conservative snapshot record')

                        IF (state%q(idx_totMassEqn,layer,j,k)<=0.0_wp) &
                            state%q(1:n_vars,layer,j,k)=0.0_wp

                        DO solid_idx=5,4+n_solid
                            IF (state%q(solid_idx,layer,j,k)<=0.0_wp) state%q(solid_idx,layer,j,k)=0.0_wp
                        END DO

                    END DO

                    READ (restart_unit, *)

                END DO

                IF (n_layers==2 .AND. idx_stoch>0) THEN
                    IF (layer==1 .AND. .NOT.stochastic_l1%stochastic_transport_flag) THEN
                        IF (ANY(state%q(idx_stoch,layer,:,:)/=0.0_wp)) &
                            CALL fatal_error('Inactive L1 stochastic initial component is nonzero')
                    ELSEIF (layer==2 .AND. .NOT.stochastic_l2%stochastic_transport_flag) THEN
                        IF (ANY(state%q(idx_stoch,layer,:,:)/=0.0_wp)) &
                            CALL fatal_error('Inactive L2 stochastic initial component is nonzero')
                    END IF
                END IF
                IF (n_layers==2 .AND. idx_pore>0) THEN
                    IF (layer==1 .AND. .NOT.pore_pressure_l1%pore_pressure_flag) THEN
                        IF (ANY(state%q(idx_pore,layer,:,:)/=0.0_wp)) &
                            CALL fatal_error('Inactive L1 Darcy initial component is nonzero')
                    ELSEIF (layer==2 .AND. .NOT.pore_pressure_l2%pore_pressure_flag) THEN
                        IF (ANY(state%q(idx_pore,layer,:,:)/=0.0_wp)) &
                            CALL fatal_error('Inactive L2 Darcy initial component is nonzero')
                    END IF
                END IF

                IF (VERBOSE_LEVEL>=0) WRITE (*, *) 'Total mass =', &
                    dx*dy*SUM(state%q(idx_totMassEqn,layer,:,:))

                DO solid_idx=5,4+n_solid
                    IF (VERBOSE_LEVEL>=0) WRITE (*, *) 'Total sediment mass =', &
                        dx*dy*SUM(state%q(solid_idx,layer,:,:))
                END DO

                j=SCAN(restart_file,'.',.TRUE.)
                string=TRIM(restart_file(j-4:j-1))
                READ (string, *) layer_output_idx
                IF (layer==1) THEN
                    output_idx=layer_output_idx
                ELSEIF (layer_output_idx/=output_idx) THEN
                    CALL fatal_error('L1/L2 initial snapshots have different time indices')
                END IF

                IF (VERBOSE_LEVEL>=0) THEN
                    WRITE (*, *)
                    WRITE (*, *) 'Starting from output index ', output_idx
                END IF

                CLOSE(restart_unit)

            END DO

        END IF

        ! Keep aggregate substrate diagnostics consistent with the initial inventory.
        CALL state%refresh_substrate_totals()

    END SUBROUTINE read_solution

    !******************************************************************************
    !> \brief Read and overlap-average the erodible-layer raster onto computational cells.
    !> @details Read the ESRI raster header and reverse the north-first row ordering into
    !> internal grid order. Overlap-average the supplied erodible thickness onto the
    !> computational cells, using the startup erodible field before state initialization.
    !
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \note Reads erodible_file and grid coordinates. Fills erodible_init during startup.
    !******************************************************************************

    SUBROUTINE read_erodible

        ! External procedures
        USE geometry_2d, ONLY: interp_2d_scalarB, regrid_scalar
        ! External variables
        USE geometry_2d, ONLY: comp_cells_x, x0, comp_cells_y, y0
        USE init_2d, ONLY: erodible_init

        IMPLICIT none

        CHARACTER(LEN=15) :: chara

        INTEGER :: j, k

        INTEGER :: dot_idx

        LOGICAL :: lexist

        CHARACTER(LEN=3) :: check_file

        INTEGER :: ncols, nrows, nodata_value

        REAL(wp) :: xllcorner, yllcorner, cellsize

        REAL(wp), ALLOCATABLE :: erodible_input(:, :)

        REAL(wp), ALLOCATABLE :: x1(:), y1(:)

        REAL(wp) :: xl, xr, yl, yr

        INQUIRE (FILE=substrate%erodible_file, exist=lexist)

        WRITE (*, *)

        IF (lexist .EQV. .FALSE.) THEN

            WRITE (*, *) 'Erodible file: ', TRIM(substrate%erodible_file), ' not found'
            STOP

        END IF

        OPEN (erodible_unit, FILE=substrate%erodible_file, STATUS='old')

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Erodible file: ',                                                      &
        TRIM(substrate%erodible_file), ' found'

        dot_idx = SCAN(substrate%erodible_file, ".", .TRUE.)

        check_file = substrate%erodible_file(dot_idx + 1:dot_idx + 3)

        IF (check_file .NE. 'asc') THEN

            WRITE (*, *) 'Erodible file not in the right format (*.asc)'
            STOP

        END IF

        READ (erodible_unit, *) chara, ncols
        READ (erodible_unit, *) chara, nrows
        READ (erodible_unit, *) chara, xllcorner
        READ (erodible_unit, *) chara, yllcorner
        READ (erodible_unit, *) chara, cellsize
        READ (erodible_unit, *) chara, nodata_value

        ALLOCATE (erodible_input(ncols, nrows))

        IF ((xllcorner - x0) .GT. 1.E-5_wp*cellsize) THEN

            WRITE (*, *)
            WRITE (*, *) 'WARNING: initial solution and domain extent'
            WRITE (*, *) 'xllcorner greater than x0', xllcorner, x0

        END IF

        IF ((yllcorner - y0) .GT. 1.E-5_wp*cellsize) THEN

            WRITE (*, *)
            WRITE (*, *) 'WARNING: initial solution and domain extent'
            WRITE (*, *) 'yllcorner greater then y0', yllcorner, y0

        END IF

        IF (x0 + cell_size*(comp_cells_x + 1) - (xllcorner + cellsize*(ncols + 1))                                     &
            .GT. 1.E-5_wp*cellsize) THEN

            WRITE (*, *)
            WRITE (*, *) 'WARNING: initial solution and domain extent'
            WRITE (*, *) 'xrrcorner greater than ', xllcorner, x0

        END IF

        IF (y0 + cell_size*(comp_cells_y + 1) - (yllcorner + cellsize*(nrows + 1))                                     &
            .GT. 1.E-5_wp*cellsize) THEN

            WRITE (*, *)
            WRITE (*, *) 'WARNING: initial solution and domain extent'
            WRITE (*, *) 'upper y extent of erodible layer smaller than domain'

        END IF

        IF (cellsize .NE. cell_size) THEN

            WRITE (*, *)
            WRITE (*, *) 'WARNING: changing resolution of erodible layer'
            WRITE (*, *) 'cellsize not equal to cell_size', cellsize, cell_size
            WRITE (*, *)

        END IF

        DO k = 1, nrows

            WRITE (*, FMT="(A1,A,t21,F6.2,A)", ADVANCE="NO") ACHAR(13),                                                &
            & " Percent Complete: ", (REAL(k)/REAL(nrows))*100.0, "%"

            ! Reverse ESRI north-first rows into the internal grid ordering.
            READ (erodible_unit, *) erodible_input(1:ncols, nrows - k + 1)

        END DO

        CLOSE (erodible_unit)

        WRITE (*, *)
        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'Total erodible volume =',                                              &
        cellsize**2*SUM(erodible_input)

        WHERE (erodible_input .EQ. nodata_value)

            erodible_input = 0.0_wp

        END WHERE

        !----- NEW INITIALIZATION OF THICKNESS FROM RESTART
        ALLOCATE (x1(ncols + 1), y1(nrows + 1))

        DO j = 1, ncols + 1

            x1(j) = xllcorner + (j - 1)*cellsize

        END DO

        DO k = 1, nrows + 1

            y1(k) = yllcorner + (k - 1)*cellsize

        END DO

        DO j = 1, comp_cells_x

            xl = x0 + (j - 1)*cell_size
            xr = x0 + (j)*cell_size

            DO k = 1, comp_cells_y

                yl = y0 + (k - 1)*cell_size
                yr = y0 + (k)*cell_size

                ! Average the input substrate thickness over the computational cell.
                CALL regrid_scalar(x1, y1, erodible_input, xl, xr, yl, yr, erodible_init(j, k))

            END DO

        END DO

        IF (VERBOSE_LEVEL .GE. 0) THEN

            WRITE (*, *) 'Total erodible volume on computational grid =',                                              &
                cell_size**2*SUM(erodible_init(:, :))

        END IF

        RETURN

    END SUBROUTINE read_erodible

    !******************************************************************************
    !> \brief Write the scheduled solution snapshots and advance the output index.
    !> @details Increment the output index and create the snapshot directory when needed.
    !> Dispatch enabled conservative, ESRI and NetCDF outputs, including layer budgets
    !> and shared substrate fields. Write the output manifest only after the field
    !> writers return, preserving the association between snapshot index and time.
    !
    !
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 07/10/2016
    !
    !>
    !> \param[in] time Current simulation time [s].
    !> \param[in,out] state Current state; its physical cache is refreshed for output when needed.
    !> \param[in,out] runtime Current time and output schedule.
    !******************************************************************************

    SUBROUTINE output_solution(time, state, runtime)

        USE geometry_2d, ONLY: comp_cells_x, B_cent, comp_cells_y, x_comp,                                             &
                                        y_comp

        USE parameters_2d, ONLY: n_vars
        USE parameters_2d, ONLY: dt_output

        IMPLICIT none

        !> Current simulation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Current state; its physical cache is refreshed for output when needed.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Current time and output schedule.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        CHARACTER(LEN=:), ALLOCATABLE :: idx_string

        INTEGER :: j, k
        INTEGER :: i_vars,output_layer_unit

        output_idx = output_idx + 1

        idx_string = snapshot_index_label(output_idx - 1)
        IF (output_cons_flag .OR. output_esri_flag)                                                                    &
            CALL begin_snapshot(output_idx - 1, time, binary_restart_output)

        IF (output_netcdf_flag) CALL write_netcdf_timestep(time, state)
        IF (n_layers==2) CALL write_two_layer_budget(time,state,idx_string)

        IF (output_cons_flag) THEN

            IF (n_layers==2) THEN
                output_file_2d=snapshot_file_path(TRIM(run_name)//'_L1_'//idx_string//'.q_2d')
            ELSE
                output_file_2d=snapshot_file_path(TRIM(run_name)//'_'//idx_string//'.q_2d')
            END IF

            IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_file_2d)

            OPEN (output_unit_2d, FILE=output_file_2d, status='unknown', form='formatted')
            IF (n_layers==2) THEN
                OPEN(NEWUNIT=output_layer_unit, &
                    FILE=snapshot_file_path(TRIM(run_name)//'_L2_'//idx_string//'.q_2d'), &
                    STATUS='REPLACE',FORM='FORMATTED')
            END IF

            IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

                output_file_erosion = snapshot_file_path(                                                              &
                        TRIM(run_name)//'_erosion_'//idx_string//'.q_2d')
                output_file_erodible = snapshot_file_path(                                                             &
                        TRIM(run_name)//'_erodible_'//idx_string//'.q_2d')
                OPEN (output_unit_erosion, FILE=output_file_erosion, status='unknown',                                 &
                        form='formatted')
                OPEN (output_unit_erodible, FILE=output_file_erodible, status='unknown',                               &
                        form='formatted')

            END IF

            IF (mass_exchange_l1%deposition%settling_flag) THEN

                output_file_deposit = snapshot_file_path(                                                              &
                        TRIM(run_name)//'_deposit_'//idx_string//'.q_2d')
                OPEN (output_unit_deposit, FILE=output_file_deposit, status='unknown',                                 &
                        form='formatted')

            END IF

            IF (substrate%topo_change_flag) THEN

                output_file_B = snapshot_file_path(TRIM(run_name)//'_B_'//idx_string//'.q_2d')
                OPEN (output_unit_B, FILE=output_file_B, status='unknown', form='formatted')

            END IF


            DO k = 1, comp_cells_y

                DO j = 1, comp_cells_x

                    WRITE (output_unit_2d, '(*(ES25.16E3))') x_comp(j), y_comp(k),                              &
                    (state%q(i_vars,1, j, k), i_vars=1, n_vars)
                    IF (n_layers==2) WRITE(output_layer_unit,'(*(ES25.16E3))') &
                        x_comp(j),y_comp(k),(state%q(i_vars,2,j,k),i_vars=1,n_vars)

                    IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

                        WRITE (output_unit_erosion, '(*(ES25.16E3))') x_comp(j), y_comp(k),                     &
                            (state%erosion(j, k, i_vars), i_vars=1, n_solid)

                        WRITE (output_unit_erodible, '(*(ES25.16E3))') x_comp(j), y_comp(k),                    &
                            (state%erodible(i_vars, j, k), i_vars=1, n_solid)

                    END IF

                    IF (mass_exchange_l1%deposition%settling_flag) THEN

                        WRITE (output_unit_deposit, '(*(ES25.16E3))') x_comp(j), y_comp(k),                     &
                            (state%deposit(j, k, i_vars), i_vars=1, n_solid)

                    END IF

                    IF (substrate%topo_change_flag) THEN

                        WRITE (output_unit_B, '(*(ES25.16E3))') x_comp(j), y_comp(k),                           &
                            B_cent(j, k)

                    END IF

                END DO

                WRITE (output_unit_2d, *) ' '
                IF (n_layers==2) WRITE(output_layer_unit,*) ' '

                IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

                    WRITE (output_unit_erosion, *) ' '
                    WRITE (output_unit_erodible, *) ' '

                END IF

                IF (mass_exchange_l1%deposition%settling_flag) WRITE (output_unit_deposit, *) ' '

                IF (substrate%topo_change_flag) WRITE (output_unit_B, *) ' '

            END DO

            WRITE (output_unit_2d, *) ' '
            WRITE (output_unit_2d, *) ' '

            CLOSE (output_unit_2d)
            IF (n_layers==2) CLOSE(output_layer_unit)

            IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

                WRITE (output_unit_erosion, *) ' '
                WRITE (output_unit_erosion, *) ' '
                CLOSE (output_unit_erosion)

                WRITE (output_unit_erodible, *) ' '
                WRITE (output_unit_erodible, *) ' '
                CLOSE (output_unit_erodible)

            END IF

            IF (mass_exchange_l1%deposition%settling_flag) THEN

                WRITE (output_unit_deposit, *) ' '
                WRITE (output_unit_deposit, *) ' '
                CLOSE (output_unit_deposit)

            END IF

            IF (substrate%topo_change_flag) THEN

                WRITE (output_unit_B, *) ' '
                WRITE (output_unit_B, *) ' '
                CLOSE (output_unit_B)

            END IF

        END IF


        runtime%t_output = time + dt_output

        IF (output_esri_flag) THEN

            CALL output_esri(output_idx, state)

            IF ((time .GE. t_end) .OR. (time .GE. runtime%steady_deadline)) THEN

                CALL output_max(state)

            END IF

        END IF

        ! Publish the manifest record after the field output routines return.
        CALL record_output_manifest(output_idx - 1, time)

    END SUBROUTINE output_solution

    !******************************************************************************
    !> \brief Record the exact scheduled output time in the run manifest.
    !> @details Create a new manifest with its schema or append to an existing validated
    !> restart history. Record the snapshot index and simulation time in high precision
    !> and close the file after each successful output.
    !> \param[in] index Zero-based output index used by snapshot filenames.
    !> \param[in] time Exact simulation time written for this output event [s].
    !******************************************************************************

    SUBROUTINE record_output_manifest(index, time)

        !> Zero-based output index used by snapshot filenames.
        INTEGER, INTENT(IN) :: index

        !> Exact simulation time written for this output event [s].
        REAL(wp), INTENT(IN) :: time

        !> Path of the output or restart file handled by the current procedure.
        CHARACTER(LEN=2048) :: filename

        !> Expected CSV header defining the record schema.
        CHARACTER(LEN=128) :: header

        !> Diagnostic text for the current I/O operation.
        CHARACTER(LEN=512) :: message

        !> True when the queried output file exists.
        LOGICAL :: exists

        !> Fortran I/O status of the current operation.
        INTEGER :: ios

        filename = output_file_path('metadata', 'output_manifest.csv')
        header = 'snapshot_index,time_seconds'
        INQUIRE(FILE=TRIM(filename), EXIST=exists)

        IF (.NOT. output_manifest_initialized) THEN

            IF (binary_restart_output .AND. exists) THEN
                CALL validate_output_manifest(filename, header, index, time)
                OPEN(UNIT=output_manifest_unit, FILE=TRIM(filename), STATUS='OLD',                                     &
                        POSITION='APPEND', ACTION='WRITE', IOSTAT=ios, IOMSG=message)
            ELSE
                OPEN(UNIT=output_manifest_unit, FILE=TRIM(filename), STATUS='REPLACE',                                 &
                        ACTION='WRITE', IOSTAT=ios, IOMSG=message)
                IF (ios == 0) WRITE(output_manifest_unit, '(A)') TRIM(header)

            END IF

            IF (ios /= 0) CALL fatal_error('Cannot open output manifest: '//TRIM(message))
            output_manifest_initialized = .TRUE.
        ELSE
            OPEN(UNIT=output_manifest_unit, FILE=TRIM(filename), STATUS='OLD',                                         &
                    POSITION='APPEND', ACTION='WRITE', IOSTAT=ios, IOMSG=message)
            IF (ios /= 0) CALL fatal_error('Cannot append output manifest: '//TRIM(message))

        END IF

        WRITE(output_manifest_unit, '(I0,",",ES24.16E3)', IOSTAT=ios, IOMSG=message)                                   &
            index, time
        IF (ios /= 0) CALL fatal_error('Cannot write output manifest: '//TRIM(message))
        CLOSE(output_manifest_unit, IOSTAT=ios, IOMSG=message)
        IF (ios /= 0) CALL fatal_error('Cannot close output manifest: '//TRIM(message))
    END SUBROUTINE record_output_manifest

    !******************************************************************************
    !> \brief Validate restart manifest before opening mutable output histories.
    !> @details Check that existing manifest records are compatible with the restored output
    !> index and time. Reject an uncommitted snapshot directory with the next output
    !> index when snapshot-based formats are enabled.
    !> \param[in] runtime Restored output schedule.
    !******************************************************************************
    SUBROUTINE validate_restart_output_manifest(runtime)

        !> Restored output schedule.
        CLASS(runtime_state_type), INTENT(IN) :: runtime

        !> Path of the output or restart file handled by the current procedure.
        CHARACTER(LEN=2048) :: filename

        !> True when the queried output file exists.
        LOGICAL :: exists

        IF (.NOT. binary_restart_output) RETURN
        filename = output_file_path('metadata', 'output_manifest.csv')
        INQUIRE(FILE=TRIM(filename), EXIST=exists)
        IF (exists)                                                                                                    &
            CALL validate_output_manifest(filename, 'snapshot_index,time_seconds', output_idx, runtime%t_output)
        IF (output_cons_flag .OR. output_esri_flag) CALL validate_snapshot_index(output_idx)
    END SUBROUTINE validate_restart_output_manifest

    !******************************************************************************
    !> \brief Validate existing manifest history before appending a restart output.
    !> @details Validate the CSV header, two-column records, consecutive indices and strictly
    !> increasing finite times. Preserve the floating-point exception configuration
    !> while parsing numeric values. Require the next record to continue the history
    !> without rewriting or truncating existing output.
    !> \param[in] filename Manifest path.
    !> \param[in] header Expected CSV header.
    !> \param[in] next_index Index to be appended.
    !> \param[in] next_time Time to be appended.
    !> \note Invalid histories are refused without automatic repair or truncation.
    !******************************************************************************
    SUBROUTINE validate_output_manifest(filename, header, next_index, next_time)
        USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
        USE, INTRINSIC :: ieee_exceptions, ONLY: ieee_get_flag, ieee_get_halting_mode,                                 &
                ieee_overflow, ieee_set_flag, ieee_set_halting_mode
        USE, INTRINSIC :: iso_fortran_env, ONLY: iostat_end

        !> Manifest path.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Expected CSV header.
        CHARACTER(LEN=*), INTENT(IN) :: header

        !> Index to be appended.
        INTEGER, INTENT(IN) :: next_index

        !> Time to be appended.
        REAL(wp), INTENT(IN) :: next_time

        !> Current text record read from the output manifest.
        CHARACTER(LEN=512) :: line

        !> Diagnostic text for the current I/O operation.
        CHARACTER(LEN=512) :: message

        !> Header read from the existing manifest file.
        CHARACTER(LEN=128) :: existing_header

        !> Text representation of the snapshot index in the current record.
        CHARACTER(LEN=128) :: index_text

        !> Text representation of the snapshot time in the current record.
        CHARACTER(LEN=128) :: time_text

        !> Fortran unit opened for the manifest.
        INTEGER :: unit_manifest

        !> I/O status code of the current operation.
        INTEGER :: ierr

        !> Length of the current manifest record.
        INTEGER :: line_length

        !> Separator position in the current manifest record.
        INTEGER :: comma

        !> Parsed snapshot index of the current manifest row.
        INTEGER :: row_index

        !> Snapshot index of the previous manifest row.
        INTEGER :: previous_index

        !> Parsed simulation time of the current manifest row [s].
        REAL(wp) :: row_time

        !> Simulation time of the preceding manifest row [s].
        REAL(wp) :: previous_time

        !> True after the first validated manifest data row.
        LOGICAL :: has_previous

        !> Saved floating-point overflow-halting mode.
        LOGICAL :: overflow_halting

        !> Floating-point overflow status checked while parsing the record.
        LOGICAL :: overflow_flag

        OPEN(NEWUNIT=unit_manifest, FILE=filename, STATUS='OLD', ACTION='READ',                                        &
            IOSTAT=ierr, IOMSG=message)
        IF (ierr /= 0) CALL fatal_error('Cannot read output manifest: '//TRIM(message))
        existing_header = ''
        READ(unit_manifest, '(A)', IOSTAT=ierr) existing_header
        IF (ierr /= 0 .OR. TRIM(existing_header) /= TRIM(header))                                                      &
            CALL fatal_error('Output manifest header is invalid: '//TRIM(filename))

        has_previous = .FALSE.
        previous_index = -1
        previous_time = -HUGE(1.0_wp)

        DO
            READ(unit_manifest, '(A)', IOSTAT=ierr) line
            IF (ierr == iostat_end) EXIT
            IF (ierr /= 0) CALL fatal_error('Cannot read output manifest row: '//TRIM(filename))
            line_length = LEN_TRIM(line)
            IF (line_length == 0) CALL fatal_error('Output manifest has a blank row: '//TRIM(filename))
            comma = INDEX(line(:line_length), ',')
            IF (comma <= 1 .OR. comma >= line_length)                                                                  &
                    CALL fatal_error('Output manifest has a malformed row: '//TRIM(filename))
            IF (INDEX(line(comma+1:line_length), ',') /= 0)                                                            &
                    CALL fatal_error('Output manifest has a malformed row: '//TRIM(filename))

            index_text = ADJUSTL(line(:comma-1))
            time_text = ADJUSTL(line(comma+1:line_length))
            IF (LEN_TRIM(index_text) == 0 .OR. LEN_TRIM(time_text) == 0 .OR.                                           &
                    VERIFY(TRIM(index_text), '0123456789') /= 0 .OR.                                                   &
                    VERIFY(TRIM(time_text), ' +-0123456789.eEdD') /= 0)                                                &
                    CALL fatal_error('Output manifest has a malformed row: '//TRIM(filename))
            READ(index_text, *, IOSTAT=ierr) row_index
            IF (ierr /= 0) CALL fatal_error('Output manifest has an invalid snapshot index: '//TRIM(filename))
            IF (row_index < 0)                                                                                         &
                    CALL fatal_error('Output manifest has an invalid snapshot index: '//TRIM(filename))

            CALL ieee_get_halting_mode(ieee_overflow, overflow_halting)
            CALL ieee_get_flag(ieee_overflow, overflow_flag)
            CALL ieee_set_halting_mode(ieee_overflow, .FALSE.)
            CALL ieee_set_flag(ieee_overflow, .FALSE.)
            READ(time_text, *, IOSTAT=ierr) row_time
            CALL ieee_set_flag(ieee_overflow, overflow_flag)
            CALL ieee_set_halting_mode(ieee_overflow, overflow_halting)
            IF (ierr /= 0) CALL fatal_error('Output manifest has an invalid snapshot time: '//TRIM(filename))
            IF (.NOT. ieee_is_finite(row_time))                                                                        &
                    CALL fatal_error('Output manifest has an invalid snapshot time: '//TRIM(filename))

            IF (has_previous) THEN
                IF (previous_index == HUGE(previous_index))                                                            &
                        CALL fatal_error('Output manifest snapshot index is exhausted: '//TRIM(filename))
                IF (row_index /= previous_index + 1 .OR. row_time <= previous_time)                                    &
                        CALL fatal_error('Output manifest indices or times are discontinuous: '//TRIM(filename))

            END IF

            previous_index = row_index
            previous_time = row_time
            has_previous = .TRUE.

        END DO

        CLOSE(unit_manifest, IOSTAT=ierr, IOMSG=message)
        IF (ierr /= 0) CALL fatal_error('Cannot close output manifest: '//TRIM(message))
        IF (next_index < 0 .OR. .NOT. ieee_is_finite(next_time))                                                       &
            CALL fatal_error('Restart output has an invalid manifest index or time: '//TRIM(filename))

        IF (has_previous) THEN
            IF (previous_index == HUGE(previous_index))                                                                &
                    CALL fatal_error('Output manifest snapshot index is exhausted: '//TRIM(filename))
            IF (next_index /= previous_index + 1 .OR. next_time <= previous_time)                                      &
                    CALL fatal_error('Restart output does not continue the existing manifest: '//TRIM(filename))

        END IF
    END SUBROUTINE validate_output_manifest

    !******************************************************************************
    !> \brief Write accumulated maximum thickness, pressure and velocity fields.
    !> @details Export the accumulated maximum-thickness field, applying the dry-cell mask,
    !> and write the configured vulnerability threshold products. Serialize ESRI rows
    !> from north to south without changing the stored diagnostic fields.
    !
    !> This subroutine write the maximum thickness in the ascii ESRI format.
    !> A masking is applied to the region with thickness less than 1E-5.
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 08/12/2018
    !
    !>
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !******************************************************************************

    SUBROUTINE output_max(state)

        USE geometry_2d, ONLY: grid_output, grid_output_int
        IMPLICIT NONE

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        CHARACTER(LEN=:), ALLOCATABLE :: idx_string

        INTEGER :: j
        INTEGER :: i_pdyn_lev, i_thk_lev, i_table

        !Save max thickness
        output_max_file = output_file_path('diagnostics', TRIM(run_name)//'_max.asc')

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_max_file)

        OPEN (output_max_unit, FILE=output_max_file, status='unknown', form='formatted')

        grid_output = -9999

        WHERE (state%hmax(:, :) .GE. 1.E-5_wp)

            grid_output = state%hmax(:, :)

        END WHERE

        WRITE (output_max_unit, '(A,I5)') 'ncols ', comp_cells_x
        WRITE (output_max_unit, '(A,I5)') 'nrows ', comp_cells_y
        WRITE (output_max_unit, '(A,F15.3)') 'xllcorner ', x0
        WRITE (output_max_unit, '(A,F15.3)') 'yllcorner ', y0
        WRITE (output_max_unit, '(A,F15.3)') 'cellsize ', cell_size
        WRITE (output_max_unit, '(A,I5)') 'NODATA_value ', -9999

        DO j = comp_cells_y, 1, -1

            WRITE (output_max_unit, '(2000ES12.3E3)') grid_output(1:comp_cells_x, j)

        END DO

        CLOSE (output_max_unit)

        i_table = 0

        IF (n_thickness_levels*n_thickness_levels .GT. 1) THEN

            output_VT_file = output_file_path('vulnerability', TRIM(run_name)//'_VT.txt')
            OPEN (output_VT_unit, FILE=output_VT_file, status='unknown',                                               &
                    form='formatted')

            WRITE (output_VT_unit, *) 'ID file        thickness (m)            dynamic                                 &
            &pressure (Pa)'

            DO i_thk_lev = 1, n_thickness_levels

                DO i_pdyn_lev = 1, n_dyn_pres_levels

                    i_table = i_table + 1

                    idx_string = lettera(i_table)

                    WRITE (output_VT_unit, *) idx_string, '      ',                                                    &
                    thickness_levels(i_thk_lev), dyn_pres_levels(i_pdyn_lev)

                    grid_output_int(:, :) = MERGE(1, -9999, state%vuln_table(i_table, :, :))

                    output_max_file = output_file_path('vulnerability',                                                &
                        TRIM(run_name)//'_VT_'//idx_string//'.asc')
                    OPEN (output_max_unit, FILE=output_max_file, status='unknown',                                     &
                            form='formatted')

                    WRITE (output_max_unit, '(A,I5)') 'ncols ', comp_cells_x
                    WRITE (output_max_unit, '(A,I5)') 'nrows ', comp_cells_y
                    WRITE (output_max_unit, '(A,F15.3)') 'xllcorner ', x0
                    WRITE (output_max_unit, '(A,F15.3)') 'yllcorner ', y0
                    WRITE (output_max_unit, '(A,F15.3)') 'cellsize ', cell_size
                    WRITE (output_max_unit, '(A,I5)') 'NODATA_value ', -9999

                    DO j = comp_cells_y, 1, -1

                        WRITE (output_max_unit, '(2000I7)') grid_output_int(1:comp_cells_x, j)

                    END DO

                    CLOSE (output_max_unit)

                END DO

            END DO

            CLOSE (output_VT_unit)

        END IF

        RETURN

    END SUBROUTINE output_max

    !******************************************************************************
    !> \brief Export physical state and deposit fields as ESRI rasters.
    !> @details Export cell-centred flow fields and shared substrate products using the ESRI
    !> ASCII layout and configured snapshot index. Apply output masks and write
    !> class-wise and aggregate deposit and erosion products where applicable.
    !
    !> This subroutine write the thickness in the ascii ESRI format.
    !> A masking is applied to the region with thickness less than 1E-5.
    !
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 15/12/2016
    !
    !>
    !> \param[in] output_idx Snapshot index used in raster filenames.
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !******************************************************************************

    SUBROUTINE output_esri(output_idx, state)

        USE geometry_2d, ONLY: B_cent, grid_output
        USE geometry_2d, ONLY: B_zone
        ! USE geometry_2d, ONLY : comp_interfaces_x , comp_interfaces_y
        IMPLICIT NONE

        !> Snapshot index used in raster filenames.
        INTEGER, INTENT(IN) :: output_idx

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        CHARACTER(LEN=:), ALLOCATABLE :: idx_string
        CHARACTER(LEN=4) :: isolid_string
        INTEGER :: j
        INTEGER :: i_solid

        IF (output_idx .EQ. 1) THEN

            OPEN (dem_esri_unit, FILE=output_file_path('terrain', 'dem_esri.asc'),                                     &
                    status='unknown', form='formatted')

            WRITE (dem_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
            WRITE (dem_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
            WRITE (dem_esri_unit, '(A,F15.3)') 'xllcorner ', x0
            WRITE (dem_esri_unit, '(A,F15.3)') 'yllcorner ', y0
            WRITE (dem_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
            WRITE (dem_esri_unit, '(A,I5)') 'NODATA_value ', -9999

            DO j = comp_cells_y, 1, -1

                WRITE (dem_esri_unit, *) B_cent(1:comp_cells_x, j)

            END DO

            CLOSE (dem_esri_unit)

            IF (mass_exchange_l1%vaporization%liquid_vaporization_flag) THEN

                OPEN (dem_esri_unit, FILE=output_file_path('terrain', 'dem_esri_water.asc'),                           &
                        status='unknown', form='formatted')

                IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING dem_esri_water.asc'

                WRITE (dem_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
                WRITE (dem_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
                WRITE (dem_esri_unit, '(A,F15.3)') 'xllcorner ', x0
                WRITE (dem_esri_unit, '(A,F15.3)') 'yllcorner ', y0
                WRITE (dem_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
                WRITE (dem_esri_unit, '(A,I5)') 'NODATA_value ', -9999

                DO j = comp_cells_y, 1, -1

                    WRITE (dem_esri_unit, *) B_zone(1:comp_cells_x, j)

                END DO

                CLOSE (dem_esri_unit)

            END IF

        END IF

        idx_string = snapshot_index_label(output_idx - 1)

        !Save thickness
        output_esri_file = snapshot_file_path(TRIM(run_name)//'_'//idx_string//'.asc')

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

        OPEN (output_esri_unit, FILE=output_esri_file, status='unknown', form='formatted')

        grid_output = -9999

        WHERE (state%qp(idx_h,1, :, :) .GE. 1.0E-5_wp)

            grid_output = state%qp(idx_h,1, :, :)

        END WHERE

        WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
        WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
        WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
        WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
        WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
        WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

        DO j = comp_cells_y, 1, -1

            WRITE (output_esri_unit, '(2000ES12.3E3)') grid_output(1:comp_cells_x, j)

        END DO

        CLOSE (output_esri_unit)

        !Save temperature
        output_esri_file = snapshot_file_path(TRIM(run_name)//'_T_'//idx_string//'.asc')

        IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

        OPEN (output_esri_unit, FILE=output_esri_file, status='unknown', form='formatted')

        grid_output = -9999

        WHERE (state%qp(idx_h,1, :, :) .GE. 1.0E-5_wp)

            grid_output = state%qp(idx_T,1, :, :)

        END WHERE

        WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
        WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
        WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
        WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
        WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
        WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

        DO j = comp_cells_y, 1, -1

            WRITE (output_esri_unit, '(2000ES12.3E3)') grid_output(1:comp_cells_x, j)

        END DO

        CLOSE (output_esri_unit)

        IF (mass_exchange_l1%deposition%settling_flag .OR. lava_flag) THEN

            !Save solid classes deposit
            DO i_solid = 1, n_solid

                isolid_string = lettera(i_solid)

                output_esri_file = snapshot_file_path(                                                                 &
                    TRIM(run_name)//'_dep_'//isolid_string//'_'//idx_string//'.asc')

                IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

                OPEN (output_esri_unit, FILE=output_esri_file, status='unknown',                                       &
                        form='formatted')

                grid_output = -9999

                WHERE (state%deposit(:, :, i_solid) .GT. 0.0_wp)

                    grid_output = state%deposit(:, :, i_solid)

                END WHERE

                WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
                WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
                WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
                WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
                WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
                WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

                DO j = comp_cells_y, 1, -1

                    WRITE (output_esri_unit, '(2000ES12.3E3)')                                                         &
                    grid_output(1:comp_cells_x, j)

                END DO

                CLOSE (output_esri_unit)

            END DO

            ! Save canonical cumulative deposit thickness: granular or lava.
            output_esri_file = snapshot_file_path(                                                                     &
                TRIM(run_name)//'_depTot_'//idx_string//'.asc')

            IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

            OPEN (output_esri_unit, FILE=output_esri_file, status='unknown',                                           &
                    form='formatted')

            grid_output = -9999

            WHERE (state%deposit_tot(:, :) .GT. 0.0_wp)

                grid_output = state%deposit_tot

            END WHERE

            WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
            WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
            WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
            WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
            WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
            WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

            DO j = comp_cells_y, 1, -1

                WRITE (output_esri_unit, '(2000ES12.3E3)')                                                             &
                    grid_output(1:comp_cells_x, j)

            END DO

            CLOSE (output_esri_unit)

        END IF

        IF (mass_exchange_l1%erosion%coefficient .GT. 0.0_wp) THEN

            !Save erosion
            DO i_solid = 1, n_solid

                isolid_string = lettera(i_solid)

                output_esri_file = snapshot_file_path(                                                                 &
                    TRIM(run_name)//'_ers_'//isolid_string//'_'//idx_string//'.asc')

                IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

                OPEN (output_esri_unit, FILE=output_esri_file, status='unknown',                                       &
                        form='formatted')

                grid_output = -9999

                WHERE (state%erosion(:, :, i_solid) .GT. 0.0_wp)

                    grid_output = state%erosion(:, :, i_solid)

                END WHERE

                WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
                WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
                WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
                WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
                WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
                WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

                DO j = comp_cells_y, 1, -1

                    WRITE (output_esri_unit, '(2000ES12.3E3)')                                                         &
                    grid_output(1:comp_cells_x, j)

                END DO

                CLOSE (output_esri_unit)

            END DO

            ! Save total erosion (solid+continous phase associated with porosity)
            output_esri_file = snapshot_file_path(                                                                     &
                TRIM(run_name)//'_ersTot_'//idx_string//'.asc')

            IF (VERBOSE_LEVEL .GE. 0) WRITE (*, *) 'WRITING ', TRIM(output_esri_file)

            OPEN (output_esri_unit, FILE=output_esri_file, status='unknown',                                           &
                    form='formatted')

            grid_output = -9999

            WHERE (state%erosion_tot(:, :) .GT. 0.0_wp)

                grid_output = state%erosion_tot

            END WHERE

            WRITE (output_esri_unit, '(A,I5)') 'ncols ', comp_cells_x
            WRITE (output_esri_unit, '(A,I5)') 'nrows ', comp_cells_y
            WRITE (output_esri_unit, '(A,F15.3)') 'xllcorner ', x0
            WRITE (output_esri_unit, '(A,F15.3)') 'yllcorner ', y0
            WRITE (output_esri_unit, '(A,F15.3)') 'cellsize ', cell_size
            WRITE (output_esri_unit, '(A,I5)') 'NODATA_value ', -9999

            DO j = comp_cells_y, 1, -1

                WRITE (output_esri_unit, '(2000ES12.3E3)') grid_output(1:comp_cells_x, j)

            END DO

            CLOSE (output_esri_unit)

        END IF

        IF (n_layers==2) CALL output_two_layer_esri(output_idx,state)

    END SUBROUTINE output_esri

    !> @brief Write upper-layer and combined fields using the existing ESRI grid layout.
    !> @details Write upper-layer thickness and temperature, total flow depth and top surface
    !> elevation. Use the appropriate depth mask for each field and the common
    !> computational georeferencing.
    !> @param[in] index Snapshot number, one-based as in output_esri.
    !> @param[in] state Authoritative primitive two-layer state.
    SUBROUTINE output_two_layer_esri(index,state)
        USE geometry_2d, ONLY : B_cent,grid_output

        !> Snapshot number, one-based as in output_esri.
        INTEGER, INTENT(IN) :: index

        !> Authoritative primitive two-layer state.
        CLASS(state_type), INTENT(IN) :: state
        CHARACTER(LEN=:), ALLOCATABLE :: label,filename
        CHARACTER(LEN=24) :: field_name
        INTEGER :: field,unit,j
        REAL(wp), ALLOCATABLE :: depth_total(:,:)

        label=snapshot_index_label(index-1)
        ALLOCATE(depth_total(comp_cells_x,comp_cells_y))
        depth_total=state%qp(idx_h,1,:,:)+state%qp(idx_h,2,:,:)
        DO field=1,4
            grid_output=-9999.0_wp
            SELECT CASE(field)
            CASE(1)
                field_name='_L2_'
                WHERE (state%qp(idx_h,2,:,:)>=1.0E-5_wp)
                    grid_output=state%qp(idx_h,2,:,:)
                END WHERE
            CASE(2)
                field_name='_T_L2_'
                WHERE (state%qp(idx_h,2,:,:)>=1.0E-5_wp)
                    grid_output=state%qp(idx_T,2,:,:)
                END WHERE
            CASE(3)
                field_name='_total_depth_'
                WHERE (depth_total>=1.0E-5_wp)
                    grid_output=depth_total
                END WHERE
            CASE(4)
                field_name='_eta_L2_'
                WHERE (depth_total>=1.0E-5_wp)
                    grid_output=B_cent+depth_total
                END WHERE
            END SELECT
            filename=snapshot_file_path(TRIM(run_name)//TRIM(field_name)//label//'.asc')
            OPEN(NEWUNIT=unit,FILE=filename,STATUS='REPLACE',FORM='FORMATTED')
            WRITE(unit,'(A,I5)') 'ncols ',comp_cells_x
            WRITE(unit,'(A,I5)') 'nrows ',comp_cells_y
            WRITE(unit,'(A,F15.3)') 'xllcorner ',x0
            WRITE(unit,'(A,F15.3)') 'yllcorner ',y0
            WRITE(unit,'(A,F15.3)') 'cellsize ',cell_size
            WRITE(unit,'(A,I5)') 'NODATA_value ',-9999
            DO j=comp_cells_y,1,-1
                WRITE(unit,'(2000ES12.3E3)') grid_output(:,j)
            END DO
            CLOSE(unit)
        END DO
    END SUBROUTINE output_two_layer_esri

    !******************************************************************************
    !> @brief Build the conservation CSV schema for the configured number of layer slots.
    !> @details Construct the ordered CSV columns for the domain-wide mobile budget, shared
    !> substrate inventories and residuals. Append individual layer contributions
    !> when the two-layer architecture is active.
    !> @param[out] header Header of the numeric history, without a trailing comma.
    !> @param[out] columns Number of numeric columns including time.
    SUBROUTINE conservation_budget_schema(header,columns)

        !> Header of the numeric history, without a trailing comma.
        CHARACTER(*), INTENT(OUT) :: header

        !> Number of numeric columns including time.
        INTEGER, INTENT(OUT) :: columns

        !> Ordered field names for the mobile-layer conservation-budget schema.
        CHARACTER(LEN=40), PARAMETER :: fields(budget_mobile_fields)=[CHARACTER(LEN=40) ::                             &
            'mobile_mass','mobile_thermal_energy','initial_mobile_mass','initial_mobile_thermal_energy',               &
            'boundary_mass_in','boundary_thermal_energy_in','sea_mass_removed','sea_thermal_energy_removed',           &
            'spatial_mass_change','spatial_thermal_energy_change','lie_net_mass_change','lie_net_thermal_change',      &
            'flux_assembly_mass_residual','flux_assembly_thermal_residual',                                            &
            'spatial_update_mass_residual','spatial_update_thermal_residual',                                          &
            'injected_mass','injected_thermal_energy',                                                                 &
            'exchange_mass_change','exchange_thermal_change',                                                          &
            'atmospheric_mass_change','atmospheric_heat_input',                                                        &
            'ground_mobile_mass_change','ground_mobile_heat_input',                                                    &
            'deposit_contact_mass_change','deposit_contact_heat_input',                                                &
            'interlayer_mass_change','interlayer_heat_change',                                                         &
            'darcy_mass_change','darcy_heat_change',                                                                   &
            'buoyancy_mass_change','buoyancy_heat_change',                                                             &
            'lava_deposition_mass_change','lava_deposition_heat_change',                                               &
            'solid_deposition_transfer','solid_erosion_transfer',                                                      &
            'source_mass_residual','source_thermal_residual','mobile_mass_residual','mobile_thermal_residual']

        !> Layer-specific suffix used in the budget column names.
        CHARACTER(LEN=3) :: suffix

        !> Index of a field, component or output column.
        INTEGER :: i

        !> Mobile-layer slot index.
        INTEGER :: layer

        header='time'
        DO i=1,SIZE(fields)
            header=TRIM(header)//','//TRIM(fields(i))
        END DO

        header=TRIM(header)//',lava_deposit_mass,lava_deposit_thermal_energy,initial_lava_deposit_mass,'//             &
            'initial_lava_deposit_thermal_energy,solid_deposition_mass,solid_erosion_mass,'//                          &
            'initial_solid_net_exchange,deposit_ground_heat_input,lava_deposit_mass_residual,'//                       &
            'lava_deposit_thermal_residual,solid_exchange_mass_residual,system_mass_residual,system_thermal_residual'
        columns=1+SIZE(fields)+budget_shared_fields

        IF (n_layers==2) THEN
            DO layer=1,n_layers
                WRITE(suffix,'(A,I1)') '_l',layer
                DO i=1,SIZE(fields)
                    header=TRIM(header)//','//TRIM(fields(i))//suffix
                END DO
            END DO
            columns=columns+n_layers*SIZE(fields)
        END IF
    END SUBROUTINE conservation_budget_schema

    !> @brief Integrate canonical mobile inventories and the distinct substrate stores.
    !> @details Integrate conservative mobile mass and thermal energy with the cell area.
    !> For lava, integrate deposit thickness times lava density and stored thermal
    !> energy. For granular material, sum class-wise deposited and eroded thickness
    !> weighted by solid density and cell area. Do not infer mass from primitive depth.
    !> @param[in] state Accepted simulation state.
    !> @param[out] mobile Mass [kg] and sensible heat [J] by layer slot.
    !> @param[out] lava Deposit mass [kg] and sensible heat [J].
    !> @param[out] granular Cumulative deposited and eroded solid masses [kg].
    SUBROUTINE conservation_inventories(state,mobile,lava,granular)
        USE geometry_2d, ONLY : dx,dy

        !> Accepted simulation state.
        CLASS(state_type), INTENT(IN) :: state

        !> Mass [kg] and sensible heat [J] by layer slot.
        REAL(wp), INTENT(OUT) :: mobile(2,2)

        !> Deposit mass [kg] and sensible heat [J].
        REAL(wp), INTENT(OUT) :: lava(2)

        !> Cumulative deposited and eroded solid masses [kg].
        REAL(wp), INTENT(OUT) :: granular(2)

        !> Mobile-layer slot index.
        INTEGER :: layer

        !> Index of a field, component or output column.
        INTEGER :: i

        !> Horizontal cell area [m2].
        REAL(wp) :: area

        area=dx*dy
        mobile=0.0_wp
        lava=0.0_wp
        granular=0.0_wp

        DO layer=1,n_layers
            mobile(:,layer)=area*[SUM(state%q(idx_totMassEqn,layer,:,:)),SUM(state%q(idx_engyEqn,layer,:,:))]
        END DO

        IF (lava_flag) lava=area*[rho_l*SUM(state%deposit_tot),SUM(state%deposit_thermal_energy)]

        DO i=1,n_solid
            granular=granular+area*rho_s(i)*[SUM(state%deposit(:,:,i)),SUM(state%erosion(:,:,i))]
        END DO
    END SUBROUTINE conservation_inventories

    !> @brief Validate restored history before any diagnostic file is opened for writing.
    !> @details Check an existing diagnostic CSV against the restored schema and the last
    !> formatted checkpoint record before opening the history for writing.
    !> @param[in] runtime Checkpointed cumulative ledger.
    SUBROUTINE validate_conservation_budget_history(runtime)

        !> Checkpointed cumulative ledger.
        CLASS(runtime_state_type), INTENT(IN) :: runtime

        !> Expected CSV header defining the record schema.
        CHARACTER(LEN=BUDGET_CSV_LENGTH) :: header

        !> Path of the output or restart file handled by the current procedure.
        CHARACTER(LEN=:), ALLOCATABLE :: filename

        !> Number of data columns required by the conservation budget schema.
        INTEGER :: columns

        !> True when the queried output file exists.
        LOGICAL :: exists

        IF (.NOT.conservation_budget_diagnostic_flag) RETURN
        IF (.NOT.ALLOCATED(runtime%conservation_budget)) CALL fatal_error('Missing conservation budget history')
        CALL conservation_budget_schema(header,columns)
        filename=output_file_path('diagnostics','conservation_budget.csv')
        CALL validate_runout_csv(filename,header,runtime%conservation_budget%last_row,exists,columns)
    END SUBROUTINE validate_conservation_budget_history

    !> @brief Start a new ledger or open an already validated restart history.
    !> @details Establish the initial inventory reference for a fresh run or retain the restored
    !> cumulative ledger for binary continuation. Prepare the CSV history only after
    !> restart validation, retaining the checkpoint anchor for a missing history.
    !> @param[in,out] runtime Owns the sole cumulative ledger and formatted checkpoint tail.
    !> @param[in] state Initialized or restored physical inventories.
    !> @param[in] is_binary_restart Whether cumulative history has been restored.
    SUBROUTINE open_conservation_budget_history(runtime,state,is_binary_restart)

        !> Owns the sole cumulative ledger and formatted checkpoint tail.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        !> Initialized or restored physical inventories.
        CLASS(state_type), INTENT(IN) :: state

        !> Whether cumulative history has been restored.
        LOGICAL, INTENT(IN) :: is_binary_restart

        !> Expected CSV header defining the record schema.
        CHARACTER(LEN=BUDGET_CSV_LENGTH) :: header

        !> Path of the output or restart file handled by the current procedure.
        CHARACTER(LEN=:), ALLOCATABLE :: filename

        !> Diagnostic text for the current I/O operation.
        CHARACTER(LEN=256) :: message

        !> Integrated granular inventories associated with deposition and erosion [kg].
        REAL(wp) :: granular(2)

        !> Number of data columns required by the conservation budget schema.
        INTEGER :: columns

        !> Fortran unit opened for conservation-budget history.
        INTEGER :: unit_budget

        !> Fortran I/O status of the current operation.
        INTEGER :: ios

        !> True when the queried output file exists.
        LOGICAL :: exists

        IF (.NOT.conservation_budget_diagnostic_flag) RETURN
        CALL conservation_budget_schema(header,columns)
        filename=output_file_path('diagnostics','conservation_budget.csv')
        INQUIRE(FILE=filename,EXIST=exists)

        IF (.NOT.is_binary_restart) THEN
            IF (ALLOCATED(runtime%conservation_budget)) DEALLOCATE(runtime%conservation_budget)
            ALLOCATE(runtime%conservation_budget)
            ASSOCIATE (budget=>runtime%conservation_budget)
                CALL conservation_inventories(state,budget%initial_mobile,budget%initial_lava_deposit,granular)
                budget%initial_solid_exchange=granular(1)-granular(2)
            END ASSOCIATE
        ELSE IF (exists) THEN
            RETURN
        END IF

        OPEN(NEWUNIT=unit_budget,FILE=filename,STATUS='REPLACE',ACTION='WRITE',IOSTAT=ios,IOMSG=message)
        CALL check_restart_io(ios,message,'opening conservation budget',filename)
        WRITE(unit_budget,'(A)',IOSTAT=ios,IOMSG=message) TRIM(header)
        CALL check_restart_io(ios,message,'writing conservation budget header',filename)
        IF (is_binary_restart) THEN
            WRITE(unit_budget,'(A)',IOSTAT=ios,IOMSG=message) TRIM(runtime%conservation_budget%last_row)
            CALL check_restart_io(ios,message,'writing conservation budget restart anchor',filename)
        END IF
        CLOSE(unit_budget,IOSTAT=ios,IOMSG=message)
        CALL check_restart_io(ios,message,'closing conservation budget',filename)

        IF (.NOT.is_binary_restart) CALL output_conservation_budget(runtime,state)
    END SUBROUTINE open_conservation_budget_history

    !> @brief Append one accepted output-time record, independent of physical output formats.
    !> @details Integrate current inventories and combine them with cumulative accepted boundary,
    !> sea, spatial and Lie contributions. Report source-resolved mass and thermal
    !> changes, mobile and substrate residuals, and individual layer totals when active.
    !> Write finite values and retain the formatted record as the checkpoint history tail.
    !> @param[in,out] runtime Cumulative history and last successfully written row.
    !> @param[in] state Published physical state at runtime time.
    SUBROUTINE output_conservation_budget(runtime,state)
        USE state_fields, ONLY : finite_real_value

        !> Cumulative history and last successfully written row.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        !> Published physical state at runtime time.
        CLASS(state_type), INTENT(IN) :: state

        !> Current mobile mass and sensible heat by layer [kg,J].
        REAL(wp) :: mobile(2,2)

        !> Current immobile lava mass and sensible heat [kg,J].
        REAL(wp) :: lava(2)

        !> Integrated granular inventories associated with deposition and erosion [kg].
        REAL(wp) :: granular(2)

        !> Conservation-budget field values by quantity, category and layer.
        REAL(wp) :: fields(2,budget_mobile_fields/2,2)

        !> Conservation-budget field values summed over mobile layers.
        REAL(wp) :: totals(2,budget_mobile_fields/2)

        !> Sum of integrated physical source contributions by quantity and layer [kg,J].
        REAL(wp) :: source_total(2,2)

        !> Residual of the immobile lava conservation ledger [kg,J].
        REAL(wp) :: deposit_residual(2)

        !> Residual of the granular solid exchange ledger [kg].
        REAL(wp) :: solid_residual

        !> Residual of the combined conservation ledger [kg,J].
        REAL(wp) :: system_residual(2)

        !> Conservation-budget values in the canonical CSV schema order.
        REAL(wp) :: values(3*budget_mobile_fields+budget_shared_fields)

        !> Formatted conservation-budget data record.
        CHARACTER(LEN=BUDGET_CSV_LENGTH) :: row

        !> Path of the output or restart file handled by the current procedure.
        CHARACTER(LEN=:), ALLOCATABLE :: filename

        !> Diagnostic text for the current I/O operation.
        CHARACTER(LEN=256) :: message

        !> Fortran unit opened for conservation-budget history.
        INTEGER :: unit_budget

        !> Fortran I/O status of the current operation.
        INTEGER :: ios

        !> Mobile-layer slot index.
        INTEGER :: layer

        !> Number of values appended to the current budget row.
        INTEGER :: count

        IF (.NOT.conservation_budget_diagnostic_flag) RETURN
        IF (.NOT.ALLOCATED(runtime%conservation_budget)) CALL fatal_error('Missing conservation budget history')
        ! Recompute the current inventories independently of the cumulative ledger.
        CALL conservation_inventories(state,mobile,lava,granular)

        ASSOCIATE (budget=>runtime%conservation_budget)
            fields(:,1,:)=mobile
            fields(:,2,:)=budget%initial_mobile
            fields(:,3,:)=budget%boundary_in
            fields(:,4,:)=budget%sea_removed
            fields(:,5,:)=budget%spatial_change
            fields(:,6,:)=budget%lie_change
            fields(:,7,:)=budget%spatial_rate_change-budget%boundary_in
            fields(:,8,:)=budget%spatial_change-budget%spatial_rate_change+budget%sea_removed
            fields(:,9:8+BUDGET_SOURCE_COUNT,:)=budget%source_change
            fields(:,9+BUDGET_SOURCE_COUNT,:)=budget%solid_transfer
            source_total=SUM(budget%source_change,DIM=2)
            fields(:,10+BUDGET_SOURCE_COUNT,:)=budget%lie_change-source_total
            fields(:,11+BUDGET_SOURCE_COUNT,:)=mobile-budget%initial_mobile-budget%boundary_in+                        &
                budget%sea_removed-source_total

            totals=SUM(fields(:,:,1:n_layers),DIM=3)
            deposit_residual=lava-budget%initial_lava_deposit+                                                         &
                SUM(budget%source_change(:,BUDGET_LAVA_DEPOSITION,1:n_layers),DIM=2)+                                  &
                SUM(budget%source_change(:,BUDGET_DEPOSIT_CONTACT,1:n_layers),DIM=2)-                                  &
                [0.0_wp,budget%deposit_ground_heat]
            solid_residual=granular(1)-granular(2)-budget%initial_solid_exchange-                                      &
                (SUM(budget%solid_transfer(1,1:n_layers))-SUM(budget%solid_transfer(2,1:n_layers)))
            system_residual=totals(:,11+BUDGET_SOURCE_COUNT)+deposit_residual+[solid_residual,0.0_wp]

            values(1:budget_mobile_fields)=RESHAPE(totals,[budget_mobile_fields])
            count=budget_mobile_fields+budget_shared_fields
            values(budget_mobile_fields+1:count)=[lava,budget%initial_lava_deposit,granular,                           &
                budget%initial_solid_exchange,budget%deposit_ground_heat,deposit_residual,                             &
                solid_residual,system_residual]

            IF (n_layers==2) THEN
                DO layer=1,n_layers
                    values(count+1:count+budget_mobile_fields)=RESHAPE(fields(:,:,layer),[budget_mobile_fields])
                    count=count+budget_mobile_fields
                END DO
            END IF

            IF (.NOT.ALL(finite_real_value(values(1:count)))) CALL fatal_error('Nonfinite conservation budget')
            ! Terminate before writing a separator when the final value is exhausted.
            WRITE(row,'(*(ES24.16E3,:,","))') runtime%t,values(1:count)
            filename=output_file_path('diagnostics','conservation_budget.csv')
            OPEN(NEWUNIT=unit_budget,FILE=filename,STATUS='OLD',POSITION='APPEND',ACTION='WRITE',                      &
                IOSTAT=ios,IOMSG=message)
            CALL check_restart_io(ios,message,'opening conservation budget',filename)
            WRITE(unit_budget,'(A)',IOSTAT=ios,IOMSG=message) TRIM(row)
            CALL check_restart_io(ios,message,'writing conservation budget',filename)
            CLOSE(unit_budget,IOSTAT=ios,IOMSG=message)
            CALL check_restart_io(ios,message,'closing conservation budget',filename)
            budget%last_row=row
        END ASSOCIATE
    END SUBROUTINE output_conservation_budget

    !> \brief Validate existing runout CSVs without opening them for writing.
    !> @details Check the runout and mass-centre histories against their expected schemas and
    !> checkpointed final records before allowing a binary restart to append output.
    !> \param[in] runtime Restored runout history from the binary checkpoint.
    !> \param[out] runout_exists Whether the runout CSV exists.
    !> \param[out] mass_exists Whether the mass-center CSV exists.
    !> \note Both histories are validated before either file can be modified.
    !******************************************************************************
    SUBROUTINE validate_runout_outputs(runtime, runout_exists, mass_exists)

        !> Restored runout history from the binary checkpoint.
        CLASS(runtime_state_type), INTENT(IN) :: runtime

        !> Whether the runout CSV exists.
        LOGICAL, INTENT(OUT) :: runout_exists

        !> Whether the mass-center CSV exists.
        LOGICAL, INTENT(OUT) :: mass_exists
        CHARACTER(LEN=128) :: runout_header, mass_header

        runout_exists = .FALSE.
        mass_exists = .FALSE.
        IF (.NOT. output_runout_flag) RETURN
        IF (.NOT. runtime%runout%initialized)                                                                          &
            CALL fatal_error('Binary restart has no initialized runout history.')
        CALL make_runout_headers(runout_header, mass_header)
        CALL validate_runout_csv(runout_file, runout_header, runtime%runout%runout_row, runout_exists)
        CALL validate_runout_csv(mass_center_file, mass_header, runtime%runout%mass_center_row, mass_exists)
    END SUBROUTINE validate_runout_outputs

    !******************************************************************************
    !> \brief Open runout CSVs after restart history validation has succeeded.
    !> @details Prepare the runout and mass-centre streams using the validated history status.
    !> For a fresh run initialize diagnostic references; for a binary restart preserve
    !> the restored references and previous samples.
    !> \param[in,out] runtime Runout origin on a new run.
    !> \param[in] binary_restart True only for a versioned binary continuation.
    !> \param[in] runout_exists Whether the runout CSV passed validation.
    !> \param[in] mass_exists Whether the mass-center CSV passed validation.
    !> \note Missing files start new segments with the same CSV schema.
    !******************************************************************************
    SUBROUTINE open_runout_outputs(runtime, binary_restart, runout_exists, mass_exists)

        !> Runout origin on a new run.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        !> True only for a versioned binary continuation.
        LOGICAL, INTENT(IN) :: binary_restart

        !> Whether the runout CSV passed validation.
        LOGICAL, INTENT(IN) :: runout_exists

        !> Whether the mass-center CSV passed validation.
        LOGICAL, INTENT(IN) :: mass_exists
        CHARACTER(LEN=128) :: runout_header, mass_header

        IF (.NOT. output_runout_flag) RETURN
        CALL make_runout_headers(runout_header, mass_header)

        IF (.NOT. binary_restart) THEN
            runtime%runout%origin_x = x0_runout
            runtime%runout%origin_y = y0_runout

        END IF

        CALL open_runout_csv(runout_unit, runout_file, runout_header, runout_exists, binary_restart)
        CALL open_runout_csv(mass_center_unit, mass_center_file, mass_header, mass_exists, binary_restart)
    END SUBROUTINE open_runout_outputs

    !******************************************************************************
    !> \brief Format the CSV column headers for runout and mass-center histories.
    !> @details Construct the legacy CSV headers for radial runout, inundated area and front
    !> position, and for mass-centre position and directional advance diagnostics.
    !> \param[out] runout_header Header row for the runout history.
    !> \param[out] mass_header Header row for the mass-center history.
    !******************************************************************************
    SUBROUTINE make_runout_headers(runout_header, mass_header)

        !> Header row for the runout history.
        CHARACTER(LEN=*), INTENT(OUT) :: runout_header

        !> Header row for the mass-center history.
        CHARACTER(LEN=*), INTENT(OUT) :: mass_header

        WRITE(runout_header, '(A13,A13,A13,A17,A17)') 'Time (s),', 'Runout (m),',                                      &
            ' Area (m2),', 'X_runout (m),', 'Y_runout (m)'
        WRITE(mass_header, '(A18,A18,A18,A18,A18)') 'Time (s),',                                                       &
            'Barycenter-x (m),', 'Barycenter-y (m),', 'Baricenter-dx (m),',                                            &
            'Baricenter-dy (m)'
    END SUBROUTINE make_runout_headers

    !******************************************************************************
    !> \brief Check schema, finite ordered samples and exact checkpoint CSV tail.
    !> @details Check the header and expected number of numeric columns, reject nonfinite or
    !> malformed records and require increasing diagnostic times. Compare the final
    !> record with the formatted checkpoint tail. A missing file is handled separately
    !> from an invalid existing history.
    !> \param[in] filename Existing history to validate without writing.
    !> \param[in] header Expected formatted column names.
    !> \param[in] expected_row Last diagnostic row retained in the checkpoint.
    !> \param[out] exists Whether the file exists; absent histories are new segments.
    !> @param[in] n_values Optional number of numeric CSV fields, five by default.
    !> \note No automatic truncation, repair or overwriting is performed. The
    !> expected row refers to the last diagnostic sample, not the checkpoint time.
    !******************************************************************************
    SUBROUTINE validate_runout_csv(filename, header, expected_row, exists,n_values)
        USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
        USE, INTRINSIC :: ieee_exceptions, ONLY: ieee_get_flag, ieee_get_halting_mode,                                 &
                ieee_overflow, ieee_set_flag, ieee_set_halting_mode
        USE, INTRINSIC :: iso_fortran_env, ONLY: iostat_end

        !> Existing history to validate without writing.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Expected formatted column names.
        CHARACTER(LEN=*), INTENT(IN) :: header

        !> Last diagnostic row retained in the checkpoint.
        CHARACTER(LEN=*), INTENT(IN) :: expected_row

        !> Whether the file exists; absent histories are new segments.
        LOGICAL, INTENT(OUT) :: exists

        !> Optional number of numeric CSV fields, five by default.
        INTEGER, OPTIONAL, INTENT(IN) :: n_values
        INTEGER :: unit_csv, ierr, i, rows,columns
        REAL(wp), ALLOCATABLE :: values(:)
        REAL(wp) :: previous_time
        CHARACTER(LEN=BUDGET_CSV_LENGTH) :: line,last_line
        CHARACTER(LEN=512) :: message
        LOGICAL :: overflow_halting, overflow_flag

        INQUIRE(FILE=filename, EXIST=exists)
        IF (.NOT. exists) RETURN
        columns=5
        IF (PRESENT(n_values)) columns=n_values
        ALLOCATE(values(columns))
        OPEN(NEWUNIT=unit_csv, FILE=filename, STATUS='OLD', ACTION='READ',                                             &
            IOSTAT=ierr, IOMSG=message)
        IF (ierr /= 0) CALL fatal_error('Cannot read diagnostic CSV '//TRIM(filename)//': '//TRIM(message))
        READ(unit_csv, '(A)', IOSTAT=ierr) line
        IF (ierr /= 0 .OR. TRIM(line) /= TRIM(header))                                                                 &
            CALL fatal_error('Diagnostic CSV header does not match: '//TRIM(filename))
        rows = 0
        previous_time = -HUGE(1.0_wp)
        last_line = ''

        DO
            READ(unit_csv, '(A)', IOSTAT=ierr) line
            IF (ierr == iostat_end) EXIT
            IF (ierr /= 0) CALL fatal_error('Cannot read diagnostic CSV row: '//TRIM(filename))
            ! Reject missing columns and textual NaN/Inf even under -ffast-math.
            IF (COUNT([(line(i:i) == ',', i=1,LEN_TRIM(line))]) /= columns-1 .OR.                                      &
                    VERIFY(TRIM(line), ' +-0123456789.,eEdD') /= 0)                                                    &
                    CALL fatal_error('Malformed diagnostic CSV row: '//TRIM(filename))
            CALL ieee_get_halting_mode(ieee_overflow, overflow_halting)
            CALL ieee_get_flag(ieee_overflow, overflow_flag)
            CALL ieee_set_halting_mode(ieee_overflow, .FALSE.)
            CALL ieee_set_flag(ieee_overflow, .FALSE.)
            READ(line, *, IOSTAT=ierr) values
            CALL ieee_set_flag(ieee_overflow, overflow_flag)
            CALL ieee_set_halting_mode(ieee_overflow, overflow_halting)
            IF (ierr /= 0) CALL fatal_error('Malformed diagnostic CSV values: '//TRIM(filename))
            IF (.NOT. ALL(ieee_is_finite(values)))                                                                     &
                    CALL fatal_error('Nonfinite diagnostic CSV values: '//TRIM(filename))
            IF (values(1) <= previous_time)                                                                            &
                    CALL fatal_error('Duplicate or unordered diagnostic CSV times: '//TRIM(filename))
            previous_time = values(1)
            last_line = line
            rows = rows + 1

        END DO

        CLOSE(unit_csv)
        IF (rows == 0 .OR. TRIM(last_line) /= TRIM(expected_row))                                                      &
            CALL fatal_error('Diagnostic CSV tail does not match checkpoint: '//TRIM(filename)//                       &
            '. Use matching history or a new output directory; files were not modified.')
    END SUBROUTINE validate_runout_csv

    !******************************************************************************
    !> \brief Append a validated CSV or create a header for a new output segment.
    !> @details Append to an existing validated file or create a new segment and write its
    !> header. Announce a new segment when earlier restart history is absent.
    !> \param[in] unit_csv Fortran output unit.
    !> \param[in] filename Destination CSV path.
    !> \param[in] header Formatted column names, unchanged from the original schema.
    !> \param[in] append_history True only after successful read-only validation.
    !> \param[in] binary_restart Whether a missing file represents a restart segment.
    !******************************************************************************
    SUBROUTINE open_runout_csv(unit_csv, filename, header, append_history, binary_restart)

        !> Fortran output unit.
        INTEGER, INTENT(IN) :: unit_csv

        !> Destination CSV path.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Formatted column names, unchanged from the original schema.
        CHARACTER(LEN=*), INTENT(IN) :: header

        !> True only after successful read-only validation.
        LOGICAL, INTENT(IN) :: append_history

        !> Whether a missing file represents a restart segment.
        LOGICAL, INTENT(IN) :: binary_restart
        INTEGER :: ierr
        CHARACTER(LEN=256) :: message

        IF (append_history) THEN
            OPEN(UNIT=unit_csv, FILE=filename, STATUS='OLD', POSITION='APPEND',                                        &
                    ACTION='WRITE', IOSTAT=ierr, IOMSG=message)
        ELSE
            OPEN(UNIT=unit_csv, FILE=filename, STATUS='REPLACE', ACTION='WRITE',                                       &
                    IOSTAT=ierr, IOMSG=message)

        END IF

        IF (ierr /= 0) CALL fatal_error('Cannot open diagnostic CSV '//TRIM(filename)//': '//TRIM(message))

        IF (.NOT. append_history) THEN
            WRITE(unit_csv, '(A)') TRIM(header)
            FLUSH(unit_csv)
            IF (binary_restart) WRITE(*,*) 'New diagnostic CSV segment (earlier history absent): ', TRIM(filename)

        END IF
    END SUBROUTINE open_runout_csv

    !******************************************************************************
    !> \brief Close runout and barycentre CSV units when configured.
    !> @details Close both diagnostic CSV units when runout output is enabled. NetCDF uses a
    !> separate close procedure.
    !> \note The NetCDF handle has a separate close routine.
    !******************************************************************************
    SUBROUTINE close_units

        IMPLICIT NONE

        IF (output_runout_flag) THEN

            CLOSE (runout_unit)
            CLOSE (mass_center_unit)

        END IF

    END SUBROUTINE close_units

    !******************************************************************************
    !> \brief Convert an output index into a four-character numeric filename suffix.
    !> @details Extract the decimal digits by integer arithmetic and convert them to characters.
    !> The legacy fixed-width representation is defined for indices from 0 to 9999.
    !
    !> This function convert the integer in input into a numeric string for
    !> the subfix of the output files.
    !
    !
    !> \date 07/10/2016
    !> @author
    !> Mattia de' Michieli Vitturi
    !
    !>
    !> \param[in] k Nonnegative output index from 0 to 9999.
    !> \return Four-digit, zero-padded character suffix; the caller supplies an index from 0 to
    !> 9999.
    !******************************************************************************

    CHARACTER(LEN=4) FUNCTION lettera(k)
        IMPLICIT NONE
        CHARACTER ones, tens, hund, thou
        !

        !> Nonnegative output index from 0 to 9999.
        INTEGER :: k
        !
        INTEGER :: iten, ione, ihund, ithou
        !
        ithou = INT(k/1000)
        ihund = INT((k - (ithou*1000))/100)
        iten = INT((k - (ithou*1000) - (ihund*100))/10)
        ione = k - ithou*1000 - ihund*100 - iten*10
        ones = CHAR(ione + 48)
        tens = CHAR(iten + 48)
        hund = CHAR(ihunD + 48)
        thou = CHAR(ithou + 48)
        lettera = thou//hund//tens//ones
        !
        RETURN
    END FUNCTION lettera

    !******************************************************************************
    !> \brief Interpolate the current solution at configured probes and write their records.
    !> @details Initialize probe files and interpolate local layer-one fields at the requested
    !> coordinates. Convert interpolated composition into physical volume fractions
    !> through the canonical mapping, and write the configured probe diagnostics.
    !> Retain the probe output cadence in the runtime state.
    !
    !> This subroutine writes on a file the thickness at selected points, defined
    !> by an appropriate card in the input file.
    !> in the initial solution.
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 12/02/2018
    !>
    !> \param[in] time Current simulation time [s].
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !> \param[in,out] runtime Current output schedule.
    !******************************************************************************
    SUBROUTINE output_probes(time, state, runtime)

        USE geometry_2d, ONLY: x_comp, y_comp
        USE parameters_2d, ONLY: n_vars
        USE geometry_2d, ONLY: interp_2d_scalarB


        IMPLICIT NONE

        !> Current simulation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        !> Current output schedule.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        CHARACTER(LEN=4) :: idx_string

        REAL(wp) :: h_prb
        REAL(wp) :: hrhom_prb
        REAL(wp) :: rhom_prb
        REAL(wp) :: u_prb
        REAL(wp) :: v_prb
        REAL(wp) :: T_prb
        REAL(wp) :: pDyn_prb

        REAL(wp) :: alphas_prb(n_solid)
        REAL(wp) :: alphag_prb(n_add_gas)
        REAL(wp) :: qp_prb(n_vars)
        REAL(wp) :: dep_probe(n_solid)

        INTEGER :: k

        INTEGER :: i_solid, i_gas

        DO k = 1, n_probes

            idx_string = lettera(k)

            probes_file = output_file_path('probes',                                                                   &
                    TRIM(run_name)//'_prb_'//idx_string//'.csv')

            IF (time .EQ. t_start) THEN

                OPEN (probes_unit, FILE=probes_file, status='unknown', form='formatted')
                WRITE (probes_unit, '(F14.3, A, F14.3)') probes_coords(1, k), ',', probes_coords(2, k)
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'time,'
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'h,'
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'rho,'
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'T,'
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'u,'
                WRITE (probes_unit, '(A15)', ADVANCE='no') 'v,'

                DO i_solid = 1, n_solid

                    WRITE (idx_string, '(I2.2)') i_solid
                    WRITE (probes_unit, '(A15)', ADVANCE='no') 'alfa_s('//TRIM(idx_string)//'),'

                END DO

                DO i_gas = 1, n_add_gas

                    WRITE (idx_string, '(I2.2)') i_gas
                    WRITE (probes_unit, '(A15)', ADVANCE='no') 'alfa_g('//TRIM(idx_string)//'),'

                END DO

                IF (mass_exchange_l1%deposition%settling_flag) THEN

                    DO i_solid = 1, n_solid

                        WRITE (idx_string, '(I2.2)') i_solid
                        WRITE (probes_unit, '(A15)', ADVANCE='no') 'dep_s('//TRIM(idx_string)//'),'

                    END DO

                END IF

                WRITE (probes_unit, '(A15)') 'Dyn.pres.'

                ! Write a line with units
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(s),'
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(m),'
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(kg/m3),'
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(K),'
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(m/s),'
                WRITE (probes_unit, '(A15)', ADVANCE='no') '(m/s),'

                DO i_solid = 1, n_solid

                    WRITE (probes_unit, '(A15)', ADVANCE='no') '(),'

                END DO

                DO i_gas = 1, n_add_gas

                    WRITE (probes_unit, '(A15)', ADVANCE='no') '(),'

                END DO

                IF (mass_exchange_l1%deposition%settling_flag) THEN

                    DO i_solid = 1, n_solid

                        WRITE (probes_unit, '(A15)', ADVANCE='no') '(m),'

                    END DO

                END IF

                WRITE (probes_unit, '(A15)') '(Pa)'

            ELSE

                OPEN (probes_unit, FILE=probes_file, status='old', position='append',                                  &
                        form='formatted')

            END IF

            WRITE (probes_unit, 1710, ADVANCE='no') time, ','

            CALL interp_2d_scalarB(x_comp, y_comp,                                                                     &
                state%qp(idx_h,1, :, :), probes_coords(1, k), probes_coords(2, k), h_prb)

            WRITE (probes_unit, 1710, ADVANCE='no') h_prb, ','

            IF (h_prb .GT. 1.0E-5_wp) THEN

                CALL interp_2d_scalarB(x_comp, y_comp, state%q(idx_totMassEqn,1, :, :), probes_coords(1, k),           &
                    probes_coords(2, k), hrhom_prb)

                rhom_prb = hrhom_prb/h_prb

                WRITE (probes_unit, 1710, ADVANCE='no') rhom_prb, ','

                CALL interp_2d_scalarB(x_comp, y_comp,                                                                 &
                    state%qp(idx_T,1, :, :), probes_coords(1, k), probes_coords(2, k),                                 &
                    T_prb)

                WRITE (probes_unit, 1710, ADVANCE='no') T_prb, ','

                CALL interp_2d_scalarB(x_comp, y_comp,                                                                 &
                    state%qp(idx_u,1, :, :), probes_coords(1, k), probes_coords(2, k),                                 &
                    u_prb)

                WRITE (probes_unit, 1710, ADVANCE='no') u_prb, ','

                CALL interp_2d_scalarB(x_comp, y_comp,                                                                 &
                    state%qp(idx_v,1, :, :), probes_coords(1, k), probes_coords(2, k),                                 &
                    v_prb)

                WRITE (probes_unit, 1710, ADVANCE='no') v_prb, ','

                qp_prb = 0.0_wp
                qp_prb(idx_h) = h_prb
                qp_prb(idx_T) = T_prb

                DO i_solid = 1, n_solid

                    CALL interp_2d_scalarB(x_comp, y_comp, state%qp(idx_solid_first + i_solid - 1,1, :, :),            &
                        probes_coords(1, k), probes_coords(2, k), qp_prb(idx_solid_first + i_solid - 1))

                END DO

                DO i_gas = 1, n_add_gas

                    CALL interp_2d_scalarB(x_comp, y_comp, state%qp(idx_add_gas_first + i_gas - 1,1, :, :),            &
                        probes_coords(1, k), probes_coords(2, k), qp_prb(idx_add_gas_first + i_gas - 1))

                END DO


                CALL primitive_to_volume_fractions(qp_prb, alphas_prb, alphag_prb)

                DO i_solid = 1, n_solid
                    WRITE (probes_unit, 1710, ADVANCE='no') alphas_prb(i_solid), ','

                END DO

                DO i_gas = 1, n_add_gas
                    WRITE (probes_unit, 1710, ADVANCE='no') alphag_prb(i_gas), ','

                END DO

                pDyn_prb = 0.5*rhom_prb*(u_prb**2 + v_prb**2)

            ELSE

                WRITE (probes_unit, 1710, ADVANCE='no') 0.0_wp, ','

                WRITE (probes_unit, 1710, ADVANCE='no') T_ambient, ','

                WRITE (probes_unit, 1710, ADVANCE='no') 0.0_wp, ','

                WRITE (probes_unit, 1710, ADVANCE='no') 0.0_wp, ','

                DO i_solid = 1, n_solid

                    WRITE (probes_unit, 1710, ADVANCE='no') 0.0_wp, ','

                END DO

                DO i_gas = 1, n_add_gas

                    WRITE (probes_unit, 1710, ADVANCE='no') 0.0_wp, ','

                END DO

                pDyn_prb = 0.0_wp

            END IF

            IF (mass_exchange_l1%deposition%settling_flag) THEN

                DO i_solid = 1, n_solid

                    CALL interp_2d_scalarB(x_comp, y_comp, state%deposit(:, :, i_solid), probes_coords(1, k),          &
                        probes_coords(2, k), dep_probe(i_solid))

                    WRITE (probes_unit, 1710, ADVANCE='no') dep_probe(i_solid), ','

                END DO

            END IF

            WRITE (probes_unit, 1710) pDyn_prb

            CLOSE (probes_unit)

        END DO

        1710 FORMAT(ES14.7E2, A1)

        runtime%t_probes = time + dt_probes

    END SUBROUTINE output_probes

    !******************************************************************************
    !> \brief Update runout diagnostics, write their records and check the steady-stop condition.
    !> @details Use the layer-one thickness and solid-volume-fraction thresholds to define the
    !> inundated mask. Compute the mass-weighted centre and radial and directional
    !> front distances, relative to their initial references, together with inundated
    !> area. Update both CSV histories and retain their previous samples for restart.
    !> Evaluate the configured stopping criterion from centre displacement and newly
    !> inundated area over the diagnostic interval.
    !
    !> This subroutine writes on a file the flow runout. It is calculated as the
    !> linear horizontal distance from the point with the highest topography value
    !> in the initial solution.
    !> @author
    !> Mattia de' Michieli Vitturi
    !> \date 12/02/2018
    !>
    !> \param[in] time Current simulation time [s].
    !> \param[in,out] stop_flag Run-control flag updated when the configured steady/runout criterion
    !>                          is reached.
    !> \param[in,out] state Simulation cell states and accumulated diagnostics.
    !******************************************************************************

    !> \param[in,out] runtime Original runout references, last sample and stopping history.
    SUBROUTINE output_runout(time, stop_flag, state, runtime)

        USE geometry_2d, ONLY: x_comp, y_comp, B_cent, dx, dy
        USE parameters_2d, ONLY: n_solid, n_vars

        IMPLICIT NONE

        !> Current simulation time [s].
        REAL(wp), INTENT(IN) :: time

        !> Run-control flag updated when the configured steady/runout criterion is reached.
        LOGICAL, INTENT(INOUT) :: stop_flag

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Original runout references, last sample and stopping history.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime
        LOGICAL :: had_history

        REAL(wp), ALLOCATABLE :: X(:, :), Y(:, :)
        REAL(wp), ALLOCATABLE :: dist(:, :), dist_x(:, :), dist_y(:, :)
        REAL(wp), ALLOCATABLE :: alphas_tot(:, :)
        INTEGER :: sX, sY
        INTEGER :: imax(2), imax_x(2), imax_y(2), imin(2)

        INTEGER :: j, k

        REAL(wp) :: area, area_old, area_new_rel

        REAL(wp) :: x_mass_center, y_mass_center

        REAL(wp) :: vel_mass_center, vel_radial_growth

        REAL(wp) :: alphas_local(n_solid), alphag_local(n_add_gas)

        had_history = runtime%runout%initialized

        ! The input origin is copied once by open_runout_outputs. All evolving
        ! history belongs to the simulation runtime and survives binary restart.
        ASSOCIATE (x0_runout => runtime%runout%origin_x,                                                               &
            y0_runout => runtime%runout%origin_y,                                                                      &
            init_runout => runtime%runout%initial_distance,                                                            &
            init_runout_x => runtime%runout%initial_distance_x,                                                        &
            init_runout_y => runtime%runout%initial_distance_y,                                                        &
            x_mass_center_old => runtime%runout%previous_center_x,                                                     &
            y_mass_center_old => runtime%runout%previous_center_y,                                                     &
            runout_last => runtime%runout%last_distance)

            sX = size(x_comp)
            sY = size(y_comp)

            ALLOCATE (X(sX, sY), Y(sX, sY), dist(sX, sY), dist_x(sX, sY),                                              &
                        dist_y(sX, sY), alphas_tot(sX, sY))

            !$OMP PARALLEL
            !$OMP DO
            DO k = 1, sY

                X(1:sX, k) = x_comp(1:sX)

            END DO
            !$OMP END DO

            !$OMP DO
            DO k = 1, sY

                Y(:, k) = y_comp(k)

            END DO
            !$OMP END DO
            !$OMP END PARALLEL

            dist(:, :) = 0.0_wp

            IF (n_solid .GT. 0) THEN

                DO j = 1, sX

                    DO k = 1, sY
                        CALL primitive_to_volume_fractions(state%qp(1:n_vars,1,j,k), alphas_local, alphag_local)
                        alphas_tot(j,k) = SUM(alphas_local)

                    END DO

                END DO
            ELSE
                alphas_tot = 0.0_wp

            END IF

            IF (.NOT. had_history) THEN

                IF (MAXVAL(state%qp(idx_h,1, :, :)) .EQ. 0.0_wp) THEN

                    ! An empty, source-free domain still has a defined diagnostic centre.
                    x_mass_center = 0.5_wp*(x_comp(1) + x_comp(sX))
                    y_mass_center = 0.5_wp*(y_comp(1) + y_comp(sY))

                    IF (collapsing_volume_flag) THEN

                        x_mass_center = x_collapse
                        y_mass_center = y_collapse

                    END IF

                    IF (radial_source_flag .OR. bottom_radial_source_flag .OR.                                         &
                        bottom_fissural_source_flag) THEN

                        IF (bottom_fissural_source_flag) THEN
                            x_mass_center = SUM(x_fissures_end_points(:,1:n_fissures)) /                               &
                                    REAL(2*n_fissures,wp)
                            y_mass_center = SUM(y_fissures_end_points(:,1:n_fissures)) /                               &
                                    REAL(2*n_fissures,wp)
                        ELSE
                            x_mass_center = x_source
                            y_mass_center = y_source

                        END IF

                    END IF

                ELSE

                    x_mass_center = SUM(X*state%q(idx_totMassEqn,1, :, :))/SUM(state%q(idx_totMassEqn,1, :, :))
                    y_mass_center = SUM(Y*state%q(idx_totMassEqn,1, :, :))/SUM(state%q(idx_totMassEqn,1, :, :))
                    state%hpos = (state%qp(idx_h,1, :, :) .GT. 1.0E-5_wp) .AND.                                        &
                            (alphas_tot .GE. alphas_threshold)

                END IF

                state%hpos_old = (state%qp(idx_h,1, :, :) .GT. 1.0E-5_wp) .AND.                                        &
                                (alphas_tot .GE. alphas_threshold)

                state%hpos = state%hpos_old
                x_mass_center_old = x_mass_center
                y_mass_center_old = y_mass_center

                IF ((x0_runout .EQ. -1) .AND. (y0_runout .EQ. -1)) THEN

                    WHERE (state%qp(idx_h,1, :, :) > 1.0E-5_wp) dist = B_cent
                    imin = MAXLOC(dist)

                    x0_runout = X(imin(1), imin(2))
                    y0_runout = Y(imin(1), imin(2))

                    WRITE (*, *) 'Runout calculated as linear distance from: (',                                       &
                        x0_runout, ',', y0_runout, ')'

                    dist(:, :) = 0.0_wp

                    WHERE (state%hpos) dist = SQRT((X - x0_runout)**2 + (Y - y0_runout)**2)

                    imax = MAXLOC(dist)

                    init_runout = dist(imax(1), imax(2))

                    dist_x(:, :) = 0.0_wp

                    WHERE (state%hpos) dist_x = SQRT((X - x0_runout)**2)

                    imax_x = MAXLOC(dist_x)

                    init_runout_x = dist(imax_x(1), imax_x(2))

                    dist_y(:, :) = 0.0_wp

                    WHERE (state%hpos) dist_y = SQRT((Y - y0_runout)**2)

                    imax_y = MAXLOC(dist_y)

                    init_runout_y = dist(imax_y(1), imax_y(2))

                ELSE

                    init_runout = 0.0_wp
                    init_runout_x = 0.0_wp
                    init_runout_y = 0.0_wp

                END IF

            ELSE

                IF (MAXVAL(state%qp(idx_h,1, :, :)) .EQ. 0.0_wp) THEN

                    x_mass_center = x_mass_center_old
                    y_mass_center = y_mass_center_old

                ELSE

                    x_mass_center = SUM(X*state%q(idx_totMassEqn,1, :, :))/SUM(state%q(idx_totMassEqn,1, :, :))
                    y_mass_center = SUM(Y*state%q(idx_totMassEqn,1, :, :))/SUM(state%q(idx_totMassEqn,1, :, :))

                END IF

                state%hpos = (state%qp(idx_h,1, :, :) .GT. 1.0E-5_wp) .AND.                                            &
                            (alphas_tot .GE. alphas_threshold)

            END IF

            dist(:, :) = 0.0_wp

            WHERE (state%hpos) dist = SQRT((X - x0_runout)**2 + (Y - y0_runout)**2)

            imax = MAXLOC(dist)

            dist_x(:, :) = 0.0_wp

            WHERE (state%hpos) dist_x = SQRT((X - x0_runout)**2)

            imax_x = MAXLOC(dist_x)

            dist_y(:, :) = 0.0_wp

            WHERE (state%hpos) dist_y = SQRT((Y - y0_runout)**2)

            imax_y = MAXLOC(dist_y)

            area_old = dx*dy*COUNT(state%hpos_old)
            area = dx*dy*COUNT(state%hpos)

            runout_last = dist(imax(1), imax(2)) - init_runout

            WRITE (runtime%runout%runout_row, '(F12.3,A,F12.3,A,F14.3,A,F14.3,A,F14.3)') time, ',',                    &
            runout_last, ',', area, ',', X(imax(1), imax(2)), ',', Y(imax(1), imax(2))

            WRITE (runout_unit, '(A)') TRIM(runtime%runout%runout_row)

            WRITE (*, '(A,F10.2,A,F12.2,A,F12.2)') ' runout(m) =', runout_last,                                        &
            '  at X =', X(imax(1), imax(2)), '  Y =', Y(imax(1), imax(2))

            CALL flush (runout_unit)

            WRITE (runtime%runout%mass_center_row, '(F17.3,A,F17.3,A,F17.3,A,F17.3,A,F17.3)') time,                    &
            ',', x_mass_center, ',', y_mass_center, ',',                                                               &
            dist_x(imax_x(1), imax_x(2)) - init_runout_x, ',',                                                         &
            dist_y(imax_y(1), imax_y(2)) - init_runout_y

            WRITE (mass_center_unit, '(A)') TRIM(runtime%runout%mass_center_row)

            CALL flush (mass_center_unit)

            IF (had_history) THEN

                vel_mass_center = SQRT((x_mass_center_old - x_mass_center)**2 +                                        &
                                                (y_mass_center_old - y_mass_center)**2)/dt_runout

                vel_radial_growth = ABS(SQRT(area) - SQRT(area_old))/dt_runout

                IF ( COUNT(state%hpos) .GT. 0 ) THEN
                    area_new_rel = dx*dy*COUNT(state%hpos .AND. (.NOT. state%hpos_old))/COUNT(state%hpos)
                ELSE
                    ! empty domain: nothing inundated, so no new fraction to report
                    area_new_rel = 0.0_wp

                END IF

                x_mass_center_old = x_mass_center
                y_mass_center_old = y_mass_center
                state%hpos_old = state%hpos

                IF ((MAX(vel_mass_center, area_new_rel/dt_runout) .LT. eps_stop)                                       &
                        .AND. (.NOT. stop_flag)) THEN

                    WRITE (*, *) 'Steady solution reached'
                    WRITE (*, *) 'vel_mass_center', vel_mass_center
                    WRITE (*, *) 'vel_radial_growth', vel_radial_growth
                    WRITE (*, *) 'area_new_rel/dt_runout', area, area_new_rel/dt_runout
                    stop_flag = .TRUE.

                END IF

            END IF

            DEALLOCATE (X, Y, dist, dist_x, dist_y, alphas_tot)

            runtime%runout%last_time = time
            runtime%runout%maximum_distance = MAX(runtime%runout%maximum_distance, runout_last)
            runtime%runout%initialized = .TRUE.
            runtime%stop_requested = stop_flag

        END ASSOCIATE

        runtime%t_runout = time + dt_runout

    END SUBROUTINE output_runout

    ! ============================================================================
    ! ===== NETCDF SUBROUTINES (Minimal version for b and w) =====================
    ! ============================================================================

    !******************************************************************************
    !> \brief Create the NetCDF output file and define coordinates, dimensions and fields.
    !> @details Define the spatial coordinates, unlimited time dimension and configured
    !> layer/shared fields for a new file. For binary continuation, validate existing
    !> spatial dimensions and record count, and recover the variable identifiers.
    !> Represent a single-cell spatial dimension with duplicate visualization values;
    !> this does not modify the computational mesh.
    !>
    !> \note Reads shared model/grid metadata and writes the NetCDF file handle, dimension IDs and
    !>       variable IDs retained by this module.
    !******************************************************************************

    SUBROUTINE init_netcdf_output
        USE netcdf
        USE parameters_2d, ONLY : n_vars
        USE geometry_2d, ONLY : comp_cells_x,comp_cells_y,x_comp,y_comp,dx,dy
        IMPLICIT NONE
        REAL(wp) :: visible_x(MAX(2,comp_cells_x)),visible_y(MAX(2,comp_cells_y))
        INTEGER :: time_dim_len,expected_time_index
        INTEGER :: layer,i,component
        CHARACTER(LEN=24) :: suffix,number
        LOGICAL :: exists

        IF (ALLOCATED(solid_class_varid)) DEALLOCATE(solid_class_varid)
        IF (ALLOCATED(gas_class_varid)) DEALLOCATE(gas_class_varid)
        IF (ALLOCATED(solid_mass_class_varid)) DEALLOCATE(solid_mass_class_varid)
        IF (ALLOCATED(gas_mass_class_varid)) DEALLOCATE(gas_mass_class_varid)
        IF (ALLOCATED(shared_class_varid)) DEALLOCATE(shared_class_varid)
        ALLOCATE(solid_class_varid(n_solid,n_layers),gas_class_varid(n_add_gas,n_layers))
        ALLOCATE(solid_mass_class_varid(n_solid,n_layers),gas_mass_class_varid(n_add_gas,n_layers))
        ALLOCATE(shared_class_varid(3,n_solid))
        layer_field_varid=-1

        nc_filename=output_file_path('fields',TRIM(run_name)//'.nc')
        INQUIRE(FILE=nc_filename,EXIST=exists)

        IF (restart .AND. exists) THEN
            CALL check(nf90_open(nc_filename,NF90_WRITE,ncid))
            CALL check(nf90_inq_dimid(ncid,'x',dimids(1)))
            CALL check(nf90_inq_dimid(ncid,'y',dimids(2)))
            CALL check(nf90_inq_dimid(ncid,'time',dimids(3)))
            CALL verify_netcdf_dimension(dimids(1),MAX(2,comp_cells_x))
            CALL verify_netcdf_dimension(dimids(2),MAX(2,comp_cells_y))
            CALL check(nf90_inquire_dimension(ncid,dimids(3),len=time_dim_len))
            IF (output_idx<0 .OR. output_idx==HUGE(output_idx)) &
                CALL fatal_error('Invalid NetCDF continuation index')
            expected_time_index=output_idx+1
            IF (time_dim_len<output_idx) &
                CALL fatal_error('NetCDF history is shorter than the binary checkpoint')
            IF (time_dim_len>expected_time_index) &
                CALL fatal_error('NetCDF history has more than one uncommitted time record')
            nc_time_idx=expected_time_index
            CALL check(nf90_inq_varid(ncid,'x',x_varid))
            CALL check(nf90_inq_varid(ncid,'y',y_varid))
            CALL check(nf90_inq_varid(ncid,'time',t_varid))
            CALL check(nf90_inq_varid(ncid,'b',b_varid))
            CALL check(nf90_inq_varid(ncid,'h_total',total_depth_varid))
            CALL check(nf90_inq_varid(ncid,'eta_top',eta_top_varid))
            IF (n_layers==2) CALL check(nf90_inq_varid(ncid,'eta_l1',eta_l1_varid))
            CALL check(nf90_inq_varid(ncid,'mass_total',total_mass_varid))
            CALL check(nf90_inq_varid(ncid,'deposit_tot',deposit_tot_varid))
            CALL check(nf90_inq_varid(ncid,'deposit_temperature',deposit_temperature_varid))
            CALL check(nf90_inq_varid(ncid,'hMax',hMax_varid))
            CALL check(nf90_inq_varid(ncid,'pDynMax',pDynMax_varid))
            CALL check(nf90_inq_varid(ncid,'modVelMax',modVelMax_varid))
            DO layer=1,n_layers
                suffix=''
                IF (n_layers==2) THEN
                    WRITE(number,'(I0)') layer
                    suffix='_l'//TRIM(number)
                END IF
                CALL check(nf90_inq_varid(ncid,'h'//TRIM(suffix),layer_field_varid(1,layer)))
                CALL check(nf90_inq_varid(ncid,'u'//TRIM(suffix),layer_field_varid(2,layer)))
                CALL check(nf90_inq_varid(ncid,'v'//TRIM(suffix),layer_field_varid(3,layer)))
                CALL check(nf90_inq_varid(ncid,'T'//TRIM(suffix),layer_field_varid(4,layer)))
                CALL check(nf90_inq_varid(ncid,'mass'//TRIM(suffix),layer_field_varid(5,layer)))
                CALL check(nf90_inq_varid(ncid,'rho_m'//TRIM(suffix),layer_field_varid(6,layer)))
                IF (n_solid>0) THEN
                    CALL check(nf90_inq_varid(ncid,'solid_fraction'//TRIM(suffix),layer_field_varid(7,layer)))
                    CALL check(nf90_inq_varid(ncid,'solid_mass_fraction'//TRIM(suffix),layer_field_varid(10,layer)))
                END IF
                IF (idx_pore>0) &
                    CALL check(nf90_inq_varid(ncid,'pore_pressure'//TRIM(suffix),layer_field_varid(8,layer)))
                IF (idx_stoch>0) &
                    CALL check(nf90_inq_varid(ncid,'stochastic'//TRIM(suffix),layer_field_varid(9,layer)))
                DO component=1,n_solid
                    IF (n_solid==1) EXIT
                    WRITE(number,'(I0)') component
                    CALL check(nf90_inq_varid(ncid,'solid_fraction_class'//TRIM(number)//TRIM(suffix), &
                        solid_class_varid(component,layer)))
                    CALL check(nf90_inq_varid(ncid,'solid_mass_fraction_class'//TRIM(number)//TRIM(suffix), &
                        solid_mass_class_varid(component,layer)))
                END DO
                DO component=1,n_add_gas
                    WRITE(number,'(I0)') component
                    CALL check(nf90_inq_varid(ncid,'gas_fraction_class'//TRIM(number)//TRIM(suffix), &
                        gas_class_varid(component,layer)))
                    CALL check(nf90_inq_varid(ncid,'gas_mass_fraction_class'//TRIM(number)//TRIM(suffix), &
                        gas_mass_class_varid(component,layer)))
                END DO
            END DO
            DO component=1,n_solid
                WRITE(number,'(I0)') component
                CALL check(nf90_inq_varid(ncid,'deposit_class'//TRIM(number),shared_class_varid(1,component)))
                CALL check(nf90_inq_varid(ncid,'erosion_class'//TRIM(number),shared_class_varid(2,component)))
                CALL check(nf90_inq_varid(ncid,'erodible_class'//TRIM(number),shared_class_varid(3,component)))
            END DO
            RETURN
        END IF

        CALL check(nf90_create(nc_filename,nf90_clobber+nf90_netcdf4,ncid))
        CALL check(nf90_def_dim(ncid,'x',MAX(2,comp_cells_x),dimids(1)))
        CALL check(nf90_def_dim(ncid,'y',MAX(2,comp_cells_y),dimids(2)))
        CALL check(nf90_def_dim(ncid,'time',NF90_UNLIMITED,dimids(3)))
        CALL check(nf90_def_var(ncid,'x',nf90_double,[dimids(1)],x_varid))
        CALL check(nf90_def_var(ncid,'y',nf90_double,[dimids(2)],y_varid))
        CALL check(nf90_def_var(ncid,'time',nf90_double,[dimids(3)],t_varid))
        CALL check(nf90_put_att(ncid,x_varid,'long_name','x coordinate'))
        CALL check(nf90_put_att(ncid,y_varid,'long_name','y coordinate'))
        CALL check(nf90_put_att(ncid,t_varid,'long_name','time'))
        CALL check(nf90_put_att(ncid,x_varid,'units','meters'))
        CALL check(nf90_put_att(ncid,y_varid,'units','meters'))
        CALL check(nf90_put_att(ncid,t_varid,'units','seconds'))
        DO layer=1,n_layers
            suffix=''
            IF (n_layers==2) THEN
                WRITE(number,'(I0)') layer
                suffix='_l'//TRIM(number)
            END IF
            CALL define_shared_output('h'//TRIM(suffix),'flow thickness','meters',layer_field_varid(1,layer))
            CALL define_shared_output('u'//TRIM(suffix),'horizontal x velocity','meters/seconds', &
                layer_field_varid(2,layer))
            CALL define_shared_output('v'//TRIM(suffix),'horizontal y velocity','meters/seconds', &
                layer_field_varid(3,layer))
            CALL define_shared_output('T'//TRIM(suffix),'temperature','kelvin',layer_field_varid(4,layer))
            CALL define_shared_output('mass'//TRIM(suffix),'layer mass per unit area','kg/m2', &
                layer_field_varid(5,layer))
            CALL define_shared_output('rho_m'//TRIM(suffix),'mixture bulk density','kg/m3', &
                layer_field_varid(6,layer))
            IF (n_solid>0) THEN
                CALL define_shared_output('solid_fraction'//TRIM(suffix), &
                    'total solid volume fraction','1',layer_field_varid(7,layer))
                CALL define_shared_output('solid_mass_fraction'//TRIM(suffix), &
                    'total solid mass fraction','1',layer_field_varid(10,layer))
            END IF
            IF (idx_pore>0) CALL define_shared_output('pore_pressure'//TRIM(suffix), &
                'excess pore pressure','Pa',layer_field_varid(8,layer))
            IF (idx_stoch>0) CALL define_shared_output('stochastic'//TRIM(suffix), &
                'transported stochastic state','1',layer_field_varid(9,layer))
            DO component=1,n_solid
                IF (n_solid==1) EXIT
                WRITE(number,'(I0)') component
                CALL define_shared_output('solid_fraction_class'//TRIM(number)//TRIM(suffix), &
                    'solid-class volume fraction','1',solid_class_varid(component,layer))
                CALL define_shared_output('solid_mass_fraction_class'//TRIM(number)//TRIM(suffix), &
                    'solid-class mass fraction','1',solid_mass_class_varid(component,layer))
            END DO
            DO component=1,n_add_gas
                WRITE(number,'(I0)') component
                CALL define_shared_output('gas_fraction_class'//TRIM(number)//TRIM(suffix), &
                    'additional gas-class volume fraction','1',gas_class_varid(component,layer))
                CALL define_shared_output('gas_mass_fraction_class'//TRIM(number)//TRIM(suffix), &
                    'additional gas-class mass fraction','1',gas_mass_class_varid(component,layer))
            END DO
        END DO
        CALL define_shared_output('b','bed elevation','meters',b_varid)
        CALL define_shared_output('h_total','total flow thickness','meters',total_depth_varid)
        CALL define_shared_output('eta_top','upper free surface','meters',eta_top_varid)
        IF (n_layers==2) CALL define_shared_output('eta_l1','top of lower layer','meters',eta_l1_varid)
        CALL define_shared_output('mass_total','total flow mass per area','kg/m2',total_mass_varid)
        CALL define_shared_output('deposit_tot','deposited thickness','meters',deposit_tot_varid)
        CALL define_shared_output('deposit_temperature','mean lava deposit temperature','K',deposit_temperature_varid)
        CALL define_shared_output('hMax','maximum flow thickness','meters',hMax_varid)
        CALL define_shared_output('pDynMax','maximum dynamic pressure','Pa',pDynMax_varid)
        CALL define_shared_output('modVelMax','maximum flow velocity','meters/seconds',modVelMax_varid)
        DO component=1,n_solid
            WRITE(number,'(I0)') component
            CALL define_shared_output('deposit_class'//TRIM(number),'deposition of solid class','meters', &
                shared_class_varid(1,component))
            CALL define_shared_output('erosion_class'//TRIM(number),'erosion of solid class','meters', &
                shared_class_varid(2,component))
            CALL define_shared_output('erodible_class'//TRIM(number),'erodible solid class','meters', &
                shared_class_varid(3,component))
        END DO
        CALL check(nf90_enddef(ncid))
        ! A degenerate computational axis is expanded only in visualization.
        ! Match the v2 converter: the extra coordinate is offset by 4% of
        ! the other axis extent. The single-cell 1x1 case uses cell spacing.
        visible_x(1:comp_cells_x)=x_comp
        visible_y(1:comp_cells_y)=y_comp
        IF (comp_cells_x==1) &
            visible_x(2)=visible_x(1)+0.04_wp*MAX(ABS(y_comp(comp_cells_y)-y_comp(1)),dx)
        IF (comp_cells_y==1) &
            visible_y(2)=visible_y(1)+0.04_wp*MAX(ABS(x_comp(comp_cells_x)-x_comp(1)),dy)
        CALL check(nf90_put_var(ncid,x_varid,visible_x))
        CALL check(nf90_put_var(ncid,y_varid,visible_y))
        nc_time_idx=1
    END SUBROUTINE init_netcdf_output

    !> @brief Check one existing dimension before appending new time records.
    !> @details Query the existing dimension length and reject a mismatch with the required
    !> simulation or visualization layout before appending records.
    !> @param[in] dimid NetCDF dimension identifier.
    !> @param[in] expected Expected dimension size.
    SUBROUTINE verify_netcdf_dimension(dimid,expected)
        USE netcdf

        !> NetCDF dimension identifier.
        INTEGER, INTENT(IN) :: dimid

        !> Expected dimension size.
        INTEGER, INTENT(IN) :: expected
        INTEGER :: actual
        CALL check(nf90_inquire_dimension(ncid,dimid,len=actual))
        IF (actual/=expected) CALL fatal_error('NetCDF dimension does not match simulation layout')
    END SUBROUTINE verify_netcdf_dimension

    !> @brief Define a shared, layer-independent grid field.
    !> @details Define a double-precision space-time field with compression and shuffling,
    !> then attach its physical description and unit. The caller supplies the name
    !> and retains the resulting NetCDF variable identifier.
    !> @param[in] name Output variable name.
    !> @param[in] description Variable description.
    !> @param[in] unit_name Variable physical unit.
    !> @param[out] varid NetCDF variable identifier.
    SUBROUTINE define_shared_output(name,description,unit_name,varid)
        USE netcdf

        !> Output variable name.
        CHARACTER(*), INTENT(IN) :: name

        !> Variable description.
        CHARACTER(*), INTENT(IN) :: description

        !> Variable physical unit.
        CHARACTER(*), INTENT(IN) :: unit_name

        !> NetCDF variable identifier.
        INTEGER, INTENT(OUT) :: varid
        CALL check(nf90_def_var(ncid,name,nf90_double,dimids,varid, &
            deflate_level=5,shuffle=.TRUE.))
        CALL check(nf90_put_att(ncid,varid,'long_name',description))
        CALL check(nf90_put_att(ncid,varid,'units',unit_name))
    END SUBROUTINE define_shared_output


    !******************************************************************************
    !> @brief Write one two-layer conservative budget next to the run fields.
    !> @details Uses only the authoritative conservative states and shared
    !>          substrate inventories; each record is a separate immutable file,
    !>          avoiding append ambiguity across binary restarts.
    !> Integrate each layer's conservative mass and solid mass, and its primitive
    !> volume, over the domain. Add deposited and remaining erodible solid inventory
    !> from the shared substrate and write one CSV record for the output index.
    !> @param[in] time Simulation output time [s].
    !> @param[in] state Authoritative layer and substrate inventories.
    !> @param[in] label Output snapshot index.
    SUBROUTINE write_two_layer_budget(time,state,label)
        USE geometry_2d, ONLY : dx,dy
        USE parameters_2d, ONLY : idx_totMassEqn,idx_solidEqn_first

        !> Authoritative layer and substrate inventories.
        CLASS(state_type), INTENT(IN) :: state

        !> Simulation output time [s].
        REAL(wp), INTENT(IN) :: time

        !> Output snapshot index.
        CHARACTER(*), INTENT(IN) :: label
        REAL(wp) :: masses(2),volumes(2),solids(2),substrate_solids
        INTEGER :: unit_budget,i,ios
        CHARACTER(LEN=256) :: message
        CHARACTER(LEN=:), ALLOCATABLE :: filename

        IF (n_layers/=2 .OR. SIZE(state%q,2)/=2) &
            CALL fatal_error('Two-layer output budget requires both layer states')
        DO i=1,2
            masses(i)=dx*dy*SUM(state%q(idx_totMassEqn,i,:,:))
            volumes(i)=dx*dy*SUM(state%qp(idx_h,i,:,:))
            solids(i)=dx*dy*SUM(state%q(idx_solidEqn_first:idx_solidEqn_first+n_solid-1,i,:,:))
        END DO
        substrate_solids=0.0_wp
        DO i=1,n_solid
            substrate_solids=substrate_solids+dx*dy*rho_s(i)* &
                (SUM(state%deposit(:,:,i))+SUM(state%erodible(i,:,:)))
        END DO
        filename=output_file_path('fields',TRIM(run_name)//'_budget_'//label//'.csv')
        OPEN(NEWUNIT=unit_budget,FILE=filename,STATUS='REPLACE',ACTION='WRITE', &
            IOSTAT=ios,IOMSG=message)
        CALL check_restart_io(ios,message,'opening two-layer budget',filename)
        WRITE(unit_budget,'(A)') &
            'time,mass_L1,mass_L2,mass_total,volume_L1,volume_L2,volume_total,'// &
            'solid_L1,solid_L2,solid_substrate,solid_system'
        WRITE(unit_budget,'(11(ES24.16,:,","))') time,masses(1),masses(2),SUM(masses), &
            volumes(1),volumes(2),SUM(volumes),solids(1),solids(2),substrate_solids, &
            SUM(solids)+substrate_solids
        CLOSE(unit_budget,IOSTAT=ios,IOMSG=message)
        CALL check_restart_io(ios,message,'closing two-layer budget',filename)
    END SUBROUTINE write_two_layer_budget

    !> @brief Evaluate one solid or gas phase volume-fraction field for NetCDF.
    !> @details Uses the canonical physical conversion and a caller-owned 2D field.
    !> Convert primitive composition at each wet cell using the canonical physical
    !> mapping. Select the requested solid or additional gas class, or total solids,
    !> and retain zero values in dry cells.
    !> @param[in] state Authoritative primitive cell states.
    !> @param[in] layer Material layer index.
    !> @param[in] solid_phase Select solids instead of additional gases.
    !> @param[in] component One-based phase index, or zero for all solids.
    !> @param[out] field Resulting volume fractions; dry cells are zero.
    SUBROUTINE compute_netcdf_volume_fraction(state,layer,solid_phase,component,field)

        !> Authoritative primitive cell states.
        CLASS(state_type), INTENT(IN) :: state

        !> Material layer index.
        INTEGER, INTENT(IN) :: layer

        !> One-based phase index, or zero for all solids.
        INTEGER, INTENT(IN) :: component

        !> Select solids instead of additional gases.
        LOGICAL, INTENT(IN) :: solid_phase

        !> Resulting volume fractions; dry cells are zero.
        REAL(wp), INTENT(OUT) :: field(:,:)

        !> Local solid volume fractions, by configured class [-].
        REAL(wp) :: alphas(n_solid)

        !> Local additional-gas volume fractions, by species [-].
        REAL(wp) :: alphag(n_add_gas)

        !> Horizontal x-cell index.
        INTEGER :: j

        !> Horizontal y-cell index.
        INTEGER :: k

        field=0.0_wp
        DO k=1,SIZE(field,2)
            DO j=1,SIZE(field,1)
                IF (state%qp(idx_h,layer,j,k)<=EPSILON(1.0_wp)) CYCLE
                CALL primitive_to_volume_fractions(state%qp(:,layer,j,k),alphas,alphag)
                IF (solid_phase) THEN
                    IF (component==0) THEN
                        field(j,k)=SUM(alphas)
                    ELSE
                        field(j,k)=alphas(component)
                    END IF
                ELSE
                    field(j,k)=alphag(component)
                END IF
            END DO
        END DO
    END SUBROUTINE compute_netcdf_volume_fraction

    !> \brief Append one time record of physical, topographic and transport fields to NetCDF.
    !> @details Write the output time and the configured layer-specific and shared fields.
    !> Use canonical composition conversion for volume fractions and the dedicated
    !> visualization writer for degenerate spatial dimensions. Preserve the physical
    !> state and advance the NetCDF output index.
    !>
    !> \param[in] time_in Simulation time associated with the appended NetCDF record [s].
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !******************************************************************************

    SUBROUTINE write_netcdf_timestep(time_in,state)
        USE netcdf
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l
        USE parameters_2d, ONLY : lava_flag
        USE parameters_2d, ONLY : n_vars
        USE geometry_2d, ONLY : B_cent,comp_cells_x,comp_cells_y

        !> Simulation time associated with the appended NetCDF record [s].
        REAL(wp), INTENT(IN) :: time_in

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        !> Temporary computational-grid field for NetCDF output.
        REAL(wp), ALLOCATABLE :: field(:,:)

        !> Mobile-layer slot index.
        INTEGER :: layer

        !> Index of a field, component or output column.
        INTEGER :: i

        IF (SIZE(state%q,2)/=n_layers .OR. SIZE(state%qp,2)/=n_layers) &
            CALL fatal_error('NetCDF state layer extent does not match the model')
        IF (SIZE(state%q,1)/=n_vars .OR. SIZE(state%qp,1)/=n_vars) &
            CALL fatal_error('NetCDF component extent does not match the model')
        ! Write the time coordinate for the current NetCDF record.
        CALL check(nf90_put_var(ncid,t_varid,[time_in],start=[nc_time_idx],count=[1]))

        ALLOCATE(field(comp_cells_x,comp_cells_y))
        DO layer=1,n_layers
            field=state%qp(idx_h,layer,:,:)
            CALL write_netcdf_visual_field(layer_field_varid(1,layer),field)
            field=state%qp(idx_u,layer,:,:)
            CALL write_netcdf_visual_field(layer_field_varid(2,layer),field)
            field=state%qp(idx_v,layer,:,:)
            CALL write_netcdf_visual_field(layer_field_varid(3,layer),field)
            field=state%qp(idx_T,layer,:,:)
            CALL write_netcdf_visual_field(layer_field_varid(4,layer),field)
            field=state%q(idx_totMassEqn,layer,:,:)
            CALL write_netcdf_visual_field(layer_field_varid(5,layer),field)
            field=0.0_wp
            WHERE (state%qp(idx_h,layer,:,:)>0.0_wp)
                field=state%q(idx_totMassEqn,layer,:,:)/state%qp(idx_h,layer,:,:)
            END WHERE
            CALL write_netcdf_visual_field(layer_field_varid(6,layer),field)
            IF (n_solid>0) THEN
                CALL compute_netcdf_volume_fraction(state,layer,.TRUE.,0,field)
                CALL write_netcdf_visual_field(layer_field_varid(7,layer),field)
                field=SUM(state%qp(idx_solid_first:idx_solid_last,layer,:,:),DIM=1)
                CALL write_netcdf_visual_field(layer_field_varid(10,layer),field)
                IF (n_solid>1) THEN
                    DO i=1,n_solid
                        CALL compute_netcdf_volume_fraction(state,layer,.TRUE.,i,field)
                        CALL write_netcdf_visual_field(solid_class_varid(i,layer),field)
                        field=state%qp(idx_solid_first+i-1,layer,:,:)
                        CALL write_netcdf_visual_field(solid_mass_class_varid(i,layer),field)
                    END DO
                END IF
            END IF
            IF (idx_pore>0) THEN
                field=state%qp(idx_pore,layer,:,:)
                CALL write_netcdf_visual_field(layer_field_varid(8,layer),field)
            END IF
            IF (idx_stoch>0) THEN
                field=state%qp(idx_stoch,layer,:,:)
                CALL write_netcdf_visual_field(layer_field_varid(9,layer),field)
            END IF
            DO i=1,n_add_gas
                CALL compute_netcdf_volume_fraction(state,layer,.FALSE.,i,field)
                CALL write_netcdf_visual_field(gas_class_varid(i,layer),field)
                field=state%qp(idx_add_gas_first+i-1,layer,:,:)
                CALL write_netcdf_visual_field(gas_mass_class_varid(i,layer),field)
            END DO
        END DO
        CALL write_netcdf_visual_field(b_varid,B_cent)
        field=SUM(state%qp(idx_h,:,:,:),DIM=1)
        CALL write_netcdf_visual_field(total_depth_varid,field)
        field=B_cent+field
        CALL write_netcdf_visual_field(eta_top_varid,field)
        IF (n_layers==2) THEN
            field=B_cent+state%qp(idx_h,1,:,:)
            CALL write_netcdf_visual_field(eta_l1_varid,field)
        END IF
        field=SUM(state%q(idx_totMassEqn,:,:,:),DIM=1)
        CALL write_netcdf_visual_field(total_mass_varid,field)
        CALL write_netcdf_visual_field(deposit_tot_varid,state%deposit_tot)
        field=0.0_wp
        IF (lava_flag) THEN
            IF (rho_l<=0.0_wp .OR. sp_heat_l<=0.0_wp) &
                CALL fatal_error('Invalid lava density or heat capacity for deposit temperature')
            WHERE (state%deposit_tot>0.0_wp)
                field=state%deposit_thermal_energy/(rho_l*sp_heat_l*state%deposit_tot)
            END WHERE
        END IF
        CALL write_netcdf_visual_field(deposit_temperature_varid,field)
        CALL write_netcdf_visual_field(hMax_varid,state%hmax)
        CALL write_netcdf_visual_field(pDynMax_varid,state%pdynmax)
        CALL write_netcdf_visual_field(modVelMax_varid,state%mod_vel_hor_max)
        DO i=1,n_solid
            field=state%deposit(:,:,i)
            CALL write_netcdf_visual_field(shared_class_varid(1,i),field)
            field=state%erosion(:,:,i)
            CALL write_netcdf_visual_field(shared_class_varid(2,i),field)
            field=state%erodible(i,:,:)
            CALL write_netcdf_visual_field(shared_class_varid(3,i),field)
        END DO
        DEALLOCATE(field)

        nc_time_idx=nc_time_idx+1
        CALL check(nf90_sync(ncid))
    END SUBROUTINE write_netcdf_timestep

    !> @brief Write a physical cell field with duplicated visualization rows/columns
    !>        when a computational dimension contains only one cell.
    !> @details The authoritative state arrays retain their original dimensions.
    !> Write the cell field directly, or duplicate the single-cell row or column
    !> when required by the visualization dimensions. The expanded array is an
    !> output representation only.
    !> @param[in] varid NetCDF variable identifier.
    !> @param[in] values Field values to output.
    SUBROUTINE write_netcdf_visual_field(varid,values)
        USE netcdf
        USE geometry_2d, ONLY : comp_cells_x,comp_cells_y

        !> NetCDF variable identifier.
        INTEGER, INTENT(IN) :: varid

        !> Field values to output.
        REAL(wp), INTENT(IN) :: values(:,:)

        !> Field restricted to the physical output grid, without excluded boundary cells.
        REAL(wp), ALLOCATABLE :: visible(:,:)

        !> Number of x cells written to the visual output field.
        INTEGER :: nx_visible

        !> Number of y cells written to the visual output field.
        INTEGER :: ny_visible

        IF (SIZE(values,1)/=comp_cells_x .OR. SIZE(values,2)/=comp_cells_y) &
            CALL fatal_error('NetCDF field does not match computational cell dimensions')
        nx_visible=MAX(2,comp_cells_x)
        ny_visible=MAX(2,comp_cells_y)
        IF (nx_visible==comp_cells_x .AND. ny_visible==comp_cells_y) THEN
            CALL check(nf90_put_var(ncid,varid,values,start=[1,1,nc_time_idx],count=[nx_visible,ny_visible,1]))
            RETURN
        END IF

        ALLOCATE(visible(nx_visible,ny_visible))
        visible(1:comp_cells_x,1:comp_cells_y)=values
        IF (comp_cells_x==1) visible(2,1:comp_cells_y)=visible(1,1:comp_cells_y)
        IF (comp_cells_y==1) visible(:,2)=visible(:,1)
        CALL check(nf90_put_var(ncid,varid,visible,start=[1,1,nc_time_idx],count=[nx_visible,ny_visible,1]))
    END SUBROUTINE write_netcdf_visual_field


    !******************************************************************************
    !> \brief Close the currently open NetCDF output file.
    !> @details Close the module-owned NetCDF handle through the common status checker.
    !>
    !> \note Consumes the module-owned ncid; call only after successful NetCDF initialization.
    !******************************************************************************

    SUBROUTINE close_netcdf
        USE netcdf
        IMPLICIT NONE
        IF (verbose_level >= 0) WRITE (*, *) '*** SUCCESS: Closing NetCDF file ',                                      &
        TRIM(nc_filename)
        CALL check(nf90_close(ncid))
    END SUBROUTINE close_netcdf

    !******************************************************************************
    !> \brief Validate a NetCDF status code and stop on an I/O error.
    !> @details Translate a nonzero NetCDF status into its library diagnostic and terminate
    !> rather than continuing with an invalid file operation.
    !>
    !> \param[in] status Status code returned by the checked I/O operation.
    !******************************************************************************

    SUBROUTINE check(status)
        USE netcdf

        !> Status code returned by the checked I/O operation.
        INTEGER, INTENT(IN) :: status

        IF (status /= nf90_noerr) THEN
            PRINT *, 'FATAL NetCDF Error: ', TRIM(nf90_strerror(status))
            STOP "Stopped due to NetCDF error"

        END IF
    END SUBROUTINE check

    !******************************************************************************
    !> \brief Write the canonical checkpoint for one or two material layers.
    !> @details Serialize the versioned binary checkpoint in its defined sequential record
    !> order: configuration layout, time and output indices, conservative state,
    !> shared terrain and substrate, maxima and masks, stochastic field and RNG state,
    !> and cumulative diagnostics. Include deposit thermal energy and the independent
    !> upper-layer stochastic state when applicable. Derived primitive and geometry
    !> fields are reconstructed on restore instead of stored as a second state.
    !
    !> This subroutine writes the current state of the simulation to a binary file
    !> to allow restarting the simulation later. It saves dimensions, time,
    !> conservative variables, grid variables, and statistics.
    !
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !>
    !> \param[in] filename Path to the binary checkpoint file.
    !> \param[in] runtime Current time, timestep and previous timestep history.
    !> \param[in] stochastic OU state, effective friction fluctuation and spatial-correlation
    !>                       workspace.
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !> \param[in] domain Active-cell/face lists and reconstruction halo for this simulation.
    !>
    !> \note Also serializes shared bed/substrate fields, output schedules and RNG state. The
    !>       unformatted file format depends on compatible compiler/platform record conventions.
    !******************************************************************************

    SUBROUTINE write_restart_file(filename, runtime, stochastic, state, domain)
        USE parameters_2d, ONLY: n_vars, n_solid, n_add_gas, n_stoch_vars,                                             &
                                            n_pore_vars
        USE geometry_2d, ONLY: comp_cells_x, comp_cells_y, B_vertex
        USE parameters_2d, ONLY: gas_flag, liquid_flag, lava_flag

        IMPLICIT NONE

        !> Path to the binary checkpoint file.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Current time, timestep and previous timestep history.
        CLASS(runtime_state_type), INTENT(IN) :: runtime

        !> OU state, effective friction fluctuation and spatial-correlation workspace.
        CLASS(stochastic_workspace_type), INTENT(IN) :: stochastic(:)

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Fortran unit for the binary checkpoint stream.
        INTEGER :: unit_rst

        !> I/O status code of the current operation.
        INTEGER :: ierr

        !> Length of the checkpointed processor RNG seed vector.
        INTEGER :: seed_size

        !> Length of the checkpointed layer-specific RNG seed vector.
        INTEGER :: layer_seed_size

        !> Temporary copy of the processor RNG seed vector.
        INTEGER, ALLOCATABLE :: random_seed_state(:)

        !> Fortran I/O diagnostic associated with the current checkpoint operation.
        CHARACTER(LEN=256) :: io_message

        OPEN(NEWUNIT=unit_rst, FILE=filename, FORM='UNFORMATTED',                                                      &
            STATUS='REPLACE', ACTION='WRITE', IOSTAT=ierr, IOMSG=io_message)
        CALL check_restart_io(ierr, io_message, 'opening', filename)

        WRITE (*, *) 'Writing restart file: ', TRIM(filename), ' at time ', runtime%t

        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) restart_format_magic
        CALL check_restart_io(ierr, io_message, 'writing header to', filename)
        IF (SIZE(stochastic)/=n_layers .OR. SIZE(state%q,2)/=n_layers) &
            CALL fatal_error('Restart layer workspaces do not match the configured layout')
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) comp_cells_x, &
            comp_cells_y, n_vars, n_solid, n_add_gas, n_stoch_vars, &
            n_pore_vars, n_thickness_levels, n_dyn_pres_levels, n_layers
        CALL check_restart_io(ierr, io_message, 'writing dimensions to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) &
            (rheology_l1%stochastic_rheology_flag .OR. stochastic_l1%stochastic_transport_flag), &
            substrate%topo_change_flag, gas_flag, liquid_flag, lava_flag
        CALL check_restart_io(ierr, io_message, 'writing model flags to', filename)

        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) runtime%t, runtime%dt,                                         &
            runtime%dt_old, runtime%dt_old_old, runtime%time_compensation
        CALL check_restart_io(ierr, io_message, 'writing time state to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) output_idx,                                                    &
            runtime%t_output, runtime%t_runout, runtime%t_probes
        CALL check_restart_io(ierr, io_message, 'writing output state to', filename)

        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%q
        CALL check_restart_io(ierr, io_message, 'writing conservative state to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) B_vertex
        CALL check_restart_io(ierr, io_message, 'writing nodal topography to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%erodible
        CALL check_restart_io(ierr, io_message, 'writing erodible material to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit
        CALL check_restart_io(ierr, io_message, 'writing deposits to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%erosion
        CALL check_restart_io(ierr, io_message, 'writing state%erosion to', filename)

        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%hmax
        CALL check_restart_io(ierr, io_message, 'writing maximum thickness to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%pdynmax
        CALL check_restart_io(ierr, io_message, 'writing maximum pressure to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%mod_vel_hor_max
        CALL check_restart_io(ierr, io_message, 'writing maximum velocity to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%vuln_table
        CALL check_restart_io(ierr, io_message, 'writing vulnerability state to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%hpos, state%hpos_old
        CALL check_restart_io(ierr, io_message, 'writing runout masks to', filename)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) domain%solve_mask_time
        CALL check_restart_io(ierr, io_message, 'writing release-time mask to', filename)

        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) stochastic(1)%Z
        CALL check_restart_io(ierr, io_message, 'writing stochastic field to', filename)

        seed_size = 0
        IF (rheology_l1%stochastic_rheology_flag .OR. &
            stochastic_l1%stochastic_transport_flag) CALL random_seed(SIZE=seed_size)
        WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) seed_size
        CALL check_restart_io(ierr, io_message, 'writing random-seed size to', filename)

        IF (seed_size > 0) THEN
            ALLOCATE(random_seed_state(seed_size))
            CALL random_seed(GET=random_seed_state)
            WRITE (unit_rst, IOSTAT=ierr, IOMSG=io_message) random_seed_state
            CALL check_restart_io(ierr, io_message, 'writing random state to', filename)
            DEALLOCATE(random_seed_state)

        END IF

        ! Diagnostic configuration must match for exact continuation.
        WRITE(unit_rst, IOSTAT=ierr, IOMSG=io_message) output_runout_flag,                                             &
            dt_runout, eps_stop, alphas_threshold, x0_runout, y0_runout,                                               &
            runtime%stop_requested, runtime%steady_deadline,conservation_budget_diagnostic_flag
        CALL check_restart_io(ierr, io_message, 'writing diagnostic configuration to', filename)
        WRITE(unit_rst, IOSTAT=ierr, IOMSG=io_message) runtime%runout%initialized,                                     &
            runtime%runout%origin_x, runtime%runout%origin_y,                                                          &
            runtime%runout%initial_distance, runtime%runout%initial_distance_x,                                        &
            runtime%runout%initial_distance_y, runtime%runout%previous_center_x,                                       &
            runtime%runout%previous_center_y, runtime%runout%last_time,                                                &
            runtime%runout%last_distance, runtime%runout%maximum_distance,                                             &
            runtime%runout%runout_row, runtime%runout%mass_center_row
        CALL check_restart_io(ierr, io_message, 'writing runout history to', filename)
        IF (conservation_budget_diagnostic_flag) THEN
            IF (.NOT.ALLOCATED(runtime%conservation_budget)) CALL fatal_error('Missing conservation budget history')
            WRITE(unit_rst,IOSTAT=ierr,IOMSG=io_message) runtime%conservation_budget
            CALL check_restart_io(ierr,io_message,'writing conservation budget to',filename)
        END IF

        WRITE(unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit_tot
        CALL check_restart_io(ierr, io_message, 'writing shared substrate totals to', filename)
        WRITE(unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit_thermal_energy
        CALL check_restart_io(ierr, io_message, 'writing lava deposit thermal energy to', filename)

        ! L2 is present only when the configured model contains two layers.
        ! No separate checkpoint schema or historical record interpretation.
        IF (n_layers==2) THEN
            WRITE(unit_rst,IOSTAT=ierr,IOMSG=io_message) stochastic(2)%Z
            CALL check_restart_io(ierr,io_message,'writing L2 OU field to',filename)
            layer_seed_size=0
            IF (ALLOCATED(stochastic(2)%rng_state)) layer_seed_size=SIZE(stochastic(2)%rng_state)
            WRITE(unit_rst,IOSTAT=ierr,IOMSG=io_message) layer_seed_size
            CALL check_restart_io(ierr,io_message,'writing L2 RNG length to',filename)
            IF (layer_seed_size>0) THEN
                WRITE(unit_rst,IOSTAT=ierr,IOMSG=io_message) stochastic(2)%rng_state
                CALL check_restart_io(ierr,io_message,'writing L2 RNG state to',filename)
            END IF
        END IF

        CLOSE (unit_rst, IOSTAT=ierr, IOMSG=io_message)
        CALL check_restart_io(ierr, io_message, 'closing', filename)

    END SUBROUTINE write_restart_file

    !******************************************************************************
    !> \brief Validate and restore the canonical checkpoint into an initialized simulation.
    !> @details Validate the checkpoint identifier, grid and equation layout, model flags and
    !> RNG sizes before restoring the corresponding records. Restore conservative
    !> state, shared substrate, diagnostic histories and stochastic fields, checking
    !> compatibility of configured diagnostic settings. Refresh substrate totals,
    !> effective stochastic values and topographic geometry. Primitive reconstruction
    !> is performed by the main program after rebuilding the active cell lists.
    !
    !> This subroutine reads the state of the simulation from a binary file.
    !> It restores dimensions, time, conservative variables, grid variables,
    !> and statistics, and recalculates derived variables.
    !
    !
    !> @author
    !> Mattia de' Michieli Vitturi
    !>
    !> \param[in] filename Path to the binary checkpoint file.
    !> \param[in,out] runtime Current time, timestep and previous timestep history.
    !> \param[in,out] stochastic OU state, effective friction fluctuation and spatial-correlation
    !>                           workspace.
    !> \param[in,out] state Simulation cell states and accumulated diagnostics.
    !> \param[in,out] domain Active-cell/face lists and reconstruction halo for this simulation.
    !>
    !> \note Also restores shared bed/substrate fields, output schedules and RNG state, then
    !> rebuilds
    !>       dependent geometry. Dimensions/model flags must match the configured simulation.
    !******************************************************************************

    SUBROUTINE read_restart_file(filename, runtime, stochastic, state, domain)
        USE parameters_2d, ONLY: n_vars, n_solid, n_add_gas, n_stoch_vars,                                             &
                                            n_pore_vars
        USE geometry_2d, ONLY: comp_cells_x, comp_cells_y, B_vertex
        USE parameters_2d, ONLY: gas_flag, liquid_flag, lava_flag
        USE geometry_2d, ONLY: refresh_topography_geometry

        IMPLICIT NONE

        !> Path to the binary checkpoint file.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        !> Current time, timestep and previous timestep history.
        CLASS(runtime_state_type), INTENT(INOUT) :: runtime

        !> OU state, effective friction fluctuation and spatial-correlation workspace.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: stochastic(:)

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(INOUT) :: domain

        !> Fortran unit for the binary checkpoint stream.
        INTEGER :: unit_rst

        !> I/O status code of the current operation.
        INTEGER :: ierr

        !> Checkpointed x grid dimension checked against the configured layout.
        INTEGER :: nx_check

        !> Checkpointed y grid dimension checked against the configured layout.
        INTEGER :: ny_check

        !> Checkpointed state-vector dimension.
        INTEGER :: nvars_check

        !> Checkpointed number of solid classes.
        INTEGER :: nsolid_check

        !> Checkpointed number of additional gas species.
        INTEGER :: naddgas_check

        !> Checkpointed number of stochastic variables.
        INTEGER :: nstoch_check

        !> Checkpointed number of pore-pressure variables.
        INTEGER :: npore_check

        !> Checkpointed number of thickness thresholds.
        INTEGER :: nthickness_check

        !> Checkpointed number of dynamic-pressure thresholds.
        INTEGER :: ndynpres_check

        !> Length of the checkpointed processor RNG seed vector.
        INTEGER :: seed_size

        !> RNG seed-vector length required by the current processor.
        INTEGER :: current_seed_size

        !> Length of the checkpointed layer-specific RNG seed vector.
        INTEGER :: layer_seed_size

        !> Checkpointed number of mobile layers.
        INTEGER :: layers_check

        !> Temporary copy of the processor RNG seed vector.
        INTEGER, ALLOCATABLE :: random_seed_state(:)

        !> Checkpointed stochastic activation flag.
        LOGICAL :: stochastic_check

        !> Checkpointed topographic-change activation flag.
        LOGICAL :: topo_change_check

        !> Checkpointed runout diagnostic activation flag.
        LOGICAL :: runout_check

        !> Checkpointed conservation-budget activation flag.
        LOGICAL :: budget_check

        !> Checkpointed gas-carrier activation flag.
        LOGICAL :: gas_check

        !> Checkpointed liquid-carrier activation flag.
        LOGICAL :: liquid_check

        !> Checkpointed lava configuration flag.
        LOGICAL :: lava_check

        !> Checkpointed runout diagnostic sampling interval [s].
        REAL(wp) :: dt_runout_check

        !> Checkpointed runout stopping tolerance.
        REAL(wp) :: eps_stop_check

        !> Checkpointed runout thickness threshold.
        REAL(wp) :: threshold_check

        !> Checkpointed runout-reference coordinates [m].
        REAL(wp) :: origin_check(2)

        !> Binary checkpoint format identifier read from the stream.
        CHARACTER(LEN=16) :: format_magic

        !> Fortran I/O diagnostic associated with the current checkpoint operation.
        CHARACTER(LEN=256) :: io_message

        OPEN(NEWUNIT=unit_rst, FILE=filename, FORM='UNFORMATTED', STATUS='OLD',                                        &
            ACTION='READ', IOSTAT=ierr, IOMSG=io_message)
        CALL check_restart_io(ierr, io_message, 'opening', filename)

        WRITE (*, *) 'Reading restart file: ', filename

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) format_magic
        CALL check_restart_io(ierr, io_message, 'reading header from', filename)

        IF (format_magic /= restart_format_magic) THEN
            WRITE(*,*) 'ERROR: Invalid binary checkpoint header: ',                                                    &
                    TRIM(filename)
            ERROR STOP 1

        END IF

        IF (SIZE(stochastic)/=n_layers .OR. SIZE(state%q,2)/=n_layers) &
            CALL fatal_error('Restart layer workspaces do not match configured layout')

        ! Reject incompatible grid/component layouts before reading array payloads.
        ! The checkpoint stores canonical conservative states, not a qp cache.
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) nx_check, ny_check, &
            nvars_check, nsolid_check, naddgas_check, nstoch_check, &
            npore_check, nthickness_check, ndynpres_check, layers_check
        CALL check_restart_io(ierr, io_message, 'reading dimensions from', filename)
        IF (nx_check /= comp_cells_x .OR. ny_check /= comp_cells_y .OR.                                                &
            nvars_check /= n_vars .OR. nsolid_check /= n_solid .OR.                                                    &
            naddgas_check /= n_add_gas .OR. nstoch_check /= n_stoch_vars .OR.                                          &
            npore_check /= n_pore_vars .OR.                                                                            &
            nthickness_check /= n_thickness_levels .OR.                                                                &
            ndynpres_check /= n_dyn_pres_levels .OR. layers_check/=n_layers) THEN
            WRITE(*,*) 'ERROR: Restart dimensions or equation layout do not match.'
            ERROR STOP 1

        END IF

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) stochastic_check,                                               &
            topo_change_check, gas_check, liquid_check, lava_check
        CALL check_restart_io(ierr, io_message, 'reading model flags from', filename)
        IF ((stochastic_check .NEQV. &
                (rheology_l1%stochastic_rheology_flag .OR. stochastic_l1%stochastic_transport_flag)) .OR. &
            (topo_change_check .NEQV. substrate%topo_change_flag) .OR. &
            (gas_check .NEQV. gas_flag) .OR.                                                                           &
            (liquid_check .NEQV. liquid_flag) .OR.                                                                     &
            (lava_check .NEQV. lava_flag)) THEN
            WRITE(*,*) 'ERROR: Restart carrier/stochastic/topography flags do not match.'
            ERROR STOP 1

        END IF

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) runtime%t, runtime%dt,                                          &
            runtime%dt_old, runtime%dt_old_old, runtime%time_compensation
        CALL check_restart_io(ierr, io_message, 'reading time state from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) output_idx,                                                     &
            runtime%t_output, runtime%t_runout, runtime%t_probes
        CALL check_restart_io(ierr, io_message, 'reading output state from', filename)

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%q
        CALL check_restart_io(ierr, io_message, 'reading conservative state from', filename)
        ! Restore the authoritative nodal bed; shared face/centre elevations and
        ! derivative fields are regenerated later rather than checkpointed separately.
        ! Restore the authoritative nodal bed before rebuilding derived geometry.
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) B_vertex
        CALL check_restart_io(ierr, io_message, 'reading nodal topography from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%erodible
        CALL check_restart_io(ierr, io_message, 'reading erodible material from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit
        CALL check_restart_io(ierr, io_message, 'reading deposits from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%erosion
        CALL check_restart_io(ierr, io_message, 'reading state%erosion from', filename)

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%hmax
        CALL check_restart_io(ierr, io_message, 'reading maximum thickness from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%pdynmax
        CALL check_restart_io(ierr, io_message, 'reading maximum pressure from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%mod_vel_hor_max
        CALL check_restart_io(ierr, io_message, 'reading maximum velocity from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%vuln_table
        CALL check_restart_io(ierr, io_message, 'reading vulnerability state from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) state%hpos, state%hpos_old
        CALL check_restart_io(ierr, io_message, 'reading runout masks from', filename)
        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) domain%solve_mask_time
        CALL check_restart_io(ierr, io_message, 'reading release-time mask from', filename)

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) stochastic(1)%Z
        CALL check_restart_io(ierr, io_message, 'reading stochastic field from', filename)
        CALL stochastic(1)%refresh_effective

        READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) seed_size
        CALL check_restart_io(ierr, io_message, 'reading random-seed size from', filename)
        IF (((rheology_l1%stochastic_rheology_flag .OR. &
            stochastic_l1%stochastic_transport_flag) .AND. seed_size <= 0) .OR. &
            ((.NOT.(rheology_l1%stochastic_rheology_flag .OR. &
            stochastic_l1%stochastic_transport_flag)) .AND. seed_size /= 0)) THEN
            WRITE(*,*) 'ERROR: Invalid random-seed state in restart:', seed_size
            ERROR STOP 1

        END IF

        IF (seed_size > 0) THEN
            CALL random_seed(SIZE=current_seed_size)

            IF (seed_size /= current_seed_size) THEN
                WRITE(*,*) 'ERROR: Restart random-seed size does not match:',                                          &
                        seed_size, current_seed_size
                ERROR STOP 1

            END IF

            ALLOCATE(random_seed_state(seed_size))
            READ (unit_rst, IOSTAT=ierr, IOMSG=io_message) random_seed_state
            CALL check_restart_io(ierr, io_message, 'reading random state from', filename)
            CALL random_seed(PUT=random_seed_state)
            DEALLOCATE(random_seed_state)

        END IF

        READ(unit_rst, IOSTAT=ierr, IOMSG=io_message) runout_check,                                                    &
            dt_runout_check, eps_stop_check, threshold_check, origin_check,                                            &
            runtime%stop_requested, runtime%steady_deadline,budget_check
        CALL check_restart_io(ierr, io_message, 'reading diagnostic configuration from', filename)
        IF (budget_check .NEQV. conservation_budget_diagnostic_flag)                                                   &
            CALL fatal_error('Restart conservation budget diagnostic flag does not match the configured run.')
        IF (runout_check .NEQV. output_runout_flag)                                                                    &
            CALL fatal_error('Restart runout output flag does not match the configured run.')

        IF (output_runout_flag) THEN
            IF (dt_runout_check /= dt_runout .OR. eps_stop_check /= eps_stop .OR.                                      &
                    threshold_check /= alphas_threshold .OR.                                                           &
                    ANY(origin_check /= [x0_runout, y0_runout]))                                                       &
                    CALL fatal_error('Restart runout cadence, stopping threshold or origin configuration changed.')

        END IF

        READ(unit_rst, IOSTAT=ierr, IOMSG=io_message) runtime%runout%initialized,                                      &
            runtime%runout%origin_x, runtime%runout%origin_y,                                                          &
            runtime%runout%initial_distance, runtime%runout%initial_distance_x,                                        &
            runtime%runout%initial_distance_y, runtime%runout%previous_center_x,                                       &
            runtime%runout%previous_center_y, runtime%runout%last_time,                                                &
            runtime%runout%last_distance, runtime%runout%maximum_distance,                                             &
            runtime%runout%runout_row, runtime%runout%mass_center_row
        CALL check_restart_io(ierr, io_message, 'reading runout history from', filename)
        IF (ALLOCATED(runtime%conservation_budget)) DEALLOCATE(runtime%conservation_budget)
        IF (budget_check) THEN
            ALLOCATE(runtime%conservation_budget)
            READ(unit_rst,IOSTAT=ierr,IOMSG=io_message) runtime%conservation_budget
            CALL check_restart_io(ierr,io_message,'reading conservation budget from',filename)
            IF (LEN_TRIM(runtime%conservation_budget%last_row)==0)                                                     &
                CALL fatal_error('Restart is missing initialized conservation budget history')
        END IF

        READ(unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit_tot
        CALL check_restart_io(ierr, io_message, 'reading shared substrate totals from', filename)
        READ(unit_rst, IOSTAT=ierr, IOMSG=io_message) state%deposit_thermal_energy
        CALL check_restart_io(ierr, io_message, 'reading lava deposit thermal energy from', filename)
        CALL state%refresh_substrate_totals()
        IF (output_runout_flag .AND. .NOT. runtime%runout%initialized)                                                 &
            CALL fatal_error('Restart is missing initialized runout diagnostic history.')

        IF (n_layers==2) THEN
            READ(unit_rst,IOSTAT=ierr,IOMSG=io_message) stochastic(2)%Z
            CALL check_restart_io(ierr,io_message,'reading L2 OU field from',filename)
            READ(unit_rst,IOSTAT=ierr,IOMSG=io_message) layer_seed_size
            CALL check_restart_io(ierr,io_message,'reading L2 RNG length from',filename)
            IF (ALLOCATED(stochastic(2)%rng_state)) DEALLOCATE(stochastic(2)%rng_state)
            IF (layer_seed_size<0) CALL fatal_error('Invalid L2 RNG length in restart')
            IF (layer_seed_size>0) THEN
                CALL random_seed(SIZE=current_seed_size)
                IF (layer_seed_size/=current_seed_size) &
                    CALL fatal_error('L2 restart RNG state is incompatible with this compiler')
                ALLOCATE(stochastic(2)%rng_state(layer_seed_size))
                READ(unit_rst,IOSTAT=ierr,IOMSG=io_message) stochastic(2)%rng_state
                CALL check_restart_io(ierr,io_message,'reading L2 RNG state from',filename)
            END IF
            IF ((rheology_l2%stochastic_rheology_flag .OR. stochastic_l2%stochastic_transport_flag) .NEQV. &
                (layer_seed_size>0)) CALL fatal_error('L2 stochastic restart configuration mismatch')
            CALL stochastic(2)%refresh_effective()
        END IF

        CLOSE (unit_rst, IOSTAT=ierr, IOMSG=io_message)
        CALL check_restart_io(ierr, io_message, 'closing', filename)

        ! Physical variables are reconstructed in the main program after
        ! check_solve has populated the compact cell lists.
        CALL refresh_topography_geometry

        WRITE (*, *) 'Restart completed successfully at time t = ', runtime%t

    END SUBROUTINE read_restart_file

    !******************************************************************************
    !> \brief Attach operation and filename context to binary-restart I/O failures.
    !> @details Attach the operation and checkpoint filename to any nonzero Fortran I/O
    !> status and terminate immediately.
    !>
    !> \param[in] status Status code returned by the checked I/O operation.
    !> \param[in] message Diagnostic text describing the operation or failure.
    !> \param[in] operation Human-readable name of the restart operation being checked.
    !> \param[in] filename Path to the binary checkpoint file.
    !******************************************************************************

    SUBROUTINE check_restart_io(status, message, operation, filename)

        !> Status code returned by the checked I/O operation.
        INTEGER, INTENT(IN) :: status

        !> Diagnostic text describing the operation or failure.
        CHARACTER(LEN=*), INTENT(IN) :: message

        !> Human-readable name of the restart operation being checked.
        CHARACTER(LEN=*), INTENT(IN) :: operation

        !> Path to the binary checkpoint file.
        CHARACTER(LEN=*), INTENT(IN) :: filename

        IF (status /= 0) THEN
            WRITE(*,*) 'ERROR: Failed ', TRIM(operation), ' restart file ',                                            &
                    TRIM(filename), ': ', TRIM(message)
            ERROR STOP 1

        END IF

    END SUBROUTINE check_restart_io

    END MODULE inpout_2d
