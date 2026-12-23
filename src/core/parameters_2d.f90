!> @file parameters_2d.f90
!> @brief Shared run parameters, component indices and source-rate workspaces.
!> @details Defines the configured working precision, global structural input,
!> numerical controls, boundary descriptors and shared mass-exchange rate type.
!> Input setup establishes the structural configuration before solver allocation.

!********************************************************************************
!> @brief Define shared numerical controls and canonical component indices.
!> @details Collect run-wide input settings, source geometry and composition,
!> reconstruction and timestep controls, and boundary-condition arrays. The
!> canonical indices describe primitive and conservative layouts separately;
!> optional scalar indices are zero when absent and species ranges may be empty.
!> Physical-law-specific coefficients are defined in the corresponding modules.
!********************************************************************************

MODULE parameters_2d

    IMPLICIT NONE
    !> Single-precision real kind with at least six decimal digits.
    INTEGER, PARAMETER :: sp = Selected_Real_Kind (P=6,R=37)
    !> Double-precision real kind with at least fifteen decimal digits.
    INTEGER, PARAMETER :: dp = Selected_Real_Kind (P=15,R=307)

    !> working precision
    INTEGER, PARAMETER :: wp = dp

    !> @brief Cell-local signed mobile mass/heat rates and substrate volume transfers.
    !> @details Source kernels fill this workspace for a physical process. Signed
    !> mobile increments are combined separately from nonnegative erosion and
    !> deposition volume rates; the latter retain species information for the
    !> substrate update. Reset the workspace before reuse with a new cell or process.
    TYPE mass_exchange_rates_type
        !> Signed mobile mixture mass source [kg/(m2 s)].
        REAL(wp) :: mixture_mass_rate=0.0_wp
        !> Signed sensible heat source [W/m2].
        REAL(wp) :: energy_rate=0.0_wp

        !> Bed elevation change rate [m/s].
        REAL(wp) :: dB_dt=0.0_wp
        !> Positive immobilized lava thickness rate [m/s].
        REAL(wp) :: lava_deposit_rate=0.0_wp
        !> Positive sensible-energy rate transferred by lava immobilization [W/m2].
        REAL(wp) :: lava_deposit_energy_rate=0.0_wp
        !> Positive carrier volume withdrawal per area and time [m/s].
        REAL(wp) :: carrier_withdrawal_volume_rate=0.0_wp
        !> Carrier volume supplied by erosion per area and time [m/s].
        REAL(wp) :: carrier_erosion_rate=0.0_wp
        !> Carrier volume removed by deposition per area and time [m/s].
        REAL(wp) :: carrier_deposition_rate=0.0_wp
        !> Signed solid mass source by class [kg/(m2 s)].
        REAL(wp), ALLOCATABLE :: solid_mass_rate(:)

        !> Signed additional-gas mass source by species [kg/(m2 s)].
        REAL(wp), ALLOCATABLE :: add_gas_mass_rate(:)
        !> Positive solid volume supplied by erosion per area and time, by class [m/s].
        REAL(wp), ALLOCATABLE :: solid_erosion_rate(:)

        !> Positive solid volume removed by deposition per area and time, by class [m/s].
        REAL(wp), ALLOCATABLE :: solid_deposition_rate(:)
    END TYPE




    !> Largest representable positive real value in the working precision.
    REAL(wp), PARAMETER :: xinf = HUGE(0.0_wp)

    !> Positive constant 4/3.
    REAL(wp), PARAMETER :: four_thirds = 4.0_wp / 3.0_wp

    !> Negative constant -4/3.
    REAL(wp), PARAMETER :: neg_four_thirds = -4.0_wp / 3.0_wp


    !> Thickness below which a cell is treated as numerically dry [m].
    REAL(wp), PARAMETER :: dry_thickness_tolerance = 1.0E-10_wp


    !> Initial time step
    REAL(wp) :: dt0

    !> Largest time step allowed
    REAL(wp) :: max_dt

    !> Courant-Friedrichs-Lewy parameter
    REAL(wp) :: cfl

    !> Face-speed timestep policy: 'directional_min' (legacy default) or 'combined'.
    !> Selected during input setup, then read-only in the spatial operator.
    !> Both policies retain the configured CFL limits and all integrator time caps.
    CHARACTER(LEN=32) :: cfl_policy = 'directional_min'

    !> KT transport-depth reconstruction: h_x, eta_x, minmod, froude_blend (directional Fr),
    !> or froude_blend_isotropic (horizontal-speed Fr).
    !> The hydrostatic/path term continues to use eta_x independently.
    CHARACTER(LEN=32) :: kt_trace_reconstruction = 'eta_x'

    !> Default Froude number below which the blend uses the free surface [-].
    REAL(wp), PARAMETER :: default_fr_blend_lower = 0.95_wp

    !> Default Froude number above which the blend uses depth [-].
    REAL(wp), PARAMETER :: default_fr_blend_upper = 1.50_wp

    !> Lower transition threshold shared by both Froude reconstructions [-].
    REAL(wp) :: fr_blend_lower = default_fr_blend_lower

    !> Upper transition threshold shared by both Froude reconstructions [-].
    REAL(wp) :: fr_blend_upper = default_fr_blend_upper

    !> parameter for desingularization
    REAL(wp) :: eps_sing

    !> parameter for desingularization**4
    REAL(wp) :: eps_sing4

    !> Slope coefficient in the linear reconstruction
    REAL(wp) :: reconstr_coeff

    !> Flag to choose if we add the rheology
    !> - T      => rheology activated
    !> - F      => no rheology
    !> .
    LOGICAL :: rheology_flag

    ! Cooling can be set independently of the rheology via TEMPERATURE_PARAMETERS.

    !> Select the liquid-carrier configuration.
    LOGICAL :: liquid_flag

    !> Select the lava-carrier configuration.
    LOGICAL :: lava_flag = .FALSE.
    !> Select the gas-carrier configuration.
    LOGICAL :: gas_flag

    !> Enable lateral radial-perimeter injection.
    LOGICAL :: radial_source_flag

    !> Enable a prescribed computational-domain boundary inlet.
    LOGICAL :: lateral_source_flag

    !> Request one OpenMP worker.
    LOGICAL :: serial_flag

    !> Opt-in cumulative conservation diagnostics.
    LOGICAL :: conservation_budget_diagnostic_flag=.FALSE.

    !> Flag to choose if initial volume is subtracted from topography or erodible layer
    !> - T      => change initial topography or erodible layer by subtracting initial volume
    !> - F      => keep initial topography or erodible layer
    !> .
    LOGICAL :: subtract_init_flag

    !> Flag to correct for the topography slope when computing pressure forces
    !> - T      => correction active
    !> - F      => correction not active
    !> .
    LOGICAL :: slope_correction_flag

    !> Flag to account for the centrifugal force associated with topography curvature
    !> - T      => compute the term
    !> - F      => neglect the term
    !> .
    LOGICAL :: curvature_term_flag

    !> Use internal mass fluxes for slope changes instead of the local Hessian.
    LOGICAL :: face_curvature = .FALSE.

    !> Report face power with detailed timestep diagnostics.
    LOGICAL :: face_power_log = .FALSE.

    !> Remove transported flow material entering the identified sea zone.
    LOGICAL :: sea_mass_removal_flag = .FALSE.

    !> Flag to use the Sutherland's law for gas viscosity
    !> - T     => use Sutherland's law
    !> - F     => do not use
    !> .
    LOGICAL :: sutherland_flag

    !> Elevation of the water level in the DEM file
    REAL(wp) :: water_level

    !> Number of thickness thresholds in the vulnerability diagnostic.
    INTEGER :: n_thickness_levels
    !> Number of dynamic-pressure thresholds in the vulnerability diagnostic.
    INTEGER :: n_dyn_pres_levels
    !> Configured flow-thickness exceedance thresholds [m].
    REAL(wp), ALLOCATABLE :: thickness_levels(:)
    !> Configured dynamic-pressure exceedance thresholds [Pa].
    REAL(wp), ALLOCATABLE :: dyn_pres_levels(:)

    !> x-coordinate of center of the source
    REAL(wp) :: x_source

    !> y-coordinate of center of the source
    REAL(wp) :: y_source

    !> radius (or first semi-axis)
    REAL(wp) :: r_source

    !> second semi-axis
    REAL(wp) :: r2_source

    !> angle between W-E direction and first semi-axis (clockwise)
    REAL(wp) :: angle_source

    !> Compass bearing (degrees, N=0 clockwise) of the centre of the active
    !> radial-source emission sector. Only used when arc_width_source < 360.
    REAL(wp) :: azimuth_source

    !> Full angular width (degrees) of the active radial-source emission sector.
    !> 360 (default) activates the full source perimeter.
    REAL(wp) :: arc_width_source

    !> Prescribed source velocity [m/s].
    REAL(wp) :: vel_source
    !> Source mixture temperature [K].
    REAL(wp) :: T_source
    !> Prescribed source thickness [m].
    REAL(wp) :: h_source
    !> Prescribed source Richardson number, when used to determine inlet conditions.
    REAL(wp) :: Ri_source
    !> Prescribed mass flow rate for the inlet.
    REAL(wp) :: mfr_source

    !> Input solid volume fractions, indexed by solid class.
    REAL(wp) :: alphas_source(100)
    !> Input additional-gas volume fractions, indexed by gas species.
    REAL(wp) :: alphag_source(100)
    !> Flag to use a parameterized grain-size distribution instead of explicit arrays
    LOGICAL :: particle_distribution_flag

    !> Fractal dimension of the weight grain-size distribution
    REAL(wp) :: fractal_dim
    !> Minimum diameter in the parameterized grain-size distribution [m].
    REAL(wp) :: diam_min
    !> Maximum diameter in the parameterized grain-size distribution [m].
    REAL(wp) :: diam_max
    !> Minimum solid material density in the diameter-dependent relation [kg/m3].
    REAL(wp) :: rho_s_min
    !> Maximum solid material density in the diameter-dependent relation [kg/m3].
    REAL(wp) :: rho_s_max
    !> Slope coefficient in the log-diameter density relation.
    REAL(wp) :: sigmoid_k
    !> Reference diameter in the sigmoid density relation [m].
    REAL(wp) :: sigmoid_d0
    !> Prescribed total solid volume fraction for the parameterized distribution.
    REAL(wp) :: alphas_source_total

    !> Source solid mass fractions in canonical species order.
    REAL(wp) :: xs_source(100)
    !> Source additional-gas mass fractions in canonical species order.
    REAL(wp) :: xg_source(100)
    !> Four configured time-window parameters for source forcing.
    REAL(wp) :: time_param(4)


    !> Optional piecewise-constant velocity history for the bottom radial source
    INTEGER :: n_intervals
    !> Time boundaries of the piecewise-constant bottom-source history [s].
    REAL(wp) :: t_intervals(100)
    !> Bottom-source velocity for each prescribed interval [m/s].
    REAL(wp) :: vel_intervals(100)

    !> Lateral source side:\n
    !> - 'E'       => East (requires x1_source and x2_source);
    !> - 'W'       => West (requires x1_source and x2_source);
    !> - 'S'       => South (requires y1_source and y2_source);
    !> - 'N'       => North (requires y1_source and y2_source);
    !> .
    CHARACTER(LEN=20) :: source_side
    !> Destination layer of the unique lateral boundary source (1 or 2).
    INTEGER :: source_layer=1


    !> 1st coordinate for lateral source (E or W)
    REAL(wp) :: x1_source
    !> 2nd coordinate for lateral source (E or W)
    REAL(wp) :: x2_source

    !> 1st coordinate for lateral source (S or N)
    REAL(wp) :: y1_source
    !> 2nd coordinate for lateral source (S or N)
    REAL(wp) :: y2_source

    !> Select the prescribed collapsing-volume initial condition.
    LOGICAL :: collapsing_volume_flag

    !> Center x coordinate of the initial circular footprint [m].
    REAL(wp) :: x_collapse
    !> Center y coordinate of the initial circular footprint [m].
    REAL(wp) :: y_collapse
    !> Radius of the initial circular footprint [m].
    REAL(wp) :: r_collapse
    !> Initial collapsing-volume temperature [K].
    REAL(wp) :: T_collapse
    !> Prescribed collapsing-volume depth [m].
    REAL(wp) :: h_collapse
    !> Initial solid volume fractions by class.
    REAL(wp) :: alphas_collapse(100)
    !> Initial additional-gas volume fractions by species.
    REAL(wp) :: alphag_collapse(100)

    !> Enable injection through the bottom of the circular/elliptical source.
    LOGICAL :: bottom_radial_source_flag

    ! Elisa Biagioli's fissural-source input model, adapted for per-fissure
    ! cell fractions and linear injection velocities.
    !> Enable injection through configured bottom fissures.
    LOGICAL :: bottom_fissural_source_flag
    !> Number of configured fissures.
    INTEGER :: n_fissures
    !> Two x coordinates for each fissure endpoint pair [m].
    REAL(wp) :: x_fissures_end_points(2,100)
    !> Two y coordinates for each fissure endpoint pair [m].
    REAL(wp) :: y_fissures_end_points(2,100)
    !> Width of each fissure [m].
    REAL(wp) :: width_fissures(100)
    !> Prescribed linear injection velocity for each fissure [m/s].
    REAL(wp) :: linear_vel_fissures(100)
    !> Injection temperature for each fissure [K].
    REAL(wp) :: T_fissures(100)
    !> Source time-window parameters indexed by parameter and fissure.
    REAL(wp) :: time_param_fissures(4,100)
    ! Composition of each fissure as mass fractions. A composition given as
    ! volume fractions is converted at each fissure's own temperature, so all
    ! fissures carry the same volume fractions.
    !> Solid mass fractions per fissure, in canonical species order.
    REAL(wp), ALLOCATABLE :: xs_fissures(:,:)
    !> Additional-gas mass fractions per fissure, in canonical species order.
    REAL(wp), ALLOCATABLE :: xg_fissures(:,:)
    !> Initial temperature of the pile of material
    REAL(wp) :: T_init

    !> Initial W-E velocity of the pile of material
    REAL(wp) :: u_init


    !> Initial S-N velocity of the pile of material
    REAL(wp) :: v_init

    !> Initial sediment concentration in the pile of material
    REAL(wp), ALLOCATABLE :: alphas_init(:)

    !> Dimensionless excess pore-pressure production factor for the active injection source.
    REAL(wp) :: pore_pres_fract


    !> Number of conservative variables
    INTEGER :: n_vars

    !> Number of equations
    INTEGER :: n_eqns

    !> Number of material layers (one or two); closure-specific restrictions apply.
    INTEGER :: n_layers

    !> Number of solid classes
    INTEGER :: n_solid

    !> Number of additional gas components
    INTEGER :: n_add_gas

    !> Number of transported stochastic components (zero or one).
    INTEGER :: n_stoch_vars
    !> Number of transported pore-pressure components (zero or one).
    INTEGER :: n_pore_vars

    !> Primitive depth component index.
    INTEGER :: idx_h
    !> Reconstructed x-discharge component index.
    INTEGER :: idx_hu
    !> Reconstructed y-discharge component index.
    INTEGER :: idx_hv
    !> Primitive temperature component index.
    INTEGER :: idx_T
    !> First primitive solid mass-fraction index.
    INTEGER :: idx_solid_first
    !> Last primitive solid mass-fraction index; empty range if absent.
    INTEGER :: idx_solid_last
    !> First primitive additional-gas fraction index.
    INTEGER :: idx_add_gas_first
    !> Last primitive additional-gas fraction index; empty range if absent.
    INTEGER :: idx_add_gas_last
    !> Optional primitive stochastic index; zero when absent.
    INTEGER :: idx_stoch
    !> Optional primitive pore-pressure index; zero when absent.
    INTEGER :: idx_pore
    !> Primitive horizontal x-velocity index.
    INTEGER :: idx_u
    !> Primitive horizontal y-velocity index.
    INTEGER :: idx_v

    !> Conservative total mass equation index.
    INTEGER :: idx_totMassEqn
    !> Conservative x-momentum equation index.
    INTEGER :: idx_uEqn
    !> Conservative y-momentum equation index.
    INTEGER :: idx_vEqn
    !> Conservative sensible thermal-content equation index.
    INTEGER :: idx_engyEqn
    !> First conservative solid mass equation index.
    INTEGER :: idx_solidEqn_first
    !> Last conservative solid mass equation index.
    INTEGER :: idx_solidEqn_last
    !> First conservative additional-gas mass equation index.
    INTEGER :: idx_addGasEqn_first
    !> Last conservative additional-gas mass equation index.
    INTEGER :: idx_addGasEqn_last
    !> Optional conservative stochastic equation index; zero when absent.
    INTEGER :: idx_stochEqn
    !> Optional conservative pore-pressure equation index; zero when absent.
    INTEGER :: idx_poreEqn

    !> Maximum number of nonlinear iterations.
    INTEGER, PARAMETER :: max_nl_iter = 100

    !> Configured absolute nonlinear residual tolerance bound.
    REAL(wp), PARAMETER :: tol_abs = 1.0E-5_wp
    !> Configured relative nonlinear residual tolerance.
    REAL(wp), PARAMETER :: tol_rel = 1.0E-5_wp

    !> Limiter for the slope in the linear reconstruction:\n
    !> - 'none'     => no limiter (constant value);
    !> - 'minmod'   => minmod slope;
    !> - 'superbee' => superbee limiter (Roe, 1985);
    !> - 'van_leer' => monotonized central-difference limiter (van Leer, 1977)
    !> .
    INTEGER :: limiter(30) = -1

    !> Van Leer limiter parameter
    REAL(wp) :: theta

    !> initial time for the run
    REAL(wp) :: t_start

    !> end time for the run
    REAL(wp) :: t_end

    !> time interval for the output of the solution
    REAL(wp) :: dt_output

    !> Runtime verbosity selector.
    INTEGER :: verbose_level

    !> @brief Boundary condition for one reconstructed component and layer.
    !> @details The flag selects the prescribed value (Dirichlet) or gradient
    !> (Neumann); the reconstruction operator interprets the value in component units.
    TYPE bc
        !> Boundary-condition selector: zero for Dirichlet, one for Neumann.
        INTEGER :: flag
        !> Prescribed component value or spatial gradient, according to flag.
        REAL(wp) :: value
    END TYPE bc

    ! -------boundary conditions variables
    ! HU/HV prescribe h times Favre velocity (h times integrated momentum / mass).
    ! Their Neumann and extrapolated gradients use the same discharge definition.
    ! This equals h times geometrical velocity for a uniform profile.

    !> bcW&flag defines the west boundary condition:\n
    !> - bcW%flag = 0     => Dirichlet boundary condition;
    !> - bcW%flag = 1     => Neumann boundary condition.
    !> .
    !> bcLWvalue is the value of the left boundary condition:\n
    !> - value of the variable for Dirichlet boundary condition (bcW%flag=0);
    !> - gradient of the variable for Neumann boundary condition (bcW%flag=1).
    !> .
    !> Boundary conditions indexed by component and material layer.
    TYPE(bc), ALLOCATABLE :: bcW(:,:)

    !> bcE&flag defines the east boundary condition:\n
    !> - bcE%flag = 0     => Dirichlet boundary condition;
    !> - bcE%flag = 1     => Neumann boundary condition.
    !> .
    !> bcE%value is the value of the right boundary condition:\n
    !> - value of the variable for Dirichlet boundary condition (bcE%flag=0);
    !> - gradient of the variable for Neumann boundary condition (bcE%flag=1).
    !> .
    !> Boundary conditions indexed by component and material layer.
    TYPE(bc), ALLOCATABLE :: bcE(:,:)

    !> bcS&flag defines the south boundary condition:\n
    !> - bcS%flag = 0     => Dirichlet boundary condition;
    !> - bcS%flag = 1     => Neumann boundary condition.
    !> .
    !> bcS%value is the value of the bottom boundary condition:\n
    !> - value of the variable for Dirichlet boundary condition (bcS%flag=0);
    !> - gradient of the variable for Neumann boundary condition (bcS%flag=1).
    !> .
    !> Boundary conditions indexed by component and material layer.
    TYPE(bc), ALLOCATABLE :: bcS(:,:)

    !> bcN&flag defines the north boundary condition:\n
    !> - bcN%flag = 0     => Dirichlet boundary condition;
    !> - bcN%flag = 1     => Neumann boundary condition.
    !> .
    !> bcN%value is the value of the top boundary condition:\n
    !> - value of the variable for Dirichlet boundary condition (bcN%flag=0);
    !> - gradient of the variable for Neumann boundary condition (bcN%flag=1).
    !> .
    !> Boundary conditions indexed by component and material layer.
    TYPE(bc), ALLOCATABLE :: bcN(:,:)

CONTAINS
    !> @brief Assign canonical primitive and conservative component indices.
    !> @details Reject inconsistent solid, gas and optional-field counts before indexing.
    SUBROUTINE configure_canonical_state_indices()

        !> Next free canonical index as optional fields are appended.
        INTEGER :: next_index
        IF (n_solid<0 .OR. n_add_gas<0 .OR. n_stoch_vars<0 .OR. n_pore_vars<0)                                         &
            ERROR STOP 'Negative canonical component count'
        IF (n_stoch_vars>1 .OR. n_pore_vars>1)                                                                         &
            ERROR STOP 'Unsupported optional component count'
        IF (n_vars/=4+n_solid+n_add_gas+n_stoch_vars+n_pore_vars)                                                      &
            ERROR STOP 'Inconsistent canonical variable count'
        ! Establish base slots; velocity, discharge and momentum have distinct meanings.
        idx_h=1; idx_hu=2; idx_hv=3; idx_T=4
        idx_totMassEqn=1; idx_uEqn=2; idx_vEqn=3; idx_engyEqn=4
        idx_solid_first=5; idx_solid_last=4+n_solid
        idx_solidEqn_first=idx_solid_first; idx_solidEqn_last=idx_solid_last
        idx_add_gas_first=idx_solid_last+1
        idx_add_gas_last=idx_solid_last+n_add_gas
        idx_addGasEqn_first=idx_add_gas_first
        idx_addGasEqn_last=idx_add_gas_last
        ! Append enabled optional transported components after the species ranges.
        next_index=idx_add_gas_last
        idx_stoch=0; idx_stochEqn=0

        IF (n_stoch_vars==1) THEN
            next_index=next_index+1
            idx_stoch=next_index; idx_stochEqn=next_index

        END IF

        idx_pore=0; idx_poreEqn=0

        IF (n_pore_vars==1) THEN
            next_index=next_index+1
            idx_pore=next_index; idx_poreEqn=next_index

        END IF

        idx_u=2; idx_v=3
    END SUBROUTINE configure_canonical_state_indices

    !> @brief Reinitialize mass-exchange rate workspace for the configured species counts.
    !> @details Resize allocated species arrays when the layout changes and zero all rate fields.
    !> @param[in,out] r Rate workspace, preserving valid allocations where possible.
    SUBROUTINE reset_mass_exchange_rates(r)

        !> Rate workspace, preserving valid allocations where possible.
        TYPE(mass_exchange_rates_type), INTENT(INOUT) :: r

        ! Retain correctly sized species storage and discard incompatible allocations.
        IF (ALLOCATED(r%solid_mass_rate)) THEN
        IF (SIZE(r%solid_mass_rate)/=n_solid) DEALLOCATE(r%solid_mass_rate)

        END IF

        IF (ALLOCATED(r%add_gas_mass_rate)) THEN
        IF (SIZE(r%add_gas_mass_rate)/=n_add_gas) DEALLOCATE(r%add_gas_mass_rate)

        END IF

        IF (ALLOCATED(r%solid_erosion_rate)) THEN
        IF (SIZE(r%solid_erosion_rate)/=n_solid) DEALLOCATE(r%solid_erosion_rate)

        END IF

        IF (ALLOCATED(r%solid_deposition_rate)) THEN
        IF (SIZE(r%solid_deposition_rate)/=n_solid) DEALLOCATE(r%solid_deposition_rate)

        END IF

        IF (.NOT.ALLOCATED(r%solid_mass_rate)) ALLOCATE(r%solid_mass_rate(n_solid))
        IF (.NOT.ALLOCATED(r%add_gas_mass_rate)) ALLOCATE(r%add_gas_mass_rate(n_add_gas))
        IF (.NOT.ALLOCATED(r%solid_erosion_rate)) ALLOCATE(r%solid_erosion_rate(n_solid))
        IF (.NOT.ALLOCATED(r%solid_deposition_rate)) ALLOCATE(r%solid_deposition_rate(n_solid))
        ! Clear every physical rate so no previous process contributes to the next cell.
        r%mixture_mass_rate=0.0_wp
        r%energy_rate=0.0_wp
        r%dB_dt=0.0_wp
        r%lava_deposit_rate=0.0_wp
        r%lava_deposit_energy_rate=0.0_wp
        r%carrier_withdrawal_volume_rate=0.0_wp
        r%carrier_erosion_rate=0.0_wp
        r%carrier_deposition_rate=0.0_wp
        r%solid_mass_rate=0.0_wp
        r%add_gas_mass_rate=0.0_wp
        r%solid_erosion_rate=0.0_wp
        r%solid_deposition_rate=0.0_wp
    END SUBROUTINE

END MODULE parameters_2d
