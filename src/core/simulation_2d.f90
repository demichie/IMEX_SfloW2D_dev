!> @file simulation_2d.f90
!> @brief Simulation lifecycle and accepted timestep coordination.
!> @details Aggregates the state, shared active domain, layer configurations and numerical
!> workspaces. Connects the driver to the spatial and Lie integration operators.

!********************************************************************************
!> \brief Simulation component aggregation and lifecycle
!
!> This module owns the state, runtime data and numerical workspaces that form
!> one simulation and coordinates their lifecycle.
!>
!> @details Owns state, runtime, one shared active-cell domain, layout and numerical
!> workspaces. A temporary source registry validates groups before the
!> executor takes ownership; finalization releases the persistent storage.
!********************************************************************************

MODULE simulation_2d

    USE mass_injection_coefficients_2d, ONLY : set_source_time_coefficients

    USE source_registry_2d, ONLY : source_registry_type,source_group_type,SOURCE_SCOPE_L1
    USE source_catalog_2d, ONLY : SOURCE_METHOD_NEWTON,RHEOLOGY_ID_QUADRATIC
    USE parameters_2d, ONLY : bottom_radial_source_flag,bottom_fissural_source_flag
    USE source_configuration_2d, ONLY : initialize_configured_sources
    USE diagnostics_2d, ONLY : fatal_error

    USE rheology_parameters_2d, ONLY : rheology_l1,rheology_l2
    USE thermal_parameters_2d, ONLY : thermal_l1,thermal_l2
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_l1,pore_pressure_l2, &
        pore_pressure_cache_l1,pore_pressure_cache_l2
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_l1,mass_exchange_l2
    USE model_layout_2d, ONLY : model_layout_type
    USE layer_physics_2d, ONLY : layer_physics_type
    USE profile_configuration_2d, ONLY : has_nonuniform_profiles,layer_profiles

    USE parameters_2d, ONLY : wp, n_layers, n_vars, n_eqns, n_solid, n_add_gas, &
            n_stoch_vars, n_pore_vars, rheology_flag, configure_canonical_state_indices
    USE parameters_2d, ONLY : gas_flag,lateral_source_flag,sea_mass_removal_flag,slope_correction_flag
    USE geometry_2d, ONLY : comp_cells_x,comp_cells_y


    USE runtime_2d, ONLY : runtime_state_type
    USE state_fields, ONLY : state_type
    USE domain_2d, ONLY : domain_type
    USE spatial_operator_2d, ONLY : spatial_operator_type
    USE time_integration_2d, ONLY : time_integration_workspace_type
    USE stochastic_module, ONLY : stochastic_workspace_type,stochastic_l1,stochastic_l2

    IMPLICIT NONE

    PRIVATE

    PUBLIC :: simulation_context_type
    PUBLIC :: simulation
    PUBLIC :: TIMESTEP_EVENT_SOURCE_WINDOWS, TIMESTEP_EVENT_STOCHASTIC_PREPARED
    PUBLIC :: TIMESTEP_EVENT_LIE_COMPLETE
    PUBLIC :: TIMESTEP_EVENT_CLOCK_ADVANCED

    INTEGER, PARAMETER :: TIMESTEP_EVENT_SOURCE_WINDOWS=1
    INTEGER, PARAMETER :: TIMESTEP_EVENT_STOCHASTIC_PREPARED=2
    INTEGER, PARAMETER :: TIMESTEP_EVENT_LIE_COMPLETE=3
    INTEGER, PARAMETER :: TIMESTEP_EVENT_CLOCK_ADVANCED=5

    ABSTRACT INTERFACE
        !> \brief Report one completed production-timestep phase to an observer.
        !> @details The callback observes the phase order and timing of the production
        !> driver; it receives no state arrays and must not alter the simulation.
        !> \param[in] event Completed phase identifier from TIMESTEP_EVENT_*.
        !> \param[in] time Step-start time, or the advanced time for the clock event [s].
        !> \param[in] dt Timestep length used by the completed phase [s].
    SUBROUTINE timestep_event_observer(event,time,dt)
            IMPORT :: wp

            !> Completed phase identifier from TIMESTEP_EVENT_*.
            INTEGER, INTENT(IN) :: event

            !> Step-start time, or the advanced time for the clock event [s].
            REAL(wp), INTENT(IN) :: time

            !> Timestep length used by the completed phase [s].
            REAL(wp), INTENT(IN) :: dt
    END SUBROUTINE timestep_event_observer
    END INTERFACE

    !> \brief Ownership root for runtime, states and reusable numerical workspaces.
    !> \details Initialization follows the model-layout dependencies; finalization
    !>          releases the owned storage without moving it into global facades.
    TYPE :: simulation_context_type

        !> Owned simulation clock, accepted-step history and output schedule.
        TYPE(runtime_state_type) :: runtime
        !> Validated number of layers and canonical component indices.
        TYPE(model_layout_type) :: model_layout

        !> Validated before worker allocation.
        TYPE(layer_physics_type), ALLOCATABLE :: layer_physics(:)
        !> Canonical fluid state and shared substrate inventories.
        TYPE(state_type) :: state

        !> Shared OR active cell and face workset for all layer slots.
        TYPE(domain_type) :: domain

        !> One HP-PCCU workspace per layer slot.
        TYPE(spatial_operator_type), ALLOCATABLE :: spatial_operators(:)
        !> Owned spatial/Lie integration workspace and source executor.
        TYPE(time_integration_workspace_type) :: time_integration

        !> Independent OU workspace for each layer.
        TYPE(stochastic_workspace_type), ALLOCATABLE :: stochastic(:)

    CONTAINS

        PROCEDURE :: initialize => initialize_simulation
        PROCEDURE :: finalize => finalize_simulation
        PROCEDURE :: advance_timestep => advance_simulation_timestep

    END TYPE simulation_context_type

    !> Simulation context used by the production driver.
    TYPE(simulation_context_type) :: simulation

CONTAINS

    !> \brief Initialize model metadata and simulation-owned numerical workspaces.
    !> @details Establish canonical indices, validate profile restrictions and bind
    !> the per-layer physical configuration before allocating grid fields. Construct
    !> the source schedule using the source registry, transfer its validated groups
    !> to the Lie executor, and allocate a spatial and stochastic workspace per layer.
    !> Unsupported physical configurations terminate setup before time integration.
    !> \param[in,out] this Simulation-owned state, configuration descriptors and numerical
    !> workspaces.

    SUBROUTINE initialize_simulation(this)

        !> Simulation-owned state, configuration descriptors and numerical workspaces.
        CLASS(simulation_context_type), INTENT(INOUT) :: this

        !> Diagnostic from source-registry configuration; empty on success.
        CHARACTER(LEN=256) :: source_error

        !> Temporary validated source groups for executor setup.
        TYPE(source_registry_type) :: source_registry

        !> Setup-only source descriptors for profile validation.
        TYPE(source_group_type), ALLOCATABLE :: groups(:)

        !> Mobile-layer slot index.
        INTEGER :: layer

        !> Index of a configured Lie source group.
        INTEGER :: group_index

        !> Number of configured drag groups applicable to the layer.
        INTEGER :: n_drag_groups

        !> Index of a source name in its configured group.
        INTEGER :: source_index

        ! Canonical state indices must be available before any initial-condition
        ! conversion, including collapsing-volume initialization.
        CALL configure_canonical_state_indices()

        CALL this%model_layout%initialize( n_layers, n_vars, n_eqns, n_solid,                                          &
            n_add_gas, n_stoch_vars, n_pore_vars )

        ! Retain the restricted nonuniform transport geometry until wider
        ! source and coupled-layer integration has been validated.
        IF (thermal_l1%basal_conduction_flag .AND. .NOT.layer_profiles(1)%analytic_lava)                               &
            CALL fatal_error('Basal conduction requires analytic Biagioli profiles')
        IF (n_layers==2 .AND. thermal_l2%basal_conduction_flag)                                                        &
            CALL fatal_error('Basal conduction is restricted to single-layer lava')

        ! Tabulated nonuniform profiles currently support only 1D single-layer gas flows.
        ! The analytic lava profile has its own restrictions below.
        DO layer=1,this%model_layout%n_layers
            IF (.NOT.has_nonuniform_profiles(layer)) CYCLE
            IF (layer_profiles(layer)%analytic_lava) CYCLE

            IF (n_layers/=1 .OR. comp_cells_x<=1 .OR. comp_cells_y/=1 .OR. .NOT.gas_flag)                              &
                CALL fatal_error('Nonuniform profiles currently require a one-dimensional single-layer gas flow')

        END DO

        ! Validate phase/rheology and bind canonical thermal configuration before
        ! source, state and OpenMP workspace initialization. The thermal pointer
        ! is non-owning; this descriptor never caches another coefficient copy.
        IF (ALLOCATED(this%layer_physics)) DEALLOCATE(this%layer_physics)
        ALLOCATE(this%layer_physics(this%model_layout%n_layers))
        CALL this%layer_physics(1)%initialize(rheology_flag,rheology_l1,thermal_l1, &
            pore_pressure_l1,mass_exchange_l1,source_error)
        IF (LEN_TRIM(source_error)>0) CALL fatal_error(TRIM(source_error))

        IF (this%model_layout%n_layers==2) THEN
            CALL this%layer_physics(2)%initialize(rheology_flag,rheology_l2,thermal_l2, &
                pore_pressure_l2,mass_exchange_l2,source_error)
            IF (LEN_TRIM(source_error)>0) CALL fatal_error(TRIM(source_error))
            CALL initialize_configured_sources(source_registry,source_error, &
                rheology_l1,thermal_l1,pore_pressure_l1,mass_exchange_l1, &
                rheology_l2,thermal_l2,pore_pressure_l2,mass_exchange_l2)
        ELSE
            CALL initialize_configured_sources(source_registry,source_error, &
                rheology_l1,thermal_l1,pore_pressure_l1,mass_exchange_l1)
        END IF
        IF (LEN_TRIM(source_error)>0) CALL fatal_error(TRIM(source_error))

        IF (layer_profiles(1)%analytic_lava) THEN
            ! Restrict the analytic closure to the supported pure-lava physical families.
            IF (n_layers/=1 .OR. n_solid/=0 .OR. n_add_gas/=0 .OR. gas_flag .OR. n_stoch_vars/=0 .OR.                  &
                n_pore_vars/=0 .OR. lateral_source_flag .OR. sea_mass_removal_flag)                                    &
                CALL fatal_error('Analytic Biagioli requires single-layer pure lava')
            groups=source_registry%groups()

            ! Check every selected physical law against the accepted analytic lava closure.
            ! Group placement matters when bottom injection and deposition are combined.
            DO group_index=1,SIZE(groups)
                DO source_index=1,SIZE(groups(group_index)%source_names)
                    SELECT CASE (TRIM(groups(group_index)%source_names(source_index)))
                    CASE ('rheology_lava','thermal_cooling','thermal_basal_conduction')
                        CONTINUE
                    CASE ('bottom_fissural_injection','bottom_circular_injection')
                        IF (groups(group_index)%id/=0)                                                                 &
                            CALL fatal_error('Biagioli bottom injection requires explicit group zero')
                    CASE ('mass_exchange_lava_deposition')
                        IF ((bottom_radial_source_flag .OR. bottom_fissural_source_flag) .AND.                         &
                            groups(group_index)%id==0)                                                                 &
                            CALL fatal_error('Biagioli bottom injection requires a positive explicit deposition group')
                    CASE DEFAULT
                        CALL fatal_error('Analytic Biagioli does not yet support source: '//                           &
                            TRIM(groups(group_index)%source_names(source_index)))
                    END SELECT
                END DO
            END DO
        ELSE IF (has_nonuniform_profiles(1)) THEN
            ! Use the canonical source registry rather than duplicating its
            ! activation rules. Group zero may exist without any physical law.
            groups=source_registry%groups()

            ! Keim defines resistance using horizontal geometric speed. The
            ! slope-enhanced three-dimensional speed would be a different law.
            IF (slope_correction_flag) CALL fatal_error('Keim profiles require SLOPE_CORRECTION_FLAG=F')

            n_drag_groups=0

            ! Require the validated single quadratic Newton resistance group, excluding
            ! all other nonempty groups from the present Keim transport configuration.
            DO group_index=1,SIZE(groups)
                IF (SIZE(groups(group_index)%source_names)==0) CYCLE
                IF (SIZE(groups(group_index)%source_names)/=1 .OR.                                                     &
                    groups(group_index)%rheology_id/=RHEOLOGY_ID_QUADRATIC .OR.                                        &
                    groups(group_index)%scope/=SOURCE_SCOPE_L1)                                                        &
                    CALL fatal_error('Keim profiles currently permit only quadratic basal resistance')
                IF (groups(group_index)%id<=0 .OR. groups(group_index)%method/=SOURCE_METHOD_NEWTON)                   &
                    CALL fatal_error('Keim profiles require quadratic resistance in a positive NEWTON group')
                n_drag_groups=n_drag_groups+1
            END DO

            IF (n_drag_groups/=1) CALL fatal_error('Keim profiles require exactly one quadratic resistance group')

            IF (n_stoch_vars/=0 .OR. n_pore_vars/=0 .OR. lateral_source_flag .OR. sea_mass_removal_flag)               &
                CALL fatal_error('Nonuniform transport excludes stochastic, pore and external mass processes')

        END IF

        ! Allocate persistent state only after all physical and structural checks pass.
        CALL this%state%initialize( this%model_layout )

        ! Each layer owns its reconstruction, face fluxes and CFL scratch.
        ! Allocate the spatial workspaces for the requested structural layer count.
        ALLOCATE(this%spatial_operators(this%model_layout%n_layers))

        DO layer=1,SIZE(this%spatial_operators)
            CALL this%spatial_operators(layer)%initialize(layer)
        END DO

        ! One canonical active-cell/face workset covers the union of L1/L2.
        ! Per-layer HP and flux data remain owned by spatial_operators.
        CALL this%domain%initialize

        CALL this%time_integration%initialize(source_registry)
        ! The Lie executor now owns the operational group metadata.
        CALL source_registry%finalize()

        ALLOCATE(this%stochastic(this%model_layout%n_layers))
        CALL this%stochastic(1)%initialize(stochastic_l1,rheology_l1,layer=1)
        IF (this%model_layout%n_layers==2) &
            CALL this%stochastic(2)%initialize(stochastic_l2,rheology_l2,layer=2)

        WRITE(*,*) 'ALLOCATION OF ARRAYS COMPLETED'

    END SUBROUTINE initialize_simulation

    !> \brief Apply one production timestep after the driver has selected dt.
    !> \details Preserves the fractional-step ordering: source-window averages,
    !>          spatial transport, OU preparation, ordered Lie sources and one clock advance.
    !> The spatial operator may reuse a prepared pre-step residual. The integrator
    !> owns trial-state publication and the optional conservation ledger; advance the
    !> compensated clock only after that transaction returns successfully.
    !> \param[in,out] this Initialized simulation context.
    !> @param[in] observer Optional test hook called after each completed phase.
    !> @param[in] pre_spatial_primitives_ready Optional primitive cache readiness.
    !> @param[in] spatial_residual_ready The pre-step residual is ready for the Lie update.
    SUBROUTINE advance_simulation_timestep(this,observer,pre_spatial_primitives_ready,spatial_residual_ready)

        !> Initialized simulation context.
        CLASS(simulation_context_type), INTENT(INOUT) :: this

        !> Optional test hook called after each completed phase.
        PROCEDURE(timestep_event_observer), OPTIONAL :: observer

        !> Optional primitive cache readiness.
        LOGICAL, INTENT(IN), OPTIONAL :: pre_spatial_primitives_ready

        !> The pre-step residual is ready for the Lie update.
        LOGICAL, INTENT(IN), OPTIONAL :: spatial_residual_ready

        !> Accepted simulation time at the beginning of the step [s].
        REAL(wp) :: step_start

        !> Current accepted integration interval [s].
        REAL(wp) :: step_length

        !> Compensated increment of the simulation clock [s].
        REAL(wp) :: clock_increment

        step_start=this%runtime%t
        step_length=this%runtime%dt

        CALL set_source_time_coefficients(step_start,step_length)
        IF (PRESENT(observer)) CALL observer(TIMESTEP_EVENT_SOURCE_WINDOWS,step_start,step_length)

        ! The stochastic OU stage belongs between spatial transport and
        ! Lie sources, inside the integrator's unpublished trial transaction.
        IF (PRESENT(observer)) THEN
            CALL this%time_integration%advance(this%state,step_start,step_length,                                      &
                this%stochastic,this%domain,this%spatial_operators,                                              &
                pre_spatial_primitives_ready=pre_spatial_primitives_ready,                                      &
                spatial_residual_ready=spatial_residual_ready, &
                stochastic_prepared_hook=notify_stochastic_prepared,                                                   &
                layer_physics=this%layer_physics, &
                pore_caches=[pore_pressure_cache_l1,pore_pressure_cache_l2],                                           &
                budget=this%runtime%conservation_budget)
        ELSE
            CALL this%time_integration%advance(this%state,step_start,step_length,                                      &
                this%stochastic,this%domain,this%spatial_operators,                                              &
                pre_spatial_primitives_ready=pre_spatial_primitives_ready,                                            &
                spatial_residual_ready=spatial_residual_ready, &
                layer_physics=this%layer_physics, &
                pore_caches=[pore_pressure_cache_l1,pore_pressure_cache_l2],                                           &
                budget=this%runtime%conservation_budget)
        END IF
        IF (PRESENT(observer)) CALL observer(TIMESTEP_EVENT_LIE_COMPLETE,step_start,step_length)

        ! Kahan summation keeps the accumulated clock accurate without changing
        ! the physical timestep supplied to any spatial or source operator.
        clock_increment=step_length-this%runtime%time_compensation
        this%runtime%t=step_start+clock_increment
        this%runtime%time_compensation=(this%runtime%t-step_start)-clock_increment
        IF (PRESENT(observer)) CALL observer(TIMESTEP_EVENT_CLOCK_ADVANCED,                                            &
            this%runtime%t,step_length)
    CONTAINS
        !> @brief Notify the observer after stochastic preparation of the Lie candidate.
        !> @details Forward the captured step-start time and length from the host
        !> routine at the actual post-spatial hook, only when an observer is present.
        SUBROUTINE notify_stochastic_prepared()
            ! Report the new phase at its actual point, after spatial.
            CALL observer(TIMESTEP_EVENT_STOCHASTIC_PREPARED,step_start,step_length)
        END SUBROUTINE notify_stochastic_prepared
    END SUBROUTINE advance_simulation_timestep

    !> \brief Release the simulation state, metadata and solver workspaces.
    !> @details Finalize the domain and integrator, release the optional budget and
    !> each layer's spatial workspace, then release the physical state, layout and
    !> stochastic workspaces. Configuration targets are not owned by this context.
    !> The routine requires an initialized simulation with allocated state fields.
    !> \param[in,out] this Simulation-owned state, configuration descriptors and numerical
    !> workspaces.

    SUBROUTINE finalize_simulation(this)

        !> Simulation-owned state, configuration descriptors and numerical workspaces.
        CLASS(simulation_context_type), INTENT(INOUT) :: this

        !> Mobile-layer slot index.
        INTEGER :: layer

        ! Release worksets and integration scratch before the state they operate on.
        CALL this%domain%finalize
        CALL this%time_integration%finalize
        IF (ALLOCATED(this%runtime%conservation_budget)) DEALLOCATE(this%runtime%conservation_budget)

        IF (ALLOCATED(this%spatial_operators)) THEN
            DO layer=1,SIZE(this%spatial_operators)
                CALL this%spatial_operators(layer)%finalize
            END DO

            DEALLOCATE(this%spatial_operators)
        END IF

        CALL this%state%finalize


        IF (ALLOCATED(this%layer_physics)) DEALLOCATE(this%layer_physics)
        CALL this%model_layout%finalize
        ! Each layer has its own stochastic workspace and finalization contract.
        IF (ALLOCATED(this%stochastic)) THEN
            DO layer=1,SIZE(this%stochastic)
                CALL this%stochastic(layer)%finalize
            END DO
            DEALLOCATE(this%stochastic)
        END IF

    END SUBROUTINE finalize_simulation

END MODULE simulation_2d
