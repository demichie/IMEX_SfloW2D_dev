!********************************************************************************
!> \brief Execute the validated physical-source schedule of a Lie timestep.
!> \details This is the runtime counterpart of source_catalog_2d,
!>          source_configuration_2d and source_registry_2d. The executor receives
!>          their validated, ordered group descriptors and applies them to the
!>          post-spatial trial state prepared by time_integration_2d.
!>
!>          Each OpenMP worker visits its assigned active cells, evaluating the
!>          groups in configured order. Explicit rates are assembled through
!>          source_terms_2d, Newton groups use nonlinear_solver_2d, and supported
!>          analytic laws perform their dedicated updates. Pair-wide interlayer
!>          groups update both layer candidates atomically. Conservative and
!>          primitive candidates are checked before acceptance; substrate
!>          transfers are tracked together with the evolving flow state.
!>
!>          The executor owns reusable thread-local physical workspaces and
!>          diagnostic buffers, but not the canonical fluid state or physical
!>          coefficients. Terrain geometry stays frozen during source evaluation;
!>          the integrator publishes the accepted transaction and commits geometry
!>          only after all active cells have succeeded.
!********************************************************************************

MODULE lie_source_executor_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_2d, ONLY : limit_rheology_momentum_reversal
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_cache_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE interlayer_mass_exchange_parameters_2d, ONLY : interlayer_mass_exchange
    USE interlayer_mass_exchange_2d, ONLY : apply_interlayer_lie_group
    USE interlayer_momentum_exchange_2d, ONLY : interlayer_momentum_exchange, &
        apply_interlayer_momentum_exchange_analytic
    USE parameters_2d, ONLY : wp, n_eqns, n_vars, n_solid, n_add_gas, mass_exchange_rates_type, idx_totMassEqn,        &
        idx_solidEqn_first, idx_solidEqn_last, idx_engyEqn, idx_addGasEqn_first
    USE geometry_2d, ONLY : comp_cells_x, comp_cells_y, comp_interfaces_x, comp_interfaces_y
    USE domain_2d, ONLY : domain_type
    USE source_registry_2d, ONLY : source_registry_type, source_group_type, SOURCE_SCOPE_L1, SOURCE_SCOPE_L2,       &
        SOURCE_SCOPE_INTERLAYER
    USE source_catalog_2d, ONLY : SOURCE_ID_GEOMETRY_CURVATURE, SOURCE_ID_EXCHANGE_DEPOSITION,                         &
        SOURCE_ID_EXCHANGE_LAVA_DEPOSITION, SOURCE_ID_EXCHANGE_VAPORIZATION, RHEOLOGY_ID_MUI
    USE state_fields, ONLY : state_type
    USE state_types, ONLY : physical_state_real, physical_state_complex,                                               &
        initialize_physical_state_real, initialize_physical_state_complex
    USE mass_exchange_2d, ONLY : mass_exchange_scratch_type
    USE mass_injection_coefficients_2d, ONLY : injection_material_set_type,prepare_injection_materials
    USE parameters_2d, ONLY : bottom_radial_source_flag,bottom_fissural_source_flag
    USE layer_contacts_2d, ONLY : layer_contacts_type,evaluate_layer_contacts
    USE parameters_2d, ONLY : n_layers

    IMPLICIT NONE

    PRIVATE
    PUBLIC :: execute_lie_source_groups,initialize_lie_source_executor,finalize_lie_source_executor,                   &
        report_lie_source_profile,lie_source_executor_type
    !> @brief Optional cumulative counters for Lie group profiling.
    TYPE :: group_profile_type
        !> Source-group ID, integration method and accumulated profile call count.
        INTEGER :: id=0,method=0,calls=0
        !> Cumulative setup, evaluation and commit time for the source group [s].
        REAL(wp) :: setup=0.0_wp,evaluate=0.0_wp,commit=0.0_wp
        !> Group elapsed and sampled physical compute time [s].
        REAL(wp) :: elapsed=0.0_wp,physical=0.0_wp
        !> Number of cells evaluated for this source group.
        INTEGER :: evaluated_cells=0
    END TYPE group_profile_type
    !> @brief Unpublished local deposit candidate and accepted heat forcing for one timestep.
    TYPE :: deposit_thermal_trial_type
        REAL(wp) :: depth=0.0_wp !< Candidate immobile thickness [m].
        REAL(wp) :: energy=0.0_wp !< Candidate deposit sensible energy [J/m2].
        REAL(wp) :: heat=0.0_wp !< Integrated internal conductive input [J/m2].
        LOGICAL :: staged=.FALSE. !< Mobile sweep prepared this candidate.
    END TYPE deposit_thermal_trial_type

    !> @brief Stable Lie configuration and reusable per-simulation work arrays.
    !> @details Holds the detached validated Lie schedule, method classifications
    !>          and flags for optional bed transactions. Per-worker REAL and COMPLEX
    !>          physical workspaces avoid reallocation and shared mutable scratch in
    !>          OpenMP loops. Cell-indexed failure and diagnostic buffers are allocated
    !>          at initialization; only active worklist cells are advanced each step.
    !>          Optional profiling and detailed failure diagnostics are disabled by default.
    TYPE :: lie_source_executor_type
        !> Validated source groups used by the operational Lie executor.
        TYPE(source_group_type), ALLOCATABLE :: groups(:)
        !> Per-group exchange and dry-cell no-op classifications.
        LOGICAL, ALLOCATABLE :: exchange_group(:),dry_noop_group(:)
        INTEGER, ALLOCATABLE :: non_exchange_mask(:) !< Resolved non-exchange source bits per Lie group.
        !> REAL physical-state scratch owned by each OpenMP worker.
        TYPE(physical_state_real), ALLOCATABLE :: source_physical_scratch(:)
        ! Four reusable cell-local physical records per worker for paired sources.
        !> Paired-layer REAL physical scratch by worker and layer slot.
        TYPE(physical_state_real), ALLOCATABLE :: interlayer_physical_scratch(:,:)
        ! Per-worker complex-step workspace persists across cells and timesteps.
        !> COMPLEX physical workspace for Newton/complex-step evaluations.
        TYPE(physical_state_complex), ALLOCATABLE :: source_complex_scratch(:)
        !> Mass-exchange accumulators owned by each worker.
        TYPE(mass_exchange_scratch_type), ALLOCATABLE :: source_exchange_scratch(:)
        !> Per-worker mass, thermal and bed exchange-rate records.
        TYPE(mass_exchange_rates_type), ALLOCATABLE :: source_transfers(:)
        !> Prepared injection material data shared read-only across workers.
        TYPE(injection_material_set_type) :: injection_materials
        !> Flags for exchange, bed changes and Newton source presence.
        LOGICAL :: has_exchange_group=.FALSE.,has_bed_group=.FALSE.,has_newton_group=.FALSE.
        !> True if every configured source group is inactive in dry cells.
        LOGICAL :: all_groups_dry_noop=.FALSE.
        !> Optional diagnostics, Newton witness and initialization status.
        LOGICAL :: diagnostics_enabled=.FALSE.,newton_witness=.FALSE.,initialized=.FALSE.
        !> True while a rejected source-group candidate is being diagnosed.
        LOGICAL :: reject_active=.FALSE.
        !> Bed-mutating group ID and first rejected group ID.
        INTEGER :: bed_group_id=-1,reject_group=-1
        !> Per-cell failure code, group, detail and Newton iteration counts.
        INTEGER, ALLOCATABLE :: failure_code(:),failure_group(:),failure_detail(:),failure_iterations(:)
        !> Per-cell rejected mass and component diagnostic data.
        REAL(wp), ALLOCATABLE :: failure_mass(:),failure_components(:)
        !> Per-cell reference, rate and rejected conservative candidate records.
        REAL(wp), ALLOCATABLE :: failure_reference(:,:),failure_rate(:,:),failure_candidate(:,:)
        !> Per-cell mixture/solid injection and pre-buoyancy masses.
        REAL(wp), ALLOCATABLE :: injection_mass(:),injection_solids(:),pre_buoyancy_mass(:)
        !> Solid inventories and reduced gravity before buoyancy removal.
        REAL(wp), ALLOCATABLE :: pre_buoyancy_solids(:),buoyancy_reduced_gravity(:)
        !> Newton iteration counts by group and worklist cell.
        INTEGER, ALLOCATABLE :: newton_iterations(:,:)
        !> Proposed cell-local topographic rate [m/s].
        REAL(wp), ALLOCATABLE :: bed_rate_cell(:,:)
        ! Previous step's nonzero bed-rate coordinates: avoid a full-grid reset.
        !> X and y coordinates with nonzero bed rates from the preceding sweep.
        INTEGER, ALLOCATABLE :: bed_dirty_j(:),bed_dirty_k(:)
        !> Number of cells in the prior bed-rate worklist.
        INTEGER :: bed_dirty_count=0
        !> Compact monotone list of global cell indices containing accepted lava deposits.
        INTEGER, ALLOCATABLE :: deposit_cells(:)
        INTEGER :: deposit_count=0 !< Number of accepted entries in deposit_cells.
        !> Unpublished deposit scratch, indexed by global cell; not restart state.
        TYPE(deposit_thermal_trial_type), ALLOCATABLE :: deposit_trial(:)
    CONTAINS
        PROCEDURE :: initialize_deposits => initialize_deposit_workset
    END TYPE lie_source_executor_type
    TYPE(group_profile_type), ALLOCATABLE, SAVE :: group_profile(:)
    LOGICAL, SAVE :: profiling_initialized=.FALSE.,profiling_enabled=.FALSE.
    REAL(wp), SAVE :: profile_cell_sweep=0.0_wp,profile_final_commit=0.0_wp
    ! Optional per-cell timers also characterize the slowest worker on each sweep.
    REAL(wp), SAVE :: profile_thread_cell=0.0_wp,profile_cell_balance_capacity=0.0_wp

CONTAINS

    !> @brief Prepare group metadata and allocate all executor work arrays.
    !> @details Called once after the registry has validated the input schedule.
    !>          Copies the ordered groups, resolves catalogue masks into exchange
    !>          and non-exchange dispatch classes, identifies dry-cell and
    !>          topography-changing groups, and allocates reusable per-worker and
    !>          diagnostic storage. The executor cannot be initialized twice
    !>          without finalization and rejects schedules for inactive layers.
    !> @param[in,out] executor Persistent Lie configuration and work arrays.
    !> @param[in] source_registry Validated ordered physical-source groups.
    SUBROUTINE initialize_lie_source_executor(executor,source_registry)
        USE source_catalog_2d, ONLY : SOURCE_METHOD_ANALYTIC,SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_NEWTON
        USE substrate_parameters_2d, ONLY : substrate
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor
        TYPE(source_registry_type), INTENT(IN) :: source_registry
        INTEGER :: group_index,env_status,parse_status,ncells,source_id
        CHARACTER(LEN=24) :: env_value

        IF (.NOT.source_registry%is_initialized()) CALL fatal_error('D19: uninitialized Lie source registry')
        IF (executor%initialized) CALL fatal_error('Lie source executor already initialized')
        ! Cache the groups and classify their methods once per simulation.
        executor%groups=source_registry%groups()
        ! Reject a group that cannot address an allocated layer state.
        IF (ANY(executor%groups%scope==SOURCE_SCOPE_L2) .AND. n_layers<2) &
            CALL fatal_error('TL07: Lie source group addresses an inactive layer')
        IF (ANY(executor%groups%scope==SOURCE_SCOPE_INTERLAYER) .AND. n_layers/=2) &
            CALL fatal_error('TL07: INTERLAYER groups require two allocated layers')
        ALLOCATE(executor%exchange_group(SIZE(executor%groups)),                                                       &
            executor%dry_noop_group(SIZE(executor%groups)),                                                           &
            executor%non_exchange_mask(SIZE(executor%groups)))
        executor%exchange_group=.FALSE.
        executor%dry_noop_group=.FALSE.
        executor%non_exchange_mask=0
        DO group_index=1,SIZE(executor%groups)
            IF (.NOT.ALLOCATED(executor%groups(group_index)%source_names))                                        &
                CALL fatal_error('D20: Lie source group has no allocated source list')
            IF (SIZE(executor%groups(group_index)%source_names)==0) CYCLE
            SELECT CASE(executor%groups(group_index)%method)
            CASE(SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_ANALYTIC,SOURCE_METHOD_NEWTON)
                CONTINUE
            CASE DEFAULT
                CALL fatal_error('D20: invalid Lie source-group method before OpenMP evaluation')
            END SELECT
            ! The contiguous catalogue range from lava deposition to vaporization is mass exchange.
            executor%exchange_group(group_index)=                                                                      &
                IAND(executor%groups(group_index)%source_mask,                                                        &
                ISHFT(IBITS(NOT(0),0,SOURCE_ID_EXCHANGE_VAPORIZATION-SOURCE_ID_EXCHANGE_LAVA_DEPOSITION+1),           &
                SOURCE_ID_EXCHANGE_LAVA_DEPOSITION-1))/=0
            executor%non_exchange_mask(group_index)=executor%groups(group_index)%source_mask
            IF (executor%exchange_group(group_index)) THEN
                DO source_id=SOURCE_ID_EXCHANGE_LAVA_DEPOSITION,SOURCE_ID_EXCHANGE_VAPORIZATION
                    executor%non_exchange_mask(group_index)=                                                       &
                        IBCLR(executor%non_exchange_mask(group_index),source_id-1)
                END DO
            END IF
            executor%dry_noop_group(group_index)=                                                                     &
                IAND(executor%groups(group_index)%source_mask,                                                        &
                NOT(IOR(IBSET(0,SOURCE_ID_GEOMETRY_CURVATURE-1),                                                       &
                IBSET(0,SOURCE_ID_EXCHANGE_DEPOSITION-1))))==0
            IF (executor%exchange_group(group_index)) THEN
                IF (executor%groups(group_index)%method/=SOURCE_METHOD_EXPLICIT)                                   &
                    CALL fatal_error('D19: mass exchange requires explicit group method')
                executor%has_exchange_group=.TRUE.
                IF (substrate%topo_change_flag) executor%bed_group_id=executor%groups(group_index)%id
            END IF
            IF (executor%groups(group_index)%method==SOURCE_METHOD_NEWTON) executor%has_newton_group=.TRUE.
        END DO
        executor%all_groups_dry_noop=ALL(executor%dry_noop_group .OR.                                   &
            [(SIZE(executor%groups(group_index)%source_names)==0,group_index=1,SIZE(executor%groups))])
        executor%has_bed_group=executor%has_exchange_group .AND. substrate%topo_change_flag
        ! Read diagnostic and D20 test settings only at startup.
        env_value=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_LIE_DIAGNOSTICS',env_value)
        executor%diagnostics_enabled=TRIM(env_value)=='1'
        env_value=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_NEWTON_WITNESS',env_value)
        executor%newton_witness=TRIM(env_value)=='1'
        env_value=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_LIE_TEST_REJECT_AFTER_GROUP',env_value,STATUS=env_status)
        IF (env_status==0 .AND. LEN_TRIM(env_value)>0) THEN
            READ(env_value,*,IOSTAT=parse_status) executor%reject_group
            IF (parse_status/=0 .OR. executor%reject_group<1)                                                       &
                CALL fatal_error('Invalid IMEX_LIE_TEST_REJECT_AFTER_GROUP')
        END IF
        executor%reject_active=ANY(executor%groups%id==executor%reject_group)
        ! Allocate for the maximum worklist size; only enabled diagnostics
        ! receive their detailed per-cell arrays.
        ncells=comp_cells_x*comp_cells_y
        ALLOCATE(executor%failure_code(ncells))
        IF (executor%diagnostics_enabled) THEN
            ALLOCATE(executor%failure_group(ncells),executor%failure_detail(ncells))
            ALLOCATE(executor%failure_iterations(ncells))
            ALLOCATE(executor%failure_mass(ncells),executor%failure_components(ncells))
            ALLOCATE(executor%failure_reference(n_eqns,ncells),executor%failure_rate(n_eqns,ncells))
            ALLOCATE(executor%failure_candidate(n_eqns,ncells))
            ALLOCATE(executor%injection_mass(ncells),executor%injection_solids(ncells))
            ALLOCATE(executor%pre_buoyancy_mass(ncells),executor%pre_buoyancy_solids(ncells))
            ALLOCATE(executor%buoyancy_reduced_gravity(ncells))
        END IF
        IF (executor%newton_witness                                                                                    &
            .AND. executor%has_newton_group) ALLOCATE(executor%newton_iterations(ncells,SIZE(executor%groups)))
        IF (executor%has_bed_group) THEN
            ALLOCATE(executor%bed_rate_cell(comp_cells_x,comp_cells_y))
            ALLOCATE(executor%bed_dirty_j(ncells),executor%bed_dirty_k(ncells))
            executor%bed_rate_cell=0.0_wp
            executor%bed_dirty_count=0
        END IF
        IF (.NOT.profiling_initialized) THEN
            env_value=''
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_PROFILE_LIE',env_value,STATUS=env_status)
            profiling_enabled=env_status==0 .AND. TRIM(env_value)=='1'
            profiling_initialized=.TRUE.
            IF (profiling_enabled) THEN
                ALLOCATE(group_profile(SIZE(executor%groups)))
                DO group_index=1,SIZE(executor%groups)
                    group_profile(group_index)%id=executor%groups(group_index)%id
                    group_profile(group_index)%method=executor%groups(group_index)%method
                END DO
            END IF
        END IF
        executor%initialized=.TRUE.
    END SUBROUTINE initialize_lie_source_executor

    !> @brief Release cached groups, work arrays and diagnostic storage.
    !> @param[in,out] executor Lie executor to reset.
    SUBROUTINE finalize_lie_source_executor(executor)
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor
        IF (ALLOCATED(executor%groups)) DEALLOCATE(executor%groups)
        IF (ALLOCATED(executor%exchange_group)) DEALLOCATE(executor%exchange_group)
        IF (ALLOCATED(executor%dry_noop_group)) DEALLOCATE(executor%dry_noop_group)
        IF (ALLOCATED(executor%non_exchange_mask)) DEALLOCATE(executor%non_exchange_mask)
        IF (ALLOCATED(executor%source_physical_scratch)) DEALLOCATE(executor%source_physical_scratch)
        IF (ALLOCATED(executor%interlayer_physical_scratch)) DEALLOCATE(executor%interlayer_physical_scratch)
        IF (ALLOCATED(executor%source_complex_scratch)) DEALLOCATE(executor%source_complex_scratch)
        IF (ALLOCATED(executor%source_exchange_scratch)) DEALLOCATE(executor%source_exchange_scratch)
        IF (ALLOCATED(executor%source_transfers)) DEALLOCATE(executor%source_transfers)
        IF (ALLOCATED(executor%failure_code)) DEALLOCATE(executor%failure_code)
        IF (ALLOCATED(executor%failure_group)) DEALLOCATE(executor%failure_group)
        IF (ALLOCATED(executor%failure_detail)) DEALLOCATE(executor%failure_detail)
        IF (ALLOCATED(executor%failure_iterations)) DEALLOCATE(executor%failure_iterations)
        IF (ALLOCATED(executor%failure_mass)) DEALLOCATE(executor%failure_mass)
        IF (ALLOCATED(executor%failure_components)) DEALLOCATE(executor%failure_components)
        IF (ALLOCATED(executor%failure_reference)) DEALLOCATE(executor%failure_reference)
        IF (ALLOCATED(executor%failure_rate)) DEALLOCATE(executor%failure_rate)
        IF (ALLOCATED(executor%failure_candidate)) DEALLOCATE(executor%failure_candidate)
        IF (ALLOCATED(executor%injection_mass)) DEALLOCATE(executor%injection_mass)
        IF (ALLOCATED(executor%injection_solids)) DEALLOCATE(executor%injection_solids)
        IF (ALLOCATED(executor%pre_buoyancy_mass)) DEALLOCATE(executor%pre_buoyancy_mass)
        IF (ALLOCATED(executor%pre_buoyancy_solids)) DEALLOCATE(executor%pre_buoyancy_solids)
        IF (ALLOCATED(executor%buoyancy_reduced_gravity)) DEALLOCATE(executor%buoyancy_reduced_gravity)
        IF (ALLOCATED(executor%newton_iterations)) DEALLOCATE(executor%newton_iterations)
        IF (ALLOCATED(executor%bed_rate_cell)) DEALLOCATE(executor%bed_rate_cell)
        IF (ALLOCATED(executor%bed_dirty_j)) DEALLOCATE(executor%bed_dirty_j)
        IF (ALLOCATED(executor%bed_dirty_k)) DEALLOCATE(executor%bed_dirty_k)
        executor%bed_dirty_count=0
        executor%has_exchange_group=.FALSE.
        executor%has_bed_group=.FALSE.
        executor%has_newton_group=.FALSE.
        executor%all_groups_dry_noop=.FALSE.
        executor%diagnostics_enabled=.FALSE.
        executor%newton_witness=.FALSE.
        executor%reject_active=.FALSE.
        executor%reject_group=-1
        executor%bed_group_id=-1
        executor%initialized=.FALSE.
        IF (ALLOCATED(executor%deposit_cells)) DEALLOCATE(executor%deposit_cells,executor%deposit_trial)
        executor%deposit_count=0
    END SUBROUTINE finalize_lie_source_executor

    !> @brief Rebuild the deposit workset once from the canonical initial or restarted inventory.
    !> @param[in,out] this Lie executor owning only the derived index list and trial scratch.
    !> @param[in] state Canonical initialized substrate inventory.
    SUBROUTINE initialize_deposit_workset(this,state)
        USE state_fields, ONLY : finite_real_value
        CLASS(lie_source_executor_type), INTENT(INOUT) :: this
        CLASS(state_type), INTENT(IN) :: state
        INTEGER :: cell,j,k,ncells
        REAL(wp) :: depth,energy

        IF (ALLOCATED(this%deposit_cells)) DEALLOCATE(this%deposit_cells,this%deposit_trial)
        ncells=comp_cells_x*comp_cells_y
        ALLOCATE(this%deposit_cells(ncells),this%deposit_trial(ncells))
        this%deposit_count=0

        DO cell=1,ncells
            j=MOD(cell-1,comp_cells_x)+1
            k=(cell-1)/comp_cells_x+1
            depth=state%deposit_tot(j,k)
            energy=state%deposit_thermal_energy(j,k)
            IF (.NOT.finite_real_value(depth) .OR. .NOT.finite_real_value(energy))                                     &
                CALL fatal_error('Nonfinite initial lava deposit inventory')
            IF (depth<0.0_wp .OR. energy<0.0_wp) CALL fatal_error('Negative initial lava deposit inventory')
            IF ((depth>0.0_wp) .NEQV. (energy>0.0_wp)) CALL fatal_error('Inconsistent initial lava deposit inventory')
            IF (depth==0.0_wp) CYCLE
            this%deposit_count=this%deposit_count+1
            this%deposit_cells(this%deposit_count)=cell
        END DO

    END SUBROUTINE initialize_deposit_workset

    !> @brief Apply ordered physical-source groups to the trial state.
    !> @details The caller supplies post-spatial conservative/primitive candidates,
    !>          pre-spatial snapshots and immutable per-layer physics configurations.
    !>          Each OpenMP iteration owns one active cell and processes all Lie
    !>          groups sequentially, using worker-local scratch rather than global
    !>          physical-state temporaries. Group zero evaluates its source rates
    !>          on the pre-spatial snapshot but applies them to the post-spatial
    !>          candidate. Other groups advance the current candidate in order.
    !>
    !>          Explicit sources share inventory and admissibility limiters;
    !>          Newton groups solve their validated equation subset, and analytic
    !>          groups apply their supported closed-form updates. Interlayer groups
    !>          validate and update L1/L2 as a paired transaction. Each accepted
    !>          group refreshes the candidate primitive state as required.
    !>          Substrate changes are staged while geometry remains frozen.
    !>          On failure the caller receives an error and does not publish the
    !>          timestep; time_integration_2d commits only after overall success.
    !> @param[in,out] executor Configured Lie groups and reusable work arrays.
    !> @param[in,out] state Owns substrate inventories and aggregate fields.
    !> @param[in,out] q Conservative candidates (component,layer,x-cell,y-cell).
    !> @param[in,out] qp Primitive candidates (component,layer,x-cell,y-cell).
    !> @param[in] time_step Positive Lie substep duration [s].
    !> @param[in] domain Active cell list and per-cell coordinate lookup.
    !> @param[in] stochastic_values Optional stochastic cell samples.
    !> @param[in] step_start_time Optional beginning time for time-dependent sources [s].
    !> @param[in] q_original Pre-spatial conservative snapshot (read-only).
    !> @param[in] qp_original Pre-spatial primitive snapshot (read-only).
    !> @param[out] step_failed True when candidate group state is rejected.
    !> @param[out] failure_message Optional diagnostic describing rejected group.
    !> @param[in] thermal Immutable thermal configurations indexed by layer.
    !> @param[in] rheology Immutable rheology configurations indexed by layer.
    !> @param[in] pore_pressure Immutable Darcy configurations indexed by layer.
    !> @param[in] pore_cache Derived Pascal coefficients indexed by layer.
    !> @param[in] mass_config Immutable mass-exchange closures indexed by layer.
    !> @param[in] transport_stochastic Layer-specific stochastic transport switches.
    !> @param[in] pore_enabled Layer-specific pore pressure switches.
    !> @param[in] stochastic_enabled Layer-specific stochastic rheology switches.
    !> @param[in] stochastic_values_l2 Optional independent upper-layer effective OU field.
    SUBROUTINE execute_lie_source_groups(executor,state,q,qp,time_step,domain,stochastic_values,                       &
        step_start_time,q_original,qp_original,step_failed,failure_message,thermal,rheology,pore_pressure,pore_cache, &
        mass_config,transport_stochastic,pore_enabled,stochastic_enabled,stochastic_values_l2)
        USE geometry_2d, ONLY : B_prime_x_geom, B_prime_y_geom, B_second_xx_geom, B_second_xy_geom,                    &
            B_second_yy_geom, grav_coeff, apply_local_bed_rate, B_vertex,        &
            B_zone, cell_source_fractions, cell_fissure_fractions, cell_arc_perim, cell_arc_n_x, cell_arc_n_y, dx,     &
            dy
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction, eval_source_analytic,source_cell_context_type
        USE state_physical, ONLY : evaluate_density_from_qp
        USE source_catalog_2d, ONLY : SOURCE_METHOD_ANALYTIC,SOURCE_METHOD_EXPLICIT, SOURCE_METHOD_NEWTON
        USE source_catalog_2d, ONLY : SOURCE_ID_THERMAL_BASAL_CONDUCTION,SOURCE_ID_THERMAL_COOLING
        USE nonlinear_solver_2d, ONLY : solve_backward_euler_group
        USE state_conversions, ONLY : conservative_to_primitive
        USE profile_configuration_2d, ONLY : layer_profiles
        USE state_fields, ONLY : initialize_dry_physical_cell,physical_cell_state_finite,finite_real_value
        USE state_composition, ONLY : conservative_mass_admissible
        USE parameters_2d, ONLY : sea_mass_removal_flag,idx_h,idx_T
        USE constitutive_parameters_2d, ONLY : rho_l,sp_heat_l,T_ambient
        USE thermal_laws_2d, ONLY : eval_lava_thermal_rate
        USE thermal_basal_conduction_2d, ONLY : advance_deposit_thermal_energy
        USE parameters_2d, ONLY : idx_uEqn,idx_vEqn
        USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
        USE substrate_parameters_2d, ONLY : substrate
        !$ USE omp_lib, ONLY : omp_get_max_threads,omp_get_thread_num
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor
        CLASS(state_type), INTENT(INOUT) :: state
        TYPE(source_cell_context_type) :: cell_context
        TYPE(thermal_config_type), INTENT(IN) :: thermal(:)
        TYPE(rheology_config_type), INTENT(IN) :: rheology(:)
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure(:)
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache(:)
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config(:)
        LOGICAL, INTENT(IN) :: transport_stochastic(:),pore_enabled(:),stochastic_enabled(:)
        REAL(wp), INTENT(INOUT) :: q(n_vars,n_layers,comp_cells_x,comp_cells_y)
        REAL(wp), INTENT(INOUT) :: qp(n_vars,n_layers,comp_cells_x,comp_cells_y)
        REAL(wp), INTENT(IN) :: time_step
        CLASS(domain_type), INTENT(IN) :: domain
        REAL(wp), INTENT(IN), OPTIONAL :: stochastic_values(:,:),stochastic_values_l2(:,:)
        REAL(wp), INTENT(IN), OPTIONAL :: step_start_time
        REAL(wp), INTENT(IN) :: q_original(n_vars,n_layers,comp_cells_x,comp_cells_y)
        REAL(wp), INTENT(IN) :: qp_original(n_vars,n_layers,comp_cells_x,comp_cells_y)
        LOGICAL, INTENT(OUT) :: step_failed
        CHARACTER(LEN=*), INTENT(OUT), OPTIONAL :: failure_message
        REAL(wp) :: qpentry(n_vars),q_candidate(n_vars),qp_candidate(n_vars)
        REAL(wp) :: q_local(n_vars),qp_local(n_vars)
        REAL(wp) :: q_layers(n_vars,n_layers),qp_layers(n_vars,n_layers)
        REAL(wp) :: darcy_l2_q(n_vars),darcy_l2_qp(n_vars)
        TYPE(layer_contacts_type) :: contacts
        LOGICAL :: contacts_valid
        REAL(wp) :: deposit_local(n_solid),erosion_local(n_solid),erodible_local(n_solid),lava_local
        REAL(wp) :: deposit_candidate(n_solid),erosion_candidate(n_solid)
        REAL(wp) :: erodible_candidate(n_solid),lava_candidate
        REAL(wp) :: lava_energy_local,lava_energy_candidate
        REAL(wp) :: lava_depth_increment,lava_energy_increment
        REAL(wp) :: basal_energy,deposit_heat,deposit_temperature,deposit_h,deposit_e,ground_loss
        INTEGER :: global_cell,deposit_index,trial_deposit_count,deposit_failure
        INTEGER :: deposit_status,deposit_failure_stage
        ! Failure-only witness: mobile depth, deposit depth, entry heat, accepted internal heat,
        ! returned energy and integrated ground loss of the first rejected deposit cell.
        REAL(wp) :: deposit_witness(6),deposit_profile_rate
        LOGICAL :: analytic_lava
        REAL(wp) :: total_rate(n_eqns)
        REAL(wp) :: analytic_rate(n_eqns),analytic_input(n_vars),source_time,noise
        LOGICAL :: cell_has_exchange,ok,failed,bed_accepted,conversion_ok,cell_updated,darcy_pair
        INTEGER :: group_index,cell,j,k,status,iterations,linear_info,first_failure,layer
        INTEGER :: changed_jmin,changed_jmax,changed_kmin,changed_kmax
        INTEGER :: cell_error,cell_detail,cell_iterations,cell_group
        ! Retain only the earliest invalid substrate candidate across OpenMP workers.
        ! Species columns: deposit, erosion, erodible; rates: deposition, erosion.
        INTEGER :: substrate_witness_cell,substrate_witness_group
        REAL(wp) :: substrate_witness_before(n_solid,3),substrate_witness_after(n_solid,3)
        REAL(wp) :: substrate_witness_rates(n_solid,2),substrate_witness_lava(3)
        REAL(wp) :: cell_mass,cell_components
        ! Capture the exact entry state of the first rejected Newton group.
        INTEGER :: newton_failure_cell,newton_failure_group,newton_failure_layer
        INTEGER :: newton_failure_info,newton_failure_iterations
        LOGICAL :: newton_failure_search
        CHARACTER(96) :: newton_reason,newton_failure_reason
        REAL(wp) :: newton_failure_q(n_vars),newton_failure_qp(n_vars)
        TYPE(source_cell_context_type) :: newton_failure_context
        REAL(wp) :: red_grav,rho_mix
        LOGICAL :: remove_buoyant
        ! Profiling counters are thread-owned: no atomics inside the cell loop.
        REAL(wp), ALLOCATABLE :: thread_group(:,:),thread_physics(:,:),thread_cell(:)
        INTEGER, ALLOCATABLE :: thread_evaluations(:,:)
        INTEGER :: nthreads,tid
        INTEGER(KIND=8) :: cell_tick,group_tick,physical_tick,profile_tock,physical_tick_rate

        CHARACTER(LEN=96) :: context
        CHARACTER(LEN=256) :: failure_reason
        INTEGER :: tick,tock,clock_rate

        IF (.NOT.executor%initialized) CALL fatal_error('Lie source executor not initialized')
        ! Reset only per-step results and accumulators; never rebuild metadata.
        step_failed=.FALSE.
        failure_reason=''
        IF (PRESENT(failure_message)) failure_message=''
        source_time=0.0_wp
        IF (PRESENT(step_start_time)) source_time=step_start_time
        IF (time_step<=0.0_wp) CALL fatal_error('D19: nonpositive time interval')
        analytic_lava=layer_profiles(1)%analytic_lava
        trial_deposit_count=0

        IF (analytic_lava) THEN
            IF (.NOT.ALLOCATED(executor%deposit_cells)) CALL executor%initialize_deposits(state)
            trial_deposit_count=executor%deposit_count
            ! Existing deposit-only cells may not enter the mobile sweep.
            DO deposit_index=1,executor%deposit_count
                global_cell=executor%deposit_cells(deposit_index)
                executor%deposit_trial(global_cell)%staged=.FALSE.
            END DO
        END IF
        ! Validate Darcy inhibition against the configuration of the group's
        ! actual layer; no global L1 physics may be used for an L2 group.
        DO group_index=1,SIZE(executor%groups)
            IF (.NOT.ANY(executor%groups(group_index)%source_names=='pore_pressure_dissipation') .AND. &
                .NOT.ANY(executor%groups(group_index)%source_names=='pore_pressure_darcy')) CYCLE
            SELECT CASE(executor%groups(group_index)%scope)
            CASE(SOURCE_SCOPE_L1)
                layer=1
            CASE(SOURCE_SCOPE_L2)
                layer=2
            CASE DEFAULT
                CALL fatal_error('Darcy source requires a layer-specific Lie scope')
            END SELECT
            IF (layer>SIZE(pore_pressure)) CALL fatal_error('Missing Darcy configuration for Lie layer')
            IF (TRIM(ADJUSTL(pore_pressure(layer)%f_inhibit_mode))=='STATIC' .OR. &
                TRIM(ADJUSTL(pore_pressure(layer)%f_inhibit_mode))=='DYNAMIC') THEN
                IF (pore_pressure(layer)%N_inh<0) CALL fatal_error('D20: negative Darcy inhibition order')
            END IF
        END DO
        IF (profiling_enabled) THEN
            CALL SYSTEM_CLOCK(tick,clock_rate)
            DO group_index=1,SIZE(executor%groups)
                IF (SIZE(executor%groups(group_index)%source_names)==0) CYCLE
                group_profile(group_index)%calls=group_profile(group_index)%calls+1
            END DO
        END IF
        IF (executor%has_bed_group) THEN
            ! Only last step's nonzero rates can be stale; other cells remain zero.
            !$OMP PARALLEL DO PRIVATE(j,k)
            DO cell=1,executor%bed_dirty_count
                j=executor%bed_dirty_j(cell); k=executor%bed_dirty_k(cell)
                executor%bed_rate_cell(j,k)=0.0_wp
            END DO
            !$OMP END PARALLEL DO
            executor%bed_dirty_count=0
        END IF
        IF (executor%diagnostics_enabled) THEN
            executor%injection_mass(1:domain%solve_cells)=0.0_wp
            executor%injection_solids(1:domain%solve_cells)=0.0_wp
            executor%pre_buoyancy_mass(1:domain%solve_cells)=0.0_wp
            executor%pre_buoyancy_solids(1:domain%solve_cells)=0.0_wp
            executor%buoyancy_reduced_gravity(1:domain%solve_cells)=0.0_wp
        END IF
        IF (ALLOCATED(executor%newton_iterations)) executor%newton_iterations(1:domain%solve_cells,:)=0
        IF (profiling_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            IF (SIZE(group_profile)>0)                                                                                 &
                group_profile(1)%setup=group_profile(1)%setup+REAL(tock-tick,wp)/REAL(clock_rate,wp)
            tick=tock
        END IF
        ! Source composition, temperature and material properties are shared
        ! across cells. Refresh once before entering the parallel sweep to
        ! reflect any changes to run-time source material configuration.
        CALL prepare_injection_materials(executor%injection_materials)
        ! Allocate one reusable physical-state record per available worker.
        nthreads=1
        !$ nthreads=omp_get_max_threads()
        IF (ALLOCATED(executor%source_physical_scratch)) THEN
            IF (SIZE(executor%source_physical_scratch)<nthreads)                                                       &
                DEALLOCATE(executor%source_physical_scratch)
        END IF
        IF (.NOT.ALLOCATED(executor%source_physical_scratch))                                                         &
            ALLOCATE(executor%source_physical_scratch(nthreads))
        IF (executor%has_newton_group) THEN
            IF (ALLOCATED(executor%source_complex_scratch)) THEN
                IF (SIZE(executor%source_complex_scratch)<nthreads)                                                   &
                    DEALLOCATE(executor%source_complex_scratch)
            END IF
            IF (.NOT.ALLOCATED(executor%source_complex_scratch))                                                       &
                ALLOCATE(executor%source_complex_scratch(nthreads))
        END IF
        ! Set up composition storage once per OpenMP worker, outside the hot loops.
        DO tid=1,nthreads
            IF (.NOT.executor%source_physical_scratch(tid)%layout_valid) &
                CALL initialize_physical_state_real(executor%source_physical_scratch(tid))
            IF (executor%has_newton_group) THEN
                IF (.NOT.executor%source_complex_scratch(tid)%layout_valid) &
                    CALL initialize_physical_state_complex(executor%source_complex_scratch(tid))
            END IF
        END DO
        IF (n_layers==2 .AND. ANY(executor%groups%scope==SOURCE_SCOPE_INTERLAYER)) THEN
            IF (ALLOCATED(executor%interlayer_physical_scratch)) THEN
                IF (SIZE(executor%interlayer_physical_scratch,2)<nthreads) &
                    DEALLOCATE(executor%interlayer_physical_scratch)
            END IF
            IF (.NOT.ALLOCATED(executor%interlayer_physical_scratch)) &
                ALLOCATE(executor%interlayer_physical_scratch(4,nthreads))
            DO tid=1,nthreads
                DO layer=1,4
                    IF (.NOT.executor%interlayer_physical_scratch(layer,tid)%layout_valid) &
                        CALL initialize_physical_state_real(executor%interlayer_physical_scratch(layer,tid))
                END DO
            END DO
        END IF
        IF (ALLOCATED(executor%source_exchange_scratch)) THEN
            IF (SIZE(executor%source_exchange_scratch)<nthreads) DEALLOCATE(executor%source_exchange_scratch)
        END IF
        IF (.NOT.ALLOCATED(executor%source_exchange_scratch))                                                         &
            ALLOCATE(executor%source_exchange_scratch(nthreads))
        IF (ALLOCATED(executor%source_transfers)) THEN
            IF (SIZE(executor%source_transfers)<nthreads) DEALLOCATE(executor%source_transfers)
        END IF
        IF (.NOT.ALLOCATED(executor%source_transfers)) ALLOCATE(executor%source_transfers(nthreads))
        IF (profiling_enabled) THEN
            ALLOCATE(thread_group(SIZE(executor%groups),nthreads))
            ALLOCATE(thread_physics(SIZE(executor%groups),nthreads))
            ALLOCATE(thread_evaluations(SIZE(executor%groups),nthreads))
            ALLOCATE(thread_cell(nthreads))
            thread_group=0.0_wp
            thread_physics=0.0_wp
            thread_evaluations=0
            thread_cell=0.0_wp
        END IF
        ! Independent cells share a fixed geometry. Reduce the first failed
        ! worklist index without a separate serial scan.
        first_failure=HUGE(0)
        substrate_witness_cell=HUGE(0)
        substrate_witness_group=-1
        newton_failure_cell=HUGE(0)
        !$OMP PARALLEL DEFAULT(SHARED)                                                                              &
        !$OMP& PRIVATE(cell,j,k,group_index,qpentry,q_candidate,qp_candidate,                                          &
        !$OMP& q_local,qp_local,q_layers,qp_layers,darcy_l2_q,darcy_l2_qp,darcy_pair, &
        !$OMP& layer,contacts,contacts_valid,                                    &
        !$OMP& deposit_local,erosion_local,erodible_local,lava_local,lava_energy_local,                            &
        !$OMP& deposit_candidate,erosion_candidate,erodible_candidate,lava_candidate,lava_energy_candidate, &
        !$OMP& total_rate,global_cell,basal_energy,deposit_heat,deposit_temperature,lava_depth_increment,              &
        !$OMP& lava_energy_increment,                                                                                  &
        !$OMP& analytic_rate,analytic_input,noise,cell_context,                                           &
        !$OMP& cell_has_exchange,ok,failed,conversion_ok,status,iterations,linear_info,context,newton_reason,          &
        !$OMP& cell_error,cell_updated,cell_detail,cell_iterations,cell_group,cell_mass,cell_components,              &
        !$OMP& red_grav,rho_mix,remove_buoyant,tid, &
        !$OMP& cell_tick,group_tick,                                                                                 &
        !$OMP& physical_tick,profile_tock,physical_tick_rate)                                   &
        !$OMP& REDUCTION(MIN:first_failure)
        tid=1
        !$ tid=omp_get_thread_num()+1
        ! Wet and dry cells have very different costs, clustered along the
        ! spatially ordered worklist. Small dynamic chunks balance that work
        ! without changing the source order or ownership of any cell.
        !$OMP DO SCHEDULE(DYNAMIC,16)
        cell_loop: DO cell=1,domain%solve_cells
            IF (profiling_enabled) CALL SYSTEM_CLOCK(cell_tick,physical_tick_rate)
            cell_error=0
            IF (executor%diagnostics_enabled) THEN
                cell_detail=0
                cell_iterations=0
                cell_group=0
                cell_mass=0.0_wp
                cell_components=0.0_wp
            END IF
            ! Load the candidate state and optional substrate inventories.
            j=domain%j_cent(cell)
            k=domain%k_cent(cell)
            global_cell=j+(k-1)*comp_cells_x
            deposit_heat=0.0_wp
            IF (analytic_lava) executor%deposit_trial(global_cell)%staged=.FALSE.
            ! Group zero uses the pre-spatial snapshot: never evaluate it over absorbing cells.
            IF (sea_mass_removal_flag .AND. B_zone(j,k)==1) CYCLE cell_loop
            ! No configured group can create mass in a dry cell in this case.
            IF (executor%all_groups_dry_noop) THEN
                IF (ALL(q(idx_totMassEqn,:,j,k)<=0.0_wp) .AND. &
                    ALL(q_original(idx_totMassEqn,:,j,k)<=0.0_wp)) CYCLE cell_loop
            END IF
            q_layers=q(:,:,j,k)
            qp_layers=qp(:,:,j,k)
            IF (executor%has_exchange_group) THEN
                deposit_local=state%deposit(j,k,1:n_solid)
                erosion_local=state%erosion(j,k,1:n_solid)
                erodible_local=state%erodible(1:n_solid,j,k)
                lava_local=state%deposit_tot(j,k)
                lava_energy_local=state%deposit_thermal_energy(j,k)
            END IF
            ! Thermal contact also exists when no mass-exchange group is scheduled.
            IF (layer_profiles(1)%analytic_lava .AND. .NOT.executor%has_exchange_group) THEN
                lava_local=state%deposit_tot(j,k)
                lava_energy_local=state%deposit_thermal_energy(j,k)
            END IF
            ! OpenMP PRIVATE scratch must be initialized for every cell,
            ! including configurations without an analytic thermal contact.
            cell_context=source_cell_context_type()
            IF (analytic_lava .AND. (bottom_radial_source_flag .OR. bottom_fissural_source_flag)) THEN
                cell_context%source_cell=cell_source_fractions(j,k)>0.0_wp
            END IF

            ! Capture cell-local geometry and stochastic forcing for all groups.
            cell_context%Bprime_x=B_prime_x_geom(j,k)
            cell_context%Bprime_y=B_prime_y_geom(j,k)
            cell_context%Bsecond_xx=B_second_xx_geom(j,k)
            cell_context%Bsecond_xy=B_second_xy_geom(j,k)
            cell_context%Bsecond_yy=B_second_yy_geom(j,k)
            cell_context%grav_coeff=grav_coeff(j,k)
            ! The Lie groups select the OU field for their own layer.

            ! The Lie groups run in order within each OpenMP cell iteration.
            group_loop: DO group_index=1,SIZE(executor%groups)
                IF (SIZE(executor%groups(group_index)%source_names)==0) CYCLE group_loop
                layer=executor%groups(group_index)%scope
                ! Each layer uses its own OU field. In particular L2 must
                ! never inherit the effective friction noise of L1.
                noise=0.0_wp
                IF (layer==SOURCE_SCOPE_L1) THEN
                    IF (PRESENT(stochastic_values)) noise=stochastic_values(j,k)
                ELSEIF (layer==SOURCE_SCOPE_L2) THEN
                    IF (PRESENT(stochastic_values_l2)) noise=stochastic_values_l2(j,k)
                END IF
                cell_context%Zij=noise
                IF (layer==SOURCE_SCOPE_INTERLAYER) THEN
                    ! The same cell-local Lie order applies to both paired laws.
                    ! Each update commits both recipients only after validation.
                    IF (ANY(executor%groups(group_index)%source_names=='interlayer_mass_exchange')) THEN
                        IF (executor%groups(group_index)%method/=SOURCE_METHOD_EXPLICIT) THEN
                            cell_error=17
                            EXIT group_loop
                        END IF
                        CALL apply_interlayer_lie_group(interlayer_mass_exchange,rheology(2),mass_config(2), &
                            qp_original(:,1:2,j,k),executor%groups(group_index)%id==0,time_step, &
                            q_layers(:,1:2),qp_layers(:,1:2), &
                            executor%interlayer_physical_scratch(:,tid),cell_error)
                    ELSEIF (ANY(executor%groups(group_index)%source_names=='interlayer_drag')) THEN
                        IF (executor%groups(group_index)%method/=SOURCE_METHOD_ANALYTIC .OR. &
                            executor%groups(group_index)%id==0) THEN
                            cell_error=17
                            EXIT group_loop
                        END IF
                        CALL apply_interlayer_momentum_exchange_analytic(interlayer_momentum_exchange,time_step, &
                            q_layers(:,1:2),qp_layers(:,1:2),ok)
                        IF (.NOT.ok) cell_error=22
                    ELSE
                        cell_error=17
                    END IF
                    IF (cell_error/=0) EXIT group_loop
                    IF (profiling_enabled) thread_evaluations(group_index,tid)= &
                        thread_evaluations(group_index,tid)+1
                    CYCLE group_loop
                END IF
                CALL evaluate_layer_contacts(qp_layers(idx_h,:),contacts,contacts_valid)
                IF (.NOT.contacts_valid) THEN
                    cell_error=16
                    EXIT group_loop
                END IF
                q_local=q_layers(:,layer)
                qp_local=qp_layers(:,layer)
                IF (layer_profiles(layer)%analytic_lava) THEN
                    cell_context%terrain_exposed=n_layers==1 .OR. contacts%terrain_exposed(layer)
                    cell_context%atmosphere_exposed=n_layers==1 .OR. contacts%atmosphere_exposed(layer)
                    cell_context%deposit_depth=lava_local
                    cell_context%deposit_temperature=0.0_wp
                    IF (.NOT.finite_real_value(lava_local) .OR. .NOT.finite_real_value(lava_energy_local) .OR.         &
                        lava_local<0.0_wp .OR. lava_energy_local<0.0_wp) THEN
                        cell_error=3
                        EXIT group_loop
                    END IF

                    IF (lava_local>0.0_wp) THEN
                        cell_context%deposit_temperature=lava_energy_local/(rho_l*sp_heat_l*lava_local)
                    ELSE IF (lava_energy_local/=0.0_wp) THEN
                        cell_error=3
                        EXIT group_loop
                    END IF
                END IF
                ! The buoyancy sink precedes admissibility checks in the next
                ! source transaction. Evaluate only accepted local states:
                ! never interpret an inadmissible conservative candidate as
                ! a physical mixture. Group zero must still be able to inject
                ! into initially dry/ambient cells.
                IF (executor%groups(group_index)%id/=0 .AND. q_local(idx_totMassEqn)>0.0_wp) THEN
                    CALL evaluate_density_from_qp(qp_local,rho_mix,red_grav,conversion_ok,remove_buoyant)
                    IF (.NOT.conversion_ok) THEN
                        cell_error=15
                        EXIT group_loop
                    END IF
                    IF (remove_buoyant) THEN
                        IF (executor%diagnostics_enabled .AND. cell_arc_perim(j,k)>0.0_wp) THEN
                            executor%pre_buoyancy_mass(cell)=q_local(idx_totMassEqn)
                            executor%pre_buoyancy_solids(cell)=SUM(q_local(idx_solidEqn_first:idx_solidEqn_last))
                            executor%buoyancy_reduced_gravity(cell)=red_grav
                        END IF
                        q_local=0.0_wp
                        CALL initialize_dry_physical_cell(qp_local)
                        q_layers(:,layer)=q_local
                        qp_layers(:,layer)=qp_local
                        IF (n_layers==1) EXIT group_loop
                        CYCLE group_loop
                    END IF
                END IF
                ! Group zero reads the pre-spatial primitive state; subsequent
                ! groups read the previous group's accepted local state.
                IF (executor%groups(group_index)%id==0) THEN
                    qpentry=qp_original(:,layer,j,k)
                ELSE
                    qpentry=qp_local
                END IF
                ! Curvature and deposition cannot create flow in a dry input cell.
                ! Do not skip groups containing injection or other dry-cell sources.
                IF (executor%dry_noop_group(group_index)) THEN
                    IF (qpentry(idx_h)<=0.0_wp) CYCLE group_loop
                END IF
                IF (profiling_enabled) THEN
                    CALL SYSTEM_CLOCK(group_tick)
                    thread_evaluations(group_index,tid)=thread_evaluations(group_index,tid)+1
                END IF

                context='Lie source group'
                IF (executor%exchange_group(group_index)) THEN
                    IF (ANY(erodible_local<0.0_wp) .OR. ANY(deposit_local<0.0_wp) .OR.                             &
                        ANY(erosion_local<0.0_wp) .OR. lava_local<0.0_wp .OR. lava_energy_local<0.0_wp) THEN
                        cell_error=3
                        EXIT group_loop
                    END IF
                END IF

                darcy_pair=.FALSE.
                SELECT CASE(executor%groups(group_index)%method)
                CASE(SOURCE_METHOD_EXPLICIT)
                    ! The current recipient provides strict conservation bounds.
                    ! The pre-spatial inventory separately caps withdrawals by
                    ! mass present before any source group (existing Lie ordering).
                    ! Newly injected solids cannot settle within the same step.
                    q_candidate=q_local
                    IF (profiling_enabled) CALL SYSTEM_CLOCK(physical_tick)
                    CALL assemble_lie_explicit_transaction(qpentry, q_local(1:n_eqns), time_step, source_time,     &
                        executor%groups(group_index), erodible_local, total_rate,                                      &
                        executor%source_transfers(tid),cell_has_exchange,ok,                                          &
                        noise, B_zone(j,k), cell_context, cell_source_fractions(j,k),                              &
                        cell_fissure_fractions(j,k,:),cell_arc_perim(j,k),cell_arc_n_x(j,k),                         &
                        cell_arc_n_y(j,k),dx*dy,                                                                     &
                        executor%non_exchange_mask(group_index),executor%exchange_group(group_index),                &
                        executor%source_physical_scratch(tid),executor%source_exchange_scratch(tid),                &
                        q_original(1:n_eqns,layer,j,k),executor%injection_materials, &
                        thermal(layer),rheology(layer),mass_config(layer), &
                        transport_stochastic(layer),pore_enabled(layer),stochastic_enabled(layer), &
                        n_layers==1 .OR. contacts%terrain_exposed(layer), &
                        n_layers==1 .OR. contacts%atmosphere_exposed(layer),basal_energy=basal_energy,                 &
                        q_after=q_candidate(1:n_eqns),lava_depth_increment=lava_depth_increment,                       &
                        lava_energy_increment=lava_energy_increment)
                    IF (profiling_enabled) THEN
                        CALL SYSTEM_CLOCK(profile_tock)
                        thread_physics(group_index,tid)=thread_physics(group_index,tid)+                            &
                            REAL(profile_tock-physical_tick,wp)/REAL(physical_tick_rate,wp)
                    END IF

                    IF (cell_has_exchange .NEQV. executor%exchange_group(group_index)) THEN
                        cell_error=4
                        EXIT group_loop
                    END IF

                    IF (.NOT.ok) THEN
                        cell_error=5
                        IF (executor%diagnostics_enabled) THEN
                            cell_group=executor%groups(group_index)%id
                            executor%failure_reference(:,cell)=q_local(1:n_eqns)
                            executor%failure_rate(:,cell)=total_rate
                            executor%failure_candidate(:,cell)=q_candidate(1:n_eqns)
                        END IF
                        EXIT group_loop
                    END IF
                    ! The assembly returned the accepted conservative candidate.
                    ! Stage its paired substrate increments before committing it.

                    ! Apply the existing friction-only projection only when the
                    ! explicit group contains mu(I) and no other source.
                    ! Group zero evaluates rates at the pre-spatial state, so
                    ! projecting its post-spatial recipient would also affect transport.
                    IF (executor%groups(group_index)%id>0 .AND. &
                        executor%groups(group_index)%rheology_id==RHEOLOGY_ID_MUI .AND. &
                        SIZE(executor%groups(group_index)%source_names)==1) THEN
                        CALL limit_rheology_momentum_reversal(q_local(idx_uEqn:idx_vEqn), &
                            q_candidate(idx_uEqn:idx_vEqn))
                    END IF

                    IF (.NOT.conservative_mass_admissible(q_candidate(1:n_eqns))) THEN
                        cell_error=6
                        IF (executor%diagnostics_enabled) THEN
                            cell_group=executor%groups(group_index)%id
                            cell_mass=q_candidate(idx_totMassEqn)
                            cell_components=SUM(q_candidate(idx_solidEqn_first:idx_solidEqn_last))
                            executor%failure_reference(:,cell)=q_local(1:n_eqns)
                            executor%failure_rate(:,cell)=total_rate
                            executor%failure_candidate(:,cell)=q_candidate(1:n_eqns)
                        END IF
                        EXIT group_loop
                    END IF

                    IF (executor%exchange_group(group_index)) THEN
                        deposit_candidate=deposit_local+time_step*executor%source_transfers(tid)%solid_deposition_rate
                        erosion_candidate=erosion_local+time_step*executor%source_transfers(tid)%solid_erosion_rate
                        erodible_candidate=erodible_local-time_step*executor%source_transfers(tid)%solid_erosion_rate
                        IF (substrate%erodible_deposit_flag) erodible_candidate= &
                            erodible_candidate+time_step*executor%source_transfers(tid)%solid_deposition_rate
                        lava_candidate=lava_local+lava_depth_increment
                        ! Consume the paired integrated transfer without reconstructing
                        ! it from rates or the donor mean temperature.
                        lava_energy_candidate=lava_energy_local+lava_energy_increment
                        IF (ANY(erodible_candidate<0.0_wp) .OR. ANY(deposit_candidate<0.0_wp) .OR.                 &
                            ANY(erosion_candidate<0.0_wp) .OR. lava_candidate<0.0_wp .OR. &
                            lava_energy_candidate<0.0_wp .OR. .NOT.finite_real_value(lava_energy_candidate)) THEN
                            ! Failure-only witness: one synchronized copy, no per-cell
                            ! allocation or output inside the OpenMP region.
                            !$OMP CRITICAL(d19_substrate_witness)
                            IF (cell<substrate_witness_cell) THEN
                                substrate_witness_cell=cell
                                substrate_witness_group=executor%groups(group_index)%id
                                substrate_witness_before(:,1)=deposit_local
                                substrate_witness_before(:,2)=erosion_local
                                substrate_witness_before(:,3)=erodible_local
                                substrate_witness_after(:,1)=deposit_candidate
                                substrate_witness_after(:,2)=erosion_candidate
                                substrate_witness_after(:,3)=erodible_candidate
                                substrate_witness_rates(:,1)=executor%source_transfers(tid)%solid_deposition_rate
                                substrate_witness_rates(:,2)=executor%source_transfers(tid)%solid_erosion_rate
                                substrate_witness_lava=[lava_local,lava_candidate, &
                                    executor%source_transfers(tid)%lava_deposit_rate]
                            END IF
                            !$OMP END CRITICAL(d19_substrate_witness)
                            cell_error=7
                            EXIT group_loop
                        END IF
                    END IF

                    ! No-op conservative groups leave the synchronized primitive
                    ! representation valid. Exchange inventories may still change.
                    IF (ANY(q_candidate/=q_local)) THEN
                        IF (q_candidate(idx_totMassEqn)>0.0_wp) THEN
                            CALL conservative_to_primitive(q_candidate,qp_candidate,accepted=conversion_ok,            &
                                profile=layer_profiles(layer)%table)
                            IF (.NOT.conversion_ok) THEN
                                cell_error=8
                                IF (executor%diagnostics_enabled) THEN
                                    cell_group=executor%groups(group_index)%id
                                    cell_mass=q_candidate(idx_totMassEqn)
                                    cell_components=SUM(q_candidate(idx_solidEqn_first:idx_solidEqn_last))
                                    executor%failure_reference(:,cell)=q_local(1:n_eqns)
                                    executor%failure_rate(:,cell)=total_rate
                                    executor%failure_candidate(:,cell)=q_candidate(1:n_eqns)
                                END IF
                                EXIT group_loop
                            END IF
                        ELSE
                            CALL initialize_dry_physical_cell(qp_candidate)
                        END IF
                        qp_local=qp_candidate
                    END IF
                    ! Publish to cell-local state; the trial array is written once after all groups.
                    q_local=q_candidate
                    q_layers(:,layer)=q_local
                    qp_layers(:,layer)=qp_local
                    IF (executor%diagnostics_enabled .AND. executor%groups(group_index)%id==0) THEN
                        IF (cell_arc_perim(j,k)>0.0_wp) THEN
                            executor%injection_mass(cell)=q_local(idx_totMassEqn)
                            executor%injection_solids(cell)=SUM(q_local(idx_solidEqn_first:idx_solidEqn_last))
                        END IF
                    END IF

                    ! Fortran does not guarantee short-circuit evaluation.
                    IF (analytic_lava) THEN
                        IF (cell_context%deposit_depth>0.0_wp) deposit_heat=deposit_heat-basal_energy
                    END IF

                    IF (executor%exchange_group(group_index)) THEN
                        deposit_local=deposit_candidate
                        erosion_local=erosion_candidate
                        erodible_local=erodible_candidate
                        lava_local=lava_candidate
                        lava_energy_local=lava_energy_candidate
                        IF (substrate%topo_change_flag) executor%bed_rate_cell(j,k)=executor%bed_rate_cell(j,k)+ &
                            executor%source_transfers(tid)%dB_dt
                    END IF
                CASE(SOURCE_METHOD_ANALYTIC)
                    ! Group 0 evaluates on the immutable pre-spatial state;
                    ! its increment is applied to the post-spatial group candidate.
                    analytic_input=q_local
                    IF (executor%groups(group_index)%id==0) analytic_input=q_original(:,layer,j,k)
                    IF (analytic_input(idx_totMassEqn)<=0.0_wp) CYCLE
                    ! Opt-in cell witness precedes the analytic call, which may terminate in quadrature.
                    ! Run with OMP_NUM_THREADS=1 to keep the last witness unambiguous.
                    IF (executor%diagnostics_enabled .AND. &
                        ANY(executor%groups(group_index)%source_names=='rheology_mui')) THEN
                        WRITE(error_unit,'(A,4(A,I0),2(A,ES24.16))') 'MUI_ANALYTIC_CELL', &
                            ' j=',j,' k=',k,' layer=',layer,' group=',executor%groups(group_index)%id, &
                            ' t=',source_time,' dt=',time_step
                        WRITE(error_unit,'(A,*(ES24.16,1X))') 'MUI_ANALYTIC_Q=',analytic_input(1:n_eqns)
                        FLUSH(error_unit)
                    END IF
                    IF (profiling_enabled) CALL SYSTEM_CLOCK(physical_tick)
                    CALL eval_source_analytic(executor%groups(group_index), analytic_input, cell_context,          &
                        time_step, analytic_rate, status, executor%source_physical_scratch(tid), &
                        thermal(layer),rheology(layer),pore_pressure(layer),pore_cache(layer), &
                        pore_enabled(layer),stochastic_enabled(layer))
                    IF (profiling_enabled) THEN
                        CALL SYSTEM_CLOCK(profile_tock)
                        thread_physics(group_index,tid)=thread_physics(group_index,tid)+                            &
                            REAL(profile_tock-physical_tick,wp)/REAL(physical_tick_rate,wp)
                    END IF

                    IF (status/=0) THEN
                        cell_error=9
                        IF (executor%diagnostics_enabled) cell_detail=status
                        EXIT group_loop
                    END IF

                    q_candidate=q_local
                    q_candidate(1:n_eqns)=q_candidate(1:n_eqns)+time_step*analytic_rate

                    ! Darcy has already computed the accepted gas loss from L1.
                    ! In two-layer mode the same gas, momentum, sensible energy
                    ! and gas species enter L2 in this very Lie transaction.
                    ! Keep the single-layer atmospheric loss unchanged.
                    IF (n_layers==2 .AND. layer==SOURCE_SCOPE_L1 .AND. &
                        pore_pressure(layer)%gas_loss_flag .AND. analytic_rate(idx_totMassEqn)<0.0_wp .AND. &
                        ANY(executor%groups(group_index)%source_names=='pore_pressure_dissipation')) THEN
                        darcy_l2_q=q_layers(:,2)
                        darcy_l2_q(idx_totMassEqn)=darcy_l2_q(idx_totMassEqn)- &
                            time_step*analytic_rate(idx_totMassEqn)
                        darcy_l2_q(idx_uEqn)=darcy_l2_q(idx_uEqn)-time_step*analytic_rate(idx_uEqn)
                        darcy_l2_q(idx_vEqn)=darcy_l2_q(idx_vEqn)-time_step*analytic_rate(idx_vEqn)
                        darcy_l2_q(idx_engyEqn)=darcy_l2_q(idx_engyEqn)-time_step*analytic_rate(idx_engyEqn)
                        IF (n_add_gas>0) darcy_l2_q(idx_addGasEqn_first:idx_addGasEqn_first+n_add_gas-1)= &
                            darcy_l2_q(idx_addGasEqn_first:idx_addGasEqn_first+n_add_gas-1)- &
                            time_step*analytic_rate(idx_addGasEqn_first:idx_addGasEqn_first+n_add_gas-1)
                        IF (.NOT.conservative_mass_admissible(darcy_l2_q(1:n_eqns))) THEN
                            cell_error=23
                            EXIT group_loop
                        END IF
                        CALL conservative_to_primitive(darcy_l2_q,darcy_l2_qp,accepted=conversion_ok,                  &
                            profile=layer_profiles(2)%table)
                        IF (.NOT.conversion_ok) THEN
                            cell_error=23
                            EXIT group_loop
                        END IF
                        darcy_pair=.TRUE.
                    END IF
                CASE(SOURCE_METHOD_NEWTON)
                    ! Solve the coupled implicit update on a cell-local candidate.
                    IF (q(idx_totMassEqn,layer,j,k)<=0.0_wp) CYCLE
                    q_candidate=q_local
                    IF (profiling_enabled) CALL SYSTEM_CLOCK(physical_tick)
                    CALL solve_backward_euler_group(executor%groups(group_index), q_candidate, time_step,              &
                        cell_context%Bprime_x, cell_context%Bprime_y, cell_context%grav_coeff, noise,      &
                        iterations, ok, linear_info, failed, executor%source_complex_scratch(tid),                    &
                        executor%source_physical_scratch(tid),thermal(layer),rheology(layer), &
                        pore_enabled(layer),stochastic_enabled(layer),context=cell_context,                            &
                        failure_reason=newton_reason)
                    IF (profiling_enabled) THEN
                        CALL SYSTEM_CLOCK(profile_tock)
                        thread_physics(group_index,tid)=thread_physics(group_index,tid)+                            &
                            REAL(profile_tock-physical_tick,wp)/REAL(physical_tick_rate,wp)
                    END IF
                    IF (executor%newton_witness                                                                        &
                        .AND. ALLOCATED(executor%newton_iterations))                                                   &
                        executor%newton_iterations(cell,group_index)=iterations

                    IF (.NOT.ok .OR. failed .OR. linear_info/=0) THEN
                        cell_error=11
                        ! Only failed cells synchronize. The group input is
                        ! still available even if Newton restored its iterate.
                        !$OMP CRITICAL(d19_newton_failure)
                        IF (cell<newton_failure_cell) THEN
                            newton_failure_cell=cell
                            newton_failure_group=executor%groups(group_index)%id
                            newton_failure_layer=layer
                            newton_failure_info=linear_info
                            newton_failure_iterations=iterations
                            newton_failure_search=failed
                            newton_failure_reason=newton_reason
                            newton_failure_q=q_local
                            newton_failure_qp=qp_local
                            newton_failure_context=cell_context
                        END IF
                        !$OMP END CRITICAL(d19_newton_failure)
                        IF (executor%diagnostics_enabled) THEN
                            cell_group=executor%groups(group_index)%id
                            cell_detail=linear_info
                            cell_iterations=iterations
                        END IF
                        EXIT group_loop
                    END IF
                CASE DEFAULT
                    cell_error=12
                    EXIT group_loop

                END SELECT
                ! Explicit candidates were already validated and converted above.
                IF (executor%groups(group_index)%method==SOURCE_METHOD_EXPLICIT) THEN
                    IF (profiling_enabled) THEN
                        CALL SYSTEM_CLOCK(profile_tock)
                        thread_group(group_index,tid)=thread_group(group_index,tid)+                              &
                            REAL(profile_tock-group_tick,wp)/REAL(physical_tick_rate,wp)
                    END IF
                    CYCLE group_loop
                END IF
                ! Only check admissibility: never clip the accepted source update.
                IF (.NOT.conservative_mass_admissible(q_candidate(1:n_eqns))) THEN
                    cell_error=13
                    EXIT group_loop
                END IF

                ! Analytic and Newton candidates only invalidate primitive values
                ! when the conservative vector actually changes.
                IF (ANY(q_candidate/=q_local)) THEN
                    IF (q_candidate(idx_totMassEqn)>0.0_wp) THEN
                        CALL conservative_to_primitive(q_candidate,qp_candidate,accepted=conversion_ok,                &
                                profile=layer_profiles(layer)%table)
                        IF (.NOT.conversion_ok) THEN
                            cell_error=14
                            EXIT group_loop
                        END IF
                    ELSE
                        CALL initialize_dry_physical_cell(qp_candidate)
                    END IF
                    qp_local=qp_candidate
                END IF

                ! Retain accepted internal heat using the contact at group entry.
                ! For a mixed Newton group, the accepted mobile inventory change
                ! minus the external atmospheric increment defines the paired
                ! internal heat. Do not book a potentially large dimensional
                ! residual from a precision-limited solve as extra deposit heat.
                IF (analytic_lava) THEN
                    IF (cell_context%deposit_depth>0.0_wp .AND. cell_context%terrain_exposed .AND.                     &
                        .NOT.cell_context%source_cell .AND.                                                            &
                        BTEST(executor%groups(group_index)%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1)) THEN
                        basal_energy=q_candidate(idx_engyEqn)-q_local(idx_engyEqn)
                        IF (executor%groups(group_index)%method==SOURCE_METHOD_NEWTON .AND.                            &
                            BTEST(executor%groups(group_index)%source_mask,SOURCE_ID_THERMAL_COOLING-1)) THEN
                            ASSOCIATE (profile=>layer_profiles(layer))
                                CALL eval_lava_thermal_rate(q_candidate(idx_totMassEqn)/rho_l,                         &
                                    q_candidate(idx_engyEqn)/(q_candidate(idx_totMassEqn)*sp_heat_l),                  &
                                    cell_context%deposit_depth,cell_context%deposit_temperature,                       &
                                    thermal(layer),substrate,profile%h_min,                                            &
                                    profile%h_max,profile%transition_ratio,T_ambient,cell_context%atmosphere_exposed,  &
                                    .FALSE.,                                                                           &
                                    total_rate(idx_engyEqn),conversion_ok,                                             &
                                    source_cell=cell_context%source_cell)
                            END ASSOCIATE
                            IF (.NOT.conversion_ok) THEN
                                cell_error=15
                                EXIT group_loop
                            END IF
                            basal_energy=basal_energy-time_step*total_rate(idx_engyEqn)
                        END IF
                        deposit_heat=deposit_heat-basal_energy
                    END IF
                END IF

                q_local=q_candidate
                q_layers(:,layer)=q_local
                qp_layers(:,layer)=qp_local
                IF (darcy_pair) THEN
                    q_layers(:,2)=darcy_l2_q
                    qp_layers(:,2)=darcy_l2_qp
                END IF
                IF (profiling_enabled) THEN
                    CALL SYSTEM_CLOCK(profile_tock)
                    thread_group(group_index,tid)=thread_group(group_index,tid)+                                  &
                        REAL(profile_tock-group_tick,wp)/REAL(physical_tick_rate,wp)
                END IF

            END DO group_loop

            ! Check buoyancy again after the final source group, including
            ! cases with no subsequent group to trigger the early sink.
            ! This is a physical sink, not a numerical limiter on source rates.
            DO layer=1,n_layers
                IF (cell_error/=0) EXIT
                q_local=q_layers(:,layer)
                qp_local=qp_layers(:,layer)
                IF (q_local(idx_totMassEqn)<=0.0_wp) CYCLE
                IF (layer_profiles(layer)%analytic_lava) THEN
                    deposit_temperature=0.0_wp
                    IF (lava_local>0.0_wp) deposit_temperature=lava_energy_local/(rho_l*sp_heat_l*lava_local)
                    ASSOCIATE (profile=>layer_profiles(layer))
                        CALL eval_lava_thermal_rate(qp_local(idx_h),qp_local(idx_T),lava_local,                        &
                            deposit_temperature,thermal(layer),substrate,profile%h_min,profile%h_max,                  &
                            profile%transition_ratio,T_ambient,.FALSE.,.FALSE.,total_rate(4),conversion_ok,            &
                            source_cell=cell_context%source_cell)
                    END ASSOCIATE
                    IF (.NOT.conversion_ok) THEN
                        cell_error=15
                        EXIT
                    END IF
                END IF
                CALL evaluate_density_from_qp(qp_local,rho_mix,red_grav,conversion_ok,remove_buoyant)
                IF (.NOT.conversion_ok) THEN
                    cell_error=15
                ELSE
                    IF (executor%diagnostics_enabled .AND. cell_arc_perim(j,k)>0.0_wp) THEN
                        executor%pre_buoyancy_mass(cell)=q_local(idx_totMassEqn)
                        executor%pre_buoyancy_solids(cell)=SUM(q_local(idx_solidEqn_first:idx_solidEqn_last))
                        executor%buoyancy_reduced_gravity(cell)=red_grav
                    END IF
                    IF (remove_buoyant) THEN
                        q_local=0.0_wp
                        CALL initialize_dry_physical_cell(qp_local)
                    END IF
                END IF
                q_layers(:,layer)=q_local
                qp_layers(:,layer)=qp_local
            END DO
            ! Check finiteness only for cells actually changed by the complete
            ! spatial + Lie update. Test once, after all groups and buoyancy,
            ! before publishing the local fluid/substrate candidate.
            IF (cell_error==0) THEN
                cell_updated=ANY(q_layers/=q_original(:,:,j,k))
                IF (.NOT.cell_updated) cell_updated=ANY(qp_layers/=qp_original(:,:,j,k))
                IF (executor%has_exchange_group .AND. .NOT.cell_updated) THEN
                    cell_updated=ANY(deposit_local/=state%deposit(j,k,1:n_solid)) .OR.                              &
                        ANY(erosion_local/=state%erosion(j,k,1:n_solid)) .OR.                                        &
                        ANY(erodible_local/=state%erodible(1:n_solid,j,k)) .OR.                                      &
                        lava_local/=state%deposit_tot(j,k) .OR. &
                        lava_energy_local/=state%deposit_thermal_energy(j,k)
                END IF
                IF (executor%has_bed_group .AND. .NOT.cell_updated)                                                  &
                    cell_updated=executor%bed_rate_cell(j,k)/=0.0_wp
                IF (cell_updated) THEN
                    DO layer=1,n_layers
                        IF (.NOT.ALL(finite_real_value(q_layers(:,layer))) .OR. &
                            .NOT.physical_cell_state_finite(qp_layers(:,layer))) cell_error=2
                    END DO
                    IF (executor%has_exchange_group .AND. cell_error==0) THEN
                        IF (.NOT.ALL(finite_real_value(deposit_local)) .OR.                                           &
                            .NOT.ALL(finite_real_value(erosion_local)) .OR.                                           &
                            .NOT.ALL(finite_real_value(erodible_local)) .OR.                                          &
                            .NOT.finite_real_value(lava_local) .OR. &
                            .NOT.finite_real_value(lava_energy_local)) cell_error=3
                    END IF
                END IF
            END IF
            ! Publish this cell only after the final numerical check.
            IF (cell_error==0) THEN
                q(:,:,j,k)=q_layers
                qp(:,:,j,k)=qp_layers
                IF (executor%has_exchange_group) THEN
                    state%deposit(j,k,1:n_solid)=deposit_local
                    state%erosion(j,k,1:n_solid)=erosion_local
                    state%erodible(1:n_solid,j,k)=erodible_local
                    IF (.NOT.analytic_lava) THEN
                        state%deposit_tot(j,k)=lava_local
                        state%deposit_thermal_energy(j,k)=lava_energy_local
                    END IF
                END IF
                IF (analytic_lava) THEN
                    IF (lava_local>0.0_wp) THEN
                        executor%deposit_trial(global_cell)%depth=lava_local
                        executor%deposit_trial(global_cell)%energy=lava_energy_local
                        executor%deposit_trial(global_cell)%heat=deposit_heat
                        executor%deposit_trial(global_cell)%staged=.TRUE.
                    END IF
                END IF
            END IF
            IF (cell_error/=0) THEN
                executor%failure_code(cell)=cell_error
                IF (executor%diagnostics_enabled) THEN
                    executor%failure_group(cell)=cell_group
                    executor%failure_detail(cell)=cell_detail
                    executor%failure_iterations(cell)=cell_iterations
                    executor%failure_mass(cell)=cell_mass
                    executor%failure_components(cell)=cell_components
                END IF
                first_failure=MIN(first_failure,cell)
            END IF
            IF (profiling_enabled) THEN
                CALL SYSTEM_CLOCK(profile_tock)
                thread_cell(tid)=thread_cell(tid)+REAL(profile_tock-cell_tick,wp)/REAL(physical_tick_rate,wp)
            END IF
        END DO cell_loop
        !$OMP END DO
        !$OMP END PARALLEL
        ! Track dirty bed rates for clearing before the next accepted sweep.
        IF (executor%has_bed_group) THEN
            changed_jmin=comp_cells_x+1; changed_jmax=0
            changed_kmin=comp_cells_y+1; changed_kmax=0
            DO cell=1,domain%solve_cells
                j=domain%j_cent(cell); k=domain%k_cent(cell)
                IF (executor%bed_rate_cell(j,k)==0.0_wp) CYCLE
                executor%bed_dirty_count=executor%bed_dirty_count+1
                executor%bed_dirty_j(executor%bed_dirty_count)=j
                executor%bed_dirty_k(executor%bed_dirty_count)=k
                changed_jmin=MIN(changed_jmin,j); changed_jmax=MAX(changed_jmax,j)
                changed_kmin=MIN(changed_kmin,k); changed_kmax=MAX(changed_kmax,k)
            END DO
        END IF
        IF (profiling_enabled) THEN
            DO group_index=1,SIZE(executor%groups)
                group_profile(group_index)%elapsed=group_profile(group_index)%elapsed+SUM(thread_group(group_index,:))
                group_profile(group_index)%physical=group_profile(group_index)%physical+                             &
                    SUM(thread_physics(group_index,:))
                group_profile(group_index)%evaluated_cells=group_profile(group_index)%evaluated_cells+                &
                    SUM(thread_evaluations(group_index,:))
            END DO
            profile_thread_cell=profile_thread_cell+SUM(thread_cell)
            profile_cell_balance_capacity=profile_cell_balance_capacity+REAL(nthreads,wp)*MAXVAL(thread_cell)
            DEALLOCATE(thread_group,thread_physics,thread_evaluations,thread_cell)
        END IF
        IF (profiling_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            ! With cell-major traversal this is a *whole-sweep* wall-clock time,
            ! not an individual group evaluation. Report it separately.
            profile_cell_sweep=profile_cell_sweep+REAL(tock-tick,wp)/REAL(clock_rate,wp)
            tick=tock
        END IF
        ! One witness per timestep, gathered after the OpenMP cell sweep.
        ! Compare injection, deposition and final buoyancy deletion.
        IF (executor%diagnostics_enabled) THEN
            WRITE(*,'(A,ES14.6,A,ES14.6,A,ES14.6,A,ES14.6)') &
                'D19_SOURCE_AUDIT t=',source_time, &
                ' injection_mass=',SUM(executor%injection_mass(1:domain%solve_cells)), &
                ' injection_solids=',SUM(executor%injection_solids(1:domain%solve_cells)), &
                ' after_exchange_mass=',SUM(executor%pre_buoyancy_mass(1:domain%solve_cells))
            WRITE(*,'(A,ES14.6,A,I0,A,I0)') &
                'D19_SOURCE_AUDIT after_exchange_solids=', &
                SUM(executor%pre_buoyancy_solids(1:domain%solve_cells)), &
                ' injection_cells=',COUNT(executor%injection_mass(1:domain%solve_cells)>0.0_wp), &
                ' buoyancy_removed_cells=',COUNT(executor%pre_buoyancy_mass(1:domain%solve_cells)>0.0_wp .AND. &
                executor%buoyancy_reduced_gravity(1:domain%solve_cells)<0.0_wp)
        END IF
        ! Build a human-readable failure message only when a cell was rejected.
        IF (first_failure/=HUGE(0)) THEN
            step_failed=.TRUE.
            SELECT CASE(executor%failure_code(first_failure))
            CASE(1)
                failure_reason='D19: non-finite source-group geometry'
            CASE(16)
                failure_reason='TL07: invalid candidate layer contacts'
            CASE(17)
                failure_reason='TL07: interlayer Lie source and method mismatch'
            CASE(22)
                failure_reason='TL09: paired analytic interlayer drag rejected'
            CASE(18)
                failure_reason='TL07: interlayer source or recipient physical state invalid'
            CASE(19)
                failure_reason='TL07: paired interlayer physical transfer rejected'
            CASE(20)
                failure_reason='TL07: paired interlayer conservative state inadmissible'
                j=domain%j_cent(first_failure)
                k=domain%k_cent(first_failure)
                WRITE(error_unit,'(A,2(I0,1X),A,ES24.16,A,ES24.16)') &
                    'TL07_INTERLAYER_FIRST_FAILURE cell=',j,k,' t=',source_time,' dt=',time_step
            CASE(21)
                failure_reason='TL07: paired interlayer primitive conversion failed'
            CASE(2)
                failure_reason='D19: non-finite source-group physical input'
            CASE(3)
                failure_reason='D19: invalid substrate inventory before mass exchange'
            CASE(4)
                failure_reason='D20: inconsistent cell exchange group metadata'
            CASE(5)
                failure_reason='D19: physical source transaction rejected'
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0)') 'D19_TRANSACTION cell=',j,k,                                 &
                        ' group=',executor%failure_group(first_failure)
                    WRITE(error_unit,'(A,ES24.16)') 'D19_TRANSACTION dt=',time_step
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_TRANSACTION recipient=',                                &
                        executor%failure_reference(:,first_failure)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_TRANSACTION rate=',                                     &
                        executor%failure_rate(:,first_failure)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_TRANSACTION candidate=',                                &
                        executor%failure_candidate(:,first_failure)
                    IF (n_layers==1) THEN
                        WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_TRANSACTION preexisting=',                          &
                            q_original(1:n_eqns,1,j,k)
                    END IF
                    FLUSH(error_unit)
                END IF
            CASE(7)
                failure_reason='D19: invalid candidate substrate inventory'
                ! The reduction selects the first failed worklist cell. Emit its
                ! exact pre-update and rejected post-update inventories serially.
                IF (substrate_witness_cell==first_failure) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0)') 'D19_SUBSTRATE cell=',j,k, &
                        ' group=',substrate_witness_group
                    WRITE(error_unit,'(A,2(ES24.16,1X))') 'D19_SUBSTRATE t,dt=',source_time,time_step
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE deposit_before=',substrate_witness_before(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE deposit_candidate=',substrate_witness_after(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE erosion_before=',substrate_witness_before(:,2)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE erosion_candidate=',substrate_witness_after(:,2)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE erodible_before=',substrate_witness_before(:,3)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE erodible_candidate=',substrate_witness_after(:,3)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE deposition_rate=',substrate_witness_rates(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'D19_SUBSTRATE erosion_rate=',substrate_witness_rates(:,2)
                    WRITE(error_unit,'(A,3(ES24.16,1X))') 'D19_SUBSTRATE lava_before,candidate,rate=', &
                        substrate_witness_lava
                    FLUSH(error_unit)
                END IF
            CASE(8)
                failure_reason='D19: explicit candidate conversion failed'
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(*,'(A,2(I0,1X),A,I0)') 'D19_CONVERSION cell=',j,k, &
                        'group=',executor%failure_group(first_failure)
                    WRITE(*,'(A,ES24.16)') 'D19_CONVERSION dt=',time_step
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_CONVERSION recipient=', &
                        executor%failure_reference(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_CONVERSION scaled_rate=', &
                        executor%failure_rate(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_CONVERSION candidate=', &
                        executor%failure_candidate(:,first_failure)
                    WRITE(*,'(A,ES24.16,A,ES24.16)') 'D19_CONVERSION mass=', &
                        executor%failure_candidate(idx_totMassEqn,first_failure), &
                        ' energy=',executor%failure_candidate(idx_engyEqn,first_failure)
                END IF
            CASE(10)
                failure_reason='D19: analytic source returned non-finite rate'
            CASE(12)
                failure_reason='D19: invalid group method'
            CASE(13)
                failure_reason='D19: inadmissible conservative source group state'
            CASE(14)
                failure_reason='D19: source group conversion failed'
            CASE(6)
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(failure_reason,'(A,I0,A,I0,A,I0,A,ES12.4,A,ES12.4)')                               &
                        'D19: inadmissible source candidate group=',executor%failure_group(first_failure),           &
                        ' cell=',j,',',k,' mass=',executor%failure_mass(first_failure),                                &
                        ' components=',executor%failure_components(first_failure)
                    WRITE(*,'(A,2(I0,1X),A,I0)') 'D19_BUDGET cell=',j,k, &
                        'group=',executor%failure_group(first_failure)
                    WRITE(*,'(A,ES24.16)') 'D19_BUDGET dt=',time_step
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_BUDGET recipient=', &
                        executor%failure_reference(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_BUDGET scaled_rate=', &
                        executor%failure_rate(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'D19_BUDGET candidate=', &
                        executor%failure_candidate(:,first_failure)
                    WRITE(*,'(A,L1)') 'D19_BUDGET reconstruction_match=', &
                        ALL(executor%failure_candidate(:,first_failure)== &
                        executor%failure_reference(:,first_failure)+ &
                        time_step*executor%failure_rate(:,first_failure))
                ELSE
                    failure_reason='D19: inadmissible source candidate'
                END IF
            CASE(9)
                failure_reason='D19: analytic source group failed'
                IF (executor%diagnostics_enabled) WRITE(failure_reason,'(A,I0)')                            &
                    'D19: analytic group status ',executor%failure_detail(first_failure)
            CASE(11)
                failure_reason='D19: Newton source group failed'
                IF (newton_failure_cell==first_failure) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0,A,I0)') 'D19_NEWTON cell=',j,k,                                 &
                        ' group=',newton_failure_group,' layer=',newton_failure_layer
                    WRITE(error_unit,'(A,2(ES24.16,1X))') 'D19_NEWTON t,dt=',source_time,time_step
                    WRITE(error_unit,'(A,I0,A,I0,A,L1)') 'D19_NEWTON linear_info=',newton_failure_info,                &
                        ' iterations=',newton_failure_iterations,' line_search_failed=',newton_failure_search
                    WRITE(error_unit,'(A,A)') 'D19_NEWTON reason=',TRIM(newton_failure_reason)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_NEWTON q_entry=',newton_failure_q
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'D19_NEWTON qp_entry=',newton_failure_qp
                    IF (analytic_lava) THEN
                        WRITE(error_unit,'(A,L1,A,2(ES24.16,1X))') 'D19_NEWTON source_cell=',                          &
                            newton_failure_context%source_cell,' hd,Td=',                                              &
                            newton_failure_context%deposit_depth,newton_failure_context%deposit_temperature
                    END IF
                    FLUSH(error_unit)
                END IF
            CASE DEFAULT
                failure_reason='D19: unknown cell failure'
            END SELECT
            IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
            RETURN
        END IF
        IF (analytic_lava) THEN
            ! Append in deterministic solve-list order. Membership follows the
            ! accepted monotone depth, not a second persistent mask.
            DO cell=1,domain%solve_cells
                j=domain%j_cent(cell)
                k=domain%k_cent(cell)
                IF (state%deposit_tot(j,k)>0.0_wp) CYCLE
                global_cell=j+(k-1)*comp_cells_x
                IF (.NOT.executor%deposit_trial(global_cell)%staged) CYCLE
                trial_deposit_count=trial_deposit_count+1
                executor%deposit_cells(trial_deposit_count)=global_cell
            END DO

            ! Every deposit cell has one writer, independently of mobile
            ! wetness. Results remain unpublished until all checks succeed.
            deposit_failure=HUGE(0)
            deposit_failure_stage=0
            deposit_witness=0.0_wp
            !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)                                                         &
            !$OMP& PRIVATE(deposit_index,global_cell,j,k,deposit_h,deposit_e,ground_loss,ok,                           &
            !$OMP& deposit_temperature,basal_energy,conversion_ok,deposit_status,deposit_profile_rate)
            DO deposit_index=1,trial_deposit_count
                global_cell=executor%deposit_cells(deposit_index)
                j=MOD(global_cell-1,comp_cells_x)+1
                k=(global_cell-1)/comp_cells_x+1
                ASSOCIATE (trial=>executor%deposit_trial(global_cell),profile=>layer_profiles(1))
                    IF (trial%staged) THEN
                        deposit_h=q(idx_totMassEqn,1,j,k)/rho_l
                    ELSE
                        trial%depth=state%deposit_tot(j,k)
                        trial%energy=state%deposit_thermal_energy(j,k)
                        trial%heat=0.0_wp
                        deposit_h=q_original(idx_totMassEqn,1,j,k)/rho_l
                    END IF

                    ! A geometrical vent does not contact the ground even after
                    ! feeding stops. Retain any pre-existing immobile inventory
                    ! without exchange, rather than deleting it or changing its heat.
                    IF (bottom_radial_source_flag .OR. bottom_fissural_source_flag) THEN
                        IF (cell_source_fractions(j,k)>0.0_wp) CYCLE
                    END IF

                    CALL advance_deposit_thermal_energy(deposit_h,trial%depth,trial%energy,trial%heat,                 &
                        rho_l*sp_heat_l,substrate%T_ground,thermal(1)%emme,thermal(1)%thermal_conductivity,            &
                        substrate%thermal_conductivity,time_step,deposit_e,ground_loss,ok)
                    deposit_status=0
                    IF (.NOT.ok) deposit_status=1
                    IF (ok .AND. deposit_h>0.0_wp) THEN
                        deposit_temperature=deposit_e/(rho_l*sp_heat_l*trial%depth)
                        IF (trial%staged) THEN
                            basal_energy=q(idx_engyEqn,1,j,k)/(rho_l*sp_heat_l*deposit_h)
                        ELSE
                            basal_energy=q_original(idx_engyEqn,1,j,k)/(rho_l*sp_heat_l*deposit_h)
                        END IF
                        CALL eval_lava_thermal_rate(deposit_h,basal_energy,trial%depth,deposit_temperature,            &
                            thermal(1),substrate,profile%h_min,profile%h_max,profile%transition_ratio,T_ambient,       &
                            .FALSE.,.FALSE.,deposit_profile_rate,conversion_ok)
                        ok=conversion_ok
                        IF (.NOT.ok) deposit_status=2
                    END IF
                    IF (ok) THEN
                        trial%energy=deposit_e
                    ELSE
                        ! Only failed cells synchronize. Keep the witness of the same
                        ! minimum global index selected by the previous reduction.
                        !$OMP CRITICAL(biagioli_deposit_witness)
                        IF (global_cell<deposit_failure) THEN
                            deposit_failure=global_cell
                            deposit_failure_stage=deposit_status
                            deposit_witness=[deposit_h,trial%depth,trial%energy,trial%heat,deposit_e,ground_loss]
                        END IF
                        !$OMP END CRITICAL(biagioli_deposit_witness)
                    END IF
                END ASSOCIATE
            END DO
            !$OMP END PARALLEL DO

            IF (deposit_failure/=HUGE(0)) THEN
                j=MOD(deposit_failure-1,comp_cells_x)+1
                k=(deposit_failure-1)/comp_cells_x+1
                WRITE(error_unit,'(A,2(I0,1X),A,I0)') 'BIO_DEPOSIT_FAILURE cell=',j,k,                                 &
                    ' stage=',deposit_failure_stage
                WRITE(error_unit,'(A,2(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE time,dt=',source_time,time_step
                WRITE(error_unit,'(A,2(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE h,hd=',deposit_witness(1:2)
                WRITE(error_unit,'(A,2(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE entry_energy,internal_heat=',               &
                    deposit_witness(3:4)
                WRITE(error_unit,'(A,2(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE returned_energy,ground_loss=',              &
                    deposit_witness(5:6)
                WRITE(error_unit,'(A,2(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE old_hd,old_energy=',                        &
                    state%deposit_tot(j,k),state%deposit_thermal_energy(j,k)
                WRITE(error_unit,'(A,*(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE original_q=',q_original(:,1,j,k)
                IF (executor%deposit_trial(deposit_failure)%staged) THEN
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'BIO_DEPOSIT_FAILURE candidate_q=',q(:,1,j,k)
                END IF
                WRITE(error_unit,'(A,ES24.16)') 'BIO_DEPOSIT_FAILURE source_fraction=',cell_source_fractions(j,k)
                FLUSH(error_unit)

                CALL reject_cell('Biagioli: inadmissible deposit thermal candidate')
                IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
                RETURN
            END IF
        END IF
        ! The optional Newton witness is reported after the parallel sweep.
        IF (ALLOCATED(executor%newton_iterations)) THEN
            DO group_index=1,SIZE(executor%groups)
                IF (executor%groups(group_index)%method/=SOURCE_METHOD_NEWTON) CYCLE
                WRITE(*,'(A,I0,A,I0,A,I0)') 'D20_NEWTON_WITNESS group=',                                               &
                    executor%groups(group_index)%id,' solved_cells=',                                                  &
                    COUNT(executor%newton_iterations(1:domain%solve_cells,group_index)>0),                             &
                    ' total_iterations=',SUM(executor%newton_iterations(1:domain%solve_cells,group_index))
            END DO
        END IF
        ! Geometry is the same for every source group in the step. Project
        ! all mass-exchange bed rates only once, after the cell sweep.
        IF (executor%has_bed_group) THEN
            ! Worklist and bounds were collected after the cell sweep.
            CALL apply_local_bed_rate(executor%bed_rate_cell,time_step,changed_jmin,changed_jmax, &
                changed_kmin,changed_kmax,bed_accepted)
            IF (.NOT.bed_accepted) THEN
                CALL reject_cell('D19: invalid refreshed geometry')
                IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
                RETURN
            END IF
            ! Report the accepted bed increment only in diagnostic mode.
            ! The same cell-local bed rates are used by apply_local_bed_rate.
            IF (executor%diagnostics_enabled) THEN
                WRITE(*,'(A,I0,A,ES24.16)') 'D20_BED_WITNESS group=',executor%bed_group_id, &
                    ' max_abs_delta=',MAXVAL(ABS(executor%bed_rate_cell))*ABS(time_step)
            END IF
        END IF
        ! Refresh derived inventories only after all cells have been accepted.
        IF (executor%has_exchange_group) &
            CALL state%refresh_substrate_totals(domain%j_cent(1:domain%solve_cells),domain%k_cent(1:domain%solve_cells))
        IF (profiling_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            profile_final_commit=profile_final_commit+REAL(tock-tick,wp)/REAL(clock_rate,wp)
        END IF
        ! Inject after the deferred geometry refresh to verify fatal
        ! termination without any state restoration or timestep retry.
        IF (executor%reject_active) THEN
            step_failed=.TRUE.
            failure_reason='D20_INJECTED_LATE_LIE_FAILURE'
            IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
            RETURN
        END IF

        IF (analytic_lava) THEN
            !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(deposit_index,global_cell,j,k) SCHEDULE(STATIC)
            DO deposit_index=1,trial_deposit_count
                global_cell=executor%deposit_cells(deposit_index)
                j=MOD(global_cell-1,comp_cells_x)+1
                k=(global_cell-1)/comp_cells_x+1
                ASSOCIATE (trial=>executor%deposit_trial(global_cell))
                    state%deposit_tot(j,k)=trial%depth
                    state%deposit_thermal_energy(j,k)=trial%energy
                    trial%staged=.FALSE.
                END ASSOCIATE
            END DO
            !$OMP END PARALLEL DO
            executor%deposit_count=trial_deposit_count
        END IF

        CONTAINS

        ! Record a cell/group failure for the caller to report as a fatal error.
        !> @brief Record an invalid local Lie candidate for subsequent fatal reporting.
        !> @param[in] message Diagnostic explaining the rejected source candidate.
        SUBROUTINE reject_cell(message)
            CHARACTER(*), INTENT(IN) :: message
            failure_reason=message
            step_failed=.TRUE.
        END SUBROUTINE reject_cell
    END SUBROUTINE execute_lie_source_groups

    !> @brief Report cell-major sweep wall time and per-group summed thread times.
    !> @details Group times are summed thread CPU-like times, not wall-clock durations.
    !>          The balance metric uses instrumented cell times, excluding early-skipped
    !>          cells, team launch and barriers; it is not end-to-end OpenMP efficiency.
    SUBROUTINE report_lie_source_profile()
        INTEGER :: n
        REAL(wp) :: balance_efficiency
        IF (.NOT.profiling_initialized) RETURN
        IF (.NOT.profiling_enabled) RETURN
        WRITE(*,'(A)') 'LIE_GROUP_PROFILE_BEGIN'
        DO n=1,SIZE(group_profile)
            WRITE(*,'(A,I0,A,I0,A,I0)') 'LIE_GROUP_PROFILE id=',group_profile(n)%id,                                   &
                ' method=',group_profile(n)%method, ' calls=',group_profile(n)%calls
        END DO
        WRITE(*,'(A)') 'LIE_GROUP_PROFILE_END'
        WRITE(*,'(A)') 'LIE_SOURCE_DETAIL_BEGIN'
        DO n=1,SIZE(group_profile)
            WRITE(*,'(A,I0,A,I0,A,ES15.7,A,ES15.7,A,ES15.7)')                                     &
                'LIE_SOURCE_DETAIL id=',group_profile(n)%id,                                                     &
                ' evaluated_cells=',group_profile(n)%evaluated_cells,                                             &
                ' thread_seconds=',group_profile(n)%elapsed,                                                      &
                ' physics_thread_seconds=',group_profile(n)%physical,                                              &
                ' overhead_thread_seconds=',MAX(0.0_wp,group_profile(n)%elapsed-group_profile(n)%physical)
        END DO
        WRITE(*,'(A,ES15.7)') 'LIE_SOURCE_DETAIL cell_thread_seconds=',profile_thread_cell
        balance_efficiency=0.0_wp
        IF (profile_cell_balance_capacity>0.0_wp) &
            balance_efficiency=profile_thread_cell/profile_cell_balance_capacity
        WRITE(*,'(A,ES15.7)') 'LIE_SOURCE_DETAIL cell_balance_efficiency=',balance_efficiency
        WRITE(*,'(A,ES15.7)') 'LIE_SOURCE_DETAIL outside_groups_thread_seconds=',                                  &
            MAX(0.0_wp,profile_thread_cell-SUM(group_profile%elapsed))
        WRITE(*,'(A)') 'LIE_SOURCE_DETAIL_END'
        WRITE(*,'(A,ES15.7)') 'LIE_CELL_SWEEP_PROFILE seconds=',profile_cell_sweep
        WRITE(*,'(A,ES15.7)') 'LIE_GEOMETRY_COMMIT_PROFILE seconds=',profile_final_commit
    END SUBROUTINE report_lie_source_profile

END MODULE lie_source_executor_2d
