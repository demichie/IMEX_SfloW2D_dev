!> @file lie_source_executor_2d.f90
!> @brief Ordered cell-local source execution and reusable worker workspaces.
!> @details Dispatches validated source groups to the common execution body, with a
!> separate compile-time specialization for the optional conservation ledger.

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
    USE packing_diagnostics_2d, ONLY : packing_diagnostics_requested,packing_reference_kind,report_packing_group
    USE runtime_2d, ONLY : conservation_budget_type,BUDGET_SOURCE_COUNT,BUDGET_INJECTION,BUDGET_EXCHANGE,              &
        BUDGET_ATMOSPHERE,BUDGET_GROUND,BUDGET_DEPOSIT_CONTACT,BUDGET_INTERLAYER,BUDGET_DARCY,BUDGET_BUOYANCY,         &
        BUDGET_LAVA_DEPOSITION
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
    PUBLIC :: execute_lie_source_groups_budget
    PUBLIC :: execute_lie_source_groups,initialize_lie_source_executor,finalize_lie_source_executor,                   &
        report_lie_source_profile,lie_source_executor_type
    !> @brief Optional cumulative counters for Lie group profiling.
    !> @details Store setup counts and elapsed worker timings across instrumented
    !> timesteps; the sum of worker durations is not a wall-clock duration.
    TYPE :: group_profile_type
        ! Source-group ID, integration method and accumulated profile call count.

        !> Public source group identifier.
        INTEGER :: id=0

        !> Numerical treatment identifier of this group.
        INTEGER :: method=0

        !> Accumulated number of profiled group calls.
        INTEGER :: calls=0
        ! Cumulative setup, evaluation and commit time for the source group [s].

        !> Cumulative group setup time [s].
        REAL(wp) :: setup=0.0_wp

        !> Cumulative group evaluation time [s].
        REAL(wp) :: evaluate=0.0_wp

        !> Cumulative group commit time [s].
        REAL(wp) :: commit=0.0_wp
        ! Group elapsed and sampled physical compute time [s].

        !> Summed elapsed group time over the workers [s].
        REAL(wp) :: elapsed=0.0_wp

        !> Summed physical-kernel evaluation time over the workers [s].
        REAL(wp) :: physical=0.0_wp
        !> Number of cells evaluated for this source group.
        INTEGER :: evaluated_cells=0
    END TYPE group_profile_type
    !> @brief Unpublished local deposit candidate and accepted heat forcing for one timestep.
    !> @details Keep staged depth, energy and internal heat input separate from the
    !> accepted deposit inventory until the independent deposit update succeeds.
    TYPE :: deposit_thermal_trial_type

        !> Candidate immobile thickness [m].
        REAL(wp) :: depth=0.0_wp

        !> Candidate deposit sensible energy [J/m2].
        REAL(wp) :: energy=0.0_wp

        !> Integrated internal conductive input [J/m2].
        REAL(wp) :: heat=0.0_wp

        !> Mobile sweep prepared this candidate.
        LOGICAL :: staged=.FALSE.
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
        ! Per-group exchange and dry-cell no-op classifications.

        !> Whether each group includes a mass-exchange process.
        LOGICAL, ALLOCATABLE :: exchange_group(:)

        !> Whether each group cannot change an initially dry mobile state.
        LOGICAL, ALLOCATABLE :: dry_noop_group(:)

        !> Resolved non-exchange source bits per Lie group.
        INTEGER, ALLOCATABLE :: non_exchange_mask(:)
        !> REAL physical-state scratch owned by each OpenMP worker.
        TYPE(physical_state_real), ALLOCATABLE :: source_physical_scratch(:)
        ! Two reusable cell-local physical records per worker for paired sources.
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
        ! Flags for exchange, bed changes and Newton source presence.

        !> Whether any group contains mass exchange.
        LOGICAL :: has_exchange_group=.FALSE.

        !> Whether any exchange group updates the topography.
        LOGICAL :: has_bed_group=.FALSE.

        !> Whether any group uses Newton integration.
        LOGICAL :: has_newton_group=.FALSE.
        !> True if every configured source group is inactive in dry cells.
        LOGICAL :: all_groups_dry_noop=.FALSE.
        ! Optional diagnostics, Newton witness and initialization status.

        !> Whether optional injection and buoyancy diagnostics are enabled.
        LOGICAL :: diagnostics_enabled=.FALSE.

        !> Whether detailed Newton failure witnesses are enabled.
        LOGICAL :: newton_witness=.FALSE.

        !> Whether the executor owns allocated validated workspaces.
        LOGICAL :: initialized=.FALSE.
        !> Read-only uniform-profile packing witnesses enabled at initialization.
        LOGICAL :: packing_diagnostics=.FALSE.
        !> True while a rejected source-group candidate is being diagnosed.
        LOGICAL :: reject_active=.FALSE.
        ! Bed-mutating group ID and first rejected group ID.

        !> Public group ID of the bed-changing mass-exchange update.
        INTEGER :: bed_group_id=-1

        !> Requested group ID for the optional rejection diagnostic.
        INTEGER :: reject_group=-1
        ! Per-cell failure code, group, detail and Newton iteration counts.

        !> Failure category by active-worklist cell.
        INTEGER, ALLOCATABLE :: failure_code(:)

        !> Source group ID associated with each cell failure.
        INTEGER, ALLOCATABLE :: failure_group(:)

        !> Additional numerical failure status by active-worklist cell.
        INTEGER, ALLOCATABLE :: failure_detail(:)

        !> Newton iteration count associated with each cell failure.
        INTEGER, ALLOCATABLE :: failure_iterations(:)
        ! Per-cell rejected mass and component diagnostic data.

        !> Rejected conservative mixture mass per unit horizontal area by cell [kg/m2].
        REAL(wp), ALLOCATABLE :: failure_mass(:)

        !> Sum of rejected solid-class areal masses by cell [kg/m2].
        REAL(wp), ALLOCATABLE :: failure_components(:)
        ! Per-cell reference, rate and rejected conservative candidate records.

        !> Conservative reference vector of the rejected group, by active-worklist cell.
        REAL(wp), ALLOCATABLE :: failure_reference(:,:)

        !> Conservative source-rate vector of the rejected group, by active-worklist cell.
        REAL(wp), ALLOCATABLE :: failure_rate(:,:)

        !> Rejected conservative candidate, by active-worklist cell.
        REAL(wp), ALLOCATABLE :: failure_candidate(:,:)
        ! Per-cell mixture/solid injection and pre-buoyancy masses.

        !> Accumulated mixture injection diagnostic per active-worklist cell.
        REAL(wp), ALLOCATABLE :: injection_mass(:)

        !> Accumulated solid injection diagnostic per active-worklist cell.
        REAL(wp), ALLOCATABLE :: injection_solids(:)

        !> Mixture areal mass before buoyancy removal, by cell [kg/m2].
        REAL(wp), ALLOCATABLE :: pre_buoyancy_mass(:)
        ! Solid inventories and reduced gravity before buoyancy removal.

        !> Solid areal mass before buoyancy removal, by cell [kg/m2].
        REAL(wp), ALLOCATABLE :: pre_buoyancy_solids(:)

        !> Reduced gravity before buoyancy removal, by cell [m/s2].
        REAL(wp), ALLOCATABLE :: buoyancy_reduced_gravity(:)
        !> Newton iteration counts by group and worklist cell.
        INTEGER, ALLOCATABLE :: newton_iterations(:,:)
        !> Proposed cell-local topographic rate [m/s].
        REAL(wp), ALLOCATABLE :: bed_rate_cell(:,:)
        ! Previous step's nonzero bed-rate coordinates: avoid a full-grid reset.
        ! X and y coordinates with nonzero bed rates from the preceding sweep.

        !> X coordinate of each cell with a nonzero bed rate from the preceding sweep.
        INTEGER, ALLOCATABLE :: bed_dirty_j(:)

        !> Y coordinate of each cell with a nonzero bed rate from the preceding sweep.
        INTEGER, ALLOCATABLE :: bed_dirty_k(:)
        !> Number of cells in the prior bed-rate worklist.
        INTEGER :: bed_dirty_count=0
        !> Compact monotone list of global cell indices containing accepted lava deposits.
        INTEGER, ALLOCATABLE :: deposit_cells(:)

        !> Number of accepted entries in deposit_cells.
        INTEGER :: deposit_count=0
        !> Unpublished deposit scratch, indexed by global cell; not restart state.
        TYPE(deposit_thermal_trial_type), ALLOCATABLE :: deposit_trial(:)
        !> Opt-in accepted source increments per active cell, reduced in worklist order after success.
        REAL(wp), ALLOCATABLE :: budget_cell(:,:,:,:)
        !> Opt-in positive solid deposition and erosion per layer and active cell.
        REAL(wp), ALLOCATABLE :: budget_solid(:,:,:)
        !> Opt-in signed ground heat per entry in the deposit worklist.
        REAL(wp), ALLOCATABLE :: budget_ground(:)
    CONTAINS
        PROCEDURE :: initialize_deposits => initialize_deposit_workset
    END TYPE lie_source_executor_type

    !> Optional cumulative profile record for each ordered Lie group.
    TYPE(group_profile_type), ALLOCATABLE, SAVE :: group_profile(:)

    !> Whether the optional profiling metadata has been initialized.
    LOGICAL, SAVE :: profiling_initialized=.FALSE.

    !> Whether Lie execution timing is enabled.
    LOGICAL, SAVE :: profiling_enabled=.FALSE.

    !> Accumulated wall time of the cell-major sweep [s].
    REAL(wp), SAVE :: profile_cell_sweep=0.0_wp

    !> Accumulated wall time of the final executor commit [s].
    REAL(wp), SAVE :: profile_final_commit=0.0_wp
    ! Optional per-cell timers also characterize the slowest worker on each sweep.
    !> Accumulated cell computation time summed over workers [s].
    REAL(wp), SAVE :: profile_thread_cell=0.0_wp

    !> Accumulated worker count times slowest-worker cell time [s].
    REAL(wp), SAVE :: profile_cell_balance_capacity=0.0_wp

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

        !> Persistent Lie configuration and work arrays.
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor

        !> Validated ordered physical-source groups.
        TYPE(source_registry_type), INTENT(IN) :: source_registry

        !> Index of the current ordered Lie source group.
        INTEGER :: group_index

        !> Status of the environment-variable lookup.
        INTEGER :: env_status

        !> Status of the integer diagnostic group parse.
        INTEGER :: parse_status

        !> Number of cells in the computational grid.
        INTEGER :: ncells

        !> Numeric identifier of the catalogued source.
        INTEGER :: source_id

        !> Text of an optional executor environment setting.
        CHARACTER(LEN=24) :: env_value

        IF (.NOT.source_registry%is_initialized()) CALL fatal_error('uninitialized Lie source registry')
        IF (executor%initialized) CALL fatal_error('Lie source executor already initialized')
        ! Cache the groups and classify their methods once per simulation.
        executor%groups=source_registry%groups()
        ! Reject a group that cannot address an allocated layer state.
        IF (ANY(executor%groups%scope==SOURCE_SCOPE_L2) .AND. n_layers<2) &
            CALL fatal_error('Lie source group addresses an inactive layer')
        IF (ANY(executor%groups%scope==SOURCE_SCOPE_INTERLAYER) .AND. n_layers/=2) &
            CALL fatal_error('INTERLAYER groups require two allocated layers')
        ALLOCATE(executor%exchange_group(SIZE(executor%groups)),                                                       &
            executor%dry_noop_group(SIZE(executor%groups)),                                                           &
            executor%non_exchange_mask(SIZE(executor%groups)))
        executor%exchange_group=.FALSE.
        executor%dry_noop_group=.FALSE.
        executor%non_exchange_mask=0
        ! Classify the validated schedule once, outside the production cell sweep.
        DO group_index=1,SIZE(executor%groups)
            IF (.NOT.ALLOCATED(executor%groups(group_index)%source_names))                                        &
                CALL fatal_error('Lie source group has no allocated source list')
            IF (SIZE(executor%groups(group_index)%source_names)==0) CYCLE
            SELECT CASE(executor%groups(group_index)%method)
            CASE(SOURCE_METHOD_EXPLICIT,SOURCE_METHOD_ANALYTIC,SOURCE_METHOD_NEWTON)
                CONTINUE
            CASE DEFAULT
                CALL fatal_error('invalid Lie source-group method before OpenMP evaluation')
            END SELECT
            ! The contiguous catalogue range from lava deposition to vaporization is mass exchange.
            executor%exchange_group(group_index)=                                                                      &
                IAND(executor%groups(group_index)%source_mask,                                                        &
                ISHFT(IBITS(NOT(0),0,SOURCE_ID_EXCHANGE_VAPORIZATION-SOURCE_ID_EXCHANGE_LAVA_DEPOSITION+1),           &
                SOURCE_ID_EXCHANGE_LAVA_DEPOSITION-1))/=0
            executor%non_exchange_mask(group_index)=executor%groups(group_index)%source_mask
            IF (executor%exchange_group(group_index)) THEN
                ! Remove exchange-law bits from the separate non-exchange dispatch mask.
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
                    CALL fatal_error('mass exchange requires explicit group method')
                executor%has_exchange_group=.TRUE.
                IF (substrate%topo_change_flag) executor%bed_group_id=executor%groups(group_index)%id
            END IF
            IF (executor%groups(group_index)%method==SOURCE_METHOD_NEWTON) executor%has_newton_group=.TRUE.
        END DO
        executor%all_groups_dry_noop=ALL(executor%dry_noop_group .OR.                                   &
            [(SIZE(executor%groups(group_index)%source_names)==0,group_index=1,SIZE(executor%groups))])
        executor%has_bed_group=executor%has_exchange_group .AND. substrate%topo_change_flag
        ! Read diagnostic and test settings only at startup.
        env_value=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_LIE_DIAGNOSTICS',env_value)
        executor%diagnostics_enabled=TRIM(env_value)=='1'
        executor%packing_diagnostics=packing_diagnostics_requested()

        IF (executor%packing_diagnostics) THEN
            WRITE(error_unit,'(A,I0,A,I0,A)') 'PACKING_DIAGNOSTICS precision=',                                        &
                PRECISION(0.0_packing_reference_kind),' working_precision=',PRECISION(0.0_wp),                         &
                ' uniform profiles only; no limiting'
        END IF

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
    !> @details Deallocate owned schedule, worker-local scratch, failure records,
    !> inventory diagnostics, sparse bed rates and deposit worksets when allocated.
    !> Reset executor activation flags and counts; canonical material coefficients
    !> and simulation-owned state are not deallocated here.
    !> @param[in,out] executor Lie executor to reset.
    SUBROUTINE finalize_lie_source_executor(executor)

        !> Lie executor to reset.
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor
        IF (ALLOCATED(executor%budget_cell)) DEALLOCATE(executor%budget_cell,executor%budget_solid)
        IF (ALLOCATED(executor%budget_ground)) DEALLOCATE(executor%budget_ground)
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
        executor%packing_diagnostics=.FALSE.
        executor%newton_witness=.FALSE.
        executor%reject_active=.FALSE.
        executor%reject_group=-1
        executor%bed_group_id=-1
        executor%initialized=.FALSE.
        IF (ALLOCATED(executor%deposit_cells)) DEALLOCATE(executor%deposit_cells,executor%deposit_trial)
        executor%deposit_count=0
    END SUBROUTINE finalize_lie_source_executor

    !> @brief Rebuild the deposit workset once from the canonical initial or restarted inventory.
    !> @details Scan the grid in global cell order. Reject nonfinite or negative
    !> thickness/energy and inconsistent wetness between these two inventories.
    !> Record each positive deposit depth in a compact list and allocate trial
    !> scratch by global cell index. No mobile wetness requirement is imposed.
    !> @param[in,out] this Lie executor owning only the derived index list and trial scratch.
    !> @param[in] state Canonical initialized substrate inventory.
    SUBROUTINE initialize_deposit_workset(this,state)
        USE state_fields, ONLY : finite_real_value

        !> Lie executor owning only the derived index list and trial scratch.
        CLASS(lie_source_executor_type), INTENT(INOUT) :: this

        !> Canonical initialized substrate inventory.
        CLASS(state_type), INTENT(IN) :: state

        !> Flattened computational-grid cell index.
        INTEGER :: cell

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Number of cells in the computational grid.
        INTEGER :: ncells

        !> Current immobile lava thickness [m].
        REAL(wp) :: depth

        !> Current immobile lava sensible energy per horizontal area [J/m2].
        REAL(wp) :: energy

        IF (ALLOCATED(this%deposit_cells)) DEALLOCATE(this%deposit_cells,this%deposit_trial)
        ncells=comp_cells_x*comp_cells_y
        ALLOCATE(this%deposit_cells(ncells),this%deposit_trial(ncells))
        this%deposit_count=0

        ! Validate the canonical depth/energy pair and collect occupied deposit cells.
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
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction_budget,eval_source_implicit_real
        USE solid_transport_parameters_2d, ONLY : rho_s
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
        !> Compile-time switch selecting the inventory-ledger specialization.
        LOGICAL, PARAMETER :: record_inventory=.FALSE.

        !> Disassociated ledger pointer in the non-budget specialization.
        TYPE(conservation_budget_type), POINTER :: budget=>NULL()
        INCLUDE 'inc/lie_source_executor_body.inc'
    END SUBROUTINE execute_lie_source_groups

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
    !> @param[in,out] budget Cumulative physical source ledger, updated only after success.
    SUBROUTINE execute_lie_source_groups_budget(executor,state,q,qp,time_step,domain,stochastic_values,                &
        step_start_time,q_original,qp_original,step_failed,failure_message,thermal,rheology,pore_pressure,pore_cache, &
        mass_config,transport_stochastic,pore_enabled,stochastic_enabled,stochastic_values_l2,budget)
        USE geometry_2d, ONLY : B_prime_x_geom, B_prime_y_geom, B_second_xx_geom, B_second_xy_geom,                    &
            B_second_yy_geom, grav_coeff, apply_local_bed_rate, B_vertex,        &
            B_zone, cell_source_fractions, cell_fissure_fractions, cell_arc_perim, cell_arc_n_x, cell_arc_n_y, dx,     &
            dy
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction, eval_source_analytic,source_cell_context_type
        USE source_terms_2d, ONLY : assemble_lie_explicit_transaction_budget,eval_source_implicit_real
        USE solid_transport_parameters_2d, ONLY : rho_s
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
        !> Compile-time switch selecting the inventory-ledger specialization.
        LOGICAL, PARAMETER :: record_inventory=.TRUE.

        !> Cumulative physical source ledger, updated only after success.
        TYPE(conservation_budget_type), INTENT(INOUT) :: budget
        INCLUDE 'inc/lie_source_executor_body.inc'
    END SUBROUTINE execute_lie_source_groups_budget

    !> @brief Report cell-major sweep wall time and per-group summed thread times.
    !> @details Group times are summed thread CPU-like times, not wall-clock durations.
    !>          The balance metric uses instrumented cell times, excluding early-skipped
    !>          cells, team launch and barriers; it is not end-to-end OpenMP efficiency.
    SUBROUTINE report_lie_source_profile()

        !> Index of a profiled source group.
        INTEGER :: n

        !> Ratio of worker computation time to the measured worker balance capacity [-].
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
