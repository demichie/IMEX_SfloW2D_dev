!> @file lie_source_executor_body.inc
!> @brief Shared Lie executor, specialized at compile time for optional source ledger collection.
!> @details Included by execute_lie_source_groups and its budget specialization.
!> Both use the same physical update and acceptance order; record_inventory
!> selects additional ledger bookkeeping at compile time. Inputs are the
!> validated schedule, frozen geometry/configuration, pre-spatial snapshots
!> and post-spatial trial fields. Each OpenMP worker owns one cell at a time
!> and processes groups sequentially using worker-local REAL/COMPLEX scratch.
!> Group zero evaluates rates on the original state but limits and applies them
!> to the current recipient; later groups use the latest accepted local state.
!> Explicit exchanges track mobile/substrate inventories together; paired
!> interlayer laws operate on both layers, while Newton and analytic groups
!> use their dedicated integrators. Buoyancy removal and final admissibility
!> checks precede publication of the local trial state. A separate deposit
!> workset advances immobile thermal energy even without mobile lava.
!> Geometry changes are deferred until after the sweep. Failures are reported
!> to the caller for fatal termination, not a recoverable global rollback.
!> Optional budgets use fixed-order reductions after successful checks.
        !> Configured Lie groups and reusable work arrays.
        TYPE(lie_source_executor_type), INTENT(INOUT) :: executor

        !> Owns substrate inventories and aggregate fields.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Worker-local geometry and thermal contact supplied to the source kernels.
        TYPE(source_cell_context_type) :: cell_context

        !> Immutable thermal configurations indexed by layer.
        TYPE(thermal_config_type), INTENT(IN) :: thermal(:)

        !> Immutable rheology configurations indexed by layer.
        TYPE(rheology_config_type), INTENT(IN) :: rheology(:)

        !> Immutable Darcy configurations indexed by layer.
        TYPE(pore_pressure_config_type), INTENT(IN) :: pore_pressure(:)

        !> Derived Pascal coefficients indexed by layer.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_cache(:)

        !> Immutable mass-exchange closures indexed by layer.
        TYPE(mass_exchange_config_type), INTENT(IN) :: mass_config(:)

        !> Layer-specific stochastic transport switches.
        LOGICAL, INTENT(IN) :: transport_stochastic(:)

        !> Layer-specific pore pressure switches.
        LOGICAL, INTENT(IN) :: pore_enabled(:)

        !> Layer-specific stochastic rheology switches.
        LOGICAL, INTENT(IN) :: stochastic_enabled(:)

        !> Conservative candidates (component,layer,x-cell,y-cell).
        REAL(wp), INTENT(INOUT) :: q(n_vars,n_layers,comp_cells_x,comp_cells_y)

        !> Primitive candidates (component,layer,x-cell,y-cell).
        REAL(wp), INTENT(INOUT) :: qp(n_vars,n_layers,comp_cells_x,comp_cells_y)

        !> Positive Lie substep duration [s].
        REAL(wp), INTENT(IN) :: time_step

        !> Active cell list and per-cell coordinate lookup.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Optional stochastic cell samples.
        REAL(wp), INTENT(IN), OPTIONAL :: stochastic_values(:,:)

        !> Optional independent upper-layer effective OU field.
        REAL(wp), INTENT(IN), OPTIONAL :: stochastic_values_l2(:,:)

        !> Optional beginning time for time-dependent sources [s].
        REAL(wp), INTENT(IN), OPTIONAL :: step_start_time

        !> Pre-spatial conservative snapshot (read-only).
        REAL(wp), INTENT(IN) :: q_original(n_vars,n_layers,comp_cells_x,comp_cells_y)

        !> Pre-spatial primitive snapshot (read-only).
        REAL(wp), INTENT(IN) :: qp_original(n_vars,n_layers,comp_cells_x,comp_cells_y)

        !> True when candidate group state is rejected.
        LOGICAL, INTENT(OUT) :: step_failed

        !> Optional diagnostic describing rejected group.
        CHARACTER(LEN=*), INTENT(OUT), OPTIONAL :: failure_message

        !> Primitive evaluation state: pre-spatial for group zero, current accepted candidate
        !> otherwise.
        REAL(wp) :: qp_eval(n_vars)

        !> Candidate conservative state before local acceptance.
        REAL(wp) :: q_candidate(n_vars)

        !> Primitive map of the candidate conservative state.
        REAL(wp) :: qp_candidate(n_vars)

        !> Current accepted cell-local conservative state for this layer.
        REAL(wp) :: q_local(n_vars)

        !> Current accepted cell-local primitive state for this layer.
        REAL(wp) :: qp_local(n_vars)

        !> Cell-local conservative candidate for each mobile layer.
        REAL(wp) :: q_layers(n_vars,n_layers)

        !> Cell-local primitive candidate for each mobile layer.
        REAL(wp) :: qp_layers(n_vars,n_layers)

        !> Conservative state of both layers before the diagnostic source group.
        REAL(wp) :: packing_q0(n_vars,n_layers)

        !> Primitive state of both layers before the diagnostic source group.
        REAL(wp) :: packing_qp0(n_vars,n_layers)

        !> Public source group identifier retained for packing diagnostics.
        INTEGER :: packing_group

        !> Schedule entry index retained for packing diagnostics.
        INTEGER :: packing_group_index

        !> Upper-layer conservative candidate receiving the paired Darcy gas transfer.
        REAL(wp) :: darcy_l2_q(n_vars)

        !> Primitive map of the upper-layer Darcy recipient candidate.
        REAL(wp) :: darcy_l2_qp(n_vars)

        !> Current layer wetness and exposure/contact classification.
        TYPE(layer_contacts_type) :: contacts

        !> Whether layer contact classification accepted the current depths.
        LOGICAL :: contacts_valid

        !> Current cell-local cumulative solid deposition inventory by class.
        REAL(wp) :: deposit_local(n_solid)

        !> Current cell-local cumulative solid erosion inventory by class.
        REAL(wp) :: erosion_local(n_solid)

        !> Current available erodible solid inventory by class.
        REAL(wp) :: erodible_local(n_solid)

        !> Current immobile lava thickness [m].
        REAL(wp) :: lava_local

        !> Candidate cumulative solid deposition inventory by class.
        REAL(wp) :: deposit_candidate(n_solid)

        !> Candidate cumulative solid erosion inventory by class.
        REAL(wp) :: erosion_candidate(n_solid)

        !> Candidate available erodible inventory by class.
        REAL(wp) :: erodible_candidate(n_solid)

        !> Candidate immobile lava thickness [m].
        REAL(wp) :: lava_candidate

        !> Current immobile lava sensible energy per horizontal area [J/m2].
        REAL(wp) :: lava_energy_local

        !> Candidate immobile lava sensible energy per horizontal area [J/m2].
        REAL(wp) :: lava_energy_candidate

        !> Integrated change in immobile lava thickness [m].
        REAL(wp) :: lava_depth_increment

        !> Integrated energy added with deposited lava [J/m2].
        REAL(wp) :: lava_energy_increment

        !> Integrated basal heat increment of the mobile lava during the cell sweep [J/m2].
        REAL(wp) :: basal_energy

        !> Mean mobile lava temperature used in the independent deposit validation [K].
        REAL(wp) :: T_mobile

        !> Accumulated internal conductive heat transferred into the immobile lava [J/m2].
        REAL(wp) :: deposit_heat

        !> Mean immobile lava temperature [K].
        REAL(wp) :: deposit_temperature

        !> Mobile lava thickness used during the independent deposit advance [m].
        REAL(wp) :: h_mobile

        !> Candidate immobile lava sensible energy after thermal advance [J/m2].
        REAL(wp) :: energy_dep_after

        !> Integrated conductive heat lost to the ground [J/m2].
        REAL(wp) :: ground_loss

        !> Flattened computational-grid cell index.
        INTEGER :: global_cell

        !> Entry index in the independent immobile-deposit worklist.
        INTEGER :: deposit_index

        !> Number of entries in the trial deposit worklist.
        INTEGER :: trial_deposit_count

        !> Smallest flattened grid index of a rejected deposit thermal candidate.
        INTEGER :: deposit_failure

        !> Failure stage of the current deposit thermal update.
        INTEGER :: deposit_status

        !> Failure stage associated with the selected deposit witness.
        INTEGER :: deposit_failure_stage
        ! Failure-only witness: mobile depth, deposit depth, entry heat, accepted internal heat,
        ! returned energy and integrated ground loss of the first rejected deposit cell.
        !> Six physical quantities capturing the first rejected deposit thermal candidate.
        REAL(wp) :: deposit_witness(6)

        !> Thermal rate returned by the candidate mobile/deposit profile evaluation [W/m2].
        REAL(wp) :: deposit_profile_rate

        !> Whether the selected lava closure requires the analytic thermal path.
        LOGICAL :: analytic_lava

        !> Combined conservative source rate in equation order.
        REAL(wp) :: total_rate(n_eqns)

        !> Mean conservative rate produced by the selected analytic substep.
        REAL(wp) :: analytic_rate(n_eqns)

        !> Conservative input retained for the analytic substep.
        REAL(wp) :: analytic_input(n_vars), analytic_momentum(2)

        !> Beginning time used for time-dependent sources [s].
        REAL(wp) :: source_time

        !> Cell-local frozen stochastic rheology sample [-].
        REAL(wp) :: noise

        !> Whether the current cell executed a mass-exchange update.
        LOGICAL :: cell_has_exchange

        !> Acceptance status of the current local calculation.
        LOGICAL :: ok

        !> Whether the current cell has a rejected source update.
        LOGICAL :: failed

        !> Whether the local substrate update was accepted.
        LOGICAL :: bed_accepted

        !> Whether the conservative/primitive conversion accepted the state.
        LOGICAL :: conversion_ok

        !> Whether the current cell has an updated local state.
        LOGICAL :: cell_updated

        !> Whether Darcy gas loss is routed to the upper layer.
        LOGICAL :: darcy_pair

        !> Index in the ordered Lie schedule.
        INTEGER :: group_index

        !> Entry index in the active mobile-cell worklist.
        INTEGER :: cell

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Status code returned by the current operation.
        INTEGER :: status

        !> Number of Newton iterations attempted for the current group.
        INTEGER :: iterations

        !> Dense linear solve status returned by Newton.
        INTEGER :: linear_info

        !> Minimum active-worklist index of a rejected cell.
        INTEGER :: first_failure

        !> Mobile layer index.
        INTEGER :: layer

        !> Minimum x index of a changed substrate cell.
        INTEGER :: changed_jmin

        !> Maximum x index of a changed substrate cell.
        INTEGER :: changed_jmax

        !> Minimum y index of a changed substrate cell.
        INTEGER :: changed_kmin

        !> Maximum y index of a changed substrate cell.
        INTEGER :: changed_kmax

        !> Failure category of the current cell-local update.
        INTEGER :: cell_error

        !> Additional numerical failure status of the current cell.
        INTEGER :: cell_detail

        !> Newton iteration count associated with the current cell status.
        INTEGER :: cell_iterations

        !> Public source group associated with the current cell status.
        INTEGER :: cell_group
        ! Retain only the earliest invalid substrate candidate across OpenMP workers.
        ! Species columns: deposit, erosion, erodible; rates: deposition, erosion.
        !> Earliest active-worklist index with a rejected substrate candidate.
        INTEGER :: substrate_witness_cell

        !> Source group associated with the selected substrate witness.
        INTEGER :: substrate_witness_group

        !> Pre-update deposit, erosion and erodible inventories by class and column.
        REAL(wp) :: substrate_witness_before(n_solid,3)

        !> Candidate deposit, erosion and erodible inventories by class and column.
        REAL(wp) :: substrate_witness_after(n_solid,3)

        !> Deposition and erosion rates of the rejected candidate, by class.
        REAL(wp) :: substrate_witness_rates(n_solid,2)

        !> Lava inventory quantities retained for the selected substrate witness.
        REAL(wp) :: substrate_witness_lava(3)

        !> Mixture areal mass of the rejected conservative candidate [kg/m2].
        REAL(wp) :: cell_mass

        !> Sum of solid-class areal masses in the rejected candidate [kg/m2].
        REAL(wp) :: cell_components
        ! Capture the exact entry state of the first rejected Newton group.
        !> Earliest active-worklist index with a rejected Newton group.
        INTEGER :: newton_failure_cell

        !> Source group associated with the selected Newton witness.
        INTEGER :: newton_failure_group

        !> Mobile layer associated with the selected Newton witness.
        INTEGER :: newton_failure_layer

        !> Linear-system status of the selected Newton witness.
        INTEGER :: newton_failure_info

        !> Iteration count of the selected Newton witness.
        INTEGER :: newton_failure_iterations

        !> Whether the selected Newton failure occurred during line search.
        LOGICAL :: newton_failure_search

        !> Diagnostic from the current Newton group.
        CHARACTER(96) :: newton_reason

        !> Diagnostic retained for the selected Newton witness.
        CHARACTER(96) :: newton_failure_reason

        !> Conservative group entry state retained for the Newton witness.
        REAL(wp) :: newton_failure_q(n_vars)

        !> Primitive group entry state retained for the Newton witness.
        REAL(wp) :: newton_failure_qp(n_vars)

        !> Frozen source context retained for the Newton witness.
        TYPE(source_cell_context_type) :: newton_failure_context

        !> Reduced gravity of the accepted primitive state [m/s2].
        REAL(wp) :: g_prime

        !> Bulk density of the accepted primitive state [kg/m3].
        REAL(wp) :: rho_m

        !> Whether the accepted state satisfies the configured buoyancy-removal condition.
        LOGICAL :: remove_buoyant
        ! Profiling counters are thread-owned: no atomics inside the cell loop.
        !> Accumulated elapsed group-evaluation time per group and worker [s].
        REAL(wp), ALLOCATABLE :: thread_group(:,:)

        !> Accumulated physical-kernel time per group and worker [s].
        REAL(wp), ALLOCATABLE :: thread_physics(:,:)

        !> Accumulated cell-sweep computation time per worker [s].
        REAL(wp), ALLOCATABLE :: thread_cell(:)

        !> Number of evaluations per source group and worker.
        INTEGER, ALLOCATABLE :: thread_evaluations(:,:)

        !> Number of available OpenMP worker slots.
        INTEGER :: nthreads

        !> One-based index of the current worker's scratch and timing storage.
        INTEGER :: tid

        !> System-clock reading at entry to the local cell work.
        INTEGER(KIND=8) :: cell_tick

        !> System-clock reading at entry to a source group.
        INTEGER(KIND=8) :: group_tick

        !> System-clock reading at entry to a physical-kernel evaluation.
        INTEGER(KIND=8) :: physical_tick

        !> System-clock reading at completion of a timed local operation.
        INTEGER(KIND=8) :: profile_tock

        !> System-clock ticks per second for local profiling.
        INTEGER(KIND=8) :: physical_tick_rate

        !> Description of the current source-evaluation stage for diagnostics.
        CHARACTER(LEN=96) :: context

        !> Diagnostic returned to the caller when a local update fails.
        CHARACTER(LEN=256) :: failure_reason

        !> System-clock reading at the start of the timed block.
        INTEGER :: tick

        !> System-clock reading at the end of the timed block.
        INTEGER :: tock

        !> System-clock ticks per second for executor wall timing.
        INTEGER :: clock_rate
        ! Diagnostic scratch is private to the worker in the specialized path.
        !> Integrated injection mass/energy, atmospheric heat and basal heat ledger entries.
        REAL(wp) :: source_parts(4)

        !> Lower-layer inventory components retained before the paired update.
        REAL(wp) :: pair_before(2)

        !> Integrated conservative change of the selected ledger components.
        REAL(wp) :: budget_increment(2)

        !> Thermal ledger rates, subsequently multiplied by the substep duration.
        REAL(wp) :: budget_rate(2)

        !> Conservative equation indices selected for the mass and energy ledger.
        INTEGER :: budget_equations(2)

        !> Ledger category or component selected for the current update.
        INTEGER :: budget_index

        !> Whether the diagnostic rate evaluation accepted its input.
        LOGICAL :: diagnostic_ok

        IF (.NOT.executor%initialized) CALL fatal_error('Lie source executor not initialized')
        ! Reset only per-step results and accumulators; never rebuild metadata.
        step_failed=.FALSE.
        failure_reason=''
        IF (PRESENT(failure_message)) failure_message=''
        source_time=0.0_wp
        IF (PRESENT(step_start_time)) source_time=step_start_time
        IF (time_step<=0.0_wp) CALL fatal_error('nonpositive time interval')
        analytic_lava=layer_profiles(1)%analytic_lava
        trial_deposit_count=0

        ! Allocate diagnostic-only cell ledgers; the non-budget specialization
        ! does not need these arrays or their initialization.
        IF (record_inventory) THEN
            budget_equations=[idx_totMassEqn,idx_engyEqn]
            IF (ALLOCATED(executor%budget_cell)) THEN
                IF (SIZE(executor%budget_cell,4)<domain%solve_cells)                                                   &
                    DEALLOCATE(executor%budget_cell,executor%budget_solid)
            END IF
            IF (.NOT.ALLOCATED(executor%budget_cell)) THEN
                ALLOCATE(executor%budget_cell(2,BUDGET_SOURCE_COUNT,n_layers,domain%solve_cells),                      &
                    executor%budget_solid(2,n_layers,domain%solve_cells))
            END IF
            executor%budget_cell(:,:,:,1:domain%solve_cells)=0.0_wp
            executor%budget_solid(:,:,1:domain%solve_cells)=0.0_wp
        END IF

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
                IF (pore_pressure(layer)%N_inh<0) CALL fatal_error('negative Darcy inhibition order')
            END IF
        END DO
        ! Count scheduled nonempty groups once per instrumented timestep.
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
                ALLOCATE(executor%interlayer_physical_scratch(2,nthreads))
            DO tid=1,nthreads
                DO layer=1,2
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
        !$OMP& PRIVATE(cell,j,k,group_index,qp_eval,q_candidate,qp_candidate,                                          &
        !$OMP& q_local,qp_local,q_layers,qp_layers,darcy_l2_q,darcy_l2_qp,darcy_pair, &
        !$OMP& layer,contacts,contacts_valid,                                    &
        !$OMP& deposit_local,erosion_local,erodible_local,lava_local,lava_energy_local,                            &
        !$OMP& deposit_candidate,erosion_candidate,erodible_candidate,lava_candidate,lava_energy_candidate, &
        !$OMP& total_rate,global_cell,basal_energy,deposit_heat,deposit_temperature,lava_depth_increment,              &
        !$OMP& lava_energy_increment,                                                                                  &
        !$OMP& analytic_rate,analytic_input,analytic_momentum,noise,cell_context,                                           &
        !$OMP& cell_has_exchange,ok,failed,conversion_ok,status,iterations,linear_info,context,newton_reason,          &
        !$OMP& cell_error,cell_updated,cell_detail,cell_iterations,cell_group,cell_mass,cell_components,              &
        !$OMP& g_prime,rho_m,remove_buoyant,tid,                                                                       &
        !$OMP& cell_tick,group_tick,                                                                                 &
        !$OMP& physical_tick,profile_tock,physical_tick_rate,source_parts,pair_before,                                 &
        !$OMP& budget_increment,budget_rate,diagnostic_ok,budget_index)                                                &
        !$OMP& PRIVATE(packing_q0,packing_qp0,packing_group,packing_group_index) &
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
            packing_group_index=0

            group_loop: DO group_index=1,SIZE(executor%groups)
                IF (SIZE(executor%groups(group_index)%source_names)==0) CYCLE group_loop

                IF (executor%packing_diagnostics) THEN
                    IF (packing_group_index>0) THEN
                        CALL report_packing_group(source_time,time_step,j,k,packing_group,packing_group_index,         &
                            packing_q0,packing_qp0,q_layers,qp_layers,.FALSE.)
                    END IF

                    packing_q0=q_layers
                    packing_qp0=qp_layers
                    packing_group=executor%groups(group_index)%id
                    packing_group_index=group_index
                END IF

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
                    IF (record_inventory) pair_before=q_layers(budget_equations,1)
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
                    IF (record_inventory) THEN
                        ! One signed paired transfer, rather than independently booking both recipients.
                        budget_increment=q_layers(budget_equations,1)-pair_before
                        executor%budget_cell(:,BUDGET_INTERLAYER,1,cell)=                                              &
                            executor%budget_cell(:,BUDGET_INTERLAYER,1,cell)+budget_increment
                        executor%budget_cell(:,BUDGET_INTERLAYER,2,cell)=                                              &
                            executor%budget_cell(:,BUDGET_INTERLAYER,2,cell)-budget_increment
                    END IF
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
                    CALL evaluate_density_from_qp(qp_local,rho_m,g_prime,conversion_ok,remove_buoyant)
                    IF (.NOT.conversion_ok) THEN
                        cell_error=15
                        EXIT group_loop
                    END IF
                    IF (remove_buoyant) THEN
                        IF (executor%diagnostics_enabled .AND. cell_arc_perim(j,k)>0.0_wp) THEN
                            executor%pre_buoyancy_mass(cell)=q_local(idx_totMassEqn)
                            executor%pre_buoyancy_solids(cell)=SUM(q_local(idx_solidEqn_first:idx_solidEqn_last))
                            executor%buoyancy_reduced_gravity(cell)=g_prime
                        END IF
                        IF (record_inventory) THEN
                            executor%budget_cell(:,BUDGET_BUOYANCY,layer,cell)=                                        &
                                executor%budget_cell(:,BUDGET_BUOYANCY,layer,cell)-q_local(budget_equations)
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
                    qp_eval=qp_original(:,layer,j,k)
                ELSE
                    qp_eval=qp_local
                END IF
                ! Curvature and deposition cannot create flow in a dry input cell.
                ! Do not skip groups containing injection or other dry-cell sources.
                IF (executor%dry_noop_group(group_index)) THEN
                    IF (qp_eval(idx_h)<=0.0_wp) CYCLE group_loop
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
                    IF (record_inventory) THEN
                        CALL assemble_lie_explicit_transaction_budget(qp_eval, q_local(1:n_eqns), time_step,           &
                            source_time,                                                                               &
                            executor%groups(group_index), erodible_local, total_rate,                                  &
                            executor%source_transfers(tid),cell_has_exchange,ok,                                       &
                            noise, B_zone(j,k), cell_context, cell_source_fractions(j,k),                              &
                            cell_fissure_fractions(j,k,:),cell_arc_perim(j,k),cell_arc_n_x(j,k),                       &
                            cell_arc_n_y(j,k),dx*dy,                                                                   &
                            executor%non_exchange_mask(group_index),executor%exchange_group(group_index),              &
                            executor%source_physical_scratch(tid),executor%source_exchange_scratch(tid),               &
                            q_original(1:n_eqns,layer,j,k),executor%injection_materials,                               &
                            thermal(layer),rheology(layer),mass_config(layer),                                         &
                            transport_stochastic(layer),pore_enabled(layer),stochastic_enabled(layer),                 &
                            n_layers==1 .OR. contacts%terrain_exposed(layer),                                          &
                            n_layers==1 .OR. contacts%atmosphere_exposed(layer),basal_energy=basal_energy,             &
                            q_after=q_candidate(1:n_eqns),lava_depth_increment=lava_depth_increment,                   &
                            lava_energy_increment=lava_energy_increment,source_parts=source_parts)
                    ELSE
                        CALL assemble_lie_explicit_transaction(qp_eval, q_local(1:n_eqns), time_step, source_time,     &
                            executor%groups(group_index), erodible_local, total_rate,                                  &
                            executor%source_transfers(tid),cell_has_exchange,ok,                                       &
                            noise, B_zone(j,k), cell_context, cell_source_fractions(j,k),                              &
                            cell_fissure_fractions(j,k,:),cell_arc_perim(j,k),cell_arc_n_x(j,k),                       &
                            cell_arc_n_y(j,k),dx*dy,                                                                   &
                            executor%non_exchange_mask(group_index),executor%exchange_group(group_index),              &
                            executor%source_physical_scratch(tid),executor%source_exchange_scratch(tid),               &
                            q_original(1:n_eqns,layer,j,k),executor%injection_materials,                               &
                            thermal(layer),rheology(layer),mass_config(layer),                                         &
                            transport_stochastic(layer),pore_enabled(layer),stochastic_enabled(layer),                 &
                            n_layers==1 .OR. contacts%terrain_exposed(layer),                                          &
                            n_layers==1 .OR. contacts%atmosphere_exposed(layer),basal_energy=basal_energy,             &
                            q_after=q_candidate(1:n_eqns),lava_depth_increment=lava_depth_increment,                   &
                            lava_energy_increment=lava_energy_increment)
                    END IF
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

                    ! All current isolated explicit rheologies are radial.
                    ! Group zero evaluates rates at the pre-spatial state, so
                    ! projecting its post-spatial recipient would also affect transport.
                    IF (executor%groups(group_index)%id>0 .AND. &
                        executor%groups(group_index)%rheology_id>RHEOLOGY_ID_NONE .AND. &
                        .NOT.constant_drag(executor%groups(group_index)%rheology_id) .AND. &
                        SIZE(executor%groups(group_index)%source_names)==1) THEN
                        CALL stop_radial_drag(q_local(idx_uEqn:idx_vEqn), &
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
                            !$OMP CRITICAL(lie_substrate_witness)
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
                            !$OMP END CRITICAL(lie_substrate_witness)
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
                    IF (record_inventory) THEN
                        executor%budget_cell(:,BUDGET_INJECTION,layer,cell)=                                           &
                            executor%budget_cell(:,BUDGET_INJECTION,layer,cell)+source_parts(1:2)
                        executor%budget_cell(2,BUDGET_ATMOSPHERE,layer,cell)=                                          &
                            executor%budget_cell(2,BUDGET_ATMOSPHERE,layer,cell)+source_parts(3)
                        budget_index=BUDGET_GROUND
                        IF (analytic_lava .AND. cell_context%deposit_depth>0.0_wp)                                     &
                            budget_index=BUDGET_DEPOSIT_CONTACT
                        executor%budget_cell(2,budget_index,layer,cell)=                                               &
                            executor%budget_cell(2,budget_index,layer,cell)+source_parts(4)

                        IF (executor%exchange_group(group_index)) THEN
                            budget_increment=0.0_wp
                            IF (lava_depth_increment/=0.0_wp) budget_increment(1)=-rho_l*lava_depth_increment
                            budget_increment(2)=-lava_energy_increment
                            executor%budget_cell(:,BUDGET_LAVA_DEPOSITION,layer,cell)=                                 &
                                executor%budget_cell(:,BUDGET_LAVA_DEPOSITION,layer,cell)+budget_increment

                            ! All other granular/carrier exchanges use the final limited rate record.
                            IF (IAND(executor%groups(group_index)%source_mask,                                         &
                                ISHFT(IBITS(NOT(0),0,SOURCE_ID_EXCHANGE_VAPORIZATION-                                  &
                                SOURCE_ID_EXCHANGE_LAVA_DEPOSITION),SOURCE_ID_EXCHANGE_LAVA_DEPOSITION))/=0) THEN
                                executor%budget_cell(:,BUDGET_EXCHANGE,layer,cell)=                                    &
                                    executor%budget_cell(:,BUDGET_EXCHANGE,layer,cell)+time_step*                      &
                                    [executor%source_transfers(tid)%mixture_mass_rate,                                 &
                                    executor%source_transfers(tid)%energy_rate]-budget_increment
                            END IF

                            IF (n_solid>0) THEN
                                executor%budget_solid(:,layer,cell)=executor%budget_solid(:,layer,cell)+time_step*     &
                                    [DOT_PRODUCT(rho_s,executor%source_transfers(tid)%solid_deposition_rate),          &
                                    DOT_PRODUCT(rho_s,executor%source_transfers(tid)%solid_erosion_rate)]
                            END IF
                        END IF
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
                        pore_enabled(layer),stochastic_enabled(layer),analytic_momentum)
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

                    ! Avoid losing an exact stop through the rate round trip.
                    ! Group zero applies a pre-spatial increment to a different recipient.
                    IF (executor%groups(group_index)%id>0 .AND. &
                        executor%groups(group_index)%rheology_id>RHEOLOGY_ID_NONE) &
                        q_candidate(idx_uEqn:idx_vEqn)=analytic_momentum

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
                        !$OMP CRITICAL(lie_newton_failure)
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
                        !$OMP END CRITICAL(lie_newton_failure)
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

                IF (record_inventory) THEN
                    IF (executor%groups(group_index)%thermal_active) THEN
                        budget_rate=0.0_wp
                        IF (executor%groups(group_index)%method==SOURCE_METHOD_NEWTON .AND.                            &
                            q_candidate(idx_totMassEqn)>0.0_wp) THEN
                            IF (layer_profiles(layer)%analytic_lava) THEN
                                ! Evaluate external rates at the accepted backward-Euler state.
                                ! Split them before summation, retaining the actual paired deposit input below.
                                ASSOCIATE (profile=>layer_profiles(layer))
                                    CALL eval_lava_thermal_rate(q_candidate(idx_totMassEqn)/rho_l,                     &
                                        q_candidate(idx_engyEqn)/(q_candidate(idx_totMassEqn)*sp_heat_l),              &
                                        cell_context%deposit_depth,cell_context%deposit_temperature,                   &
                                        thermal(layer),substrate,profile%h_min,profile%h_max,                          &
                                        profile%transition_ratio,T_ambient,                                            &
                                        BTEST(executor%groups(group_index)%source_mask,                                &
                                            SOURCE_ID_THERMAL_COOLING-1) .AND. cell_context%atmosphere_exposed,        &
                                        .FALSE.,budget_rate(1),diagnostic_ok,source_cell=cell_context%source_cell)
                                    IF (.NOT.diagnostic_ok) CALL fatal_error('Invalid diagnostic atmospheric rate')
                                    CALL eval_lava_thermal_rate(q_candidate(idx_totMassEqn)/rho_l,                     &
                                        q_candidate(idx_engyEqn)/(q_candidate(idx_totMassEqn)*sp_heat_l),              &
                                        cell_context%deposit_depth,cell_context%deposit_temperature,                   &
                                        thermal(layer),substrate,profile%h_min,profile%h_max,                          &
                                        profile%transition_ratio,T_ambient,.FALSE.,                                    &
                                        BTEST(executor%groups(group_index)%source_mask,                                &
                                            SOURCE_ID_THERMAL_BASAL_CONDUCTION-1) .AND. cell_context%terrain_exposed,  &
                                        budget_rate(2),diagnostic_ok,source_cell=cell_context%source_cell)
                                    IF (.NOT.diagnostic_ok) CALL fatal_error('Invalid diagnostic basal rate')
                                END ASSOCIATE
                                budget_rate=time_step*budget_rate
                            ELSE
                                CALL eval_source_implicit_real(cell_context%Bprime_x,cell_context%Bprime_y,noise,      &
                                    q_candidate,total_rate,executor%groups(group_index),accepted=diagnostic_ok,        &
                                    thermal=thermal(layer),rheology=rheology(layer),                                   &
                                    stochastic_enabled=stochastic_enabled(layer),context=cell_context)
                                IF (.NOT.diagnostic_ok) CALL fatal_error('Invalid diagnostic implicit source rate')
                                budget_rate(1)=time_step*total_rate(idx_engyEqn)
                            END IF
                        ELSE IF (executor%groups(group_index)%method==SOURCE_METHOD_ANALYTIC) THEN
                            IF (BTEST(executor%groups(group_index)%source_mask,SOURCE_ID_THERMAL_COOLING-1))           &
                                budget_rate(1)=time_step*analytic_rate(idx_engyEqn)
                            IF (BTEST(executor%groups(group_index)%source_mask,                                        &
                                SOURCE_ID_THERMAL_BASAL_CONDUCTION-1))                                                 &
                                budget_rate(2)=time_step*analytic_rate(idx_engyEqn)
                        END IF

                        budget_index=BUDGET_GROUND
                        IF (analytic_lava .AND. cell_context%deposit_depth>0.0_wp .AND.                                &
                            cell_context%terrain_exposed .AND. .NOT.cell_context%source_cell .AND.                     &
                            BTEST(executor%groups(group_index)%source_mask,SOURCE_ID_THERMAL_BASAL_CONDUCTION-1)) THEN
                            budget_index=BUDGET_DEPOSIT_CONTACT
                            budget_rate(2)=basal_energy
                        END IF

                        executor%budget_cell(2,BUDGET_ATMOSPHERE,layer,cell)=                                          &
                            executor%budget_cell(2,BUDGET_ATMOSPHERE,layer,cell)+budget_rate(1)
                        executor%budget_cell(2,budget_index,layer,cell)=                                               &
                            executor%budget_cell(2,budget_index,layer,cell)+budget_rate(2)
                    ELSE IF (executor%groups(group_index)%method==SOURCE_METHOD_ANALYTIC) THEN
                        IF (ANY(executor%groups(group_index)%source_names=='pore_pressure_dissipation')) THEN
                            budget_increment=time_step*analytic_rate(budget_equations)
                            IF (darcy_pair) THEN
                                executor%budget_cell(:,BUDGET_INTERLAYER,layer,cell)=                                  &
                                    executor%budget_cell(:,BUDGET_INTERLAYER,layer,cell)+budget_increment
                                executor%budget_cell(:,BUDGET_INTERLAYER,2,cell)=                                      &
                                    executor%budget_cell(:,BUDGET_INTERLAYER,2,cell)-budget_increment
                            ELSE
                                executor%budget_cell(:,BUDGET_DARCY,layer,cell)=                                       &
                                    executor%budget_cell(:,BUDGET_DARCY,layer,cell)+budget_increment
                            END IF
                        END IF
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

            IF (executor%packing_diagnostics) THEN
                IF (packing_group_index>0) THEN
                    CALL report_packing_group(source_time,time_step,j,k,packing_group,packing_group_index,             &
                        packing_q0,packing_qp0,q_layers,qp_layers,cell_error/=0)
                END IF
            END IF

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
                CALL evaluate_density_from_qp(qp_local,rho_m,g_prime,conversion_ok,remove_buoyant)
                IF (.NOT.conversion_ok) THEN
                    cell_error=15
                ELSE
                    IF (executor%diagnostics_enabled .AND. cell_arc_perim(j,k)>0.0_wp) THEN
                        executor%pre_buoyancy_mass(cell)=q_local(idx_totMassEqn)
                        executor%pre_buoyancy_solids(cell)=SUM(q_local(idx_solidEqn_first:idx_solidEqn_last))
                        executor%buoyancy_reduced_gravity(cell)=g_prime
                    END IF
                    IF (remove_buoyant) THEN
                        IF (record_inventory) THEN
                            executor%budget_cell(:,BUDGET_BUOYANCY,layer,cell)=                                        &
                                executor%budget_cell(:,BUDGET_BUOYANCY,layer,cell)-q_local(budget_equations)
                        END IF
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
                'LIE_SOURCE_AUDIT t=',source_time, &
                ' injection_mass=',SUM(executor%injection_mass(1:domain%solve_cells)), &
                ' injection_solids=',SUM(executor%injection_solids(1:domain%solve_cells)), &
                ' after_exchange_mass=',SUM(executor%pre_buoyancy_mass(1:domain%solve_cells))
            WRITE(*,'(A,ES14.6,A,I0,A,I0)') &
                'LIE_SOURCE_AUDIT after_exchange_solids=', &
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
                failure_reason='non-finite source-group geometry'
            CASE(16)
                failure_reason='invalid candidate layer contacts'
            CASE(17)
                failure_reason='interlayer Lie source and method mismatch'
            CASE(22)
                failure_reason='paired analytic interlayer drag rejected'
            CASE(18)
                failure_reason='interlayer source or recipient physical state invalid'
            CASE(19:21)
                SELECT CASE(executor%failure_code(first_failure))
                CASE(19)
                    failure_reason='paired interlayer physical transfer rejected'
                CASE(20)
                    failure_reason='paired interlayer conservative state inadmissible'
                CASE(21)
                    failure_reason='paired interlayer thermodynamic candidate rejected'
                END SELECT
                j=domain%j_cent(first_failure)
                k=domain%k_cent(first_failure)
                WRITE(error_unit,'(A,2(I0,1X),A,ES24.16,A,ES24.16)')                                                   &
                    'INTERLAYER_FIRST_FAILURE cell=',j,k,' t=',source_time,' dt=',time_step
            CASE(2)
                failure_reason='non-finite source-group physical input'
            CASE(3)
                failure_reason='invalid substrate inventory before mass exchange'
            CASE(4)
                failure_reason='inconsistent cell exchange group metadata'
            CASE(5)
                failure_reason='physical source transaction rejected'
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0)') 'LIE_TRANSACTION cell=',j,k,                                 &
                        ' group=',executor%failure_group(first_failure)
                    WRITE(error_unit,'(A,ES24.16)') 'LIE_TRANSACTION dt=',time_step
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_TRANSACTION recipient=',                                &
                        executor%failure_reference(:,first_failure)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_TRANSACTION rate=',                                     &
                        executor%failure_rate(:,first_failure)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_TRANSACTION candidate=',                                &
                        executor%failure_candidate(:,first_failure)
                    IF (n_layers==1) THEN
                        WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_TRANSACTION preexisting=',                          &
                            q_original(1:n_eqns,1,j,k)
                    END IF
                    FLUSH(error_unit)
                END IF
            CASE(7)
                failure_reason='invalid candidate substrate inventory'
                ! The reduction selects the first failed worklist cell. Emit its
                ! exact pre-update and rejected post-update inventories serially.
                IF (substrate_witness_cell==first_failure) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0)') 'LIE_SUBSTRATE cell=',j,k, &
                        ' group=',substrate_witness_group
                    WRITE(error_unit,'(A,2(ES24.16,1X))') 'LIE_SUBSTRATE t,dt=',source_time,time_step
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE deposit_before=',substrate_witness_before(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE deposit_candidate=',substrate_witness_after(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE erosion_before=',substrate_witness_before(:,2)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE erosion_candidate=',substrate_witness_after(:,2)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE erodible_before=',substrate_witness_before(:,3)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE erodible_candidate=',substrate_witness_after(:,3)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE deposition_rate=',substrate_witness_rates(:,1)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') &
                        'LIE_SUBSTRATE erosion_rate=',substrate_witness_rates(:,2)
                    WRITE(error_unit,'(A,3(ES24.16,1X))') 'LIE_SUBSTRATE lava_before,candidate,rate=', &
                        substrate_witness_lava
                    FLUSH(error_unit)
                END IF
            CASE(8)
                failure_reason='explicit candidate conversion failed'
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(*,'(A,2(I0,1X),A,I0)') 'LIE_CONVERSION cell=',j,k, &
                        'group=',executor%failure_group(first_failure)
                    WRITE(*,'(A,ES24.16)') 'LIE_CONVERSION dt=',time_step
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_CONVERSION recipient=', &
                        executor%failure_reference(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_CONVERSION scaled_rate=', &
                        executor%failure_rate(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_CONVERSION candidate=', &
                        executor%failure_candidate(:,first_failure)
                    WRITE(*,'(A,ES24.16,A,ES24.16)') 'LIE_CONVERSION mass=', &
                        executor%failure_candidate(idx_totMassEqn,first_failure), &
                        ' energy=',executor%failure_candidate(idx_engyEqn,first_failure)
                END IF
            CASE(10)
                failure_reason='analytic source returned non-finite rate'
            CASE(12)
                failure_reason='invalid group method'
            CASE(13)
                failure_reason='inadmissible conservative source group state'
            CASE(14)
                failure_reason='source group conversion failed'
            CASE(6)
                IF (executor%diagnostics_enabled) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(failure_reason,'(A,I0,A,I0,A,I0,A,ES12.4,A,ES12.4)')                               &
                        'inadmissible source candidate group=',executor%failure_group(first_failure),           &
                        ' cell=',j,',',k,' mass=',executor%failure_mass(first_failure),                                &
                        ' components=',executor%failure_components(first_failure)
                    WRITE(*,'(A,2(I0,1X),A,I0)') 'LIE_BUDGET cell=',j,k, &
                        'group=',executor%failure_group(first_failure)
                    WRITE(*,'(A,ES24.16)') 'LIE_BUDGET dt=',time_step
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_BUDGET recipient=', &
                        executor%failure_reference(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_BUDGET scaled_rate=', &
                        executor%failure_rate(:,first_failure)
                    WRITE(*,'(A,*(ES24.16,1X))') 'LIE_BUDGET candidate=', &
                        executor%failure_candidate(:,first_failure)
                    WRITE(*,'(A,L1)') 'LIE_BUDGET reconstruction_match=', &
                        ALL(executor%failure_candidate(:,first_failure)== &
                        executor%failure_reference(:,first_failure)+ &
                        time_step*executor%failure_rate(:,first_failure))
                ELSE
                    failure_reason='inadmissible source candidate'
                END IF
            CASE(9)
                failure_reason='analytic source group failed'
                IF (executor%diagnostics_enabled) WRITE(failure_reason,'(A,I0)')                            &
                    'analytic group status ',executor%failure_detail(first_failure)
            CASE(11)
                failure_reason='Newton source group failed'
                IF (newton_failure_cell==first_failure) THEN
                    j=domain%j_cent(first_failure)
                    k=domain%k_cent(first_failure)
                    WRITE(error_unit,'(A,2(I0,1X),A,I0,A,I0)') 'LIE_NEWTON cell=',j,k,                                 &
                        ' group=',newton_failure_group,' layer=',newton_failure_layer
                    WRITE(error_unit,'(A,2(ES24.16,1X))') 'LIE_NEWTON t,dt=',source_time,time_step
                    WRITE(error_unit,'(A,I0,A,I0,A,L1)') 'LIE_NEWTON linear_info=',newton_failure_info,                &
                        ' iterations=',newton_failure_iterations,' line_search_failed=',newton_failure_search
                    WRITE(error_unit,'(A,A)') 'LIE_NEWTON reason=',TRIM(newton_failure_reason)
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_NEWTON q_entry=',newton_failure_q
                    WRITE(error_unit,'(A,*(ES24.16,1X))') 'LIE_NEWTON qp_entry=',newton_failure_qp
                    IF (analytic_lava) THEN
                        WRITE(error_unit,'(A,L1,A,2(ES24.16,1X))') 'LIE_NEWTON source_cell=',                          &
                            newton_failure_context%source_cell,' hd,Td=',                                              &
                            newton_failure_context%deposit_depth,newton_failure_context%deposit_temperature
                    END IF
                    FLUSH(error_unit)
                END IF
            CASE DEFAULT
                failure_reason='unknown cell failure'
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

            IF (record_inventory) THEN
                IF (ALLOCATED(executor%budget_ground)) THEN
                    IF (SIZE(executor%budget_ground)<trial_deposit_count) DEALLOCATE(executor%budget_ground)
                END IF
                IF (.NOT.ALLOCATED(executor%budget_ground)) ALLOCATE(executor%budget_ground(trial_deposit_count))
                executor%budget_ground(1:trial_deposit_count)=0.0_wp
            END IF

            !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC)                                                         &
            !$OMP& PRIVATE(deposit_index,global_cell,j,k,h_mobile,energy_dep_after,ground_loss,ok,                     &
            !$OMP& deposit_temperature,T_mobile,conversion_ok,deposit_status,deposit_profile_rate)
            ! Traverse the independent deposit list rather than the mobile wet mask.
            DO deposit_index=1,trial_deposit_count
                global_cell=executor%deposit_cells(deposit_index)
                j=MOD(global_cell-1,comp_cells_x)+1
                k=(global_cell-1)/comp_cells_x+1
                ASSOCIATE (trial=>executor%deposit_trial(global_cell),profile=>layer_profiles(1))
                    IF (trial%staged) THEN
                        h_mobile=q(idx_totMassEqn,1,j,k)/rho_l
                    ELSE
                        trial%depth=state%deposit_tot(j,k)
                        trial%energy=state%deposit_thermal_energy(j,k)
                        trial%heat=0.0_wp
                        h_mobile=q_original(idx_totMassEqn,1,j,k)/rho_l
                    END IF

                    ! A geometrical vent does not contact the ground even after
                    ! feeding stops. Retain any pre-existing immobile inventory
                    ! without exchange, rather than deleting it or changing its heat.
                    IF (bottom_radial_source_flag .OR. bottom_fissural_source_flag) THEN
                        IF (cell_source_fractions(j,k)>0.0_wp) CYCLE
                    END IF

                    CALL advance_deposit_thermal_energy(h_mobile,trial%depth,trial%energy,trial%heat,                  &
                        rho_l*sp_heat_l,substrate%T_ground,thermal(1)%emme,thermal(1)%thermal_conductivity,            &
                        substrate%thermal_conductivity,time_step,energy_dep_after,ground_loss,ok)
                    deposit_status=0
                    IF (.NOT.ok) deposit_status=1
                    IF (ok .AND. h_mobile>0.0_wp) THEN
                        deposit_temperature=energy_dep_after/(rho_l*sp_heat_l*trial%depth)
                        IF (trial%staged) THEN
                            T_mobile=q(idx_engyEqn,1,j,k)/(rho_l*sp_heat_l*h_mobile)
                        ELSE
                            T_mobile=q_original(idx_engyEqn,1,j,k)/(rho_l*sp_heat_l*h_mobile)
                        END IF
                        CALL eval_lava_thermal_rate(h_mobile,T_mobile,trial%depth,deposit_temperature,                 &
                            thermal(1),substrate,profile%h_min,profile%h_max,profile%transition_ratio,T_ambient,       &
                            .FALSE.,.FALSE.,deposit_profile_rate,conversion_ok)
                        ok=conversion_ok
                        IF (.NOT.ok) deposit_status=2
                    END IF
                    IF (ok) THEN
                        trial%energy=energy_dep_after
                        IF (record_inventory) executor%budget_ground(deposit_index)=-ground_loss
                    ELSE
                        ! Only failed cells synchronize. Keep the witness of the same
                        ! minimum global index selected by the previous reduction.
                        !$OMP CRITICAL(biagioli_deposit_witness)
                        IF (global_cell<deposit_failure) THEN
                            deposit_failure=global_cell
                            deposit_failure_stage=deposit_status
                            deposit_witness=[h_mobile,trial%depth,trial%energy,trial%heat,energy_dep_after,ground_loss]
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
                WRITE(*,'(A,I0,A,I0,A,I0)') 'LIE_NEWTON_WITNESS group=',                                               &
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
                CALL reject_cell('invalid refreshed geometry')
                IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
                RETURN
            END IF
            ! Report the accepted bed increment only in diagnostic mode.
            ! The same cell-local bed rates are used by apply_local_bed_rate.
            IF (executor%diagnostics_enabled) THEN
                WRITE(*,'(A,I0,A,ES24.16)') 'LIE_BED_WITNESS group=',executor%bed_group_id, &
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
            failure_reason='INJECTED_LATE_LIE_FAILURE'
            IF (PRESENT(failure_message)) failure_message=TRIM(failure_reason)
            RETURN
        END IF

        IF (analytic_lava) THEN
            !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(deposit_index,global_cell,j,k) SCHEDULE(STATIC)
            ! Traverse the independent deposit list rather than the mobile wet mask.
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

        IF (record_inventory) THEN
            ! Commit only after every source, deposit and geometry candidate succeeds.
            ! Sum in fixed worklist order, independent of OpenMP dynamic scheduling.
            DO layer=1,n_layers
                DO budget_index=1,BUDGET_SOURCE_COUNT
                    DO j=1,2
                        budget%source_change(j,budget_index,layer)=                                                    &
                            budget%source_change(j,budget_index,layer)+dx*dy*                                          &
                            SUM(executor%budget_cell(j,budget_index,layer,1:domain%solve_cells))
                    END DO
                END DO
                DO j=1,2
                    budget%solid_transfer(j,layer)=budget%solid_transfer(j,layer)+dx*dy*                               &
                        SUM(executor%budget_solid(j,layer,1:domain%solve_cells))
                END DO
            END DO

            IF (analytic_lava) budget%deposit_ground_heat=budget%deposit_ground_heat+dx*dy*                            &
                SUM(executor%budget_ground(1:trial_deposit_count))
        END IF

        CONTAINS

        ! Record a cell/group failure for the caller to report as a fatal error.
        !> @brief Record an invalid local Lie candidate for subsequent fatal reporting.
        !> @details Set the host procedure's failure message and step_failed flag.
        !> This internal helper does not restore inventories or retry a timestep.
        !> @param[in] message Diagnostic explaining the rejected source candidate.
        SUBROUTINE reject_cell(message)

            !> Diagnostic explaining the rejected source candidate.
            CHARACTER(*), INTENT(IN) :: message
            failure_reason=message
            step_failed=.TRUE.
        END SUBROUTINE reject_cell
