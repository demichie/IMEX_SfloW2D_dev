!> @file time_integration_2d.f90
!> @brief Spatial transport and ordered Lie timestep coordination.
!> @details Owns trial buffers and the unique pre-step residual, prepares CFL and mass
!> positivity bounds, and coordinates stochastic, source and publication stages.

!> @brief Coordinate conservative spatial transport and ordered Lie source integration.
!> @details This module owns the timestep transaction between the canonical fluid state,
!>          spatial_operator_2d and lie_source_executor_2d. It prepares a single spatial
!>          residual on the compact active-domain workset, advances conservative trial
!>          variables and checks admissibility before applying physical source groups.
!>
!>          The post-spatial stochastic stage evolves the OU field and updates the
!>          optional transported scalar before rheological source evaluation. The Lie
!>          executor then applies validated explicit, Newton and analytic groups to
!>          candidate states, including paired L1/L2 sources when configured.
!>          The published q/qp arrays remain unchanged until every candidate succeeds;
!>          bed changes are staged and terrain geometry is committed only with the
!>          accepted step. This module coordinates source evaluation but owns no
!>          constitutive coefficients or physical closure formulas.
MODULE time_integration_2d
    USE parameters_2d, ONLY : wp,n_eqns,n_vars,idx_totMassEqn,idx_solidEqn_first,idx_solidEqn_last,                  &
            idx_add_gas_first,idx_add_gas_last,sea_mass_removal_flag,n_layers,idx_h
    USE parameters_2d, ONLY : cfl,max_dt,idx_engyEqn
    USE runtime_2d, ONLY : conservation_budget_type
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    USE geometry_2d, ONLY : comp_cells_x,comp_cells_y,                                                                 &
            begin_geometry_transaction,commit_geometry_transaction,                                                    &
            B_zone
    USE state_conversions, ONLY : conservative_to_primitive
    USE profile_configuration_2d, ONLY : layer_profiles
    USE table_interpolation, ONLY : profile_table_type
    USE state_fields, ONLY : state_type,initialize_dry_physical_cell
    USE state_composition, ONLY : conservative_mass_admissible,conservative_mass_timestep
    USE diagnostics_2d, ONLY : fatal_error
    USE packing_diagnostics_2d, ONLY : report_packing_transition
    USE thermal_parameters_2d, ONLY : thermal_config_type
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE pore_pressure_parameters_2d, ONLY : pore_pressure_config_type, pore_pressure_cache_type
    USE mass_exchange_parameters_2d, ONLY : mass_exchange_config_type
    USE layer_physics_2d, ONLY : layer_physics_type
    USE source_registry_2d, ONLY : source_registry_type
    USE stochastic_module, ONLY : stochastic_workspace_type
    USE spatial_operator_2d, ONLY : spatial_operator_type
    USE domain_2d, ONLY : domain_type
    USE lie_source_executor_2d, ONLY : execute_lie_source_groups,initialize_lie_source_executor, &
        finalize_lie_source_executor,report_lie_source_profile,lie_source_executor_type,execute_lie_source_groups_budget
    IMPLICIT NONE
    PRIVATE
    ABSTRACT INTERFACE
        !> @brief Notify the driver after post-spatial stochastic preparation.
        !> @details Optional observer invoked after the OU stage, before the source
        !> groups advance the candidate. It receives no state arrays.
        SUBROUTINE stochastic_stage_observer()
        END SUBROUTINE stochastic_stage_observer
    END INTERFACE
    PUBLIC :: time_integration_workspace_type
    !> @brief Per-simulation workspaces for the spatial and source transaction.
    !> @details Owns spatial residuals, pre-step primitive traces when necessary,
    !>          per-layer conservative and primitive candidate arrays, active-cell
    !>          status flags and the configured Lie executor. Candidate fields
    !>          have full-grid dimensions but are initialized and published on
    !>          the active solve worklist. The canonical state remains in state_type;
    !>          these arrays are temporary data for an admissible timestep.
    TYPE :: time_integration_workspace_type
        !> Spatial residual, dimensioned by conservative equation and cell.
        REAL(wp), ALLOCATABLE :: spatial_rate(:,:,:,:)
        !> Optional pre-spatial primitive halo when CFL traces cannot be reused.
        REAL(wp), ALLOCATABLE :: qp_before(:,:,:,:)
        ! Candidate fields: only worklist entries are initialized or published.

        !> Unpublished conservative candidate field, including both mobile layers.
        REAL(wp), ALLOCATABLE :: q_trial(:,:,:,:)

        !> Primitive map of the unpublished conservative candidate field.
        REAL(wp), ALLOCATABLE :: qp_trial(:,:,:,:)
        !> Persistent status worklist for primitive and spatial checks.
        INTEGER, ALLOCATABLE :: cell_status(:)
        !> Opt-in post-spatial mass and heat snapshot on the active worklist.
        REAL(wp), ALLOCATABLE :: budget_post_spatial(:,:,:)
        !> Operational ordered source groups and reusable worker-local scratch.
        TYPE(lie_source_executor_type) :: lie_executor
        ! Enable opt-in Lie phase timing; front flag enables mass diagnostics.

        !> Whether optional integration-stage timings are enabled.
        LOGICAL :: profile_enabled=.FALSE.

        !> Whether optional front-mass diagnostics are enabled.
        LOGICAL :: front_mass_diagnostics=.FALSE.
        !> Number of time integration profile samples collected.
        INTEGER :: profile_calls=0
        ! Profile times for preparing the pre-step residual and applying the Lie step [s].

        !> Accumulated spatial residual evaluation time [s].
        REAL(wp) :: profile_spatial=0.0_wp

        !> Accumulated time preparing the spatial stage [s].
        REAL(wp) :: profile_prepare=0.0_wp

        !> Accumulated physical-source stage time [s].
        REAL(wp) :: profile_sources=0.0_wp
        ! Cumulative executor and final fluid-publication times [s].

        !> Accumulated time inside the ordered Lie executor [s].
        REAL(wp) :: profile_source_executor=0.0_wp

        !> Accumulated time publishing accepted state and finalizing the step [s].
        REAL(wp) :: profile_publish=0.0_wp
    CONTAINS
        PROCEDURE :: initialize => initialize_time_integration
        PROCEDURE :: finalize => finalize_time_integration
        PROCEDURE :: advance => advance_lie
        PROCEDURE :: prepare_spatial => prepare_spatial_for_timestep
    END TYPE
CONTAINS
    !> @brief Allocate integration workspaces from the configured domain sizes.
    !> @details Allocates reusable full-grid trial/residual arrays and a compact
    !>          status buffer. It initializes the Lie executor from already
    !>          validated registry metadata and reads optional timing controls.
    !>          This is simulation setup, not a physical time integration step.
    !> @param[in,out] this Integration workspace to allocate.
    !> @param[in] source_registry Validated Lie source groups for the executor.
    SUBROUTINE initialize_time_integration(this,source_registry)

        !> Integration workspace to allocate.
        CLASS(time_integration_workspace_type), INTENT(INOUT) :: this

        !> Validated Lie source groups for the executor.
        TYPE(source_registry_type), INTENT(IN) :: source_registry
        BLOCK

            !> Environment-variable text read at initialization.
            CHARACTER(LEN=8) :: value

            !> Status code returned by the current operation.
            INTEGER :: status
            value=''
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_PROFILE_LIE',value,STATUS=status)
            this%profile_enabled=status==0 .AND. TRIM(value)=='1'
        END BLOCK
        BLOCK

            !> Environment-variable text read at initialization.
            CHARACTER(LEN=8) :: value

            !> Status code returned by the current operation.
            INTEGER :: status
            value=''
            CALL GET_ENVIRONMENT_VARIABLE('IMEX_FRONT_MASS_DIAGNOSTICS',value,STATUS=status)
            this%front_mass_diagnostics=status==0 .AND. TRIM(value)=='1'
        END BLOCK
        ALLOCATE(this%spatial_rate(n_eqns,n_layers,comp_cells_x,comp_cells_y))
        ALLOCATE(this%q_trial(n_vars,n_layers,comp_cells_x,comp_cells_y))
        ALLOCATE(this%qp_trial(n_vars,n_layers,comp_cells_x,comp_cells_y))
        ALLOCATE(this%cell_status(comp_cells_x*comp_cells_y))
        CALL initialize_lie_source_executor(this%lie_executor,source_registry)
    END SUBROUTINE initialize_time_integration

    !> @brief Prepare the unique spatial residual and both pre-step time bounds.
    !> @details The conservative state is not advanced. The residual is independent
    !> of dt and is consumed by the subsequent Lie step without reevaluation.
    !> Isolated L1/L2 bounds are reduced before the paired bounds overwrite them;
    !> their original CFL policy is applied only after residual assembly.
    !> @param[in,out] this Integration workspace owning the unique spatial residual.
    !> @param[in,out] state Immutable conservative field and refreshed primitive cache.
    !> @param[in] t Beginning of the timestep [s].
    !> @param[in] domain Shared active cell/face and HP reconstruction workset.
    !> @param[in,out] spatial_operators Canonical L1/L2 PCCU workspaces.
    !> @param[out] dt_cfl Existing CFL policy bound, capped at MAX_DT [s].
    !> @param[out] dt_pos Positive constituent and total mass forward-Euler bound, capped at MAX_DT [s].
    !> Isolated L1 directional speed maxima [m/s].
    !> @param[in] diagnose_max_x_face Optional sampled CFL-face diagnostic switch.
    !> @param[out] max_speed_x L1 x-direction propagation-speed maximum [m/s].
    !> @param[out] max_speed_y L1 y-direction propagation-speed maximum [m/s].
    SUBROUTINE prepare_spatial_for_timestep(this,state,t,domain,spatial_operators, &
        dt_cfl,dt_pos,max_speed_x,max_speed_y,diagnose_max_x_face)

        !> Integration workspace owning the unique spatial residual.
        CLASS(time_integration_workspace_type), INTENT(INOUT) :: this

        !> Immutable conservative field and refreshed primitive cache.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Beginning of the timestep [s].
        REAL(wp), INTENT(IN) :: t

        !> Shared active cell/face and HP reconstruction workset.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Canonical L1/L2 PCCU workspaces.
        CLASS(spatial_operator_type), INTENT(INOUT) :: spatial_operators(:)

        !> Existing CFL policy bound, capped at MAX_DT [s].
        REAL(wp), INTENT(OUT) :: dt_cfl

        !> Positive constituent and total mass forward-Euler bound, capped at MAX_DT [s]. Isolated
        !> L1 directional speed maxima [m/s].
        REAL(wp), INTENT(OUT) :: dt_pos

        !> L1 x-direction propagation-speed maximum [m/s].
        REAL(wp), INTENT(OUT) :: max_speed_x

        !> L1 y-direction propagation-speed maximum [m/s].
        REAL(wp), INTENT(OUT) :: max_speed_y

        !> Optional sampled CFL-face diagnostic switch.
        LOGICAL, INTENT(IN), OPTIONAL :: diagnose_max_x_face

        !> Maximum lower-layer x characteristic speed magnitude [m/s].
        REAL(wp) :: l1_x

        !> Maximum lower-layer y characteristic speed magnitude [m/s].
        REAL(wp) :: l1_y

        !> Maximum upper-layer x characteristic speed magnitude [m/s].
        REAL(wp) :: l2_x

        !> Maximum upper-layer y characteristic speed magnitude [m/s].
        REAL(wp) :: l2_y

        !> Maximum coupled x characteristic-speed bound [m/s].
        REAL(wp) :: paired_x

        !> Maximum coupled y characteristic-speed bound [m/s].
        REAL(wp) :: paired_y

        !> Upper-layer CFL time-step bound [s].
        REAL(wp) :: dt_l2

        !> Coupled CFL time-step bound [s].
        REAL(wp) :: dt_paired

        !> Local conservative admissibility time-step bound [s].
        REAL(wp) :: local_dt

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Mobile layer index.
        INTEGER :: layer

        !> System-clock reading at the start of the timed block.
        INTEGER :: tick

        !> System-clock reading at the end of the timed block.
        INTEGER :: tock

        !> System-clock ticks per second.
        INTEGER :: tick_rate

        !> Whether a local mass-rate constraint could not be established.
        LOGICAL :: invalid_mass_rate

        !> Whether the local conservative mass time-step constraint is valid.
        LOGICAL :: valid

        IF (SIZE(spatial_operators)/=n_layers) &
            CALL fatal_error('Spatial preparation requires exactly one operator per layer')
        IF (.NOT.ieee_is_finite(max_dt) .OR. max_dt<=0.0_wp) &
            CALL fatal_error('Invalid MAX_DT in positivity preparation')
        IF (this%profile_enabled) CALL SYSTEM_CLOCK(tick,tick_rate)

        ! Refresh the primitive halo and the original isolated face speeds.
        CALL spatial_operators(1)%prepare_traces(state%q(:,1,:,:),state%qp(:,1,:,:),t,domain, &
            deposit_depth=state%deposit_tot,                                                                           &
            deposit_energy=state%deposit_thermal_energy)
        IF (n_layers==2) THEN
            CALL spatial_operators(2)%prepare_traces(state%q(:,2,:,:),state%qp(:,2,:,:),t,domain, &
                lower_operator=spatial_operators(1),h_lower=state%qp(idx_h,1,:,:))
        END IF

        l1_x=0.0_wp
        l1_y=0.0_wp
        l2_x=0.0_wp
        l2_y=0.0_wp
        ! Preserve isolated CFL maxima before coupling overwrites face speeds.
        IF (cfl/=-1.0_wp .AND. n_layers==2) THEN
            !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l,j,k) REDUCTION(MAX:l1_x,l1_y,l2_x,l2_y)
            DO l=1,domain%solve_cells
                j=domain%j_cent(l)
                k=domain%k_cent(l)
                CALL spatial_operators(1)%accumulate_cfl_cell(j,k,l1_x,l1_y)
                IF (n_layers==2) CALL spatial_operators(2)%accumulate_cfl_cell(j,k,l2_x,l2_y)
            END DO
            !$OMP END PARALLEL DO
            CALL spatial_operators(1)%report_cfl_face(state%q(:,1,:,:),state%qp(:,1,:,:), &
                domain,l1_x,diagnose_max_x_face)
        END IF

        ! One authoritative residual buffer for both the timestep limits and Lie.
        IF (n_layers==2) THEN
            CALL spatial_operators(1)%evaluate_coupled(spatial_operators(2), &
                state%qp(:,1,:,:),state%qp(:,2,:,:), &
                this%spatial_rate(:,1,:,:),this%spatial_rate(:,2,:,:),t,domain)
        ELSE
            CALL spatial_operators(1)%evaluate(state%qp(:,1,:,:),this%spatial_rate(:,1,:,:),t,domain, &
                reuse_cfl_traces=.TRUE.,deposit_depth=state%deposit_tot,                                               &
                deposit_energy=state%deposit_thermal_energy)
        END IF

        paired_x=0.0_wp
        paired_y=0.0_wp
        dt_pos=max_dt
        invalid_mass_rate=.FALSE.
        ! The same active-cell pass reduces final characteristic maxima and
        ! the forward-Euler conservative mass limit for both layers.
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l,j,k,layer,local_dt,valid)                                          &
        !$OMP& REDUCTION(MAX:paired_x,paired_y) REDUCTION(MIN:dt_pos) REDUCTION(.OR.:invalid_mass_rate)
        DO l=1,domain%solve_cells
            j=domain%j_cent(l)
            k=domain%k_cent(l)
            IF (cfl/=-1.0_wp)                                                                                          &
                CALL spatial_operators(1)%accumulate_cfl_cell(j,k,paired_x,paired_y,paired_bounds=n_layers==2)

            DO layer=1,n_layers
                local_dt=max_dt
                CALL conservative_mass_timestep(state%q(1:n_eqns,layer,j,k),                                           &
                    this%spatial_rate(:,layer,j,k),local_dt,valid)
                invalid_mass_rate=invalid_mass_rate .OR. .NOT.valid
                dt_pos=MIN(dt_pos,local_dt)
            END DO
        END DO
        !$OMP END PARALLEL DO

        IF (invalid_mass_rate) &
            CALL fatal_error('Negative/nonfinite mass or mass residual in timestep preparation')
        ! Locate the offending cell serially only when the positivity bound fails.
        IF (.NOT.ieee_is_finite(dt_pos) .OR. dt_pos<=0.0_wp) THEN
            DO l=1,domain%solve_cells
                j=domain%j_cent(l)
                k=domain%k_cent(l)
                DO layer=1,n_layers
                    local_dt=max_dt
                    CALL conservative_mass_timestep(state%q(1:n_eqns,layer,j,k),                                       &
                        this%spatial_rate(:,layer,j,k),local_dt,valid)
                    IF (valid .AND. local_dt>0.0_wp) CYCLE
                    WRITE(*,'(A,3(I0,1X))') 'DT_POS_INVALID layer,j,k=',layer,j,k
                    WRITE(*,*) 'Conservative state:',state%q(1:n_eqns,layer,j,k)
                    WRITE(*,*) 'Spatial residual:',this%spatial_rate(:,layer,j,k)
                    EXIT
                END DO
                IF (layer<=n_layers) EXIT
            END DO
            CALL fatal_error('No positive mass-preserving timestep exists')
        END IF

        IF (n_layers==1) THEN
            l1_x=paired_x
            l1_y=paired_y
            IF (cfl/=-1.0_wp) CALL spatial_operators(1)%report_cfl_face( &
                state%q(:,1,:,:),state%qp(:,1,:,:),domain,l1_x,diagnose_max_x_face)
        END IF
        max_speed_x=l1_x
        max_speed_y=l1_y
        CALL spatial_operators(1)%limit_from_speeds(l1_x,l1_y,dt_cfl)
        IF (n_layers==2) THEN
            CALL spatial_operators(2)%limit_from_speeds(l2_x,l2_y,dt_l2)
            CALL spatial_operators(1)%limit_from_speeds(paired_x,paired_y,dt_paired)
            dt_cfl=MIN(dt_cfl,dt_l2,dt_paired)
        END IF

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_prepare=this%profile_prepare+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF
    END SUBROUTINE prepare_spatial_for_timestep

    !> @brief Advance one timestep with spatial update followed by Lie source groups.
    !> @details Reads group-zero physical rates from the pre-spatial snapshot,
    !>          checks spatial admissibility without limiting the spatial rate,
    !>          and commits state and geometry only on success.
    !> Form the spatial candidate Q*=Q-dt*R on the shared active-cell list.
    !> Validate constituent masses before sea removal or primitive conversion.
    !> Evolve stochastic fields on the post-spatial candidate and execute the
    !> ordered source schedule with the frozen pre-step geometry. Publish the
    !> synchronized fluid pair and update the committed wetness mask only after
    !> successful source evaluation. Failure is fatal, not a timestep retry;
    !> the geometry transaction is a deferred cache update, not a rollback.
    !> @param[in,out] this Owns pre-step and trial workspace arrays.
    !> @param[in,out] state Fluid and substrate state, committed after acceptance.
    !> @param[in] t Start time of timestep [s].
    !> @param[in] dt Positive timestep duration [s].
    !> @param[in,out] stochastic Independent OU workspace for each active layer.
    !> @param[in] pre_spatial_primitives_ready Reuse CFL-prepared primitive traces when true.
    !> @param[in] spatial_residual_ready Reuse the unique residual prepared before selecting dt.
    !> @param[in] stochastic_prepared_hook Optional observer after OU preparation.
    !> @param[in,out] domain Shared worklists and wetness mask updated on accepted publication.
    !> @param[in,out] spatial_operators Per-layer HP-PCCU workspaces; both slots execute for L1/L2.
    !> @param[in] layer_physics Canonical per-layer physical descriptors.
    !> @param[in] pore_caches Derived Pascal coefficients for active layers.
    !> @param[in,out] budget Optional cumulative conservation ledger.
    SUBROUTINE advance_lie(this,state,t,dt,stochastic,domain,spatial_operators,pre_spatial_primitives_ready, &
        spatial_residual_ready,stochastic_prepared_hook,layer_physics,pore_caches,budget)

        !> Owns pre-step and trial workspace arrays.
        CLASS(time_integration_workspace_type), TARGET, INTENT(INOUT) :: this

        !> Fluid and substrate state, committed after acceptance.
        CLASS(state_type), TARGET, INTENT(INOUT) :: state

        !> Start time of timestep [s].
        REAL(wp), INTENT(IN) :: t

        !> Positive timestep duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Independent OU workspace for each active layer.
        TYPE(stochastic_workspace_type), INTENT(INOUT) :: stochastic(:)

        !> Optional observer after OU preparation.
        PROCEDURE(stochastic_stage_observer), OPTIONAL :: stochastic_prepared_hook

        !> Shared worklists and wetness mask updated on accepted publication.
        CLASS(domain_type), INTENT(INOUT) :: domain

        !> Per-layer HP-PCCU workspaces; both slots execute for L1/L2.
        CLASS(spatial_operator_type), INTENT(INOUT) :: spatial_operators(:)

        !> Canonical per-layer physical descriptors.
        TYPE(layer_physics_type), INTENT(IN) :: layer_physics(:)

        !> Derived Pascal coefficients for active layers.
        TYPE(pore_pressure_cache_type), INTENT(IN) :: pore_caches(:)

        !> Optional cumulative conservation ledger.
        TYPE(conservation_budget_type), OPTIONAL, INTENT(INOUT) :: budget

        !> Immutable thermal settings selected for each layer.
        TYPE(thermal_config_type) :: thermal(n_layers)

        !> Immutable rheology settings selected for each layer.
        TYPE(rheology_config_type) :: rheology(n_layers)

        !> Immutable pore-pressure settings selected for each layer.
        TYPE(pore_pressure_config_type) :: pore_pressure(n_layers)

        !> Immutable mass-exchange settings selected for each layer.
        TYPE(mass_exchange_config_type) :: mass_config(n_layers)
        ! These are read-only timestep-local snapshots, not persistent state:
        ! they supply the existing per-layer array arguments to the OpenMP Lie executor.
        !> Whether stochastic inventory follows mass transfer in each layer.
        LOGICAL :: transport_stochastic(n_layers)

        !> Whether the pore-pressure equation is active in each layer.
        LOGICAL :: pore_enabled(n_layers)

        !> Whether stochastic rheology is active in each layer.
        LOGICAL :: stochastic_enabled(n_layers)

        !> Reuse CFL-prepared primitive traces when true.
        LOGICAL, INTENT(IN), OPTIONAL :: pre_spatial_primitives_ready

        !> Reuse the unique residual prepared before selecting dt.
        LOGICAL, INTENT(IN), OPTIONAL :: spatial_residual_ready

        !> Whether the face traces from the CFL preparation can be reused.
        LOGICAL :: reuse_cfl_traces

        !> Whether the spatial residual is already prepared for the trial update.
        LOGICAL :: residual_prepared
        ! The full 4D buffer is contiguous; fixing the layer index produces a
        ! noncontiguous 3D section when N_LAYERS=2. Pass those sections directly
        ! so explicit-shape callees receive correctly packed values.
        !> Read-only pre-spatial primitive state for all layers, aliased or copied as required.
        REAL(wp), POINTER, CONTIGUOUS :: qp_pre_all(:,:,:,:)

        !> Time-step bound from the coupled spatial operator [s].
        REAL(wp) :: coupled_dt

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Minimum active-worklist index of a rejected spatial candidate.
        INTEGER :: first_failure

        !> Conservative equation index selected for diagnostics or the mass/energy ledger.
        INTEGER :: eq

        !> Layer of the selected spatial failure.
        INTEGER :: failed_layer

        !> Status of the spatial candidate in the current layer.
        INTEGER :: layer_status

        !> Mobile layer index.
        INTEGER :: layer

        !> X index selected for the optional front-mass diagnostic.
        INTEGER :: front_j

        !> Y index selected for the optional front-mass diagnostic.
        INTEGER :: front_k

        !> Left-face mass flux in the front diagnostic.
        REAL(wp) :: face_left

        !> Right-face mass flux in the front diagnostic.
        REAL(wp) :: face_right

        !> System-clock reading at the start of the timed block.
        INTEGER :: tick

        !> System-clock reading at the end of the timed block.
        INTEGER :: tock

        !> System-clock ticks per second.
        INTEGER :: tick_rate

        !> Whether the Lie source executor rejected a local candidate.
        LOGICAL :: source_step_failed

        !> Whether the conservative/primitive conversion accepted the state.
        LOGICAL :: conversion_ok

        !> Diagnostic explaining the rejected source stage.
        CHARACTER(LEN=256) :: source_failure

        !> Whether accepted bed changes require geometry refresh.
        LOGICAL :: needs_geometry_update

        !> Whether a local packing diagnostic was emitted.
        LOGICAL :: packing_reported

        !> Whether the first packing witness has already been written.
        LOGICAL :: packing_witness_written
        IF (SIZE(layer_physics)<n_layers .OR. SIZE(pore_caches)<n_layers) &
            CALL fatal_error('missing physical descriptor or Darcy cache for layer')
        DO layer=1,n_layers
            IF (.NOT.layer_physics(layer)%is_initialized()) &
                CALL fatal_error('uninitialized layer physical configuration')
            thermal(layer)=layer_physics(layer)%thermal_configuration()
            rheology(layer)=layer_physics(layer)%rheology_configuration()
            pore_pressure(layer)=layer_physics(layer)%pore_pressure_configuration()
            mass_config(layer)=layer_physics(layer)%mass_exchange_configuration()
            pore_enabled(layer)=pore_pressure(layer)%pore_pressure_flag
            stochastic_enabled(layer)=rheology(layer)%stochastic_rheology_flag
        END DO
        IF (SIZE(stochastic)<n_layers) CALL fatal_error('Missing stochastic workspace for layer')
        DO layer=1,n_layers
            IF (.NOT.ASSOCIATED(stochastic(layer)%config)) &
                CALL fatal_error('Uninitialized stochastic layer configuration')
            transport_stochastic(layer)=stochastic(layer)%config%stochastic_transport_flag
        END DO
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tick,tick_rate)
            this%profile_calls=this%profile_calls+1
        END IF
        ! The conservative state remains immutable until commit. Trial buffers
        ! are initialized only on active cells, avoiding four full-grid copies.
        ! Production CFL already converted this unchanged pre-spatial state.
        ! Direct callers retain the original preflight unless they explicitly opt in.
        reuse_cfl_traces=.FALSE.
        IF (PRESENT(pre_spatial_primitives_ready)) reuse_cfl_traces=pre_spatial_primitives_ready
        residual_prepared=.FALSE.
        IF (PRESENT(spatial_residual_ready)) residual_prepared=spatial_residual_ready
        IF (residual_prepared .AND. .NOT.reuse_cfl_traces) &
            CALL fatal_error('Prepared spatial residual requires prepared primitive state')
        IF (n_layers==2 .AND. .NOT.reuse_cfl_traces) &
            CALL fatal_error('Coupled Lie requires prepared L1/L2 CFL traces on a shared workset')
        IF (reuse_cfl_traces) THEN
            qp_pre_all=>state%qp
        ELSE
            ! This full halo buffer exists only for direct/non-CFL callers.
            ! Preserve their original reconstruction-stencil semantics.
            IF (.NOT.ALLOCATED(this%qp_before))                                                                     &
                ALLOCATE(this%qp_before(n_vars,n_layers,comp_cells_x,comp_cells_y))
            this%qp_before(:,1,:,:)=state%qp(:,1,:,:)
            qp_pre_all=>this%qp_before
        END IF
        IF (.NOT.reuse_cfl_traces) THEN
            ! Each cell initializes its own status in the conversion sweep.
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l,j,k,conversion_ok)
        DO l=1,domain%reconstruction_cells
            this%cell_status(l)=0
            j=domain%j_reconstruction(l)
            k=domain%k_reconstruction(l)

            IF (state%q(idx_totMassEqn,1,j,k)>0.0_wp) THEN
                CALL conservative_to_primitive(state%q(:,1,j,k),this%qp_before(:,1,j,k),                              &
                    accepted=conversion_ok,profile=layer_profiles(1)%table)
                IF (.NOT.conversion_ok) this%cell_status(l)=1
            ELSE
                CALL initialize_dry_physical_cell(this%qp_before(:,1,j,k))

            END IF

        END DO
        !$OMP END PARALLEL DO
        first_failure=MINLOC(this%cell_status(1:domain%reconstruction_cells),1,                                      &
            MASK=this%cell_status(1:domain%reconstruction_cells)/=0)
        IF (first_failure/=0)                                                                                          &
            CALL fatal_error('Lie pre-spatial state conversion rejected')
        END IF

        ! Evaluate the shared spatial operator once, using the prepared OR workset.
        ! The production L1 path retains its original evaluation and floating-point order.
        IF (.NOT.residual_prepared) THEN
            IF (n_layers==2) THEN
                IF (SIZE(spatial_operators)/=2) CALL fatal_error('Coupled Lie needs two spatial operators')
                CALL spatial_operators(1)%evaluate_coupled(spatial_operators(2), &
                    qp_pre_all(:,1,:,:),qp_pre_all(:,2,:,:), &
                    this%spatial_rate(:,1,:,:),this%spatial_rate(:,2,:,:),t,domain,coupled_dt)
                IF (dt>coupled_dt) CALL fatal_error('Timestep exceeds preliminary coupled CFL bound')
            ELSE
                CALL spatial_operators(1)%evaluate(qp_pre_all(:,1,:,:),this%spatial_rate(:,1,:,:),t,domain, &
                    reuse_cfl_traces=reuse_cfl_traces,deposit_depth=state%deposit_tot,                                 &
                    deposit_energy=state%deposit_thermal_energy)
            END IF
        END IF

        ! Select the first wet-to-dry x-face of L1 from the published state.
        ! The right cell sees the mass influx from G_interface_xR.
        front_j=0
        front_k=0
        IF (this%front_mass_diagnostics .AND. comp_cells_x>1) THEN
            find_front: DO k=1,comp_cells_y
                DO j=2,comp_cells_x
                    IF (state%q(idx_totMassEqn,1,j-1,k)<=0.0_wp) CYCLE
                    IF (state%q(idx_totMassEqn,1,j,k)>0.0_wp) CYCLE
                    IF (.NOT.domain%solve_mask(j,k)) CYCLE
                    front_j=j
                    front_k=k
                    EXIT find_front
                END DO
            END DO find_front
            IF (front_j>0) THEN
                WRITE(*,'(A,L1,A,2(ES24.16,1X))') 'FRONT_TRACE face_active=', &
                    domain%solve_mask_x(front_j,front_k), ' center_mass_L,R=', &
                    state%q(idx_totMassEqn,1,front_j-1,front_k), &
                    state%q(idx_totMassEqn,1,front_j,front_k)
                CALL spatial_operators(1)%front_mass_flux(front_j,front_k,face_left,face_right)
                WRITE(*,'(A,2(I0,1X),A,2(ES24.16,1X),A,2(ES24.16,1X))') &
                    'FRONT_MASS face(j,k)=',front_j,front_k,' t,dt=',t,dt, &
                    ' flux_to_left,right=',face_left,face_right
                WRITE(*,'(A,3(ES24.16,1X))') 'FRONT_MASS before,spatial_rate,expected_after=', &
                    state%q(idx_totMassEqn,1,front_j,front_k), &
                    this%spatial_rate(idx_totMassEqn,1,front_j,front_k), &
                    state%q(idx_totMassEqn,1,front_j,front_k)- &
                    dt*this%spatial_rate(idx_totMassEqn,1,front_j,front_k)
            ELSE
                WRITE(*,'(A,ES24.16)') 'FRONT_MASS no wet-to-dry x-face at t=',t
            END IF
        END IF

        ! Both layer candidates are checked before any authoritative fluid publication.
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l,j,k,layer,layer_status)
        DO l=1,domain%solve_cells
            j=domain%j_cent(l)
            k=domain%k_cent(l)
            this%cell_status(l)=0
            DO layer=1,n_layers
                CALL update_spatial_cell(state%q(:,layer,j,k),qp_pre_all(:,layer,j,k), &
                    this%spatial_rate(:,layer,j,k),dt,sea_mass_removal_flag .AND. B_zone(j,k)==1, &
                    this%q_trial(:,layer,j,k),this%qp_trial(:,layer,j,k),layer_status,layer_profiles(layer)%table)
                IF (this%cell_status(l)==0 .AND. layer_status/=0) &
                    this%cell_status(l)=layer_status+2*(layer-1)
            END DO
        END DO
        !$OMP END PARALLEL DO
        first_failure=MINLOC(this%cell_status(1:domain%solve_cells),1,                                                &
            MASK=this%cell_status(1:domain%solve_cells)/=0)

        IF (first_failure/=0) THEN
            ! Diagnose the first failing cell outside the OpenMP region.
            ! Do not change, limit or repair the rejected conservative candidate.
            j=domain%j_cent(first_failure)
            k=domain%k_cent(first_failure)
            failed_layer=1
            layer_status=this%cell_status(first_failure)
            IF (layer_status>2) THEN
                failed_layer=2
                layer_status=layer_status-2
            END IF
            WRITE(*,'(A,2(I0,1X),A,ES23.15,A,ES23.15)') &
                'LIE_SPATIAL_FAILURE cell(j,k)=',j,k,' t=',t,' dt=',dt
            WRITE(*,'(A,I0)') 'LIE_SPATIAL_FAILURE status=',layer_status
            IF (n_layers==2) WRITE(*,'(A,I0)') 'LIE_SPATIAL_FAILURE layer=',failed_layer
            WRITE(*,'(A,ES23.15,A,ES23.15)') &
                'LIE_SPATIAL_FAILURE mass_before=',state%q(idx_totMassEqn,failed_layer,j,k), &
                ' mass_after=',this%q_trial(idx_totMassEqn,failed_layer,j,k)
            WRITE(*,'(A,ES23.15,A,ES23.15)') &
                'LIE_SPATIAL_FAILURE components_before=', &
                SUM(state%q(idx_solidEqn_first:idx_solidEqn_last,failed_layer,j,k))+ &
                SUM(state%q(idx_add_gas_first:idx_add_gas_last,failed_layer,j,k)), &
                ' components_after=', &
                SUM(this%q_trial(idx_solidEqn_first:idx_solidEqn_last,failed_layer,j,k))+ &
                SUM(this%q_trial(idx_add_gas_first:idx_add_gas_last,failed_layer,j,k))
            DO eq=1,n_eqns
                WRITE(*,'(A,I0,A,3(1X,ES23.15))') 'LIE_SPATIAL_FAILURE equation=',eq, &
                    ' before/rate/after=',state%q(eq,failed_layer,j,k), &
                    this%spatial_rate(eq,failed_layer,j,k),this%q_trial(eq,failed_layer,j,k)
                CALL spatial_operators(failed_layer)%diagnose_cell(j,k,eq)
            END DO
            IF (n_layers==2 .AND. layer_status==1) THEN
                IF (failed_layer==2) THEN
                    CALL spatial_operators(2)%diagnose_positivity(j,k,qp_pre_all(:,2,j,k), &
                        state%q(idx_totMassEqn,2,j,k),dt, &
                        lower=spatial_operators(1),lower_h_cell=qp_pre_all(idx_h,1,j,k))
                ELSE
                    CALL spatial_operators(1)%diagnose_positivity(j,k,qp_pre_all(:,1,j,k), &
                        state%q(idx_totMassEqn,1,j,k),dt)
                END IF
            END IF
            IF (layer_status==1)                                                                                      &
                CALL fatal_error('Lie spatial update: inadmissible conservative state')
            CALL fatal_error('Lie spatial state conversion rejected')

        END IF

        IF (this%lie_executor%packing_diagnostics) THEN
            ! Serial worklist order makes the first spatial witness deterministic.
            DO layer=1,n_layers
                packing_witness_written=.FALSE.

                DO l=1,domain%solve_cells
                    j=domain%j_cent(l)
                    k=domain%k_cent(l)
                    IF (sea_mass_removal_flag .AND. B_zone(j,k)==1) CYCLE
                    CALL report_packing_transition('spatial',t,dt,j,k,layer,-1,0,                                      &
                        state%q(:,layer,j,k),qp_pre_all(:,layer,j,k),                                                  &
                        this%q_trial(:,layer,j,k),this%qp_trial(:,layer,j,k),                                          &
                        rate=this%spatial_rate(:,layer,j,k),reported=packing_reported)

                    IF (packing_reported .AND. .NOT.packing_witness_written) THEN
                        ! Report the actual oriented flux and path terms for this first cell.
                        DO eq=1,n_eqns
                            CALL spatial_operators(layer)%diagnose_cell(j,k,eq)
                        END DO

                        packing_witness_written=.TRUE.
                    END IF
                END DO
            END DO
        END IF

        IF (front_j>0) THEN
            WRITE(*,'(A,ES24.16)') 'FRONT_MASS after_spatial L1=', &
                this%q_trial(idx_totMassEqn,1,front_j,front_k)
        END IF

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_spatial=this%profile_spatial+REAL(tock-tick,wp)/REAL(tick_rate,wp)
            tick=tock
        END IF
        IF (PRESENT(budget)) CALL collect_spatial_budget(this,state,domain,spatial_operators,dt,budget)
        ! Both one- and two-layer spatial candidates enter the same ordered
        ! Lie executor. There is no alternative or layer-specific commit path.

        ! OU is now the post-spatial fractional stage.  q_trial/qp_trial
        ! are valid only on the solve worklist, so stochastic%prepare_timestep
        ! uses the published state for inactive cells. Keep both published
        ! fluid arrays untouched until the final Lie transaction commits.
        DO layer=1,n_layers
            IF (.NOT.stochastic_enabled(layer) .AND. .NOT.transport_stochastic(layer)) CYCLE
            CALL stochastic(layer)%prepare_timestep(state,dt,transport_stochastic(layer), &
                this%q_trial(:,layer,:,:),this%qp_trial(:,layer,:,:),domain)
        END DO
        IF (PRESENT(stochastic_prepared_hook)) CALL stochastic_prepared_hook()
        ! Group 0 evaluates q^n but limits and applies to post-spatial q*.
        ! The geometry transaction supports deferred topography updates;
        ! it is not a recoverable timestep or retry mechanism.
        needs_geometry_update=this%lie_executor%has_bed_group
        IF (needs_geometry_update) CALL begin_geometry_transaction(sparse=.TRUE.)
        IF (PRESENT(budget)) THEN
            IF (n_layers==2) THEN
                CALL execute_lie_source_groups_budget(this%lie_executor,state,this%q_trial,this%qp_trial,dt,domain,    &
                    stochastic(1)%effective_Z,t,state%q,qp_pre_all,source_step_failed,source_failure,                  &
                    thermal,rheology,pore_pressure,pore_caches,mass_config,                                            &
                    transport_stochastic,pore_enabled,stochastic_enabled,                                              &
                    stochastic_values_l2=stochastic(2)%effective_Z,budget=budget)
            ELSE
                CALL execute_lie_source_groups_budget(this%lie_executor,state,this%q_trial,this%qp_trial,dt,domain,    &
                    stochastic(1)%effective_Z,t,state%q,qp_pre_all,source_step_failed,source_failure,                  &
                    thermal,rheology,pore_pressure,pore_caches,mass_config,                                            &
                    transport_stochastic,pore_enabled,stochastic_enabled,budget=budget)
            END IF
        ELSE
            IF (n_layers==2) THEN
                CALL execute_lie_source_groups(this%lie_executor,state,this%q_trial,this%qp_trial,dt,domain,           &
                    stochastic(1)%effective_Z,t,state%q,qp_pre_all,source_step_failed,source_failure,                  &
                    thermal,rheology,pore_pressure,pore_caches,mass_config,                                            &
                    transport_stochastic,pore_enabled,stochastic_enabled,                                              &
                    stochastic_values_l2=stochastic(2)%effective_Z)
            ELSE
                CALL execute_lie_source_groups(this%lie_executor,state,this%q_trial,this%qp_trial,dt,domain,           &
                    stochastic(1)%effective_Z,t,state%q,qp_pre_all,source_step_failed,source_failure,                  &
                    thermal,rheology,pore_pressure,pore_caches,mass_config,                                            &
                    transport_stochastic,pore_enabled,stochastic_enabled)
            END IF
        END IF
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_source_executor=this%profile_source_executor+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF

        ! A source failure is fatal: no restoration or timestep retry.
        IF (source_step_failed) CALL fatal_error('Lie timestep failed: '//TRIM(source_failure))

        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_sources=this%profile_sources+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF
        IF (front_j>0) THEN
            WRITE(*,'(A,ES24.16)') 'FRONT_MASS after_sources L1=', &
                this%q_trial(idx_totMassEqn,1,front_j,front_k)
        END IF

        IF (PRESENT(budget)) CALL collect_lie_budget(this,domain,budget)

        ! Publish the accepted fluid fields only after all Lie source groups return.
        ! The integrator owns evolving inventories; geometry owns only bed caches.
        IF (this%profile_enabled) CALL SYSTEM_CLOCK(tick,tick_rate)
        ! Publish both layer slots from one accepted transaction, using
        ! only the shared solve worklist after every source group succeeded.
        !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(l,j,k)
        DO l=1,domain%solve_cells
            j=domain%j_cent(l)
            k=domain%k_cent(l)
            state%q(:,:,j,k)=this%q_trial(:,:,j,k)
            state%qp(:,:,j,k)=this%qp_trial(:,:,j,k)
            ! The fixed outer boundary is not reset by check_solve.
            IF (j>1 .AND. j<comp_cells_x .AND. k>1 .AND. k<comp_cells_y) &
                domain%solve_mask(j,k)=ANY(this%q_trial(idx_totMassEqn,1:n_layers,j,k)>0.0_wp)
        END DO
        !$OMP END PARALLEL DO
        domain%committed_mask_ready=.TRUE.
        IF (front_j>0) THEN
            WRITE(*,'(A,ES24.16)') 'FRONT_MASS published L1=', &
                state%q(idx_totMassEqn,1,front_j,front_k)
        END IF
        ! The source executor refreshed substrate aggregates after its cell sweep.
        ! Recomputing them here would traverse the whole domain a second time.
        IF (needs_geometry_update) CALL commit_geometry_transaction
        IF (this%profile_enabled) THEN
            CALL SYSTEM_CLOCK(tock)
            this%profile_publish=this%profile_publish+REAL(tock-tick,wp)/REAL(tick_rate,wp)
        END IF
    END SUBROUTINE advance_lie

    !> @brief Assemble and validate one layer's post-spatial cell candidate.
    !> @details Identical kernel for either layer; no committed state is changed.
    !> An invalid conservative candidate is rejected before sea removal, as in
    !> the original Lie stage. Status is 0 (accepted), 1 (inadmissible mass) or
    !> 2 (failed primitive conversion). Reuse the pre-step primitives when the
    !> conservative vector is identical; otherwise decode with the layer's
    !> profile-aware map. Dry and absorbing sea cells receive the dry reference.
    !> @param[in] q_before Pre-spatial conservative cell state.
    !> @param[in] qp_before Pre-spatial primitive cell state.
    !> @param[in] rate Conservative spatial residual per unit time.
    !> @param[in] dt Integration time increment.
    !> @param[in] sea_cell Sea removal enabled for this cell.
    !> @param[out] q_candidate Conservative spatial update candidate.
    !> @param[out] qp_candidate Converted primitive candidate.
    !> @param[out] status Zero if admissible; nonzero on failed spatial conversion.
    !> @param[in] profile Optional canonical table of the layer being advanced.
    SUBROUTINE update_spatial_cell(q_before,qp_before,rate,dt,sea_cell,q_candidate,qp_candidate,status,profile)

        !> Pre-spatial conservative cell state.
        REAL(wp), INTENT(IN) :: q_before(n_vars)

        !> Pre-spatial primitive cell state.
        REAL(wp), INTENT(IN) :: qp_before(n_vars)

        !> Conservative spatial residual per unit time.
        REAL(wp), INTENT(IN) :: rate(n_eqns)

        !> Integration time increment.
        REAL(wp), INTENT(IN) :: dt

        !> Sea removal enabled for this cell.
        LOGICAL, INTENT(IN) :: sea_cell

        !> Conservative spatial update candidate.
        REAL(wp), INTENT(OUT) :: q_candidate(n_vars)

        !> Converted primitive candidate.
        REAL(wp), INTENT(OUT) :: qp_candidate(n_vars)

        !> Zero if admissible; nonzero on failed spatial conversion.
        INTEGER, INTENT(OUT) :: status

        !> Optional canonical table of the layer being advanced.
        TYPE(profile_table_type), INTENT(IN), OPTIONAL :: profile

        !> Whether the conservative/primitive conversion accepted the state.
        LOGICAL :: conversion_ok

        status=0
        q_candidate(1:n_eqns)=q_before(1:n_eqns)-dt*rate
        IF (n_vars>n_eqns) q_candidate(n_eqns+1:n_vars)=q_before(n_eqns+1:n_vars)
        IF (.NOT.conservative_mass_admissible(q_candidate(1:n_eqns))) THEN
            status=1
            RETURN
        END IF

        ! Sea removal is a physical sink, applied only to a valid spatial candidate.
        IF (sea_cell) THEN
            q_candidate=0.0_wp
            CALL initialize_dry_physical_cell(qp_candidate)
            RETURN
        END IF

        IF (q_candidate(idx_totMassEqn)>0.0_wp) THEN
            IF (ALL(q_candidate==q_before)) THEN
                qp_candidate=qp_before
            ELSE
                CALL conservative_to_primitive(q_candidate,qp_candidate,accepted=conversion_ok,profile=profile)
                IF (.NOT.conversion_ok) status=2
            END IF
        ELSE
            CALL initialize_dry_physical_cell(qp_candidate)
        END IF
    END SUBROUTINE update_spatial_cell

    !> @brief Accumulate independent boundary transfer and accepted spatial inventories.
    !> @details Runs only on opt-in, outside the production OpenMP sweeps.
    !> Integrate the boundary flux independently of the assembled residual and
    !> actual conservative increment. Book sea removal separately and save
    !> the accepted post-spatial mass and thermal content for the Lie comparison.
    !> @param[in,out] this Workspace holding spatial trial and diagnostic snapshot.
    !> @param[in] state Unchanged pre-step conservative state.
    !> @param[in] domain Active-cell and face worklists for this step.
    !> @param[in] spatial_operators Evaluated layer-specific spatial operators.
    !> @param[in] dt Accepted timestep [s].
    !> @param[in,out] budget Cumulative ledger, in kg and J.
    SUBROUTINE collect_spatial_budget(this,state,domain,spatial_operators,dt,budget)
        USE geometry_2d, ONLY : dx,dy

        !> Workspace holding spatial trial and diagnostic snapshot.
        CLASS(time_integration_workspace_type), INTENT(INOUT) :: this

        !> Unchanged pre-step conservative state.
        CLASS(state_type), INTENT(IN) :: state

        !> Active-cell and face worklists for this step.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Evaluated layer-specific spatial operators.
        CLASS(spatial_operator_type), INTENT(IN) :: spatial_operators(:)

        !> Accepted timestep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Cumulative ledger, in kg and J.
        TYPE(conservation_budget_type), INTENT(INOUT) :: budget

        !> Integrated mass/energy transport at external boundaries.
        REAL(wp) :: boundary(2)

        !> Accepted spatial mass/energy change, summed over active cells before area weighting.
        REAL(wp) :: spatial(2)

        !> Mass/energy change from the assembled spatial rates before area weighting.
        REAL(wp) :: assembled(2)

        !> Mass/energy removed by the sea-cell sink before area weighting.
        REAL(wp) :: removed(2)

        !> Selected cell mass/energy inventories before the spatial update.
        REAL(wp) :: before(2)

        !> Mass/energy increment accumulated for the current ledger stage.
        REAL(wp) :: increment(2)

        !> Horizontal computational-cell area [m2].
        REAL(wp) :: area

        !> Mobile layer index.
        INTEGER :: layer

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Conservative equation index selected for diagnostics or the mass/energy ledger.
        INTEGER :: eq(2)

        IF (.NOT.ALLOCATED(this%budget_post_spatial))                                                                  &
            ALLOCATE(this%budget_post_spatial(2,n_layers,comp_cells_x*comp_cells_y))

        eq=[idx_totMassEqn,idx_engyEqn]
        area=dx*dy

        ! Separate boundary flux, assembled update, observed update and sea sink.
        DO layer=1,n_layers
            CALL spatial_operators(layer)%boundary_inventory_rate(domain,boundary)
            spatial=0.0_wp
            assembled=0.0_wp
            removed=0.0_wp

            DO l=1,domain%solve_cells
                j=domain%j_cent(l)
                k=domain%k_cent(l)
                before=state%q(eq,layer,j,k)
                increment=-dt*this%spatial_rate(eq,layer,j,k)
                this%budget_post_spatial(:,layer,l)=this%q_trial(eq,layer,j,k)
                assembled=assembled+increment
                spatial=spatial+(this%q_trial(eq,layer,j,k)-before)
                IF (sea_mass_removal_flag .AND. B_zone(j,k)==1) removed=removed+(before+increment)
            END DO

            budget%boundary_in(:,layer)=budget%boundary_in(:,layer)+dt*boundary
            budget%spatial_rate_change(:,layer)=budget%spatial_rate_change(:,layer)+area*assembled
            budget%spatial_change(:,layer)=budget%spatial_change(:,layer)+area*spatial
            budget%sea_removed(:,layer)=budget%sea_removed(:,layer)+area*removed
        END DO
    END SUBROUTINE collect_spatial_budget

    !> @brief Measure accepted net post-spatial Lie changes before publication.
    !> @details Uses local differences; does not independently validate source rates.
    !> Sum final candidate minus saved post-spatial inventories in fixed worklist
    !> order per layer, multiplying by horizontal cell area. This measures the
    !> actual net increment independently of the source-category ledger.
    !> @param[in] this Workspace with final trial and saved post-spatial inventories.
    !> @param[in] domain Unchanged active-cell worklist.
    !> @param[in,out] budget Cumulative ledger, in kg and J.
    SUBROUTINE collect_lie_budget(this,domain,budget)
        USE geometry_2d, ONLY : dx,dy

        !> Workspace with final trial and saved post-spatial inventories.
        CLASS(time_integration_workspace_type), INTENT(IN) :: this

        !> Unchanged active-cell worklist.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Cumulative ledger, in kg and J.
        TYPE(conservation_budget_type), INTENT(INOUT) :: budget

        !> Mass/energy increment accumulated for the current ledger stage.
        REAL(wp) :: increment(2)

        !> Mobile layer index.
        INTEGER :: layer

        !> Entry index in the current compact worklist.
        INTEGER :: l

        !> Cartesian x-cell or x-face index.
        INTEGER :: j

        !> Cartesian y-cell or y-face index.
        INTEGER :: k

        !> Conservative equation index selected for diagnostics or the mass/energy ledger.
        INTEGER :: eq(2)

        eq=[idx_totMassEqn,idx_engyEqn]

        ! Integrate the observed post-spatial increment in deterministic cell order.
        DO layer=1,n_layers
            increment=0.0_wp

            DO l=1,domain%solve_cells
                j=domain%j_cent(l)
                k=domain%k_cent(l)
                increment=increment+(this%q_trial(eq,layer,j,k)-this%budget_post_spatial(:,layer,l))
            END DO

            budget%lie_change(:,layer)=budget%lie_change(:,layer)+dx*dy*increment
        END DO
    END SUBROUTINE collect_lie_budget

    !> @brief Release previously allocated integration workspaces.
    !> @details Emit the enabled profile summaries before finalizing the source
    !> executor and deallocating residual, trial, status and budget arrays.
    !> Timers for nested stages are not independent additive durations.
    !> @param[in,out] this Integration workspace to release.
    SUBROUTINE finalize_time_integration(this)

        !> Integration workspace to release.
        CLASS(time_integration_workspace_type), INTENT(INOUT) :: this
        IF (this%profile_enabled) CALL report_lie_source_profile()
        IF (this%profile_enabled) THEN
            WRITE(*,'(A,I0)') 'LIE_PROFILE steps=',this%profile_calls
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE spatial_prepare_seconds=',this%profile_prepare
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE spatial_update_seconds=',this%profile_spatial
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE source_groups_seconds=',this%profile_sources
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE source_executor_seconds=',this%profile_source_executor
            WRITE(*,'(A,ES15.7)') 'LIE_PROFILE publish_seconds=',this%profile_publish
        END IF
        CALL finalize_lie_source_executor(this%lie_executor)
        IF (ALLOCATED(this%spatial_rate)) DEALLOCATE(this%spatial_rate)
        IF (ALLOCATED(this%qp_before)) DEALLOCATE(this%qp_before)
        IF (ALLOCATED(this%q_trial)) DEALLOCATE(this%q_trial)
        IF (ALLOCATED(this%qp_trial)) DEALLOCATE(this%qp_trial)
        IF (ALLOCATED(this%cell_status)) DEALLOCATE(this%cell_status)
        IF (ALLOCATED(this%budget_post_spatial)) DEALLOCATE(this%budget_post_spatial)
    END SUBROUTINE finalize_time_integration

END MODULE time_integration_2d
