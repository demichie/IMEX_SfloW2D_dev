!> @file stochastic_module.f90
!> @brief Layer-local Ornstein-Uhlenbeck state and stochastic rheology.
!> @details Owns per-layer Gaussian OU workspaces and their derived effective friction
!> fluctuations. Samples intrinsic random noise outside parallel cell sweeps,
!> optionally applies spatial Gaussian convolution, and advances the field
!> with Euler-Maruyama. Conservative transport uses M*Z, never the transformed
!> friction fluctuation. L2 preserves its independent RNG state.

!********************************************************************************
!> @brief Evolve stochastic Ornstein-Uhlenbeck fields and their effective rheological values.
!> @details Own the per-layer stochastic workspace and advance the Gaussian OU state Z.
!> Keep its conservative transport M*Z separate from the transformed effective_Z
!> supplied to friction. Generate random samples outside parallel cell updates;
!> preserve the independent upper-layer RNG state when active.
!> \date 11/06/2025
!> @author Zeno Geddo
!********************************************************************************

MODULE stochastic_module
    USE parameters_2d, ONLY : idx_totMassEqn, wp, idx_stoch, idx_u, idx_v
    USE parameters_2d, ONLY : idx_h
    USE rheology_parameters_2d, ONLY : rheology_config_type

    USE domain_2d, ONLY: domain_type
    USE state_fields, ONLY: state_type
    USE geometry_2d, ONLY : cell_size, comp_cells_x, comp_cells_y
    USE stochastic_random_2d, ONLY : initialize_stochastic_rng, gaussian_noise

    ! Canonical configuration controlling the Ornstein-Uhlenbeck process.

    !> @brief Canonical OU parameters, transformation and transport selection for one layer.
    TYPE :: stochastic_config_type

        !> Sign-transform parameter for the effective fluctuation [-].
        REAL(wp) :: sym_noise=0.0_wp

        !> Ornstein-Uhlenbeck correlation time [s].
        REAL(wp) :: tau_stochastic=-1.0_wp

        !> Maximum OU noise intensity.
        REAL(wp) :: std_max=-1.0_wp

        !> Minimum OU noise intensity.
        REAL(wp) :: std_min=-1.0_wp

        !> Velocity-squared transition scale.
        REAL(wp) :: std_slope_factor=-1.0_wp

        !> Velocity scale used to configure the intensity transition [m/s].
        REAL(wp) :: noise_activation_velocity=-1.0_wp

        !> Exponent of the effective-noise transform.
        REAL(wp) :: noise_pow_val=-1.0_wp

        !> Gaussian spatial correlation length [m].
        REAL(wp) :: length_spatial_corr=0.0_wp

        !> Requested RNG seed; negative selects the processor seed.
        INTEGER :: stochastic_seed=-1

        !> True when the mass-weighted stochastic scalar is transported.
        LOGICAL :: stochastic_transport_flag=.FALSE.
    END TYPE stochastic_config_type

    !> Authoritative stochastic configuration of the lower layer.
    TYPE(stochastic_config_type), TARGET :: stochastic_l1

    !> Authoritative stochastic configuration of the upper layer.
    TYPE(stochastic_config_type), TARGET :: stochastic_l2

    !> \brief Gaussian OU state, friction-only transformation and correlation kernel.
    !> \details Z and effective_Z are cell maps; only Z is conservatively transported
    !>          and checkpointed. Friction receives the separately derived effective_Z.
    TYPE :: stochastic_workspace_type
        !> Non-owning canonical OU and matched rheology configurations.
        TYPE(stochastic_config_type), POINTER :: config=>NULL()
        !> Non-owning rheology configuration matched to the same layer as OU noise.
        TYPE(rheology_config_type), POINTER :: rheology=>NULL()

        !> State layer slot owned by this workspace.
        INTEGER :: layer=1

        !> Independent upper-layer RNG state; layer 1 uses the legacy global stream.
        INTEGER, ALLOCATABLE :: rng_state(:)

        !> Stochastic field at cell centers
        REAL(wp), ALLOCATABLE :: Z(:,:)

        !> Possibly transformed fluctuation passed to the friction law. Z remains
        !> the Gaussian OU state transported through the conservative variable M*Z.
        REAL(wp), ALLOCATABLE :: effective_Z(:,:)

        !> Spatial-correlation convolution kernel
        REAL(wp), ALLOCATABLE :: conv_kernel(:,:)

    CONTAINS

        PROCEDURE :: initialize => initialize_stochastic_workspace
        PROCEDURE :: finalize => finalize_stochastic_workspace
        PROCEDURE :: initialize_steady => getSteadyStateZ
        PROCEDURE :: generate_kernel => genConvolutionKernel
        PROCEDURE :: update => update_stochastic_variable
        PROCEDURE :: prepare_timestep => prepare_stochastic_timestep
        PROCEDURE :: refresh_effective => refresh_effective_stochastic_field

    END TYPE stochastic_workspace_type

CONTAINS

    !> \brief Allocate OU/friction fields and seed the generator when stochastic physics is enabled.
    !> @details Borrow the canonical layer configuration and rheology, allocate zeroed
    !> OU and effective fields on the computational grid, and initialize the
    !> intrinsic RNG only for active stochastic physics. For L2 save the global
    !> stream, seed and store the private stream, then restore the global stream.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !> @param[in] config Stable-lifetime canonical OU configuration for this layer.
    !> @param[in] rheology Stable-lifetime canonical rheology for the same layer.
    !> @param[in] layer Optional state layer slot, defaults to L1 for direct calls.

    SUBROUTINE initialize_stochastic_workspace(this,config,rheology,layer)

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        !> Stable-lifetime canonical OU configuration for this layer.
        TYPE(stochastic_config_type), TARGET, INTENT(IN) :: config

        !> Stable-lifetime canonical rheology for the same layer.
        TYPE(rheology_config_type), TARGET, INTENT(IN) :: rheology

        !> Optional state layer slot, defaults to L1 for direct calls.
        INTEGER, INTENT(IN), OPTIONAL :: layer

        !> Length of the processor RNG seed vector.
        INTEGER :: seed_size

        !> Saved processor RNG state used while operating on a layer-specific stream.
        INTEGER, ALLOCATABLE :: global_rng(:)

        this%layer=1
        IF (PRESENT(layer)) this%layer=layer
        IF (this%layer<1 .OR. this%layer>2) ERROR STOP 'Invalid stochastic layer slot'
        this%config=>config
        this%rheology=>rheology
        IF ( ALLOCATED(this%Z) ) DEALLOCATE(this%Z)
        ALLOCATE(this%Z(comp_cells_x,comp_cells_y))
        this%Z = 0.0_wp

        IF ( ALLOCATED(this%effective_Z) ) DEALLOCATE(this%effective_Z)
        ALLOCATE(this%effective_Z(comp_cells_x,comp_cells_y))
        this%effective_Z = 0.0_wp

        IF (ALLOCATED(this%rng_state)) DEALLOCATE(this%rng_state)
        IF (rheology%stochastic_rheology_flag .OR. config%stochastic_transport_flag) THEN
            ! The process-wide generator remains the canonical L1 stream,
            ! including the state recorded by legacy binary restart files.
            IF (this%layer==2) THEN
                CALL random_seed(SIZE=seed_size)
                ALLOCATE(global_rng(seed_size),this%rng_state(seed_size))
                CALL random_seed(GET=global_rng)
            END IF
            CALL initialize_stochastic_rng(config%stochastic_seed)
            IF (this%layer==2) THEN
                CALL random_seed(GET=this%rng_state)
                CALL random_seed(PUT=global_rng)
            END IF
        END IF

    END SUBROUTINE initialize_stochastic_workspace

    !> \brief Release OU, effective-friction and convolution-kernel fields.
    !> @details Release allocated field, convolution and RNG storage; reset the layer
    !> slot and nullify the borrowed configuration pointers. Canonical settings
    !> are not deallocated by the workspace.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.

    SUBROUTINE finalize_stochastic_workspace(this)

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        IF ( ALLOCATED(this%Z) ) DEALLOCATE(this%Z)
        IF ( ALLOCATED(this%effective_Z) ) DEALLOCATE(this%effective_Z)
        IF ( ALLOCATED(this%conv_kernel) ) DEALLOCATE(this%conv_kernel)
        IF (ALLOCATED(this%rng_state)) DEALLOCATE(this%rng_state)
        this%layer=1
        NULLIFY(this%config,this%rheology)

    END SUBROUTINE finalize_stochastic_workspace

    !> \brief Burn in the OU field and initialize the transported stochastic state when configured.
    !> @details Initialize Z to zero and burn in for ten correlation times using steps
    !> of 0.1*tau. Generate the spatial kernel if enabled. For transported
    !> stochastic physics initialize Z and M*Z on solve cells; otherwise clear
    !> the optional transported slot. This is a finite initialization procedure.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !> \param[in,out] state Current flow state; stochastic q/qp entries are initialized after
    !> burn-in
    !>                      when transport is enabled.
    !> \param[in] domain Active-cell/face lists and reconstruction halo for this simulation.
    !> \param[in] transport_enabled Selected layer stochastic transport activation.
    !>
    !> \note This is a finite burn-in, not a proof of statistical stationarity when the
    !>       velocity-dependent noise intensity changes.

    SUBROUTINE getSteadyStateZ(this, state, domain, transport_enabled)
    ! The finite burn-in is not a stationarity test: the noise intensity may vary in space and time.
    IMPLICIT none

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        !> Current flow state; stochastic q/qp entries are initialized after burn-in when transport
        !> is enabled.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Active-cell/face lists and reconstruction halo for this simulation.
        CLASS(domain_type), INTENT(IN) :: domain

        !> Selected layer stochastic transport activation.
        LOGICAL, INTENT(IN) :: transport_enabled

        !> Horizontal x-cell index.
        INTEGER :: j

        !> Horizontal y-cell index.
        INTEGER :: k

        !> Index in the active-cell worklist.
        INTEGER :: l

        !> Burn-in integration step index.
        INTEGER :: i

        !> Number of finite burn-in integration steps.
        INTEGER :: n_iter

        !> Burn-in integration interval [s].
        REAL(wp) :: dt

        !> Finite OU burn-in duration [s].
        REAL(wp) :: t_steady

        ! Initialize all stochastic process to zero
        this%Z = 0.0_wp

        ! Define how many iteration to do for the burn in
        t_steady = 10_wp * this%config%tau_stochastic
        dt = 0.1_wp * this%config%tau_stochastic
        n_iter = CEILING(t_steady/dt)

        ! Allocate and compute convolution kernel if needed (will be keept in memory)
        IF (this%config%length_spatial_corr > 0.0_wp) THEN
            CALL this%generate_kernel()

        END IF

        ! Evolve the OU field through the finite burn-in interval.
        DO i=1,n_iter
            CALL this%update(state, dt)

        END DO

        IF (transport_enabled) THEN

            !$OMP PARALLEL DO private(j,k)

            DO l = 1,domain%solve_cells

                j = domain%j_cent(l)
                k = domain%k_cent(l)

                state%qp(idx_stoch,this%layer,j,k) = this%Z(j,k)
                state%q(idx_stoch,this%layer,j,k) = state%q(idx_totMassEqn,this%layer,j,k) *                           &
                    this%Z(j,k)

            END DO

            !$OMP END PARALLEL DO

            WRITE(*,*) 'end stochastic initialization'

        ELSEIF (idx_stoch>0) THEN
            state%q(idx_stoch,this%layer,:,:)=0.0_wp
            state%qp(idx_stoch,this%layer,:,:)=0.0_wp

        END IF

        RETURN

    END SUBROUTINE getSteadyStateZ

    !> \brief Build the normalized spatial-correlation convolution kernel.
    !> @details Use a Gaussian bandwidth of half the spatial correlation length and
    !> support extending at least four bandwidths in each Cartesian direction.
    !> Sample at cell-size offsets on an odd grid and normalize the discrete
    !> weights by their sum. The convolution uses zero padding at grid edges.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !>
    !> \note Reads length_spatial_corr and cell_size; writes this%conv_kernel for subsequent spatial
    !>       filtering of Gaussian samples.

    SUBROUTINE genConvolutionKernel(this)
    IMPLICIT none

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        !> Half-width of the discrete correlation kernel in cells.
        INTEGER :: half_width

        !> Number of sample points along each kernel direction.
        INTEGER :: n_nodes_per_dim

        !> Index of a Gaussian kernel sample in x.
        INTEGER :: x_index

        !> Index of a Gaussian kernel sample in y.
        INTEGER :: y_index

        !> Gaussian standard-deviation parameter [m].
        REAL(wp) :: bandwidth

        !> Kernel sample x offset [m].
        REAL(wp) :: x

        !> Kernel sample y offset [m].
        REAL(wp) :: y

        ! The thesis defines length_spatial_corr as l and the kernel bandwidth
        ! as l/2 (Eq. D.32).
        bandwidth = 0.5_wp * this%config%length_spatial_corr
        ! Four bandwidths on either side retain all but a negligible Gaussian tail.
        half_width = MAX(1, CEILING(4.0_wp * bandwidth / cell_size))
        n_nodes_per_dim = 2 * half_width + 1

        ! Allocate the output array
        IF (ALLOCATED(this%conv_kernel)) DEALLOCATE(this%conv_kernel)
        ALLOCATE(this%conv_kernel(n_nodes_per_dim,                                                                     &
                n_nodes_per_dim))

        ! Compute 2D Gaussian values (at centers of cells)
        ! Sample the centered Gaussian on the discrete support.
        DO y_index = 1, n_nodes_per_dim

            DO x_index = 1, n_nodes_per_dim
                x = cell_size * REAL(x_index - half_width - 1, wp)
                y = cell_size * REAL(y_index - half_width - 1, wp)
                this%conv_kernel(x_index, y_index) = evalGaussian2d(x, y, this%config)

            END DO

        END DO

        ! Renormalize values of the kernel
        this%conv_kernel = this%conv_kernel / SUM(this%conv_kernel)

    END SUBROUTINE genConvolutionKernel

    !> \brief Sample the centered Gaussian used to construct the spatial-correlation kernel.
    !> @details Evaluate the centered two-dimensional Gaussian density at (x,y) with
    !> standard deviation length_spatial_corr/2 and normalization 2*pi*s**2.
    !>
    !> \param[in] x X displacement from the correlation-kernel centre [m].
    !> \param[in] y Y displacement from the correlation-kernel centre [m].
    !> \return Gaussian kernel value at the requested spatial offset.
    !>
    !> \note Uses standard deviation length_spatial_corr/2; called for positive correlation length.

    !> @param[in] config Canonical layer Gaussian-correlation parameters.
    REAL(wp) FUNCTION evalGaussian2d(x, y, config)
        ! Sample the centered isotropic Gaussian kernel Q^(1/2).
    IMPLICIT none

        !> X displacement from the correlation-kernel centre [m].
        REAL(wp), INTENT(IN) :: x

        !> Y displacement from the correlation-kernel centre [m].
        REAL(wp), INTENT(IN) :: y

        !> Canonical layer Gaussian-correlation parameters.
        TYPE(stochastic_config_type), INTENT(IN) :: config

        !> Gaussian standard-deviation parameter [m].
        REAL(wp) :: s

        !> The mathematical constant pi.
        REAL(wp) :: PI

        s = 0.5_wp * config%length_spatial_corr
        PI = ACOS(-1.0_wp)
        evalGaussian2d = EXP(-0.5_wp * (((x/s)**2) + ((y/s)**2))) /                                                    &
                                (2.0_wp * PI * s**2)

    END FUNCTION evalGaussian2d

    !> \brief Advance the OU field by Euler-Maruyama using velocity-dependent noise intensity.
    !> @details Draw a full grid of Gaussian innovations, temporarily switching to the
    !> private L2 stream if allocated. Optionally convolve the samples. For
    !> each cell select the current candidate state on the solve worklist,
    !> otherwise the stored state, and evaluate the local noise intensity.
    !> Advance Z with Euler-Maruyama and refresh the derived friction field.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !> \param[in] dt Time increment [s].

    !> @param[in] trial_q Trial conservative state.
    !> @param[in] trial_qp Trial primitive state.
    !> @param[in] domain Computational domain.
    SUBROUTINE update_stochastic_variable(this, state, dt, trial_q, trial_qp, domain)
        ! OU evolution is a fractional step distinct from conservative transport.
    IMPLICIT NONE

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        !> Trial conservative state.
        REAL(wp), INTENT(IN), OPTIONAL :: trial_q(:,:,:)

        !> Trial primitive state.
        REAL(wp), INTENT(IN), OPTIONAL :: trial_qp(:,:,:)

        !> Computational domain.
        CLASS(domain_type), INTENT(IN), OPTIONAL :: domain

        !> Horizontal x-cell index.
        INTEGER :: j

        !> Horizontal y-cell index.
        INTEGER :: k

        !> Number of Gaussian samples on the complete computational grid.
        INTEGER :: noise_size

        !> Saved processor RNG state used while operating on a layer-specific stream.
        INTEGER, ALLOCATABLE :: global_rng(:)

        !> Time increment [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local OU noise intensity for the current cell.
        REAL(wp) :: sigma_noise

        !> Grid of Gaussian draws, optionally spatially convolved.
        REAL(wp) :: noise(comp_cells_x, comp_cells_y)

        !> Temporary grid of spatially correlated Gaussian draws.
        REAL(wp) :: conv_result(comp_cells_x, comp_cells_y)

        ! Draw random numbers serially before the OpenMP update: thread scheduling
        ! must not change the random stream associated with a fixed seed.
        ! Generate standard Gaussian noise over the entire domain: N(0,1).
        noise_size = comp_cells_x*comp_cells_y
        ! Restore and advance only this layer's stream. The Gaussian draws
        ! remain serial and independent of OpenMP cell scheduling.
        IF (ALLOCATED(this%rng_state)) THEN
            ALLOCATE(global_rng(SIZE(this%rng_state)))
            CALL random_seed(GET=global_rng)
            CALL random_seed(PUT=this%rng_state)
        END IF
        noise = RESHAPE(gaussian_noise(noise_size),                                                                    &
            [comp_cells_x, comp_cells_y])
        IF (ALLOCATED(this%rng_state)) THEN
            CALL random_seed(GET=this%rng_state)
            CALL random_seed(PUT=global_rng)
        END IF

        ! Convolve the gaussian noise to introduce spatial correlation if needed
        IF (this%config%length_spatial_corr > 0.0_wp) THEN
            ! (for convenience, the conv_kernel is generated only once before the burn in)
            CALL convolve_2d(noise, this%conv_kernel, conv_result)
            noise = conv_result

        END IF

        ! Evolve dry cells too, so an OU state exists when they become wet later.
        ! Parallelism here changes neither random-number generation nor ownership.
        !$OMP PARALLEL
        !$OMP DO private(j,k,sigma_noise)
        ! Use a fixed grid traversal after generating all random draws.
        DO k = 1,comp_cells_y

            DO j = 1,comp_cells_x
                ! Update the Ornstein-Uhlenback process
                IF (PRESENT(trial_q) .AND. PRESENT(trial_qp) .AND. PRESENT(domain)) THEN
                    IF (domain%solve_mask(j,k)) THEN
                        sigma_noise=getSigmaNoise_from_values(trial_q(idx_totMassEqn,j,k),                            &
                            trial_qp(idx_u,j,k)**2+trial_qp(idx_v,j,k)**2,this%config,this%rheology)
                    ELSE
                        sigma_noise=getSigmaNoise(state,j,k,this%config,this%rheology,this%layer)
                    END IF
                ELSE
                    sigma_noise=getSigmaNoise(state,j,k,this%config,this%rheology,this%layer)
                END IF
                this%Z(j,k) = EulerMaruyamaScheme(                                                                     &
                    this%Z(j,k), dt, sigma_noise, noise(j,k),this%config)

            END DO

        END DO
        !$OMP END DO
        !$OMP END PARALLEL


        CALL this%refresh_effective

    END SUBROUTINE update_stochastic_variable

    !> \brief Apply the OU fractional step and initialize conservative stochastic transport.
    !> @details For transported Z recover the wet-cell value from M*Z/M, overriding
    !> with the staged candidate on solve cells when supplied. Apply the OU
    !> fractional step. Write the updated Z and M*Z to the candidate or canonical
    !> state, zeroing negligible-mass or disabled transport slots. The random
    !> field outside the wet region still evolves in the workspace.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !> \param[in,out] state Current flow state; transported stochastic q/qp entries are updated
    !> after
    !>                      the OU step.
    !> \param[in] dt Time increment [s].
    !> \param[in] transport_enabled Selected layer stochastic transport activation.

    !> @param[in,out] trial_q Trial conservative state.
    !> @param[in,out] trial_qp Trial primitive state.
    !> @param[in] domain Computational domain.
    SUBROUTINE prepare_stochastic_timestep(this,state,dt,transport_enabled,trial_q,trial_qp,domain)
        ! In the production Lie path, evolve OU after the spatial transport,
        ! using post-spatial candidates without publishing the fluid state.

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        !> Current flow state; transported stochastic q/qp entries are updated after the OU step.
        CLASS(state_type), INTENT(INOUT) :: state

        !> Time increment [s].
        REAL(wp), INTENT(IN) :: dt

        !> Selected layer stochastic transport activation.
        LOGICAL, INTENT(IN) :: transport_enabled

        !> Trial conservative state.
        REAL(wp), INTENT(INOUT), OPTIONAL :: trial_q(:,:,:)

        !> Trial primitive state.
        REAL(wp), INTENT(INOUT), OPTIONAL :: trial_qp(:,:,:)

        !> Computational domain.
        CLASS(domain_type), INTENT(IN), OPTIONAL :: domain

        !> Index in the active-cell worklist.
        INTEGER :: l

        !> Horizontal x-cell index.
        INTEGER :: j

        !> Horizontal y-cell index.
        INTEGER :: k

        !> True when the unpublished spatial candidate supplies the local state.
        LOGICAL :: use_trial

        use_trial=PRESENT(trial_q) .AND. PRESENT(trial_qp) .AND. PRESENT(domain)
        IF (transport_enabled) THEN
            ! The transported conservative scalar determines Z in wet cells.
            ! Outside the active solve set its published state is authoritative.
            WHERE (state%q(idx_totMassEqn,this%layer,:,:) > EPSILON(1.0_wp))
                this%Z=state%q(idx_stoch,this%layer,:,:)/state%q(idx_totMassEqn,this%layer,:,:)
            END WHERE
            IF (use_trial) THEN
                DO l=1,domain%solve_cells
                    j=domain%j_cent(l)
                    k=domain%k_cent(l)
                    IF (trial_q(idx_totMassEqn,j,k)>EPSILON(1.0_wp))                                     &
                        this%Z(j,k)=trial_q(idx_stoch,j,k)/trial_q(idx_totMassEqn,j,k)
                END DO
            END IF
        END IF

        IF (use_trial) THEN
            CALL this%update(state,dt,trial_q,trial_qp,domain)
        ELSE
            CALL this%update(state,dt)
        END IF

        IF (transport_enabled) THEN
            IF (use_trial) THEN
                ! Modify only candidate cells, not the published state.
                DO l=1,domain%solve_cells
                    j=domain%j_cent(l)
                    k=domain%k_cent(l)
                    IF (trial_q(idx_totMassEqn,j,k)>EPSILON(1.0_wp)) THEN
                        trial_q(idx_stoch,j,k)=trial_q(idx_totMassEqn,j,k)*this%Z(j,k)
                        trial_qp(idx_stoch,j,k)=this%Z(j,k)
                    ELSE
                        trial_q(idx_stoch,j,k)=0.0_wp
                        trial_qp(idx_stoch,j,k)=0.0_wp
                    END IF
                END DO
            ELSE
                ! Legacy/direct callers retain their published-state contract.
                WHERE (state%q(idx_totMassEqn,this%layer,:,:) > EPSILON(1.0_wp))
                    state%q(idx_stoch,this%layer,:,:)=state%q(idx_totMassEqn,this%layer,:,:)*this%Z
                    state%qp(idx_stoch,this%layer,:,:)=this%Z
                ELSEWHERE
                    state%q(idx_stoch,this%layer,:,:)=0.0_wp
                    state%qp(idx_stoch,this%layer,:,:)=0.0_wp
                END WHERE
            END IF
        ELSEIF (idx_stoch>0) THEN
            ! An allocated optional component remains zero without layer transport.
            IF (use_trial) THEN
                DO l=1,domain%solve_cells
                    j=domain%j_cent(l)
                    k=domain%k_cent(l)
                    trial_q(idx_stoch,j,k)=0.0_wp
                    trial_qp(idx_stoch,j,k)=0.0_wp
                END DO
            ELSE
                state%q(idx_stoch,this%layer,:,:)=0.0_wp
                state%qp(idx_stoch,this%layer,:,:)=0.0_wp
            END IF
        END IF
    END SUBROUTINE prepare_stochastic_timestep

    !> \brief Derive the friction fluctuation from Z without changing the Gaussian OU state.
    !> @details Positive sym_noise selects abs(Z)**noise_pow_val; negative selects its
    !> negative, and zero retains Z unchanged. Only the derived effective field
    !> is modified; Gaussian transport and restart values are preserved.
    !>
    !> \param[in,out] this Gaussian OU field, effective-friction field and correlation kernel.
    !>
    !> \note The transformed fluctuation is for friction only; conservative transport and restart
    !>       retain the Gaussian OU state.

    SUBROUTINE refresh_effective_stochastic_field(this)
        ! Derive the fluctuation used by friction without modifying the OU state.

        !> Gaussian OU field, effective-friction field and correlation kernel.
        CLASS(stochastic_workspace_type), INTENT(INOUT) :: this

        IF (this%config%sym_noise > 0.0_wp) THEN
            this%effective_Z = ABS(this%Z)**this%config%noise_pow_val
        ELSEIF (this%config%sym_noise < 0.0_wp) THEN
            this%effective_Z = -(ABS(this%Z)**this%config%noise_pow_val)
        ELSE
            this%effective_Z = this%Z

        END IF

    END SUBROUTINE refresh_effective_stochastic_field

    !> \brief Return squared cell speed from the current physical velocities.
    !> @details Select the supplied layer slot (default L1). Return u**2+v**2 from
    !> physical Cartesian velocity for positive resolved mass; otherwise zero.
    !>
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !> \param[in] j X index of the current computational cell.
    !> \param[in] k Y index of the current computational cell.
    !> @param[in] layer Optional material layer slot, defaults to L1.
    !> \return Squared speed [m^2 s^-2], or zero when the cell mass is negligible.

    REAL(wp) FUNCTION VelocitySquared(state,j,k,layer)
    ! Compute |u|^2 at the cell center.
    IMPLICIT NONE

    !> Simulation cell states and accumulated diagnostics.
    CLASS(state_type), INTENT(IN) :: state

    !> X index of the current computational cell.
    INTEGER, INTENT(IN) :: j

    !> Y index of the current computational cell.
    INTEGER, INTENT(IN) :: k

    !> Optional material layer slot, defaults to L1.
    INTEGER, INTENT(IN), OPTIONAL :: layer

    !> Resolved mobile-layer slot; defaults to layer 1.
    INTEGER :: selected_layer

    selected_layer=1
    IF (PRESENT(layer)) selected_layer=layer
    IF (state%q(idx_totMassEqn,selected_layer,j,k) > EPSILON(1.0_wp)) THEN
        ! qp already stores the physical velocities associated with q. Reusing
        ! them avoids repeating the full thermodynamic conversion in every cell.
        VelocitySquared = state%qp(idx_u,selected_layer,j,k)**2 + state%qp(idx_v,selected_layer,j,k)**2
    ELSE
        VelocitySquared = 0.0_wp

    END IF

END FUNCTION VelocitySquared

    !> \brief Evaluate the configured noise intensity for a wet or dry cell.
    !> @details Select the layer and obtain its mass and squared velocity, then delegate
    !> to the same scalar intensity closure used by staged candidate updates.
    !>
    !> \param[in] state Simulation cell states and accumulated diagnostics.
    !> \param[in] j X index of the current computational cell.
    !> \param[in] k Y index of the current computational cell.
    !> @param[in] layer Optional state layer slot, defaults to L1.
    !> \return Local OU noise intensity; dry cells use std_max.

    !> @param[in] config Canonical OU configuration for this layer.
    !> @param[in] rheology Canonical rheology for the same layer.
    REAL(wp) FUNCTION getSigmaNoise(state,j,k,config,rheology,layer)

        !> Simulation cell states and accumulated diagnostics.
        CLASS(state_type), INTENT(IN) :: state

        !> X index of the current computational cell.
        INTEGER, INTENT(IN) :: j

        !> Y index of the current computational cell.
        INTEGER, INTENT(IN) :: k

        !> Canonical OU configuration for this layer.
        TYPE(stochastic_config_type), INTENT(IN) :: config

        !> Canonical rheology for the same layer.
        TYPE(rheology_config_type), INTENT(IN) :: rheology

        !> Optional state layer slot, defaults to L1.
        INTEGER, INTENT(IN), OPTIONAL :: layer

        !> Resolved mobile-layer slot; defaults to layer 1.
        INTEGER :: selected_layer

        selected_layer=1
        IF (PRESENT(layer)) selected_layer=layer
        getSigmaNoise=getSigmaNoise_from_values(state%q(idx_totMassEqn,selected_layer,j,k), &
            VelocitySquared(state,j,k,selected_layer),config,rheology)
    END FUNCTION getSigmaNoise

    !> @brief Return the OU noise intensity of a cell-local candidate.
    !> @details Worklist ownership and staging remain outside this local calculation.
    !> @param[in] mass Mixture mass per unit area [kg/m2].
    !> @param[in] velocity_squared Squared flow speed [m2/s2].
    !> @return Local OU forcing standard deviation.
    !> @param[in] config Canonical OU parameters for this layer.
    !> @param[in] rheology Canonical rheology for the same layer.
    REAL(wp) FUNCTION getSigmaNoise_from_values(mass,velocity_squared,config,rheology)

        !> Mixture mass per unit area [kg/m2].
        REAL(wp), INTENT(IN) :: mass

        !> Squared flow speed [m2/s2].
        REAL(wp), INTENT(IN) :: velocity_squared

        !> Canonical OU parameters for this layer.
        TYPE(stochastic_config_type), INTENT(IN) :: config

        !> Canonical rheology for the same layer.
        TYPE(rheology_config_type), INTENT(IN) :: rheology
        IF (mass<=EPSILON(1.0_wp)) THEN
            getSigmaNoise_from_values=config%std_max
        ELSEIF (TRIM(rheology%rheology_model)=='froude' .OR. TRIM(rheology%rheology_model)=='lucas') THEN
            getSigmaNoise_from_values=expFormNoise(velocity_squared,config)
        ELSE
            getSigmaNoise_from_values=config%std_max
        END IF
    END FUNCTION getSigmaNoise_from_values

    !> \brief Evaluate the exponential transition between minimum and maximum noise intensities.
    !> @details Evaluate std_max+(std_min-std_max)*exp(-val/std_slope_factor).
    !> For nonnegative squared velocity the intensity approaches std_max at
    !> large speed and equals std_min at rest; the parser validates the scale.
    !>
    !> \param[in] val Squared velocity entering the noise-intensity transition [m^2 s^-2].
    !> \return Noise intensity std_max+(std_min-std_max)*exp(-val/std_slope_factor).

    !> @param[in] config Canonical OU noise-intensity parameters.
    REAL(wp) FUNCTION expFormNoise(val,config)
        ! Compute the bounded intensity of the noise of the stochastic process
    IMPLICIT NONE

        !> Squared velocity entering the noise-intensity transition [m^2 s^-2].
        REAL(wp), INTENT(IN) :: val

        !> Canonical OU noise-intensity parameters.
        TYPE(stochastic_config_type), INTENT(IN) :: config
        expFormNoise = config%std_max + (config%std_min - config%std_max) * &
            exp(-val / config%std_slope_factor)
    END FUNCTION expFormNoise

    !> \brief Apply one Euler-Maruyama step to a scalar Ornstein-Uhlenbeck state.
    !> \details Uses \f$Z_{n+1}=Z_n-(\Delta t/\tau)Z_n+
    !>          \sigma\sqrt{2\Delta t/\tau}\,\xi_n\f$.
    !>
    !> \param[in] Zij Current Gaussian OU state before this stochastic update.
    !> \param[in] dt Time increment [s].
    !> \param[in] sigma Local OU noise intensity.
    !> \param[in] noise_ij Standard-normal forcing sample for the current cell.
    !> \return Updated Gaussian OU state after damping and stochastic forcing.

    !> @param[in] config Canonical OU damping time.
    REAL(wp) FUNCTION EulerMaruyamaScheme(Zij, dt, sigma, noise_ij,config)
    IMPLICIT NONE

        !> Current Gaussian OU state before this stochastic update.
        REAL(wp), INTENT(IN) :: Zij

        !> Time increment [s].
        REAL(wp), INTENT(IN) :: dt

        !> Local OU noise intensity.
        REAL(wp), INTENT(IN) :: sigma

        !> Standard-normal forcing sample for the current cell.
        REAL(wp), INTENT(IN) :: noise_ij

        !> Canonical OU damping time.
        TYPE(stochastic_config_type), INTENT(IN) :: config
        EulerMaruyamaScheme = Zij - (dt / config%tau_stochastic) * Zij + &
                sigma * SQRT(2.0_wp * (dt / config%tau_stochastic)) * noise_ij
    END FUNCTION

!> \brief Convolve a cell-centered signal using a centred kernel and zero padding.
!> @details Allocate a zero-padded input with the kernel-dependent margins. For each
!> original cell sum the kernel-weighted signal at flipped offsets, retaining
!> the solver's (x,y) indexing. Check padded-array bounds before access.
!> Return the original field shape without edge renormalization.
!>
!> \param[in] input_signal Cell-centered input field indexed as (x,y).
!> \param[in] kernel Centred convolution weights indexed as (x-offset,y-offset).
!> \param[out] result Convolved field with the same shape as input_signal.

subroutine convolve_2d(input_signal, kernel, result)
    ! Zero-padded two-dimensional convolution.
    ! All arrays follow the solver convention (x,y).
    implicit none

    !> Cell-centered input field indexed as (x,y).
    real(wp), dimension(:,:), intent(in) :: input_signal

    !> Centred convolution weights indexed as (x-offset,y-offset).
    real(wp), dimension(:,:), intent(in) :: kernel

    !> Convolved field with the same shape as input_signal.
    real(wp), dimension(:,:), intent(out) :: result

    !> Number of samples along the kernel x direction.
    integer :: len_kernel_x

    !> Number of samples along the kernel y direction.
    integer :: len_kernel_y

    !> Input signal extent in x cells.
    integer :: len_inp_sig_x

    !> Input signal extent in y cells.
    integer :: len_inp_sig_y

    !> Integer half-width of the kernel in x cells.
    integer :: half_len_k_x

    !> Integer half-width of the kernel in y cells.
    integer :: half_len_k_y

    !> Number of zero-padded cells on the west side.
    integer :: left_padding

    !> Number of zero-padded cells on the east side.
    integer :: right_padding

    !> Number of zero-padded cells on the south side.
    integer :: south_padding

    !> Number of zero-padded cells on the north side.
    integer :: north_padding

    !> Input signal x index.
    integer :: inx_x

    !> Input signal y index.
    integer :: inx_y

    !> Current output center in the padded x direction.
    integer :: idx_centre_x

    !> Current output center in the padded y direction.
    integer :: idx_centre_y

    !> Kernel x index.
    integer :: idx_k_x

    !> Kernel y index.
    integer :: idx_k_y

    !> Flipped kernel offset in x cells.
    integer :: shift_x

    !> Flipped kernel offset in y cells.
    integer :: shift_y

    !> Zero-extended input field owned by this convolution call.
    real(wp), dimension(:,:), allocatable :: padded_signal

    !> Accumulated convolution at the current output cell.
    real(wp) :: sum_at_position

    ! Determine input dimensions for the local padded workspace.
    len_inp_sig_x = size(input_signal, 1)
    len_inp_sig_y = size(input_signal, 2)
    ! Determine the centered kernel support.
    len_kernel_x = size(kernel, 1)
    len_kernel_y = size(kernel, 2)
    half_len_k_x = (len_kernel_x - 1) / 2
    half_len_k_y = (len_kernel_y - 1) / 2

    ! Calculate the required padding for each dimension
    ! If padding is odd, one more zero is added to the right side.
    left_padding = half_len_k_x
    right_padding = (len_kernel_x - 1) - left_padding
    south_padding = half_len_k_y
    north_padding = (len_kernel_y - 1) - south_padding

    ! Allocate array for padded inp signal
    allocate(padded_signal(len_inp_sig_x + left_padding + right_padding,                                               &
    len_inp_sig_y + south_padding + north_padding))

    ! Pad the input signal with zeros
    padded_signal = 0._wp
    padded_signal(left_padding + 1:left_padding + len_inp_sig_x,                                                       &
    south_padding + 1:south_padding + len_inp_sig_y) = input_signal

    ! Initialize to zero the result
    result = 0._wp

    ! Loop over all inp signal cells
    do inx_x = 1, len_inp_sig_x

        do inx_y = 1, len_inp_sig_y
        idx_centre_x = left_padding + inx_x
        idx_centre_y = south_padding + inx_y
        sum_at_position = 0._wp

        ! Loop to convolve values around the current cell
        do idx_k_x = 1, len_kernel_x

            do idx_k_y = 1, len_kernel_y
                ! Convolution reverses the kernel offset relative to its center:
                ! -(k - 1 - half_len_k) = -k + half_len_k + 1.
                shift_x = -idx_k_x + half_len_k_x + 1
                shift_y = -idx_k_y + half_len_k_y + 1
                ! Guard the computed offset before reading the padded signal.
                if ((idx_centre_y + shift_y .LT. 1) .or.  (idx_centre_y + shift_y .GT. size(padded_signal,2))) THEN

                print*,"problem y idx"
                print*,shape(kernel)
                print*,shape(input_signal)
                print*,south_padding, north_padding
                print*,left_padding, right_padding
                print*,shape(padded_signal)
                print*, inx_x, inx_y, idx_k_x, idx_k_y
                print*,idx_centre_y + shift_y
                STOP

                END if

                if ((idx_centre_x + shift_x .LT. 1) .or.  (idx_centre_x + shift_x .GT. size(padded_signal,1))) THEN
                print*,"problem x idx"
                print*,shape(kernel)
                print*,shape(input_signal)
                print*,south_padding, north_padding
                print*,left_padding, right_padding
                print*,shape(padded_signal)
                print*, inx_x, inx_y, idx_k_x, idx_k_y
                print*,idx_centre_x + shift_x
                STOP

                END if

                sum_at_position = sum_at_position +                                                                    &
                padded_signal(idx_centre_x + shift_x, idx_centre_y + shift_y)                                          &
                * kernel(idx_k_x, idx_k_y)

            end do

        end do

        result(inx_x, inx_y) = sum_at_position

        end do

    end do

    deallocate(padded_signal)
end subroutine convolve_2d


END MODULE stochastic_module
