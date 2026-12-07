!> @file state_types.f90
!> @brief Cell-local physical state representations and workspace lifecycle.
!> @details Defines matching REAL and COMPLEX derived types and reusable composition
!> storage for constitutive evaluations and complex-step Jacobians.

!> @brief Reusable REAL and COMPLEX physical-state workspace types.
!*******************************************************************************
!> @details Canonical REAL/COMPLEX cell-local physical states, initialized for reuse.
!> Grid-sized authoritative fields are owned by state_fields. These workspaces
!> hold decoded material, composition and kinematic properties for a single
!> evaluation; callers provide independent storage to concurrent OpenMP workers.
!*******************************************************************************
MODULE state_types

    USE parameters_2d, ONLY : wp, n_solid, n_add_gas

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: physical_state_real
    PUBLIC :: physical_state_complex
    PUBLIC :: initialize_physical_state_real, initialize_physical_state_complex
    PUBLIC :: reset_physical_state_real
    PUBLIC :: reset_physical_state_complex
    PUBLIC :: promote_physical_state

    !> @brief Complete cell-local physical state for real-valued evaluation.
    !> @details Carries decoded primitive and derived quantities required by
    !> physical laws, not an independently advanced conservative state.
    TYPE, PUBLIC :: physical_state_real
        !> True after the composition layout has been allocated and validated.
        LOGICAL :: layout_valid=.FALSE.

        !> Flow thickness [m].
        REAL(wp) :: h=0.0_wp

        !> Cartesian horizontal x-velocity [m/s].
        REAL(wp) :: u=0.0_wp

        !> Cartesian horizontal y-velocity [m/s].
        REAL(wp) :: v=0.0_wp

        !> Mean mobile temperature [K]; averaging follows the selected closure.
        REAL(wp) :: T=0.0_wp

        !> Bulk mixture density [kg/m3].
        REAL(wp) :: rho_m=0.0_wp

        !> Reciprocal mixture density [m3/kg].
        REAL(wp) :: inv_rho_m=0.0_wp

        !> Carrier density [kg/m3].
        REAL(wp) :: rho_c=0.0_wp

        !> Reciprocal carrier density [m3/kg].
        REAL(wp) :: inv_rho_c=0.0_wp

        !> Mixture mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_m=0.0_wp

        !> Carrier mass-specific heat capacity [J/(kg K)].
        REAL(wp) :: cp_c=0.0_wp

        !> Signed buoyancy-reduced gravity relative to ambient air [m/s2].
        REAL(wp) :: g_prime=0.0_wp

        !> Richardson number based on horizontal speed [-].
        REAL(wp) :: Ri=0.0_wp

        !> Transported stochastic rheology scalar [-].
        REAL(wp) :: Zs=0.0_wp

        !> Excess pore pressure above the ambient pressure [Pa].
        REAL(wp) :: p_excess=0.0_wp

        !> Slope-induced vertical velocity [m/s].
        REAL(wp) :: w=0.0_wp

        !> Horizontal velocity magnitude [m/s].
        REAL(wp) :: mod_vel_hor=0.0_wp

        !> Squared total velocity magnitude [m2/s2].
        REAL(wp) :: mod_vel_tot_sq=0.0_wp

        !> Total velocity magnitude, including the vertical component [m/s].
        REAL(wp) :: mod_vel_tot=0.0_wp

        !> Bed-curvature acceleration [m/s2].
        REAL(wp) :: a_curv=0.0_wp

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        REAL(wp), ALLOCATABLE :: x_s(:)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        REAL(wp), ALLOCATABLE :: x_g(:)

        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        REAL(wp), ALLOCATABLE :: alpha_s(:)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        REAL(wp), ALLOCATABLE :: alpha_g(:)
    END TYPE physical_state_real

    !> @brief Complete cell-local physical state for complex-step evaluation.
    !> @details Mirrors the REAL state. Imaginary components carry derivative
    !> perturbations rather than independent physical variables.
    TYPE, PUBLIC :: physical_state_complex
        !> True after the composition layout has been allocated and validated.
        LOGICAL :: layout_valid=.FALSE.

        !> Flow thickness [m].
        COMPLEX(wp) :: h=(0.0_wp,0.0_wp)

        !> Cartesian horizontal x-velocity [m/s].
        COMPLEX(wp) :: u=(0.0_wp,0.0_wp)

        !> Cartesian horizontal y-velocity [m/s].
        COMPLEX(wp) :: v=(0.0_wp,0.0_wp)

        !> Mean mobile temperature [K]; averaging follows the selected closure.
        COMPLEX(wp) :: T=(0.0_wp,0.0_wp)

        !> Bulk mixture density [kg/m3].
        COMPLEX(wp) :: rho_m=(0.0_wp,0.0_wp)

        !> Reciprocal mixture density [m3/kg].
        COMPLEX(wp) :: inv_rho_m=(0.0_wp,0.0_wp)

        !> Carrier density [kg/m3].
        COMPLEX(wp) :: rho_c=(0.0_wp,0.0_wp)

        !> Reciprocal carrier density [m3/kg].
        COMPLEX(wp) :: inv_rho_c=(0.0_wp,0.0_wp)

        !> Mixture mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_m=(0.0_wp,0.0_wp)

        !> Carrier mass-specific heat capacity [J/(kg K)].
        COMPLEX(wp) :: cp_c=(0.0_wp,0.0_wp)

        !> Signed buoyancy-reduced gravity relative to ambient air [m/s2].
        COMPLEX(wp) :: g_prime=(0.0_wp,0.0_wp)

        !> Richardson number based on horizontal speed [-].
        COMPLEX(wp) :: Ri=(0.0_wp,0.0_wp)

        !> Transported stochastic rheology scalar [-].
        COMPLEX(wp) :: Zs=(0.0_wp,0.0_wp)

        !> Excess pore pressure above the ambient pressure [Pa].
        COMPLEX(wp) :: p_excess=(0.0_wp,0.0_wp)

        !> Slope-induced vertical velocity [m/s].
        COMPLEX(wp) :: w=(0.0_wp,0.0_wp)

        !> Horizontal velocity magnitude [m/s].
        COMPLEX(wp) :: mod_vel_hor=(0.0_wp,0.0_wp)

        !> Squared total velocity magnitude [m2/s2].
        COMPLEX(wp) :: mod_vel_tot_sq=(0.0_wp,0.0_wp)

        !> Total velocity magnitude, including the vertical component [m/s].
        COMPLEX(wp) :: mod_vel_tot=(0.0_wp,0.0_wp)

        !> Bed-curvature acceleration [m/s2].
        COMPLEX(wp) :: a_curv=(0.0_wp,0.0_wp)

        !> Solid mass fractions relative to bulk mixture mass, by class [-].
        COMPLEX(wp), ALLOCATABLE :: x_s(:)

        !> Additional-gas mass fractions relative to bulk mixture mass, by species [-].
        COMPLEX(wp), ALLOCATABLE :: x_g(:)

        !> Solid volume fractions relative to bulk mixture volume, by class [-].
        COMPLEX(wp), ALLOCATABLE :: alpha_s(:)

        !> Additional-gas volume fractions relative to bulk mixture volume, by species [-].
        COMPLEX(wp), ALLOCATABLE :: alpha_g(:)
    END TYPE physical_state_complex

CONTAINS

    !> @brief Prepare and validate REAL composition workspace arrays at setup.
    !> @details Allocate only at setup. An already allocated incompatible layout is fatal.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    SUBROUTINE initialize_physical_state_real(state)
        !> Caller-owned cell-local workspace, updated without changing its numerical type.
        TYPE(physical_state_real), INTENT(INOUT) :: state

        ! Allocate the complete composition layout together; reject incompatible
        ! existing storage instead of silently resizing a validated worker workspace.
        IF (.NOT.ALLOCATED(state%x_s) .OR. .NOT.ALLOCATED(state%x_g) .OR.                                              &
            .NOT.ALLOCATED(state%alpha_s) .OR. .NOT.ALLOCATED(state%alpha_g)) THEN
            IF (ALLOCATED(state%x_s)) DEALLOCATE(state%x_s)
            IF (ALLOCATED(state%x_g)) DEALLOCATE(state%x_g)
            IF (ALLOCATED(state%alpha_s)) DEALLOCATE(state%alpha_s)
            IF (ALLOCATED(state%alpha_g)) DEALLOCATE(state%alpha_g)
            ALLOCATE(state%x_s(n_solid), state%x_g(n_add_gas),                                                         &
                state%alpha_s(n_solid), state%alpha_g(n_add_gas))
        ELSE IF (SIZE(state%x_s) /= n_solid .OR.                                                                       &
                SIZE(state%x_g) /= n_add_gas .OR.                                                                      &
                SIZE(state%alpha_s) /= n_solid .OR.                                                                    &
                SIZE(state%alpha_g) /= n_add_gas) THEN
            ERROR STOP 'state REAL workspace has incompatible composition layout'
        END IF

        state%x_s=0.0_wp
        state%x_g=0.0_wp
        state%alpha_s=0.0_wp
        state%alpha_g=0.0_wp
        state%layout_valid=.TRUE.
    END SUBROUTINE initialize_physical_state_real

    !> @brief Prepare and validate COMPLEX composition workspace arrays at setup.
    !> @details Allocate only at setup. An already allocated incompatible layout is fatal.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    SUBROUTINE initialize_physical_state_complex(state)
        !> Caller-owned cell-local workspace, updated without changing its numerical type.
        TYPE(physical_state_complex), INTENT(INOUT) :: state

        ! Allocate the complete composition layout together; reject incompatible
        ! existing storage instead of silently resizing a validated worker workspace.
        IF (.NOT.ALLOCATED(state%x_s) .OR. .NOT.ALLOCATED(state%x_g) .OR.                                              &
            .NOT.ALLOCATED(state%alpha_s) .OR. .NOT.ALLOCATED(state%alpha_g)) THEN
            IF (ALLOCATED(state%x_s)) DEALLOCATE(state%x_s)
            IF (ALLOCATED(state%x_g)) DEALLOCATE(state%x_g)
            IF (ALLOCATED(state%alpha_s)) DEALLOCATE(state%alpha_s)
            IF (ALLOCATED(state%alpha_g)) DEALLOCATE(state%alpha_g)
            ALLOCATE(state%x_s(n_solid), state%x_g(n_add_gas),                                                         &
                state%alpha_s(n_solid), state%alpha_g(n_add_gas))
        ELSE IF (SIZE(state%x_s) /= n_solid .OR.                                                                       &
                SIZE(state%x_g) /= n_add_gas .OR.                                                                      &
                SIZE(state%alpha_s) /= n_solid .OR.                                                                    &
                SIZE(state%alpha_g) /= n_add_gas) THEN
            ERROR STOP 'state COMPLEX workspace has incompatible composition layout'
        END IF

        state%x_s=(0.0_wp,0.0_wp)
        state%x_g=(0.0_wp,0.0_wp)
        state%alpha_s=(0.0_wp,0.0_wp)
        state%alpha_g=(0.0_wp,0.0_wp)
        state%layout_valid=.TRUE.
    END SUBROUTINE initialize_physical_state_complex

    !> @brief Clear values in an initialized REAL workspace without reallocating.
    !> @details Zero scalars and any allocated composition arrays while retaining
    !> allocation and the layout validity flag. A cleared workspace is not yet a
    !> decoded physical state; its caller must populate thermodynamic values.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    SUBROUTINE reset_physical_state_real(state)
        !> Caller-owned cell-local workspace, updated without changing its numerical type.
        TYPE(physical_state_real), INTENT(INOUT) :: state
        !> Saved allocation/layout status across the scalar reset.
        LOGICAL :: layout_valid
        layout_valid=state%layout_valid
        state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp; state%T=0.0_wp
        state%rho_m=0.0_wp; state%inv_rho_m=0.0_wp; state%rho_c=0.0_wp; state%inv_rho_c=0.0_wp
        state%cp_m=0.0_wp; state%cp_c=0.0_wp; state%g_prime=0.0_wp; state%Ri=0.0_wp
        state%Zs=0.0_wp; state%p_excess=0.0_wp; state%w=0.0_wp
        state%mod_vel_hor=0.0_wp; state%mod_vel_tot_sq=0.0_wp; state%mod_vel_tot=0.0_wp
        state%a_curv=0.0_wp; state%layout_valid=layout_valid
        IF (ALLOCATED(state%x_s)) state%x_s=0.0_wp
        IF (ALLOCATED(state%x_g)) state%x_g=0.0_wp
        IF (ALLOCATED(state%alpha_s)) state%alpha_s=0.0_wp
        IF (ALLOCATED(state%alpha_g)) state%alpha_g=0.0_wp
    END SUBROUTINE reset_physical_state_real

    !> @brief Clear values in an initialized COMPLEX workspace without reallocating.
    !> @details Clear both the real values and imaginary perturbations, preserving
    !> composition allocation and layout status for the next derivative evaluation.
    !> @param[inout] state Initialized cell-local physical-state workspace; values are updated in
    !> place.
    SUBROUTINE reset_physical_state_complex(state)
        !> Caller-owned cell-local workspace, updated without changing its numerical type.
        TYPE(physical_state_complex), INTENT(INOUT) :: state
        !> Saved allocation/layout status across the scalar reset.
        LOGICAL :: layout_valid
        layout_valid=state%layout_valid
        state%h=0.0_wp; state%u=0.0_wp; state%v=0.0_wp; state%T=0.0_wp
        state%rho_m=0.0_wp; state%inv_rho_m=0.0_wp; state%rho_c=0.0_wp; state%inv_rho_c=0.0_wp
        state%cp_m=0.0_wp; state%cp_c=0.0_wp; state%g_prime=0.0_wp; state%Ri=0.0_wp
        state%Zs=0.0_wp; state%p_excess=0.0_wp; state%w=0.0_wp
        state%mod_vel_hor=0.0_wp; state%mod_vel_tot_sq=0.0_wp; state%mod_vel_tot=0.0_wp
        state%a_curv=0.0_wp; state%layout_valid=layout_valid
        IF (ALLOCATED(state%x_s)) state%x_s=0.0_wp
        IF (ALLOCATED(state%x_g)) state%x_g=0.0_wp
        IF (ALLOCATED(state%alpha_s)) state%alpha_s=0.0_wp
        IF (ALLOCATED(state%alpha_g)) state%alpha_g=0.0_wp
    END SUBROUTINE reset_physical_state_complex

    !> @brief Promote a REAL physical state into a COMPLEX workspace.
    !> @details Copy every physical field and phase array with zero imaginary part.
    !> Requires a validated source; allocatable array assignment can allocate target.
    !> This establishes the unperturbed complex representation without re-evaluating
    !> the thermodynamics or changing the source state.
    !> @param[in] source Initialized REAL physical state to promote without changing its values.
    !> @param[inout] target COMPLEX physical-state destination, including allocatable phase arrays.
    SUBROUTINE promote_physical_state(source,target)
        !> Validated REAL source workspace; its fields remain unchanged.
        TYPE(physical_state_real), INTENT(IN) :: source
        !> COMPLEX destination with zero imaginary perturbations after promotion.
        TYPE(physical_state_complex), INTENT(INOUT) :: target

        IF (.NOT.source%layout_valid) ERROR STOP 'Cannot promote an uninitialized physical state'
        ! An explicit law may promote into a local complex state. Allocatable
        ! arrays follow intrinsic assignment semantics, as in the old kernel.
        target%layout_valid=.TRUE.
        target%h=CMPLX(source%h,0.0_wp,wp)
        target%u=CMPLX(source%u,0.0_wp,wp)
        target%v=CMPLX(source%v,0.0_wp,wp)
        target%T=CMPLX(source%T,0.0_wp,wp)
        target%rho_m=CMPLX(source%rho_m,0.0_wp,wp)
        target%inv_rho_m=CMPLX(source%inv_rho_m,0.0_wp,wp)
        target%rho_c=CMPLX(source%rho_c,0.0_wp,wp)
        target%inv_rho_c=CMPLX(source%inv_rho_c,0.0_wp,wp)
        target%cp_m=CMPLX(source%cp_m,0.0_wp,wp)
        target%cp_c=CMPLX(source%cp_c,0.0_wp,wp)
        target%g_prime=CMPLX(source%g_prime,0.0_wp,wp)
        target%Ri=CMPLX(source%Ri,0.0_wp,wp)
        target%Zs=CMPLX(source%Zs,0.0_wp,wp)
        target%p_excess=CMPLX(source%p_excess,0.0_wp,wp)
        target%w=CMPLX(source%w,0.0_wp,wp)
        target%mod_vel_hor=CMPLX(source%mod_vel_hor,0.0_wp,wp)
        target%mod_vel_tot_sq=CMPLX(source%mod_vel_tot_sq,0.0_wp,wp)
        target%mod_vel_tot=CMPLX(source%mod_vel_tot,0.0_wp,wp)
        target%a_curv=CMPLX(source%a_curv,0.0_wp,wp)
        target%x_s=CMPLX(source%x_s,0.0_wp,wp)
        target%x_g=CMPLX(source%x_g,0.0_wp,wp)
        target%alpha_s=CMPLX(source%alpha_s,0.0_wp,wp)
        target%alpha_g=CMPLX(source%alpha_g,0.0_wp,wp)
    END SUBROUTINE promote_physical_state

END MODULE state_types
