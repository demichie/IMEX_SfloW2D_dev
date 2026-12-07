!> @file interlayer_momentum_exchange_2d.f90
!> @brief Pair-wide momentum-only Lie source coordination.
!> @details Owns the canonical interlayer drag settings and applies the selected
!> analytic Chezy impulse to both current recipient momenta. All other
!> conservative components remain unchanged.

!> @brief Coordinate pair-wide interlayer momentum exchange without mass transfer.
!> @details Owns the single drag configuration and dispatches physical drag laws.
!>          No cell indices, grid storage, or alternative time integrator are introduced.
MODULE interlayer_momentum_exchange_2d
    USE parameters_2d, ONLY : wp,n_vars,idx_h,idx_u,idx_v,idx_totMassEqn,idx_uEqn,idx_vEqn
    USE diagnostics_2d, ONLY : fatal_error
    USE interlayer_drag_chezy_2d, ONLY : evaluate_interlayer_drag_chezy_analytic
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: interlayer_momentum_exchange_config_type,interlayer_momentum_exchange
    PUBLIC :: apply_interlayer_momentum_exchange_analytic

    !> @brief Canonical configuration for the pair-wide interlayer drag source.
    TYPE :: interlayer_momentum_exchange_config_type
        !> Selected physical interfacial drag law.
        CHARACTER(LEN=24) :: model='CHEZY'

        !> Dimensionless Chezy interfacial drag coefficient [-].
        REAL(wp) :: chezy_drag_coeff=0.0_wp

        !> Requested paired Lie integration method.
        CHARACTER(LEN=16) :: method='ANALYTIC'

        !> Positive Lie group; group zero is not supported.
        INTEGER :: group=5
    END TYPE interlayer_momentum_exchange_config_type

    !> Authoritative configuration of the paired momentum-exchange source.
    TYPE(interlayer_momentum_exchange_config_type) :: interlayer_momentum_exchange

    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: apply_interlayer_momentum_exchange_explicit
    PUBLIC :: apply_interlayer_momentum_exchange_semi_implicit
    PUBLIC :: apply_interlayer_momentum_exchange_implicit

CONTAINS

    !> @brief Apply an exact drag-only substep to the two current Lie candidates.
    !> @details Quadratic interfacial drag relaxes the horizontal velocity difference
    !> while conserving the sum of the two layer momenta. It acts only when both
    !> layers exceed the 1 mm contact depth (IMEX_v3 Eq. (63)). Mass, composition
    !> and sensible thermal energy are unchanged by this drag-only closure.
    !> The exact drag solution uses the current accepted Lie recipient state,
    !> with fixed layer masses and upper-layer density over the substep.
    !> @param[in] config Canonical pair-wide drag law and coefficient.
    !> @param[in] dt Positive duration of the drag-only Lie substep [s].
    !> @param[in,out] q Conservative candidates, component by layer.
    !> @param[in,out] qp Primitive candidates, component by layer.
    !> @param[out] accepted True if the entire paired update is admissible.
    SUBROUTINE apply_interlayer_momentum_exchange_analytic(config,dt,q,qp,accepted)
        TYPE(interlayer_momentum_exchange_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(INOUT) :: q(n_vars,2),qp(n_vars,2)
        LOGICAL, INTENT(OUT) :: accepted
        !> Minimum depth of each layer required for drag contact [m].
        REAL(wp), PARAMETER :: min_contact_depth=1.0E-3_wp

        !> Lower-layer mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: mass_l1

        !> Upper-layer mixture mass per unit horizontal area [kg/m2].
        REAL(wp) :: mass_l2

        !> Upper-layer mixture density [kg/m3].
        REAL(wp) :: rho_l2

        !> Current lower-layer horizontal velocity [m/s].
        REAL(wp) :: velocity_l1(2)

        !> Current upper-layer horizontal velocity [m/s].
        REAL(wp) :: velocity_l2(2)

        !> Momentum increment added to L1 and removed from L2 [kg/(m s)].
        REAL(wp) :: impulse(2)

        !> Staged lower-layer horizontal momentum per unit area [kg/(m s)].
        REAL(wp) :: momentum_l1(2)

        !> Staged upper-layer horizontal momentum per unit area [kg/(m s)].
        REAL(wp) :: momentum_l2(2)

        !> Staged lower-layer horizontal velocity after drag [m/s].
        REAL(wp) :: updated_velocity_l1(2)

        !> Staged upper-layer horizontal velocity after drag [m/s].
        REAL(wp) :: updated_velocity_l2(2)

        !> True when the analytic drag kernel returns an admissible impulse.
        LOGICAL :: impulse_valid

        accepted=.FALSE.
        ! Only the analytic Chezy closure in a positive Lie group is supported.
        IF (config%model/='CHEZY' .OR. config%method/='ANALYTIC' .OR. config%group<=0) RETURN
        ! Reject a nonfinite or negative coefficient; drag must be dissipative.
        IF (.NOT.ieee_is_finite(config%chezy_drag_coeff) .OR. config%chezy_drag_coeff<0.0_wp) RETURN
        ! Require a finite, positive forward source duration.
        IF (.NOT.ieee_is_finite(dt) .OR. dt<=0.0_wp) RETURN
        ! Invalid recipient states must not be advanced or partially updated.
        IF (.NOT.ALL(ieee_is_finite(q)) .OR. .NOT.ALL(ieee_is_finite(qp))) RETURN
        ! A thin or dry layer does not meet the contact criterion. Zero drag is
        ! also inactive. Both cases are accepted without changing either state.
        IF (ANY(qp(idx_h,:)<=min_contact_depth) .OR. config%chezy_drag_coeff==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! Extract the masses from the conservative candidates; positive masses
        ! are needed for reconstructing velocities and evaluating reduced mass.
        mass_l1=q(idx_totMassEqn,1)
        mass_l2=q(idx_totMassEqn,2)
        IF (mass_l1<=0.0_wp .OR. mass_l2<=0.0_wp) RETURN
        ! Use current conservative momenta and masses to reconstruct the velocities.
        ! The upper-layer density supplies the Chezy stress scale.
        rho_l2=mass_l2/qp(idx_h,2)
        velocity_l1=[q(idx_uEqn,1),q(idx_vEqn,1)]/mass_l1
        velocity_l2=[q(idx_uEqn,2),q(idx_vEqn,2)]/mass_l2
        CALL evaluate_interlayer_drag_chezy_analytic(mass_l1,mass_l2,rho_l2,velocity_l1,velocity_l2,                   &
            config%chezy_drag_coeff,dt,impulse,impulse_valid)
        ! Reject a failed analytic solve before modifying any recipient component.
        IF (.NOT.impulse_valid) RETURN

        ! Stage both equal and opposite impulses before publishing either layer.
        momentum_l1=[q(idx_uEqn,1),q(idx_vEqn,1)]+impulse
        momentum_l2=[q(idx_uEqn,2),q(idx_vEqn,2)]-impulse
        updated_velocity_l1=momentum_l1/mass_l1
        updated_velocity_l2=momentum_l2/mass_l2
        ! Both staged momenta and velocities must be finite before either is committed.
        IF (.NOT.ALL(ieee_is_finite(momentum_l1)) .OR. .NOT.ALL(ieee_is_finite(momentum_l2)) .OR.                      &
            .NOT.ALL(ieee_is_finite(updated_velocity_l1)) .OR.                                                         &
            .NOT.ALL(ieee_is_finite(updated_velocity_l2))) RETURN

        ! Publish both momentum increments and their corresponding primitive velocities.
        ! All mass, composition and thermal components remain untouched.
        q(idx_uEqn,1)=momentum_l1(1)
        q(idx_vEqn,1)=momentum_l1(2)
        q(idx_uEqn,2)=momentum_l2(1)
        q(idx_vEqn,2)=momentum_l2(2)
        qp(idx_u,1)=updated_velocity_l1(1)
        qp(idx_v,1)=updated_velocity_l1(2)
        qp(idx_u,2)=updated_velocity_l2(1)
        qp(idx_v,2)=updated_velocity_l2(2)
        accepted=.TRUE.
    END SUBROUTINE apply_interlayer_momentum_exchange_analytic

    !> @brief Reject unsupported explicit treatment for interlayer momentum exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide drag model and coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[in,out] q Conservative L1/L2 candidates, unchanged on fatal failure.
    !> @param[in,out] qp Primitive L1/L2 candidates, unchanged on fatal failure.
    !> @param[out] accepted False because the requested source method is unavailable.
    SUBROUTINE apply_interlayer_momentum_exchange_explicit(config,dt,q,qp,accepted)
        TYPE(interlayer_momentum_exchange_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(INOUT) :: q(n_vars,2),qp(n_vars,2)
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        accepted=.FALSE.
        CALL fatal_error('interlayer_momentum_exchange: unsupported explicit physical treatment')
    END SUBROUTINE apply_interlayer_momentum_exchange_explicit

    !> @brief Reject unsupported semi-implicit treatment for interlayer momentum exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide drag model and coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[in,out] q Conservative L1/L2 candidates, unchanged on fatal failure.
    !> @param[in,out] qp Primitive L1/L2 candidates, unchanged on fatal failure.
    !> @param[out] accepted False because the requested source method is unavailable.
    SUBROUTINE apply_interlayer_momentum_exchange_semi_implicit(config,dt,q,qp,accepted)
        TYPE(interlayer_momentum_exchange_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(IN) :: dt
        REAL(wp), INTENT(INOUT) :: q(n_vars,2),qp(n_vars,2)
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        accepted=.FALSE.
        CALL fatal_error('interlayer_momentum_exchange: unsupported semi-implicit physical treatment')
    END SUBROUTINE apply_interlayer_momentum_exchange_semi_implicit

    !> @brief Reject unsupported implicit treatment for interlayer momentum exchange.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] config Pair-wide drag model and coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[in,out] q Conservative L1/L2 candidates, unchanged on fatal failure.
    !> @param[in,out] qp Primitive L1/L2 candidates, unchanged on fatal failure.
    !> @param[out] accepted False because the requested source method is unavailable.
    SUBROUTINE apply_interlayer_momentum_exchange_implicit(config,dt,q,qp,accepted)
        TYPE(interlayer_momentum_exchange_config_type), INTENT(IN) :: config
        REAL(wp), INTENT(IN) :: dt
        COMPLEX(wp), INTENT(INOUT) :: q(n_vars,2),qp(n_vars,2)
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        accepted=.FALSE.
        CALL fatal_error('interlayer_momentum_exchange: unsupported implicit physical treatment')
    END SUBROUTINE apply_interlayer_momentum_exchange_implicit

END MODULE interlayer_momentum_exchange_2d
