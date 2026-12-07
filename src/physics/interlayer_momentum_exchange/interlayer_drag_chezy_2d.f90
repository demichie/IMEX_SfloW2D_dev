!> @file interlayer_drag_chezy_2d.f90
!> @brief Analytic Chezy interlayer momentum exchange.
!> @details Computes the equal and opposite impulse of quadratic relative-velocity
!> drag with fixed layer masses and upper-layer density. It advances no
!> mass, composition or sensible thermal inventory.

!> @brief Exact analytic solution of the quadratic Chezy interlayer momentum drag.
!> @details Integrates D=f*rho_2*|u_2-u_1|*(u_2-u_1) with constant
!>          layer masses and density during the drag-only Lie substep.
!>          The returned impulse is added to L1 and subtracted from L2.
MODULE interlayer_drag_chezy_2d
    USE parameters_2d, ONLY : wp
    USE diagnostics_2d, ONLY : fatal_error
    USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: evaluate_interlayer_drag_chezy_analytic

    ! Four physical treatment entry points; unsupported methods fail explicitly.
    PUBLIC :: evaluate_interlayer_drag_chezy_explicit
    PUBLIC :: evaluate_interlayer_drag_chezy_semi_implicit
    PUBLIC :: evaluate_interlayer_drag_chezy_implicit

CONTAINS

    !> @brief Calculate the exact paired momentum impulse for Chezy drag.
    !> @details No mass, composition, or thermal energy is exchanged.
    !>          Invalid physical inputs are rejected without a partial update.
    !> The slip w=u2-u1 satisfies dw/dt=-K*abs(w)*w with
    !> K=f*rho2*(1/M1+1/M2). Its exact solution is w/(1+K*abs(w)*dt).
    !> Multiply the lost slip by reduced mass M1*M2/(M1+M2) to obtain
    !> the impulse, preserving total momentum without subtracting nearly
    !> equal barycentric velocities.
    !> @param[in] mass_l1 L1 mixture mass per unit horizontal area [kg/m2].
    !> @param[in] mass_l2 L2 mixture mass per unit horizontal area [kg/m2].
    !> @param[in] rho_l2 L2 mixture density [kg/m3].
    !> @param[in] velocity_l1 L1 horizontal velocity [m/s].
    !> @param[in] velocity_l2 L2 horizontal velocity [m/s].
    !> @param[in] coefficient Nonnegative dimensionless Chezy interfacial coefficient.
    !> @param[in] dt Drag-only Lie substep [s].
    !> @param[out] impulse Momentum increment of L1, opposite for L2 [kg/(m s)].
    !> @param[out] accepted True for valid physical inputs and a finite impulse.
    PURE SUBROUTINE evaluate_interlayer_drag_chezy_analytic(mass_l1,mass_l2,rho_l2,velocity_l1,velocity_l2,            &
        coefficient,dt,impulse,accepted)

        !> L1 mixture mass per unit horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l1

        !> L2 mixture mass per unit horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l2

        !> L2 mixture density [kg/m3].
        REAL(wp), INTENT(IN) :: rho_l2

        !> L1 horizontal velocity [m/s].
        REAL(wp), INTENT(IN) :: velocity_l1(2)

        !> L2 horizontal velocity [m/s].
        REAL(wp), INTENT(IN) :: velocity_l2(2)

        !> Nonnegative dimensionless Chezy interfacial coefficient.
        REAL(wp), INTENT(IN) :: coefficient

        !> Drag-only Lie substep [s].
        REAL(wp), INTENT(IN) :: dt

        !> Momentum increment of L1, opposite for L2 [kg/(m s)].
        REAL(wp), INTENT(OUT) :: impulse(2)

        !> True for valid physical inputs and a finite impulse.
        LOGICAL, INTENT(OUT) :: accepted

        !> Upper-minus-lower horizontal velocity difference [m/s].
        REAL(wp) :: slip(2)

        !> Magnitude of the initial interlayer slip [m/s].
        REAL(wp) :: slip_norm

        !> Fraction of the initial slip removed during the drag substep [-].
        REAL(wp) :: slip_loss_fraction

        !> Dimensionless product of drag relaxation rate and substep duration [-].
        REAL(wp) :: drag_relaxation_number

        !> Reduced mixture mass per unit horizontal area of the two layers [kg/m2].
        REAL(wp) :: reduced_mass

        ! Reject invalid inputs without returning a partial momentum impulse.
        impulse=0.0_wp
        accepted=.FALSE.

        ! Nonfinite masses, velocities, density, coefficient or duration would
        ! contaminate both layer momenta during the paired update.
        IF (.NOT.ieee_is_finite(mass_l1) .OR. .NOT.ieee_is_finite(mass_l2) .OR.                                        &
            .NOT.ieee_is_finite(rho_l2) .OR. .NOT.ieee_is_finite(coefficient) .OR.                                     &
            .NOT.ieee_is_finite(dt) .OR. .NOT.ALL(ieee_is_finite(velocity_l1)) .OR.                                    &
            .NOT.ALL(ieee_is_finite(velocity_l2))) RETURN
        ! Positive layer masses and density are required by the drag relaxation law.
        IF (mass_l1<=0.0_wp .OR. mass_l2<=0.0_wp .OR. rho_l2<=0.0_wp) RETURN
        ! Negative drag or duration would not represent forward dissipative relaxation.
        IF (coefficient<0.0_wp .OR. dt<0.0_wp) RETURN

        ! The drag impulse points along the upper-minus-lower velocity difference.
        slip=velocity_l2-velocity_l1
        slip_norm=SQRT(SUM(slip**2))
        ! Zero drag, zero duration or equal velocities give a valid zero impulse.
        IF (coefficient==0.0_wp .OR. dt==0.0_wp .OR. slip_norm==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! The reduced mass avoids subtracting nearly equal barycentric velocities.
        reduced_mass=mass_l1*(mass_l2/(mass_l1+mass_l2))
        ! Form K*|slip|*dt from the exact relative-velocity equation.
        drag_relaxation_number=coefficient*rho_l2*(1.0_wp/mass_l1+1.0_wp/mass_l2)*slip_norm*dt
        ! An overflowed relaxation number cannot be used in the rational decay factor.
        IF (.NOT.ieee_is_finite(drag_relaxation_number)) RETURN
        ! Convert the exact lost-slip fraction into a momentum impulse using reduced mass.
        slip_loss_fraction=drag_relaxation_number/(1.0_wp+drag_relaxation_number)
        impulse=reduced_mass*slip_loss_fraction*slip
        ! A nonfinite impulse must not be published to either layer.
        accepted=ALL(ieee_is_finite(impulse))
        IF (.NOT.accepted) impulse=0.0_wp
    END SUBROUTINE evaluate_interlayer_drag_chezy_analytic

    !> @brief Reject unsupported explicit treatment for interlayer drag chezy.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] mass_l1 Lower-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] mass_l2 Upper-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] rho_l2 Upper-layer mixture density [kg/m3].
    !> @param[in] velocity_l1 Lower-layer horizontal velocity vector [m/s].
    !> @param[in] velocity_l2 Upper-layer horizontal velocity vector [m/s].
    !> @param[in] coefficient Nonnegative Chézy interfacial drag coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[out] impulse Zeroed lower-layer momentum impulse before failure.
    !> @param[out] accepted False because this drag treatment is unsupported.
    SUBROUTINE evaluate_interlayer_drag_chezy_explicit(mass_l1,mass_l2,rho_l2,velocity_l1,velocity_l2,                 &
        coefficient,dt,impulse,accepted)

        !> Lower-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l1

        !> Upper-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l2

        !> Upper-layer mixture density [kg/m3].
        REAL(wp), INTENT(IN) :: rho_l2

        !> Nonnegative Chézy interfacial drag coefficient.
        REAL(wp), INTENT(IN) :: coefficient

        !> Proposed drag-only Lie duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Lower-layer horizontal velocity vector [m/s].
        REAL(wp), INTENT(IN) :: velocity_l1(2)

        !> Upper-layer horizontal velocity vector [m/s].
        REAL(wp), INTENT(IN) :: velocity_l2(2)

        !> Zeroed lower-layer momentum impulse before failure.
        REAL(wp), INTENT(OUT) :: impulse(2)

        !> False because this drag treatment is unsupported.
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        impulse=0.0_wp
        accepted=.FALSE.
        CALL fatal_error('interlayer_drag_chezy: unsupported explicit physical treatment')
    END SUBROUTINE evaluate_interlayer_drag_chezy_explicit

    !> @brief Reject unsupported semi-implicit treatment for interlayer drag chezy.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] mass_l1 Lower-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] mass_l2 Upper-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] rho_l2 Upper-layer mixture density [kg/m3].
    !> @param[in] velocity_l1 Lower-layer horizontal velocity vector [m/s].
    !> @param[in] velocity_l2 Upper-layer horizontal velocity vector [m/s].
    !> @param[in] coefficient Nonnegative Chézy interfacial drag coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[out] impulse Zeroed lower-layer momentum impulse before failure.
    !> @param[out] accepted False because this drag treatment is unsupported.
    SUBROUTINE evaluate_interlayer_drag_chezy_semi_implicit(mass_l1,mass_l2,rho_l2,velocity_l1,velocity_l2,            &
        coefficient,dt,impulse,accepted)

        !> Lower-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l1

        !> Upper-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l2

        !> Upper-layer mixture density [kg/m3].
        REAL(wp), INTENT(IN) :: rho_l2

        !> Nonnegative Chézy interfacial drag coefficient.
        REAL(wp), INTENT(IN) :: coefficient

        !> Proposed drag-only Lie duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Lower-layer horizontal velocity vector [m/s].
        REAL(wp), INTENT(IN) :: velocity_l1(2)

        !> Upper-layer horizontal velocity vector [m/s].
        REAL(wp), INTENT(IN) :: velocity_l2(2)

        !> Zeroed lower-layer momentum impulse before failure.
        REAL(wp), INTENT(OUT) :: impulse(2)

        !> False because this drag treatment is unsupported.
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        impulse=0.0_wp
        accepted=.FALSE.
        CALL fatal_error('interlayer_drag_chezy: unsupported semi-implicit physical treatment')
    END SUBROUTINE evaluate_interlayer_drag_chezy_semi_implicit

    !> @brief Reject unsupported implicit treatment for interlayer drag chezy.
    !> @details No candidate state is committed; report the unsupported method.
    !> @param[in] mass_l1 Lower-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] mass_l2 Upper-layer mixture mass per horizontal area [kg/m2].
    !> @param[in] rho_l2 Upper-layer mixture density [kg/m3].
    !> @param[in] velocity_l1 Lower-layer horizontal velocity vector [m/s].
    !> @param[in] velocity_l2 Upper-layer horizontal velocity vector [m/s].
    !> @param[in] coefficient Nonnegative Chézy interfacial drag coefficient.
    !> @param[in] dt Proposed drag-only Lie duration [s].
    !> @param[out] impulse Zeroed lower-layer momentum impulse before failure.
    !> @param[out] accepted False because this drag treatment is unsupported.
    SUBROUTINE evaluate_interlayer_drag_chezy_implicit(mass_l1,mass_l2,rho_l2,velocity_l1,velocity_l2,                 &
        coefficient,dt,impulse,accepted)

        !> Lower-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l1

        !> Upper-layer mixture mass per horizontal area [kg/m2].
        REAL(wp), INTENT(IN) :: mass_l2

        !> Upper-layer mixture density [kg/m3].
        REAL(wp), INTENT(IN) :: rho_l2

        !> Nonnegative Chézy interfacial drag coefficient.
        REAL(wp), INTENT(IN) :: coefficient

        !> Proposed drag-only Lie duration [s].
        REAL(wp), INTENT(IN) :: dt

        !> Lower-layer horizontal velocity vector [m/s].
        COMPLEX(wp), INTENT(IN) :: velocity_l1(2)

        !> Upper-layer horizontal velocity vector [m/s].
        COMPLEX(wp), INTENT(IN) :: velocity_l2(2)

        !> Zeroed lower-layer momentum impulse before failure.
        COMPLEX(wp), INTENT(OUT) :: impulse(2)

        !> False because this drag treatment is unsupported.
        LOGICAL, INTENT(OUT) :: accepted

        ! This treatment has no implemented physical law; reject it rather than
        ! silently substituting another integration method.
        impulse=0.0_wp
        accepted=.FALSE.
        CALL fatal_error('interlayer_drag_chezy: unsupported implicit physical treatment')
    END SUBROUTINE evaluate_interlayer_drag_chezy_implicit

END MODULE interlayer_drag_chezy_2d
