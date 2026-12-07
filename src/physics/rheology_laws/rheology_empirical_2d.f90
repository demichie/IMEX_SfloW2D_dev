!> @file rheology_empirical_2d.f90
!> @brief Evaluates fixed-coefficient, depth-dependent linear momentum resistance.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Empirical depth- and speed-dependent drag model.
!> \details The implemented friction coefficient is
!> \f$C(h,|\boldsymbol{u}|)=10^{-3}|\boldsymbol{u}|/(1+10h)\f$. The
!> horizontal source is
!> \f$\boldsymbol{S}=-\rho_m C\boldsymbol{u}_h/|\boldsymbol{u}_h|\f$.
!> \ref eval_rheology_empirical_implicit evaluates its complex-valued x/y
!> components for a moving state; the empirical constants are fixed in the
!> routine. \ref eval_rheology_empirical_analytic integrates its frozen
!> linear-drag velocity source exactly.
!********************************************************************************
MODULE rheology_empirical_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                solve_exact_velocity_flow, EXACT_FLOW_LINEAR
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_empirical_explicit
    PUBLIC :: eval_rheology_empirical_semi_implicit
    PUBLIC :: eval_rheology_empirical_implicit
    PUBLIC :: eval_rheology_empirical_implicit_real
    PUBLIC :: eval_rheology_empirical_analytic

CONTAINS

    !> @brief Evaluate the complete explicit empirical momentum rate.
    !> @details Sum the REAL implicit resistance and the intentionally zero semi-implicit
    !> component at the same physical state. No time integration is performed.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_empirical_explicit(state, rate)

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative horizontal momentum source vector [Pa].
        REAL(wp), INTENT(OUT) :: rate(2)

        !> Semi-implicit x-momentum contribution, identically zero for this law [Pa].
        REAL(wp) :: semi_implicit_rate_x

        !> Semi-implicit y-momentum contribution, identically zero for this law [Pa].
        REAL(wp) :: semi_implicit_rate_y

        !> Implicit x-momentum contribution evaluated at the real state [Pa].
        REAL(wp) :: implicit_rate_x

        !> Implicit y-momentum contribution evaluated at the real state [Pa].
        REAL(wp) :: implicit_rate_y

        ! Evaluate both source partitions at the same state, without advancing time.
        CALL eval_rheology_empirical_semi_implicit(state,semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_empirical_implicit_real(state,implicit_rate_x,implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_empirical_explicit

    !> @brief Evaluate the semi-implicit empirical momentum rate.
    !> @details Return an identically zero contribution: the entire resistance of this
    !> law belongs to the implicit kernel. Retain this interface deliberately.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_empirical_semi_implicit(state, rate_x, rate_y)

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        ! All resistance is assigned to the implicit partition; this interface is intentionally zero.
        rate_x = 0.0_wp
        rate_y = 0.0_wp
    END SUBROUTINE eval_rheology_empirical_semi_implicit

    !> @brief Evaluate the COMPLEX implicit empirical momentum rate.
    !> @details Evaluate the empirical coefficient 1e-3*U/(1+10*h), where U is total speed.
    !> Multiply by mixture density and project against horizontal velocity.
    !> Return zero at rest; the constants are fixed by this law.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_empirical_implicit(state,rate_x,rate_y)

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        !> Density-specific empirical resistance magnitude [m2/s2].
        COMPLEX(wp) :: resistance_per_density

        INCLUDE 'rheology_empirical_drag.inc'
    END SUBROUTINE eval_rheology_empirical_implicit

    !> @brief Evaluate the REAL implicit empirical momentum rate.
    !> @details Evaluate the empirical coefficient 1e-3*U/(1+10*h), where U is total speed.
    !> Multiply by mixture density and project against horizontal velocity.
    !> Return zero at rest; the constants are fixed by this law.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_empirical_implicit_real(state,rate_x,rate_y)

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Density-specific empirical resistance magnitude [m2/s2].
        REAL(wp) :: resistance_per_density

        INCLUDE 'rheology_empirical_drag.inc'
    END SUBROUTINE eval_rheology_empirical_implicit_real

    !> @brief Integrate empirical resistance with frozen non-velocity inputs.
    !> @details The empirical resistance magnitude is proportional to total speed and inversely proportional
    !> to 1+10*h. The horizontal direction is normalized by horizontal speed. With depth and
    !> total-to-horizontal speed ratio frozen, the horizontal speed obeys dU_h/dt=-k*U_h, where
    !> k=1e-3*speed_ratio/(h*(1+10*h)).
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_empirical_analytic(dt, state, speed_ratio, velocity_after)

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Nonnegative source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Frozen ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Frozen linear horizontal-speed decay coefficient [1/s].
        REAL(wp) :: linear_drag

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after exact frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        ! Preserve the initial direction and initialize the unchanged-state result.
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Check the frozen state and integration duration before using depth or speed as divisors.
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'empirical')
        ! A zero duration or initial rest needs no velocity update.
        IF (dt .EQ. 0.0_wp) RETURN
        ! At rest the direction cannot be normalized and no drag acts.
        IF (mod_vel_hor_before .EQ. 0.0_wp) RETURN
        ! Divide the conservative drag by the frozen mixture mass to obtain speed decay.
        linear_drag = 1.0E-3_wp * speed_ratio /                                                                        &
                    (state%h * (1.0_wp + 10.0_wp*state%h))
        ! Integrate the scalar speed law using the common exact-flow solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_LINEAR, [linear_drag], dt, mod_vel_hor_before, mod_vel_hor_after)
        ! Recover Cartesian components along the unchanged initial direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_empirical_analytic

END MODULE rheology_empirical_2d