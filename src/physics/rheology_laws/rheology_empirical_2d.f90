!> @file rheology_empirical_2d.f90
!> @brief Evaluates fixed-coefficient, depth-dependent linear momentum resistance.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Empirical depth- and mod_vel-dependent drag model.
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
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit empirical momentum rate.
    !> @details Sum the REAL implicit resistance and the intentionally zero semi-implicit
    !> component at the same physical state. No time integration is performed.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_empirical_explicit(state, rate)
        TYPE(physical_state_real), INTENT(IN) :: state


        REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: sx,sy,ix,iy

        CALL eval_rheology_empirical_semi_implicit(state,sx,sy)
        CALL eval_rheology_empirical_implicit_real(state,ix,iy)
        rate=[sx+ix,sy+iy]
    END SUBROUTINE eval_rheology_empirical_explicit

    !> @brief Evaluate the semi-implicit empirical momentum rate.
    !> @details Return an identically zero contribution: the entire resistance of this
    !> law belongs to the implicit kernel. Retain this interface deliberately.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_empirical_semi_implicit(state, rate_x, rate_y)

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x, rate_y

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
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x,rate_y
        COMPLEX(wp) :: friction_coefficient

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
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x,rate_y
        REAL(wp) :: friction_coefficient

        INCLUDE 'rheology_empirical_drag.inc'
    END SUBROUTINE eval_rheology_empirical_implicit_real

    !> @brief Integrate empirical resistance with frozen non-velocity inputs.
    !> @details Freeze depth and the total/horizontal speed ratio. Advance horizontal
    !> speed by exponential decay with rate 1e-3*speed_ratio/(h*(1+10*h)).
    !> Return the original direction and leave all other variables unchanged.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_empirical_analytic(dt, state, speed_ratio, velocity_after)

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio
        REAL(wp) :: velocity_before(2)
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: linear_drag, speed_before, speed_after

        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, speed_before, 'empirical')
        IF (dt .EQ. 0.0_wp) RETURN
        IF (speed_before .EQ. 0.0_wp) RETURN
        linear_drag = 1.0E-3_wp * speed_ratio /                                                                        &
                    (state%h * (1.0_wp + 10.0_wp*state%h))
        CALL solve_exact_velocity_flow(EXACT_FLOW_LINEAR, [linear_drag], dt, speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_empirical_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
    ! Valid zero component of the configured Newton treatment.
END MODULE rheology_empirical_2d