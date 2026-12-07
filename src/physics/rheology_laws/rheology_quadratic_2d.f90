!> @file rheology_quadratic_2d.f90
!> @brief Evaluates quadratic total-speed drag with a dimensionless friction factor.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Quadratic basal-friction model.
!> \details The implicit drag is quadratic in the supplied total speed:
!> \f[
!> \boldsymbol{S}=-\rho_m f_q|\boldsymbol{u}|^2
!>                \frac{\boldsymbol{u}_h}{|\boldsymbol{u}_h|},
!> \f]
!> where \f$f_q\f$ is \c friction_factor. The module provides
!> \ref eval_rheology_quadratic_implicit, which returns zero for a stationary
!> state and otherwise evaluates the complex-valued x/y sources.
!> \ref eval_rheology_quadratic_analytic integrates the frozen quadratic
!> velocity source and reconstructs both components along their input direction.
!********************************************************************************
MODULE rheology_quadratic_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                solve_exact_velocity_flow, EXACT_FLOW_QUADRATIC
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_quadratic_explicit
    PUBLIC :: eval_rheology_quadratic_semi_implicit
    PUBLIC :: eval_rheology_quadratic_implicit
    PUBLIC :: eval_rheology_quadratic_implicit_real
    PUBLIC :: eval_rheology_quadratic_analytic

CONTAINS

    !> @brief Evaluate the complete explicit quadratic momentum rate.
    !> @details Sum the REAL implicit resistance and the intentionally zero semi-implicit
    !> component at the same physical state. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_quadratic_explicit(config, state, rate)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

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
        CALL eval_rheology_quadratic_semi_implicit(config,state,semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_quadratic_implicit_real(config,state,implicit_rate_x,implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_quadratic_explicit

    !> @brief Evaluate the semi-implicit quadratic momentum rate.
    !> @details Return an identically zero contribution: the entire resistance of this
    !> law belongs to the implicit kernel. Retain this interface deliberately.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_quadratic_semi_implicit(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        ! All resistance is assigned to the implicit partition; this interface is intentionally zero.
        rate_x = 0.0_wp
        rate_y = 0.0_wp
    END SUBROUTINE eval_rheology_quadratic_semi_implicit

    !> @brief Evaluate the COMPLEX implicit quadratic momentum rate.
    !> @details Multiply mixture density by the configured friction factor and squared
    !> total speed, then project against horizontal velocity normalized by its
    !> horizontal norm. Return zero at rest.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_quadratic_implicit(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        INCLUDE 'rheology_quadratic_drag.inc'
    END SUBROUTINE eval_rheology_quadratic_implicit

    !> @brief Evaluate the REAL implicit quadratic momentum rate.
    !> @details Multiply mixture density by the configured friction factor and squared
    !> total speed, then project against horizontal velocity normalized by its
    !> horizontal norm. Return zero at rest.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_quadratic_implicit_real(config, state, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        INCLUDE 'rheology_quadratic_drag.inc'
    END SUBROUTINE eval_rheology_quadratic_implicit_real

    !> @brief Integrate quadratic resistance with frozen non-velocity inputs.
    !> @details Quadratic basal resistance has magnitude rho_m*f_q*U**2, with dimensionless f_q and total
    !> speed U. Its direction opposes horizontal motion. For frozen depth and total-to-horizontal
    !> speed ratio, dU_h/dt=-k*U_h**2 with k=f_q*speed_ratio**2/h.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_quadratic_analytic(config, dt, state, speed_ratio, velocity_after)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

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

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after exact frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Frozen quadratic horizontal-speed decay coefficient [1/m].
        REAL(wp) :: quadratic_drag

        ! Preserve the initial direction and initialize the unchanged-state result.
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Check the frozen state and integration duration before using depth or speed as divisors.
        CALL validate_analytic_velocity_inputs(dt, state%h,                                                        &
                    speed_ratio, mod_vel_hor_before, 'quadratic')
        ! A zero duration or initial rest needs no velocity update.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN
        ! Divide the conservative drag by the frozen mixture mass to obtain speed decay.
        quadratic_drag = config%friction_factor * speed_ratio**2 / state%h
        ! Integrate the scalar speed law using the common exact-flow solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC, [quadratic_drag],                                     &
                    dt, mod_vel_hor_before, mod_vel_hor_after)
        ! Recover Cartesian components along the unchanged initial direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_quadratic_analytic

END MODULE rheology_quadratic_2d