!> @file rheology_quadratic_2d.f90
!> @brief Evaluates quadratic total-speed drag with a dimensionless friction factor.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Quadratic basal-friction model.
!> \details The implicit drag is quadratic in the supplied mod_vel:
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
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit quadratic momentum rate.
    !> @details Sum the REAL implicit resistance and the intentionally zero semi-implicit
    !> component at the same physical state. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_quadratic_explicit(config, state, rate)
        TYPE(rheology_config_type), INTENT(IN) :: config
            TYPE(physical_state_real), INTENT(IN) :: state


            REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: sx,sy,ix,iy

        CALL eval_rheology_quadratic_semi_implicit(config,state,sx,sy)
        CALL eval_rheology_quadratic_implicit_real(config,state,ix,iy)
        rate=[sx+ix,sy+iy]
    END SUBROUTINE eval_rheology_quadratic_explicit

    !> @brief Evaluate the semi-implicit quadratic momentum rate.
    !> @details Return an identically zero contribution: the entire resistance of this
    !> law belongs to the implicit kernel. Retain this interface deliberately.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_quadratic_semi_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(OUT) :: rate_x, rate_y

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x, rate_y

        INCLUDE 'rheology_quadratic_drag.inc'
    END SUBROUTINE eval_rheology_quadratic_implicit_real

    !> @brief Integrate quadratic resistance with frozen non-velocity inputs.
    !> @details Freeze depth and total/horizontal speed ratio. The quadratic decay
    !> coefficient is friction_factor*speed_ratio**2/h. Integrate the scalar
    !> quadratic flow and rescale both components along the initial direction.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_quadratic_analytic(config, dt, state, speed_ratio, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

            TYPE(physical_state_real), INTENT(IN) :: state
            REAL(wp), INTENT(IN) :: dt, speed_ratio
            REAL(wp) :: velocity_before(2)
            REAL(wp), INTENT(OUT) :: velocity_after(2)
            REAL(wp) :: speed_before, speed_after, quadratic_drag

            velocity_before = [state%u,state%v]
            velocity_after = velocity_before
            speed_before = SQRT(SUM(velocity_before**2))
            CALL validate_analytic_velocity_inputs(dt, state%h,                                                        &
                        speed_ratio, speed_before, 'quadratic')
            IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN
            quadratic_drag = config%friction_factor * speed_ratio**2 / state%h
            CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC, [quadratic_drag],                                     &
                        dt, speed_before, speed_after)
            velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_quadratic_analytic

        ! Unsupported physical treatment, rejected by the source catalog.
        ! Valid zero component of the configured Newton treatment.
END MODULE rheology_quadratic_2d