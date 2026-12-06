!> @file rheology_plastic_2d.f90
!> @brief Evaluates constant-strength plastic resistance proportional to mixture density.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Constant-strength plastic basal-friction model.
!> \details The model applies a mod_vel-independent resisting strength
!> \f$\tau\f$ opposite to the horizontal flow direction:
!> \f[
!> \boldsymbol{S}=-\rho_m\tau\,\boldsymbol{u}_h/|\boldsymbol{u}|.
!> \f]
!> The supplied mod_vel is the normalization used by the implementation. The
!> source is zero when the caller indicates that the flow is not moving.
!> \ref eval_rheology_plastic_implicit evaluates the complex-valued x/y rates
!> for the implicit solve, while \ref eval_rheology_plastic_analytic
!> integrates its frozen velocity source exactly.
!> \c tau stores the model strength.
!********************************************************************************
MODULE rheology_plastic_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                solve_exact_velocity_flow, EXACT_FLOW_CONSTANT
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_plastic_explicit
    PUBLIC :: eval_rheology_plastic_semi_implicit
    PUBLIC :: eval_rheology_plastic_implicit
    PUBLIC :: eval_rheology_plastic_implicit_real
    PUBLIC :: eval_rheology_plastic_analytic
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit plastic momentum rate.
    !> @details Sum the REAL implicit resistance and the intentionally zero semi-implicit
    !> component at the same physical state. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_plastic_explicit(config, state, rate)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state


        REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: sx,sy,ix,iy

        CALL eval_rheology_plastic_semi_implicit(config,state,sx,sy)
        CALL eval_rheology_plastic_implicit_real(config,state,ix,iy)
        rate=[sx+ix,sy+iy]
    END SUBROUTINE eval_rheology_plastic_explicit

    !> @brief Evaluate the semi-implicit plastic momentum rate.
    !> @details Return an identically zero contribution: the entire resistance of this
    !> law belongs to the implicit kernel. Retain this interface deliberately.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_plastic_semi_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x, rate_y

        rate_x = 0.0_wp
        rate_y = 0.0_wp
    END SUBROUTINE eval_rheology_plastic_semi_implicit

    !> @brief Evaluate the COMPLEX implicit plastic momentum rate.
    !> @details Apply -rho_m*tau times the horizontal velocity divided by total speed.
    !> Return zero at rest. Tau is a density-specific strength, not a stress in Pa.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_plastic_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y

        INCLUDE 'rheology_plastic_yield.inc'
    END SUBROUTINE eval_rheology_plastic_implicit

    !> @brief Evaluate the REAL implicit plastic momentum rate.
    !> @details Apply -rho_m*tau times the horizontal velocity divided by total speed.
    !> Return zero at rest. Tau is a density-specific strength, not a stress in Pa.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_plastic_implicit_real(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(OUT) :: rate_x, rate_y

        INCLUDE 'rheology_plastic_yield.inc'
    END SUBROUTINE eval_rheology_plastic_implicit_real

    !> @brief Integrate plastic resistance with frozen non-velocity inputs.
    !> @details Freeze depth and the total/horizontal speed ratio. Integrate constant
    !> horizontal-speed decay with coefficient tau/(h*speed_ratio), stopping
    !> at zero rather than reversing the original velocity.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_plastic_analytic(config, dt, state, speed_ratio, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio
        REAL(wp) :: velocity_before(2)
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: speed_before, speed_after

        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, speed_before, 'plastic')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN
        CALL solve_exact_velocity_flow(EXACT_FLOW_CONSTANT, [config%tau/(state%h*speed_ratio)], dt, speed_before,      &
            speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_plastic_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
    ! Valid zero component of the configured Newton treatment.
END MODULE rheology_plastic_2d