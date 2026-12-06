!> @file rheology_froude_2d.f90
!> @brief Evaluates Coulomb resistance with exponentially Froude-dependent friction.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Froude-dependent Coulomb basal-friction model (model 9).
!> \details The friction coefficient weakens exponentially with the Froude
!> number, \f$\mathrm{Fr}=|\boldsymbol{u}|/\sqrt{g' h}\f$:
!> \f[
!> \mu(\mathrm{Fr})=\mu_\infty+(\mu_0-\mu_\infty)
!>                 \exp(-\mathrm{Fr}/\mathrm{Fr}_0).
!> \f]
!> The horizontal source is
!> \f$\boldsymbol{S}=-\rho_m\mu h G(g'+a_c)
!> \boldsymbol{u}_h/|\boldsymbol{u}_h|\f$, where \f$G\f$ is the supplied
!> gravity coefficient and \f$a_c\f$ is the curvature acceleration. Optional
!> stochastic perturbations shift the Froude number for sufficiently deep
!> flow and clamp it at zero. The module provides
!> \ref eval_rheology_froude_semi_implicit to evaluate the two horizontal momentum rates.
!> \ref eval_rheology_froude_analytic integrates the frozen Froude-dependent
!> velocity source in time.
!********************************************************************************
MODULE rheology_froude_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_FROUDE
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_froude_explicit
    PUBLIC :: eval_rheology_froude_semi_implicit
    PUBLIC :: eval_rheology_froude_implicit
    PUBLIC :: eval_rheology_froude_analytic
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit Froude-dependent momentum rate.
    !> @details Delegate to the semi-implicit rate kernel, which contains the entire
    !> physical resistance for this law. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_stochastic Enable the stochastic perturbation of Froude number.
    !> @param[in] stochastic_value Additive Froude perturbation (dimensionless).
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_froude_explicit(config, state, grav_coeff, use_stochastic, stochastic_value, rate)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        REAL(wp), INTENT(IN) :: stochastic_value
        LOGICAL, INTENT(IN) :: use_stochastic
        REAL(wp), INTENT(OUT) :: rate(2)
        ! The implicit component is identically zero for Froude rheology.
        CALL eval_rheology_froude_semi_implicit(config,state, grav_coeff, use_stochastic, stochastic_value, rate(1),   &
            rate(2))
    END SUBROUTINE eval_rheology_froude_explicit

    !> @brief Evaluate the semi-implicit Froude-dependent momentum rate.
    !> @details For moving states with positive reduced gravity, compute Fr from total
    !> speed and sqrt(gprime*h). Add the stochastic increment only above 0.01 m
    !> and clamp Fr at zero when stochastic mode is enabled. Evaluate exponential
    !> friction and project the stress along the horizontal velocity.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] stochastic Enable the stochastic perturbation of Froude number.
    !> @param[in] stochastic_value Additive Froude perturbation (dimensionless).
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_froude_semi_implicit(config, state, grav_coeff,                                           &
        stochastic, stochastic_value, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        LOGICAL, INTENT(IN) :: stochastic
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        REAL(wp) :: froude_number
        REAL(wp) :: friction_coefficient
        REAL(wp) :: friction_stress

        rate_x = 0.0_wp
        rate_y = 0.0_wp

        IF ( state%mod_vel .GT. 0.0_wp .AND. state%red_grav .GT. 0.0_wp ) THEN
            froude_number = state%mod_vel / SQRT(state%red_grav * state%h)

            IF ( stochastic ) THEN
                    IF ( state%h .GT. 0.01_wp ) froude_number = froude_number + stochastic_value
                    IF ( froude_number .LT. 0.0_wp ) froude_number = 0.0_wp

            END IF

            friction_coefficient = config%mu_inf + (config%mu_0 - config%mu_inf) * EXP(-froude_number/config%Fr_0)
            friction_stress = state%rho_m * ( friction_coefficient * state%h *                                         &
                        grav_coeff * ( state%red_grav + state%curvature_acceleration ) )
            rate_x = rate_x - friction_stress * state%u / state%mod_vel_hor
            rate_y = rate_y - friction_stress * state%v / state%mod_vel_hor

        END IF

    END SUBROUTINE eval_rheology_froude_semi_implicit

    !> @brief Evaluate the COMPLEX implicit Froude-dependent momentum rate.
    !> @details Return an identically zero contribution, including its imaginary part.
    !> The physical law is evaluated entirely in the semi-implicit kernel;
    !> this interface is intentionally retained.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_froude_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y

        rate_x = CMPLX(0.0_wp,0.0_wp,wp)
        rate_y = CMPLX(0.0_wp,0.0_wp,wp)
    END SUBROUTINE eval_rheology_froude_implicit

    !> @brief Integrate Froude-dependent resistance with frozen non-velocity inputs.
    !> @details Freeze depth, reduced gravity and curvature. Form the Froude slope from
    !> the total/horizontal speed ratio, and retain the stochastic shift only
    !> above 0.01 m. Integrate the exponential friction law using the shared
    !> scalar flow solver; nonpositive base drag gives no update.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] curvature_term Frozen curvature-induced normal acceleration [m/s2].
    !> @param[in] stochastic Enable the stochastic perturbation of Froude number.
    !> @param[in] stochastic_value Additive Froude perturbation (dimensionless).
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_froude_analytic(config, dt, state, speed_ratio, grav_coeff, curvature_term, stochastic,   &
        stochastic_value, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio, grav_coeff, curvature_term
        LOGICAL, INTENT(IN) :: stochastic
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: velocity_before(2)
        REAL(wp) :: speed_before, speed_after, shift, base_drag
        REAL(wp) :: froude_slope, froude_value_slope

        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, speed_before, 'Froude')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN
        IF (state%h .LE. 0.0_wp .OR. state%red_grav .LE. 0.0_wp .OR.                                                   &
                    speed_ratio .LE. 0.0_wp) RETURN

        IF (config%Fr_0 .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive config%Fr_0 in Froude analytic solver')

        END IF

        base_drag = grav_coeff * (state%red_grav + curvature_term)
        IF (base_drag .LE. 0.0_wp) RETURN
        shift = 0.0_wp
        IF (stochastic .AND. state%h .GT. 0.01_wp) shift = stochastic_value
        froude_value_slope = speed_ratio / SQRT(state%red_grav*state%h)
        froude_slope = froude_value_slope / config%Fr_0
        CALL solve_exact_velocity_flow(EXACT_FLOW_FROUDE, [base_drag, froude_slope,                                    &
            shift/config%Fr_0, config%mu_0, config%mu_inf], dt,                                                        &
            speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_froude_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
    ! Valid zero component of the configured Newton treatment.
END MODULE rheology_froude_2d