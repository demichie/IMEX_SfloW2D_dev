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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Additive Froude perturbation (dimensionless).
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Enable the stochastic perturbation of Froude number.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Conservative horizontal momentum source vector [Pa].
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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Enable the stochastic perturbation of Froude number.
        LOGICAL, INTENT(IN) :: stochastic

        !> Additive Froude perturbation (dimensionless).
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Total-speed Froude number, optionally perturbed [-].
        REAL(wp) :: Fr

        !> Dimensionless basal friction coefficient from the speed-dependent law [-].
        REAL(wp) :: mu

        !> Basal friction stress before directional projection [Pa].
        REAL(wp) :: tau_fric

        rate_x = 0.0_wp
        rate_y = 0.0_wp

        ! The Froude law needs motion and positive reduced gravity; otherwise keep zero rates.
        IF ( state%mod_vel_tot .GT. 0.0_wp .AND. state%red_grav .GT. 0.0_wp ) THEN
            ! Use total speed and the reduced-gravity shallow-water wave-speed scale.
            Fr = state%mod_vel_tot / SQRT(state%red_grav * state%h)

            ! Apply the stochastic Froude increment only above the prescribed 0.01 m depth.
            ! In stochastic mode clamp the resulting Froude number at zero.
            IF ( stochastic ) THEN
                IF ( state%h .GT. 0.01_wp ) Fr = Fr + stochastic_value
                IF ( Fr .LT. 0.0_wp ) Fr = 0.0_wp

            END IF

            ! Evaluate the exponential transition between low- and high-speed friction.
            mu = config%mu_inf + (config%mu_0 - config%mu_inf) * EXP(-Fr/config%Fr_0)
            ! Apply gravity-plus-curvature normal loading with the bed metric.
            ! This law does not apply the Voellmy pore-pressure subtraction or stress clamp.
            tau_fric = state%rho_m * ( mu * state%h *                                         &
                        grav_coeff * ( state%red_grav + state%curvature_acceleration ) )
            rate_x = rate_x - tau_fric * state%u / state%mod_vel_hor
            rate_y = rate_y - tau_fric * state%v / state%mod_vel_hor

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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        ! The entire physical law belongs to the semi-implicit partition; retain an exact complex zero.
        rate_x = CMPLX(0.0_wp,0.0_wp,wp)
        rate_y = CMPLX(0.0_wp,0.0_wp,wp)
    END SUBROUTINE eval_rheology_froude_implicit

    !> @brief Integrate Froude-dependent resistance with frozen non-velocity inputs.
    !> @details For frozen depth, gravity and curvature, horizontal speed obeys
    !> dV/dt=-G*(gprime+a_c)*mu(Fr), with Fr proportional to V through the frozen
    !> total-to-horizontal speed ratio. A stochastic Froude shift is held fixed and
    !> the friction argument is bounded below by zero. The analytic decay law is
    !> inactive for nonpositive base acceleration and stops at zero speed.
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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Nonnegative source integration interval [s].
        REAL(wp), INTENT(IN) :: dt

        !> Frozen ratio of total speed to horizontal speed.
        REAL(wp), INTENT(IN) :: speed_ratio

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Frozen curvature-induced normal acceleration [m/s2].
        REAL(wp), INTENT(IN) :: curvature_term

        !> Enable the stochastic perturbation of Froude number.
        LOGICAL, INTENT(IN) :: stochastic

        !> Additive Froude perturbation (dimensionless).
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Frozen stochastic Froude-number increment [-].
        REAL(wp) :: froude_shift

        !> Frozen gravity-plus-curvature acceleration multiplied by the bed metric [m/s2].
        REAL(wp) :: a_normal

        !> Coefficient of horizontal speed in Fr/Fr_0 [s/m].
        REAL(wp) :: scaled_froude_slope

        !> Coefficient of horizontal speed in the unscaled Froude number [s/m].
        REAL(wp) :: froude_value_slope

        ! Initialize the result along the original horizontal velocity direction.
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Validate the frozen state and duration before evaluating the scalar speed law.
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'Froude')
        ! Zero duration or initial rest leaves the initialized velocity unchanged.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN
        ! Without positive depth, reduced gravity and speed ratio the Froude scale is undefined.
        IF (state%h .LE. 0.0_wp .OR. state%red_grav .LE. 0.0_wp .OR.                                                   &
                    speed_ratio .LE. 0.0_wp) RETURN

        ! The exponential transition scale must be positive.
        IF (config%Fr_0 .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive config%Fr_0 in Froude analytic solver')

        END IF

        ! Freeze the normal acceleration entering the scalar friction law.
        a_normal = grav_coeff * (state%red_grav + curvature_term)
        ! The analytic decay operator does not advance nonpositive base resistance.
        IF (a_normal .LE. 0.0_wp) RETURN
        ! Keep the stochastic increment frozen throughout the substep, subject to the depth criterion.
        froude_shift = 0.0_wp
        IF (stochastic .AND. state%h .GT. 0.01_wp) froude_shift = stochastic_value
        ! Express the Froude number as a linear function of horizontal speed.
        froude_value_slope = speed_ratio / SQRT(state%red_grav*state%h)
        ! Normalize by the transition Froude number for the exponential law.
        scaled_froude_slope = froude_value_slope / config%Fr_0
        ! Integrate the scalar nonnegative speed using the common frozen-state solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_FROUDE, [a_normal, scaled_froude_slope,                   &
            froude_shift/config%Fr_0, config%mu_0, config%mu_inf], dt,                                                 &
            mod_vel_hor_before, mod_vel_hor_after)
        ! Recover Cartesian components without changing the initial horizontal direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_froude_analytic

END MODULE rheology_froude_2d