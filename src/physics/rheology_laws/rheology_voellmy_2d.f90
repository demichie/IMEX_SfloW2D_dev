!> @file rheology_voellmy_2d.f90
!> @brief Combines Coulomb basal friction with reduced-gravity turbulent resistance.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Voellmy-Salm basal-friction model.
!> \details The model combines a Coulomb basal contribution and a
!> velocity-squared turbulent contribution. The implicit turbulent source is
!> \f[
!> \boldsymbol{S}_t=-\frac{\rho_m g'}{\xi}|\boldsymbol{u}|^2
!>                  \frac{\boldsymbol{u}_h}{|\boldsymbol{u}|}.
!> \f]
!> The semi-implicit Coulomb stress is
!> \f[
!> \tau_b=\max\!\left(0,\,
!> \mu\rho_m h(g'+a_c)\sqrt{G}
!> -\mathbf{1}_{p}\mu\sqrt{G}\,p_e\right),\qquad
!> \boldsymbol{S}_b=-\tau_b\boldsymbol{u}_h/|\boldsymbol{u}|,
!> \f]
!> where \f$a_c\f$ is the optional curvature acceleration and the pore
!> pressure subtraction is enabled only when requested. The module provides
!> \ref eval_rheology_voellmy_implicit for the turbulent term and
!> \ref eval_rheology_voellmy_semi_implicit for the Coulomb term; \c mu and
!> \c xi are their respective friction parameters. When enabled,
!> \f$a_c=c_{xx}u_x^2+2c_{xy}u_xu_y+c_{yy}u_y^2\f$.
!> \ref eval_rheology_voellmy_analytic exactly integrates the frozen
!> combined velocity source while holding non-velocity inputs fixed.
!********************************************************************************
MODULE rheology_voellmy_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_QUADRATIC_POLYNOMIAL
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_voellmy_explicit
    PUBLIC :: eval_rheology_voellmy_semi_implicit
    PUBLIC :: eval_rheology_voellmy_implicit
    PUBLIC :: eval_rheology_voellmy_implicit_real
    PUBLIC :: eval_rheology_voellmy_analytic

CONTAINS

    !> @brief Evaluate the complete explicit Voellmy-Salm momentum rate.
    !> @details Sum the REAL semi-implicit and implicit resistance terms evaluated at the
    !> same supplied physical state. No time integration or momentum update
    !> is performed by this rate evaluator.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[in] use_stochastic Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_voellmy_explicit(config, state, grav_coeff, use_pore_pressure, use_stochastic,            &
            stochastic_value, rate)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Enable reduction of basal stress by excess pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Conservative horizontal momentum source vector [Pa].
        REAL(wp), INTENT(OUT) :: rate(2)

        !> Semi-implicit Coulomb x-momentum contribution [Pa].
        REAL(wp) :: semi_implicit_rate_x

        !> Semi-implicit Coulomb y-momentum contribution [Pa].
        REAL(wp) :: semi_implicit_rate_y

        !> Implicit turbulent x-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_x

        !> Implicit turbulent y-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_y

        ! Evaluate both partitions at the same state and add their conservative rates.
        CALL eval_rheology_voellmy_semi_implicit(config,state,grav_coeff,use_pore_pressure, &
            semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_voellmy_implicit_real(config,state,use_stochastic,stochastic_value,implicit_rate_x, &
            implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_voellmy_explicit

    !> @brief Evaluate the semi-implicit Voellmy-Salm momentum rate.
    !> @details Compute Coulomb stress from density, depth, reduced gravity, curvature and
    !> sqrt(G). Clamp it to zero before and after optional pore-pressure reduction.
    !> Project the resisting stress using the total speed; return zero at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_voellmy_semi_implicit(config, state, grav_coeff, use_pore_pressure, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Enable reduction of basal stress by excess pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Basal friction stress before directional projection [Pa].
        REAL(wp) :: tau_fric

        ASSOCIATE(h => state%h,                                                                                        &
                    u => state%u,                                                                                      &
                    v => state%v,                                                                                      &
                    rho_m => state%rho_m,                                                                    &
                    g_prime => state%red_grav,                                                                        &
                    p_excess => state%exc_pore_pres)
            rate_x = 0.0_wp
            rate_y = 0.0_wp
            ! At rest the total-speed normalization is undefined; retain zero resistance.
            IF (state%mod_vel_tot .LE. 0.0_wp) RETURN

            ! Compute Coulomb stress from mixture weight, reduced gravity, curvature and the bed metric.
            tau_fric = config%mu * rho_m *                                                            &
                        (g_prime + state%curvature_acceleration) * h                                                  &
                        * SQRT(grav_coeff)
            ! Do not allow tensile basal normal loading to produce a negative Coulomb strength.
            tau_fric = MAX(0.0_wp, tau_fric)
            ! Subtract excess pore pressure only when this layer enables it; retain nonnegative strength.
            IF (use_pore_pressure) tau_fric = MAX(0.0_wp, tau_fric                                       &
                        - config%mu * SQRT(grav_coeff) * p_excess)
            ! Project the Coulomb stress against horizontal motion using total speed.
            rate_x = -tau_fric * u / state%mod_vel_tot
            rate_y = -tau_fric * v / state%mod_vel_tot

        END ASSOCIATE
    END SUBROUTINE eval_rheology_voellmy_semi_implicit

    !> @brief Evaluate the COMPLEX implicit Voellmy-Salm momentum rate.
    !> @details Evaluate turbulent stress rho_m*gprime*U**2/xi using the shared kernel.
    !> Optional stochastic xi is limited to [1,1e5]. Normalize by total speed;
    !> return zero for zero speed.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_voellmy_implicit(config, state, use_stochastic_xi, stochastic_value, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi

        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_eff

        !> Unperturbed layer-specific turbulence coefficient [m/s2].
        REAL(wp) :: xi_parameter

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        !> Voellmy turbulent resistance magnitude [Pa].
        COMPLEX(wp) :: tau_turb

        ! Borrow the unperturbed coefficient from the selected layer configuration.
        xi_parameter=config%xi
        INCLUDE 'rheology_voellmy_turbulent.inc'
    END SUBROUTINE eval_rheology_voellmy_implicit

    !> @brief Evaluate the REAL implicit Voellmy-Salm momentum rate.
    !> @details Evaluate turbulent stress rho_m*gprime*U**2/xi using the shared kernel.
    !> Optional stochastic xi is limited to [1,1e5]. Normalize by total speed;
    !> return zero for zero speed.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_voellmy_implicit_real(config, state, use_stochastic_xi, stochastic_value, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi

        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_eff

        !> Unperturbed layer-specific turbulence coefficient [m/s2].
        REAL(wp) :: xi_parameter

        !> Voellmy turbulent resistance magnitude [Pa].
        REAL(wp) :: tau_turb

        ! Borrow the unperturbed coefficient from the selected layer configuration.
        xi_parameter=config%xi
        INCLUDE 'rheology_voellmy_turbulent.inc'
    END SUBROUTINE eval_rheology_voellmy_implicit_real

    !> @brief Integrate Voellmy-Salm resistance with frozen non-velocity inputs.
    !> @details Frozen normal loading, pore pressure and xi give the scalar law
    !> dV/dt=-(a+c*V**2), where V is horizontal speed. The Coulomb coefficient
    !> a is the nonnegative effective resisting stress divided by rho_m*h*speed_ratio.
    !> The turbulent coefficient c is gprime*speed_ratio/(xi*h). The frozen curvature
    !> is not recomputed as V changes; the solution preserves direction and stops at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] curvature_acceleration Frozen curvature-induced normal acceleration [m/s2].
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_xi_value Additive xi perturbation [m/s2].
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_voellmy_analytic(config, dt, state, speed_ratio, grav_coeff, curvature_acceleration,      &
            use_pore_pressure, use_stochastic_xi, stochastic_xi_value, velocity_after)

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
        REAL(wp), INTENT(IN) :: curvature_acceleration

        !> Enable reduction of basal stress by excess pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure

        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi

        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_xi_value

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_eff

        !> Nonnegative Coulomb resistance including optional pore-pressure reduction [Pa].
        REAL(wp) :: tau_fric_before

        !> Frozen Coulomb deceleration coefficient [m/s2].
        REAL(wp) :: constant_drag

        !> Frozen quadratic speed decay coefficient [1/m].
        REAL(wp) :: quadratic_drag

        ! Initialize the result along the original horizontal velocity direction.
        velocity_before = [state%u, state%v]

        ASSOCIATE(h => state%h,                                                                                        &
                    rho_m => state%rho_m,                                                                    &
                    g_prime => state%red_grav,                                                                        &
                    p_excess => state%exc_pore_pres)
            velocity_after = velocity_before
            mod_vel_hor_before = SQRT(SUM(velocity_before**2))
            ! Validate the frozen state and duration before evaluating the scalar speed law.
            CALL validate_analytic_velocity_inputs(dt, h,                                                              &
                        speed_ratio, mod_vel_hor_before, 'Voellmy')
            ! Zero duration or initial rest leaves the initialized velocity unchanged.
            IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

            ! Positive mixture density is required for conversion from stress to acceleration.
            IF (rho_m .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive mixture density in Voellmy analytic solver')

            END IF

            ! The square-root bed metric requires a positive gravity multiplier.
            IF (grav_coeff .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive gravity multiplier in Voellmy analytic solver')

            END IF

            ! Use the configured coefficient unless stochastic perturbation is requested.
            xi_eff = config%xi

            ! Perturb xi only in stochastic mode and bound it to the prescribed interval.
            IF (use_stochastic_xi) THEN
                xi_eff = config%xi + stochastic_xi_value
                xi_eff = MIN(1.0E5_wp, MAX(1.0_wp, xi_eff))

            ! An unperturbed nonpositive xi is invalid for turbulent resistance.
            ELSEIF (xi_eff .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive config%xi in Voellmy analytic solver')

            END IF

            ! Freeze the basal normal loading at substep entry, including curvature acceleration.
            tau_fric_before = config%mu * rho_m * (g_prime +                                                 &
                        curvature_acceleration) * h * SQRT(grav_coeff)
            ! Clamp Coulomb strength before the optional pore-pressure correction.
            tau_fric_before = MAX(0.0_wp, tau_fric_before)
            ! Reduce Coulomb strength by pore pressure without allowing negative resistance.
            IF (use_pore_pressure) tau_fric_before = MAX(0.0_wp, tau_fric_before -                                     &
                        config%mu * SQRT(grav_coeff) * p_excess)
            ! Convert Coulomb stress to speed deceleration using mixture mass and speed ratio.
            constant_drag = tau_fric_before / (rho_m * h * speed_ratio)
            ! Convert the turbulent term to a quadratic horizontal-speed coefficient.
            quadratic_drag = g_prime * speed_ratio / (xi_eff*h)
            ! Integrate the scalar nonnegative speed using the common frozen-state solver.
            CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC_POLYNOMIAL,                                            &
                        [constant_drag, 0.0_wp, quadratic_drag], dt,                                                   &
                        mod_vel_hor_before, mod_vel_hor_after)
            ! Recover Cartesian components without changing the initial horizontal direction.
            velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_voellmy_analytic

END MODULE rheology_voellmy_2d