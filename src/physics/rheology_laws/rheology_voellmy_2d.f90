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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        REAL(wp), INTENT(IN) :: stochastic_value
        LOGICAL, INTENT(IN) :: use_pore_pressure, use_stochastic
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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        LOGICAL, INTENT(IN) :: use_pore_pressure

        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        !> Basal friction stress before directional projection [Pa].
        REAL(wp) :: friction_stress

        ASSOCIATE(h => state%h,                                                                                        &
                    u => state%u,                                                                                      &
                    v => state%v,                                                                                      &
                    mixture_density => state%rho_m,                                                                    &
                    red_grav => state%red_grav,                                                                        &
                    exc_pore_pres => state%exc_pore_pres)
            rate_x = 0.0_wp
            rate_y = 0.0_wp
            ! At rest the total-speed normalization is undefined; retain zero resistance.
            IF (state%mod_vel .LE. 0.0_wp) RETURN

            ! Compute Coulomb stress from mixture weight, reduced gravity, curvature and the bed metric.
            friction_stress = config%mu * mixture_density *                                                            &
                        (red_grav + state%curvature_acceleration) * h                                                  &
                        * SQRT(grav_coeff)
            ! Do not allow tensile basal normal loading to produce a negative Coulomb strength.
            friction_stress = MAX(0.0_wp, friction_stress)
            ! Subtract excess pore pressure only when this layer enables it; retain nonnegative strength.
            IF (use_pore_pressure) friction_stress = MAX(0.0_wp, friction_stress                                       &
                        - config%mu * SQRT(grav_coeff) * exc_pore_pres)
            ! Project the Coulomb stress against horizontal motion using total speed.
            rate_x = -friction_stress * u / state%mod_vel
            rate_y = -friction_stress * v / state%mod_vel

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_value
        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_effective

        !> Unperturbed layer-specific turbulence coefficient [m/s2].
        REAL(wp) :: xi_parameter
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y
        !> Voellmy turbulent resistance magnitude [Pa].
        COMPLEX(wp) :: turbulent_stress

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_effective

        !> Unperturbed layer-specific turbulence coefficient [m/s2].
        REAL(wp) :: xi_parameter

        !> Voellmy turbulent resistance magnitude [Pa].
        REAL(wp) :: turbulent_stress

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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio, grav_coeff, curvature_acceleration
        LOGICAL, INTENT(IN) :: use_pore_pressure, use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_xi_value
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: speed_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: speed_after

        !> Effective Voellmy turbulence coefficient, including optional perturbation [m/s2].
        REAL(wp) :: xi_effective

        !> Nonnegative Coulomb resistance including optional pore-pressure reduction [Pa].
        REAL(wp) :: coulomb_stress

        !> Frozen Coulomb deceleration coefficient [m/s2].
        REAL(wp) :: constant_drag

        !> Frozen quadratic speed decay coefficient [1/m].
        REAL(wp) :: quadratic_drag

        ! Initialize the result along the original horizontal velocity direction.
        velocity_before = [state%u, state%v]

        ASSOCIATE(h => state%h,                                                                                        &
                    mixture_density => state%rho_m,                                                                    &
                    red_grav => state%red_grav,                                                                        &
                    exc_pore_pres => state%exc_pore_pres)
            velocity_after = velocity_before
            speed_before = SQRT(SUM(velocity_before**2))
            ! Validate the frozen state and duration before evaluating the scalar speed law.
            CALL validate_analytic_velocity_inputs(dt, h,                                                              &
                        speed_ratio, speed_before, 'Voellmy')
            ! Zero duration or initial rest leaves the initialized velocity unchanged.
            IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

            ! Positive mixture density is required for conversion from stress to acceleration.
            IF (mixture_density .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive mixture density in Voellmy analytic solver')

            END IF

            ! The square-root bed metric requires a positive gravity multiplier.
            IF (grav_coeff .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive gravity multiplier in Voellmy analytic solver')

            END IF

            ! Use the configured coefficient unless stochastic perturbation is requested.
            xi_effective = config%xi

            ! Perturb xi only in stochastic mode and bound it to the prescribed interval.
            IF (use_stochastic_xi) THEN
                xi_effective = config%xi + stochastic_xi_value
                xi_effective = MIN(1.0E5_wp, MAX(1.0_wp, xi_effective))

            ! An unperturbed nonpositive xi is invalid for turbulent resistance.
            ELSEIF (xi_effective .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive config%xi in Voellmy analytic solver')

            END IF

            ! Freeze the basal normal loading at substep entry, including curvature acceleration.
            coulomb_stress = config%mu * mixture_density * (red_grav +                                                 &
                        curvature_acceleration) * h * SQRT(grav_coeff)
            ! Clamp Coulomb strength before the optional pore-pressure correction.
            coulomb_stress = MAX(0.0_wp, coulomb_stress)
            ! Reduce Coulomb strength by pore pressure without allowing negative resistance.
            IF (use_pore_pressure) coulomb_stress = MAX(0.0_wp, coulomb_stress -                                       &
                        config%mu * SQRT(grav_coeff) * exc_pore_pres)
            ! Convert Coulomb stress to speed deceleration using mixture mass and speed ratio.
            constant_drag = coulomb_stress / (mixture_density * h * speed_ratio)
            ! Convert the turbulent term to a quadratic horizontal-speed coefficient.
            quadratic_drag = red_grav * speed_ratio / (xi_effective*h)
            ! Integrate the scalar nonnegative speed using the common frozen-state solver.
            CALL solve_exact_velocity_flow(EXACT_FLOW_QUADRATIC_POLYNOMIAL,                                            &
                        [constant_drag, 0.0_wp, quadratic_drag], dt,                                                   &
                        speed_before, speed_after)
            ! Recover Cartesian components without changing the initial horizontal direction.
            velocity_after = (speed_after / speed_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_voellmy_analytic

END MODULE rheology_voellmy_2d