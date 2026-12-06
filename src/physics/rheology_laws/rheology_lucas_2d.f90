!> @file rheology_lucas_2d.f90
!> @brief Evaluates Coulomb resistance with velocity weakening above a threshold.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Lucas velocity-weakening Coulomb basal-friction model (model 10).
!> \details For friction mod_vel \f$U_f\f$, the coefficient is constant below
!> the transition mod_vel \f$U_w\f$ (and for shallow flow), and weakens above
!> that threshold:
!> \f[
!> \mu(U_f)=
!> \begin{cases}
!> \mu_0, & U_f<U_w\ \mathrm{or}\ h<0.1,\\
!> \mu_\infty+(\mu_0-\mu_\infty)U_w/U_f, & \mathrm{otherwise}.
!> \end{cases}
!> \f]
!> The source is \f$\boldsymbol{S}=-\rho_m\mu hG(g'+a_c)
!> \boldsymbol{u}_h/|\boldsymbol{u}_h|\f$. When stochastic mode is enabled,
!> its increment is added to the mod_vel before evaluating the law. The module
!> exposes \ref eval_rheology_lucas_semi_implicit for the x/y momentum rates and
!> \ref eval_rheology_lucas_analytic for exact integration of the frozen
!> speed-decay law with non-velocity variables explicit.
!********************************************************************************
MODULE rheology_lucas_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_LUCAS
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_lucas_explicit
    PUBLIC :: eval_rheology_lucas_semi_implicit
    PUBLIC :: eval_rheology_lucas_implicit
    PUBLIC :: eval_rheology_lucas_analytic
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit Lucas momentum rate.
    !> @details Delegate to the semi-implicit rate kernel, which contains the entire
    !> physical resistance for this law. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_stochastic Enable the stochastic perturbation of friction speed.
    !> @param[in] stochastic_value Additive friction-speed perturbation [m/s].
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_lucas_explicit(config, state, grav_coeff, use_stochastic, stochastic_value, rate)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        REAL(wp), INTENT(IN) :: stochastic_value
        LOGICAL, INTENT(IN) :: use_stochastic
        REAL(wp), INTENT(OUT) :: rate(2)
        ! The implicit component is identically zero for Lucas rheology.
        CALL eval_rheology_lucas_semi_implicit(config,state, grav_coeff, use_stochastic, stochastic_value, rate(1),    &
            rate(2))
    END SUBROUTINE eval_rheology_lucas_explicit

    !> @brief Evaluate the semi-implicit Lucas momentum rate.
    !> @details Shift total speed by the optional stochastic increment. Use mu_0 below
    !> U_w or for depth below 0.1 m; otherwise evaluate inverse-speed weakening.
    !> Multiply by density, depth, G and the gravity-plus-curvature acceleration,
    !> then project along the horizontal velocity. Return zero at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] stochastic Enable the stochastic perturbation of friction speed.
    !> @param[in] stochastic_value Additive friction-speed perturbation [m/s].
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lucas_semi_implicit(config, state, grav_coeff,                                            &
        stochastic, stochastic_value, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        LOGICAL, INTENT(IN) :: stochastic
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        REAL(wp) :: friction_speed
        REAL(wp) :: friction_coefficient
        REAL(wp) :: friction_stress

        rate_x = 0.0_wp
        rate_y = 0.0_wp

        IF ( state%mod_vel .GT. 0.0_wp ) THEN

            IF ( stochastic ) THEN
                    friction_speed = state%mod_vel + stochastic_value

            ELSE
                    friction_speed = state%mod_vel

            END IF

            IF ( friction_speed .LT. config%U_w ) THEN
                    friction_coefficient = config%mu_0

            ELSE
                    IF ( state%h .LT. 0.1_wp ) THEN
                            friction_coefficient = config%mu_0

                    ELSE
                            friction_coefficient = config%mu_inf +                                                     &
                                (config%mu_0-config%mu_inf)/(friction_speed/config%U_w)

                    END IF

            END IF

            friction_stress = state%rho_m * ( friction_coefficient * state%h *                                         &
                        grav_coeff * ( state%red_grav + state%curvature_acceleration ) )
            rate_x = rate_x - friction_stress * state%u / state%mod_vel_hor
            rate_y = rate_y - friction_stress * state%v / state%mod_vel_hor

        END IF

    END SUBROUTINE eval_rheology_lucas_semi_implicit

    !> @brief Evaluate the COMPLEX implicit Lucas momentum rate.
    !> @details Return an identically zero contribution, including its imaginary part.
    !> The physical law is evaluated entirely in the semi-implicit kernel;
    !> this interface is intentionally retained.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_lucas_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y

        rate_x = CMPLX(0.0_wp,0.0_wp,wp)
        rate_y = CMPLX(0.0_wp,0.0_wp,wp)
    END SUBROUTINE eval_rheology_lucas_implicit

    !> @brief Integrate Lucas resistance with frozen non-velocity inputs.
    !> @details Freeze depth, gravity and curvature; reject nonpositive U_w. Pass the
    !> speed ratio, stochastic shift and shallow-flow flag to the scalar decay
    !> integrator. For nonpositive base drag retain the original velocity.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] curvature_term Frozen curvature-induced normal acceleration [m/s2].
    !> @param[in] stochastic Enable the stochastic perturbation of friction speed.
    !> @param[in] stochastic_value Additive friction-speed perturbation [m/s].
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_lucas_analytic(config, dt, state, speed_ratio, grav_coeff, curvature_term, stochastic,    &
        stochastic_value, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio, grav_coeff, curvature_term
        LOGICAL, INTENT(IN) :: stochastic
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: velocity_before(2)
        REAL(wp) :: speed_before, speed_after, shift, scale_factor, shallow

        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, speed_before, 'Lucas')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

        IF (config%U_w .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive config%U_w in Lucas analytic solver')

        END IF

        scale_factor = grav_coeff * (state%red_grav + curvature_term)
        IF (scale_factor .LE. 0.0_wp) RETURN
        shift = 0.0_wp
        IF (stochastic) shift = stochastic_value
        shallow = 0.0_wp
        IF (state%h .LT. 0.1_wp) shallow = 1.0_wp
        CALL solve_exact_velocity_flow(EXACT_FLOW_LUCAS,                                                               &
            [scale_factor, speed_ratio, shift, config%mu_0, config%mu_inf, config%U_w,                                 &
                shallow], dt, speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before
    END SUBROUTINE eval_rheology_lucas_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
    ! Valid zero component of the configured Newton treatment.
END MODULE rheology_lucas_2d