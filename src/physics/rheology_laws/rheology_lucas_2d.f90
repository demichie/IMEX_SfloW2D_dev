!> @file rheology_lucas_2d.f90
!> @brief Evaluates Coulomb resistance with velocity weakening above a threshold.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Lucas velocity-weakening Coulomb basal-friction model (model 10).
!> \details For friction speed \f$U_f\f$, the coefficient is constant below
!> the transition speed \f$U_w\f$ (and for shallow flow), and weakens above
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
!> its increment is added to the speed before evaluating the law. The module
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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Additive friction-speed perturbation [m/s].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Enable the stochastic perturbation of friction speed.
        LOGICAL, INTENT(IN) :: use_stochastic

        !> Conservative horizontal momentum source vector [Pa].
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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state

        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff

        !> Enable the stochastic perturbation of friction speed.
        LOGICAL, INTENT(IN) :: stochastic

        !> Additive friction-speed perturbation [m/s].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Conservative x-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        REAL(wp), INTENT(OUT) :: rate_y

        !> Total speed with optional stochastic perturbation [m/s].
        REAL(wp) :: friction_speed

        !> Dimensionless basal friction coefficient from the speed-dependent law [-].
        REAL(wp) :: mu

        !> Basal friction stress before directional projection [Pa].
        REAL(wp) :: tau_fric

        rate_x = 0.0_wp
        rate_y = 0.0_wp

        ! At rest leave both source components zero; the directional projection is undefined.
        IF ( state%mod_vel_tot .GT. 0.0_wp ) THEN

            ! Perturb the friction argument, not the physical velocity used for projection.
            IF ( stochastic ) THEN
                friction_speed = state%mod_vel_tot + stochastic_value

            ELSE
                friction_speed = state%mod_vel_tot

            END IF

            ! Below the transition speed use the low-speed friction coefficient.
            IF ( friction_speed .LT. config%U_w ) THEN
                mu = config%mu_0

            ELSE
                ! The prescribed shallow-flow branch suppresses velocity weakening.
                IF ( state%h .LT. 0.1_wp ) THEN
                    mu = config%mu_0

                ELSE
                    ! Above the transition in sufficiently deep flow, weaken friction inversely with speed.
                    mu = config%mu_inf +                                                     &
                                (config%mu_0-config%mu_inf)/(friction_speed/config%U_w)

                END IF

            END IF

            ! Apply gravity-plus-curvature loading with the bed metric and project using horizontal speed.
            tau_fric = state%rho_m * ( mu * state%h *                                         &
                        grav_coeff * ( state%red_grav + state%curvature_acceleration ) )
            rate_x = rate_x - tau_fric * state%u / state%mod_vel_hor
            rate_y = rate_y - tau_fric * state%v / state%mod_vel_hor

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

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state

        !> Conservative x-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_x

        !> Conservative y-momentum source per horizontal area [Pa].
        COMPLEX(wp), INTENT(OUT) :: rate_y

        ! The implicit contribution is intentionally zero; the law belongs to the semi-implicit partition.
        rate_x = CMPLX(0.0_wp,0.0_wp,wp)
        rate_y = CMPLX(0.0_wp,0.0_wp,wp)
    END SUBROUTINE eval_rheology_lucas_implicit

    !> @brief Integrate Lucas resistance with frozen non-velocity inputs.
    !> @details For frozen depth, gravity and curvature, horizontal speed obeys
    !> dV/dt=-G*(gprime+a_c)*mu(U_f), with U_f given by the frozen speed ratio times V
    !> plus the optional stochastic increment. Below U_w or for h<0.1 m the friction
    !> is constant; above the transition it weakens inversely with U_f. The analytic
    !> decay law is inactive for nonpositive base acceleration and stops at rest.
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

        !> Enable the stochastic perturbation of friction speed.
        LOGICAL, INTENT(IN) :: stochastic

        !> Additive friction-speed perturbation [m/s].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Updated horizontal Cartesian velocity [m/s].
        REAL(wp), INTENT(OUT) :: velocity_after(2)

        !> Horizontal Cartesian velocity at substep entry [m/s].
        REAL(wp) :: velocity_before(2)

        !> Horizontal speed at substep entry [m/s].
        REAL(wp) :: mod_vel_hor_before

        !> Horizontal speed after frozen-coefficient integration [m/s].
        REAL(wp) :: mod_vel_hor_after

        !> Frozen stochastic friction-speed increment [m/s].
        REAL(wp) :: speed_shift

        !> Frozen gravity-plus-curvature acceleration multiplied by the bed metric [m/s2].
        REAL(wp) :: a_normal

        !> Real-valued shallow-flow indicator expected by the common solver: 0 or 1 [-].
        REAL(wp) :: shallow_flow_indicator

        ! Initialize the result along the original horizontal velocity direction.
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        mod_vel_hor_before = SQRT(SUM(velocity_before**2))
        ! Validate the frozen state and duration before evaluating the scalar speed law.
        CALL validate_analytic_velocity_inputs(dt, state%h, speed_ratio, mod_vel_hor_before, 'Lucas')
        ! Zero duration or initial rest leaves the initialized velocity unchanged.
        IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

        ! A positive transition speed is required by the inverse-speed law.
        IF (config%U_w .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive config%U_w in Lucas analytic solver')

        END IF

        ! Freeze gravity-plus-curvature acceleration for the scalar speed equation.
        a_normal = grav_coeff * (state%red_grav + curvature_term)
        ! Nonpositive base resistance is inactive in the analytic decay operator.
        IF (a_normal .LE. 0.0_wp) RETURN
        ! Keep the stochastic friction-speed increment fixed during integration.
        speed_shift = 0.0_wp
        IF (stochastic) speed_shift = stochastic_value
        ! Encode the shallow-flow branch using the common scalar solver's real-valued flag.
        shallow_flow_indicator = 0.0_wp
        IF (state%h .LT. 0.1_wp) shallow_flow_indicator = 1.0_wp
        ! Integrate the scalar nonnegative speed using the common frozen-state solver.
        CALL solve_exact_velocity_flow(EXACT_FLOW_LUCAS,                                                               &
            [a_normal, speed_ratio, speed_shift, config%mu_0, config%mu_inf, config%U_w,                    &
                shallow_flow_indicator], dt, mod_vel_hor_before, mod_vel_hor_after)
        ! Recover Cartesian components without changing the initial horizontal direction.
        velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before
    END SUBROUTINE eval_rheology_lucas_analytic

END MODULE rheology_lucas_2d