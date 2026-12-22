!> @file rheology_mui_voellmy_2d.f90
!> @brief Combines regularized granular inertial-number friction and turbulent drag.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Combined regularized \f$\mu(I)\f$ and Voellmy model (model 12).
!> \details The semi-implicit basal term uses the regularized granular law
!> \f[
!> I=\frac{d\dot\gamma}{\sqrt{\sigma'_n/\rho_p}},\quad
!> \mu(I)=\frac{\mu_s I_0+\mu_2 I+\mu_{I,\infty}I^2}{I_0+I},\quad
!> \tau_b=\mu(I)\sigma'_n,
!> \f]
!> with \f$\dot\gamma=(5/2)|\boldsymbol{u}|/(h_{\rm eff}\sqrt{G})\f$ and
!> \f$\sigma'_n=\max(\epsilon,\sqrt{G}\max(0,\rho_m(g'+a_c)h_{\rm eff}
!> -\mathbf{1}_p p_e))\f$. Here \f$h_{\rm eff}\f$ is depth regularized by
!> machine epsilon, and \f$\mathbf{1}_p\f$ enables pore-pressure reduction.
!> The basal source is
!> \f$\boldsymbol{S}_b=-\tau_b\boldsymbol{u}_h/|\boldsymbol{u}|\f$. The
!> implicit turbulent term is
!> \f$\boldsymbol{S}_t=-\rho_mg'|\boldsymbol{u}|^2
!> \boldsymbol{u}_h/(\xi|\boldsymbol{u}|)\f$. The module exposes
!> \ref eval_rheology_mui_voellmy_semi_implicit for the regularized basal part and
!> \ref eval_rheology_mui_voellmy_implicit for the turbulent part. The granular
!> source uses Sauter particle diameter and average particle density when
!> multiple solid classes are present.
!> \ref eval_rheology_mui_voellmy_analytic integrates the combined
!> speed-dependent source with non-velocity state frozen explicitly.
!********************************************************************************
MODULE rheology_mui_voellmy_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE parameters_2d, ONLY : wp, n_solid
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE solid_transport_parameters_2d, ONLY : diam_s, rho_s
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_mixture, ONLY : sauter_diameter, average_density_solids
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_MUI_VOELLMY
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_mui_voellmy_explicit
    PUBLIC :: eval_rheology_mui_voellmy_semi_implicit
    PUBLIC :: eval_rheology_mui_voellmy_implicit
    PUBLIC :: eval_rheology_mui_voellmy_implicit_real
    PUBLIC :: eval_rheology_mui_voellmy_analytic

CONTAINS

    !> @brief Evaluate the complete explicit mu(I)-Voellmy momentum rate.
    !> @details Sum the REAL semi-implicit and implicit resistance terms evaluated at the
    !> same supplied physical state. No time integration or momentum update
    !> is performed by this rate evaluator.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[in] use_stochastic Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] rate Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_mui_voellmy_explicit(config, state, grav_coeff, use_pore_pressure, use_stochastic,        &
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

        !> Signed coefficient multiplying horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: rate

        REAL(wp) :: frozen,implicit_drag

        CALL eval_rheology_mui_voellmy_semi_implicit(config,state,grav_coeff,use_pore_pressure,                        &
            frozen)
        CALL eval_rheology_mui_voellmy_implicit_real(config,state,use_stochastic,stochastic_value,                     &
            implicit_drag)
        rate=frozen+implicit_drag
    END SUBROUTINE eval_rheology_mui_voellmy_explicit

    !> @brief Evaluate the semi-implicit mu(I)-Voellmy momentum rate.
    !> @details Select class-averaged particle diameter and density when needed. Compute
    !> effective normal stress with pore-pressure reduction and the depth/stress
    !> floors, then evaluate shear rate and the rational mu(I) friction law.
    !> Divide the stress by total speed. Return zero at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_mui_voellmy_semi_implicit(config,state,grav_coeff,use_pore_pressure,drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag
        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state
        !> Dimensionless bed-slope gravity multiplier G.
        REAL(wp), INTENT(IN) :: grav_coeff
        !> Enable reduction of basal stress by excess pore pressure.
        LOGICAL, INTENT(IN) :: use_pore_pressure
        INCLUDE 'rheology_mui_friction.inc'
    END SUBROUTINE eval_rheology_mui_voellmy_semi_implicit

    !> @brief Evaluate the COMPLEX implicit mu(I)-Voellmy momentum rate.
    !> @details Evaluate the turbulent Voellmy term through the common REAL/COMPLEX
    !> kernel. The stochastic xi increment is clamped to [1,1e5] when enabled.
    !> The granular basal contribution is evaluated semi-implicitly.
    !> Use the shared algebra with complex-step perturbations for Newton.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_mui_voellmy_implicit(config,state,use_stochastic_xi,stochastic_value,drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        COMPLEX(wp), INTENT(OUT) :: drag
        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Effective turbulent resistance parameter [m/s2].
        REAL(wp) :: xi_eff
        REAL(wp) :: xi_parameter

        !> Cell-local COMPLEX physical state carrying Newton perturbations.
        TYPE(physical_state_complex), INTENT(IN) :: state
        ! Borrow the unperturbed coefficient from the selected layer configuration.
        xi_parameter=config%xi
        INCLUDE 'rheology_voellmy_turbulent.inc'
    END SUBROUTINE eval_rheology_mui_voellmy_implicit

    !> @brief Evaluate the REAL implicit mu(I)-Voellmy momentum rate.
    !> @details Evaluate the turbulent Voellmy term through the common REAL/COMPLEX
    !> kernel. The stochastic xi increment is clamped to [1,1e5] when enabled.
    !> The granular basal contribution is evaluated semi-implicitly.
    !> Use the same shared algebra as the COMPLEX Newton kernel.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_value Additive xi perturbation [m/s2].
    !> @param[out] drag Signed resistance per unit horizontal velocity [Pa s/m].
    SUBROUTINE eval_rheology_mui_voellmy_implicit_real(config,state,use_stochastic_xi,stochastic_value,                &
            drag)

        !> Signed resistance per unit horizontal velocity [Pa s/m].
        REAL(wp), INTENT(OUT) :: drag
        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config
        !> Cell-local REAL physical state, read-only during evaluation.
        TYPE(physical_state_real), INTENT(IN) :: state
        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Effective turbulent resistance parameter [m/s2].
        REAL(wp) :: xi_eff
        REAL(wp) :: xi_parameter
        ! Borrow the unperturbed coefficient from the selected layer configuration.
        xi_parameter=config%xi
        INCLUDE 'rheology_voellmy_turbulent.inc'
    END SUBROUTINE eval_rheology_mui_voellmy_implicit_real

    !> @brief Integrate mu(I)-Voellmy resistance with frozen non-velocity inputs.
    !> @details For frozen particle properties, depth, effective normal stress and
    !> total-to-horizontal speed ratio, I=k*V with V the horizontal speed. The
    !> granular acceleration is B*mu(k*V), where B is effective normal stress
    !> divided by mixture mass per area and the speed ratio.
    !> The Voellmy term adds c*V**2 with c=gprime*speed_ratio/(xi*h).
    !> The scalar solution preserves the initial direction and cannot cross rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] curvature_acceleration Frozen curvature-induced normal acceleration [m/s2].
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[in] use_stochastic_xi Enable the stochastic perturbation of the Voellmy coefficient xi.
    !> @param[in] stochastic_xi_value Additive xi perturbation [m/s2].
    !> @param[in] mod_vel_hor_before Initial horizontal speed [m/s].
    !> @param[out] mod_vel_hor_after Final horizontal speed [m/s].
    SUBROUTINE eval_rheology_mui_voellmy_analytic(config,dt,state,speed_ratio,grav_coeff,                              &
            curvature_acceleration,use_pore_pressure,use_stochastic_xi,stochastic_xi_value,mod_vel_hor_before,         &
            mod_vel_hor_after)

        !> Initial horizontal speed [m/s].
        REAL(wp), INTENT(IN) :: mod_vel_hor_before

        !> Final horizontal speed [m/s].
        REAL(wp), INTENT(OUT) :: mod_vel_hor_after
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

        !> Name of the resistance law for input diagnostics.
        CHARACTER(*), PARAMETER :: law_name='mu(I)-Voellmy'

        !> Numerator and denominator coefficients of granular deceleration.
        REAL(wp) :: granular(5)

        !> Effective turbulent resistance parameter [m/s2].
        REAL(wp) :: xi_eff

        !> Coefficient of squared horizontal speed in the deceleration [1/m].
        REAL(wp) :: turbulent_drag
        INCLUDE 'rheology_mui_analytic.inc'
        xi_eff = config%xi
        ! Perturb and bound xi only when stochastic forcing is enabled.
        IF (use_stochastic_xi) THEN
            xi_eff = config%xi + stochastic_xi_value
            xi_eff = MIN(1.0E5_wp, MAX(1.0_wp, xi_eff))
        ! A nonpositive unperturbed xi cannot define turbulent resistance.
        ELSEIF (xi_eff .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive xi in mu(I)-Voellmy analytic solver')
        END IF
        ! Convert the shared Voellmy stress into a quadratic horizontal-speed decay coefficient.
        turbulent_drag = state%g_prime * speed_ratio / (xi_eff*state%h)
        CALL solve_exact_velocity_flow(EXACT_FLOW_MUI_VOELLMY, [granular,turbulent_drag],                              &
            dt,mod_vel_hor_before,mod_vel_hor_after)
    END SUBROUTINE eval_rheology_mui_voellmy_analytic

END MODULE rheology_mui_voellmy_2d
