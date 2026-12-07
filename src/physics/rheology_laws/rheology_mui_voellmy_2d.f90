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
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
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

        !> Conservative horizontal momentum source vector [Pa].
        REAL(wp), INTENT(OUT) :: rate(2)

        !> Semi-implicit granular x-momentum contribution [Pa].
        REAL(wp) :: semi_implicit_rate_x

        !> Semi-implicit granular y-momentum contribution [Pa].
        REAL(wp) :: semi_implicit_rate_y

        !> Implicit turbulent x-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_x

        !> Implicit turbulent y-momentum contribution [Pa].
        REAL(wp) :: implicit_rate_y

        ! Evaluate both partitions at the same state and sum their conservative rates.
        CALL eval_rheology_mui_voellmy_semi_implicit(config,state,grav_coeff,use_pore_pressure, &
            semi_implicit_rate_x,semi_implicit_rate_y)
        CALL eval_rheology_mui_voellmy_implicit_real(config,state,use_stochastic,stochastic_value, &
            implicit_rate_x,implicit_rate_y)
        rate=[semi_implicit_rate_x+implicit_rate_x,semi_implicit_rate_y+implicit_rate_y]
    END SUBROUTINE eval_rheology_mui_voellmy_explicit

    !> @brief Evaluate the semi-implicit mu(I)-Voellmy momentum rate.
    !> @details Select class-averaged particle diameter and density when needed. Compute
    !> effective normal stress with pore-pressure reduction and the depth/stress
    !> floors, then evaluate shear rate and the rational mu(I) friction law.
    !> Project the stress using total speed. Return zero at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_mui_voellmy_semi_implicit(config, state, grav_coeff, use_pore_pressure, rate_x, rate_y)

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

        !> Representative Sauter particle diameter [m].
        REAL(wp) :: d32

        !> Representative volume-weighted solid density [kg/m3].
        REAL(wp) :: rho_s_mean

        !> Flow depth bounded below by the existing machine-epsilon floor [m].
        REAL(wp) :: h_eff

        !> Vertical compressive stress including optional excess pore-pressure reduction [Pa].
        REAL(wp) :: sigma_v_eff

        !> Bed-normal effective stress with numerical positive floor [Pa].
        REAL(wp) :: sigma_n_eff

        !> Basal shear-rate estimate based on a Bagnold profile [1/s].
        REAL(wp) :: shear_rate

        !> Ratio of grain-scale shear speed to pressure-controlled inertial speed [-].
        REAL(wp) :: I_num

        !> Regularized inertial-number friction coefficient [-].
        REAL(wp) :: mu

        !> Granular basal resistance magnitude [Pa].
        REAL(wp) :: tau_fric

        ASSOCIATE(h => state%h,                                                                                        &
                    u => state%u,                                                                                      &
                    v => state%v,                                                                                      &
                    rho_m => state%rho_m,                                                                    &
                    g_prime => state%red_grav,                                                                        &
                    alpha_s => state%alphas,                                                                    &
                    p_excess => state%exc_pore_pres)
            rate_x = 0.0_wp
            rate_y = 0.0_wp
            ! At rest the total-speed projection is undefined; return zero granular resistance.
            IF ( state%mod_vel_tot .LE. 0.0_wp ) RETURN

            ! Use composition-weighted particle properties for mixtures; a single class uses its own
            ! diameter and density.
            IF ( n_solid .GT. 1 ) THEN
                d32 = sauter_diameter(alpha_s)
                rho_s_mean = average_density_solids(alpha_s)

            ELSE
                d32 = diam_s(1)
                rho_s_mean = rho_s(1)

            END IF

            ! Regularize the depth denominator and stress evaluation using the existing numerical floor.
            h_eff = h

            IF ( h_eff .LT. EPSILON(1.0_wp) ) THEN
                h_eff = EPSILON(1.0_wp)

            END IF

            ! Form vertical loading from reduced gravity and curvature acceleration.
            sigma_v_eff = rho_m *                                                              &
                        ( g_prime + state%curvature_acceleration ) * h_eff

            ! Subtract excess pore pressure from vertical loading only when enabled for the layer.
            IF ( use_pore_pressure ) THEN
                sigma_v_eff = sigma_v_eff -                                                &
                            p_excess

            END IF

            ! Exclude tensile vertical loading before projecting it onto the bed normal.
            sigma_v_eff = MAX(sigma_v_eff, 0.0_wp)
            sigma_n_eff = MAX(0.0_wp, sigma_v_eff *                                          &
                        SQRT(grav_coeff))

            ! The positive numerical stress floor prevents division by zero in the inertial number.
            ! It is not a prescribed physical confinement pressure.
            IF ( sigma_n_eff .LT. EPSILON(1.0_wp) ) THEN
                sigma_n_eff = EPSILON(1.0_wp)

            END IF

            ! Estimate shear using the Bagnold-profile factor 5/2 and the bed geometry.
            shear_rate = 5.0_wp/2.0_wp * state%mod_vel_tot /                                                           &
                        (h_eff * SQRT(grav_coeff))
            ! Compare grain-scale shear velocity with the inertial velocity from effective stress and solid density.
            I_num = d32 * shear_rate /                                                         &
                        SQRT(sigma_n_eff / rho_s_mean)
            ! Evaluate the rational friction law, including its high-inertial-number growth term.
            mu = (config%mu_s * config%I_0 + config%mu_2 * I_num +                         &
                        config%muI_inf * I_num**2) / (config%I_0 + I_num)
            ! Convert friction to stress and oppose horizontal motion using total speed.
            tau_fric = mu * sigma_n_eff
            rate_x = rate_x - tau_fric * (u / state%mod_vel_tot)
            rate_y = rate_y - tau_fric * (v / state%mod_vel_tot)

        END ASSOCIATE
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
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_mui_voellmy_implicit(config, state, use_stochastic_xi, stochastic_value, rate_x, rate_y)

        !> Read-only coefficients of the selected material layer.
        TYPE(rheology_config_type), INTENT(IN) :: config

        !> Enable the stochastic perturbation of the Voellmy coefficient xi.
        LOGICAL, INTENT(IN) :: use_stochastic_xi

        !> Additive xi perturbation [m/s2].
        REAL(wp), INTENT(IN) :: stochastic_value

        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_eff

        !> Unperturbed layer-specific Voellmy coefficient [m/s2].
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
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_mui_voellmy_implicit_real(config, state, use_stochastic_xi,                               &
        stochastic_value, rate_x, rate_y)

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

        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_eff

        !> Unperturbed layer-specific Voellmy coefficient [m/s2].
        REAL(wp) :: xi_parameter

        !> Voellmy turbulent resistance magnitude [Pa].
        REAL(wp) :: tau_turb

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
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_mui_voellmy_analytic(config, dt, state, speed_ratio, grav_coeff, curvature_acceleration,  &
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

        !> Representative Sauter particle diameter [m].
        REAL(wp) :: d32

        !> Representative volume-weighted solid density [kg/m3].
        REAL(wp) :: rho_s_mean

        !> Flow depth bounded below by the existing machine-epsilon floor [m].
        REAL(wp) :: h_eff

        !> Frozen vertical effective compressive stress [Pa].
        REAL(wp) :: sigma_v_eff_before

        !> Frozen bed-normal effective stress including numerical floor [Pa].
        REAL(wp) :: sigma_n_eff_before

        !> Proportionality coefficient between inertial number and horizontal speed [s/m].
        REAL(wp) :: inertial_number_per_speed

        !> Effective normal stress divided by mixture mass per area and speed ratio [m/s2].
        REAL(wp) :: basal_acceleration_scale

        !> Square root of dimensionless bed-slope gravity multiplier [-].
        REAL(wp) :: sqrt_bed_metric

        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_eff

        !> Frozen quadratic Voellmy speed decay coefficient [1/m].
        REAL(wp) :: turbulent_drag

        ASSOCIATE(h => state%h,                                                                                        &
                    rho_m => state%rho_m,                                                                    &
                    g_prime => state%red_grav,                                                                        &
                    alpha_s => state%alphas,                                                                    &
                    p_excess => state%exc_pore_pres)
            ! Initialize the result to the original velocity and retain its direction.
            velocity_before = [state%u,state%v]
            velocity_after = velocity_before
            mod_vel_hor_before = SQRT(SUM(velocity_before**2))
            ! Validate the duration and frozen state before evaluating inverse-depth and speed factors.
            CALL validate_analytic_velocity_inputs(dt, h, speed_ratio, mod_vel_hor_before, 'mu(I)-Voellmy')
            ! Zero duration or initial rest leaves the initialized velocity unchanged.
            IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN

            ! Positive density and bed metric are required by the stress and acceleration scales.
            IF (rho_m .LE. 0.0_wp .OR. grav_coeff .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive density or gravity multiplier in mu(I)-Voellmy analytic solver')

            END IF

            ! Freeze the representative particle properties at the substep entry composition.
            IF (n_solid .GT. 1) THEN
                d32 = sauter_diameter(alpha_s)
                rho_s_mean = average_density_solids(alpha_s)

            ELSE
                d32 = diam_s(1)
                rho_s_mean = rho_s(1)

            END IF

            ! Nonpositive particle properties cannot define an inertial velocity scale.
            IF (d32 .LE. 0.0_wp .OR. rho_s_mean .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive particle property in mu(I)-Voellmy analytic solver')

            END IF

            ! Reject a negative transition inertial number before forming the rational law.
            IF (config%I_0 .LT. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Negative I_0 in mu(I)-Voellmy analytic solver')

            END IF

            ! Use the same numerical depth floor as the instantaneous granular source.
            h_eff = MAX(h, EPSILON(1.0_wp))
            ! Freeze the gravity-plus-curvature vertical loading throughout the substep.
            sigma_v_eff_before = rho_m *                                                                 &
                        (g_prime + curvature_acceleration) * h_eff
            ! Apply the selected layer's excess pore-pressure correction before the nonnegative stress clamp.
            IF (use_pore_pressure) sigma_v_eff_before = sigma_v_eff_before -                                   &
                        p_excess
            sigma_v_eff_before = MAX(sigma_v_eff_before, 0.0_wp)
            ! Retain the numerical normal-stress floor to define the inertial velocity.
            sigma_n_eff_before = MAX(EPSILON(1.0_wp),                                                                &
                        sigma_v_eff_before * SQRT(grav_coeff))
            sqrt_bed_metric = SQRT(grav_coeff)
            ! With all non-velocity quantities frozen, the inertial number is proportional to horizontal speed.
            inertial_number_per_speed = 2.5_wp * d32 * speed_ratio /                                     &
                        (h_eff * sqrt_bed_metric *                                                           &
                        SQRT(sigma_n_eff_before/rho_s_mean))
            ! Divide effective normal stress by physical mixture mass and the frozen total-to-horizontal speed ratio.
            basal_acceleration_scale = sigma_n_eff_before / (rho_m*h*speed_ratio)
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
            turbulent_drag = g_prime * speed_ratio / (xi_eff*h)
            ! Pass the rational decay coefficients in the common solver's established order.
            CALL solve_exact_velocity_flow(EXACT_FLOW_MUI_VOELLMY,                                                     &
                        [basal_acceleration_scale*config%mu_s*config%I_0, &
                            basal_acceleration_scale*config%mu_2*inertial_number_per_speed,                     &
                        basal_acceleration_scale*config%muI_inf*inertial_number_per_speed**2, config%I_0, &
                            inertial_number_per_speed,                         &
                        turbulent_drag], dt, mod_vel_hor_before, mod_vel_hor_after)
            ! Recover Cartesian velocity along the original direction without reversal.
            velocity_after = (mod_vel_hor_after / mod_vel_hor_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_mui_voellmy_analytic

END MODULE rheology_mui_voellmy_2d