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
!> mod_vel-dependent source with non-velocity state frozen explicitly.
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
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        REAL(wp), INTENT(IN) :: stochastic_value
        LOGICAL, INTENT(IN) :: use_pore_pressure, use_stochastic
        REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: sx,sy,ix,iy

        CALL eval_rheology_mui_voellmy_semi_implicit(config,state,grav_coeff,use_pore_pressure,sx,sy)
        CALL eval_rheology_mui_voellmy_implicit_real(config,state,use_stochastic,stochastic_value,ix,iy)
        rate=[sx+ix,sy+iy]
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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        LOGICAL, INTENT(IN) :: use_pore_pressure
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        REAL(wp) :: particle_diameter
        REAL(wp) :: particle_density
        REAL(wp) :: effective_depth
        REAL(wp) :: effective_vertical_stress
        REAL(wp) :: effective_normal_stress
        REAL(wp) :: shear_rate
        REAL(wp) :: inertial_number
        REAL(wp) :: friction_coefficient
        REAL(wp) :: friction_stress

        ASSOCIATE(h => state%h,                                                                                        &
                    u => state%u,                                                                                      &
                    v => state%v,                                                                                      &
                    rhom => state%rho_m,                                                                               &
                    red_grav => state%red_grav,                                                                        &
                    solid_fraction => state%alphas,                                                                    &
                    exc_pore_pres => state%exc_pore_pres)
        rate_x = 0.0_wp
        rate_y = 0.0_wp
        IF ( state%mod_vel .LE. 0.0_wp ) RETURN

        IF ( n_solid .GT. 1 ) THEN
            particle_diameter = sauter_diameter(solid_fraction)
            particle_density = average_density_solids(solid_fraction)

        ELSE
            particle_diameter = diam_s(1)
            particle_density = rho_s(1)

        END IF

        effective_depth = h

        IF ( effective_depth .LT. EPSILON(1.0_wp) ) THEN
            effective_depth = EPSILON(1.0_wp)

        END IF

        effective_vertical_stress = rhom *                                                                             &
                    ( red_grav + state%curvature_acceleration ) * effective_depth

        IF ( use_pore_pressure ) THEN
            effective_vertical_stress = effective_vertical_stress -                                                    &
                        exc_pore_pres

        END IF

        effective_vertical_stress = MAX(effective_vertical_stress, 0.0_wp)
        effective_normal_stress = MAX(0.0_wp, effective_vertical_stress *                                              &
                    SQRT(grav_coeff))

        IF ( effective_normal_stress .LT. EPSILON(1.0_wp) ) THEN
            effective_normal_stress = EPSILON(1.0_wp)

        END IF

        shear_rate = 5.0_wp/2.0_wp * state%mod_vel /                                                                   &
                    (effective_depth * SQRT(grav_coeff))
        inertial_number = particle_diameter * shear_rate /                                                             &
                    SQRT(effective_normal_stress / particle_density)
        friction_coefficient = (config%mu_s * config%I_0 + config%mu_2 * inertial_number +                             &
                    config%muI_inf * inertial_number**2) / (config%I_0 + inertial_number)
        friction_stress = friction_coefficient * effective_normal_stress
        rate_x = rate_x - friction_stress * (u / state%mod_vel)
        rate_y = rate_y - friction_stress * (v / state%mod_vel)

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp) :: xi_effective, xi_parameter
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y
        COMPLEX(wp) :: turbulent_stress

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        REAL(wp) :: xi_effective, xi_parameter, turbulent_stress

        xi_parameter=config%xi
        INCLUDE 'rheology_voellmy_turbulent.inc'
    END SUBROUTINE eval_rheology_mui_voellmy_implicit_real

    !> @brief Integrate mu(I)-Voellmy resistance with frozen non-velocity inputs.
    !> @details Freeze particle properties, depth, effective stress and speed ratio.
    !> Combine the rational inertial-number decay with the quadratic Voellmy
    !> term using the selected xi. Invert the scalar elapsed-time integral,
    !> then rescale the original horizontal velocity direction.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio, grav_coeff, curvature_acceleration
        LOGICAL, INTENT(IN) :: use_pore_pressure, use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_xi_value
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: velocity_before(2)
        REAL(wp) :: speed_before, speed_after, particle_diameter, particle_density
        REAL(wp) :: effective_depth, vertical_stress, normal_stress
        REAL(wp) :: inertial_slope, basal_factor, sqrt_gravity
        REAL(wp) :: xi_effective, turbulent_drag

        ASSOCIATE(h => state%h,                                                                                        &
                    rhom => state%rho_m,                                                                               &
                    red_grav => state%red_grav,                                                                        &
                    solid_fraction => state%alphas,                                                                    &
                    exc_pore_pres => state%exc_pore_pres)
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, h, speed_ratio, speed_before, 'mu(I)-Voellmy')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

        IF (rhom .LE. 0.0_wp .OR. grav_coeff .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error(                                                                           &
                    'Nonpositive density or gravity multiplier in mu(I)-Voellmy analytic solver')

        END IF

        IF (n_solid .GT. 1) THEN
            particle_diameter = sauter_diameter(solid_fraction)
            particle_density = average_density_solids(solid_fraction)

        ELSE
            particle_diameter = diam_s(1)
            particle_density = rho_s(1)

        END IF

        IF (particle_diameter .LE. 0.0_wp .OR. particle_density .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive particle property in mu(I)-Voellmy analytic solver')

        END IF

        IF (config%I_0 .LT. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Negative I_0 in mu(I)-Voellmy analytic solver')

        END IF

        effective_depth = MAX(h, EPSILON(1.0_wp))
        vertical_stress = rhom *                                                                                       &
                    (red_grav + curvature_acceleration) * effective_depth
        IF (use_pore_pressure) vertical_stress = vertical_stress -                                                     &
                    exc_pore_pres
        vertical_stress = MAX(vertical_stress, 0.0_wp)
        normal_stress = MAX(EPSILON(1.0_wp),                                                                           &
                    vertical_stress * SQRT(grav_coeff))
        sqrt_gravity = SQRT(grav_coeff)
        inertial_slope = 2.5_wp * particle_diameter * speed_ratio /                                                    &
                    (effective_depth * sqrt_gravity *                                                                  &
                    SQRT(normal_stress/particle_density))
        basal_factor = normal_stress / (rhom*h*speed_ratio)
        xi_effective = config%xi

        IF (use_stochastic_xi) THEN
            xi_effective = config%xi + stochastic_xi_value
            xi_effective = MIN(1.0E5_wp, MAX(1.0_wp, xi_effective))

        ELSEIF (xi_effective .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive xi in mu(I)-Voellmy analytic solver')

        END IF

        turbulent_drag = red_grav * speed_ratio / (xi_effective*h)
        CALL solve_exact_velocity_flow(EXACT_FLOW_MUI_VOELLMY,                                                         &
                    [basal_factor*config%mu_s*config%I_0, basal_factor*config%mu_2*inertial_slope,                     &
                    basal_factor*config%muI_inf*inertial_slope**2, config%I_0, inertial_slope,                         &
                    turbulent_drag], dt, speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_mui_voellmy_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
END MODULE rheology_mui_voellmy_2d