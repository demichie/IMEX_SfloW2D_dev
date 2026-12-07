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
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff
        LOGICAL, INTENT(IN) :: use_pore_pressure
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        !> Representative Sauter particle diameter [m].
        REAL(wp) :: particle_diameter

        !> Representative volume-weighted solid density [kg/m3].
        REAL(wp) :: particle_density

        !> Flow depth bounded below by the existing machine-epsilon floor [m].
        REAL(wp) :: effective_depth

        !> Vertical compressive stress including optional excess pore-pressure reduction [Pa].
        REAL(wp) :: effective_vertical_stress

        !> Bed-normal effective stress with numerical positive floor [Pa].
        REAL(wp) :: effective_normal_stress

        !> Depth-averaged shear-rate estimate based on a Bagnold profile [1/s].
        REAL(wp) :: shear_rate

        !> Ratio of grain-scale shear speed to pressure-controlled inertial speed [-].
        REAL(wp) :: inertial_number

        !> Regularized inertial-number friction coefficient [-].
        REAL(wp) :: friction_coefficient

        !> Granular basal resistance magnitude [Pa].
        REAL(wp) :: friction_stress

        ASSOCIATE(h => state%h,                                                                                        &
                    u => state%u,                                                                                      &
                    v => state%v,                                                                                      &
                    mixture_density => state%rho_m,                                                                    &
                    red_grav => state%red_grav,                                                                        &
                    solid_fraction => state%alphas,                                                                    &
                    exc_pore_pres => state%exc_pore_pres)
            rate_x = 0.0_wp
            rate_y = 0.0_wp
            ! At rest the total-speed projection is undefined; return zero granular resistance.
            IF ( state%mod_vel .LE. 0.0_wp ) RETURN

            ! Use composition-weighted particle properties for mixtures; a single class uses its own
            ! diameter and density.
            IF ( n_solid .GT. 1 ) THEN
                particle_diameter = sauter_diameter(solid_fraction)
                particle_density = average_density_solids(solid_fraction)

            ELSE
                particle_diameter = diam_s(1)
                particle_density = rho_s(1)

            END IF

            ! Regularize the depth denominator and stress evaluation using the existing numerical floor.
            effective_depth = h

            IF ( effective_depth .LT. EPSILON(1.0_wp) ) THEN
                effective_depth = EPSILON(1.0_wp)

            END IF

            ! Form vertical loading from reduced gravity and curvature acceleration.
            effective_vertical_stress = mixture_density *                                                              &
                        ( red_grav + state%curvature_acceleration ) * effective_depth

            ! Subtract excess pore pressure from vertical loading only when enabled for the layer.
            IF ( use_pore_pressure ) THEN
                effective_vertical_stress = effective_vertical_stress -                                                &
                            exc_pore_pres

            END IF

            ! Exclude tensile vertical loading before projecting it onto the bed normal.
            effective_vertical_stress = MAX(effective_vertical_stress, 0.0_wp)
            effective_normal_stress = MAX(0.0_wp, effective_vertical_stress *                                          &
                        SQRT(grav_coeff))

            ! The positive numerical stress floor prevents division by zero in the inertial number.
            ! It is not a prescribed physical confinement pressure.
            IF ( effective_normal_stress .LT. EPSILON(1.0_wp) ) THEN
                effective_normal_stress = EPSILON(1.0_wp)

            END IF

            ! Estimate shear using the Bagnold-profile factor 5/2 and the bed geometry.
            shear_rate = 5.0_wp/2.0_wp * state%mod_vel /                                                               &
                        (effective_depth * SQRT(grav_coeff))
            ! Compare grain-scale shear velocity with the inertial velocity from effective stress and solid density.
            inertial_number = particle_diameter * shear_rate /                                                         &
                        SQRT(effective_normal_stress / particle_density)
            ! Evaluate the rational friction law, including its high-inertial-number growth term.
            friction_coefficient = (config%mu_s * config%I_0 + config%mu_2 * inertial_number +                         &
                        config%muI_inf * inertial_number**2) / (config%I_0 + inertial_number)
            ! Convert friction to stress and oppose horizontal motion using total speed.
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
        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_effective

        !> Unperturbed layer-specific Voellmy coefficient [m/s2].
        REAL(wp) :: xi_parameter
        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y
        !> Voellmy turbulent resistance magnitude [Pa].
        COMPLEX(wp) :: turbulent_stress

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
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        LOGICAL, INTENT(IN) :: use_stochastic_xi
        REAL(wp), INTENT(IN) :: stochastic_value
        REAL(wp), INTENT(OUT) :: rate_x, rate_y
        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_effective

        !> Unperturbed layer-specific Voellmy coefficient [m/s2].
        REAL(wp) :: xi_parameter

        !> Voellmy turbulent resistance magnitude [Pa].
        REAL(wp) :: turbulent_stress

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

        !> Representative Sauter particle diameter [m].
        REAL(wp) :: particle_diameter

        !> Representative volume-weighted solid density [kg/m3].
        REAL(wp) :: particle_density

        !> Flow depth bounded below by the existing machine-epsilon floor [m].
        REAL(wp) :: effective_depth

        !> Frozen vertical effective compressive stress [Pa].
        REAL(wp) :: frozen_vertical_stress

        !> Frozen bed-normal effective stress including numerical floor [Pa].
        REAL(wp) :: frozen_normal_stress

        !> Proportionality coefficient between inertial number and horizontal speed [s/m].
        REAL(wp) :: inertial_number_per_speed

        !> Effective normal stress divided by mixture mass per area and speed ratio [m/s2].
        REAL(wp) :: basal_acceleration_scale

        !> Square root of dimensionless bed-slope gravity multiplier [-].
        REAL(wp) :: sqrt_bed_metric

        !> Effective Voellmy coefficient including optional stochastic increment [m/s2].
        REAL(wp) :: xi_effective

        !> Frozen quadratic Voellmy speed decay coefficient [1/m].
        REAL(wp) :: turbulent_drag

        ASSOCIATE(h => state%h,                                                                                        &
                    mixture_density => state%rho_m,                                                                    &
                    red_grav => state%red_grav,                                                                        &
                    solid_fraction => state%alphas,                                                                    &
                    exc_pore_pres => state%exc_pore_pres)
            ! Initialize the result to the original velocity and retain its direction.
            velocity_before = [state%u,state%v]
            velocity_after = velocity_before
            speed_before = SQRT(SUM(velocity_before**2))
            ! Validate the duration and frozen state before evaluating inverse-depth and speed factors.
            CALL validate_analytic_velocity_inputs(dt, h, speed_ratio, speed_before, 'mu(I)-Voellmy')
            ! Zero duration or initial rest leaves the initialized velocity unchanged.
            IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

            ! Positive density and bed metric are required by the stress and acceleration scales.
            IF (mixture_density .LE. 0.0_wp .OR. grav_coeff .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error(                                                                       &
                        'Nonpositive density or gravity multiplier in mu(I)-Voellmy analytic solver')

            END IF

            ! Freeze the representative particle properties at the substep entry composition.
            IF (n_solid .GT. 1) THEN
                particle_diameter = sauter_diameter(solid_fraction)
                particle_density = average_density_solids(solid_fraction)

            ELSE
                particle_diameter = diam_s(1)
                particle_density = rho_s(1)

            END IF

            ! Nonpositive particle properties cannot define an inertial velocity scale.
            IF (particle_diameter .LE. 0.0_wp .OR. particle_density .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive particle property in mu(I)-Voellmy analytic solver')

            END IF

            ! Reject a negative transition inertial number before forming the rational law.
            IF (config%I_0 .LT. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Negative I_0 in mu(I)-Voellmy analytic solver')

            END IF

            ! Use the same numerical depth floor as the instantaneous granular source.
            effective_depth = MAX(h, EPSILON(1.0_wp))
            ! Freeze the gravity-plus-curvature vertical loading throughout the substep.
            frozen_vertical_stress = mixture_density *                                                                 &
                        (red_grav + curvature_acceleration) * effective_depth
            ! Apply the selected layer's excess pore-pressure correction before the nonnegative stress clamp.
            IF (use_pore_pressure) frozen_vertical_stress = frozen_vertical_stress -                                   &
                        exc_pore_pres
            frozen_vertical_stress = MAX(frozen_vertical_stress, 0.0_wp)
            ! Retain the numerical normal-stress floor to define the inertial velocity.
            frozen_normal_stress = MAX(EPSILON(1.0_wp),                                                                &
                        frozen_vertical_stress * SQRT(grav_coeff))
            sqrt_bed_metric = SQRT(grav_coeff)
            ! With all non-velocity quantities frozen, the inertial number is proportional to horizontal speed.
            inertial_number_per_speed = 2.5_wp * particle_diameter * speed_ratio /                                     &
                        (effective_depth * sqrt_bed_metric *                                                           &
                        SQRT(frozen_normal_stress/particle_density))
            ! Divide effective normal stress by physical mixture mass and the frozen total-to-horizontal speed ratio.
            basal_acceleration_scale = frozen_normal_stress / (mixture_density*h*speed_ratio)
            xi_effective = config%xi

            ! Perturb and bound xi only when stochastic forcing is enabled.
            IF (use_stochastic_xi) THEN
                xi_effective = config%xi + stochastic_xi_value
                xi_effective = MIN(1.0E5_wp, MAX(1.0_wp, xi_effective))

            ! A nonpositive unperturbed xi cannot define turbulent resistance.
            ELSEIF (xi_effective .LE. 0.0_wp) THEN
                CALL fatal_analytic_input_error('Nonpositive xi in mu(I)-Voellmy analytic solver')

            END IF

            ! Convert the shared Voellmy stress into a quadratic horizontal-speed decay coefficient.
            turbulent_drag = red_grav * speed_ratio / (xi_effective*h)
            ! Pass the rational decay coefficients in the common solver's established order.
            CALL solve_exact_velocity_flow(EXACT_FLOW_MUI_VOELLMY,                                                     &
                        [basal_acceleration_scale*config%mu_s*config%I_0, &
                            basal_acceleration_scale*config%mu_2*inertial_number_per_speed,                     &
                        basal_acceleration_scale*config%muI_inf*inertial_number_per_speed**2, config%I_0, &
                            inertial_number_per_speed,                         &
                        turbulent_drag], dt, speed_before, speed_after)
            ! Recover Cartesian velocity along the original direction without reversal.
            velocity_after = (speed_after / speed_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_mui_voellmy_analytic

END MODULE rheology_mui_voellmy_2d