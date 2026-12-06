!> @file rheology_mui_2d.f90
!> @brief Evaluates regularized inertial-number granular basal friction.
!> @details Provides the physical rate and frozen-coefficient velocity integration
!> interfaces used by the layer-local rheology dispatcher and Lie source solver.

!********************************************************************************
!> \brief Regularized \f$\mu(I)\f$ granular basal-friction model (model 11).
!> \details The inertial number is formed from particle diameter \f$d\f$,
!> shear rate \f$\dot\gamma=(5/2)|\boldsymbol{u}|/(h_{\rm eff}\sqrt{G})\f$
!> and effective normal stress
!> \f$\sigma'_n=\max(\epsilon,\sqrt{G}\max(0,\rho_m(g'+a_c)h_{\rm eff}
!> -\mathbf{1}_p p_e))\f$, where \f$h_{\rm eff}\f$ is depth regularized by
!> machine epsilon and \f$\mathbf{1}_p\f$ enables pore-pressure reduction:
!> \f[
!> I=\frac{d\dot\gamma}{\sqrt{\sigma'_n/\rho_p}},\qquad
!> \mu(I)=\frac{\mu_s I_0+\mu_2 I+\mu_{I,\infty}I^2}{I_0+I}.
!> \f]
!> The basal stress is
!> \f$\tau_b=\mu(I)\sigma'_n\f$ and the returned source is
!> \f$\boldsymbol{S}=-\tau_b\boldsymbol{u}_h/|\boldsymbol{u}|\f$.
!> \ref eval_rheology_mui_semi_implicit evaluates the real-valued x/y momentum rates,
!> choosing a Sauter diameter and average solid density for mixtures with
!> multiple solid classes. \ref eval_rheology_mui_analytic solves its
!> rational mod_vel-dependent frozen-coefficient source in time.
!********************************************************************************
MODULE rheology_mui_2d
    USE diagnostics_2d, ONLY : fatal_error
    USE, INTRINSIC :: iso_fortran_env, ONLY : error_unit
    USE parameters_2d, ONLY : wp, n_solid
    USE state_types, ONLY : physical_state_real, physical_state_complex
    USE solid_transport_parameters_2d, ONLY : diam_s, rho_s
    USE rheology_parameters_2d, ONLY : rheology_config_type
    USE state_mixture, ONLY : sauter_diameter, average_density_solids
    USE rheology_analytic_utils_2d, ONLY : validate_analytic_velocity_inputs,                                          &
                fatal_analytic_input_error, solve_exact_velocity_flow,                                                 &
                EXACT_FLOW_MUI
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: eval_rheology_mui_explicit
    PUBLIC :: eval_rheology_mui_semi_implicit
    PUBLIC :: eval_rheology_mui_implicit
    PUBLIC :: eval_rheology_mui_analytic
        ! Uniform source treatment entry points. Existing kernels remain unchanged.
CONTAINS

    !> @brief Evaluate the complete explicit mu(I) momentum rate.
    !> @details Delegate to the semi-implicit rate kernel, which contains the entire
    !> physical resistance for this law. No time integration is performed.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] rate Conservative horizontal momentum source vector [Pa].
    SUBROUTINE eval_rheology_mui_explicit(config, state, grav_coeff, use_pore_pressure, rate)
        TYPE(rheology_config_type), INTENT(IN) :: config
        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: grav_coeff

        LOGICAL, INTENT(IN) :: use_pore_pressure
        REAL(wp), INTENT(OUT) :: rate(2)
        REAL(wp) :: curvature_accel
        curvature_accel=state%curvature_acceleration
        ! The mu(I) implicit component is identically zero.
        CALL eval_rheology_mui_semi_implicit(config,state, grav_coeff, use_pore_pressure, rate(1), rate(2))
    END SUBROUTINE eval_rheology_mui_explicit

    !> @brief Evaluate the semi-implicit mu(I) momentum rate.
    !> @details Select the Sauter diameter and volume-weighted solid density for multiple
    !> classes, or their single-class values. Regularize depth and effective
    !> normal stress at machine epsilon after optional pore-pressure reduction.
    !> Compute shear rate, inertial number and the rational mu(I) friction law;
    !> project the resulting stress using total speed. Return zero at rest.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_mui_semi_implicit(config, state, grav_coeff, use_pore_pressure, rate_x, rate_y)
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
    END SUBROUTINE eval_rheology_mui_semi_implicit

    !> @brief Evaluate the COMPLEX implicit mu(I) momentum rate.
    !> @details Return an identically zero contribution, including its imaginary part.
    !> The physical law is evaluated entirely in the semi-implicit kernel;
    !> this interface is intentionally retained.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] state Cell-local COMPLEX physical state carrying Newton perturbations.
    !> @param[out] rate_x Conservative x-momentum source per horizontal area [Pa].
    !> @param[out] rate_y Conservative y-momentum source per horizontal area [Pa].
    SUBROUTINE eval_rheology_mui_implicit(config, state, rate_x, rate_y)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_complex), INTENT(IN) :: state
        COMPLEX(wp), INTENT(OUT) :: rate_x, rate_y

        rate_x = CMPLX(0.0_wp,0.0_wp,wp)
        rate_y = CMPLX(0.0_wp,0.0_wp,wp)
    END SUBROUTINE eval_rheology_mui_implicit

    !> @brief Integrate mu(I) resistance with frozen non-velocity inputs.
    !> @details Freeze material properties, depth, effective stress and speed ratio.
    !> Express the inertial number as a linear function of horizontal speed and
    !> form the rational decay law. Integrate its reciprocal-rate primitive to
    !> recover the final speed without changing the velocity direction.
    !> A zero interval or initial rest leaves the supplied velocity unchanged.
    !> @param[in] config Read-only coefficients of the selected material layer.
    !> @param[in] dt Nonnegative source integration interval [s].
    !> @param[in] state Cell-local REAL physical state, read-only during evaluation.
    !> @param[in] speed_ratio Frozen ratio of total speed to horizontal speed.
    !> @param[in] grav_coeff Dimensionless bed-slope gravity multiplier G.
    !> @param[in] curvature_acceleration Frozen curvature-induced normal acceleration [m/s2].
    !> @param[in] use_pore_pressure Enable reduction of basal stress by excess pore pressure.
    !> @param[out] velocity_after Updated horizontal Cartesian velocity [m/s].
    SUBROUTINE eval_rheology_mui_analytic(config, dt, state, speed_ratio, grav_coeff, curvature_acceleration,          &
        use_pore_pressure, velocity_after)
        TYPE(rheology_config_type), INTENT(IN) :: config

        TYPE(physical_state_real), INTENT(IN) :: state
        REAL(wp), INTENT(IN) :: dt, speed_ratio, grav_coeff, curvature_acceleration
        LOGICAL, INTENT(IN) :: use_pore_pressure
        REAL(wp), INTENT(OUT) :: velocity_after(2)
        REAL(wp) :: velocity_before(2)
        REAL(wp) :: speed_before, speed_after, particle_diameter, particle_density
        REAL(wp) :: effective_depth, vertical_stress, normal_stress
        REAL(wp) :: inertial_slope, basal_factor, sqrt_gravity
        CHARACTER(LEN=8) :: diagnostic_env

        ASSOCIATE(h => state%h,                                                                                        &
                    rhom => state%rho_m,                                                                               &
                    red_grav => state%red_grav,                                                                        &
                    solid_fraction => state%alphas,                                                                    &
                    exc_pore_pres => state%exc_pore_pres)
        velocity_before = [state%u,state%v]
        velocity_after = velocity_before
        speed_before = SQRT(SUM(velocity_before**2))
        CALL validate_analytic_velocity_inputs(dt, h, speed_ratio, speed_before, 'mu(I)')
        IF (dt .EQ. 0.0_wp .OR. speed_before .EQ. 0.0_wp) RETURN

        IF (rhom .LE. 0.0_wp .OR. grav_coeff .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive density or gravity multiplier in mu(I) analytic solver')

        END IF

        IF (n_solid .GT. 1) THEN
            particle_diameter = sauter_diameter(solid_fraction)
            particle_density = average_density_solids(solid_fraction)

        ELSE
            particle_diameter = diam_s(1)
            particle_density = rho_s(1)

        END IF

        IF (particle_diameter .LE. 0.0_wp .OR. particle_density .LE. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Nonpositive particle property in mu(I) analytic solver')

        END IF

        IF (config%I_0 .LT. 0.0_wp) THEN
            CALL fatal_analytic_input_error('Negative I_0 in mu(I) analytic solver')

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
        diagnostic_env=''
        CALL GET_ENVIRONMENT_VARIABLE('IMEX_LIE_DIAGNOSTICS',diagnostic_env)
        IF (TRIM(diagnostic_env)=='1') THEN
            WRITE(error_unit,'(A,*(ES24.16,1X))') 'MUI_ANALYTIC_STATE h rho_m u v dt speed_ratio red_grav', &
                h,rhom,velocity_before,dt,speed_ratio,red_grav
            WRITE(error_unit,'(A,*(ES24.16,1X))') 'MUI_ANALYTIC_STRESS normal curvature speed', &
                normal_stress,curvature_acceleration,speed_before
            WRITE(error_unit,'(A,*(ES24.16,1X))') 'MUI_ANALYTIC_COEFFICIENTS=', &
                basal_factor*config%mu_s*config%I_0, basal_factor*config%mu_2*inertial_slope, &
                basal_factor*config%muI_inf*inertial_slope**2, config%I_0, inertial_slope
            FLUSH(error_unit)
        END IF
        CALL solve_exact_velocity_flow(EXACT_FLOW_MUI,                                                                 &
                    [basal_factor*config%mu_s*config%I_0, basal_factor*config%mu_2*inertial_slope,                     &
                    basal_factor*config%muI_inf*inertial_slope**2, config%I_0, inertial_slope],                        &
                    dt, speed_before, speed_after)
        velocity_after = (speed_after / speed_before) * velocity_before

        END ASSOCIATE
    END SUBROUTINE eval_rheology_mui_analytic

    ! Unsupported physical treatment, rejected by the source catalog.
    ! Valid zero component of the configured Newton treatment.
END MODULE rheology_mui_2d