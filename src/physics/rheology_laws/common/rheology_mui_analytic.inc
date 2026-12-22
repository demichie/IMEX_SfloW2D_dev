!> @file rheology_mui_analytic.inc
!> @brief Frozen granular coefficients for the two exact mu(I) speed maps.
!> @details Preserve the input speed at rest or over a zero interval. Otherwise
!> form the three numerator and two denominator coefficients of the rational
!> decay law. The hybrid solver appends its own turbulent coefficient.

!> Sauter mean particle diameter [m].
REAL(wp) :: d32

!> Mean density of the solid phase [kg/m3].
REAL(wp) :: rho_s_mean

!> Layer depth bounded away from zero [m].
REAL(wp) :: h_eff

!> Effective vertical stress at the incoming state [Pa].
REAL(wp) :: sigma_v_eff_before

!> Effective bed-normal stress at the incoming state [Pa].
REAL(wp) :: sigma_n_eff_before

!> Inertial number per unit horizontal speed [s/m].
REAL(wp) :: inertial_number_per_speed

!> Horizontal deceleration per unit friction coefficient [m/s2].
REAL(wp) :: basal_acceleration_scale

!> Square root of the bed gravity coefficient [-].
REAL(wp) :: sqrt_bed_metric
mod_vel_hor_after=mod_vel_hor_before
ASSOCIATE(h => state%h,                                                                                                &
            rho_m => state%rho_m,                                                                                      &
            g_prime => state%g_prime,                                                                                  &
            alpha_s => state%alpha_s,                                                                                  &
            p_excess => state%p_excess)
    ! Validate the duration and frozen state before evaluating inverse-depth and speed factors.
    CALL validate_analytic_velocity_inputs(dt, h, speed_ratio, mod_vel_hor_before, law_name)
    ! Zero duration or initial rest leaves the initialized velocity unchanged.
    IF (dt .EQ. 0.0_wp .OR. mod_vel_hor_before .EQ. 0.0_wp) RETURN
    ! Positive density and bed metric are required by the stress and acceleration scales.
    IF (rho_m .LE. 0.0_wp .OR. grav_coeff .LE. 0.0_wp) THEN
        CALL fatal_analytic_input_error(                                                                               &
            'Nonpositive density or gravity multiplier in '//law_name//' analytic solver')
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
        CALL fatal_analytic_input_error('Nonpositive particle property in '//law_name//' analytic solver')
    END IF
    ! Reject a negative transition inertial number before forming the rational law.
    IF (config%I_0 .LT. 0.0_wp) THEN
        CALL fatal_analytic_input_error('Negative I_0 in '//law_name//' analytic solver')
    END IF
    ! Use the same numerical depth floor as the instantaneous granular source.
    h_eff = MAX(h, EPSILON(1.0_wp))
    ! Freeze the gravity-plus-curvature vertical loading throughout the substep.
    sigma_v_eff_before = rho_m *                                                                                       &
                (g_prime + curvature_acceleration) * h_eff
    ! Apply the selected layer's excess pore-pressure correction before the nonnegative stress clamp.
    IF (use_pore_pressure) sigma_v_eff_before = sigma_v_eff_before -                                                   &
                p_excess
    sigma_v_eff_before = MAX(sigma_v_eff_before, 0.0_wp)
    ! Retain the numerical normal-stress floor to define the inertial velocity.
    sigma_n_eff_before = MAX(EPSILON(1.0_wp),                                                                          &
                sigma_v_eff_before * SQRT(grav_coeff))
    sqrt_bed_metric = SQRT(grav_coeff)
    ! With all non-velocity quantities frozen, the inertial number is proportional to horizontal speed.
    inertial_number_per_speed = 2.5_wp * d32 * speed_ratio /                                                           &
                (h_eff * sqrt_bed_metric *                                                                             &
                SQRT(sigma_n_eff_before/rho_s_mean))
    ! Divide effective normal stress by physical mixture mass and the frozen total-to-horizontal speed ratio.
    basal_acceleration_scale = sigma_n_eff_before / (rho_m*h*speed_ratio)
    granular = [basal_acceleration_scale*config%mu_s*config%I_0,                                                       &
                basal_acceleration_scale*config%mu_2*inertial_number_per_speed,                                        &
                basal_acceleration_scale*config%muI_inf*inertial_number_per_speed**2,                                  &
                config%I_0, inertial_number_per_speed]
END ASSOCIATE
