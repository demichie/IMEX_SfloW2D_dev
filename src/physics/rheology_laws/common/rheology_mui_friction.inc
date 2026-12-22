!> @file rheology_mui_friction.inc
!> @brief Frozen granular resistance for mu(I) and mu(I)-Voellmy.
!> @details Compute the signed coefficient multiplying horizontal velocity.
!> The caller supplies config, state, grav_coeff and use_pore_pressure.
!> Only the hybrid model adds an implicit turbulent contribution.

!> Sauter mean particle diameter [m].
REAL(wp) :: d32

!> Mean density of the solid phase [kg/m3].
REAL(wp) :: rho_s_mean

!> Layer depth bounded away from zero [m].
REAL(wp) :: h_eff

!> Effective vertical stress at the incoming state [Pa].
REAL(wp) :: sigma_v_eff

!> Effective bed-normal stress at the incoming state [Pa].
REAL(wp) :: sigma_n_eff

!> Shear rate inferred from total speed and layer depth [1/s].
REAL(wp) :: shear_rate

!> Inertial number [-].
REAL(wp) :: I_num

!> Granular friction coefficient [-].
REAL(wp) :: mu

!> Granular shear stress [Pa].
REAL(wp) :: tau_fric
ASSOCIATE(h => state%h,                                                                                                &
            rho_m => state%rho_m,                                                                                      &
            g_prime => state%g_prime,                                                                                  &
            alpha_s => state%alpha_s,                                                                                  &
            p_excess => state%p_excess)
    drag=0.0_wp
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
    sigma_v_eff = rho_m *                                                                                              &
                ( g_prime + state%a_curv ) * h_eff
    ! Subtract excess pore pressure from vertical loading only when enabled for the layer.
    IF ( use_pore_pressure ) THEN
        sigma_v_eff = sigma_v_eff -                                                                                    &
                    p_excess
    END IF
    ! Exclude tensile vertical loading before projecting it onto the bed normal.
    sigma_v_eff = MAX(sigma_v_eff, 0.0_wp)
    sigma_n_eff = MAX(0.0_wp, sigma_v_eff *                                                                            &
                SQRT(grav_coeff))
    ! The positive numerical stress floor prevents division by zero in the inertial number.
    ! It is not a prescribed physical confinement pressure.
    IF ( sigma_n_eff .LT. EPSILON(1.0_wp) ) THEN
        sigma_n_eff = EPSILON(1.0_wp)
    END IF
    ! Estimate shear using the Bagnold-profile factor 5/2 and the bed geometry.
    shear_rate = 5.0_wp/2.0_wp * state%mod_vel_tot /                                                                   &
                (h_eff * SQRT(grav_coeff))
    ! Compare grain-scale shear velocity with the inertial velocity from effective stress and solid density.
    I_num = d32 * shear_rate /                                                                                         &
                SQRT(sigma_n_eff / rho_s_mean)
    ! Evaluate the rational friction law, including its high-inertial-number growth term.
    mu = (config%mu_s * config%I_0 + config%mu_2 * I_num +                                                             &
                config%muI_inf * I_num**2) / (config%I_0 + I_num)
    ! Convert friction to stress and oppose horizontal motion using total speed.
    tau_fric = mu * sigma_n_eff
    drag=-tau_fric
END ASSOCIATE
IF (ABS(state%mod_vel_tot)>0.0_wp) THEN
    drag=drag/state%mod_vel_tot
ELSE
    drag=0.0_wp
END IF
