!> @file mixture_heat_capacity.inc
!> @brief Compute mass-weighted mixture and carrier heat capacities.
!> @details Included by both mixture and heat-capacity-only evaluators in REAL and COMPLEX.
!> For closed fractions, set carrier fraction to one minus the total solid fraction.
!> Sum each constituent mass fraction times its specific heat. Gas carrier heat
!> capacity is its extensive contribution divided by carrier mass fraction, with
!> ambient air as the limiting fallback; liquid uses the configured constant.
    x_c = 1.0_wp - SUM(x_s)

    IF ( gas_flag ) THEN
        carrier_sp_heat_mass = (x_c - SUM(x_g)) * sp_heat_a + SUM(x_g * sp_heat_g)
        IF (REAL(x_c,wp) > EPSILON(1.0_wp)) THEN
            cp_c = carrier_sp_heat_mass / x_c
        ELSE
            cp_c = sp_heat_a
        END IF
    ELSE
        carrier_sp_heat_mass = x_c * sp_heat_l
        cp_c = sp_heat_l
    END IF

    cp_m = SUM(x_s * sp_heat_s) + carrier_sp_heat_mass
