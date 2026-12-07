!> @file density_from_mass.inc
!> @brief Evaluate carrier and mixture specific volumes from mass fractions and temperature.
!> @details Included by density-only and full thermodynamic evaluations in REAL and COMPLEX.
!> Determine the residual carrier fraction from closed solid mass fractions.
!> Use the carrier's mass-weighted gas constant at fixed reference pressure or
!> the configured liquid specific volume. At vanishing carrier fraction use
!> the ambient gas constant as a defined fallback. The bulk specific volume is
!> the sum of constituent mass fractions times their specific volumes.
    x_c = 1.0_wp - SUM(x_s)
    IF (gas_flag) THEN
        IF (REAL(x_c,wp)>EPSILON(1.0_wp)) THEN
            gas_const_c=((x_c-SUM(x_g))*sp_gas_const_a+SUM(x_g*sp_gas_const_g))/x_c
        ELSE
            gas_const_c=sp_gas_const_a
        END IF
        inv_rho_c=evaluate_gas_specific_volume(T,gas_const_c)
    ELSE
        inv_rho_c=inv_rho_l
    END IF
    inv_rho_m=SUM(x_s*inv_rho_s)+x_c*inv_rho_c
    rho_m=1.0_wp/inv_rho_m
