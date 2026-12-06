!> @file reduced_gravity.inc
!> @brief Compute reduced gravity relative to ambient air density.
!> @details Included by the REAL and COMPLEX reduced-gravity helpers. Multiply the signed
!> density contrast with ambient air by reciprocal mixture density and gravity.
!> Negative values are retained; the caller handles the physical buoyancy policy.
    red_grav=(rho_m-rho_a_amb)*inv_rho_m*grav
