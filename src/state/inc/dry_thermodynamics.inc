!> @file dry_thermodynamics.inc
!> @brief Assign ambient mixture thermodynamics to a canonical dry physical state.
!> @details Included in REAL and COMPLEX physical-state builders and refresh routines after
!> dry mass or thickness has been selected. Set ambient temperature and density,
!> phase-appropriate heat capacities, zero volume fractions and zero reduced gravity.
!> These are reference properties for an empty cell, not a nonzero fluid inventory.
    state%T=T_ambient
    state%rho_m=rho_a_amb
    state%inv_rho_m=1.0_wp/rho_a_amb
    state%rho_c=rho_a_amb
    state%inv_rho_c=1.0_wp/rho_a_amb
    IF (liquid_flag .OR. lava_flag) THEN
        state%cp_m=sp_heat_l
        state%cp_c=sp_heat_l
    ELSE
        state%cp_m=sp_heat_a
        state%cp_c=sp_heat_a
    END IF
    state%alpha_s=0.0_wp
    state%alpha_g=0.0_wp
    state%g_prime=0.0_wp
