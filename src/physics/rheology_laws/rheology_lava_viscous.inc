!> @file rheology_lava_viscous.inc
!> @brief Shared temperature-dependent lava viscous momentum resistance.
!> @details Included by REAL and COMPLEX lava implicit rates. The real depth selects
!> the inverse-depth branch at 1e-10 m; temperature enters the exponential
!> kinematic viscosity factor. Linear drag is evaluated even at rest so the
!> velocity derivative is retained.
! The frozen-temperature viscous contribution is shared between precisions.
IF (REAL(state%h,wp)>h_threshold) THEN
    gamma=3.0_wp*config%nu_ref/state%h*EXP(-config%visc_par*(state%T-config%T_ref))
ELSE
    gamma=3.0_wp*config%nu_ref/h_threshold*EXP(-config%visc_par*(state%T-config%T_ref))
END IF
! The viscous rate is linear in velocity, including at exact rest.
! A speed-squared test can underflow or suppress complex-step derivatives.
rate_x=-state%rho_m*gamma*state%u
rate_y=-state%rho_m*gamma*state%v
