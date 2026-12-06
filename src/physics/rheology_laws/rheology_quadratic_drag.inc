!> @file rheology_quadratic_drag.inc
!> @brief Shared quadratic horizontal momentum drag.
!> @details Included by both arithmetic variants of the quadratic implicit resistance.
!> Use squared total speed for magnitude and horizontal speed for direction.
!> The dimensionless friction factor multiplies mixture density. Return zero
!> at rest; otherwise write x/y momentum rates [Pa].
! Single expression for the quadratic implicit contribution in both kinds.
rate_x=0.0_wp
rate_y=0.0_wp
IF (ABS(state%mod_vel)==0.0_wp) RETURN
rate_x=-state%rho_m*(state%u/state%mod_vel_hor) &
    *config%friction_factor*state%mod_vel2
rate_y=-state%rho_m*(state%v/state%mod_vel_hor) &
    *config%friction_factor*state%mod_vel2
