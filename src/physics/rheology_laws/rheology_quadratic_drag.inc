!> @file rheology_quadratic_drag.inc
!> @brief Shared quadratic horizontal momentum drag.
!> @details Included by both arithmetic variants of the quadratic implicit resistance.
!> Use squared total speed for magnitude and horizontal speed for direction.
!> The dimensionless friction factor multiplies mixture density. Return zero
!> at rest; otherwise write x/y momentum rates [Pa].
! Single expression for the quadratic implicit contribution in both kinds.
! Initialize the stationary-state contribution before normalizing velocity.
rate_x=0.0_wp
rate_y=0.0_wp

! At zero total speed there is no moving-flow resistance to evaluate.
IF (ABS(state%mod_vel_tot)==0.0_wp) RETURN

! Use total speed squared for stress magnitude and horizontal speed for direction.
rate_x=-state%rho_m*(state%u/state%mod_vel_hor) &
    *config%friction_factor*state%mod_vel_tot_sq
rate_y=-state%rho_m*(state%v/state%mod_vel_hor) &
    *config%friction_factor*state%mod_vel_tot_sq
