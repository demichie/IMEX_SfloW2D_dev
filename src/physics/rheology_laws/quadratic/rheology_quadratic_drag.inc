!> @file rheology_quadratic_drag.inc
!> @brief Shared quadratic horizontal momentum drag.
!> @details Included by both arithmetic variants of the quadratic implicit resistance.
!> Use squared total speed for magnitude and horizontal speed for direction.
!> The dimensionless friction factor multiplies mixture density. Return zero
!> at rest; otherwise write a scalar resistance coefficient [Pa s/m].
! Single expression for the quadratic implicit contribution in both kinds.
! Initialize the stationary-state contribution before normalizing velocity.
drag=0.0_wp


! At zero total speed there is no moving-flow resistance to evaluate.
IF (ABS(state%mod_vel_tot)==0.0_wp .OR. ABS(state%mod_vel_hor)==0.0_wp) RETURN

! Use total speed squared for stress magnitude and horizontal speed for direction.
drag=-state%rho_m*config%friction_factor*state%mod_vel_tot_sq/state%mod_vel_hor
