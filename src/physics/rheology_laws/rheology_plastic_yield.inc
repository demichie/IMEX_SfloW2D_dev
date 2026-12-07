!> @file rheology_plastic_yield.inc
!> @brief Shared plastic yield-stress contribution to the momentum source.
!> @details Included by REAL and COMPLEX plastic implicit rates. Multiply the density-
!> specific strength tau by mixture density to obtain stress [Pa]. Project
!> opposite horizontal velocity using total speed. The zero-speed branch
!> avoids division; no independent REAL expression exists.
! Single expression for the plastic implicit contribution in both kinds.
! Initialize the stationary-state contribution before normalizing velocity.
rate_x=0.0_wp
rate_y=0.0_wp

! At zero total speed there is no moving-flow resistance to evaluate.
IF (ABS(state%mod_vel_tot)==0.0_wp) RETURN

! Multiply the density-specific strength by mixture density and project using total speed.
rate_x=-state%rho_m*config%tau*(state%u/state%mod_vel_tot)
rate_y=-state%rho_m*config%tau*(state%v/state%mod_vel_tot)
