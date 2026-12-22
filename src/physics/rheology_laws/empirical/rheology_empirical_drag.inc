!> @file rheology_empirical_drag.inc
!> @brief Depth-dependent empirical linear drag for both REAL and COMPLEX source kernels.
!> @details Included by REAL and COMPLEX empirical implicit rates. Evaluate the fixed
!> coefficient 1e-3*U/(1+10*h) with total speed U and depth h in metres.
!> Divide density times this coefficient by horizontal speed. Return zero at rest.
! Empirical drag compiled in REAL for explicit assembly and COMPLEX for Newton.
! Initialize the stationary-state contribution before normalizing velocity.
drag=0.0_wp


! At zero total speed there is no moving-flow resistance to evaluate.
IF (ABS(state%mod_vel_tot)==0.0_wp .OR. ABS(state%mod_vel_hor)==0.0_wp) RETURN

! Compute the density-specific resistance from the empirical depth and speed law.
resistance_per_density=1.0E-3_wp/(1.0_wp+10.0_wp*state%h)*state%mod_vel_tot
! Convert the coefficient to stress and oppose the horizontal velocity direction.
drag=-state%rho_m*resistance_per_density/state%mod_vel_hor
