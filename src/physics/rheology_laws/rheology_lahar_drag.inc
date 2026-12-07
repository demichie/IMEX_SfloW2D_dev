!> @file rheology_lahar_drag.inc
!> @brief Shared lahar viscous and turbulent momentum-resistance source.
!> @details Included by REAL and COMPLEX lahar implicit rates. Compute viscosity from
!> temperature and total solid volume fraction, then combine viscous and
!> Manning-like slopes. Real depth chooses the regularized branch (1e-10 m
!> in single precision, 1e-20 m otherwise). Multiply the slopes by rho_m*g*h
!> and project using horizontal speed. Preserve complex-step perturbations.
! Viscous and turbulent lahar drag, with frozen state, in either arithmetic kind.
rate_x=0.0_wp
rate_y=0.0_wp
! Select the established precision-dependent depth floor before evaluating inverse powers.
IF (wp==sp) THEN
    depth_threshold=1.0E-10_wp
ELSE
    depth_threshold=1.0E-20_wp
END IF

! Use the shared material viscosity law at local temperature and total solid volume fraction.
fluid_viscosity=eval_lahar_fluid_viscosity(config,state%T,SUM(state%alphas))
! Select the depth branch using its real part; preserve complex perturbations on the smooth branch.
IF (REAL(state%h,wp)>depth_threshold) THEN
    inverse_depth=1.0_wp/state%h
    viscous_slope=config%Kappa*fluid_viscosity*state%mod_vel*0.125_wp &
        *state%inv_rho_m*inv_grav*inverse_depth**2
    turbulent_slope=(config%n_td**2)*state%mod_vel**2*inverse_depth**four_thirds
ELSE
    viscous_slope=config%Kappa*fluid_viscosity*state%mod_vel &
        /(8.0_wp*state%rho_m*grav*depth_threshold**2)
    turbulent_slope=(config%n_td**2)*state%mod_vel**2*depth_threshold**neg_four_thirds
END IF

! Combine the viscous and turbulent slopes before projecting the basal resistance.
total_slope=viscous_slope+turbulent_slope
! At exact rest the horizontal resistance direction is undefined; return the initialized zero rates.
IF (ABS(state%mod_vel)==0.0_wp) RETURN
! Convert resistance slope to stress using physical mixture weight per area, then normalize by horizontal speed.
resistance_factor=grav*state%rho_m*state%h*total_slope/state%mod_vel_hor
rate_x=-state%u*resistance_factor
rate_y=-state%v*resistance_factor
