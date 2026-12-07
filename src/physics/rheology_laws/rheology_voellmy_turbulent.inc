!> @file rheology_voellmy_turbulent.inc
!> @brief Shared turbulent Voellmy momentum resistance with optional stochastic xi.
!> @details Included by both Voellmy and mu(I)-Voellmy REAL/COMPLEX implicit rates.
!> Read the local state, configured xi and frozen stochastic increment; clamp
!> perturbed xi to [1,1e5]. Form rho_m*gprime*U**2/xi and project using total
!> speed U. The zero-speed branch returns zero before normalization.
! The same turbulence law is evaluated in REAL for explicit rates and
! in COMPLEX for Newton. Branch only on a zero velocity norm.
rate_x=0.0_wp
rate_y=0.0_wp
! A stationary state has no defined total-speed direction; return initialized zero rates.
IF (ABS(state%mod_vel)==0.0_wp) RETURN

! Bound only the stochastic coefficient; the unperturbed input is validated separately.
IF (use_stochastic_xi) THEN
    xi_effective=xi_parameter+stochastic_value
    IF (xi_effective<1.0_wp) xi_effective=1.0_wp
    IF (xi_effective>1.0E5_wp) xi_effective=1.0E5_wp
ELSE
    xi_effective=xi_parameter
END IF

! Form the reduced-gravity turbulent stress from total speed squared.
turbulent_stress=state%rho_m*state%red_grav/xi_effective*state%mod_vel2
! Project against horizontal motion using total speed, not horizontal speed.
rate_x=-turbulent_stress*(state%u/state%mod_vel)
rate_y=-turbulent_stress*(state%v/state%mod_vel)
