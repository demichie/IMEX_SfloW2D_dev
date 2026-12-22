!> @file rheology_voellmy_turbulent.inc
!> @brief Shared turbulent Voellmy momentum resistance with optional stochastic xi.
!> @details Included by both Voellmy and mu(I)-Voellmy REAL/COMPLEX implicit rates.
!> Read the local state, configured xi and frozen stochastic increment; clamp
!> perturbed xi to [1,1e5]. Form -rho_m*gprime*U/xi using total
!> speed U. The zero-speed branch returns zero before normalization.
! The same turbulence law is evaluated in REAL for explicit rates and
! in COMPLEX for Newton. Branch only on a zero velocity norm.
drag=0.0_wp

! A stationary state has no defined total-speed direction.
IF (ABS(state%mod_vel_tot)==0.0_wp) RETURN

! Bound only the stochastic coefficient; the unperturbed input is validated separately.
IF (use_stochastic_xi) THEN
    xi_eff=xi_parameter+stochastic_value
    IF (xi_eff<1.0_wp) xi_eff=1.0_wp
    IF (xi_eff>1.0E5_wp) xi_eff=1.0E5_wp
ELSE
    xi_eff=xi_parameter
END IF

! Cancel one speed factor before evaluation to avoid squaring and
! dividing by the same small speed in both REAL and COMPLEX arithmetic.
drag=-state%rho_m*state%g_prime/xi_eff*state%mod_vel_tot
