!> @file mean_volume_fractions.inc
!> @brief Recover bulk density and mean volume fractions from integrated mass fractions.
!> @details Shared REAL/COMPLEX kernel for vertically constant constituent material densities.
        IF (SIZE(x)<1 .OR. SIZE(rho)/=SIZE(x) .OR. SIZE(alpha)/=SIZE(x)) ERROR STOP 'invalid composition dimensions'
        IF (ANY(.NOT.profile_is_finite(x)) .OR. ANY(.NOT.profile_is_finite(rho))) ERROR STOP 'nonfinite composition'
        IF (ANY(REAL(x,wp)<0.0_wp) .OR. ANY(REAL(rho,wp)<=0.0_wp)) ERROR STOP 'invalid material composition'
        IF (ABS(REAL(SUM(x),wp)-1.0_wp)>1.0E-12_wp) ERROR STOP 'mass fractions do not close'
        rho_m=1.0_wp/SUM(x/rho)
        alpha=rho_m*x/rho
