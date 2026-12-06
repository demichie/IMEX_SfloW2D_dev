!> @file mean_volume_fractions.inc
!> @brief Recover bulk density and mean volume fractions from integrated mass fractions.
!> @details Included by both volume-fraction recovery routines. Validate finite
!> closed mass fractions and positive material densities. Compute mixture
!> density from reciprocal density weighting, then alpha_i=rho_m*x_i/rho_i.
!> Use real parts for physical checks without discarding perturbations.
        IF (SIZE(x)<1 .OR. SIZE(rho)/=SIZE(x) .OR. SIZE(alpha)/=SIZE(x)) ERROR STOP 'invalid composition dimensions'
        IF (ANY(.NOT.profile_is_finite(x)) .OR. ANY(.NOT.profile_is_finite(rho))) ERROR STOP 'nonfinite composition'
        IF (ANY(REAL(x,wp)<0.0_wp) .OR. ANY(REAL(rho,wp)<=0.0_wp)) ERROR STOP 'invalid material composition'
        IF (ABS(REAL(SUM(x),wp)-1.0_wp)>1.0E-12_wp) ERROR STOP 'mass fractions do not close'
        rho_m=1.0_wp/SUM(x/rho)
        alpha=rho_m*x/rho
