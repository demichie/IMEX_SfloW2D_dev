!> @file boundary_volume_fractions.inc
!> @brief Recover local boundary volume fractions and close the residual carrier fraction.
!> @details Shared REAL/COMPLEX kernel; check physical admissibility on the real part.
        n=SIZE(x)
        IF (SIZE(factors)/=n-1 .OR. ANY(REAL(factors,wp)<0.0_wp)) ERROR STOP 'invalid boundary factors'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        alpha(:n-1)=alpha(:n-1)*factors
        alpha(n)=1.0_wp-SUM(alpha(:n-1))
        IF (REAL(alpha(n),wp)<-1.0E-12_wp) ERROR STOP 'inadmissible boundary composition'
        IF (REAL(x(n),wp)==0.0_wp .AND. ABS(REAL(alpha(n),wp))>1.0E-12_wp) ERROR STOP 'absent carrier at boundary'
