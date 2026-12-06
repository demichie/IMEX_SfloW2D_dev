!> @file boundary_volume_fractions.inc
!> @brief Recover local boundary volume fractions and close the residual carrier fraction.
!> @details Included by both endpoint-composition routines. Apply normalized solid
!> boundary factors to mean volume fractions and close residual carrier
!> volume. For multiple gases retain their mean relative volume shares.
!> Reject inadmissible or undefined absent-carrier compositions.
        n=SIZE(x)
        ns=SIZE(factors)
        IF (ns>=n .OR. ANY(REAL(factors,wp)<0.0_wp)) ERROR STOP 'invalid boundary factors'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        alpha(:ns)=alpha(:ns)*factors
        residual=1.0_wp-SUM(alpha(:ns))
        IF (REAL(residual,wp)<-1.0E-12_wp) ERROR STOP 'inadmissible boundary composition'
        IF (REAL(SUM(x(ns+1:)),wp)==0.0_wp .AND. ABS(REAL(residual,wp))>1.0E-12_wp)                                    &
            ERROR STOP 'absent carrier at boundary'

        IF (ns==n-1) THEN
            alpha(n)=residual
        ELSE
            ac=SUM(alpha(ns+1:))

            IF (REAL(ac,wp)>0.0_wp) THEN
                alpha(ns+1:)=alpha(ns+1:)/ac*residual
            ELSE
                IF (ANY(x(ns+1:)/=0.0_wp)) ERROR STOP 'undefined absent carrier mixture derivative'
                alpha(ns+1:)=0.0_wp
            END IF
        END IF
