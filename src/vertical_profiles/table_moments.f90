!> @brief Common moment assembly for constituents with vertically constant material density.
!> @details Normalized volume moments equal normalized partial-mass moments in this case.
MODULE table_moments
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: assemble_moments,require_close,mean_volume_fractions,boundary_volume_fractions

CONTAINS

    !> @brief Assemble conservative and advective quantities from nonredundant volume moments.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Unweighted horizontal speed [m/s].
    !> @param[in] temperature Unweighted temperature [K].
    !> @param[in] x Integrated mass fractions; last constituent is the residual carrier.
    !> @param[in] rho Material densities [kg/m3], constant with height.
    !> @param[in] cp Constituent specific heats [J/(kg K)].
    !> @param[in] bulk Volume averages of f, f^2, T/Tmean, f*T/Tmean.
    !> @param[in] solid Normalized moments in the same order, columns for non-residual constituents.
    !> @param[out] q Total mass, momentum magnitude, thermal content and constituent masses.
    !> @param[out] flux Corresponding advective fluxes along the velocity direction.
    SUBROUTINE assemble_moments(h,speed,temperature,x,rho,cp,bulk,solid,q,flux)
        REAL(wp), INTENT(IN) :: h,speed,temperature,x(:),rho(:),cp(:),bulk(4),solid(:,:)
        REAL(wp), INTENT(OUT) :: q(:),flux(:)
        REAL(wp) :: rho_m,alpha(SIZE(x)),v(4,SIZE(x)),m(4,SIZE(x))
        INTEGER :: n,i

        n=SIZE(x)
        IF (n<1 .OR. SIZE(rho)/=n .OR. SIZE(cp)/=n) ERROR STOP 'invalid material dimensions'
        IF (SIZE(solid,1)/=4 .OR. SIZE(solid,2)/=n-1) ERROR STOP 'invalid moment dimensions'
        IF (SIZE(q)/=n+3 .OR. SIZE(flux)/=n+3) ERROR STOP 'invalid conservative dimensions'
        IF (h<=0.0_wp .OR. speed<0.0_wp .OR. temperature<=0.0_wp) ERROR STOP 'invalid wet state'
        IF (ANY(x<0.0_wp) .OR. ANY(rho<=0.0_wp) .OR. ANY(cp<=0.0_wp)) ERROR STOP 'invalid composition'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        v(:,n)=bulk

        DO i=1,n-1
            v(:,i)=alpha(i)*solid(:,i)
            v(:,n)=v(:,n)-v(:,i)
        END DO

        ! Residual volume closure avoids subtractive normalization of vanishing carrier mass.
        IF (ANY(v<-1.0E-12_wp)) ERROR STOP 'inconsistent residual volume moments'

        IF (x(n)==0.0_wp) THEN
            IF (MAXVAL(ABS(v(:,n)))>1.0E-12_wp) ERROR STOP 'nonzero moments for absent residual carrier'
            v(:,n)=0.0_wp
        END IF

        DO i=1,n
            m(:,i)=rho(i)*v(:,i)
        END DO

        q(1)=h*rho_m
        q(2)=h*speed*SUM(m(1,:))
        q(3)=h*temperature*SUM(cp*m(3,:))
        q(4:)=q(1)*x
        flux(1)=q(2)
        flux(2)=h*speed**2*SUM(m(2,:))
        flux(3)=h*speed*temperature*SUM(cp*m(4,:))
        flux(4:)=h*speed*m(1,:)

    END SUBROUTINE assemble_moments

    !> @brief Recover bulk density and mean volume fractions for constant material densities.
    !> @param[in] x Integrated mass fractions of all constituents.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[out] rho_m Bulk mixture density [kg/m3].
    !> @param[out] alpha Unweighted mean volume fractions.
    SUBROUTINE mean_volume_fractions(x,rho,rho_m,alpha)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
        REAL(wp), INTENT(IN) :: x(:),rho(:)
        REAL(wp), INTENT(OUT) :: rho_m,alpha(:)

        IF (SIZE(x)<1 .OR. SIZE(rho)/=SIZE(x) .OR. SIZE(alpha)/=SIZE(x)) ERROR STOP 'invalid composition dimensions'
        IF (ANY(.NOT.ieee_is_finite(x)) .OR. ANY(.NOT.ieee_is_finite(rho))) ERROR STOP 'nonfinite composition'
        IF (ANY(x<0.0_wp) .OR. ANY(rho<=0.0_wp)) ERROR STOP 'invalid material composition'
        IF (ABS(SUM(x)-1.0_wp)>1.0E-12_wp) ERROR STOP 'mass fractions do not close'
        rho_m=1.0_wp/SUM(x/rho)
        alpha=rho_m*x/rho

    END SUBROUTINE mean_volume_fractions

    !> @brief Recover local volume fractions at a vertical layer boundary.
    !> @param[in] x Integrated mass fractions; last constituent is the residual carrier.
    !> @param[in] rho Material densities [kg/m3].
    !> @param[in] factors Local-to-mean volume-fraction ratios of non-residual constituents.
    !> @param[out] alpha Local constituent volume fractions, closed to unity.
    SUBROUTINE boundary_volume_fractions(x,rho,factors,alpha)
        REAL(wp), INTENT(IN) :: x(:),rho(:),factors(:)
        REAL(wp), INTENT(OUT) :: alpha(:)
        REAL(wp) :: rho_m
        INTEGER :: n

        n=SIZE(x)
        IF (SIZE(factors)/=n-1 .OR. ANY(factors<0.0_wp)) ERROR STOP 'invalid boundary factors'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        alpha(:n-1)=alpha(:n-1)*factors
        alpha(n)=1.0_wp-SUM(alpha(:n-1))
        IF (alpha(n)<-1.0E-12_wp) ERROR STOP 'inadmissible boundary composition'
        IF (x(n)==0.0_wp .AND. ABS(alpha(n))>1.0E-12_wp) ERROR STOP 'absent carrier at boundary'

    END SUBROUTINE boundary_volume_fractions

    !> @brief Check a scaled scalar reference error, rejecting nonfinite results.
    !> @param[in] actual Calculated value.
    !> @param[in] expected Independent reference value.
    !> @param[in] tol Relative/absolute tolerance using a unit lower scale.
    SUBROUTINE require_close(actual,expected,tol)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
        REAL(wp), INTENT(IN) :: actual,expected,tol

        IF (.NOT.ieee_is_finite(actual) .OR. .NOT.ieee_is_finite(expected)) ERROR STOP 'nonfinite moment'
        IF (ABS(actual-expected)>tol*MAX(1.0_wp,ABS(expected))) THEN
            WRITE(*,*) 'moment comparison:',actual,expected,tol
            ERROR STOP 'moment accuracy check failed'
        END IF

    END SUBROUTINE require_close

END MODULE table_moments
