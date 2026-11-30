!> @brief Keim logarithmic speed and exponential solid volume-fraction profiles.
MODULE keim_profiles
    USE parameters_2d, ONLY : wp
    USE table_quadrature, ONLY : column_grid
    USE table_moments, ONLY : require_close
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: keim_moments,keim_transition_depth

CONTAINS

    !> @brief Generate normalized moments for a prescribed terminal settling speed.
    !> @param[in] h Layer thickness [m].
    !> @param[in] speed Unweighted horizontal speed [m/s].
    !> @param[in] ks Basal roughness [m].
    !> @param[in] cf Quadratic basal friction coefficient.
    !> @param[in] kappa Von Karman constant.
    !> @param[in] beta Sediment-to-momentum diffusivity ratio.
    !> @param[in] ws Terminal settling speed [m/s].
    !> @param[in] panels Coarse quadrature panels per segment.
    !> @param[in] tol Scaled quadrature tolerance.
    !> @param[out] bulk Whole-volume moments.
    !> @param[out] ends Bottom/top speed and temperature factors.
    !> @param[out] solid Solid-normalized moments.
    !> @param[out] factors Bottom/top solid volume-fraction factors.
    SUBROUTINE keim_moments(h,speed,ks,cf,kappa,beta,ws,panels,tol,bulk,ends,solid,factors)
        REAL(wp), INTENT(IN) :: h,speed,ks,cf,kappa,beta,ws,tol
        INTEGER, INTENT(IN) :: panels
        REAL(wp), INTENT(OUT) :: bulk(4),ends(4),solid(4),factors(2)
        REAL(wp) :: a,d,lo,hi,norm,lambda,eps_s,v0(4),s0(4),g0(2)
        INTEGER :: i

        IF (MIN(h,speed,ks,cf,kappa,beta)<=0.0_wp .OR. ws<0.0_wp) ERROR STOP 'invalid Keim state'
        a=30.0_wp*h/ks
        d=1.0_wp

        ! Solve the depth-mean logarithmic profile constraint instead of evaluating Lambert W.
        IF (log_mean(a,d)>kappa/SQRT(cf)) THEN
            lo=0.0_wp
            hi=1.0_wp

            DO i=1,60
                d=0.5_wp*(lo+hi)

                IF (log_mean(a,d)<kappa/SQRT(cf)) THEN
                    lo=d
                ELSE
                    hi=d
                END IF
            END DO

            d=0.5_wp*(lo+hi)
        END IF

        norm=log_mean(a,d)
        ! Equation 18 uses u*=U*sqrt(Cf); only the thin-layer velocity shape is rescaled.
        eps_s=beta*kappa*speed*SQRT(cf)*(h*d/6.0_wp+ks/60.0_wp)
        lambda=ws*h/eps_s
        CALL evaluate(a,d,norm,lambda,panels,v0,s0,g0)
        CALL evaluate(a,d,norm,lambda,2*panels,bulk,solid,factors)
        ends=[0.0_wp,LOG(1.0_wp+a*d)/norm,1.0_wp,1.0_wp]

        DO i=1,4
            CALL require_close(bulk(i),v0(i),tol)
            CALL require_close(solid(i),s0(i),tol)
        END DO

        DO i=1,2
            CALL require_close(factors(i),g0(i),tol)
        END DO

    END SUBROUTINE keim_moments

    !> @brief Locate the full-depth/split-profile transition within a thickness interval.
    !> @param[in] h_lo Lower thickness [m].
    !> @param[in] h_hi Upper thickness [m].
    !> @param[in] ks Basal roughness [m].
    !> @param[in] cf Friction coefficient.
    !> @param[in] kappa Von Karman constant.
    !> @return Interior transition thickness, or zero if none.
    REAL(wp) FUNCTION keim_transition_depth(h_lo,h_hi,ks,cf,kappa)
        REAL(wp), INTENT(IN) :: h_lo,h_hi,ks,cf,kappa
        REAL(wp) :: lo,hi,mid,target
        INTEGER :: i

        IF (MIN(h_lo,ks,cf,kappa)<=0.0_wp .OR. h_hi<=h_lo) ERROR STOP 'invalid Keim transition domain'
        keim_transition_depth=0.0_wp
        target=kappa/SQRT(cf)
        IF (log_mean(30.0_wp*h_lo/ks,1.0_wp)>=target) RETURN
        IF (log_mean(30.0_wp*h_hi/ks,1.0_wp)<=target) RETURN
        lo=h_lo
        hi=h_hi

        DO i=1,60
            mid=0.5_wp*(lo+hi)

            IF (log_mean(30.0_wp*mid/ks,1.0_wp)<target) THEN
                lo=mid
            ELSE
                hi=mid
            END IF
        END DO

        keim_transition_depth=0.5_wp*(lo+hi)

    END FUNCTION keim_transition_depth

    !> @brief Depth mean of log(1+a*min(z,d)); series for small arguments.
    !> @param[in] a Relative roughness parameter 30*h/ks.
    !> @param[in] d Boundary-layer fraction.
    !> @return Unweighted logarithmic mean.
    REAL(wp) FUNCTION log_mean(a,d)
        REAL(wp), INTENT(IN) :: a,d
        INTEGER :: k
        REAL(wp) :: ad

        ad=a*d

        IF (ad<0.01_wp) THEN
            log_mean=0.0_wp

            DO k=1,12
                log_mean=log_mean+(-1.0_wp)**(k+1)*ad**k/REAL(k,wp)*(1.0_wp-d*REAL(k,wp)/REAL(k+1,wp))
            END DO
        ELSE
            log_mean=(1.0_wp+1.0_wp/a)*LOG(1.0_wp+ad)-d
        END IF

    END FUNCTION log_mean

    !> @brief Integrate a split logarithmic/exponential column.
    !> @param[in] a Relative roughness parameter.
    !> @param[in] d Boundary-layer fraction.
    !> @param[in] norm Velocity normalization.
    !> @param[in] lambda Dimensionless concentration decay.
    !> @param[in] panels Panels per quadrature segment.
    !> @param[out] bulk Whole-volume moments.
    !> @param[out] solid Solid-normalized moments.
    !> @param[out] factors Normalized bottom/top volume fractions.
    SUBROUTINE evaluate(a,d,norm,lambda,panels,bulk,solid,factors)
        REAL(wp), INTENT(IN) :: a,d,norm,lambda
        INTEGER, INTENT(IN) :: panels
        REAL(wp), INTENT(OUT) :: bulk(4),solid(4),factors(2)
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),g(:)
        REAL(wp) :: gnorm

        CALL column_grid(panels,d,z,w)
        f=LOG(1.0_wp+a*MIN(z,d))/norm
        g=EXP(-lambda*MIN(z,d))
        gnorm=SUM(w*g)
        IF (gnorm<=TINY(gnorm)) ERROR STOP 'unresolved Keim concentration boundary layer'
        CALL require_close(SUM(w*f),1.0_wp,1.0E-8_wp)
        g=g/gnorm
        bulk=[1.0_wp,SUM(w*f*f),1.0_wp,1.0_wp]
        solid=[SUM(w*g*f),SUM(w*g*f*f),1.0_wp,SUM(w*g*f)]
        factors=[1.0_wp,EXP(-lambda*d)]/gnorm

    END SUBROUTINE evaluate

END MODULE keim_profiles
