!> @file keim_profiles.f90
!> @brief Keim logarithmic velocity and exponential solid-volume profiles.
!> @details Computes unit-mean logarithmic velocity and exponentially stratified
!> solid-volume profiles, each capped at the logarithmic layer depth.
!> Diffusivity uses the corrected mean-density stress-gradient closure.
!> Evaluates normalized isothermal moments by composite quadrature and
!> constructs conservative basal-factor envelopes for offline cells.

!> @brief Keim logarithmic speed and exponential solid volume-fraction profiles.
!> @details Computes unit-mean logarithmic velocity and exponentially stratified
!> solid-volume profiles, each capped at the logarithmic layer depth.
!> Diffusivity uses the corrected mean-density stress-gradient closure.
!> Evaluates normalized isothermal moments by composite quadrature and
!> constructs conservative basal-factor envelopes for offline cells.
MODULE keim_profiles
    USE parameters_2d, ONLY : wp
    USE table_quadrature, ONLY : column_grid
    USE table_moments, ONLY : require_close
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: keim_moments,keim_transition_depth,keim_basal_upper_bound

CONTAINS

    !> @brief Generate normalized moments for a prescribed settling-to-flow speed ratio.
    !> @details Require positive physical scales and nonnegative settling ratio. Form
    !> a=30*h/ks and solve the logarithmic layer fraction d with target
    !> kappa/sqrt(cf). Normalize the velocity by its analytic depth mean and
    !> use eps/U=beta*cf*norm*(h*d/6+ks/60) to define lambda=ratio*h/(eps/U).
    !> Evaluate with panels and twice as many panels; check all moments and
    !> endpoint factors, including relative checks of small solid velocity
    !> moments. Optionally return third velocity moments.
    !> @param[in] h Layer thickness [m].
    !> @param[in] ratio Terminal settling speed divided by positive mean horizontal speed.
    !> @param[in] ks Basal roughness [m].
    !> @param[in] cf Quadratic basal friction coefficient.
    !> @param[in] kappa Von Karman constant.
    !> @param[in] beta Sediment-to-momentum diffusivity ratio.
    !> @param[in] panels Coarse quadrature panels per segment.
    !> @param[in] tol Scaled quadrature tolerance.
    !> @param[out] bulk Whole-volume moments.
    !> @param[out] ends Bottom/top speed and temperature factors.
    !> @param[out] solid Solid-normalized moments.
    !> @param[out] factors Bottom/top solid volume-fraction factors.
    !> @param[out] bulk_third Optional normalized third velocity moment.
    !> @param[out] solid_third Optional concentration-weighted third velocity moment.
    SUBROUTINE keim_moments(h,ratio,ks,cf,kappa,beta,panels,tol,bulk,ends,solid,factors,bulk_third,solid_third)

        !> Layer thickness [m].
        REAL(wp), INTENT(IN) :: h

        !> Terminal settling speed divided by positive mean horizontal speed.
        REAL(wp), INTENT(IN) :: ratio

        !> Basal roughness [m].
        REAL(wp), INTENT(IN) :: ks

        !> Quadratic basal friction coefficient.
        REAL(wp), INTENT(IN) :: cf

        !> Von Karman constant.
        REAL(wp), INTENT(IN) :: kappa

        !> Sediment-to-momentum diffusivity ratio.
        REAL(wp), INTENT(IN) :: beta

        !> Scaled quadrature tolerance.
        REAL(wp), INTENT(IN) :: tol

        !> Coarse quadrature panels per segment.
        INTEGER, INTENT(IN) :: panels

        !> Whole-volume moments.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Bottom/top speed and temperature factors.
        REAL(wp), INTENT(OUT) :: ends(4)

        !> Solid-normalized moments.
        REAL(wp), INTENT(OUT) :: solid(4)

        !> Bottom/top solid volume-fraction factors.
        REAL(wp), INTENT(OUT) :: factors(2)

        !> Optional normalized third velocity moment.
        REAL(wp), INTENT(OUT), OPTIONAL :: bulk_third

        !> Optional concentration-weighted third velocity moment.
        REAL(wp), INTENT(OUT), OPTIONAL :: solid_third
        REAL(wp) :: a,d,norm,lambda,eps_per_speed,v0(4),s0(4),g0(2),b3,s3,b3_coarse,s3_coarse
        INTEGER :: i

        IF (MIN(h,ks,cf,kappa,beta)<=0.0_wp .OR. ratio<0.0_wp) ERROR STOP 'invalid Keim state'
        a=30.0_wp*h/ks
        d=keim_layer_fraction(a,kappa/SQRT(cf))
        norm=log_mean(a,d)
        ! Recover diffusivity from the prescribed stress and actual normalized velocity gradient.
        ! The published expression is recovered on the split branch.
        eps_per_speed=beta*cf*norm*(h*d/6.0_wp+ks/60.0_wp)
        lambda=ratio*h/eps_per_speed
        CALL evaluate(a,d,norm,lambda,panels,v0,s0,g0,b3_coarse,s3_coarse)
        CALL evaluate(a,d,norm,lambda,2*panels,bulk,solid,factors,b3,s3)
        ends=[0.0_wp,log_one_plus(a*d)/norm,1.0_wp,1.0_wp]

        DO i=1,4
            CALL require_close(bulk(i),v0(i),tol)
            CALL require_close(solid(i),s0(i),tol)
        END DO

        DO i=1,2
            CALL require_close(factors(i),g0(i),tol)
            IF (MIN(solid(i),s0(i))<=0.0_wp) ERROR STOP 'unresolved Keim velocity moment'
            IF (ABS(solid(i)-s0(i))>tol*ABS(solid(i))) ERROR STOP 'unconverged Keim solid moment'
        END DO

        IF (PRESENT(bulk_third)) THEN
            CALL require_close(b3,b3_coarse,tol)
            bulk_third=b3
        END IF

        IF (PRESENT(solid_third)) THEN
            IF (MIN(s3,s3_coarse)<=0.0_wp) ERROR STOP 'unresolved Keim third solid moment'
            IF (ABS(s3-s3_coarse)>tol*ABS(s3)) ERROR STOP 'unconverged Keim third solid moment'
            solid_third=s3
        END IF

    END SUBROUTINE keim_moments

    !> @brief Solve the logarithmic depth-mean constraint for the layer fraction.
    !> @details Use the full-depth logarithmic branch if its mean does not exceed
    !> the target. Otherwise bisect d in [0,1] for 60 iterations to
    !> satisfy the specified mean. The profile is constant above d.
    !> @param[in] a Relative roughness 30*h/ks.
    !> @param[in] target Kappa divided by sqrt(Cf).
    !> @return Fraction of the column occupied by the logarithmic layer.
    REAL(wp) FUNCTION keim_layer_fraction(a,target) RESULT(d)

        !> Relative roughness 30*h/ks.
        REAL(wp), INTENT(IN) :: a

        !> Kappa divided by sqrt(Cf).
        REAL(wp), INTENT(IN) :: target
        REAL(wp) :: lo,hi
        INTEGER :: i

        d=1.0_wp

        IF (log_mean(a,d)>target) THEN
            lo=0.0_wp
            hi=1.0_wp

            ! Locate the log-layer thickness that matches the target mean.
            DO i=1,60
                d=0.5_wp*(lo+hi)

                IF (log_mean(a,d)<target) THEN
                    lo=d
                ELSE
                    hi=d
                END IF
            END DO

            d=0.5_wp*(lo+hi)
        END IF

    END FUNCTION keim_layer_fraction

    !> @brief Analytic mean of exp(-lambda*min(z,d)) on the normalized column.
    !> @details Integrate the exponential on [0,d] and the constant plateau on [d,1].
    !> For lambda*d<0.01 use an eight-term correction series for the ramp
    !> integral, avoiding subtraction of nearly equal exponentials.
    !> @param[in] lambda Nonnegative dimensionless concentration decay.
    !> @param[in] d Boundary-layer fraction.
    !> @return Positive normalization integral.
    REAL(wp) FUNCTION concentration_mean(lambda,d) RESULT(norm)

        !> Nonnegative dimensionless concentration decay.
        REAL(wp), INTENT(IN) :: lambda

        !> Boundary-layer fraction.
        REAL(wp), INTENT(IN) :: d
        REAL(wp) :: x,e,term,series
        INTEGER :: k

        x=lambda*d
        e=EXP(-x)

        IF (x<0.01_wp) THEN
            term=1.0_wp
            series=term

            DO k=1,8
                term=-term*x/REAL(k+1,wp)
                series=series+term
            END DO

            norm=d*series+(1.0_wp-d)*e
        ELSE
            norm=(1.0_wp-e)/lambda+(1.0_wp-d)*e
        END IF

    END FUNCTION concentration_mean

    !> @brief Bound the raw basal factor throughout a physical-coordinate cell.
    !> @details Bound the logarithmic layer fraction and diffusivity from thickness
    !> endpoints with arithmetic headroom. Include the interior full-depth
    !> transition when bounding the physical log-layer thickness. Bound both
    !> lambda and its total decay lambda*d; use these in a conservative lower
    !> concentration normalization and invert it with a safety margin.
    !> Reject an unresolved normalization instead of returning an infinite bound.
    !> @param[in] h_lo Lower thickness [m].
    !> @param[in] h_hi Upper thickness [m].
    !> @param[in] ratio_hi Upper nonnegative settling-to-flow speed ratio.
    !> @param[in] ks Roughness [m].
    !> @param[in] cf Friction coefficient.
    !> @param[in] kappa Von Karman constant.
    !> @param[in] beta Sediment diffusivity ratio.
    !> @return Upper basal-to-mean ratio, including numerical safety margin.
    REAL(wp) FUNCTION keim_basal_upper_bound(h_lo,h_hi,ratio_hi,ks,cf,kappa,beta) RESULT(bound)

        !> Lower thickness [m].
        REAL(wp), INTENT(IN) :: h_lo

        !> Upper thickness [m].
        REAL(wp), INTENT(IN) :: h_hi

        !> Upper nonnegative settling-to-flow speed ratio.
        REAL(wp), INTENT(IN) :: ratio_hi

        !> Roughness [m].
        REAL(wp), INTENT(IN) :: ks

        !> Friction coefficient.
        REAL(wp), INTENT(IN) :: cf

        !> Von Karman constant.
        REAL(wp), INTENT(IN) :: kappa

        !> Sediment diffusivity ratio.
        REAL(wp), INTENT(IN) :: beta
        REAL(wp) :: d_lo,d_hi,d_at_hi,lambda_hi,margin,target,gnorm
        REAL(wp) :: z_hi,critical,decay_hi,diffusivity_scale,d_effective,norm_lo

        ! At fixed d the depth-mean log increases with h, hence d is nonincreasing.
        ! Use outward margins around the bisection result, including near its tangent root.
        target=kappa/SQRT(cf)
        margin=64.0_wp*SQRT(EPSILON(h_lo))
        d_at_hi=keim_layer_fraction(30.0_wp*h_hi/ks,target)
        d_lo=MAX(0.0_wp,d_at_hi-margin)
        d_hi=MIN(1.0_wp,keim_layer_fraction(30.0_wp*h_lo/ks,target)+margin)
        ! The normalization is min(N(a,1),target), nondecreasing with h.
        ! Its lower bound therefore occurs at the lower thickness endpoint.
        norm_lo=MIN(log_mean(30.0_wp*h_lo/ks,1.0_wp),target)
        diffusivity_scale=beta*cf*norm_lo*(1.0_wp-margin)
        lambda_hi=ratio_hi*h_hi/(diffusivity_scale*(h_hi*d_lo/6.0_wp+ks/60.0_wp))

        ! At fixed physical log-layer thickness z_b=h*d, the logarithmic mean
        ! increases with h. Thus z_b grows as h on the full-depth branch, then
        ! decreases on the split branch. Its maximum is at an endpoint or the transition.
        critical=0.0_wp
        IF (h_hi>h_lo) critical=keim_transition_depth(h_lo,h_hi,ks,cf,kappa)
        z_hi=MAX(h_lo*d_hi,h_hi*MIN(1.0_wp,d_at_hi+margin),critical*(1.0_wp+margin))
        decay_hi=ratio_hi*z_hi/(diffusivity_scale*(z_hi/6.0_wp+ks/60.0_wp))

        ! The exponent is min(lambda*z,lambda*d), not lambda*z everywhere.
        ! Independently bound lambda and its saturated value lambda*d.
        d_effective=d_hi
        IF (lambda_hi>0.0_wp) d_effective=MIN(d_hi,decay_hi/lambda_hi)
        gnorm=concentration_mean(lambda_hi,d_effective)
        IF (gnorm<=TINY(gnorm)) ERROR STOP 'unresolved Keim basal bound'
        bound=MAX(1.0_wp,(1.0_wp+margin)/gnorm)

    END FUNCTION keim_basal_upper_bound

    !> @brief Stable logarithm of one plus a nonnegative argument.
    !> @details For nonnegative x below 0.01 evaluate the eighth-order alternating
    !> series; otherwise use log(1+x). This avoids losing small logarithmic
    !> velocity values near the bed.
    !> @param[in] x Nonnegative argument.
    !> @return log(1+x), evaluated without near-zero cancellation.
    PURE ELEMENTAL REAL(wp) FUNCTION log_one_plus(x) RESULT(value)

        !> Nonnegative argument.
        REAL(wp), INTENT(IN) :: x
        REAL(wp) :: term
        INTEGER :: k

        IF (x<0.01_wp) THEN
            term=x
            value=term

            DO k=2,8
                term=-term*x
                value=value+term/REAL(k,wp)
            END DO
        ELSE
            value=LOG(1.0_wp+x)
        END IF

    END FUNCTION log_one_plus

    !> @brief Locate the full-depth/split-profile transition within a thickness interval.
    !> @details Check whether the full-depth log mean crosses kappa/sqrt(cf) strictly
    !> between the thickness endpoints. If so bisect the transition thickness
    !> for 60 iterations; otherwise return zero.
    !> @param[in] h_lo Lower thickness [m].
    !> @param[in] h_hi Upper thickness [m].
    !> @param[in] ks Basal roughness [m].
    !> @param[in] cf Friction coefficient.
    !> @param[in] kappa Von Karman constant.
    !> @return Interior transition thickness, or zero if none.
    REAL(wp) FUNCTION keim_transition_depth(h_lo,h_hi,ks,cf,kappa)

        !> Lower thickness [m].
        REAL(wp), INTENT(IN) :: h_lo

        !> Upper thickness [m].
        REAL(wp), INTENT(IN) :: h_hi

        !> Basal roughness [m].
        REAL(wp), INTENT(IN) :: ks

        !> Friction coefficient.
        REAL(wp), INTENT(IN) :: cf

        !> Von Karman constant.
        REAL(wp), INTENT(IN) :: kappa
        REAL(wp) :: lo,hi,mid,target
        INTEGER :: i

        IF (MIN(h_lo,ks,cf,kappa)<=0.0_wp .OR. h_hi<=h_lo) ERROR STOP 'invalid Keim transition domain'
        keim_transition_depth=0.0_wp
        target=kappa/SQRT(cf)
        IF (log_mean(30.0_wp*h_lo/ks,1.0_wp)>=target) RETURN
        IF (log_mean(30.0_wp*h_hi/ks,1.0_wp)<=target) RETURN
        lo=h_lo
        hi=h_hi

        ! Locate the full-depth transition in physical thickness.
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
    !> @details Evaluate the exact integral of log(1+a*min(z,d)) on [0,1]. For a*d
    !> below 0.01 use a twelve-term integrated power series; otherwise use
    !> (1+1/a)*log(1+a*d)-d.
    !> @param[in] a Relative roughness parameter 30*h/ks.
    !> @param[in] d Boundary-layer fraction.
    !> @return Unweighted logarithmic mean.
    REAL(wp) FUNCTION log_mean(a,d)

        !> Relative roughness parameter 30*h/ks.
        REAL(wp), INTENT(IN) :: a

        !> Boundary-layer fraction.
        REAL(wp), INTENT(IN) :: d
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
    !> @details Integrate unit-mean velocity moments on the split normalized column.
    !> Normalize the exponential solid shape analytically. Integrate the lower
    !> layer in its own coordinate, with an extra split at decay 32 for steep
    !> stratification; add the constant plateau contribution analytically.
    !> Check both normalizations and return isothermal moments, endpoint
    !> factors and third velocity moments.
    !> @param[in] a Relative roughness parameter.
    !> @param[in] d Boundary-layer fraction.
    !> @param[in] norm Velocity normalization.
    !> @param[in] lambda Dimensionless concentration decay.
    !> @param[in] panels Panels per quadrature segment.
    !> @param[out] bulk Whole-volume moments.
    !> @param[out] solid Solid-normalized moments.
    !> @param[out] factors Normalized bottom/top volume fractions.
    !> @param[out] bulk_third Whole-volume third velocity moment.
    !> @param[out] solid_third Solid-normalized third velocity moment.
    SUBROUTINE evaluate(a,d,norm,lambda,panels,bulk,solid,factors,bulk_third,solid_third)

        !> Relative roughness parameter.
        REAL(wp), INTENT(IN) :: a

        !> Boundary-layer fraction.
        REAL(wp), INTENT(IN) :: d

        !> Velocity normalization.
        REAL(wp), INTENT(IN) :: norm

        !> Dimensionless concentration decay.
        REAL(wp), INTENT(IN) :: lambda

        !> Panels per quadrature segment.
        INTEGER, INTENT(IN) :: panels

        !> Whole-volume moments.
        REAL(wp), INTENT(OUT) :: bulk(4)

        !> Solid-normalized moments.
        REAL(wp), INTENT(OUT) :: solid(4)

        !> Normalized bottom/top volume fractions.
        REAL(wp), INTENT(OUT) :: factors(2)

        !> Whole-volume third velocity moment.
        REAL(wp), INTENT(OUT) :: bulk_third

        !> Solid-normalized third velocity moment.
        REAL(wp), INTENT(OUT) :: solid_third
        REAL(wp), ALLOCATABLE :: z(:),w(:),f(:),g(:)
        REAL(wp) :: gnorm,split,top,plateau,decay

        CALL column_grid(panels,d,z,w)
        f=log_one_plus(a*MIN(z,d))/norm
        CALL require_close(SUM(w*f),1.0_wp,1.0E-8_wp)
        bulk=[1.0_wp,SUM(w*f*f),1.0_wp,1.0_wp]
        bulk_third=SUM(w*f*f*f)

        ! Integrate solids on the log layer only, subdividing at 32 decay lengths
        ! when needed. The entire tail remains in the quadrature; the plateau
        ! above the log layer is constant and is integrated analytically.
        gnorm=concentration_mean(lambda,d)
        IF (gnorm<=TINY(gnorm)) ERROR STOP 'unresolved Keim concentration boundary layer'
        decay=lambda*d
        split=1.0_wp
        IF (decay>32.0_wp) split=32.0_wp/decay
        ! Resolve steep concentration decay separately from the plateau.
        CALL column_grid(panels,split,z,w)
        f=log_one_plus(a*d*z)/norm
        g=EXP(-decay*z)/gnorm
        top=log_one_plus(a*d)/norm
        plateau=(1.0_wp-d)*EXP(-decay)/gnorm
        CALL require_close(d*SUM(w*g)+plateau,1.0_wp,1.0E-8_wp)
        solid(1)=d*SUM(w*g*f)+plateau*top
        solid(2)=d*SUM(w*g*f*f)+plateau*top*top
        solid_third=d*SUM(w*g*f*f*f)+plateau*top*top*top
        solid(3)=1.0_wp
        solid(4)=solid(1)
        factors=[1.0_wp,EXP(-decay)]/gnorm

    END SUBROUTINE evaluate

END MODULE keim_profiles
