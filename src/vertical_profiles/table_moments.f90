!> @brief Common moment assembly for constituents with vertically constant material density.
!> @details Normalized volume moments equal normalized partial-mass moments in this case.
MODULE table_moments
    USE parameters_2d, ONLY : wp
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: assemble_moments,require_close,mean_volume_fractions,boundary_volume_fractions
    PUBLIC :: valid_thickness_domain,thin_layer_weight,blend_profile_moments,blend_boundary_factor

CONTAINS

    !> @brief Check the common nonuniform-profile thickness domain.
    !> @param[in] h_min Thickness at or below which profiles are uniform [m].
    !> @param[in] h_max Maximum validated thickness [m].
    !> @param[in] transition_ratio Ratio of full-profile thickness to h_min.
    !> @return True for finite positive limits and a nonempty representable transition.
    LOGICAL FUNCTION valid_thickness_domain(h_min,h_max,transition_ratio) RESULT(valid)
        USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
        REAL(wp), INTENT(IN) :: h_min,h_max,transition_ratio
        REAL(wp) :: h_transition

        valid=.FALSE.
        IF (ANY(.NOT.ieee_is_finite([h_min,h_max,transition_ratio]))) RETURN
        IF (h_min<=0.0_wp .OR. h_max<=h_min .OR. transition_ratio<=1.0_wp) RETURN
        IF (h_min>HUGE(h_min)/transition_ratio) RETURN
        h_transition=h_min*transition_ratio
        valid=h_transition>h_min .AND. h_transition<=h_max

    END FUNCTION valid_thickness_domain

    !> @brief Evaluate the smoothstep activation weight in a validated thickness domain.
    !> @param[in] h Wet layer thickness [m].
    !> @param[in] h_min Uniform-profile threshold [m].
    !> @param[in] transition_ratio Full-profile thickness divided by h_min.
    !> @return Activation weight from zero to one; caller checks physical domain.
    PURE REAL(wp) FUNCTION thin_layer_weight(h,h_min,transition_ratio) RESULT(omega)
        REAL(wp), INTENT(IN) :: h,h_min,transition_ratio
        REAL(wp) :: h_transition,s

        h_transition=h_min*transition_ratio

        IF (h<=h_min) THEN
            omega=0.0_wp
        ELSE IF (h>=h_transition) THEN
            omega=1.0_wp
        ELSE
            s=(h-h_min)/(h_transition-h_min)
            omega=s*s*(3.0_wp-2.0_wp*s)
        END IF

    END FUNCTION thin_layer_weight

    !> @brief Blend raw normalized moments exactly as a convex blend of physical profiles.
    !> @details Valid for vertically constant material densities and unit mean velocity,
    !>          temperature and normalized constituent volume profiles.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in,out] bulk Raw then blended whole-volume moments (f,f^2,theta,f*theta).
    !> @param[in,out] solid Raw then blended constituent moments in the same order.
    !> @param[in] conservative_only Optional; blend only moments 1 and 3, leaving 2 and 4 zero.
    PURE SUBROUTINE blend_profile_moments(omega,bulk,solid,conservative_only)
        REAL(wp), INTENT(IN) :: omega
        REAL(wp), INTENT(INOUT) :: bulk(4),solid(:,:)
        LOGICAL, INTENT(IN), OPTIONAL :: conservative_only
        LOGICAL :: advective
        REAL(wp) :: remaining,unit_pair,unit_triple,mixed,w2,w3,b2,b4,a,c
        INTEGER :: i

        advective=.TRUE.
        IF (PRESENT(conservative_only)) advective=.NOT.conservative_only

        IF (.NOT.advective) THEN
            bulk(2:4:2)=0.0_wp
            solid(2:4:2,:)=0.0_wp
        END IF

        IF (omega==0.0_wp) THEN
            bulk(1:4:2)=1.0_wp
            solid(1:4:2,:)=1.0_wp
            IF (advective) THEN
                bulk(2:4:2)=1.0_wp
                solid(2:4:2,:)=1.0_wp
            END IF
            RETURN
        ELSE IF (omega==1.0_wp) THEN
            RETURN
        END IF

        ! Expand the physical products with nonnegative weights. Avoid cancellation
        ! near omega=1 when a stratified constituent has a very small raw moment.
        remaining=1.0_wp-omega
        w2=omega*omega
        unit_pair=remaining*(1.0_wp+omega)

        IF (advective) THEN
            w3=w2*omega
            unit_triple=remaining*remaining*(1.0_wp+2.0_wp*omega)
            mixed=remaining*w2
            b2=bulk(2)
            b4=bulk(4)
        END IF

        DO i=1,SIZE(solid,2)
            a=solid(1,i)
            c=solid(3,i)
            IF (advective) THEN
                solid(2,i)=unit_triple+mixed*(b2+2.0_wp*a)+w3*solid(2,i)
                solid(4,i)=unit_triple+mixed*(b4+a+c)+w3*solid(4,i)
            END IF
            solid(1,i)=unit_pair+w2*a
            solid(3,i)=unit_pair+w2*c
        END DO

        bulk(1:4:2)=1.0_wp
        IF (advective) THEN
            bulk(2)=unit_pair+w2*b2
            bulk(4)=unit_pair+w2*b4
        END IF

    END SUBROUTINE blend_profile_moments

    !> @brief Apply the same physical blend to any normalized boundary factor.
    !> @param[in] omega Common activation weight in [0,1].
    !> @param[in] factor Raw normalized boundary value.
    !> @return Blended factor, with exact uniform and original branches.
    PURE ELEMENTAL REAL(wp) FUNCTION blend_boundary_factor(omega,factor) RESULT(blended)
        REAL(wp), INTENT(IN) :: omega,factor

        IF (omega==0.0_wp) THEN
            blended=1.0_wp
        ELSE IF (omega==1.0_wp) THEN
            blended=factor
        ELSE
            blended=(1.0_wp-omega)+omega*factor
        END IF

    END FUNCTION blend_boundary_factor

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
    !> @param[out] flux Optional advective fluxes along the velocity direction.
    !> @details Without flux, only moment rows 1 and 3 are read.
    SUBROUTINE assemble_moments(h,speed,temperature,x,rho,cp,bulk,solid,q,flux)
        REAL(wp), INTENT(IN) :: h,speed,temperature,x(:),rho(:),cp(:),bulk(4),solid(:,:)
        REAL(wp), INTENT(OUT) :: q(:)
        REAL(wp), INTENT(OUT), OPTIONAL :: flux(:)
        REAL(wp) :: rho_m,alpha(SIZE(x)),v(4,SIZE(x)),m(4,SIZE(x))
        INTEGER :: n,i,stride

        n=SIZE(x)
        IF (n<1 .OR. SIZE(rho)/=n .OR. SIZE(cp)/=n) ERROR STOP 'invalid material dimensions'
        IF (SIZE(solid,1)/=4 .OR. SIZE(solid,2)/=n-1) ERROR STOP 'invalid moment dimensions'
        IF (SIZE(q)/=n+3) ERROR STOP 'invalid conservative dimensions'
        stride=2
        IF (PRESENT(flux)) THEN
            IF (SIZE(flux)/=n+3) ERROR STOP 'invalid flux dimensions'
            stride=1
        END IF
        IF (h<=0.0_wp .OR. speed<0.0_wp .OR. temperature<=0.0_wp) ERROR STOP 'invalid wet state'
        IF (ANY(x<0.0_wp) .OR. ANY(rho<=0.0_wp) .OR. ANY(cp<=0.0_wp)) ERROR STOP 'invalid composition'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        v(1:4:stride,n)=bulk(1:4:stride)

        DO i=1,n-1
            v(1:4:stride,i)=alpha(i)*solid(1:4:stride,i)
            v(1:4:stride,n)=v(1:4:stride,n)-v(1:4:stride,i)
        END DO

        ! Residual volume closure avoids subtractive normalization of vanishing carrier mass.
        IF (ANY(v(1:4:stride,:)<-1.0E-12_wp)) ERROR STOP 'inconsistent residual volume moments'

        IF (x(n)==0.0_wp) THEN
            IF (MAXVAL(ABS(v(1:4:stride,n)))>1.0E-12_wp) ERROR STOP 'nonzero moments for absent residual carrier'
            v(1:4:stride,n)=0.0_wp
        END IF

        DO i=1,n
            m(1:4:stride,i)=rho(i)*v(1:4:stride,i)
        END DO

        q(1)=h*rho_m
        q(2)=h*speed*SUM(m(1,:))
        q(3)=h*temperature*SUM(cp*m(3,:))
        q(4:)=q(1)*x
        IF (PRESENT(flux)) THEN
            flux(1)=q(2)
            flux(2)=h*speed**2*SUM(m(2,:))
            flux(3)=h*speed*temperature*SUM(cp*m(4,:))
            flux(4:)=h*speed*m(1,:)
        END IF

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
