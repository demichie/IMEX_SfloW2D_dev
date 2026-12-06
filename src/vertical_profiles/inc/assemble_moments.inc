!> @file assemble_moments.inc
!> @brief Assemble conservative quantities and optional advective fluxes from volume moments.
!> @details Included by both conservative-moment assemblers. Compute mean volume
!> fractions and residual carrier moments, multiplying each constituent by
!> its material density. Assemble mass, scalar momentum, sensible energy
!> and constituent masses. Optional fluxes and coefficients require all
!> four moment rows; conservative-only calls read rows 1 and 3. Treat absent
!> carrier limits explicitly and reject undefined mixture derivatives.
        n=SIZE(x)
        IF (n<1 .OR. SIZE(rho)/=n .OR. SIZE(cp)/=n) ERROR STOP 'invalid material dimensions'
        ns=SIZE(solid,2)
        IF (SIZE(solid,1)/=4 .OR. ns>=n) ERROR STOP 'invalid moment dimensions'
        IF (SIZE(q)/=n+3) ERROR STOP 'invalid conservative dimensions'
        stride=2
        IF (PRESENT(flux)) THEN
            IF (SIZE(flux)/=n+3) ERROR STOP 'invalid flux dimensions'
            stride=1
        END IF
        IF (PRESENT(coefficients)) THEN
            IF (SIZE(coefficients)/=n+3) ERROR STOP 'invalid advective coefficient dimensions'
            stride=1
        END IF

        IF (REAL(h,wp)<=0.0_wp .OR. REAL(speed,wp)<0.0_wp .OR. REAL(temperature,wp)<=0.0_wp)                           &
            ERROR STOP 'invalid wet state'
        IF (ANY(REAL(x,wp)<0.0_wp) .OR. ANY(REAL(rho,wp)<=0.0_wp) .OR. ANY(cp<=0.0_wp)) ERROR STOP 'invalid composition'
        CALL mean_volume_fractions(x,rho,rho_m,alpha)
        carrier(1:4:stride)=bulk(1:4:stride)

        ! Recover each solid volume moment and subtract it from the bulk moment.
        DO i=1,ns
            v(1:4:stride,i)=alpha(i)*solid(1:4:stride,i)
            carrier(1:4:stride)=carrier(1:4:stride)-v(1:4:stride,i)
        END DO

        ! Keep the exact one-carrier arithmetic and distribute residual carrier
        ! moments according to volume shares only when several gases are present.
        IF (ns==n-1) THEN
            v(1:4:stride,n)=carrier(1:4:stride)

            IF (REAL(x(n),wp)==0.0_wp) THEN
                IF (MAXVAL(ABS(REAL(v(1:4:stride,n),wp)))>1.0E-12_wp)                                                  &
                    ERROR STOP 'nonzero moments for absent residual carrier'
                IF (x(n)==0.0_wp) v(1:4:stride,n)=0.0_wp
            END IF
        ELSE
            ac=SUM(alpha(ns+1:))

            IF (REAL(ac,wp)>0.0_wp) THEN
                DO i=ns+1,n
                    v(1:4:stride,i)=(alpha(i)/ac)*carrier(1:4:stride)
                END DO
            ELSE
                IF (MAXVAL(ABS(REAL(carrier(1:4:stride),wp)))>1.0E-12_wp)                                              &
                    ERROR STOP 'nonzero moments for absent carrier mixture'
                IF (ANY(x(ns+1:)/=0.0_wp)) ERROR STOP 'undefined absent carrier mixture derivative'
                v(1:4:stride,ns+1:)=0.0_wp
            END IF
        END IF

        IF (ANY(REAL(v(1:4:stride,:),wp)<-1.0E-12_wp)) ERROR STOP 'inconsistent residual volume moments'

        ! Material densities convert volume moments to partial-mass moments.
        DO i=1,n
            m(1:4:stride,i)=rho(i)*v(1:4:stride,i)
        END DO

        q(1)=h*rho_m
        q(2)=h*speed*SUM(m(1,:))
        q(3)=h*temperature*SUM(cp*m(3,:))
        q(4:)=q(1)*x

        IF (PRESENT(coefficients)) THEN
            ! Form the ratios before multiplying by thickness or Cartesian velocity.
            ! In particular, zero momentum and absent solid inventories need no division.
            coefficients=1.0_wp
            coefficients(1)=SUM(m(1,:))/rho_m

            IF (REAL(SUM(m(1,:)),wp)<=0.0_wp .OR. REAL(SUM(cp*m(3,:)),wp)<=0.0_wp)                                     &
                ERROR STOP 'invalid integrated profile moment denominator'

            coefficients(2)=SUM(m(2,:))/SUM(m(1,:))
            coefficients(3)=SUM(cp*m(4,:))/SUM(cp*m(3,:))
            coefficients(4:3+ns)=solid(1,:)
            ac=SUM(alpha(ns+1:))

            ! A common normalized first moment has an exact carrier limit.
            ! Avoid subtractive normalization when the carrier inventory vanishes.
            IF (ALL(solid(1,:)==bulk(1))) THEN
                coefficients(4+ns:)=bulk(1)
            ELSEIF (REAL(ac,wp)>0.0_wp) THEN
                coefficients(4+ns:)=carrier(1)/ac
            ELSEIF (ac/=0.0_wp) THEN
                ! At an absent carrier base only the first-order flux is defined.
                coefficients(4+ns:)=REAL(carrier(1)/ac,wp)
            END IF
        END IF

        IF (PRESENT(flux)) THEN
            flux(1)=q(2)
            flux(2)=h*speed**2*SUM(m(2,:))
            flux(3)=h*speed*temperature*SUM(cp*m(4,:))
            flux(4:)=h*speed*m(1,:)
        END IF
