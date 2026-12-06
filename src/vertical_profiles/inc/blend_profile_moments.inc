!> @file blend_profile_moments.inc
!> @brief Blend raw bulk and constituent moments using the thin-layer activation weight.
!> @details Included by both profile-moment blend procedures. Expand products of
!> (1-omega)+omega*f for each normalized velocity, temperature and solid
!> profile. Pair and triple terms have nonnegative weights on [0,1].
!> Retain only rows 1 and 3 when conservative_only is requested; exact
!> uniform and fully active branches avoid subtractive cancellation.
        advective=.TRUE.
        IF (PRESENT(conservative_only)) advective=.NOT.conservative_only

        IF (.NOT.advective) THEN
            bulk(2:4:2)=0.0_wp
            solid(2:4:2,:)=0.0_wp
        END IF

        IF (REAL(omega,wp)==0.0_wp) THEN
            bulk(1:4:2)=1.0_wp
            solid(1:4:2,:)=1.0_wp
            IF (advective) THEN
                bulk(2:4:2)=1.0_wp
                solid(2:4:2,:)=1.0_wp
            END IF
            RETURN
        ELSE IF (REAL(omega,wp)==1.0_wp) THEN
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

        ! Apply the expanded pair and triple products to every solid class.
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
