!> @file biagioli_moments.inc
!> @brief Shared REAL/COMPLEX effective lava profile and basal heat flux.
        accepted=.FALSE.
        bulk=1.0_wp
        ends=1.0_wp
        basal_flux=0.0_wp

        IF (ANY(.NOT.profile_is_finite([h,temperature,omega]))) RETURN
        IF (ANY(.NOT.profile_is_finite([deposit_depth,ground_temperature,n,m,k_l,k_g]))) RETURN
        IF (REAL(h,wp)<=0.0_wp .OR. REAL(temperature,wp)<=0.0_wp) RETURN
        IF (REAL(omega,wp)<0.0_wp .OR. REAL(omega,wp)>1.0_wp) RETURN
        IF (deposit_depth<0.0_wp .OR. MIN(ground_temperature,k_l,k_g)<=0.0_wp) RETURN
        IF (n<1.0_wp .OR. m<1.0_wp) RETURN

        ! Convert the linear thermal layer resistance to the mean-temperature reference.
        r_l=(h/n)/k_l*(1.0_wp-0.5_wp/n)

        IF (deposit_depth>0.0_wp) THEN
            IF (.NOT.profile_is_finite(deposit_temperature)) RETURN
            IF (deposit_temperature<=0.0_wp) RETURN
            r_ext=0.5_wp*deposit_depth/k_l
            external_temperature=deposit_temperature
        ELSE
            r_ext=m*h/k_g
            external_temperature=ground_temperature
        END IF

        IF (.NOT.profile_is_finite(r_l+r_ext)) RETURN
        IF (REAL(r_l+r_ext,wp)<=0.0_wp) RETURN
        basal_flux=(temperature-external_temperature)/(r_l+r_ext)
        IF (.NOT.profile_is_finite(basal_flux)) RETURN

        ! The exact uniform branch still conducts heat through the effective resistance.
        IF (REAL(omega,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        tb=temperature-basal_flux*r_l
        tt=temperature+basal_flux*((h/n)/k_l)*(0.5_wp/n)
        IF (ANY(.NOT.profile_is_finite([tb,tt]))) RETURN
        IF (MIN(REAL(tb,wp),REAL(tt,wp))<=0.0_wp) RETURN

        gamma=(4.0_wp*n-1.0_wp)/(8.0_wp*n**3)
        bulk(2)=1.2_wp
        bulk(4)=((1.0_wp-gamma)*tt+gamma*tb)/temperature
        ends(1)=0.0_wp
        ends(2)=1.5_wp
        ends(3)=tb/temperature
        ends(4)=tt/temperature

        ! Composition is vertically uniform. The common bulk blend needs no species columns.
        CALL blend_profile_moments(omega,bulk,solid)
        ends=blend_boundary_factor(omega,ends)

        IF (ANY(.NOT.profile_is_finite(bulk)) .OR. ANY(.NOT.profile_is_finite(ends))) RETURN
        IF (MINVAL(REAL(ends(3:4),wp))<=0.0_wp) RETURN
        accepted=.TRUE.
