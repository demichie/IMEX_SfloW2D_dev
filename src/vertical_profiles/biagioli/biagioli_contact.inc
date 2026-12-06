!> @file biagioli_contact.inc
!> @brief Shared thermal resistance geometry for profile and source consumers.
!> @details Included by both local contact procedures. Validate wet depth, thermal
!> thickness ratios n,m>=1 and positive conductivities and ground temperature.
!> Compute mobile basal and upper resistances, choosing deposit mid-depth
!> resistance and temperature when present or the ground path otherwise.
!> Return the combined basal resistance and admissibility flag.
        accepted=.FALSE.
        resistance=0.0_wp
        r_l=0.0_wp
        r_top=0.0_wp
        external_temperature=0.0_wp

        IF (.NOT.profile_is_finite(h)) RETURN
        IF (ANY(.NOT.profile_is_finite([deposit_depth,ground_temperature,n,m,k_l,k_g]))) RETURN
        IF (REAL(h,wp)<=0.0_wp) RETURN
        IF (deposit_depth<0.0_wp .OR. MIN(ground_temperature,k_l,k_g)<=0.0_wp) RETURN
        IF (n<1.0_wp .OR. m<1.0_wp) RETURN

        r_l=(h/n)/k_l*(1.0_wp-0.5_wp/n)
        r_top=((h/n)/k_l)*(0.5_wp/n)

        IF (deposit_depth>0.0_wp) THEN
            IF (.NOT.profile_is_finite(deposit_temperature)) RETURN
            IF (deposit_temperature<=0.0_wp) RETURN
            r_ext=0.5_wp*deposit_depth/k_l
            external_temperature=deposit_temperature
        ELSE
            r_ext=m*h/k_g
            external_temperature=ground_temperature
        END IF

        resistance=r_l+r_ext
        IF (ANY(.NOT.profile_is_finite([resistance,r_l,r_top]))) RETURN
        accepted=REAL(resistance,wp)>0.0_wp
