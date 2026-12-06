!> @file biagioli_moments.inc
!> @brief Shared REAL/COMPLEX effective lava profile and basal heat flux.
!> @details Included by both moment procedures. Compute basal flux from the signed
!> mean-to-external temperature difference unless isothermal mode is selected.
!> The uniform limit returns unit moments but retains basal flux. The active
!> velocity shape has second moment 1.2 and endpoint factors 0 and 1.5.
!> Use basal and surface thermal resistances for temperature endpoints and
!> the analytic mixed moment, then blend physical profiles and validate.
        accepted=.FALSE.
        bulk=1.0_wp
        ends=1.0_wp
        basal_flux=0.0_wp

        IF (ANY(.NOT.profile_is_finite([h,temperature,omega]))) RETURN
        IF (REAL(temperature,wp)<=0.0_wp) RETURN
        IF (REAL(omega,wp)<0.0_wp .OR. REAL(omega,wp)>1.0_wp) RETURN

        isothermal=.FALSE.
        IF (PRESENT(uniform_temperature)) isothermal=uniform_temperature

        IF (REAL(h,wp)<=0.0_wp) RETURN

        ! Basal contact is independent of the thin-layer activation weight.
        IF (.NOT.isothermal) THEN
            CALL biagioli_contact(h,deposit_depth,deposit_temperature,ground_temperature,n,m,k_l,k_g,                  &
                resistance,r_l,r_top,external_temperature,contact_ok)
            IF (.NOT.contact_ok) RETURN
            basal_flux=(temperature-external_temperature)/resistance
            IF (.NOT.profile_is_finite(basal_flux)) RETURN
        END IF

        ! The exact uniform branch still conducts heat through the effective resistance.
        IF (REAL(omega,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        bulk(2)=1.2_wp
        ends(1)=0.0_wp
        ends(2)=1.5_wp

        IF (.NOT.isothermal) THEN
            tb=temperature-basal_flux*r_l
            tt=temperature+basal_flux*r_top
            IF (ANY(.NOT.profile_is_finite([tb,tt]))) RETURN
            IF (MIN(REAL(tb,wp),REAL(tt,wp))<=0.0_wp) RETURN

            gamma=(4.0_wp*n-1.0_wp)/(8.0_wp*n**3)
            bulk(4)=((1.0_wp-gamma)*tt+gamma*tb)/temperature
            ends(3)=tb/temperature
            ends(4)=tt/temperature
        END IF

        ! Composition is vertically uniform. The common bulk blend needs no species columns.
        ! Apply the same physical blend to the bulk moments and endpoints.
        CALL blend_profile_moments(omega,bulk,solid)
        ends=blend_boundary_factor(omega,ends)

        IF (ANY(.NOT.profile_is_finite(bulk)) .OR. ANY(.NOT.profile_is_finite(ends))) RETURN
        IF (MINVAL(REAL(ends(3:4),wp))<=0.0_wp) RETURN
        accepted=.TRUE.
