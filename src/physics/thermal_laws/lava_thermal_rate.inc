!> @file lava_thermal_rate.inc
!> @brief Shared REAL/COMPLEX dispatch of cell-local profiled lava thermal sources.
        rate=0.0_wp
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp
        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite([h,temperature]))) RETURN
        IF (REAL(h,wp)<0.0_wp .OR. REAL(h,wp)>h_max) RETURN

        IF (REAL(h,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        omega=thin_layer_weight(h,h_min,transition_ratio)
        CALL biagioli_moments(h,temperature,hd,td,ground%T_ground,thermal%enne,thermal%emme,                           &
            thermal%thermal_conductivity,ground%thermal_conductivity,omega,bulk,ends,flux,accepted)
        IF (.NOT.accepted) RETURN

        IF (cooling) THEN
            CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature*ends(4),thermal,              &
                ambient,cooling_rate)
            rate=rate+cooling_rate
        END IF

        IF (basal) THEN
            rate=rate-flux
            IF (PRESENT(basal_rate)) basal_rate=-flux
        END IF
        accepted=profile_is_finite(rate)
