!> @file lava_thermal_rate.inc
!> @brief Shared REAL/COMPLEX dispatch of cell-local profiled lava thermal sources.
        rate=0.0_wp
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp
        accepted=.FALSE.
        covered=0.0_wp
        IF (PRESENT(injection_fraction)) covered=injection_fraction
        IF (.NOT.profile_is_finite(covered)) RETURN
        IF (covered<0.0_wp .OR. covered>1.0_wp) RETURN
        IF (ANY(.NOT.profile_is_finite([h,temperature]))) RETURN
        IF (REAL(h,wp)<0.0_wp .OR. REAL(h,wp)>h_max) RETURN

        IF (REAL(h,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        IF (REAL(temperature,wp)<=0.0_wp) RETURN
        IF (covered==1.0_wp) THEN
            IF (cooling) CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature,                 &
                thermal,ambient,rate)
            accepted=profile_is_finite(rate)
            RETURN
        END IF

        omega=thin_layer_weight(h,h_min,transition_ratio)
        CALL biagioli_moments(h,temperature,hd,td,ground%T_ground,thermal%enne,thermal%emme,                           &
            thermal%thermal_conductivity,ground%thermal_conductivity,omega,bulk,ends,flux,accepted)
        IF (.NOT.accepted) RETURN

        IF (cooling) THEN
            CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature*ends(4),thermal,              &
                ambient,cooling_rate)
            IF (covered>0.0_wp) THEN
                CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature,                          &
                    thermal,ambient,uniform_rate)
                cooling_rate=covered*uniform_rate+(1.0_wp-covered)*cooling_rate
            END IF
            rate=rate+cooling_rate
        END IF

        IF (basal) THEN
            IF (covered>0.0_wp) flux=(1.0_wp-covered)*flux
            rate=rate-flux
            IF (PRESENT(basal_rate)) basal_rate=-flux
        END IF
        accepted=profile_is_finite(rate)
