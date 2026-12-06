!> @file lava_thermal_rate.inc
!> @brief Shared REAL/COMPLEX dispatch of cell-local profiled lava thermal sources.
!> @details Included by REAL and COMPLEX profiled lava thermal evaluators. Validate
!> depth and temperature before applying Biagioli moments. Source cells use
!> uniform atmospheric exchange without basal transfer. Other cells use the
!> profile surface temperature and signed basal flux; return basal rate
!> separately when requested. No inventory is updated by this evaluation.
        rate=0.0_wp
        IF (PRESENT(basal_rate)) basal_rate=0.0_wp
        accepted=.FALSE.
        IF (ANY(.NOT.profile_is_finite([h,temperature]))) RETURN
        IF (REAL(h,wp)<0.0_wp .OR. REAL(h,wp)>h_max) RETURN

        IF (REAL(h,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        IF (REAL(temperature,wp)<=0.0_wp) RETURN
        is_source=.FALSE.
        IF (PRESENT(source_cell)) is_source=source_cell

        IF (is_source) THEN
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
            rate=rate+cooling_rate
        END IF

        IF (basal) THEN
            rate=rate-flux
            IF (PRESENT(basal_rate)) basal_rate=-flux
        END IF
        accepted=profile_is_finite(rate)
