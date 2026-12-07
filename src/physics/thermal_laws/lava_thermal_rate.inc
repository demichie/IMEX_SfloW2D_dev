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
        ! Reject nonfinite local state before evaluating the shared profile.
        IF (ANY(.NOT.profile_is_finite([h,temperature]))) RETURN
        ! Do not extrapolate the profile beyond its supported depth interval.
        IF (REAL(h,wp)<0.0_wp .OR. REAL(h,wp)>h_max) RETURN

        ! A dry cell has no mobile energy source.
        IF (REAL(h,wp)==0.0_wp) THEN
            accepted=.TRUE.
            RETURN
        END IF

        ! A wet profile requires positive absolute mean temperature.
        IF (REAL(temperature,wp)<=0.0_wp) RETURN
        is_source=.FALSE.
        IF (PRESENT(source_cell)) is_source=source_cell

        ! Permanent bottom-source cells retain uniform atmospheric exchange and no basal transfer.
        IF (is_source) THEN
            IF (cooling) CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature,                 &
                thermal,ambient,rate)
            accepted=profile_is_finite(rate)
            RETURN
        END IF

        ! Blend the uniform and active profile according to the supported depth transition.
        profile_weight=thin_layer_weight(h,h_min,transition_ratio)
        CALL biagioli_moments(h,temperature,hd,td,ground%T_ground,thermal%enne,thermal%emme,                           &
            thermal%thermal_conductivity,ground%thermal_conductivity,profile_weight,bulk_moments, &
                boundary_factors,basal_heat_flux,accepted)
        ! An inadmissible profile cannot supply thermal rates.
        IF (.NOT.accepted) RETURN

        ! Use the upper boundary temperature factor to evaluate atmospheric exchange.
        IF (cooling) THEN
            CALL eval_thermal_implicit_temperature(SOURCE_ID_THERMAL_COOLING,temperature*boundary_factors(4),thermal,  &
                ambient,cooling_rate)
            rate=rate+cooling_rate
        END IF

        ! The positive outward basal flux is a negative mobile energy source; expose it separately for bookkeeping.
        IF (basal) THEN
            rate=rate-basal_heat_flux
            IF (PRESENT(basal_rate)) basal_rate=-basal_heat_flux
        END IF
        accepted=profile_is_finite(rate)
