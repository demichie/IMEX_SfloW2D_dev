!> @file thermal_basal_conduction_rate.inc
!> @brief Shared signed REAL/COMPLEX basal energy source.
        accepted=.FALSE.
        rate=0.0_wp
        IF (ANY(.NOT.profile_is_finite([temperature,resistance]))) RETURN
        IF (.NOT.profile_is_finite(external_temperature)) RETURN
        IF (REAL(temperature,wp)<=0.0_wp .OR. REAL(resistance,wp)<=0.0_wp) RETURN
        IF (external_temperature<=0.0_wp) RETURN
        rate=-(temperature-external_temperature)/resistance
        accepted=profile_is_finite(rate)
