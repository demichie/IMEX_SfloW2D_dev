!> @file thermal_basal_conduction_rate.inc
!> @brief Shared signed REAL/COMPLEX basal energy source.
!> @details Included by REAL and COMPLEX basal-rate routines. Require finite positive
!> resistance and temperatures. Signed mobile energy rate is -(T-Text)/R
!> [W/m2]; return false on invalid contact or rate.
        accepted=.FALSE.
        rate=0.0_wp
        ! Reject nonfinite contact inputs before evaluating the signed flux.
        IF (ANY(.NOT.profile_is_finite([T,R_thermal]))) RETURN
        ! The frozen external temperature must be finite.
        IF (.NOT.profile_is_finite(T_contact)) RETURN
        ! Use real parts for admissibility while retaining complex perturbations.
        IF (REAL(T,wp)<=0.0_wp .OR. REAL(R_thermal,wp)<=0.0_wp) RETURN
        ! A nonpositive absolute external temperature is inadmissible.
        IF (T_contact<=0.0_wp) RETURN
        ! Positive flux into the substrate is a negative mobile energy source.
        rate=-(T-T_contact)/R_thermal
        accepted=profile_is_finite(rate)
