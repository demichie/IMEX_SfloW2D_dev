!> @file profile_constituent_density.inc
!> @brief Shared REAL/COMPLEX constituent density evaluation from canonical material data.
!> @details Included by the REAL and COMPLEX material-density callbacks for the profile
!> map. Require the caller's solid count and constituent ordering to match the
!> canonical layout. Evaluate constant solid densities and the gas EOS at
!> the trial temperature, or the constant liquid density. Reject nonfinite or
!> nonpositive densities; invalid structural layouts are fatal.
        accepted=.FALSE.

        SELECT TYPE (context)
        TYPE IS (INTEGER)
            IF (context/=n_solid) ERROR STOP 'inconsistent profile density context'
        CLASS DEFAULT
            ERROR STOP 'invalid profile density context'
        END SELECT

        IF (SIZE(x)/=n_solid+n_add_gas+1 .OR. SIZE(rho)/=SIZE(x)) ERROR STOP 'profile constituent layout'
        IF (.NOT.profile_is_finite(temperature) .OR. REAL(temperature,wp)<=0.0_wp) RETURN
        IF (n_solid>0) rho(:n_solid)=rho_s

        IF (gas_flag) THEN
            IF (n_add_gas>0)                                                                                           &
                rho(n_solid+1:n_solid+n_add_gas)=1.0_wp/evaluate_gas_specific_volume(temperature,sp_gas_const_g)
            rho(SIZE(x))=1.0_wp/evaluate_gas_specific_volume(temperature,sp_gas_const_a)
        ELSE
            IF (n_add_gas/=0) ERROR STOP 'additional gases require a gas carrier'
            rho(SIZE(x))=rho_l
        END IF

        accepted=ALL(profile_is_finite(rho)) .AND. ALL(REAL(rho,wp)>0.0_wp)
